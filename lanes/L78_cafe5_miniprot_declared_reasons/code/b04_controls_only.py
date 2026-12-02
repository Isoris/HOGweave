"""L78 B2 step 1: POS- / NEG- controls ONLY (focus orthogroups are not read here), to fix the locus thresholds before the focus
results are looked at. POS- = 20 T. fulvidraco proteins of orthogroups with exactly 1 annotated gene in each of the 17 proteomes;
NEG- = the same 20 proteins reversed. For each finished genome and several candidate rules, count per control protein the loci found.
Candidate rules (locus = overlapping hits of one query on one target sequence, either strand):
  A: cov >= 0.80, no frameshift, no in-frame stop ("intact")
  B: cov >= 0.50 (any)
  C: A and identity >= best identity of that query in that genome - 0.10
  D: B and identity >= best identity - 0.10
  E: A and identity >= 0.50 (absolute)
usage: python b04_controls_only.py   (light)
"""
import os, re, glob
import pandas as pd
MP = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L78_2026-12-02\miniprot"
OUT = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L78_cafe5_miniprot_declared_reasons\RESULTS\B_miniprot"
os.makedirs(OUT, exist_ok=True)


def read_hits(gff, keep_roles=("posctl", "negctl")):
    hits = []; cur = None
    for line in open(gff):
        if line.startswith("##PAF"):
            f = line.rstrip("\n").split("\t")[1:]
            role = f[0].split("|")[-1]
            if role not in keep_roles:
                cur = None; continue
            tags = {}
            for t in f[12:]:
                p = t.split(":")
                if len(p) >= 3: tags[p[0]] = p[-1]
            cur = dict(query=f[0], qlen=int(f[1]), qs=int(f[2]), qe=int(f[3]), strand=f[4], target=f[5], ts=int(f[7]), te=int(f[8]),
                       AS=int(tags.get("AS", 0)), fs=int(tags.get("fs", 0)), st=int(tags.get("st", 0)), identity=None)
            hits.append(cur)
        elif cur is not None and "\tmRNA\t" in line:
            m = re.search(r"Identity=([0-9.]+)", line)
            if m and cur["identity"] is None: cur["identity"] = float(m.group(1))
            m2 = re.search(r"Frameshift=(\d+)", line); m3 = re.search(r"StopCodon=(\d+)", line)
            if m2: cur["fs"] = max(cur["fs"], int(m2.group(1)))
            if m3: cur["st"] = max(cur["st"], int(m3.group(1)))
            cur = None
    return pd.DataFrame(hits)


def n_loci(h):
    if len(h) == 0: return 0
    h = h.sort_values(["target", "ts"]); k = 0; lt = None; le = -1
    for t, s, e in zip(h.target, h.ts, h.te):
        if t != lt or s > le: k += 1; lt = t; le = e
        else: le = max(le, e)
    return k


rows = []; hitrows = []
for d in sorted(glob.glob(os.path.join(MP, "*"))):
    lab = os.path.basename(d); gff = os.path.join(d, f"{lab}.all.gff")
    if not os.path.isfile(gff): continue
    H = read_hits(gff)
    if len(H) == 0:
        H = pd.DataFrame(columns=["query", "qlen", "qs", "qe", "strand", "target", "ts", "te", "AS", "fs", "st", "identity"])
    H["role"] = H["query"].str.split("|").str[-1]; H["og"] = H["query"].str.split("|").str[0]
    H["cov"] = (H.qe - H.qs) / H.qlen
    H["intact"] = (H["cov"] >= 0.8) & (H.fs == 0) & (H.st == 0)
    H["best_id"] = H.groupby("query").identity.transform("max")
    H.insert(0, "genome", lab); hitrows.append(H)
    for q, h in H.groupby("query") if len(H) else []:
        pass
    queries = sorted(set(H["query"]))
    allq = [l[1:].strip() for l in open(os.path.join(MP, f"queries_{lab}.faa")) if l.startswith(">") and ("posctl" in l or "negctl" in l)]
    for q in allq:
        h = H[H["query"] == q]
        role = q.split("|")[-1]
        r = dict(genome=lab, query=q, role=role, hits=len(h),
                 A=n_loci(h[h.intact]), B=n_loci(h[h["cov"] >= 0.5]),
                 C=n_loci(h[h.intact & (h.identity >= h.best_id - 0.10)]), D=n_loci(h[(h["cov"] >= 0.5) & (h.identity >= h.best_id - 0.10)]),
                 E=n_loci(h[h.intact & (h.identity >= 0.5)]),
                 best_identity=h.identity.max() if len(h) else None, best_cov=h["cov"].max() if len(h) else None)
        rows.append(r)
R = pd.DataFrame(rows)
R.to_csv(os.path.join(OUT, "B2_controls_per_protein_2026-12-02.tsv"), sep="\t", index=False, lineterminator="\n")
pd.concat(hitrows).to_csv(os.path.join(OUT, "B2_controls_hits_2026-12-02.tsv"), sep="\t", index=False, lineterminator="\n")
S = []
for (g, role), x in R.groupby(["genome", "role"]):
    s = dict(genome=g, role=role, proteins=len(x))
    for k in "ABCDE":
        s[f"{k}_exactly1"] = int((x[k] == 1).sum()); s[f"{k}_zero"] = int((x[k] == 0).sum()); s[f"{k}_extra_loci"] = int((x[k] - 1).clip(lower=0).sum())
    s["best_identity_median"] = x.best_identity.median()
    S.append(s)
S = pd.DataFrame(S)
S.to_csv(os.path.join(OUT, "B2_controls_summary_by_rule_2026-12-02.tsv"), sep="\t", index=False, lineterminator="\n")
pd.set_option("display.width", 250)
print(S.to_string())

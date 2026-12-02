"""L14 step 06 (2026-11-29): cost model of IQ-TREE ModelFinder (-mset LG,WAG,JTT) + 1000 UFBoot + 1000 SH-aLRT from the build-2 runs, and projections.
Data: every build-2 family folder (family_trees_rerun/families/<slug>/): .iqtree (sequences, sites, patterns, total CPU / wall, model) and, where present (local runs),
.log (threads, ModelFinder wall time, tree-search wall time); Galaxy runs: .iqtree only (+ job metrics for the 2 families of L14). Build-1 build.json: FAMSA time.
Fit: log(wall) and log(CPU) ~ log(n_seq) + log(patterns) (least squares, numpy), separately local (IQ-TREE 2.4.0, 2 threads) and all runs on CPU time.
Projections for the four L08 tree-input sets and reduced designs with assumed trimmed columns (stated in the output).
Outputs: ../RESULTS/COST_MODEL_build2_runs_2026-11-29.tsv (one row per run), ../RESULTS/COST_MODEL_fit_2026-11-29.json
usage: python l14_06_cost_model.py"""
import os, re, json, glob
import numpy as np
B2 = "F:/data/manuscript_ready/_gene_functional/_status_2026-10-31/family_trees_rerun/families"
B1 = "F:/data/gene_trees_loci_2026-10-30/families"
RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "RESULTS")

def num(rx, txt, f=float):
    m = re.search(rx, txt, re.M); return f(m.group(1)) if m else None

rows = []
for d in sorted(glob.glob(B2 + "/*/")):
    s = os.path.basename(d.rstrip("/\\")); ip = f"{d}{s}.iqtree"
    if not os.path.exists(ip):
        continue
    t = open(ip, encoding="utf-8", errors="replace").read()
    r = dict(slug=s, where="Galaxy IQ-TREE 3.1.3" if os.path.exists(f"{d}FROM_GALAXY.txt") else "local IQ-TREE 2.4.0",
             n_seq=num(r"Input data: (\d+) sequences", t, int), sites=num(r"sequences with (\d+) amino-acid sites", t, int),
             patterns=num(r"Number of distinct site patterns: (\d+)", t, int), model=(re.search(r"Best-fit model according to BIC: (\S+)", t) or [None, None])[1],
             cpu_s=num(r"Total CPU time used: ([0-9.]+) seconds", t), wall_s=num(r"Total wall-clock time used: ([0-9.]+) seconds", t))
    lp = f"{d}{s}.log"
    if os.path.exists(lp):
        L = open(lp, encoding="utf-8", errors="replace").read()
        r["threads"] = num(r"Kernel:.*?(\d+) threads", L, int)
        r["modelfinder_wall_s"] = num(r"Wall-clock time for ModelFinder: ([0-9.]+) seconds", L)
        r["modelfinder_cpu_s"] = num(r"CPU time for ModelFinder: ([0-9.]+) seconds", L)
        r["treesearch_wall_s"] = num(r"Wall-clock time used for tree search: ([0-9.]+) sec", L)
        r["treesearch_cpu_s"] = num(r"CPU time used for tree search: ([0-9.]+) sec", L)
    else:
        r["threads"] = 4 if r["where"].startswith("Galaxy") else None
    bj = f"{B1}/{s}/build.json"
    if os.path.exists(bj):
        j = json.load(open(bj)); r["famsa_s_build1"] = j.get("t_align_s"); r["n_seq_before_trim"] = j.get("n_seq"); r["aln_len"] = j.get("aln_len")
    rows.append(r)
cols = ["slug", "where", "threads", "n_seq", "n_seq_before_trim", "aln_len", "sites", "patterns", "model", "cpu_s", "wall_s", "modelfinder_wall_s", "modelfinder_cpu_s",
        "treesearch_wall_s", "treesearch_cpu_s", "famsa_s_build1"]
with open(os.path.join(RES, "COST_MODEL_build2_runs_2026-11-29.tsv"), "w", encoding="utf-8", newline="\n") as f:
    f.write("\t".join(cols) + "\n")
    for r in rows:
        f.write("\t".join("" if r.get(c) is None else str(r.get(c)) for c in cols) + "\n")

def fit(sel, y):
    X = np.array([[1, np.log(r["n_seq"]), np.log(r["patterns"])] for r in sel]); Y = np.log([r[y] for r in sel])
    b, *_ = np.linalg.lstsq(X, Y, rcond=None); res = Y - X @ b
    return dict(coef=b.tolist(), n=len(sel), rmse_log=float(np.sqrt(np.mean(res ** 2))), r2=float(1 - res.var() / Y.var()),
                n_range=[min(r["n_seq"] for r in sel), max(r["n_seq"] for r in sel)], pat_range=[min(r["patterns"] for r in sel), max(r["patterns"] for r in sel)])
ok = [r for r in rows if r["n_seq"] and r["patterns"] and r["wall_s"] and r["cpu_s"]]
loc = [r for r in ok if r["where"].startswith("local")]; gal = [r for r in ok if r["where"].startswith("Galaxy")]
F = {"local_wall_2threads": fit(loc, "wall_s"), "local_cpu": fit(loc, "cpu_s"), "galaxy_wall_4threads": fit(gal, "wall_s"), "all_cpu": fit(ok, "cpu_s"),
     "local_modelfinder_share_of_wall_median": float(np.median([r["modelfinder_wall_s"] / r["wall_s"] for r in loc if r.get("modelfinder_wall_s")])) if any(r.get("modelfinder_wall_s") for r in loc) else None}
# FAMSA time vs n (build 1)
fa = [r for r in rows if r.get("famsa_s_build1") and r.get("n_seq_before_trim")]
X = np.array([[1, np.log(r["n_seq_before_trim"]), np.log(r["aln_len"])] for r in fa]); Y = np.log([max(r["famsa_s_build1"], 0.1) for r in fa])
bf, *_ = np.linalg.lstsq(X, Y, rcond=None); F["famsa_fit"] = dict(coef=bf.tolist(), n=len(fa))

def pred(key, n, p):
    b = F[key]["coef"]; return float(np.exp(b[0] + b[1] * np.log(n) + b[2] * np.log(p)))
# designs: (label, n_seq, assumed trimmed columns)
D = {}
for fam, cols_lo, cols_hi in (("CTL", 298, 400), ("TRIM", 567, 700)):
    D[fam] = cols_lo, cols_hi
designs = [("CTL_17taxa as delivered", "CTL", 1333), ("CTL_13taxa as delivered", "CTL", 1046), ("TRIM_17taxa as delivered", "TRIM", 1872), ("TRIM_13taxa as delivered", "TRIM", 1374),
           ("CTL Gar/Mac eligible only (170 + 125)", "CTL", 295), ("TRIM build-2 size (455)", "TRIM", 455), ("CTL build-2 size (429)", "CTL", 429)]
P = []
for lab, fam, n in designs:
    for cols in D[fam]:
        P.append(dict(design=lab, n_seq=n, assumed_trimmed_columns=cols, local_wall_h_2threads=round(pred("local_wall_2threads", n, cols) / 3600, 1),
                      cpu_h=round(pred("all_cpu", n, cols) / 3600, 1), galaxy_wall_h_4threads=round(pred("galaxy_wall_4threads", n, cols) / 3600, 1)))
F["projections"] = P
json.dump(F, open(os.path.join(RES, "COST_MODEL_fit_2026-11-29.json"), "w"), indent=1)
print(json.dumps({k: v for k, v in F.items() if k != "projections"}, indent=1))
for p in P:
    print(p)
for r in rows:
    if r["slug"] in ("c_type_lectin_domain", "ubiquitin_protein_ligase_trim16_like", "cd209_antigen_like", "macrophage_mannose_receptor", "ubiquitin_protein_ligase_trim35_like", "histone", "zinc_finger", "trace_amine_associated_receptor"):
        print(r)
print("largest local runs:", sorted([(r["n_seq"], r["patterns"], round(r["wall_s"] / 3600, 2), r.get("modelfinder_wall_s")) for r in loc])[-6:])
print("galaxy runs:", sorted([(r["n_seq"], r["patterns"], round(r["wall_s"] / 3600, 2), round(r["cpu_s"] / 3600, 2)) for r in gal]))

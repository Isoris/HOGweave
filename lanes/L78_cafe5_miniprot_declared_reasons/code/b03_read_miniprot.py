"""L78 B2/B3: focus orthogroups, with the thresholds fixed from the controls (RESULTS\\B0_THRESHOLDS_fixed_from_controls_2026-12-02.md):
 counted hit = query coverage >= 0.50 and identity >= best identity of that query in that genome - 0.10 (rule D)
 locus = overlapping counted hits of one orthogroup on one target sequence (either strand); non-overlapping copies stay separate
 intact locus = >= 1 counted hit with coverage >= 0.80, no frameshift, no in-frame stop
 annotated locus = holds the best genome-wide hit of a protein of the target's own proteome in that orthogroup
 flags: locus span > 20 kb; (Gar / Mac) overlaps >= 2 annotated genes; overlaps an annotated gene of ANOTHER orthogroup
outputs RESULTS\\B_miniprot\\B2_counts_per_genome_orthogroup_2026-12-02.tsv, B2_loci_2026-12-02.tsv
usage: python b03_read_miniprot.py   (light)
"""
import os, re, glob
import pandas as pd
LANE = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L78_cafe5_miniprot_declared_reasons"
MP = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L78_2026-12-02\miniprot"
RES = os.path.join(LANE, "RESULTS", "B_miniprot"); os.makedirs(RES, exist_ok=True)
E5 = r"F:\data\Siluriformes_comparative_v1.0\_orthogroup_discovery_2026-10-29\E5_tandem_arrays"
OG = r"D:\_WL_orthofinder_17sp_rerun_2026-12-01\galaxy_of17_v255\orthogroups2.tsv"
GS = {"Gar": "Clarias_gariepinus", "Mac": "Clarias_macrocephalus", "C_fuscus": "Clarias_fuscus", "C_apus": "Channallabes_apus",
      "I_punctatus": "Ictalurus_punctatus", "I_furcatus": "Ictalurus_furcatus", "A_melas": "Ameiurus_melas",
      "S_aristotelis": "Silurus_aristotelis", "S_meridionalis": "Silurus_meridionalis", "T_fulvidraco": "Tachysurus_fulvidraco",
      "T_vachellii": "Tachysurus_vachellii", "H_wyckioides": "Hemibagrus_wyckioides", "P_hypophthalmus": "Pangasianodon_hypophthalmus"}
CLA = {"Channallabes_apus", "Clarias_dussumieri", "Clarias_fuscus", "Clarias_gariepinus", "Clarias_macrocephalus"}
og = pd.read_csv(OG, sep="\t", dtype=str).fillna("").set_index("Orthogroup")


def read_hits(gff):
    hits = []; cur = None
    for line in open(gff):
        if line.startswith("##PAF"):
            f = line.rstrip("\n").split("\t")[1:]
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


def merge(h):
    h = h.sort_values(["target", "ts"]).copy(); lid = []; k = -1; lt = None; le = -1
    for t, s, e in zip(h.target, h.ts, h.te):
        if t != lt or s > le: k += 1; lt = t; le = e
        else: le = max(le, e)
        lid.append(k)
    h["locus"] = lid
    return h


def genes(label):
    f = os.path.join(E5, f"genes_context_{label}.tsv")
    if not os.path.exists(f): return None
    g = pd.read_csv(f, sep="\t", usecols=["id", "chrom", "start", "end", "product", "og"])
    g["lg"] = g.chrom.str.extract(r"LG(\d+)")[0].astype(float)
    return g


rows = []; locrows = []
for d in sorted(glob.glob(os.path.join(MP, "*"))):
    lab = os.path.basename(d); gff = os.path.join(d, f"{lab}.all.gff")
    if lab not in GS or not os.path.isfile(gff): continue
    if "finished " + lab not in open(os.path.join(LANE, "logs", f"b02_miniprot_{lab}.log")).read():
        continue  # trust only finished genomes
    sp = GS[lab]
    H = read_hits(gff)
    H[["og", "qsp", "qid", "role"]] = H["query"].str.split("|", expand=True)
    H = H[H.role == "member"].copy()
    H["cov"] = (H.qe - H.qs) / H.qlen
    H["best_id"] = H.groupby("query").identity.transform("max")
    own_best = H[H.qsp == sp].sort_values("AS", ascending=False).drop_duplicates("qid")
    C = H[(H["cov"] >= 0.5) & (H.identity >= H.best_id - 0.10)].copy()
    C["intact"] = (C["cov"] >= 0.8) & (C.fs == 0) & (C.st == 0)
    AG = genes(lab) if lab in ("Gar", "Mac") else None
    for o in og.index.intersection(sorted(set(H.og))):
        c = merge(C[C.og == o]) if (C.og == o).any() else pd.DataFrame(columns=list(C.columns) + ["locus"])
        own = own_best[own_best.og == o][["qid", "target", "ts", "te"]]
        annl = set(c.merge(own, on=["qid", "target", "ts", "te"]).locus) if len(c) else set()
        own_lost = len(own) - len(own.merge(c[["qid", "target", "ts", "te"]], on=["qid", "target", "ts", "te"])) if len(c) else len(own)
        L = c.sort_values("AS", ascending=False).groupby("locus").agg(
            target=("target", "first"), start=("ts", "min"), end=("te", "max"), strand=("strand", "first"), best_query=("query", "first"),
            best_cov=("cov", "max"), best_identity=("identity", "max"), intact=("intact", "any"), n_queries=("qid", "nunique"),
            from_clariid_query=("qsp", lambda x: any(s in CLA for s in x)), from_other_query=("qsp", lambda x: any(s not in CLA for s in x))
        ).reset_index() if len(c) else pd.DataFrame(columns=["locus", "target", "start", "end", "intact"])
        # added after the first output (near-identical copies share one best hit): one-to-one assignment of own proteins to loci
        # where the own protein aligns with identity >= 0.98 and coverage >= 0.90 (maximum bipartite matching)
        cand = {}
        if len(c):
            oh = c[(c.qsp == sp) & (c.identity >= 0.98) & (c["cov"] >= 0.90)]
            for q, x in oh.groupby("qid"): cand[q] = set(x.locus)
        match = {}
        def aug(q, seen):
            for l in cand[q]:
                if l in seen: continue
                seen.add(l)
                if l not in match or aug(match[l], seen):
                    match[l] = q; return True
            return False
        for q in cand: aug(q, set())
        any_own = set().union(*cand.values()) if cand else set()
        if len(L):
            L["annotated"] = L.locus.isin(annl)
            L["annotated_matched"] = L.locus.isin(set(match))
            L["own_protein_ge98"] = L.locus.isin(any_own)
            L["span_kb"] = (L.end - L.start) / 1000
            L["flag_span_gt20kb"] = L.span_kb > 20
            L["genes_overlapped"] = ""; L["genes_overlapped_og"] = ""; L["n_genes_overlapped"] = 0
            if AG is not None:
                for i, r in L.iterrows():
                    m = re.search(r"LG_?(\d+)", str(r.target))
                    if not m: continue
                    gg = AG[(AG.lg == float(m.group(1))) & (AG.start <= r.end) & (AG.end >= r.start)]
                    L.at[i, "n_genes_overlapped"] = len(gg)
                    L.at[i, "genes_overlapped"] = ";".join(gg.id); L.at[i, "genes_overlapped_og"] = ";".join(gg.og.astype(str))
            L.insert(0, "genome", lab); L.insert(1, "orthogroup", o)
            locrows.append(L)
        n_ann = len([x for x in og.loc[o, sp].split(",") if x.strip()])
        new = L[~L.annotated] if len(L) else L
        rows.append(dict(genome=lab, species=sp, clariid=sp in CLA, orthogroup=o, annotated_members=n_ann,
                         loci=len(L), loci_intact=int(L.intact.sum()) if len(L) else 0,
                         annotated_loci_found=int(L.annotated.sum()) if len(L) else 0,
                         own_members_whose_best_hit_failed_rule=own_lost,
                         new_loci=len(new), new_loci_intact=int(new.intact.sum()) if len(new) else 0,
                         annotated_loci_matched=len(match),
                         loci_best_identity_ge070=int((L.best_identity >= 0.70).sum()) if len(L) else 0,
                         loci_best_identity_lt070=int((L.best_identity < 0.70).sum()) if len(L) else 0,
                         loci_without_own_protein_ge98=int((~L.own_protein_ge98).sum()) if len(L) else 0,
                         loci_without_own_protein_ge98_intact=int(((~L.own_protein_ge98) & L.intact).sum()) if len(L) else 0,
                         new_loci_overlapping_other_annotated_gene=(int(((new.n_genes_overlapped > 0)).sum()) if (AG is not None and len(new)) else ""),
                         loci_flag_span_gt20kb=int(L.flag_span_gt20kb.sum()) if len(L) else 0,
                         loci_overlapping_ge2_annotated_genes=(int((L.n_genes_overlapped >= 2).sum()) if (AG is not None and len(L)) else "")))
Cn = pd.DataFrame(rows)
Cn.to_csv(os.path.join(RES, "B2_counts_per_genome_orthogroup_2026-12-02.tsv"), sep="\t", index=False, lineterminator="\n")
pd.concat(locrows).to_csv(os.path.join(RES, "B2_loci_2026-12-02.tsv"), sep="\t", index=False, lineterminator="\n")
W = Cn.pivot_table(index="orthogroup", columns="genome", values=["annotated_members", "loci", "loci_intact", "new_loci"], aggfunc="first")
W.to_csv(os.path.join(RES, "B3_focus_wide_2026-12-02.tsv"), sep="\t", lineterminator="\n")
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(Cn.to_string())

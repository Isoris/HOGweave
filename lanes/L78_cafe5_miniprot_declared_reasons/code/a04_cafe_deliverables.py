"""L78 deliverables for the gene-family workflow ("plug cafe", author 2 Dec): tables only.
 RESULTS\\CAFE_branch_changes_2026-12-02.tsv     per run x branch: node id, name / clade, expanded / contracted (all inferred changes),
                                                 significant expanded / contracted (family-wide P < 0.05 and BH q < 0.05 of the branch P over
                                                 ALL families of the run), lambda, epsilon, -lnL, tree file + how it is ultrametric, filters
 RESULTS\\CAFE_family_table_2026-12-02.tsv        one row per orthogroup (22,523): counts (17), in which run inputs, per run family P and
                                                 change / branch P / q on: Clariidae stem (= branch above the common ancestor of Gar and Mac),
                                                 Gar tip, Mac tip (tips: NOT interpreted, project rule); + JOIN columns (c02) + miniprot flags (b03)
 RESULTS\\PLOTREADY_CAFE_tree_2026-12-02.tsv      per run: node, parent, branch length, name, n expanded / contracted / significant each
 RESULTS\\PLOTREADY_CAFE_top_families_2026-12-02.tsv  <= 30 orthogroups with the strongest supported change on the Clariidae stem
                                                 (rule of A0) + myoglobin-like and the strongest-contraction rows marked
usage: python a04_cafe_deliverables.py   (light)
"""
import os, re, glob, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import l78tree as T

LANE = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L78_cafe5_miniprot_declared_reasons"
RES = os.path.join(LANE, "RESULTS")
CAFE = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L78_2026-12-02\cafe"
INP = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L78_2026-12-02\cafe_inputs"
DATE = "2026-12-02"
TREE_DESC = {
    "t1": "tree 1 = WL41 LSD2 v2.4.4 dated tree of record (IQ-TREE LG+R3 17-taxon AA supermatrix tree rooted on T. rosablanca; calibrations "
          "Kappas et al. 2016: root 113.95-143.98 Ma, Ictalurus+Cranoglanis 63-71.58 Ma, crown Siluroidei <= 110.43 Ma; times in Ma); "
          "Cranoglanis pruned; C. dussumieri grafted at the midpoint of the branch Clariidae crown -> (C. gariepinus + Ch. apus) (STAG "
          "topology; age 34.86 Ma, not dated); zero-length branch above Neoarius+Plotosus set to 0.5 Ma; tips Gar / Mac = fClaHyb haplotypes "
          "placed at the C. gariepinus / C. macrocephalus tips of the record tree",
    "t2": "tree 2 = OrthoFinder STAG species tree (rerun galaxy_of17_v255) rerooted on T. rosablanca (midpoint of its branch), made "
          "ultrametric by mean path length (Britton et al. 2002) with the root set to 143.98 (= tree 1 root): RELATIVE times, different "
          "topology for Plotosus and Silurus",
}
SET_DESC = {"17": "17 OrthoFinder proteomes", "16": "17 minus T. rosablanca (projected)", "13": "17 minus 4 projected proteomes (C. apus, "
            "C. dussumieri, P. lineatus, T. rosablanca)", "12": "13 minus Mac LiftOn: one proteome per annotation source (Clariidae = Gar LiftOn of "
            "C. gariepinus RefSeq + C. fuscus GWH maker)", "17x": "17, crown-Siluroidei presence filter (record only; CAFE5 root filter applies)"}
ANNOT = ("annotated genes counted from OrthoFinder memberships; annotation sources: Gar / Mac = fClaHyb LiftOn of C. gariepinus RefSeq "
         "GCF_024256425.1; C. apus, C. dussumieri = miniprot projection of C. gariepinus RefSeq; C. fuscus = GWH GWHBKKP00000000 (maker); "
         "P. lineatus = miniprot projection of N. graeffei RefSeq; T. rosablanca = miniprot projection of I. punctatus RefSeq; A. melas, "
         "H. wyckioides, S. meridionalis = GenBank; the other 7 = RefSeq")
filt = pd.read_csv(os.path.join(RES, "A1_inputs", "A2_filters_per_set_2026-12-02.tsv"), sep="\t", dtype=str).set_index("set")


def bh(p):
    p = np.asarray(p, float); n = len(p)
    o = np.argsort(p); r = np.empty(n); r[o] = np.arange(1, n + 1)
    q = p * n / r
    qs = np.minimum.accumulate(q[o][::-1])[::-1]
    out = np.empty(n); out[o] = np.minimum(qs, 1.0)
    return out


def asr_nodes(path):
    txt = open(path).read()
    nw = re.search(r"TREE\s+\S+\s*=\s*(\(.*?;)", txt).group(1)
    t = T.parse(re.sub(r"(<\d+>)\*?_[0-9]+", r"\1", nw))
    rows = []
    for n in t.nodes():
        nid = re.search(r"<\d+>", n.name).group(0)
        tips = sorted(re.sub(r"<\d+>$", "", x.name) for x in n.tips())
        name = re.sub(r"<\d+>$", "", n.name) if n.is_tip() else ""
        par = re.search(r"<\d+>", n.parent.name).group(0) if n.parent is not None else ""
        rows.append(dict(node=nid, parent=par, branch_length=n.length if n.parent is not None else 0.0, name=name, tips=";".join(tips),
                         n_tips=len(tips), is_tip=n.is_tip()))
    return pd.DataFrame(rows)


def clade_name(tips):
    s = set(tips.split(";"))
    CLA = {"Channallabes_apus", "Clarias_dussumieri", "Clarias_fuscus", "Clarias_gariepinus", "Clarias_macrocephalus"}
    names = [("Clariidae", CLA), ("Ictaluridae", {"Ictalurus_furcatus", "Ictalurus_punctatus", "Ameiurus_melas"}),
             ("Bagridae", {"Tachysurus_fulvidraco", "Tachysurus_vachellii", "Hemibagrus_wyckioides"}),
             ("Siluridae", {"Silurus_aristotelis", "Silurus_meridionalis"}), ("Tachysurus", {"Tachysurus_fulvidraco", "Tachysurus_vachellii"}),
             ("Ictalurus", {"Ictalurus_furcatus", "Ictalurus_punctatus"})]
    for nm, st in names:
        if s == (st & s) and len(st & s) >= 2 and s == st & s and (st & s) == s:
            pass
    for nm, st in names:
        present = s & st
        if s == present and len(s) == len(st):
            return nm + " (stem)"
    sub = s & CLA
    if s <= CLA and len(s) >= 2:
        return "Clariidae subclade (" + ", ".join(x.split("_")[1] for x in sorted(s)) + ")"
    if CLA & s and not (s <= CLA) and CLA <= s:
        return "clade of " + str(len(s)) + " incl. Clariidae"
    return "clade of " + str(len(s)) + " tips"


runs = [os.path.basename(d) for d in sorted(glob.glob(os.path.join(CAFE, "*"))) if os.path.exists(os.path.join(d, ".done"))
        and not os.path.basename(d).startswith("test") and not os.path.exists(os.path.join(d, ".estimation_only"))]
BR = []; TREE = []; FAM = {}
for rid in runs:
    d = os.path.join(CAFE, rid)
    for res in glob.glob(os.path.join(d, "*_results.txt")):
        M = os.path.basename(res).replace("_results.txt", "")
        if M.endswith("_family") or M.endswith("_clade"):
            continue
        txt = open(res).read()
        g = lambda pat: (re.search(pat, txt).group(1) if re.search(pat, txt) else "")
        lam = g(r"Lambda:\s*([-0-9.eE+]+)"); eps = g(r"Epsilon:\s*([-0-9.eE+]+)"); lnl = g(r"\(-lnL\):\s*([-0-9.eE+]+)")
        alpha = g(r"Alpha:\s*([-0-9.eE+]+)")
        so = open(os.path.join(d, "stdout.txt")).read()
        m = re.search(r"Filtering families not present at the root from: (\d+) to (\d+)", so)
        args = re.search(r"Command line: .*?cafe5 (.*?) -c 1", so).group(1)
        tfile = re.search(r"-t (\S+)", args).group(1); ifile = re.search(r"-i (\S+)", args).group(1)
        tk = re.search(r"tree_(t\d)_(\w+)\.nwk", tfile); tkey, skey = tk.group(1), tk.group(2)
        iset = re.search(r"counts_(\w+?)_small", ifile).group(1)
        fl = filt.loc[iset] if iset in filt.index else None
        fam = pd.read_csv(os.path.join(d, f"{M}_family_results.txt"), sep="\t")
        fam.columns = ["FamilyID", "family_P"] + list(fam.columns[2:])
        fam = fam.set_index("FamilyID")
        bp = pd.read_csv(os.path.join(d, f"{M}_branch_probabilities.tab"), sep="\t"); bp = bp.rename(columns={bp.columns[0]: "FamilyID"}).set_index("FamilyID")
        ch = pd.read_csv(os.path.join(d, f"{M}_change.tab"), sep="\t"); ch = ch.rename(columns={ch.columns[0]: "FamilyID"}).set_index("FamilyID")
        nodes = asr_nodes(os.path.join(d, f"{M}_asr.tre"))
        colmap = {}
        for c in ch.columns:
            colmap[re.search(r"<\d+>", c).group(0)] = c
        fp = fam.family_P.astype(float)
        famrec = {}
        for r in nodes.itertuples():
            if r.parent == "":
                continue
            c = colmap.get(r.node)
            chg = pd.to_numeric(ch[c].astype(str).str.replace("+", "", regex=False), errors="coerce").reindex(fam.index)
            p = pd.to_numeric(bp[c], errors="coerce").reindex(fam.index) if c in bp.columns else pd.Series(np.nan, index=fam.index)
            p_eff = p.where(fp < 0.05).fillna(1.0)
            q = pd.Series(bh(p_eff.values), index=fam.index)
            sig = (fp < 0.05) & (q < 0.05)
            label = r.name if r.is_tip else clade_name(r.tips)
            BR.append(dict(run=rid, model=M, taxon_set=SET_DESC.get(skey, skey) if iset != "16" else SET_DESC["16"],
                           input_counts=ifile, tree_file=tfile, tree_method=TREE_DESC[tkey], node=r.node, parent=r.parent,
                           branch_name=label, tips=r.tips, is_tip=r.is_tip, tip_interpreted=("no (Gar / Mac haplotype tip: project rule)" if r.name in ("Clarias_gariepinus", "Clarias_macrocephalus") else ("no (tip)" if r.is_tip else "yes")),
                           branch_length=round(r.branch_length, 4), families_tested=len(fam),
                           n_expanded=int((chg > 0).sum()), n_contracted=int((chg < 0).sum()),
                           n_sig_expanded=int((sig & (chg > 0)).sum()), n_sig_contracted=int((sig & (chg < 0)).sum()),
                           lambda_=lam, epsilon=eps, gamma_alpha=alpha, minus_lnL=lnl,
                           families_in_input=(m.group(1) if m else ""), families_after_cafe_root_filter=(m.group(2) if m else ""),
                           orthogroups_total=22523,
                           dropped_no_gene_in_set=(fl["no_gene_in_set"] if fl is not None else ""),
                           dropped_not_both_root_sides_L78=(fl["dropped_not_on_both_root_sides"] if fl is not None else ""),
                           dropped_spread_ge100_large=(fl["large_spread_ge100"] if fl is not None else ""),
                           counts_source=ANNOT))
            TREE.append(dict(run=rid, model=M, node=r.node, parent=r.parent, branch_length=round(r.branch_length, 4), name=label,
                             is_tip=r.is_tip, n_expanded=int((chg > 0).sum()), n_contracted=int((chg < 0).sum()),
                             n_sig_expanded=int((sig & (chg > 0)).sum()), n_sig_contracted=int((sig & (chg < 0)).sum())))
            key = None
            if r.name == "Clarias_gariepinus": key = "Gar_tip"
            elif r.name == "Clarias_macrocephalus": key = "Mac_tip"
            else:
                tp = set(r.tips.split(";"))
                cl = {"Clarias_gariepinus", "Clarias_fuscus"} | ({"Clarias_macrocephalus"} if "Clarias_macrocephalus" in nodes.tips.iloc[0] else set())
                allcla = {x for x in nodes[nodes.is_tip].name if x in ("Channallabes_apus", "Clarias_dussumieri", "Clarias_fuscus", "Clarias_gariepinus", "Clarias_macrocephalus")}
                if tp == allcla: key = "Clariidae_stem"
            if key:
                famrec[key] = pd.DataFrame({f"{rid}|{key}|change": chg, f"{rid}|{key}|branch_P": p, f"{rid}|{key}|q": q})
        F = pd.DataFrame({f"{rid}|family_P": fp, f"{rid}|lambda": lam})
        for k, v in famrec.items():
            F = F.join(v)
        FAM[rid] = F
B = pd.DataFrame(BR)
B.to_csv(os.path.join(RES, f"CAFE_branch_changes_{DATE}.tsv"), sep="\t", index=False, lineterminator="\n")
pd.DataFrame(TREE).to_csv(os.path.join(RES, f"PLOTREADY_CAFE_tree_{DATE}.tsv"), sep="\t", index=False, lineterminator="\n")
print(B[B.branch_name.str.contains("Clariidae|Ictaluridae|Bagridae|Siluridae")][["run", "node", "branch_name", "families_tested", "n_expanded",
      "n_contracted", "n_sig_expanded", "n_sig_contracted", "lambda_", "epsilon", "minus_lnL"]].to_string())

cnt = pd.read_csv(os.path.join(INP, "counts_17_all.tsv"), sep="\t").rename(columns={"Orthogroup": "orthogroup"}).set_index("orthogroup")
cnt.columns = ["count_" + c for c in cnt.columns]
FT = cnt.copy()
for rid, F in FAM.items():
    FT[f"{rid}|tested"] = FT.index.isin(F.index)
    FT = FT.join(F)
J = pd.read_csv(os.path.join(RES, "JOIN_orthogroup_workflow_2026-12-02.tsv"), sep="\t").set_index("orthogroup")
FT = FT.join(J)
mp = os.path.join(RES, "B_miniprot", "B2_counts_per_genome_orthogroup_2026-12-02.tsv")
if os.path.exists(mp):
    C = pd.read_csv(mp, sep="\t")
    for v in ("annotated_members", "loci", "loci_intact", "annotated_loci_matched", "loci_without_own_protein_ge98"):
        piv = C.pivot_table(index="orthogroup", columns="genome", values=v, aggfunc="first")
        piv.columns = [f"miniprot_{v}_{g}" for g in piv.columns]
        FT = FT.join(piv)
    FT["miniprot_rule"] = ""
    FT.loc[FT.index.isin(C.orthogroup), "miniprot_rule"] = ("locus = overlapping hits with query coverage >= 0.50 and identity >= best "
        "identity of that query in that genome - 0.10 (B0_THRESHOLDS); intact = coverage >= 0.80, no frameshift / stop")
    FT["miniprot_checked"] = FT.index.isin(C.orthogroup)
else:
    FT["miniprot_checked"] = False
FT["tip_columns_note"] = "Gar_tip / Mac_tip = haplotype tip branches: reported, never interpreted (no direction between haplotypes)"
FT["counts_note"] = "annotated genes (OrthoFinder memberships); supported change = change in gene count under the CAFE5 birth-death model; no claim of adaptive expansion"
FT.reset_index().to_csv(os.path.join(RES, f"CAFE_family_table_{DATE}.tsv"), sep="\t", index=False, lineterminator="\n")
print("family table rows", len(FT), "cols", FT.shape[1])

# ---- top families on the Clariidae stem (rule of A0: same sign + family P < 0.05 + q < 0.05 in base S17/S16 and base S12 on both trees)
RULE = [("base_t1_17", "base_t1_16"), ("base_t1_12", None), ("base_t2_17", "base_t2_16"), ("base_t2_12", None)]
def val(og, run, fb, what):
    for r in (run, fb):
        if r is None: continue
        c = f"{r}|Clariidae_stem|{what}"
        if c in FT.columns and FT.at[og, f"{r}|tested"]:
            return FT.at[og, c], r
    return np.nan, None
rows = []
for og in FT.index:
    vals = []
    for run, fb in RULE:
        ch, used = val(og, run, fb, "change"); q, _ = val(og, run, fb, "q")
        fpv = FT.at[og, f"{used}|family_P"] if used else np.nan
        vals.append((ch, q, fpv, used))
    if all(v[3] is None for v in vals):
        continue
    signs = [np.sign(v[0]) if pd.notna(v[0]) else 0 for v in vals]
    ok = all(v[3] is not None and pd.notna(v[1]) and v[1] < 0.05 and v[2] < 0.05 for v in vals) and len(set(signs)) == 1 and signs[0] != 0
    rows.append(dict(orthogroup=og, rule_runs_available=sum(v[3] is not None for v in vals), supported=ok,
                     direction=("expansion" if signs[0] > 0 else "contraction") if ok else "",
                     change_primary=vals[0][0], q_primary=vals[0][1], run_primary=vals[0][3],
                     max_q_rule_runs=max((v[1] if (v[3] is not None and pd.notna(v[1]) and v[2] < 0.05) else 1.0) for v in vals),
                     changes_rule_runs=";".join(f"{v[3]}:{v[0]:+.0f} (famP {v[2]:.2g}, q {v[1]:.2g})" if v[3] else "absent" for v in vals)))
R = pd.DataFrame(rows).set_index("orthogroup")
R.to_csv(os.path.join(RES, f"A4_rule_all_orthogroups_Clariidae_stem_{DATE}.tsv"), sep="\t", lineterminator="\n")
sup = R[R.supported].copy(); sup["abs"] = sup.change_primary.abs()
top = sup.sort_values("abs", ascending=False).head(30)
con = R[R.supported & (R.direction == "contraction")].sort_values("change_primary")
strongest_con = con.index[0] if len(con) else None
closest = []
if strongest_con is None:  # no supported contraction: add the closest by the rule (smallest max q) and the largest decrease
    dec = R[(R.change_primary < 0) & (R.rule_runs_available == 4)]
    closest = list(dict.fromkeys([dec.sort_values(["max_q_rule_runs", "change_primary"]).index[0], dec.sort_values("change_primary").index[0]]))
extra = [x for x in ["OG0000091", strongest_con] + closest if x and x not in top.index]
top = pd.concat([top, R.loc[extra]]) if extra else top
TOP = top.join(FT[[c for c in FT.columns if c.startswith("count_")] + list(J.columns)])
TOP["mark"] = ""
if "OG0000091" in TOP.index: TOP.at["OG0000091", "mark"] = "R1 myoglobin-like"
if strongest_con: TOP.at[strongest_con, "mark"] = (TOP.at[strongest_con, "mark"] + " R2 strongest supported contraction").strip()
for i, x in enumerate(closest):
    TOP.at[x, "mark"] = ("R2 NOT SUPPORTED: closest contraction by the rule" if i == 0 else "R2 NOT SUPPORTED: largest decrease") + \
        (" + largest decrease" if (i == 0 and len(closest) == 1) else "")
TOP.reset_index().to_csv(os.path.join(RES, f"PLOTREADY_CAFE_top_families_{DATE}.tsv"), sep="\t", index=False, lineterminator="\n")
print("supported on Clariidae stem:", int(R.supported.sum()), "expansions", int((R.direction == "expansion").sum()), "contractions",
      int((R.direction == "contraction").sum()), "; strongest contraction:", strongest_con)
print(R.sort_values("max_q_rule_runs").head(25).to_string())
print(R[R.change_primary < 0].sort_values(["max_q_rule_runs", "change_primary"]).head(15).to_string())

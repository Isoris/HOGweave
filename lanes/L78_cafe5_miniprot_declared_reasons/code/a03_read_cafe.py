"""L78 A4: read CAFE5 5.1.0 outputs of every finished run; per-run model table; per family x focal branch table
(change, branch P, BH q per branch over all families of the run, family-wide P); Clariidae-stem counts; NEG- clades; focus OGs;
pre-stated rule (RESULTS\\A0_RULES_fixed_before_runs_2026-12-02.md).
usage: python a03_read_cafe.py   (light: < 300 MB)
"""
import os, re, glob, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import l78tree as T

LANE = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L78_cafe5_miniprot_declared_reasons"
RES = os.path.join(LANE, "RESULTS", "A4_cafe")
os.makedirs(RES, exist_ok=True)
CAFE = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L78_2026-12-02\cafe"
INP = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L78_2026-12-02\cafe_inputs"
CLA = ["Channallabes_apus", "Clarias_dussumieri", "Clarias_fuscus", "Clarias_gariepinus", "Clarias_macrocephalus"]
FOCAL = {  # branch name -> tip set whose MRCA's stem is the branch
    "Clariidae_stem": CLA,
    "Gar_apus_duss_stem": ["Clarias_gariepinus", "Channallabes_apus", "Clarias_dussumieri"],
    "Gar_apus_stem": ["Clarias_gariepinus", "Channallabes_apus"],
    "fuscus_Mac_stem": ["Clarias_fuscus", "Clarias_macrocephalus"],
    "NEG_Ictaluridae_stem": ["Ictalurus_furcatus", "Ictalurus_punctatus", "Ameiurus_melas"],
    "NEG_Bagridae_stem": ["Tachysurus_fulvidraco", "Tachysurus_vachellii", "Hemibagrus_wyckioides"],
    "NEG_Siluridae_stem": ["Silurus_aristotelis", "Silurus_meridionalis"],
}
FOCUS = {"OG0000091": "myoglobin-like (R1)", "OG0000528": "caspase-6-like (R2 count rule)", "OG0000581": "CFAP57-like (R2 count rule)",
         "OG0000992": "LOC100001422 homolog (R2 count rule)", "OG0001216": "eif3ea (R2 count rule)",
         "OG0001220": "guanylate cyclase activator 1C (R2 count rule)", "OG0001221": "ankmy2a (R2 count rule)",
         "OG0001259": "ribosomal protein L19 (R2 count rule)", "OG0001334": "beta-carotene oxygenase 2a (R2 count rule)",
         "OG0002268": "no Gar gene (R2 count rule)", "OG0000103": "best contraction of the stored custom test (L77)",
         "OG0000010": "TRIM16-like", "OG0000412": "NLR (Gar-only OG)", "OG0000177": "NLR (Mac + outgroups OG)",
         "OG0000013": "lectin domain (L01 label)", "OG0000031": "lectin domain (L01 label)", "OG0000038": "lectin domain (L01 label)",
         "OG0000112": "lectin domain (L01 label)", "OG0000129": "lectin domain (L01 label)", "OG0000405": "lectin domain (L01 label)",
         "OG0000868": "lectin domain (L01 label)"}


def bh(p):
    p = np.asarray(p, float); n = len(p)
    o = np.argsort(p); r = np.empty(n); r[o] = np.arange(1, n + 1)
    q = p * n / r
    qs = np.minimum.accumulate(q[o][::-1])[::-1]
    out = np.empty(n); out[o] = np.minimum(qs, 1.0)
    return out


def node_ids(asr):
    """map focal branch -> CAFE node label '<k>' using the first tree of *_asr.tre"""
    txt = open(asr).read()
    m = re.search(r"TREE\s+\S+\s*=\s*(\(.*?;)", txt)
    nw = m.group(1)
    # labels like Name<3>*_12 or <18>_5 : keep Name<k> / <k>
    nw2 = re.sub(r"(<\d+>)\*?_[0-9]+", r"\1", nw)
    t = T.parse(nw2)
    tipname = {}
    for x in t.tips():
        tipname[x.name] = re.sub(r"<\d+>$", "", x.name)
    names = {tipname[x.name] for x in t.tips()}
    ids = {}
    for b, tips in FOCAL.items():
        ts = [s for s in tips if s in names]
        if len(ts) < 2:
            continue
        # MRCA must contain exactly the clade's tips present in the set
        best = None
        for n in t.nodes():
            tn = {tipname[x.name] for x in n.tips()}
            if set(ts) <= tn and (best is None or len(tn) < len(best[1])):
                best = (n, tn)
        if best[1] != set(ts):
            ids[b] = None  # not a clade in this tree
            continue
        ids[b] = re.search(r"<\d+>", best[0].name).group(0)
    return ids


runs = []
for d in sorted(glob.glob(os.path.join(CAFE, "*"))):
    rid = os.path.basename(d)
    if rid.startswith("test") or not os.path.exists(os.path.join(d, ".done")):
        continue
    for res in glob.glob(os.path.join(d, "*_results.txt")):
        model = os.path.basename(res).replace("_results.txt", "")
        if model.endswith("_family") or model.endswith("_clade"):
            continue
        txt = open(res).read()
        g = lambda pat: (re.search(pat, txt).group(1) if re.search(pat, txt) else "")
        runs.append(dict(run=rid, model=model, lnL=g(r"\(-lnL\):\s*([-0-9.eE+]+)"), lambda_=g(r"Lambda:\s*([-0-9.eE+]+)"),
                         epsilon=g(r"Epsilon:\s*([-0-9.eE+]+)"), alpha=g(r"Alpha:\s*([-0-9.eE+]+)"),
                         results_text=txt.replace("\n", " | ")[:400]))
mt = pd.DataFrame(runs)
mt.to_csv(os.path.join(RES, "A3_runs_models_2026-12-02.tsv"), sep="\t", index=False, lineterminator="\n")
print(mt.to_string())

per = []
summ = []
for r in runs:
    d = os.path.join(CAFE, r["run"]); M = r["model"]
    fam = pd.read_csv(os.path.join(d, f"{M}_family_results.txt"), sep="\t")
    fam.columns = ["FamilyID", "family_P", "sig"][:len(fam.columns)] + list(fam.columns[3:])
    bp = pd.read_csv(os.path.join(d, f"{M}_branch_probabilities.tab"), sep="\t")
    bp = bp.rename(columns={bp.columns[0]: "FamilyID"})
    ch = pd.read_csv(os.path.join(d, f"{M}_change.tab"), sep="\t")
    ch = ch.rename(columns={ch.columns[0]: "FamilyID"})
    ct = pd.read_csv(os.path.join(d, f"{M}_count.tab"), sep="\t")
    ct = ct.rename(columns={ct.columns[0]: "FamilyID"})
    ids = node_ids(os.path.join(d, f"{M}_asr.tre"))
    fam = fam.set_index("FamilyID")
    for b, nid in ids.items():
        if nid is None:
            continue
        col = [c for c in bp.columns if c.endswith(nid) and not re.search(r"[A-Za-z]" + re.escape(nid) + "$", c)]
        col = [c for c in bp.columns if c == nid] or col
        if not col:
            continue
        c = col[0]
        # CAFE5 writes branch P only for families with family-wide P < 0.05: the BH denominator is EVERY family of the run
        # (family_results), the others enter with P = 1
        p = pd.to_numeric(bp.set_index("FamilyID")[c], errors="coerce").reindex(fam.index)
        fp = fam["family_P"].reindex(p.index).astype(float)
        p_eff = p.where(fp < 0.05).fillna(1.0)
        q = pd.Series(bh(p_eff.values), index=p.index)
        chg = pd.to_numeric(ch.set_index("FamilyID")[c].astype(str).str.replace("+", "", regex=False), errors="coerce")
        cnt_node = pd.to_numeric(ct.set_index("FamilyID")[c], errors="coerce")
        df = pd.DataFrame({"run": r["run"], "model": M, "branch": b, "cafe_node": nid, "family_P": fp, "branch_P": p,
                           "branch_q": q, "change": chg.reindex(p.index), "count_at_node": cnt_node.reindex(p.index)})
        df.index.name = "FamilyID"
        df = df.reset_index()
        sig = df[(df.family_P < 0.05) & (df.branch_q < 0.05)]
        summ.append(dict(run=r["run"], model=M, branch=b, cafe_node=nid, families=len(df),
                         sig_q05=len(sig), expansions_q05=int((sig.change > 0).sum()), contractions_q05=int((sig.change < 0).sum()),
                         sig_change0_q05=int((sig.change == 0).sum()),
                         expansions_rawP05=int(((df.family_P < 0.05) & (df.branch_P < 0.05) & (df.change > 0)).sum()),
                         contractions_rawP05=int(((df.family_P < 0.05) & (df.branch_P < 0.05) & (df.change < 0)).sum())))
        df["rank_decrease"] = df["change"].rank(method="min")
        df["rank_increase"] = (-df["change"]).rank(method="min")
        per.append(df)
S = pd.DataFrame(summ)
S.to_csv(os.path.join(RES, "A4_branch_summary_2026-12-02.tsv"), sep="\t", index=False, lineterminator="\n")
print(S.to_string())
P = pd.concat(per, ignore_index=True)
P.to_csv(os.path.join(RES, "A4_per_family_focal_branches_2026-12-02.tsv.gz"), sep="\t", index=False, lineterminator="\n",
         compression="gzip")
foc = P[P.FamilyID.isin(FOCUS)].copy()
foc["label"] = foc.FamilyID.map(FOCUS)
foc = foc[foc.branch == "Clariidae_stem"].sort_values(["FamilyID", "run"])
foc.to_csv(os.path.join(RES, "A4_focus_orthogroups_Clariidae_stem_2026-12-02.tsv"), sep="\t", index=False, lineterminator="\n")
P[(P.branch == "Clariidae_stem") & (P.family_P < 0.05) & (P.branch_q < 0.05)].sort_values(["run", "change"]).to_csv(
    os.path.join(RES, "A4_significant_Clariidae_stem_2026-12-02.tsv"), sep="\t", index=False, lineterminator="\n")

# ---- pre-stated rule
RULE_RUNS = ["base_t1_17", "base_t1_12", "base_t2_17", "base_t2_12"]
RESCUE = {"base_t1_17": "base_t1_16", "base_t2_17": "base_t2_16"}  # amendment 2 (CAFE5's own root filter)
cs = P[(P.branch == "Clariidae_stem") & (P.model == "Base")]
def get(run, og):
    x = cs[(cs.run == run) & (cs.FamilyID == og)]
    if len(x) == 0 and run in RESCUE:
        x = cs[(cs.run == RESCUE[run]) & (cs.FamilyID == og)]
        if len(x): return x.iloc[0], RESCUE[run]
    return (x.iloc[0], run) if len(x) else (None, run)
avail = [r for r in RULE_RUNS if r in set(cs.run)]
rows = []
cands = set(cs[(cs.run.isin(["base_t1_17", "base_t1_16"])) & (cs.change < 0)].FamilyID) | set(FOCUS)
for og in sorted(cands):
    rec = dict(FamilyID=og, label=FOCUS.get(og, ""))
    ok_all = True; qs = []
    for rr in RULE_RUNS:
        x, used = get(rr, og)
        if x is None:
            rec[rr] = "not in input"; ok_all = False; qs.append(1.0); continue
        sig = (x.family_P < 0.05) and (x.branch_q < 0.05)
        rec[rr] = f"{used}: change {x.change:+.0f}, famP {x.family_P:.2g}, branchP {x.branch_P:.2g}, q {x.branch_q:.2g}"
        qs.append(x.branch_q if x.family_P < 0.05 else 1.0)
        if not (sig and x.change < 0): ok_all = False
    x0, _ = get("base_t1_17", og)
    rec["change_base_t1_17"] = None if x0 is None else x0.change
    rec["max_q_over_rule_runs"] = max(qs)
    rec["supported_contraction"] = ok_all and len(avail) == 4
    rows.append(rec)
R = pd.DataFrame(rows).sort_values(["supported_contraction", "max_q_over_rule_runs", "change_base_t1_17"], ascending=[False, True, True])
R.to_csv(os.path.join(RES, "A4_rule_contraction_Clariidae_stem_2026-12-02.tsv"), sep="\t", index=False, lineterminator="\n")
print("rule runs available:", avail)
print(R.head(15).to_string())
# expansions under the same rule (for R1)
rows = []
for og in sorted(set(cs[(cs.run.isin(["base_t1_17", "base_t1_16"])) & (cs.change > 0)].FamilyID) | {"OG0000091"}):
    rec = dict(FamilyID=og, label=FOCUS.get(og, "")); ok_all = True; qs = []
    for rr in RULE_RUNS:
        x, used = get(rr, og)
        if x is None:
            rec[rr] = "not in input"; ok_all = False; qs.append(1.0); continue
        sig = (x.family_P < 0.05) and (x.branch_q < 0.05)
        rec[rr] = f"{used}: change {x.change:+.0f}, famP {x.family_P:.2g}, branchP {x.branch_P:.2g}, q {x.branch_q:.2g}"
        qs.append(x.branch_q if x.family_P < 0.05 else 1.0)
        if not (sig and x.change > 0): ok_all = False
    x0, _ = get("base_t1_17", og)
    rec["change_base_t1_17"] = None if x0 is None else x0.change
    rec["max_q_over_rule_runs"] = max(qs)
    rec["supported_expansion"] = ok_all and len(avail) == 4
    rows.append(rec)
E = pd.DataFrame(rows).sort_values(["supported_expansion", "change_base_t1_17"], ascending=[False, False])
E.to_csv(os.path.join(RES, "A4_rule_expansion_Clariidae_stem_2026-12-02.tsv"), sep="\t", index=False, lineterminator="\n")
print(E.head(12).to_string())

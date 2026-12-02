"""Lane L90, fix round 2 (after VERIFIER2, 2 Dec 2026): the headline tables of the two check families with the SPLIT
"label's own orthogroups" against "other members of the candidate table (Pfam class, GENESPACE and missed-copy routes)".
Nothing is rerun: the split is counted from the per-copy tables of the check runs (B4_end_to_end at 17 and 13 taxa; hogweave
locus_membership, view inclusive_gap500kb_min3). Every row of the first table is kept and gets the column universe_split.
-> RESULTS\\PART2_headline_<FAM>_2026-12-02_b.tsv"""
import os, json, glob, sys
import pandas as pd
M = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L90_2026-12-02\MIRROR_gfc073"
RES = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L90_locus_maps_and_hogweave_more_families\RESULTS"
LABEL = "check run, gfcgraph 0.7.3 lane copy (configuration of record), new family, definition proposed, not of record"
WHOLE = "WHOLE candidate table = label orthogroups + other members (Pfam class, GENESPACE-orthogroup and missed-copy routes); see the split rows"
SENT = {
 "MYG": ["Myoglobin-like proper (catalogue label GFC053; orthogroups OG0000091 + OG0021963): {n} copies ({g} Gar / {m} Mac); {intree} of them are in one 17-taxon tree and fall in {ng} tree groups, ALL residual (the tree does not split these copies into separate ancestral genes; no label copy is in a non-residual group); at 13 taxa {ng13} groups, {nr13} residual with {cr13} copies, plus {nh13} group of one Gar and one Mac copy; the label copies sit in {clg} / {clm} cluster loci (Gar / Mac).",
         "Every other number of the check run (12 tree groups, 87 copies, 32 copies in non-residual groups, 4 + 4 cluster loci, M = 43 / 55) describes the WHOLE candidate table of the Pfam globin class: {on} haemoglobin copies in trees, in {og} groups ({ores} residual), hold every non-residual assignment; the {extra} Mac copies of the recovered stage that are not annotated genes = {extra_txt}."],
 "CYS": ["Cystatin-like proper (catalogue label GFC086; orthogroups OG0000275 + OG0000255): {n} copies ({g} Gar / {m} Mac); {intree} are in tree groups at 17 taxa: {ng} groups, {nnr} not residual with {cnr} copies and {nres} residual with {cres} copies; the label copies sit in {clg} / {clm} cluster loci (Gar / Mac).",
         "The totals of the check run (11 tree groups, 34 copies, 4 + 4 cluster loci, T 30 / 30 annotated) describe the WHOLE candidate table of the Pfam cystatin class: {on} other copies in trees (cystatin-B-like, OG0000136) in {og} groups ({ores} residual), and one cluster locus per haplotype of fetuin B / alpha-2-HS-glycoprotein-like genes (OG0000614 / OG0007498 / OG0017173)."]}


def groups(d):
    g = d[d["group"] != ""]; k = g.groupby("group").group_kind.first()
    return dict(copies=len(d), Gar=int((d.hap == "Gar").sum()), Mac=int((d.hap == "Mac").sum()), in_groups=len(g), n_groups=int(k.size), residual_groups=int((k == "residual").sum()),
                copies_in_residual_groups=int((g.group_kind == "residual").sum()), groups_not_residual=int((k != "residual").sum()), copies_in_groups_not_residual=int((g.group_kind != "residual").sum()),
                groups_one_Gar_one_Mac_not_residual=int(sum(1 for gid, x in g[g.group_kind != "residual"].groupby("group") if len(x) == 2 and set(x.hap) == {"Gar", "Mac"})),
                states=json.dumps(d.assignment_state.value_counts().to_dict()), copy_classes=json.dumps(d.copy_class.value_counts().to_dict()), membership=json.dumps(d.membership_state.value_counts().to_dict()),
                orthogroups=json.dumps(d.original_orthogroup.replace("", "none recorded").value_counts().to_dict()))


for fam in sys.argv[1:] or ["MYG", "CYS"]:
    ids = json.load(open(os.path.join(M, "L08_copy_catalogue_hog_graph", "code", "families", fam + ".family.json"), encoding="utf-8"))["orthogroups"]["ids"]
    old = pd.read_csv(os.path.join(RES, f"PART2_headline_{fam}_2026-12-02.tsv"), sep="\t", comment="#", dtype=str).fillna(""); old["universe_split"] = WHOLE
    rows = []; S = {}
    def add(source, split, key, value):
        rows.append(dict(family=fam, source=source, quantity=key, value=value, label=LABEL, universe_split=split))
    LAB = f"LABEL'S OWN ORTHOGROUPS ({' + '.join(ids)})"; OTH = "OTHER members of the candidate table (not in the label's orthogroups)"
    for scope, tag in (("17 taxa, T1", f"L90_CHECK_{fam}_T1_17taxa_gfc073_2026-12-02"), ("13 taxa, T1", f"L90_CHECK_{fam}_13taxa_gfc073_2026-12-02")):
        d = pd.read_csv(os.path.join(M, "L08_copy_catalogue_hog_graph", "RESULTS", f"rebuilt_trees_{fam}_L90check_2026-12-02", tag, f"B4_end_to_end_{fam}.tsv"), sep="\t", comment="#", dtype=str).fillna("")
        for split, x in ((LAB, d[d.original_orthogroup.isin(ids)]), (OTH, d[~d.original_orthogroup.isin(ids)])):
            s = groups(x); S[(scope, split)] = s
            for k, v in s.items():
                add("B4_end_to_end, " + scope + " (split counted by lane L90)", split, k, v)
            for og, y in x[x["group"] != ""].groupby("original_orthogroup"):
                kk = y.groupby("group").group_kind.first()
                add("B4_end_to_end, " + scope + " (split counted by lane L90)", split, f"orthogroup {og}: copies in tree groups / groups / residual groups", f"{len(y)} / {kk.size} / {int((kk == 'residual').sum())}")
    hw = glob.glob(os.path.join(M, "data", "L35_hogweave_out", f"CHECK_L90_CHECK_{fam}_T1_17taxa_gfc073_2026-12-02", fam, f"locus_membership_{fam}_*.tsv"))
    lm = pd.read_csv(hw[0], sep="\t", comment="#", dtype=str).fillna(""); lm = lm[lm["view"] == "inclusive_gap500kb_min3"]; C = {}
    for split, x in ((LAB, lm[lm.OG.isin(ids)]), (OTH, lm[~lm.OG.isin(ids)])):
        src = "hogweave locus_membership, view inclusive_gap500kb_min3 (split counted by lane L90)"
        for h in ("Gar", "Mac"):
            y = x[x.hap == h]; cl = y[y.R4_locus_kind == "cluster"]; C[(split, h)] = cl.R4_locus.nunique()
            add(src, split, f"{h}: cluster loci that hold such copies", cl.R4_locus.nunique())
            add(src, split, f"{h}: cluster loci (coordinates: copies)", "; ".join(f"{k.split('|')[-1]}: {v}" for k, v in cl.R4_locus.value_counts().sort_index().items()))
            for stage, z in (("annotated", y[y.annotated.astype(str).str.lower() == "true"]), ("recovered", y)):
                c = z.MUDR.value_counts().to_dict()
                add(src, split, f"{h} {stage}: T = M + U + D + R", f"{len(z)} = {c.get('M', 0)} + {c.get('U', 0)} + {c.get('D', 0)} + {c.get('R', 0)}")
            na = y[y.annotated.astype(str).str.lower() != "true"]
            add(src, split, f"{h}: copies of the recovered stage that are not annotated genes, by copy class", json.dumps(na.copy_class.value_counts().to_dict()))
            add(src, split, f"{h}: the same copies by cluster locus", json.dumps({k.split('|')[-1]: int(v) for k, v in na.R4_locus.value_counts().items()}))
    a17 = S[("17 taxa, T1", LAB)]; a13 = S[("13 taxa, T1", LAB)]; o17 = S[("17 taxa, T1", OTH)]
    na = lm[(lm.hap == "Mac") & (lm.annotated.astype(str).str.lower() != "true")]
    kw = dict(n=a17["copies"], g=a17["Gar"], m=a17["Mac"], intree=a17["in_groups"], ng=a17["n_groups"], nres=a17["residual_groups"], cres=a17["copies_in_residual_groups"], nnr=a17["groups_not_residual"], cnr=a17["copies_in_groups_not_residual"],
              ng13=a13["n_groups"], nr13=a13["residual_groups"], cr13=a13["copies_in_residual_groups"], nh13=a13["groups_one_Gar_one_Mac_not_residual"], clg=C[(LAB, "Gar")], clm=C[(LAB, "Mac")],
              on=o17["in_groups"], og=o17["n_groups"], ores=o17["residual_groups"], extra=len(na),
              extra_txt=" + ".join(f"{v} {k}" for k, v in na.copy_class.value_counts().items()) + f", in {na.R4_locus.nunique()} cluster loci of the myoglobin-like copies, none in the haemoglobin cluster (VERIFIER2 claim C12)" if len(na) else "none")
    sents = [s.format(**kw) for s in SENT[fam]]
    out = os.path.join(RES, f"PART2_headline_{fam}_2026-12-02_b.tsv")
    with open(out, "w", encoding="utf-8", newline="") as fh:
        fh.write(f"# HEADLINE 1 (corrected after VERIFIER2, claims C10-C20; numbers recounted here from the run tables): {sents[0]}\n")
        fh.write(f"# HEADLINE 2: {sents[1]}\n")
        fh.write(f"# Lane L90, 2 Dec 2026, fix round 2. Family {fam}. LABEL: {LABEL}. Column universe_split says what a row counts: the rows of the first table (kept unchanged) count the WHOLE candidate table; the rows added here split it. This file replaces PART2_headline_{fam}_2026-12-02.tsv for reading; no pipeline step was rerun.\n")
        pd.concat([pd.DataFrame(rows), old[["family", "source", "quantity", "value", "label", "universe_split"]]], ignore_index=True).to_csv(fh, sep="\t", index=False)
    print(out, len(rows), "split rows +", len(old)); print("  1:", sents[0]); print("  2:", sents[1])

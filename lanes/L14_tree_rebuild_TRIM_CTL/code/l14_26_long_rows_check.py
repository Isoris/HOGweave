"""L14 read-only check (2026-11-30): the long rows (> 30 kb, flag long_spliced_alignment) excluded by the L08 30-kb rule whose membership state
was 'supported'. For each: does its span contain retained copies (rows of the same end-to-end table without the flag, same haplotype and chromosome,
overlapping the span) that carry the same gene id(s) (nothing lost: the long record merged several genes), retained copies with other genes only,
or no retained copy at all (a locus no other row represents)? Source: B4_end_to_end_<FAM>.tsv of one TEST_req1201_ruleon_<FAM>_* folder per family
(the end-to-end table is per family, identical across those folders apart from the subset trees). Rule not changed; nothing rerun.
Output: ../RESULTS/LONG_ROWS_supported_check_2026-11-30.tsv
usage: python l14_26_long_rows_check.py"""
import os, glob
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, "..", "RESULTS")
B4 = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\RESULTS\rebuilt_trees_TRIM_CTL_2026-11-29"
rows = []
for fam in ("TRIM", "CTL"):
    f = sorted(glob.glob(os.path.join(B4, f"TEST_req1201_ruleon_{fam}_*", f"B4_end_to_end_{fam}.tsv")))[0]
    e = pd.read_csv(f, sep="\t", comment="#", dtype=str, keep_default_na=False)
    e["s"] = pd.to_numeric(e.start, errors="coerce"); e["t"] = pd.to_numeric(e.end, errors="coerce")
    longf = e["flags"].str.contains("long_spliced_alignment")
    L = e[longf & (e.membership_state == "supported")]; K = e[~longf]
    for r in L.itertuples():
        ov = K[(K.hap == r.hap) & (K.chrom == r.chrom) & (K.s <= r.t) & (K.t >= r.s)]
        genes_long = {g for g in r.gene_id.replace(",", ";").split(";") if g}
        same = ov[ov.gene_id.isin(genes_long)] if genes_long else ov.iloc[0:0]
        verdict = ("retained copy with the same gene inside the span (nothing lost)" if len(same) else
                   "retained copies of other genes inside the span; the long row's own gene not retained" if len(ov) and genes_long else
                   "retained copies inside the span (the long row carries no gene id)" if len(ov) else
                   "no retained copy inside the span: excluding it removes a locus no other row represents")
        rows.append(dict(family=fam, copy_id=r.copy_id, hap=r.hap, chrom=r.chrom, start=r.start, end=r.end, span_bp=int(r.t - r.s + 1), gene_id_of_long_row=r.gene_id,
                         evidence_sources=r.evidence_sources, copy_class=r.copy_class, retained_copies_in_span=len(ov), retained_same_gene=len(same),
                         retained_copy_ids=";".join(ov.copy_id.tolist()[:30]), retained_tree_leaves_in_span=int((ov.tree_state == "leaf of a subset tree").sum()), verdict=verdict,
                         source_table=f))
out = pd.DataFrame(rows); out.to_csv(os.path.join(RES, "LONG_ROWS_supported_check_2026-11-30.tsv"), sep="\t", index=False)
print(out.groupby(["family", "verdict"]).size().to_string())

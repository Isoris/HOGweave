"""L86 s2: write SIGN_TEST_checked and TEXT_ROWS_L86 from the numbers of s1 (L86_dependence_numbers_2026-12-02.tsv)."""
import os, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(os.path.dirname(HERE), "RESULTS")
N = pd.read_csv(os.path.join(RES, "L86_dependence_numbers_2026-12-02.tsv"), sep="\t").set_index("step")
SRC = ("F:/data/manuscript_ready/_repetitive/analysis_array_catalogue_lifton/out/all_copies_groups_summary.txt (code 28_all_copies_groups.py; "
       "rerun F:/data/_WL_GFC_SD_closure_2026-11-29/L23_W38_followup/RESULTS/copy_groups_nochimera_summary_2026-11-30.txt); per-group: "
       "F:/data/_WL_GFC_SD_closure_2026-11-29/L86_sign_test_dependence_check/RESULTS/L86_unequal_groups_with_locus_2026-12-02.tsv")


def g(x, d=2):
    return f"{float(f'{x:.{d}g}'):g}" if x >= 0.001 else f"{x:.{d}g}"


VERD = {"a": ("replace by the dependence-aware value", "111 against 65 groups of orthologues, at 41 against 19 loci; sign test over loci, P = 0.0062"),
        "b": ("drop the P and state the counts only", "138 against 107 groups, at 45 against 27 loci"),
        "c": ("replace by the dependence-aware value", "150 against 175 groups, at 37 against 36 loci; P = 1.0")}
WHERE = {"a": ["MS v250 p97", "MS v250 p112 Fig. 3B legend", "short p28 Fig. 2B legend", "short p76"],
         "b": ["MS v250 p112 Fig. 3B legend", "short p28 Fig. 2B legend"],
         "c": ["MS v250 p97", "MS v250 p112 Fig. 3B legend (twice: counts and 'so P = 0.18 means')", "short p28 Fig. 2B legend", "short p76"]}
rows = []
for s in "abc":
    r = N.loc[s]
    rows.append({
        "sentence_id": f"GFC_signtest_step_{s} ({'; '.join(WHERE[s])})",
        "what_is_tested": f"shared groups of orthologues at the Gar/Mac divergence with more copies in Gar vs in Mac, step ({s}) {r.step_label}; "
                          f"{r.shared_groups} shared groups, {r.equal} equal left out; two-sided binomial sign test",
        "printed_counts": r.printed, "printed_P": r.printed_P, "reproduced_counts": r.reproduced, "reproduced_P": g(r.reproduced_P, 3),
        "units": f"{r.unequal_groups} unequal groups",
        "independent_loci": f"{r.joined_loci} joined loci (500 kb, either haplotype); {r.loci_Gar_more} Gar more / {r.loci_Mac_more} Mac more / "
                            f"{r.loci_sum0} sum 0; largest locus {r.largest_locus_groups} groups; {r.chr_blocks} chromosome blocks",
        "P_a_locus_collapse": g(r.P_locus),
        "P_a_variants": f"majority vote {r.majority} P = {g(r.P_locus_majority)}; chromosome blocks {r.chr_blocks_Gar_more} vs {r.chr_blocks_Mac_more} P = {g(r.P_chr_blocks)}",
        "P_b_locus_sign_flip": f"{g(r.P_flip_locus)} ({r.flip_nonzero_loci} loci, {r.flip_method}); chromosome-block flip {g(r.P_flip_chrblock)}",
        "LOCO_range": f"group-level {g(r.LOCO_group_P_min)}-{g(r.LOCO_group_P_max)}; locus-level {g(r.LOCO_locus_P_min)}-{g(r.LOCO_locus_P_max)} ({r.n_gar_chrom} Gar chromosomes)",
        "verdict": VERD[s][0], "replacement_parenthesis": VERD[s][1], "source_table": SRC})
pd.DataFrame(rows).to_csv(os.path.join(RES, "SIGN_TEST_checked_2026-12-02.tsv"), sep="\t", index=False)

METH = ("Groups of orthologues in one physical cluster are not independent, so the sign tests were done over loci: every copy counted at a step "
        "was placed on its haplotype, copies within 500 kb of each other formed one locus, groups with a copy in a shared locus in either "
        "haplotype were joined, and each joined locus took the sign of its summed copy difference (loci with equal sums left out). Flipping the "
        "signs of whole loci (200,000 draws) gave P = 0.00082, 0.024 and 0.23 at the three steps, and leaving out one C. gariepinus chromosome "
        "at a time gave locus-level P = 0.0022–0.022, 0.015–0.11 and 0.72–1.0.")
T = [
 ("an excess of annotated members in C. gariepinus (111 against 65 groups of orthologues; sign test, P = 0.00065) disappeared once disrupted and unannotated copies were placed in both haplotypes (150 against 175; P = 0.18)",
  "an excess of annotated members in C. gariepinus (111 against 65 groups of orthologues, at 41 against 19 loci; sign test over loci, P = 0.0062) disappeared once disrupted and unannotated copies were placed in both haplotypes (150 against 175 groups, at 37 against 36 loci; P = 1.0)",
  "Main MS (newest Manuscript_draft_v*_MAIN.docx; dump MS v250)", "p97: 'Copy number did not differ in a consistent direction: ...'"),
 ("annotated members (111 against 65 groups; two-sided sign test, P = 0.00065), plus disrupted or partial members placed by alignment (138 against 107; P = 0.055), plus unannotated copies found with miniprot (150 against 175; P = 0.18).",
  "annotated members (111 against 65 groups, at 41 against 19 loci; two-sided sign test over loci, P = 0.0062), plus disrupted or partial members placed by alignment (138 against 107 groups, at 45 against 27 loci), plus unannotated copies found with miniprot (150 against 175 groups, at 37 against 36 loci; P = 1.0); groups with copies within 500 kb of each other in either haplotype count as one locus.",
  "Main MS", "p112 Figure 3 legend (B): 'Groups of orthologues at the divergence of the two haplotypes with more copies in one haplotype, across all 132 families, at three counting steps: ...'"),
 ("A sign test tests direction among unequal groups only, so P = 0.18 means that no excess was detected;",
  "A sign test tests direction among unequal loci only, so P = 1.0 means that no excess was detected;",
  "Main MS", "p112 Figure 3 legend (B), later sentence"),
 ("annotated members (111 against 65; sign test, P = 0.00065), plus disrupted or partial members (138 against 107; P = 0.055), plus unannotated copies (150 against 175; P = 0.18).",
  "annotated members (111 against 65; 41 against 19 loci, sign test over loci, P = 0.0062), plus disrupted or partial members (138 against 107; 45 against 27 loci), plus unannotated copies (150 against 175; 37 against 36 loci, P = 1.0).",
  "Short version (newest short MS)", "p28 Figure 2 legend (B)"),
 ("An apparent excess of annotated members in C. gariepinus (111 versus 65 orthologue groups, P = 0.00065) disappeared when disrupted and unannotated copies were accounted for (150 versus 175, P = 0.18)",
  "An apparent excess of annotated members in C. gariepinus (111 versus 65 orthologue groups at 41 versus 19 loci, sign test over loci, P = 0.0062) disappeared when disrupted and unannotated copies were accounted for (150 versus 175 groups at 37 versus 36 loci, P = 1.0)",
  "Short version", "p76 'Gene-family clusters (three or more genes of one family, at most 500 kb apart) ...'"),
 ("and the two-sided sign test ignores equal groups.",
  "and the two-sided sign test ignores equal groups. " + METH,
  "SI (newest; dump SI_newest p3084)", "legend of Supplementary Note Table R-CL.1: 'Groups of orthologues at the divergence of the two haplotypes over the 132 families; ...'"),
]
pd.DataFrame(T, columns=["old_text", "new_text", "document", "anchor_paragraph_text"]).to_csv(
    os.path.join(RES, "TEXT_ROWS_L86_2026-12-02.tsv"), sep="\t", index=False)
print(pd.DataFrame(rows).to_string()); print("wrote", RES)

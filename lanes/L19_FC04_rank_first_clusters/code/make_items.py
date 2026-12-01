#!/usr/bin/env python
"""make_items: writes ITEMS_L19.tsv (one row per requirement of file 13 / 15 / dispatch F-C04 / brief; registry id beside) and the
work-control entries of the receipt. States as defined in LANE_COMMON_RULES; here
  VALIDATED = run on the real pre-freeze tables AND a real-data check with a known answer passed (named in the evidence);
  TESTED    = fixture tests pass (and a real run exists where the evidence names a result file) without a known-answer check on real data.
  python -B make_items.py
"""
import os
LANE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
F13 = "13_D01_D02_X002_RANK_BASED_DISCOVERY_UPGRADE_v1.0.md"
C = r"L19\code\gfcrank"
T = r"L19\code\tests\test_gfcrank.py"
R = r"L19\RESULTS"
D = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L19_FC04_rank"
X = "2026-11-30"
# id, registry id, source, requirement, acceptance, state, code, test, result, evidence kind, limitation / note
I = [
 ("L19.01", "HOG.FC04.I001", F13 + " #3 b1", "Rank physical protein-coding loci chromosome-wide (not transcripts, not family-only); deterministic ties; keep coordinates, strand, annotation version, flagged / overlapping models.",
  "rank table with tie flag, strand, annotation version, model flags; tests with ties and overlapping models", "TESTED", C + r"\ranks.py::build_rank_table", T + "::TestRanks (6)", D + rf"\FC04_rank_table_{X}.tsv", "real_bounded",
  "run on 48,087 loci (38 tied starts, 1,738 overlapping loci flagged); no independent real-data check of the ranks; one row per locus is enforced, the transcript choice is inherited from W33 genes_all"),
 ("L19.02", "HOG.FC04.I002", F13 + " #3 b1", "Original and QC-filtered ranks as parallel sensitivity lanes.", "two rank lanes, both swept", "TESTED", C + r"\ranks.py::build_rank_table (keep=)", T + "::TestRanks::test_excluded_interval_and_qc_lane...; TestBetweenRanks::test_a_locus_dropped_from_the_qc_lane...",
  R + rf"\FC04_rank_rule_sensitivity_table_{X}.tsv (rank_lane)", "real_bounded", "the QC filter (TE-like Pfam of the W33 list, protein-less models) is a PROPOSAL of this lane, not an approved definition"),
 ("L19.03", "HOG.FC04.I003", F13 + " #3 b1", "Conserved anchor rank is reserved for cross-genome correspondence.", "not used as discovery coordinate", "IMPLEMENTED", C + r"\ranks.py (annotation order only)", "", "", "none", "by design: no anchor rank is read anywhere in gfcrank; left to F-C05"),
 ("L19.04", "HOG.FC04.I004", F13 + " #3 b2", "delta_r = r_next - r_current for consecutive members; intervening = delta_r - 1; store both plus signed physical gap and span.", "consecutive gap table with the four fields",
  "VALIDATED", C + r"\caller.py::consecutive_gaps", T + "::TestDeltaR (4)", D + rf"\FC04_consecutive_gap_table_{X}.tsv; " + R + rf"\FC04_consecutive_gap_table_LABEL_{X}.tsv", "real_bounded",
  "real-data checks: independent vectorised counter equals the caller in all 396 cells; M048 recomputed (0 intervening) = strict adjacency clusters in 269 of 274 Gar and 222 of 225 Mac; pre-freeze universe"),
 ("L19.05", "HOG.FC04.I005", F13 + " #3 b2", "Family and orthogroup definitions distinct; uncertain / recovered non-model copies get explicit positional handling, no silent rank insertion.", "universes never mixed; non-model copies placed between ranks, flagged",
  "TESTED", C + r"\caller.py::position_members; ranks.py::RankIndex.position", T + "::TestBetweenRanks (3); TestNestedLabels (2)", R + rf"\FC04_rank_rule_sensitivity_table_{X}.tsv (universe label_plus_W38_nonmodel)", "real_bounded",
  "non-model source = W38 v1 counted copies (not genome-wide); which copies count is AD044"),
 ("L19.06", "HOG.FC04.I006", F13 + " #3 b3", "Observed rank-gap distribution against a chromosome- and family-size-matched background; members per chromosome, eligible positions and masks preserved.", "gap distribution vs background per haplotype",
  "TESTED", C + r"\null.py::null_sweep, delta_r_hist", T + "::TestPlantedControls::test_NEG...", R + rf"\FC04_consecutive_gap_distribution_vs_null_{X}.tsv", "real_bounded", "descriptive; 200 replicates; ranked members only"),
 ("L19.07", "HOG.FC04.I007", F13 + " #3 b3", "Random-label null: placement without replacement.", "null with discovery rerun per replicate", "TESTED", C + r"\null.py::shuffle_left", T + "::TestPlantedControls::test_NEG...", R + rf"\FC04_control_results_{X}.tsv (NEG- rows)", "real_bounded",
  "loci shuffled within chromosome, labels kept on loci (multi-label loci preserved)"),
 ("L19.08", "HOG.FC04.I008", F13 + " #3 b3", "Optionally stratify the background by gene density or callable segments.", "optional", "DEFERRED", "", "", "", "none", "optional in the spec; not built (no approved stratum definition)"),
 ("L19.09", "HOG.FC04.I009", F13 + " #3 b3", "Distinguish descriptive discovery from formal enrichment testing.", "outputs and wording say which", "IMPLEMENTED", C + r"\null.py (docstring)", "", R + rf"\FC04_control_results_{X}.tsv (state column); REPORT section 5, 12", "real_bounded", "no P value is produced anywhere"),
 ("L19.10", "HOG.FC04.I010", F13 + " #3 b4", "Rank-gap sensitivity curves: strict, one-spacer, broader gaps (0-20 intervening); MCScanX proximal threshold as a descriptor.", "sweep delta_r 1..21 (+ 50) x min size 2 / 3 / 5",
  "VALIDATED", r"L19\code\run_fc04.py; " + C + r"\settings.py::delta_r_grid", T + "::TestVectorised; TestChaining", R + rf"\FC04_rank_rule_sensitivity_table_{X}.tsv (660 rows)", "real_bounded", "known-answer check on real data: vectorised counter = caller in every cell; pre-freeze"),
 ("L19.11", "HOG.FC04.I011", F13 + " #3 b4", "Per rule: member recovery, cluster counts, boundary stability, merging, chaining, split events.", "columns present per setting", "TESTED", r"L19\code\run_fc04.py::sweep_rows; " + C + r"\compare.py::crosswalk", T + "::TestCompare; TestChaining",
  R + rf"\FC04_rank_rule_sensitivity_table_{X}.tsv (vs_previous_*, n_flag_*, n_boundary_*)", "real_bounded", "split events are read in the downward direction of the same table"),
 ("L19.12", "HOG.FC04.I012", F13 + " #3 b4", "Common comparable primary rank rule for Gar and Mac if supported; family-specific thresholds as sensitivity; nothing frozen.", "author decision AD042", "AUTHOR_DECISION", "", "", R + rf"\FC04_chosen_threshold_rationale_{X}.tsv; REPORT section 9", "real_bounded",
  "options with numbers delivered, both haplotypes side by side; no family-specific threshold fitted"),
 ("L19.13", "HOG.FC04.I013", F13 + " #3 b4", "Compare existing GENESPACE arrays (density-based method optional; no compulsory CTDGFinder / LoGIC).", "membership comparison with GENESPACE arrays", "VALIDATED", r"L19\code\run_fc04.py (legacy GENESPACE_arrays)", T + "::TestCompare",
  R + rf"\FC04_legacy_to_new_cluster_crosswalk_SUMMARY_{X}.tsv", "real_bounded", "recorded W32 run read, not rerun; GENESPACE not reimplemented; no density-based caller"),
 ("L19.14", "HOG.FC04.I014", F13 + " #3 b5", "Preserve the full 2+ catalogue and stratify by size.", "catalogue rows from 2 copies, size class column", "TESTED", C + r"\caller.py::call_clusters", T + "::TestChaining::test_partition_is_independent_of_the_minimum_size_and_complete",
  D + rf"\FC04_candidate_membership_and_boundary_table_ALL_{X}.tsv; " + R + rf"\FC04_candidate_membership_and_boundary_table_{X}.tsv", "real_bounded", ""),
 ("L19.15", "HOG.FC04.I015", F13 + " #3 b5", "Metric-specific eligible size; a pair cannot establish higher-order recurrence.", "eligibility flag per cluster", "TESTED", C + r"\caller.py::describe_run (eligible_recurrence)", T + "::TestChaining::test_a_pair_is_in_the_catalogue_but_not_eligible_for_recurrence", "", "synthetic_fixture",
  "one flag (n >= 3); further metric-specific sizes belong to F-C09"),
 ("L19.16", "HOG.FC04.I016", F13 + " #3 b5", "Flag physical outliers, gaps, questionable boundaries; quantify span, concentration, large internal rank / bp gaps; no silent long chains.", "flags and descriptors per cluster",
  "TESTED", C + r"\caller.py::describe_run", T + "::TestUncertainBoundaries (3); TestBpGaps; TestChaining::test_two_arrays_joined_by_a_wide_gap...", R + rf"\FC04_candidate_membership_and_boundary_table_{X}.tsv; FC04_bp_gap_background_{X}.tsv", "real_bounded",
  "bp outlier = 99th percentile of the background at the same rank difference (PROPOSAL); assembly gaps (N runs) other than the two masked intervals are not read"),
 ("L19.17", "HOG.FC04.I017", F13 + " #4", "Strict adjacency (delta_r = 1) and one-spacer (delta_r <= 2) descriptors on the same membership table, 2+ copies.", "array ids per copy for both descriptors", "VALIDATED", C + r"\caller.py::call_clusters (strict_array_id, onespacer_array_id)", T + "::TestArraysNested",
  D + rf"\FC04_candidate_membership_per_copy_LABEL_{X}.tsv", "real_bounded", "real-data check: M048 comparison above; pre-freeze"),
 ("L19.18", "HOG.FC04.I018", F13 + " #4", "W32 >= 3 array subset and M048 immune rule kept as versioned comparison lanes, never mixed with the primary catalogue.", "comparison lanes labelled", "IMPLEMENTED", C + r"\caller.py::legacy_gap_clusters; settings.py::legacy_*", T + "::TestBpGaps::test_legacy_rules_M047_and_M048",
  R + rf"\FC04_legacy_to_new_cluster_crosswalk_SUMMARY_{X}.tsv (M048_recomputed)", "real_bounded", "M048 recomputed on the label universe (no recorded member table found); the W32 array rule is the delta_r 2, >= 3 row of the orthogroup universes, not a separate catalogue"),
 ("L19.19", "HOG.FC04.I019", F13 + " #4", "No single orientation as membership criterion; orientation is architecture evidence.", "strand pattern reported, membership unchanged", "TESTED", C + r"\caller.py::describe_run", T + "::TestOrientation", R + rf"\FC04_candidate_membership_and_boundary_table_{X}.tsv (strand_*)", "real_bounded", ""),
 ("L19.20", "HOG.FC04.I020", F13 + " #4", "Tandem arrays are positional descriptors, possibly nested subarrays of broader clusters.", "arrays nested in clusters", "TESTED", C + r"\caller.py", T + "::TestArraysNested", "", "synthetic_fixture", ""),
 ("L19.21", "HOG.FC04.I021", F13 + " #5", "Preserve S001 and its values as historical evidence.", "W32 sweep untouched", "IMPLEMENTED", "", "", r"F:\data\manuscript_ready\_worklines_2026-11-26\W32_GENESPACE_all_clusters\RESULTS\W32_rule_sensitivity_2026-11-27.tsv (read only)", "none", "not recomputed, not overwritten"),
 ("L19.22", "HOG.FC04.I022", F13 + " #5", "Compare M047, W32, M048, GENESPACE by Jaccard, reciprocal overlap, split / merge, boundary movement (rank, bp), copy-count change, downstream stability; record versions.", "crosswalk with these fields",
  "TESTED", C + r"\compare.py::crosswalk", T + "::TestCompare", R + rf"\FC04_legacy_to_new_cluster_crosswalk_{X}.tsv; _SUMMARY; " + D + rf"\FC04_legacy_to_new_cluster_crosswalk_ALL_{X}.tsv", "real_bounded",
  "M047 regression exact (542 of 542 recorded member sets); downstream biological result stability NOT assessed (waits for the frozen catalogue)"),
 ("L19.23", "HOG.FC04.I023", F13 + " #5; card X002", "C001 known-array positives (histone, hatching enzyme, aerolysin, heat shock); verify evidence or sequence before designating.", "POS- set with evidence per array; recovery per array per rule",
  "TESTED", C + r"\compare.py::pos_recovery; run_fc04.py::C001", T + "::TestCompare::test_pos_recovery...; TestPlantedControls::test_POS...", R + rf"\FC04_control_results_{X}.tsv; FC04_control_C001_cells_{X}.tsv", "real_bounded",
  "positive sets = recorded M047 clusters (not independent of the legacy rule); sequence-class support = orthogroup / Pfam composition only; no self-alignment; recovery is given for every rule because none is chosen"),
 ("L19.24", "HOG.FC04.I024", F13 + " #5", "V022 / M122 nucleotide self-alignment as independent evidence of local organisation.", "self-alignment of the control loci", "DEFERRED", "", "", "", "none", "not run in this lane (existing-method run for an Opus lane); would make the C001 sets independent of gene models"),
 ("L19.25", "HOG.FC04.I025", F13 + " #5", "V024 literature validation: final local validation pending.", "", "DEFERRED", "", "", "", "none", "outside this code lane"),
 ("L19.26", "HOG.FC04.I026", F13 + " #5", "If a nonrandom clustering claim is made: matched null, rediscovery per replicate, multiplicity, nominal vs scan-adjusted.", "no claim without these", "IMPLEMENTED", C + r"\null.py", "", "REPORT section 12", "none", "no claim is made; the null reruns discovery per replicate; no P value, no multiplicity step exists"),
 ("L19.27", "HOG.FC04.I028", F13 + " #1", "Do not replace the method with a published caller or hand shape classes; keep L1-L3 and SD1-SD5 scope.", "", "IMPLEMENTED", "", "", "", "none", "no shape label is produced; flags describe, they do not classify"),
 ("L19.28", "HOG.FC04.I029", F13 + " #7", "Output: rank table.", "table written", "VALIDATED", r"L19\code\run_fc04.py", "", D + rf"\FC04_rank_table_{X}.tsv", "real_bounded", "pre-freeze; on D: (9 MB)"),
 ("L19.29", "HOG.FC04.I030", F13 + " #7", "Output: consecutive gap table.", "table written", "VALIDATED", r"L19\code\run_fc04.py", "", D + rf"\FC04_consecutive_gap_table_{X}.tsv; " + R + rf"\FC04_consecutive_gap_table_LABEL_{X}.tsv", "real_bounded", "pre-freeze"),
 ("L19.30", "HOG.FC04.I031", F13 + " #7", "Output: rank-rule sensitivity table.", "table written", "VALIDATED", r"L19\code\run_fc04.py", "", R + rf"\FC04_rank_rule_sensitivity_table_{X}.tsv", "real_bounded", "pre-freeze"),
 ("L19.31", "HOG.FC04.I032", F13 + " #7", "Output: candidate membership and boundary table.", "table written", "VALIDATED", r"L19\code\run_fc04.py", "", R + rf"\FC04_candidate_membership_and_boundary_table_{X}.tsv; " + D + rf"\..._ALL_{X}.tsv; FC04_candidate_membership_per_copy_LABEL_{X}.tsv", "real_bounded", "pre-freeze; per-copy table for the label universe only"),
 ("L19.32", "HOG.FC04.I033", F13 + " #7", "Output: legacy-to-new cluster crosswalk; no silent replacement of cluster ids or manuscript values.", "table written, ids kept", "VALIDATED", r"L19\code\run_fc04.py", "", R + rf"\FC04_legacy_to_new_cluster_crosswalk_{X}.tsv; _SUMMARY", "real_bounded", "legacy ids untouched; new ids carry the rule"),
 ("L19.33", "HOG.FC04.I034", F13 + " #7", "Output: control results.", "table written", "VALIDATED", r"L19\code\run_fc04.py", "", R + rf"\FC04_control_results_{X}.tsv; FC04_control_C001_cells_{X}.tsv", "real_bounded", "see L19.23 for the limits of the positive sets"),
 ("L19.34", "HOG.FC04.I035", F13 + " #7", "Output: chosen threshold rationale.", "rationale of the chosen rule", "AUTHOR_DECISION", r"L19\code\make_report.py", "", R + rf"\FC04_chosen_threshold_rationale_{X}.tsv", "real_bounded", "delivered as an option table; no rule chosen (AD042 / AD043)"),
 ("L19.35", "HOG.FC04.I036", F13 + " #7", "Output: downstream delta report.", "what moves downstream", "IMPLEMENTED", r"L19\code\run_fc04.py", "", R + rf"\FC04_downstream_delta_report_{X}.tsv; _PER_LABEL", "real_bounded", "headline cluster and label counts only; X003 / X012 / T = M + U + D + R not recomputed"),
 ("L19.36", "HOG.FC04.I037", F13 + " #7", "Update X003 / X012 only after the catalogue version is frozen.", "", "DEFERRED", "", "", "", "none", "waits for AD042 / AD043 and gate G1"),
 ("L19.37", "HOG.FC04.I038", F13 + " #7", "Update MS / SI wording and figure counts together.", "", "DEFERRED", "", "", R + rf"\COMMENT_REPLIES_L19_{X}.tsv (drafts)", "none", "text chat; replies drafted, no document edited"),
 ("L19.38", "HOG.FC04.I039", F13 + " #7", "Stop rule: stable interpretable catalogue + known-array checks; do not benchmark every published algorithm.", "", "IMPLEMENTED", "", "", "", "none", "no further caller benchmarked"),
 ("L19.39", "HOG.FC04.I040", "15_ROUND1_INTEGRATION_HANDOFF.md", "Inspect the newest code and outputs before selecting additions; file 13 = candidates.", "", "IMPLEMENTED", "", "", r"L19\INPUTS.md", "none", "L08 views.py, W32 step 05, W33 tables read; the L08 plug is used, gap_rule_caller untouched"),
 ("L19.40", "HOG.FC04.I041", "15_ROUND1_INTEGRATION_HANDOFF.md; " + F13 + " #2", "GENESPACE as probable base; record installed version and arrayJump / synBuff semantics; keep individual members.", "version and semantics recorded", "IMPLEMENTED", "", "", "REPORT section 7",
  "real_bounded", "GENESPACE 1.3.1, synBuff 100, arrayJump 50 as written in the W32 report; source not re-read (no WSL)"),
 ("L19.41", "HOG.FC04.I042", "15_ROUND1_INTEGRATION_HANDOFF.md", "Preserve singletons and dispersed copies; distinguish a one-copy family from an isolated copy of a multicopy family; no spatial filter on membership.", "every member listed with a dispersed flag",
  "IMPLEMENTED", C + r"\caller.py::call_clusters (members, dispersed)", T + "::TestArraysNested", D + rf"\FC04_candidate_membership_per_copy_LABEL_{X}.tsv", "real_bounded", "no column separates a one-copy group from an isolated copy of a multicopy group (derivable from the group size); orthogroup universes have no per-copy table"),
 ("L19.42", "HOG.FC04.I043", "15_ROUND1_INTEGRATION_HANDOFF.md", "Record which literature options were adopted, already implemented, rejected or deferred.", "list with rationale", "IMPLEMENTED", "", "", rf"L19\RECEIPT_F-C04_{X}.md (section literature options)", "none", ""),
 ("L19.43", "HOG.FC04.I044", "00_FABLE_CODE_FIRST_DISPATCH.md F-C04", "Tests for chaining, gaps, orientation, rank ties, nested labels, uncertain boundaries.", "one test class each", "TESTED", "", T + " (35 tests; TestChaining, TestBpGaps, TestOrientation, TestRankTies, TestNestedLabels, TestUncertainBoundaries)", "", "synthetic_fixture", "11 of 11 planted defects detected"),
 ("L19.44", "HOG.FC04.I045", "RECEIPT_F-C03 #7", "Caller through the F-C03 plug; each member exactly once; gap_rule_caller kept.", "partition check and gate() pass on the fixture", "TESTED", C + r"\plug.py::rank_view_caller; caller.py::rank_locus_caller", T + "::TestPlugIntoGfcgraph (2)", "", "synthetic_fixture",
  "lives in L19 (not inside the gfcgraph package); rank universe of the plug = 'annotated protein-coding' copies"),
 ("L19.45", "GFC.D01.I001", "card D01; AD043", "Headline minimum cluster size three or five.", "author decision", "AUTHOR_DECISION", "", "", "REPORT section 10; " + R + rf"\FC04_downstream_delta_report_{X}.tsv", "real_bounded", "numbers for both sizes delivered"),
 ("L19.46", "", "brief #4", "NEG- control: rank-shuffled genes within chromosome, per cell.", "NEG- rows per universe x haplotype x setting", "TESTED", C + r"\null.py", T + "::TestPlantedControls", R + rf"\FC04_control_results_{X}.tsv", "real_bounded", "396 NEG- cells, 200 replicates each"),
 ("L19.47", "", "brief #5", "The 8 output tables labelled pre-freeze.", "label in every header", "IMPLEMENTED", r"L19\code\run_fc04.py::LABEL", "", R, "real_bounded", ""),
]
full = lambda x: x.replace("L19" + chr(92), LANE + chr(92))      # short lane prefix -> absolute path
cols = ["id", "registry_item_id", "source", "requirement", "acceptance_criterion", "state", "code_ref", "test_ref", "result_ref", "evidence_kind", "limitation"]
with open(os.path.join(LANE, "ITEMS_L19.tsv"), "w", encoding="utf-8", newline="\n") as f:
    f.write("\t".join(cols) + "\n")
    for r in I:
        assert len(r) == len(cols), r[0]
        f.write("\t".join(full(x).replace("\t", " ") for x in r) + "\n")
import collections
n = collections.Counter(r[5] for r in I)
print(len(I), dict(n))
with open(os.path.join(LANE, "RESULTS", "work_control_entries_L19.txt"), "w", encoding="utf-8", newline="\n") as f:
    for r in I:
        if not r[1]:
            continue
        f.write(f"- item_id: {r[1]}\n  status: {r[5]}\n  code_ref: {full(r[6])}\n  test_ref: {full(r[7])}\n  result_ref: {full(r[8])}\n  evidence_kind: {r[9]}\n  limitation: {r[10]}\n")

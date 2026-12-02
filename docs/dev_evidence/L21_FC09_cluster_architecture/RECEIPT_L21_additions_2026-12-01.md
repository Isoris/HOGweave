# RECEIPT L21 additions: organization of tandem arrays and clusters (gfcarch 0.2.0, additions A1-A10) | 2026-12-01

> **SUPERSEDED IN PART (1 Dec, after the independent verifier): read `RECEIPT_L21_additions_fix_round_2026-12-01.md` first.**
> Sections 5, 5.1-5.3, 6 and 9 below are the EARLIER reading on the W32 table (not the table of record) and must not be cited.
> Withdrawn: "27 of 312 clusters partitioned against about 3 expected by chance" / "partition in about 9 %" (a single long step was
> called two subarrays; nothing survives a correction over clusters: now "one long step", 20 clusters on the record table, 0 subarrays);
> "density gradient not detected" (not testable at these cluster sizes); "about a quarter of interruption is another catalogued
> family" (15.9 % of another family unit); "first stable two-group structure" (one threshold on one 20-mer-sharing feature);
> hatching enzyme "duplicated as gene + spacer units" for Gar (Jaccard 0.30) and Mac "8 of 10 members in SD blocks" as nesting (a
> tandem unit of 3,568 bp); every TE number; "a later OrthoFinder run does not change these rows" (catalogue membership used
> orthogroups); TRIM16-like "45 / 41 members, two subarrays each" (record table: GFC008 clusters of 39 + 22 + 11 Gar and 29 + 18 + 6
> Mac, each large one with ONE long step holding 9 / 12 other genes); the rank-gap-2 list of agreeing flags.
> Sections 1-4, 7 and 8 (code, schema, commands, incidents) stand, with the 0.2.1 changes listed in the fix-round receipt.

Worker: Fable coding worker. Brief: `L39_architecture_spec_vs_L21\RESULTS\BRIEF_L21_additions_FABLE_2026-12-01.md` (A1-A10) + the
coordinator's points of 1 Dec (integrity from L08 states, flags of both lists, two validation tests, named loci, plot-ready tables).
Lane: `F:\data\_WL_GFC_SD_closure_2026-11-29\L21_FC09_cluster_architecture\`. Items: `ITEMS_L21_additions.tsv` (18 rows).
State in one line: all ten additions are coded, tested on fixtures and RUN on the two existing cluster tables (500-kb baseline; rank gap 2),
minimum 3 and 5, both haplotypes. The cluster tables are superseded (W32 baseline, 718 clusters, assembly v1.0 coordinates) or not the
manuscript rule (rank gap 2), and the copy universe is pre-freeze: these are first results, NOT validation and NOT numbers of record.
The author keeps the 500-kb rule for >= 3 and >= 5 copies (coordinator note of 1 Dec): the production run needs the 500-kb table of
record on v1.0.2 (L24 universe: 350 / 302 clusters), which is not the W32 table used here {data version}.

## 1. What was built (nothing of gfcarch 0.1.0 was edited)

The additions are a layer that runs AFTER a finished gfcarch run and reads its tables and the pair store. Proof that the runs of 30 Nov
are untouched: md5 of the 15 modules of 0.1.0 pinned in the tests; md5 of the 92 run tables before and after the additions
(`RESULTS\additions_2026-12-01\REGRESSION_md5_run_tables_before_...txt`, `..._after_...txt`: 92 compared, 0 changed); the element-removal
step recomputes every fingerprint of the model from the path table + pair store and reproduces the run (largest difference of a scaled
feature value 3.1e-06 in both runs = the 6 significant digits of the tables). `config.VERSION` is unchanged; the new version string is
`additions.VERSION = "gfcarch 0.2.0 additions (2026-12-01)"`, written on every new table.

| File | Content |
|---|---|
| `code\gfcarch\additions.py` | block `ADD` (every number a PROPOSAL), `ADD_FEATURES` (dictionary; `predeclared_in_shape_model = False` for all), `FLAG_RULES` (both lists in ONE block), pure functions A1-A6, A9, A10, integrity |
| `code\gfcarch\additions_run.py` | readers (run tables, FASTA through .fai, TE hits per chromosome, pair store, SD pairs, L08 states), per-cluster checkpoints, steps path / spacer / matrix / flags / family / damage / sens / named / plot |
| `code\gfcarch\additions_fixture.py` | synthetic loci with known answers + 29 control cells |
| `code\gfc_arch_additions.py` | command line (no argument: lists the runs, quick fixture check; never starts a real step by itself) |
| `code\run_additions.ps1`, `run_additions.sh` | one run, one process, lock folder, memory rule (start >= 1 GB free; pause under 500 MB; exit after 90 s short; resume) |
| `code\tools\summarise_additions.py`, `free_mb.py`, `make_bp_gap_cluster_table.py` | report; memory probe; cluster table of a bp-gap rule (100-kb third column: prepared, not run) |
| `code\tests\test_additions.py` | 35 tests |

## 2. State per addition

| # | Addition | Code | Fixture test (known answer) | Control | Run on | Output |
|---|---|---|---|---|---|---|
| A1 | multi-family composition | TESTED | H2B-like locus: 3 families, 3/5 genes, 3/5 steps exact; unrelated genes 0; no intervening gene = NaN; reversal | - (exact counts) | baseline, gap 2 | `additions_features_path.tsv`, `cluster_composition.tsv` |
| A2 | subarrays / change points (spacing; class path) | TESTED | 3 + 3 at a 300-kb gap; 3 subarrays; regular and gradient not cut; < 6 genes not tested | 18 cells: spacing POS- 30/30 x 3, NEG- 0/30 x 9 (regular, random positions, gradient); class POS- 17/30 (5 + 5, OUTSIDE the design range), 30/30, 30/30; NEG- 0/30 x 3 | both | `cluster_subarrays.tsv` + features |
| A3 | density gradient | TESTED | monotone rho 1, supported; regular not; sign flips on reversal | 9 cells: POS- 30/30 x 3; NEG- 0, 1, 0 and 0, 0, 1 of 30 | both | features |
| A4 | spacer / gene-body k-mer sharing, neighbour alignment | TESTED | k-mers = naive set; identical 1.0; reverse-complement copy 1.0; 1-kb insertion >= 0.9936; shuffled 0.0; TE-excluded variant; alignment identity / cover / strand | NEG- on real data: 2,000 spacer pairs of clusters on different chromosomes | both | D: `cluster_spacer_similarity.tsv`, `cluster_spacers.tsv`; `additions_features_spacer.tsv`, `spacer_NEG_random_pairs.tsv` |
| A5 | TE interruptions (unit kind te_insertion) | TESTED | 1,000 / 9,000 bp, 1 / 3 steps, member overlap flagged, 50-bp hit ignored | reference = chromosome-wide TE share (ratio column) | both (joint-library hits) | D: `cluster_te_units.tsv`; features |
| A6 | same-family clusters alike? | TESTED | planted families P = 1/500; no structure P > 0.05; same-chromosome pairs excluded | 2 cells: POS- 30/30, NEG- 0/30 | both | `family_architecture_similarity_test.tsv`, `..._per_family.tsv` |
| A7 | element removal on real loci | TESTED (run layer) | level 0 reproduces the run; one member removed shifts > 0 | level 0 = NEG- reference | both (baseline 18 draws, gap 2 30 draws) | `fingerprint_damage_real_loci.tsv` |
| A8 | ordered similarity matrix | TESTED (run layer) | export on the fixture run | - | both | D: `cluster_ordered_similarity_matrix.tsv`; `named_loci_ordered_similarity_matrix.tsv` |
| A9 | intra-cluster SD blocks | TESTED | 2 pairs, 3 blocks, 6 members; pair with a partner outside not counted | - | both (L04 pairs of 29 Nov, provisional) | `cluster_intra_sd_blocks.tsv`; features |
| A10 | bp-distance version of sequence segregation | TESTED | rho -1 on a planted locus; reversal | - | both | features |
| + | integrity from L08 per-copy states | TESTED | state mapping; shares; no state = NaN | - | both | features; `named_loci_gene_strip.tsv` |
| + | flags of both lists, overlaps, family profiles, Gar-Mac agreement | TESTED | engine: true / false / not evaluable | NEG- re-paired clusters (499) | both | `cluster_pattern_flags.tsv`, `pattern_flag_counts.tsv`, `pattern_flag_overlap_long.tsv`, `family_flag_profiles.tsv`, `homologous_pair_flag_agreement.tsv` |
| + | continuum with the added features | IMPLEMENTED (no fixture test) | - | NEG- unimodal reference of 0.1.0 | both | `continuum_with_added_features.tsv`, `..._assignments.tsv` |
| + | plot-ready tables + panel specifications | IMPLEMENTED | run-layer test writes them | - | both | `plot_ready\PLOT_i ... PLOT_v`; `PANEL_SPECS_architecture_figures_2026-12-01.md` |

Small tables: `RESULTS\additions_2026-12-01\<run>\` (`<run>` = `run_W32_gap500kb_baseline`, `run_FC04_rank_gap2`). Large tables and
checkpoints: `D:\_WL_GFC_SD_closure_2026-11-29_data\L21_additions_2026-12-01\<run>\`. Report with every number:
`RESULTS\additions_2026-12-01\REPORT_L21_additions_2026-12-01.txt`. Controls: `RESULTS\additions_2026-12-01\additions_control_results.tsv`.

## 3. Tests

Final runs on the final code, one python process at a time (log: `RESULTS\additions_2026-12-01\tests_additions_final_2026-12-01.log`,
1 Dec 11:52; the `NativeCommandError` lines in that log are PowerShell echoing unittest's stderr, not failures):
```
> python -B -W error -m unittest tests.test_additions.TestRegression ... TestControlsQuick     (pure functions + 29 control cells at 10 loci)
Ran 30 tests in 19.145s   OK        (wall 27 s)
> python -B -W error -m unittest tests.test_additions.TestRunLayerOnTheFixtureRun               (readers, checkpoint resume, level-0 regression, run folder untouched)
Ran 5 tests in 80.754s    OK        (wall 90 s)
> python -B -W error -m unittest tests.test_gfcarch                                             (the 0.1.0 suite, unchanged)
Ran 38 tests in 35.733s   OK        (wall 50 s)
```
73 tests, 0 failures; each file under the 5-minute budget (on the loaded machine earlier the same 30 took 149-156 s).
Controls at 30 loci per cell (`additions_control_results.tsv`, plan written before the run; POS- passes at >= 24/30, NEG- at <= 1/30):
28 of 29 cells inside their criterion; 1 OUTSIDE the design range: class change point 5 + 5 genes 17/30 (2 of 252 orders are as split:
P cannot reliably reach 0.01; the class change point needs about 8 genes per side). Not covered by a fixture test: the sensitivity fit
(`step_sens`) and the genome-reading part of the spacer / TE steps (real FASTA and npz only; their pure functions are tested).

Two-group cut of the sensitivity fits (end of the same log; `passes` = types rule; medians per group):

| Fit | Group sizes | passes | spacer sharing | gene-body sharing | protein similarity |
|---|---|---|---|---|---|
| baseline, minimum 5, 0.1.0 features | 383 / 21 | no | 0.002 / 0.039 | 0.03 / 0.43 | 0.50 / 0.94 |
| baseline, minimum 5, + added | 321 / 82 | no | 0.002 / 0.039 | 0.02 / 0.36 | 0.46 / 0.88 |
| baseline, minimum 7, + added | 181 / 55 | yes | 0.002 / 0.041 | 0.02 / 0.33 | 0.44 / 0.75 |
| gap 2, minimum 5, + added | 281 / 66 | yes | 0.002 / 0.047 | 0.02 / 0.41 | 0.49 / 0.71 |
| gap 2, minimum 7, + added | 166 / 39 | yes | 0.002 / 0.022 | 0.01 / 0.34 | 0.42 / 0.67 |

The smaller group (39-82 loci, 26-45 families, both haplotypes) = clusters whose gene bodies share about a third of their 20-mers.

## 4. Definitions and schema of the new outputs (measures were fixed before coding)

- step = interval between two consecutive member genes; step distance = max(0, start of the next member - end of the member) (as the
  0.1.0 feature); spacer = the sequence of one step.
- A1: `n_other_catalogue_families` (distinct catalogue label ids on non-member genes between members), `other_family_gene_share`
  (those genes / intervening genes; NaN without an intervening gene), `steps_with_other_family_fraction`. One gene can carry several
  label ids (histone labels overlap), so the count of families can exceed the number of gene types {definition}.
- A2 spacing: boundary step = larger than both sides: contrast = log10(distance + 1) - max(median of the left steps, median of the
  right steps); null = the same genes at random non-overlapping positions in the same span (199 draws, alpha 0.01); a call also needs
  a ratio >= 5; minimum 3 genes per subarray; recursion to depth 3; not tested below 6 genes. A2 class path: best split of the class
  path by Jensen-Shannon divergence against the order null, per identity cut-off; `class_cp_supported_cutoffs` counts the cut-offs.
- A3: |Spearman| of step distance vs step order, same spatial null; >= 6 steps.
- A4: canonical exact k-mers (both strands), k = 20 and k = 13; similarity of two elements = shared k-mers / k-mers of the smaller
  element; spacers of 200 bp - 50 kb without N; gene bodies (genomic, introns included) <= 50 kb; `c20_te_excluded` = after annotated
  TE bases are set to N; local alignment (match 2, mismatch -3, gap 5 / 2, both strands) only for NEIGHBOURING spacers <= 10 kb that
  share >= 5 % of their 13-mers. Limit of exact 20-mers: below about 90 % identity nearly nothing is shared.
- A5: TE hit >= 100 bp; `te_bp_share_of_spacers`; `steps_with_te_fraction` (>= 500 bp TE in the step); a hit overlapping a member is
  flagged, not an interruption; `te_share_spacers_over_chrom` = ratio to the chromosome-wide share.
- A9: SD pair with both copies inside the cluster span; block = merged copies; member in a block = >= half of the gene.
- A10: Spearman of bp distance between gene midpoints vs protein similarity.
- Integrity: state of the member in the L08 candidate tables (`TRIM_candidates.tsv`, `CTL_candidates.tsv`): tree_eligible_model /
  fragment / length_outlier / no_family_domain / internal_stop / no_protein_in_panel. Never the LiftOn transfer flag.
- Flags: `additions.FLAG_RULES`, 20 rows: P1-P6 (+ P4s, P5u, P6x), S1-S6 (+ S3x, S4c, S6x), X1, X2; the `x` rows are the L39 proxy
  rules kept for comparison. A flag is True / False / empty (not evaluable: a needed value is undefined). Flags are descriptive and
  overlap; they are never classes.
- No orthogroup id is read or written by any addition ("other catalogue family" = catalogue label ids GFC...; stated in the header of
  the tables written after 10:59). A later OrthoFinder run does not change these rows. The L08 state tables carry an orthogroup
  column of the 17-species run; it is not read.

## 5. What the first runs show (baseline | rank gap 2; clusters counted once: 335 Gar + 298 Mac | 314 + 282)

Called / tested, with the false-call expectation at alpha 0.01:
- **Subarrays (A2)**: 27 / 312 tested (13 Gar, 14 Mac; about 3 expected by chance) | 14 / 270 (about 2.7); the L39 proxy flagged
  110 | 59 clusters. No baseline cluster is cut into three or more; under gap 2, 5 are. Where cut, the larger subarray holds 0.56-0.62 of
  the members (medians). Supported provisionally: internal partition exists in about 9 % of the testable 500-kb clusters.
- **Density gradient (A3)**: 4 / 243 | 3 / 210: equal to the false-call expectation (2.4 | 2.1). Not detected; power validated on
  synthetic loci only (30/30 from 8 genes). The L39 proxy (40 | 35 clusters at |rho| >= 0.5) is what random positions give.
- **Class change point (A2)**: at >= 3 of 5 cut-offs in 15 / 297 | 12 / 258 (5 tests per cluster: no single expectation; descriptive).
- **Multi-family composition (A1)**: baseline: 134 of the 417 clusters with intervening genes hold a gene of another catalogue family;
  1,045 of 4,266 intervening genes (24 %). Gap 2: 36 of 230; 61 of 374 (16 %). So about a quarter of "interruption" under the 500-kb
  rule is another catalogued family, not an unrelated gene.
- **Spacer homology (A4)**: spacer sharing per cluster 0.002 (IQR 0.001-0.011, n 494) | 0.003 (0.000-0.012, n 525); gene bodies 0.021
  (0.002-0.116) | 0.031 (0.005-0.140). Clusters with spacer sharing >= 0.5: 7 / 494 | 10 / 525. NEG- unrelated spacers: median
  0.0001, q99 0.034, none >= 0.1 of 2,000 | q99 0.041, 0.3 % >= 0.1. Among step pairs whose gene bodies share >= half of their
  20-mers, the spacers share too in 0.00 (IQR 0.00-0.15, 149 clusters) | 0.00 (0.00-0.17, 160). Reading (question Q5): in most
  clusters homology does not extend into the intergenic sequence at the 20-mer level; a few arrays (hatching enzyme) are duplicated
  as gene + spacer units. Observation; exact 20-mers miss anything below about 90 % identity.
- **TE (A5)**: joint-library annotation covers 0.69 (IQR 0.54-0.79) of the spacer bp | 0.74 (0.64-0.82), 1.31 x | 1.41 x the
  chromosome-wide share, and 0.59 (0.36-0.77) | 0.66 of the MEMBER GENE BODIES (64 baseline clusters >= 0.9; histone H2B and the
  single-exon TAAR genes 0.86-1.00). So the joint library holds entries made of multi-copy gene sequence {annotation}: these TE numbers
  are an upper bound and the TE-excluded spacer value can remove real duplicated sequence. Needs a library filter before any text.
- **Intra-cluster SD blocks (A9)**: clusters with >= 1 intra-cluster SD pair 96 / 633 | 59 / 596; with a block holding >= 2 members
  7 | 5; >= half of the members in blocks 5 | 3 (flag S6).
- **Integrity**: 636 | 553 members carry an L08 state (73 | 105 clusters; TRIM and C-type lectin repertoires only): tree-eligible share
  per cluster 0.77 (IQR 0.50-1.00) | 0.75 (0.67-1.00); fragment share 0.07 (0.00-0.33) | 0.00 (0.00-0.33).
- **Flags** (minimum 3, Gar / Mac true of evaluable), baseline: P1 31 / 24 of 335 / 298; P2 58 / 43; P3 4 / 4; P4 137 / 115; P5
  175 / 150 (P5u, at most half other-family: 145 / 128); P6 13 / 14 of 166 / 146; S1 12 / 10; S3 2 / 2 of 127 / 116; S4 83 / 67 of
  253 / 223; S6 1 / 4; X1 52 / 41; X2 3 / 4 of 260 / 234. None of P1-P6: 52 / 56; one: 161 / 142; two or more: 122 / 100.
  Gap 2: P1 51 / 40 of 314 / 282; P2 69 / 50; P3 11 / 3; P4 87 / 71; P5 38 / 38; P6 9 / 5 of 146 / 124; S4 80 / 61; X1 9 / 13.
  The L39 rules recomputed here reproduce the L39 table where the eligible set is the same (P2, P3, P6 proxy, S1, S6 proxy exact;
  P1, P4, P5, S4 lower by 0-10 because L39 counted second family labels and masked clusters of 3-4 genes as eligible {definition}).
- **Gar-Mac agreement of flags** inside homologous cluster pairs (one pair per family; 146 | 123 pairs; 15 flags, Bonferroni 0.0033,
  smallest possible P 0.002): more concordant than re-paired clusters for P1, P2, P4, P4s, P5, P5u, P6, S4, X1 in the baseline
  (concordance 0.77-0.98 vs NEG- 0.53-0.87) and P1, P2, P3, P4, P5, P5u, S4, S4c, X1 under gap 2; not for S1, S3, S6, X2 (rare
  flags cannot differ from re-pairing). Per family, mean |share Gar - share Mac| over flags 0.06 (IQR 0.03-0.09; 21 families with
  >= 3 clusters per haplotype) | 0.06 (0.04-0.10; 24).

### 5.1 The two validation tests
- **A6, independent clusters of one family alike?** Yes, modestly, in every one of the 16 tests (8 per run; plan written before the
  run; Bonferroni 0.00625 per run): the within-family fingerprint distance is 0.82-0.88 of the permuted-label value in the baseline
  (P 0.002-0.006; 24-48 families) and 0.80-0.89 under gap 2 (P 0.002-0.008; one test, minimum 3 Gar different chromosomes, P 0.008,
  does not pass the corrected limit). The scope "pairs on different chromosomes only" gives the same ratio, so pieces of one array do
  not carry it. Supported provisionally: family identity predicts architecture weakly (12-20 % closer than random), not strongly.
- **A7, element removal on real loci**: one member removed moves a locus by 0.11 SD on axis 1 (IQR 0.04-0.23; q95 0.52) and 0.19 SD
  on axis 2 (0.07-0.49; q95 1.35) in the baseline; 20 % removed: 0.17 (0.08-0.30) and 0.25 (0.10-0.56). Gap 2: 0.14 / 0.21 and
  0.19 / 0.27. The axis positions tolerate missing copies (medians well under a quarter of an SD); the candidate cuts do not (baseline
  k = 2 index 0.60-0.70 from 5 % on, k >= 3 0.15-0.50; gap 2 k = 2 falls to -0.02 with one member removed), as expected for cuts of a
  continuum.

### 5.2 Does the continuum hold?
- With the 0.1.0 features: yes, as on 30 Nov (reference fits here: no cut passes the rule in either run, minimum 5 or 7).
- **With the added features in the model (sensitivity, NOT predeclared) a two-group cut passes the types rule in 3 of 4 fits**:
  baseline minimum 7 (236 loci; silhouette 0.25 vs NEG- 0.14; subsample index 0.89, IQR 0.84-0.93), gap 2 minimum 5 (347 loci; 0.29 vs
  0.14; 0.85, 0.76-0.90) and gap 2 minimum 7 (205; 0.23 vs 0.13; 0.81, 0.73-0.86); baseline minimum 5 does not (0.73, 0.64-0.81;
  there the spacer feature is dropped by the 95 % rule). The axis that carries the cut is nucleotide sharing of gene bodies and
  spacers (loadings +0.4 to +0.6), i.e. arrays whose copies still share DNA 20-mers against the rest. Group sizes and medians:
  section 3 (end of the test log) and `continuum_with_added_features_assignments.tsv`.
- How to read it: this is the first stable two-group structure in the lane, and it is a property of sequence divergence between copies
  (a proxy of duplication age), not of gene order, orientation or spacing. It rests on features chosen after the continuum result was
  seen, on zero-inflated features for which the unimodal reference is imperfect (L21 limit 3), and on unfrozen tables. The six
  patterns stay descriptive flags. The author decides whether "arrays with shared DNA" becomes a reported group (choice 2 below).

### 5.3 Named loci (baseline; largest cluster of the name per haplotype)
- TRIM16-like Gar LG02 3.77-5.57 Mb (45) / Mac LG08 40.86-42.05 Mb (41): two subarrays each (largest 0.56 / 0.59; P 0.005); no
  gradient; spacers not shared (0.002 / 0.002) while gene bodies share 0.14 / 0.27; 1 other catalogue family (hatching enzyme label,
  3 genes); L08 states: 34 / 25 tree-eligible, 9 / 11 fragments; flags P2 P4(Gar) P4s P5 P6 (+ P3 in Mac). Under gap 2 the locus is
  pieces (largest 17 / 6 copies).
- C-type lectin Gar LG20 17.52-22.73 Mb (64) / Mac LG11 16.63-21.39 Mb (61): not partitioned by the test (P 0.015 / 0.28; the L39
  proxy flags both); class change point at 4 of 5 cut-offs in Gar only; nothing shared at the DNA level (gene bodies 0.006 / 0.009);
  L08: 47 / 31 tree-eligible, 6 / 20 fragments; flags P4 P5.
- Hatching enzyme Gar LG03 1.49-1.74 Mb (7) / Mac LG14 22.01-22.11 Mb (10): one class; spacers shared 0.62 / 0.72 (TE excluded 0.71 /
  0.66), gene bodies 0.72 / 0.66; where gene bodies are shared the following spacer is shared in 1.00 / 0.91 of the step pairs:
  duplicated as gene + spacer units; neighbour spacer identity 0.98; Mac: 8 of 10 members inside intra-cluster SD blocks (S6);
  flags X2 (+ S1, S4, S6 in Mac; P5 in Gar).
- H2B Gar LG28 19.03-19.35 Mb (8) / Mac LG12 0.09-1.54 Mb (42): other catalogue families 4 / 3 (the other histone labels); 0.77 / 0.61
  of the intervening genes; flag X1 multi-family composite with P5; Mac: gene bodies share 0.89, spacers 0.21 (0.10 TE excluded);
  gene bodies 100 % inside joint-library "TE" entries {annotation}.
- miR-430, 5S: not in the cluster table (protein-coding LiftOn genes only). What an adapter needs: (1) a GFF with one `gene` record per
  unit (config `genes.<hap>.gff` takes a list: config only); (2) cluster-table rows listing the units (config only); (3) a nucleotide
  pair-similarity source for the sequence classes: the 0.1.0 pipeline reads protein FASTA only, so units without protein become one
  class each and the class-dependent features are void; `seqclass.Similarity.from_pairs` exists as the plug but the pipeline has no
  config switch for it (about 20 lines in `pipeline.similarity_and_classes`, a new 0.1.x version and a regression run). The additions
  that need no class (A1, A2 spacing, A3, A4, A5, A9) would run as they are.

## 6. Where a provisional result could be read as supported
1. The two-group cut with added features (5.2): sensitivity only.
2. "TE interruptions": the joint library overlaps 59-66 % of member gene bodies; no TE sentence without a library filter.
3. A6: significant but small (ratio 0.80-0.89); "families prefer architectures" would overstate it.
4. Spacer homology is "not shared at 20-mers", not "not homologous": divergent spacers are invisible to exact k-mers.
5. Integrity shares are L08 tree-eligibility states of two families, not a genome-wide completeness call.
6. A2 calls: 9-10 x the false-call expectation, but the null is "random positions in the span"; clusters called by a 500-kb gap rule
   are clumpier than that by construction.
7. Everything: W32 table (v1.0 coordinates, 718 clusters), not the 500-kb table of record (L24 universe) {data version}.

## 7. Limits and incidents
- A7 baseline used 18 draws, not 30 (projected 2,394 s > the 1,500 s budget at 64 ms per locus on the loaded machine); gap 2 used 30.
- The session stopped three times (memory). Twice the damage step was lost (it had no checkpoint then; it has one per level now).
  Once two instances wrote to one folder for about 2 minutes {execution}: the spacer checkpoint was checked afterwards (633 clusters,
  0 broken lines, 17 clusters written twice, first copy used); the wrappers now take a lock folder.
- Memory guard: the process pauses under 500 MB free and exits after 90 s short (my reading of "stop a run under 500 MB": free memory
  on this machine swings by several hundred MB within seconds, an immediate exit made no progress). The checkpoint reader keeps long
  row lists on disk (the first version loaded 130 MB of TE rows into memory).
- Tables written before 10:59 (path, spacer, flags, family of the baseline) lack the header line about orthogroups; content is the same.
- Parasail alignment only for neighbouring spacers that share 13-mers (1.7 s per pair on this machine); non-neighbours by k-mers only.
- Not done: full self-alignment of clusters (WSL aligner: needs the author's go); TE class composition of interruptions (entry ids
  only); recovered partial copies as units (waits for the catalogue freeze); outgroup conservation (out of this round).
- NOT RUN: the 100-kb third column. It is one parameter of the existing caller (`gfcrank.legacy_gap_clusters`), but a gfcarch 0.1.0
  run on a new table was needed first (order nulls + model, memory) and the author keeps the 500-kb rule. Prepared as three commands
  in the header of `code\tools\make_bp_gap_cluster_table.py`.
- No manuscript comment was looked up (coding order): no COMMENT_REPLIES file.

## 8. The one command for the production run after the catalogue freeze (from `code\`)
```
python -B gfc_arch.py run --config config\run_<final 500-kb table>.json --out ..\RESULTS\run_<name>      (0.1.0, unchanged; new JSON only)
powershell -File run_additions.ps1 -run run_<name>                                                       (all nine steps, resumable)
python -B tools\summarise_additions.py
```
Measured: gap 2 complete in 1,741 s (path 127 s, spacer 640 s, damage 715 s with 30 draws, sensitivity fits about 250 s).

## 9. Choices for the author
1. TE annotation for interruptions: (a) joint-library hits as they are (upper bound; gene-family entries inside), (b) the same after
   removing library entries that match protein-coding gene families (TE lane to supply the list), (c) no TE sentence in this round.
2. The two-group result with added features: (a) keep "continuum, flags only" (predeclared model), (b) report "arrays whose copies
   share DNA" as one descriptive group with its test, labelled exploratory, (c) make nucleotide sharing a predeclared feature for the
   production run and let that run decide.
3. Flag rules (`FLAG_RULES`): accept, or edit thresholds (0.8 / 0.9 / 0.25 / ratio 5 / 0.5).
4. P6 / S3: replace the L39 proxies by the tested calls (27 instead of 110 partitioned clusters; gradient not detected)?
5. Integrity: extend the L08 state tables to all families (HOGweave eligibility codes) or report TRIM16-like and C-type lectin only?
6. miR-430 and 5S: build the non-coding adapter (pipeline change), or keep them in their own lanes with the A4 / A5 measures only?
7. Cluster table for the production run: the 500-kb table of record (L24) must be given as a file; confirm.

## 10. Work-control entries
agent: FABLE_L21_additions
lane: WL12 / L21_FC09_cluster_architecture (additions)
receipt: F:\data\_WL_GFC_SD_closure_2026-11-29\L21_FC09_cluster_architecture\RECEIPT_L21_additions_2026-12-01.md
items_file: F:\data\_WL_GFC_SD_closure_2026-11-29\L21_FC09_cluster_architecture\ITEMS_L21_additions.tsv
L21A.A01-A10, L21A.B01, L21A.B02: TESTED (fixtures) + RUN on first tables (not validation)
L21A.B03, L21A.B04: IMPLEMENTED + RUN
L21A.B05: TESTED (regression: 0 of 92 run tables changed; 15 modules byte-identical)
L21A.B06: NOT_RUN (prepared); L21A.B07: NOT_IMPLEMENTED (adapter described); L21A.B08: DEFERRED
closes of the L21 receipt of 30 Nov, section 10.5: change points (L21.I09), fingerprint-level damage on real loci (L21.I33)
evidence_kind: fixture tests + first runs on superseded / unchosen cluster tables
validated: no
author_decisions_open: TE library filter; two-group sensitivity result; flag rules; non-coding adapter; production cluster table

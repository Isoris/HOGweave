# RECEIPT L21 additions, FIX ROUND after the independent verifier (gfcarch 0.2.1) + production run on the cluster table of record | 2026-12-01

Worker: Fable coding worker. Source: `RESULTS\additions_2026-12-01\verifier\REPORT_L21_additions_verifier_2026-12-01.txt` (U01-U13) and the
coordinator's ten fix points. One bounded round. Lane: `F:\data\_WL_GFC_SD_closure_2026-11-29\L21_FC09_cluster_architecture\`.
State in one line: every fix point is coded with at least one test and RUN on the cluster table of record (500-kb rule, >= 3 members,
L24 universe: 350 Gar / 302 Mac clusters; >= 5: 233 / 195 = the L24 numbers). Pre-freeze: 915 member slots of the earlier (W32)
clusters, and 1,140 of the 8,084 W33 member rows behind this table, entered the catalogue through the orthogroup rule (M046, name +
orthogroup; verifier U12): a catalogue rebuilt after the author's OrthoFinder rerun changes these rows {data version}. No number here
is a number of record.

## 1. Files
| What | Where |
|---|---|
| Fix functions (pure) | `code\gfcarch\additions_fix.py` (new); `additions.py` = version 0.2.1 + flag rules; `additions_run.py` calls the fixes |
| Tests of the fixes | `code\tests\test_additions_fix.py` (14 tests, one or more per fix) |
| Record cluster table + config | `RESULTS\inputs_derived\clusters_bp_gap_500kb_v1.0.2_2026-12-01.tsv` (caller `gfcrank.legacy_gap_clusters`, read-only, as L24); `code\config\run_L24_gap500kb_record.json`; carried pairs `RESULTS\inputs_derived\pairs_carried_to_L24_gap500kb_record.tsv` (288) |
| gfcarch 0.1.0 run on it (code unchanged) | `RESULTS\run_L24_gap500kb_record\` (545 s) |
| Additions on the record run | `RESULTS\additions_fix_2026-12-01\run_L24_gap500kb_record\` (+ `plot_ready\PLOT_i ... PLOT_v`); large tables `D:\_WL_GFC_SD_closure_2026-11-29_data\L21_additions_fix_2026-12-01\run_L24_gap500kb_record\` |
| Report | `RESULTS\additions_fix_2026-12-01\REPORT_L21_additions_fix_round_2026-12-01.txt` |
| Panel specifications (replace the earlier file) | `RESULTS\additions_fix_2026-12-01\PANEL_SPECS_architecture_figures_fix_round_2026-12-01.md` |
| TE library filter input | `RESULTS\additions_fix_2026-12-01\run_L24_gap500kb_record\te_library_entries_over_member_genes.tsv` |
| Earlier table (kept, not to be drawn or cited) | `RESULTS\additions_2026-12-01\run_W32_gap500kb_baseline\`, `run_FC04_rank_gap2\` (0.2.0) |
New tables of the record run: `cluster_spacing_boundaries.tsv`, `gradient_power_table.tsv`, `cluster_intervening_genes.tsv`,
`cluster_intra_sd_pairs.tsv`, `continuum_with_added_features_assignments.tsv`; changed: `cluster_intra_sd_blocks.tsv` (+ `block_reading`),
`homologous_pair_flag_agreement.tsv` (two nulls), `cluster_pattern_flags.tsv` (+ `counted_once`; named clusters that are a second label
of a locus are measured on their own member set and enter no count), spacer pair table (+ `j20`, `shared_over_larger`,
`c20_lowcomplexity_removed`). Renamed column: `X2_spacer_homology` -> `X2_spacers_share_20mers`; new flag column `X3_one_long_step`;
in the pair-agreement table `NEG_repaired_*`, `p_more_concordant_than_repaired` -> `NEG_free_repairing_*`, `p_free_repairing`, plus
`NEG_size_stratified_*`, `p_size_stratified`, `passes_bonferroni_size_stratified`. All other plot-ready column names are unchanged.

## 2. Fix by fix
| # | Verifier | What was changed | Test | Result on the record table |
|---|---|---|---|---|
| 1 | U01 subarrays (HIGH) | `spacing_structure` + `structure_calls`: one boundary step per cluster; (a) two nulls beside each other (random positions; the cluster's own steps reshuffled); (b) 999 draws, no early stop, Benjamini-Hochberg over the tested clusters, P printed (resolution 0.001); (c) >= 3 members each side; a 'subarrays' call needs q <= 0.05 under BOTH nulls, ratio >= 5 and no other gene in the boundary; otherwise 'one long step' is its own state with the step length and the number and labels of the genes inside; (d) `strand_runs` descriptor; (e) side summary = median of >= 3 steps, else the larger step. P6 / S2 now read the new call; flag X3 = one long step | TestU01 (5) | 299 tested: 'subarrays' 0; 'one long step' 20 (11 Gar / 9 Mac; step 309 kb, IQR 125-379; the single largest step in 19; holds other genes in 15, >= 5 in 8); position null: P <= 0.01 in 26, q <= 0.05 in 20; step-shuffle null: 0 with P <= 0.01 |
| 2 | U02 gradient | `gradient_power`: planted gradients at the OBSERVED spacing variability (log10 SD 0.53), sizes 8-100, 60 loci per cell; cluster state 'not testable at this size' below the smallest size with power >= 0.8; S3 evaluable only above it | TestU02 | power for a tenfold gradient: 0.12 (8 members), 0.13 (10), 0.22 (15), 0.42 (25), 0.77 (40), 0.93 (60), 0.98 (100); threefold never above 0.45. 231 clusters 'not testable at this size', 348 not tested (< 6 steps), 7 at a testable size (1 supported) |
| 3 | U03 composition | `Catalogue` (W34 copy table: label -> family unit R1; broad labels) + `classify_intervening`: four classes + no label; headline, X1 and P5u on 'other family unit' only | TestU03 | 3,834 intervening genes: other family unit 609 (15.9 %), own label elsewhere 26, same family unit 99, broad label only 392, no catalogue label 2,708; 97 clusters hold a gene of another family unit; X1 38 Gar / 28 Mac |
| 4 | U04 spacers | `spacer_matrix_v2`: Jaccard and shared / larger beside containment, lengths, and a second column with low-complexity 20-mers removed (rule: a 20-mer equal to itself shifted by 1-6 bases); headers say "share exact 20-mers" | TestU04 (2) | per cluster containment 0.002 (IQR 0.001-0.010, n 464), Jaccard 0.001 (0.000-0.003), low-complexity removed 0.002 (0.000-0.010); containment >= 0.5 in 10 of 464, Jaccard >= 0.5 in 6 |
| 5 | U05 SD blocks | `sd_blocks_v2`: each intra-cluster pair is 'self-offset' or 'separate copies'; a block of self-offset pairs only reads "tandem unit of n bp (offset)"; S6 from separate-copy pairs only | TestU05 (2) | 152 pairs in 90 clusters: 42 self-offset, 110 separate; blocks of >= 2 members: 3 clusters self-offset only, 3 with separate copies; S6: 0 Gar / 2 Mac |
| 6 | U06 agreement | `stratified_agreement`: re-pairing within size classes (quartiles of log members of both sides) beside the free re-pairing, 1,999 draws; Bonferroni marks from the stratified null | TestU06 | 130 pairs, 15 flags (limit 0.0033): 8 pass the stratified null (P1, P2, P4, P5, P5u, S4, X1, X3); P4s (0.004) and S4c (0.008) pass only the free one |
| 7 | U09 two groups | `single_threshold`: the best single model feature and gene-body sharing against each two-group cut; wording changed; feature kept as a continuous descriptor | TestU09 | see 3.4 |
| 8 | U10 TE | `tools\te_entries_over_members.py`: per library entry, hit bp over member genes and over member CDS (CDS found for 4,070 of 4,905 member genes), clusters and families hit; NO TE number in the report or the summary tool | (tool; no unit test) | 11,658 entries touch member genes; top over CDS: MacE00549 265 kb (58 clusters, 3 labels), MacE00525 132 kb (2 clusters, 1 family), GarE00665 118 kb, MacE00278 93 kb; 205 entries meet the candidate rule (>= 1 kb of member CDS, <= 2 family labels) |
| 9 | U12 inputs | production run on the record table (projection written first from the 30 largest clusters: 35-40 min; real: 1,450 s + 348 s for the second pass); W32 kept as "earlier table"; crosswalk in section 4 | run-layer tests | section 3 |
| 10 | U13 wording | new report and panel specifications; the earlier receipt and panel file carry a banner; statements withdrawn in section 5 | - | - |

Not changed (verifier: HOLDS): byte identity of the 92 run tables (0 changed, rechecked after this round); same family alike (A6);
element removal (A7); SD pair counts; Mac hatching enzyme spacer sharing.

## 3. SAFE observations on the record table (wording as given; numbers wait for the frozen catalogue)
Clusters counted once: 312 Gar + 274 Mac = 586 of the 652 (66 are a second label of a locus or lie in a masked interval);
>= 5 members: 209 / 176.
1. **Spacers do not share exact 20-mers in most clusters.** Per cluster, spacer pairs share 0.002 of the 20-mers of the smaller
   spacer (IQR 0.001-0.010; n 464 clusters with >= 2 usable spacers); Jaccard 0.001 (0.000-0.003); member gene bodies 0.020
   (0.002-0.125; n 583). 10 of 464 clusters reach 0.5 (6 by Jaccard). NEG- spacers of clusters on different chromosomes: median
   0.0000, q99 0.038 (2,000 pairs). Wording: "do not share exact 20-mers", not "not homologous".
2. **Hatching enzyme, Mac LG14 22.01-22.11 Mb (10 members; strand runs 9+ 1-): a tandem unit of about 3.6 kb.** 8 usable
   spacers; containment 0.72, Jaccard 0.55 (length ratio 2.0); gene bodies 0.66 (Jaccard 0.49); one self-offset SD pair with an
   offset of 3,568 bp covering 8 of 10 members = the array aligned against itself, not nesting.
3. **Clusters of one family are weakly more alike than clusters of different families**: within-family fingerprint distance 0.80-0.87
   of the permuted-label value in all 8 tests (P 0.002 in 7, 0.006 in 1; Bonferroni 0.00625; 25-51 families per test), the same for
   pairs on different chromosomes only.
4. **The fingerprint axes tolerate one missing member**: median shift 0.12 SD on axis 1 (IQR 0.05-0.26; q95 0.6) and 0.19 SD on
   axis 2 (0.07-0.46; q95 1) over 385 loci and 30 draws; 20 % of the members removed: 0.19 and 0.24 SD.
5. **Flags agree between the haplotypes beyond size-matched re-pairing for 8 of 15 flags** (130 homologous pairs, one per family;
   P 0.0005-0.001 at a limit of 0.0033): homogeneous tandem (concordance 0.92 vs 0.80), multi-variant tandem (0.83 vs 0.66), mixed
   orientation (0.83 vs 0.62), interrupted (0.88 vs 0.58; by unrelated genes 0.87 vs 0.58), sequence-partitioned (0.80 vs 0.59),
   multi-family composite (0.97 vs 0.91), one long step (0.96 vs 0.89; 92 evaluable pairs).
Also carried by the tables, as descriptions: 15.9 % of the intervening genes (609 / 3,834) belong to another family unit, in 97
clusters; 20 clusters have one intergenic step much longer than its neighbours (a consequence of the 500-kb joining rule, 15 of them
holding other genes); 283 of 586 clusters are one strand run, 129 two, 174 three or more.

### 3.4 The two-group cut (U09), reported as what it is
With the 0.1.0 features no cut passes (as before). With the added features a two-group cut passes the types rule at minimum 5 (366
loci; subsample index 0.98) and minimum 7 (230; 0.90). ONE threshold on ONE feature reproduces it: minimum 5: spacer sharing of exact
20-mers >= 0.024 puts 99.2 % of the loci on the same side (Jaccard of the smaller group 0.94); minimum 7: gene-body sharing >= 0.136,
93.5 % (Jaccard 0.72). So it is a threshold on a zero-inflated continuous descriptor (do copies and spacers still share DNA 20-mers),
not a type of architecture. It stays a continuous column (`spacer_sim_median`, `gene_body_sim_median`); no group is named.

## 4. Before / after (every number that changed; before = 0.2.0 on the W32 table, after = 0.2.1 on the record table)
Two causes act together and are tagged: {data version} = W32 table (633 clusters counted once, broad labels, v1.0 coordinates) ->
record table (586); {definition} = the rule changed in this round. Where the verifier recomputed the new rule on the W32 table, that
number is given in the last column, so the two causes can be told apart.

| Quantity | Before | After | Cause | New rule on the W32 table (verifier) |
|---|---|---|---|---|
| clusters counted once, Gar / Mac | 335 / 298 | 312 / 274 | {data version} | - |
| "partitioned" clusters (P6 / S2) | 27 of 312 tested, "about 3 expected by chance" | 0 of 299 'subarrays'; 20 'one long step' | {definition}: null of random positions is too narrow; no correction over clusters; a single long step was called two subarrays | 0 of 27 under the step-shuffle null; none after BH at 199 draws |
| calls surviving BH, position null | not computed | 20 of 299 (26 at uncorrected P <= 0.01) | {definition}: 999 draws, BH | - |
| density gradient | "4 / 243: not detected" | 4 / 238 calls; 231 clusters "not testable at this size" (power >= 0.8 only from 60 members for a tenfold gradient) | {definition}: power was measured on near-noiseless plants | power 0-7 % for 8-10 genes |
| intervening genes of another family | 1,045 of 4,266 (24 %), 134 clusters | 609 of 3,834 (15.9 %) of another family UNIT, 97 clusters | {definition}: overlapping catalogue units and broad labels counted as "other family" (+ {data version}) | 619 of 4,266 (15 %), 98 clusters |
| flag X1 multi-family composite, Gar / Mac | 52 / 41 | 38 / 28 | same | 66 in all |
| flag P5u, Gar / Mac | 145 / 128 | 143 / 120 | same | - |
| spacer sharing, clusters >= 0.5 | 7 of 494 (containment) | 10 of 464 (containment); 6 by Jaccard | {data version}; Jaccard added {definition} | - |
| Gar hatching enzyme spacers | "0.62: duplicated as gene + spacer units" | containment 0.62, Jaccard 0.30, 4 of 6 spacers usable, length ratio 3.4: "partly share exact 20-mers"; no unit stated | {definition}: containment of 6-kb spacers in a 20-kb spacer | Jaccard 0.297 |
| intra-cluster SD pairs / clusters | 162 / 96 | 152 / 90 | {data version} | - |
| blocks with >= 2 members | 7 clusters "nested" | 3 clusters tandem unit (self-offset only) + 3 with separate copies | {definition}: a self-offset pair is the array against itself | 49 of 162 pairs self-offset; 4 of 7 clusters self-offset only |
| flag S6 nested, Gar / Mac | 1 / 4 | 0 / 2 | same | - |
| Mac hatching enzyme, SD reading | "8 of 10 members in intra-cluster SD blocks (S6)" | "one self-offset pair, offset 3,568 bp, covers 8 of 10 members: tandem unit of about 3.6 kb" | same | 3,568 bp |
| Gar-Mac agreement, flags passing | 9 of 15 (free re-pairing, 499 draws, P floor 0.002) | 8 of 15 under size-stratified re-pairing (1,999 draws); 10 under free re-pairing | {definition}: free re-pairing ignores cluster size (+ {data version}; P6 is now never true, X3 is new) | baseline 9 hold; rank gap 2: 4 of 10 |
| two-group cut | "first stable two-group structure" (3 of 4 fits) | one threshold on one feature reproduces it in 93.5-99.2 % of loci | {definition}: a zero-inflated feature makes a bimodal axis | 93-97 % |
| TE share of spacers / member bodies | 0.69 / 0.59 reported | NOT reported; entry list for the filter instead | {annotation}: the library covers member coding sequence | CDS median 0.93 in 20 clusters |
| same family alike, ratio | 0.82-0.88 | 0.80-0.87 | {data version} | holds |
| one member removed, axis 1 / 2 | 0.11 / 0.19 SD (18 draws) | 0.12 / 0.19 SD (30 draws) | {data version} | holds |

### Crosswalk of the named loci, earlier table -> record table
| Locus | Earlier (W32, 0.2.0) | Record table (0.2.1) | Cause |
|---|---|---|---|
| TRIM16-like Gar | one cluster of the broad label GFC007, LG02 3.77-5.57 Mb, 45 members, "two subarrays (largest 0.56)" | label GFC008: LG02 3.77-5.54 Mb 39 members + LG11 31.05-31.85 Mb 22 + LG02 6.10-6.59 Mb 11 (+ one of 3). The 39-member cluster: ONE LONG STEP of 316 kb holding 9 other genes (q 0.043 position null; q 1 step-shuffle null), not subarrays; strand runs 12- 1+ 1- 1+ 2- 1+ 4- 12+ 1- 4+; 3 intervening genes of another family unit, 4 of the same unit; spacers share 0.004 of 20-mers (Jaccard 0.001), gene bodies 0.19; L08 states 30 tree-eligible, 8 fragments | {data version}{definition: broad vs narrow label}; {definition: U01} |
| TRIM16-like Mac | GFC007, LG08 40.86-42.05 Mb, 41 members, "two subarrays (largest 0.59)" | GFC008: LG08 40.86-42.05 Mb 29 members (a second label of the locus counted once under GFC009; measured on its own member set) + LG19 1.24-2.26 Mb 18 + LG08 39.99-40.30 Mb 6; GFC007 itself 8 members at LG08 41.06-41.76 Mb. The 29-member cluster: one long step of 322 kb with 12 other genes (q 0.043; step shuffle 1); strand runs 15- 14+; 3 genes of another unit, 11 of the same unit; spacers 0.003, gene bodies 0.30; 22 tree-eligible, 4 fragments | same |
| C-type lectin Gar LG20 (64) / Mac LG11 (61) | not partitioned (P 0.015 / 0.28); 1 other family (7 / 10 genes) | member sets identical; no boundary (q 0.13 / 0.77); 21 / 29 strand runs; other family unit 0 / 0: the 7 / 10 labelled genes are the SAME family unit; spacers 0.001 / 0.004; SD pairs 2 separate / 2 self-offset + 1 separate | {definition: U03, U05} |
| Hatching enzyme Gar LG03 (7) | spacers 0.62, "gene + spacer units" | containment 0.62, Jaccard 0.30; gene bodies 0.72 (Jaccard 0.54); one strand run; no SD pair | {definition: U04} |
| Hatching enzyme Mac LG14 (10) | spacers 0.72; 8 of 10 in SD blocks (S6) | containment 0.72, Jaccard 0.55; tandem unit 3,568 bp (self-offset), S6 false | {definition: U05} |
| H2B Gar LG28 (8) / Mac LG12 (42) | other catalogue families 4 / 3; 0.77 / 0.61 of the intervening genes | other family unit 6 / 40 genes, broad label only 6 / 50; Mac: 32 strand runs; gene bodies 0.43 / 0.89, spacers 0.04 / 0.21 (Jaccard 0.01 / 0.09) | {definition: U03} |

## 5. Statements withdrawn from the earlier receipt / report (banner added to both)
"27 of 312 clusters partitioned against about 3 expected by chance" and "partition in about 9 %"; "density gradient not detected";
"about a quarter of interruption is another catalogued family"; "first stable two-group structure"; hatching enzyme "duplicated as
gene + spacer units" for Gar; "Mac: 8 of 10 members inside intra-cluster SD blocks" read as nesting; every TE number; "a later
OrthoFinder run does not change these rows"; TRIM16-like "45 / 41 members, two subarrays each"; the rank-gap-2 list of 10 agreeing
flags. Panel specifications: P6 / S2 and S3 out of the main maps; no subarray bracket on a long step; agreement marks from the
size-stratified null; TRIM16-like drawn from the record table.

## 6. Tests (final code, one python process at a time; `RESULTS\additions_fix_2026-12-01\tests_fix_round_final_2026-12-01.log`)
```
tests.test_additions_fix                          Ran 14 tests in 12.3 s   OK
tests.test_additions (pure + control cells)       Ran 30 tests in 20.4 s   OK
tests.test_additions (run layer, fixture run)     Ran  5 tests in 90.7 s   OK
tests.test_gfcarch (0.1.0, unchanged)             Ran 38 tests in 30.6 s   OK
run tables of 30 Nov compared after the fix round: 92; changed: 0
```
87 tests, 0 failures. One earlier pass of the 5 run-layer tests took 495 s (over the 5-minute budget) because the power table was
computed inside the path step {execution}; the test now uses a small power grid (90.7 s).

## 7. Not fixed, or fixed differently, and why
- U01 "calibrate the null on real spacing (lognormal / empirical step model)": not built; the step-shuffle null (the cluster's own
  steps) is that calibration and gives 0 calls, so a third null would not change the reading. No subarray is called on this table.
- U01 state "one long step" uses the position null with BH (20 clusters): it says "longer than random placement gives", nothing more;
  the BH family included the one named second-label cluster (300 instead of 299 tests).
- U02: 60 synthetic loci per power cell (SE about 0.06): the size where power reaches 0.8 is 60 members in both passes (0.92 / 0.93);
  40 members gave 0.63 and 0.77 in the two passes.
- U03 needs the W34 copy table (catalogue membership M046): it changes with the catalogue {data version}. 160 clusters belong to a
  broad label (column `family_is_broad_label`); they are flagged, not removed.
- U06: within-family re-pairing is impossible (one pair per family); 38 of the 130 pairs are not evaluable for the size-limited
  flags (92 evaluable pairs for P6, S4c, X3: both clusters need >= 6 members).
- U10: the candidate rule (<= 2 family labels) misses entries spread over several labels of one family unit (MacE00549: 3 histone-type
  labels; MacE00249 / CapE00291: the three TRIM labels): the table lists every entry with its CDS bp so the TE lane sets the rule.
  835 of 4,905 member genes have no CDS found through Parent links {execution: attribute matching}.
- The rank-gap-2 run was NOT redone under 0.2.1 (the author keeps the 500-kb rule; its 0.2.0 tables stay as "earlier").
- The 0.2.0 tables of the W32 run were not regenerated; they stay as the "before" column.
- Old `cluster_subarrays.tsv` and the 0.2.0 columns `n_subarrays`, `spacing_cp_p`, `other_family_gene_share`,
  `members_in_intra_cluster_sd_blocks_share` are still written for traceability; no flag reads them any more.
- Not in this round: 100-kb column, non-coding adapter (miR-430, 5S), self-alignment (WSL), outgroups.

## 8. Commands (from `code\`; one python process at a time; start with >= 1 GB free)
```
python -B tools\make_bp_gap_cluster_table.py --gap 500000                      (record cluster table from the membership table)
python -B gfc_arch.py run --config config\run_L24_gap500kb_record.json --out ..\RESULTS\run_L24_gap500kb_record
python -B gfc_arch_additions.py run --run ..\RESULTS\run_L24_gap500kb_record --out ..\RESULTS\additions_fix_2026-12-01 --big D:\_WL_GFC_SD_closure_2026-11-29_data\L21_additions_fix_2026-12-01
python -B tools\summarise_additions_fix.py
python -B tools\te_entries_over_members.py --run run_L24_gap500kb_record
```
After the catalogue rebuild: new membership table path in `tools\make_bp_gap_cluster_table.py` (constant W33) and the new copy table
in `additions_run.W34_COPIES`, then the same five commands.

## 9. Choices for the author
1. "One long step" (20 clusters, 15 holding other genes): report it as a consequence of the 500-kb rule, or split such clusters for
   the architecture section (a second cluster definition)?
2. Density gradient: write "not testable at these cluster sizes" or drop the pattern from the list?
3. Two-group result: keep as the continuous descriptors only (as written here), or name "arrays whose copies share DNA 20-mers"
   as an exploratory description?
4. TE filter rule for library entries carrying gene-family sequence (table delivered): who sets it (TE lane)?
5. Broad-label clusters (160): keep in the architecture counts, or report narrow labels only?

## 10. Work-control entries
agent: FABLE_L21_additions (fix round)
receipt: F:\data\_WL_GFC_SD_closure_2026-11-29\L21_FC09_cluster_architecture\RECEIPT_L21_additions_fix_round_2026-12-01.md
items_file: F:\data\_WL_GFC_SD_closure_2026-11-29\L21_FC09_cluster_architecture\ITEMS_L21_additions_fix_round.tsv
L21F.U01-U06, U09: TESTED (fixtures) + RUN on the record table; L21F.U10: IMPLEMENTED (tool) + RUN; L21F.U12: RUN; L21F.U13: DONE (text)
evidence_kind: fixture tests + run on the cluster table of record (pre-freeze catalogue)
validated: no (pre-freeze)

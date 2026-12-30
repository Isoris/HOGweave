# HOGweave: interface (inputs, outputs, ids, exports)

For the integration lane (WL90, WeaveSuite) and for every tool that reads HOGweave. Branch `review-2026-12-08`, 8 Dec 2026.
Contract: weave-contract 0.1.0 (`F:\data\WeaveSuite\weavesuite\contract.py`); the local copy `hogweave_modules/contract.py` is compared with it by a test.

## 1. What HOGweave gives the suite

HOGweave says **what a feature is and what it belongs to**: copy, gene, protein domain, gene segment, physical cluster, matched clusters, tree group, HOG, orthogroup, gene family. It holds no per-fish measurement of its own, except the deletion genotypes of the IgH module. Per-fish values come from KWeave, BroodLink and the variant callers; they move up and down the HOGweave links.

**`copy_id` = `<Hap>:<gene id>` is the copy key of the whole suite** (`Gar:LOC128523883`). A candidate copy without a gene model has an id that is a name (`Gar:wl06_h1:C_gar_LG01:5628294-5630347:+`): no tool may read a coordinate out of it; the coordinates are columns.

**Reissue of candidate ids (prepared for the next version; the stored tables are not rewritten).** The id of a candidate copy is built from the interval of its anchor evidence record, the row from the merged interval of all its evidence records {definition}. In the copy table of the stored run 117 candidate ids differ from their row (115 ids that end with a strand, the count of the integration lane, and 2 ids of pseudogene records without a strand). `hogweave export reissue-ids` writes `copy_id_reissue_plan.tsv` (old id, new id `<Hap>:<source>:<contig>:<row start>-<row end>:<strand>`, both intervals, difference class, cause) and `crosswalk_aliases.tsv` (contract id of the new id <-> the old id as an alias). `hogweave export annotate --id-aliases <plan>` writes the new ids as feature ids; the column `copy_id` keeps the stored id, so the row still joins to the stored tables, and `crosswalk.tsv` holds the stored id as an alias. Until a tool is given the plan, it sees the stored ids.

**Root rule of the tree groups.** Tables of gfcgraph 0.7.7 (8 Dec 2026) hold the author's rule (scheme id token `every_fewest_duplication_root`): a tree group is a group identical under every fewest-duplication root; the outgroup, loss-aware and midpoint roots are sensitivity roots. Tables of 0.7.6 (token `every_fewest_duplication_root+outgroup`, made earlier the same day) still had the outgroup root in the primary set. Tables made before hold the loss-aware scheme (token `every_loss_aware_root`) and are labelled [METHOD NOT YET CORRECT]; the export reads the two kinds as section 6, rule 4, says.

**The interval of a copy is not always the interval of its gene model.** `start` / `end` of copies.tsv are the outer envelope of all evidence records of the copy {definition}. `export source-records` writes, beside copies.tsv and without changing it, `copy_source_records.tsv` (every record with its original interval and role), `copy_intervals.tsv` (interval of the gene model, `interval_basis`, bp added at the low and high end, record that set each end, copies that overlap only through the extension) and `models_joining_copies.tsv` (records whose coding blocks fall in the gene models of two or more loci, also loci without a row in copies.tsv; for review) and `rebuilt_not_in_copies.tsv` (copies of the rebuild that copies.tsv does not hold, with their records, coding bp and number of candidate records; listed, never added). Nothing is overwritten: a folder that already holds one of these files is refused. A tool that measures overlap, gaps, nesting or span states which of the two intervals it uses. A copy whose gene model has transcripts at two places says so in `gene_model_scope`.

## 2. Commands

```text
python hogweave_cli.py modules                      registered modules and what each offers
python hogweave_cli.py maturity [--out file]        maturity label of every step, export and feature
python hogweave_cli.py selftest                     planted checks, no project data
python hogweave_cli.py export annotate   --levels <levels_per_copy.tsv> [--b4 <B4_end_to_end>.tsv] [--domains <long domain table>] --out <dir>
python hogweave_cli.py export map-domains --features <features.tsv> --gff Gar=<gff3> --gff Mac=<gff3> --out <features with domain blocks>
python hogweave_cli.py export sets       --variants <vcf | tsv> --features <features.tsv> --links <links.tsv> --out <dir>
python hogweave_cli.py export aggregate  --values <values.tsv> --links <links.tsv> --out <values of the groups>
python hogweave_cli.py export members    --links <links.tsv> --feature <id> [--level copy]
python hogweave_cli.py export reissue-ids --copies <copies.tsv> --out <dir>        (plan + alias rows; then: export annotate --id-aliases <plan>)
python hogweave_cli.py export source-records --copies <copies.tsv> --family-inputs TRIM=<dir> [--family-inputs CTL=<dir>] [--annotation Gar=<gff3> --annotation Mac=<gff3>] --out <dir>
python hogweave_cli.py transcripts model --gff <gff3> --haplotype Gar --out <dir>
python hogweave_cli.py igh build         --config config/igh_fclahyb.json --out <dir>
python hogweave_cli.py multispecies build | query | export | annotate-variants      (module of lane WL68: docs/multispecies/INTERFACE.md)
python hogweave_cli.py plot locusmap | check-links | alluvial | arraypath | tiptracks | familycard | cardlibrary | cardpatterns | cardrecords | clusterlayers | copydifference | locuspage | treeprofile   (figures from tables; MANUAL.md section 7a)
python hogweave_cli.py family units | catalogue | import-b4 | levels | clusters | compare-clusters | trees | export | run   (family run; MANUAL.md section 3)
python hogweave_cli.py family subfamilies | repertoire | dup-ages | imbalance   (ported from lane code, WL142 MS25; MANUAL.md section 3.6; columns: section 11 below)
python hogweave_cli.py --guard-config <weave_guard.json | none> <module> <command> ...   (identity guard of every command; MANUAL.md section 3.4)
```

The family run for any declared unit table is `family` (since 18 Dec 2026). The lane script `lanes/WL65_hogweave_levels_0.2.1/code/run_hogweave.py` makes the levels table of the stored runs and is not started from this launcher (MANUAL.md, section 3.2). `export members --out <dir>` writes `members.tsv` (`feature_id, member_id, member_level`). Every command writes `GUARD_MANIFEST_<command>.json` beside its outputs (mark IDENTITY BOUND, RAW / UNBOUND or NO OBJECTS); `modules`, `maturity`, `selftest` and `plot check-links` are exempt (no biological object).

## 3. Inputs

| input | read by | form |
|---|---|---|
| `levels_per_copy_<FAM>_<run>.tsv` | `export annotate` | table of hogweave 0.2.x, one row per catalogue copy; coordinates 1-based closed (converted at the reader); `#` header lines |
| `B4_end_to_end_<FAM>.tsv` | `export annotate --b4` | gfcgraph B4 table of the same run; columns `assignment_state`, `state_full_root_set`, `group`, `group_kind`, `evidence_sources`, `microsynteny_vs_group` |
| long domain table | `export annotate --domains` | one row per match: `copy_id`, `analysis` (database), `accession`, `name`, `start`, `end` (amino acids, 1-based closed) |
| GFF3 per haplotype | `transcripts model`, `export map-domains` | gene / transcript / exon / CDS lines; 1-based closed (converted) |
| variants | `export sets` | VCF (`.vcf`, `.vcf.gz`) or TSV `contig, pos, ref, alt` (pos 1-based) |
| `values.tsv` | `export aggregate` | contract table (section 6) |
| IgH: scan tables named in `config/igh_fclahyb.json` | `igh build` | V calls and C calls per haplotype, J calls, stored pair table, deletion calls, genotype matrix; 1-based closed (converted) |
| family run: copy catalogue, OrthoFinder runs (17 and 7 species), species trees, ML trees, GENESPACE tables | `run_hogweave.py`, gfcgraph | lane tables on the author's disks (paths in the lane code; `HOGWEAVE_OF17`, `HOGWEAVE_OF7`, `HOGWEAVE_ASTRAL17`, `HOGWEAVE_GENE_CACHE` can replace four of them) |

## 4. Ids

Feature id = `<level>:<key>` (decision D1 of the contract). The key is HOGweave's own id, unchanged, without white space.

| level | id form | example | made by | note |
|---|---|---|---|---|
| `copy` | `copy:<Hap>:<gene id>` | `copy:Gar:LOC128523883` | catalogue (gfcgraph) | one physical gene copy on one haplotype |
| `gene` | `gene:<gene id>` | `gene:LOC128523883` | annotation | a gene id over haplotypes: no single interval |
| `domain` | `domain:<Hap>:<gene id>\|<database>\|<accession>\|<aa start>-<aa end>` | `domain:Gar:LOC128523883\|Pfam\|PF00096\|35-57` | `export annotate --domains` | amino acids 1-based closed in the id; genome blocks only after `map-domains` |
| `segment` | `segment:<Hap>:<locus>\|<V, D, J or C>\|<contig>:<start0>-<end>` | `segment:Gar:Gar_IGH_02\|V\|C_gar_LG16:28714533-28714818` | IgH module | the last part is the segment id of the module (the scan gives segments no id); `no_locus` when the segment is in no locus |
| `cluster` | `cluster:<locus id>` | `cluster:LC\|L35_NLR_inclusive_gap500kb_min3.492d81a6\|NLR_BROAD\|Gar\|C_gar_LG01:2403029-2947875`; `cluster:Gar_IGH_02` | hogweave views; IgH module | physical cluster on one haplotype; the interval is in the columns (span of the members), never read from the id |
| `component` | `component:<component id>` | `component:CM\|L35_NLR_inclusive_gap500kb_min3.492d81a6\|all\|f4fe501823`; `component:IGH\|Gar_IGH_02+Mac_IGH_01` | hogweave graph layer; IgH module | matched clusters across haplotypes |
| `tree_group` | `tree_group:<node>.g<hash>` | `tree_group:N12.g5bc41722` | gfcgraph B4 | group of a reconciled ML tree at the Gar-Mac ancestor; kind `hog`, `singleton` or `residual` in the attributes; never called orthology |
| `hog` | `hog:<id of the source>` | `hog:OG0000001.N8.d033` (HOG17r); `hog:N2.HOG0001919` (HOG7) | hoglayer | the source is named in `attributes.source` and in the column `hog_source`; the two sources are never merged; the multispecies module writes the HOGs of the 1-Dec rerun (`hog:N6.HOG...`) |
| `orthogroup` | `orthogroup:<OG id>` | `orthogroup:OG0000412` | OrthoFinder, 17-species run | |
| `family` | `family:<label>` | `family:NLR`; `family:IGH` | catalogue label; receptor class | gene family; the annotation column is named `gene_family` (never the bare word `family`, which is a sib family elsewhere) |
| `variant` | `variant:<contig>:<POS>:<REF>:<ALT>` | `variant:C_gar_LG16:27670915:N:DEL` | IgH module (deletion calls) | POS 1-based as in the VCF; REF `N` where the genotype matrix has no REF base |
| `copy_slot` | `copy_slot:<slot id>` | | multispecies module | correspondence candidate, evidence kind `lineage_proposal` |

Not contract levels (columns of the annotation table only): `network_component`, `network_community`, `phylogenetic_subset`; for segments `segment_type`, `functional_class`, `role`, `reference_label`, ranks.

**States in id cells.** An id cell holds a contract id or a text that starts with `none`, `not ` or `no ` (`none: single locus (not a cluster)`, `not assessed: copy without a protein in the OrthoFinder input`). A state is never a group: no feature and no link is written for it. The word for a missing thing is "not found" or "not assessed".

## 5. Outputs of the exports

Every table: line 1 `#weave-provenance: {json}` (tool, version, step, inputs, parameters, `maturity`, `maturity_reason`), then `# coordinates: 0-based half-open`, then `# maturity: [...] reason`, comment lines, header, rows. LF line ends. Every output folder has `EXPORT_MANIFEST.tsv` (`file, rows, maturity, maturity_reason, step`).

| file | columns | content |
|---|---|---|
| `features.tsv` | `feature_id, level, label, genome, haplotype, contig, start0, end, strand, coordinate_note, source_tool, source_table, attributes` | one row per feature; `attributes` is JSON |
| `links.tsv` | `child_id, relation, parent_id, evidence, source_tool, source_table` | child -> parent |
| `crosswalk.tsv` | `feature_id, tool, native_id, native_table, note` | contract id <-> id of the source table |
| `feature_annotation.tsv` | the 8 base columns `feature_id, level, genome, haplotype, contig, start0, end, strand`, then the columns of the module | one row per interval feature with its group at every level, or the state |
| `sets/<level>.tsv` | `feature_id, level, member_copy, contig, start0, end, strand` | interval members of every group |
| `values.tsv` | `fish_id, feature_id, feature_level, value, value_type, state, missing_reason, raw_value, estimator, quality, numeric_state, source_tool, source_table` | per-fish values (IgH deletions; output of `aggregate`) |
| `CHECKS.tsv` | `check, check_kind, result, expected, observed, detail` | `check_kind` = by construction / two counts of the same data / partition invariant / external known answer |

Relations written: `copy_of_gene`, `member_of_family`, `located_in_cluster`, `cluster_of_component`, `member_of_OG`, `member_of_HOG`, `HOG_of_OG` (HOG17r only: nested by definition), `member_of_tree_group`, `member_of_residual_group`, `domain_of_copy`; IgH: `segment_in_locus`, `segment_of_family`, `one_to_one_partner_of` (segment -> segment), `deletion_overlaps_segment` (variant -> segment).

Columns of `feature_annotation.tsv` of `export annotate` after the base columns: `copy_id, interval_source, gene, gene_family, count_eligible, membership_state, copy_class, protein_id, cluster, cluster_state, component, orthogroup, hog, hog_source, hog_node, hog_kind, hog_other_source, tree_group, tree_group_relation, tree_group_reading, tree_group_reason, tree_group_of_the_stored_scheme, microsynteny_vs_group, network_component, network_community, phylogenetic_subset, domains, domain_state, source_tool, source_table`.

`tree_group_reading` (rule "unresolved over loss-minimised groups"): `root_stable_group`, `residual_group`, `unresolved_root_dependent`, `unresolved`, `not_assessed`, `root_set_not_recorded` (no B4 table given).

## 6. EXPORTS for breeding, GWAS and QTL

Requirement of 8 Dec 2026: per-fish genotype-like tables of the other tools aggregate up and down, **variant -> domain -> copy -> gene -> cluster -> tree group / HOG / orthogroup -> gene family**, with segments for IgH.

| need | what to use | maturity |
|---|---|---|
| feature annotation table (feature -> coordinates, gene, domains, cluster, HOG, family) | `feature_annotation.tsv`, `features.tsv` | [TESTED] |
| which features a feature belongs to (up) / holds (down) | `links.tsv`; `export members`; `exports.ancestors()` | [TESTED] |
| per-fish values of copies -> genes, clusters, groups, families | `export aggregate` | [TESTED] |
| domain coordinates on the genome | `export map-domains` (CDS blocks of the model transcript) | [EXPERIMENTAL] |
| variant -> feature set files for burden / SKAT tools | `export sets`: `regenie/<level>.setlist`, `regenie/annotations.tsv`, `regenie/masks.txt`, `saige/<level>.group`, `plink/<level>.set`, `variant_feature.tsv`, `set_names.tsv` | [EXPERIMENTAL] |
| IgH segments as features, per-fish deletion genotypes | `igh build`: `features.tsv`, `values.tsv`, `segment_measurability.tsv` | [TESTED] / [EXPERIMENTAL] |
| copy slots across species and haplotypes | `multispecies export`, `multispecies annotate-variants` | labels of the module |

Rules of the exports:
1. **A missing value is never 0.** `aggregate` gives a group a number only when every member copy has state `VALUE` for that fish; otherwise `NOT_ASSESSED` with the count of members per state, and the partial number in `raw_value`. A member without a row counts as "no row".
2. **Dosage is not copy number.** The value type and the estimator of the children are carried; the statistic (sum or mean) is named in `estimator`.
3. **A group gets variants only through its member intervals.** A variant inside no feature is in no set.
4. **Tree groups follow the author's root rule.** A B4 table of gfcgraph 0.7.7 (or 0.7.6) is read as stored: its groups are identical under every fewest-duplication root, and a copy without such a group is `unresolved_root_dependent` with its locus columns. For a table of 0.7.0 - 0.7.5 (loss-aware scheme) a group is linked only when it is also stable under the full root set; a group that exists under the loss-aware roots only is `unresolved_root_dependent`.
5. **Residual groups** (may hold more than one ancestral gene) are linked with `member_of_residual_group`. A burden test over such a group is a test over a mixed set: read the relation.
6. **Families, pedigree components and CC** are fish dimensions (contract table `fish.tsv`, BroodLink). HOGweave does not write them; its `values.tsv` rows carry `fish_id` = the SRA sample name, unchanged, so they join.
7. Variant names in the tool files are `<contig>:<pos>:<ref>:<alt>`; positions in those files are 1-based (the tools' own form).

## 7. The IgH module

`python hogweave_cli.py igh build --config config/igh_fclahyb.json --out <dir>`; configuration keys: `class`, `haplotypes.<Hap>.{v_calls, c_calls, loci_table}`, `j_calls`, `locus_pairs`, `c_roles`, `stored_pairs`, `deletions.{calls, gt_matrix, frame_haplotype}`, `max_gap`, `min_anchors`, `attach_reach`, `seed`, `expected`.

| file | content |
|---|---|
| `segments.tsv` | lookup table: `segment_id, label, haplotype, contig, start0, end, strand, class, segment_type, functional_class, role, locus, locus_state, locus_pair, rank_on_contig, rank_5to3, reference_label, pair_state, partner, partner_identity, orthogroup, hog, tree_group, protein_length, source_table, source_row` |
| `loci.tsv` | `locus, haplotype, class, contig, start0, end, span_bp, n_anchor, reported, majority_strand, n_by_type, n_by_functional_class, extended_start0, extended_end, locus_pair` |
| `arrangement.tsv`, `arrangement_comparison.tsv` | blocks along the contig; comparison of the two haplotypes |
| `counts.tsv` | haplotype x locus x segment type x functional class; D = state row, never 0 |
| `pairs.tsv`, `pair_summary.tsv` | one-to-one V pairs; order statistics |
| `features.tsv`, `links.tsv`, `crosswalk.tsv`, `feature_annotation.tsv` | contract tables: segments, their locus (`cluster`), locus pair (`component`), class (`family:IGH`), deletion calls (`variant`) |
| `values.tsv`, `segment_measurability.tsv` | per-fish deletion genotypes (`genotype_alt_count` on the variant; `statistic` on the segment); one row per segment saying whether a per-fish value exists and why not |
| `CHECKS.tsv`, `CHECKS_by_kind.tsv`, `CONTROLS.tsv`, `summary_numbers.json`, `EXPORT_MANIFEST.tsv` | checks, NEG- controls, the numbers of the regression |

For a segment the levels `orthogroup`, `hog` and `tree_group` hold the state "not assessed: gene segments are not units of the orthogroup run". D segments: "not assessed: D segments were not called by the source analysis". Segment-level per-fish cells are mostly missing with a reason (`NOT_ASSESSED`, `NOT_TESTABLE`, `LOW_SIGNAL`, `NOT_CALLED`); read dosage at the family level when KWeave gives it.

The generic part (`hogweave_modules/complexlocus.py`) knows nothing of IgH: another complex family (TCR, NLR, TRIM16-like) needs readers for its tables, its class name, the roles of its constant or anchor regions and its expected numbers.

## 8. Module interface (for IgH, multispecies and later modules)

A module is a Python module with `add_subparser(subparsers)` (required), `NAME`, `VERSION`, `CONTRACT`, `LEVELS_WRITTEN` (requested), `selftest()` (optional), and its maturity rows (`MATURITY_STEPS`, or `<package>.maturity.TABLE`). It is registered in `config/modules.json` (`{"<name>": {"path": "<folder>", "entry": "<module>"}}`) or in a file named by `HOGWEAVE_MODULES`; no code change. A module that does not load is listed with its reason and does not hide the others. Every module writes the files of section 5 in the same form.

## 9. Maturity table

Printed by `python hogweave_cli.py maturity`; written to `docs/MATURITY.tsv`. Short form:

| step / export / feature | label |
|---|---|
| contract ids and table form; module interface | [TESTED] |
| `export annotate` (features, links, annotation, interval sets) | [TESTED] |
| `export annotate`: tree-group reading by the root rule | [EXPERIMENTAL] |
| `export aggregate` | [TESTED] |
| `export map-domains`; `export sets` | [EXPERIMENTAL] |
| `transcripts model` | [TESTED] |
| `igh build`: segments, loci, counts; one-to-one pairs and order | [TESTED] |
| `igh build`: arrangement comparison; per-fish deletion genotypes per segment | [EXPERIMENTAL] |
| IgH D segments | [METHOD NOT YET CORRECT] |
| gfcgraph catalogue, views, B4 tree groups (planted cells) | [TESTED] |
| gfcgraph 0.7.7 code: stored scheme under the author's root rule (outgroup, loss-aware and midpoint roots as sensitivity) | [TESTED] |
| rerun tables of TRIM16-like and C-type lectin of 8 Dec 2026 (0.7.7, and the superseded 0.7.6 tables with the outgroup root in the primary set) | [EXPERIMENTAL] |
| matrices, levels, standard output tree, figures and manuscript numbers built from tables of the loss-aware scheme | [METHOD NOT YET CORRECT] |
| gfcgraph 0.7.0 - 0.7.5: stored scheme with loss-aware roots as the primary root set (every B4 table made before 8 Dec 2026); loss count | [METHOD NOT YET CORRECT] |
| `export reissue-ids` (plan and aliases; prepared only) | [TESTED] |
| `export source-records` (source records and gene-model interval of every copy) | [EXPERIMENTAL] |
| hogweave 0.1.1 matrices and network; `U = 0` | [TESTED]; [METHOD NOT YET CORRECT] |
| hogweave 0.2.x levels: orthogroup, HOG7, crosswalks | [TESTED] |
| hogweave 0.2.x: HOG17r; network communities; follow-up scripts | [EXPERIMENTAL] |
| hogweave 0.2.x: network components as groups | [METHOD NOT YET CORRECT] |
| hogweave_graph object graph | [EXPERIMENTAL] |
| multispecies module | per item in `multispecies/maturity.py` (build, query, export [TESTED]; variant set files [EXPERIMENTAL]) |
| `plot locusmap`, `alluvial`, `arraypath`, `tiptracks`, `familycard`, `cardlibrary`, `cardpatterns`, `cardrecords`, `clusterlayers`, `copydifference`, `locuspage`, `treeprofile` | [EXPERIMENTAL] |
| `family units`, `import-b4`, `levels`, `clusters`, `compare-clusters`, `export` | [TESTED] |
| `family catalogue`, `trees`, `run`; `clusters` components from anchors | [EXPERIMENTAL] |
| `export members` | [TESTED] |
| `modules`, `maturity`, `selftest` | not a step: lists and planted checks (no label) |

## 10. Change requests of WL90: state

| request | state on this branch |
|---|---|
| CR-ALL-1 coordinate base line | done in every table of `hogweave_modules`; the lane tables (1-based closed) are unchanged |
| CR-ALL-2 column names; `gene_family` | done in the exports |
| CR-ALL-3 states with reason, never 0 | done (`contract.value_row`) |
| CR-ALL-4 fish ID unchanged | done (ids are passed through; no pattern is applied) |
| CR-ALL-5 `<level>:<key>` | done |
| CR-ALL-6 VCF of features | not done |
| CR-ALL-7 provenance block | done (inputs as paths; md5 of inputs not written) |
| CR-ALL-8 maturity | done |
| CR-88-1 interface and common-spec section | done |
| CR-88-2 candidate ids | cause named (section 1); reissue prepared (`export reissue-ids`, 117 ids, old ids as crosswalk aliases); the stored tables keep their ids until the next version |
| CR-88-3 `interval_source` | done as a column of the annotation table (needs `--b4`) |
| CR-88-4 `domains.tsv` | partly: domain features + `map-domains`; no table over every copy |
| CR-88-5 HOG column of its own | done (`hog`, `hog_source`, `hog_node`; `hog_other_source`) |
| CR-88-6 words in id cells | done in the exports |
| CR-88-7 IgH at level `segment` | done |
| CR-88-8 BED note | not done (hogweave_export, lane L93) |

## 11. Columns of the commands ported from lane code (WL142 MS25)

Every table also carries the locus confounder columns (`length_bp`, `gc_fraction`, `repeat_share`, `gap_bases_window`, `dist_contig_end_bp`,
`gene_density_per_mb`, `annotation_source`, then `declared:<column>` of `--confounders`) where it has one row per copy, and the header lines
scope / sampling / confounders. Long stratified tables: `confounder, stratum, outcome, group, n, n_unresolved_in_group, n_group_in_stratum`
(confounder `(raw)` first). Association tables: `confounder, group, n, n_assessed, summary`.

| Command | Table | Columns |
|---|---|---|
| family subfamilies | subfamily_per_copy.tsv | copy_id, unit_ids, haplotype, contig, start0, end, subfamily, subfamily_state, subfamily_source, scheme, clade_leaves, clade_support, clade_reference_classes, architecture_check, evidence_tier, orthogroup, hog, network, confounders, identity columns |
| family subfamilies | subfamily_table.tsv | unit_id, haplotype, subfamily, n_copies, n_unresolved_or_not_assessed_in_unit_haplotype, n_copies_in_unit_haplotype |
| family subfamilies | subfamily_by_level.tsv | subfamily, level (orthogroup / hog / unit), group, n_copies, n_groups_of_level_in_subfamily, n_subfamilies_in_group, cuts_across |
| family repertoire | repertoire_crosswalk.tsv | crosswalk_id, copy_id, unit_ids, in_unit, haplotype, contig, start0, end, strand, layer, in_catalogue, tree_group, group_kind, placement_tier, placement_tier_text, has_protein_record, in_set:<set>, set:<set>:<column>, reason_absent_from_set, confounders, identity columns |
| family repertoire | repertoire_counts.tsv | haplotype, count, n, n_not_resolved_beside, note |
| family repertoire | repertoire_nesting.tsv | set_a, set_b, n_a, n_b, n_both, n_only_a, n_only_b, relation |
| family dup-ages | dup_trees_read.tsv | subset_id, state, tree_file, tree_md5, leaves, readings, root_keys, roots_not_applicable, species_removed_by_pruning, split_state, split_reason, duplication_type_clades, readings_in_<root set> |
| family dup-ages | dup_nodes.tsv | root_set, family_unit, subset_id, node_id, state, M, M_all, older_bound, younger_bound, bracket_kind, age_class, candidate_date_bracket, calibration_source, n_readings, n_dup_supported, n_dup_unresolved_support, n_speciation, n_clade_absent, support, n_leaves, species_below, local_amplification, local_region, concerted_evolution_note, conversion_flag, copies, depth_of_M, org_class_closest, <hap>_leaves, <hap>_n_pairs, <hap>_org_class, <hap>_min_bp, <hap>_intervening_genes, <hap>_tandem, <hap>_sd_same_group, <hap>_region_size_max, <hap>_primary_region, <hap>_closest_pair, <hap>_dS_median, <hap>_dS_pairs, <hap>_Ks_ratio_age_APPROX, confounders |
| family dup-ages | dup_locus_ages.tsv | root_set, locus_unit, unit_kind, regions, copies_per_genome, copies_that_are_tree_leaves, family_diversification_node, family_diversification_state, family_diversification_older_bound, family_diversification_younger_bound, family_diversification_age_class, family_diversification_candidate_date, unresolved_nodes_separating_locus_copies, locus_establishment, split_orthologous_nodes, split_orthologous_nodes_with_positional_pair, local_amplification_nodes, local_amplification_unresolved, concerted_evolution_note |
| family dup-ages | dup_profiles.tsv / dup_tests.tsv | root_set, node_id, haplotype, age_class, after, tandem, same_region, logbp, sd, size, cluster / root_set, statistic, weighted, n_nodes_before, n_nodes_after, difference_after_minus_before, P_perm, q_BH, tests_in_run, permutations, seed, kind, NEG_share_P_below_0.05, NEG_datasets |
| family imbalance | imbalance_units.tsv | unit_id, copies_<A>, copies_<B>, denominator_unit_copies, A_copies_<hap>, A_no_group_<hap>, A_groups, A_net_raw, G1_raw, G1_resolved_raw, A_cancellation_raw, G1_groups_in_one_haplotype, G1_from_groups_in_one_haplotype_raw, B_groups, B_spatial_categories, B_no_group_<hap>, B_net_raw, B_net_resolved_raw, B_net_no_group_raw, G2_raw, G2_resolved_raw, G2_groups_in_one_haplotype, G2_from_groups_in_one_haplotype_raw, G3_raw, G4_raw, G4_resolved_raw, cancellation_G2/G3/G4_raw, G1/G2/G4_<system>_raw, G2_<kind>_raw, G3_<category kind>_raw, *_norm, A_denominator_own, A_net_norm_own, G1_norm_own, A_cancellation_norm_own, N_min, eligible_A, eligible_B, G4_supported, move_net_raw, move_gross_raw, group_systems_mixed, G1/G2/G3/G4/B_net_control_median, *_control_95range |
| family imbalance | imbalance_variants.tsv / imbalance_cells.tsv | unit_id, variant, scope, measure, raw, normalised, denominator, net_raw, eligible, caveat / unit_id, category, category_kind, group, group_kind, n_<A>, n_<B>, delta, holds_focal_copies_of |
| family imbalance | imbalance_recovery.tsv / imbalance_stratified.tsv | unit_id, copies_<hap>, share_with_a_group, group_kind:<kind>:<hap>, category_kind:<kind>:<hap> / unit_id, confounder, stratum, copies_<A>, copies_<B>, no_group, net, G2, G3, G4 |
| family rank-clusters | rank_table.tsv / rank_clusters.tsv | lane, hap, contig, start0, end, strand, gene_id, rank, ranked, not_ranked_reason, n_ranked_left, rank_tie, tie_size, overlaps_previous_ranked, nested_in / cluster_id, unit_id, haplotype, contig, start0, end, delta_r_max, min_size, kind, n_members, n_ranked_members, n_between_ranks_members, members, pos_first, pos_last, n_intervening_ranked, concentration, max_internal_delta_r, bp_gap_median, bp_gap_max, n_overlapping_pairs, strand_pattern, strand_major_fraction, n_strand_switches, n_strict_arrays, largest_strict_array, n_onespacer_arrays, largest_onespacer_array, left_next_delta_r, right_next_delta_r, boundary_flags, review_flags, eligible_recurrence |
| family rank-clusters | rank_members.tsv / rank_gaps.tsv / rank_sweep.tsv | unit_id, copy_id, haplotype, contig, start0, end, strand, rank, pos, rank_basis, delta_r_max, cluster_id, n_in_run, order_in_run, delta_r_previous, delta_r_next, strict_array_id, strict_array_size, onespacer_array_id, onespacer_array_size / unit_id, haplotype, contig, copy_a, copy_b, delta_r, intervening_ranked, bp_gap, same_strand, both_ranked / delta_r_max, min_size, runs_all_members, members_in_runs_all, runs_with_between_ranks_member, runs_ranked_only, members_in_runs_ranked_only, null_runs_median, null_runs_95range, null_replicates_at_or_above_observed |
| family rank-clusters | rank_pos_recovery.tsv / rank_crosswalk.tsv / rank_stratified.tsv | positive_id, delta_r_max, min_size, n_positive, state, n_clusters_hit, positives_in_clusters, best_cluster, best_cluster_size, extra_members_in_best / delta_r_max, min_size, id_rank, id_other, n_rank, n_other, n_shared, jaccard, class_rank, class_other / setting + portcommon stratified columns |
| family correspondence | correspondence_pairs.tsv | setting, unit_id, cluster_A, cluster_B, A_AtoB, A_BtoA, A_support, B_dist_AtoB, B_dist_BtoA, B_support, C1_dist_AtoB, C1_dist_BtoA, C1_support, C2_support, C_support, positional_any, B_and_C, n_members_projected, internal_rho, flank_rho, base_class, consensus_position, n_B_partners_of_A, n_A_partners_of_B, class, dependency_B_C1 |
| family correspondence | correspondence_settings.tsv / correspondence_controls.tsv | setting, n_pairs_scored, n_pairs_classed, n_pairs_unclassed, n_consensus_pairs, clusters_A, clusters_A_with_consensus, clusters_B, clusters_B_with_consensus, largest_to_largest, units_with_clusters_on_both, <class counts>, pairs_class_differs_from_first_setting / setting, control, cell, n, observed, rate, ci95_lo, ci95_hi, expected, verdict, B, unshuffled, shuffle_mean, shuffle_sd, shuffle_min, shuffle_max, perm_P, note |
| family correspondence | correspondence_clusters.tsv / correspondence_stratified.tsv | cluster_id, unit_id, haplotype, contig, start0, end, n_members, outcome, <confounders> / portcommon stratified columns |
| family locus-pairs | locus_pairs.tsv / locus_pairs_units.tsv | locus_pair_id, unit_id, lead, lead_region, lead_region_copies, <A>_contig, <A>_start0, <A>_end, <A>_copies, <B>_contig, <B>_start0, <B>_end, <B>_copies, reversed, n_neighbour_pairs, rho, state / unit_id, lead_regions, found, not_found, copies, copies_in_regions_below_minimum |
| comparative cafe-branches | cafe_models.tsv / cafe_family_branches.tsv | run, model, lnL, lambda_, epsilon, alpha, folder, branch:<b> / run, model, branch, branch_role, cafe_node, family_id, family_P, branch_P, branch_q, change, count_at_node, families_in_run |
| comparative cafe-branches | cafe_branch_summary.tsv / cafe_rule.tsv | run, model, branch, branch_role, families, significant_q, expansions_q, contractions_q, significant_change0_q, change_not_read, expansions_rawP, contractions_rawP / family_id, branch, model, <rule runs>, max_q_over_rule_runs, rule_runs_found, supported_expansion, supported_contraction |
| comparative miniprot-loci | miniprot_counts.tsv / miniprot_loci.tsv | genome, species, orthogroup, annotated_members, loci, loci_intact, annotated_loci_found, own_members_whose_best_hit_failed_rule, new_loci, new_loci_intact, annotated_loci_matched, loci_without_own_protein_ge, loci_best_identity_ge_cut, loci_best_identity_lt_cut, new_loci_overlapping_other_annotated_gene, loci_flag_span, loci_overlapping_ge2_annotated_genes / genome, orthogroup, locus, target, start0, end, strand, best_query, best_cov, best_identity, intact, n_queries, annotated, annotated_matched, own_protein_ge, span_kb, flag_span_gt, [from_in_group_query, from_other_query], n_genes_overlapped, genes_overlapped, genes_overlapped_og |
| family mobile-state | MOBILE_FAMILIES.tsv / MOBILE_COPIES.tsv / MOBILE_CONTROLS.tsv | family, state (mobile, conflict, probable, host, not_indicated, not_assessable), basis, warning, counts per evidence; per copy the domains, repeat share, element and enzymes |
| family sign-test | sign_tests.tsv / sign_test_groups.tsv | step, copies, shared_groups, groups_only_in_one_genome, equal_groups, groups_A_more, groups_B_more, P_groups, joined_loci, loci_A_more, loci_B_more, loci_sum0, P_loci, loci_majority, P_loci_majority, largest_locus_groups, loci_with_1_group, contig_blocks, blocks_A_more, blocks_B_more, P_blocks, P_flip_loci, flip_nonzero_loci, flip_method, P_flip_blocks, flip_nonzero_blocks, LOCO_groups_P_min, LOCO_groups_P_max, LOCO_groups_P_min_contig, LOCO_groups_P_max_contig, LOCO_loci_P_min, LOCO_loci_P_max, contigs_left_out / step, group, d_A_minus_B, joined_locus, contig_block, main_contig_A |
| family arch-classes | arch_classes.tsv / arch_classes_audit.tsv | unit_id, copy_id, class_label, identity_cutoff, coverage_cutoff, class_size, mean_identity_within, best_other_class, mean_identity_best_other, margin, n_outside_pairs_passing, flags / unit_id, identity_cutoff, coverage_cutoff, n_copies, n_with_protein, n_classes_complete, n_classes_single_linkage, single_linkage_classes_with_failing_pair, n_copies_ambiguous |
| family arch-compare | arch_compare.tsv | cluster_A, cluster_B, unit_id, path_A, path_B, n_a, n_b, edit_distance, d_signed, d_unsigned, orientation_used, orientation_tie, d_as_given, d_reversed, part_copy_number, part_class_turnover, part_reordering, part_orientation, shared_class_copies, classes_a, classes_b, classes_shared, class_jaccard, n_cooptimal_alignments, correspondence_state, retained_copies, retained_share_of_smaller, retained_same_strand_share, retained_neighbours_in_a, neighbours_kept_share, relative_orientation_kept_share, alignment |
| comparative topo-weights | topo_weights_per_tree.tsv / topo_weights_summary.tsv / topo_weights_inside_outside.tsv / topo_weights_controls.tsv | tree_id, min_support, region_class, state, n_combinations, missing, unresolved, <one column per topology> / min_support, region_class, topology, weight_sum, share_of_resolved, wilson95_lo, wilson95_hi, gene_bootstrap95_lo, gene_bootstrap95_hi, trees_total, trees_all_groups_present, trees_not_weighted, unresolved_weight_sum, resolved_weight_sum / min_support, reference_topology, trees_inside, trees_outside, mean_inside, mean_outside, difference, P_two_sided, steps, P_if_trees_were_independent, permutations / control, trees, <topologies>, expected |
| family comembership | comembership_info.tsv / comembership_pairs.tsv / comembership_per_copy.tsv / comembership_duplication_nodes.tsv / comembership_controls.tsv | level, ml_state, ml_reason, ml_groups_with_focus_copies, ml_focus_copies_unresolved_by_root, replicate_trees_used, replicate_trees_assessable, roots_in_ML_ensemble / level, copy_a, copy_b, leaf_a, leaf_b, share_same_group, together_in_ML, trees / level, copy_id, leaf_id, species, ml_group_focus_members, ml_group_size_focus, share_same_group_as_ML, share_unresolved_by_root, record_rule_group_size, trees / n_leaves, n_focus, focus_copies, share_replicates_same_leaf_set, share_replicates_same_focus_set, leaves / control, level, value, judged |
| comparative miniprot-subloci | miniprot_reconciled_counts.tsv / miniprot_subloci.tsv / miniprot_controls.tsv | genome, species, orthogroup, annotated_records, matched_records, duplicate_record_candidates, records_not_recovered, merged_loci, subloci, subloci_intact, subloci_not_intact, subloci_without_record, subloci_without_record_intact, subloci_best_identity_lt_cut, class_intact, class_partial, class_pseudogenic, class_unresolved, verdict, reconciled_primary, reconciled_intact, duplicate_records, records_not_recovered_ids / genome, orthogroup, sublocus, target, start0, end, strand, merged_locus, best_query, best_identity, best_cov, intact, n_queries, spanning_hits_attached, candidate_class, annotated_record, record_candidates / genome, role, proteins, with_locus, exactly_one_locus, extra_loci, intact_proteins, full_length_but_frameshift_or_stop, partial_only |
| comparative anchor-loci | anchor_locus_classes.tsv | <columns of the locus table>, n_anchors_<class>, anchors_<class>, locus_class |
| family dup-modes | dup_mode_pairs.tsv / dup_mode_genes.tsv / dup_mode_blocks.tsv / dup_mode_sweep.tsv / dup_mode_null.tsv | gene_a, gene_b, contig_a, contig_b, genes_between, bp_between, weight, dS, mode, sub_mode, block, block_median_dS, outgroups_a, outgroups_b, transposed_copy, age, polarity / gene_id, contig, start0, end, mode, sub_mode, is_transposed_copy, n_partners / block, contig_a, contig_b, orient, n_anchors, start_order_a, end_order_a, start_order_b, end_order_b, anchors / setting, pairs, genes_in_pairs, genes_<mode>, pairs_<mode>, genes_old_collinear, genes_young_collinear, genes_retro, transposed_copies / control, replicates, seed, real_blocks, real_anchor_pairs, null_anchor_pairs_mean, null_anchor_pairs_max, fdr_proxy |
| comparative locus-outcomes | locus_outcomes.tsv / locus_outcomes_sweep.tsv | locus_id, copies_<G>, copies_<M>, copies_<A>, copies_<F>, outcome, kind, outcome_exact, outcome_pm1, stable_over_tolerances / locus_id, tolerance, outcome, kind |
| ported commands (section 3.6.15 of the manual) | *_dropped_rows.tsv | input, key, reason (written only when a row was left out) |
| columns added 18 Dec 2026 | see file names above | rank_pos_recovery: copies_not_called. correspondence_pairs: A_members_A, A_members_A_without_orthogroup, A_members_B, A_members_B_without_orthogroup. arch_classes: pairs_not_compared, classes_not_told_apart (also a flag, class_not_told_apart); arch_classes_audit: n_copies_not_compared, n_class_pairs_not_told_apart. dup_mode_genes: pairs_lost_unknown_partner, block, block_anchors, block_dS_values, block_dS_saturated; dup_mode_sweep: genes_collinear_age_not_assessed and the pairs_ / genes_ columns of 'not assessed: dispersed or transposed (no outgroup)'. topo_weights_per_tree: zero_length_internal_branches. comembership_info: replicate_trees_lacking_a_leaf; comembership_duplication_nodes: replicates_with_all_leaves. cafe_family_branches: q_state; cafe_branch_summary: significant_change_not_read_q, q_not_assessed. miniprot_counts and miniprot_reconciled_counts: search_state. locus_outcomes: presence_absence, single_copy_presence_absence |
| family trees --tree-folder | tree_groups.tsv / tree_group_levels.tsv / tree_folder_trees.tsv | columns of tree_groups.tsv unchanged (subset_id = tree_id) / copy_id, tree_id, leaf_id, level, group, kind, group_size, group_leaves_all_species, flags, state, n_tied_roots / tree_id, leaves, catalogue_copies, n_tied_roots, tree_md5 |
| family tree-figure | tree_figure.png, .pdf / tree_figure_nodes.tsv / tree_figure_values_shown.tsv / tree_figure_blocks.tsv / tree_figure_caption.txt | node, drawn, symbol_drawn, event, event_on_drawn_copies, events_differ, event_note, roots_duplication, roots_speciation, species_side_1, species_side_2, species_other_sides, shared_species, species_tree_node, support, support_meets_cutoffs, leaves_below, drawn_copies_below, drawn_copies_below_over_roots, drawn_species_side_1, drawn_species_side_2, drawn_species_other_sides, drawn_shared_species, drawn_class / row, leaf_id, copy_id, species, species_label, species_colour, group_label, group, group_kind, group_state, group_colour / block, group_label, group, group_kind, first_row, last_row, copies, copies_per_species, by_species, colour |

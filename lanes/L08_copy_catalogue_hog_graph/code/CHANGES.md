# gfcgraph: changes (file started by lane L58; earlier versions are described in the receipts named below)

## gfcgraph 0.7.5 (2026-12-01, lane L64: the one fix round after its independent verifier; report `L64_small_code_fixes_L08_L14\VERIFIER\`)
No TRIM / CTL value changed (T1 regression repeated under 0.7.5: see `L64 RESULTS\RECEIPT_L64_fix_round_2026-12-01.md`). Where 0.7.5 corrects the entry of 0.7.4 below, this entry is current.
- **Explicit pipeline settings (F2)** (`families.PIPELINE_DEFAULTS`, `pipeline_settings`, `pipeline_overrides`, `pipeline_differs`, `refuse_comparison_run_into_family_folder`): seven settings
  (`canonical_model_anchor`, `exclusion_reason_rule`, `neg_pool_rule`, `neg_floor`, `neg_floor_seeds`, `length_reference_min_aa`, `long_model_tree_input`). Order: package defaults (= the behaviour of
  0.7.3, the settings of the TRIM / CTL record) < block `pipeline_settings` of the definition file < the call (`--set key=value`, `--canonical-anchor` of b2 / b5 / b4). **The `status` of a family is no
  longer read** for any of them (0.7.4: switch on and new wording for every family that was not of record; a promoted family would have fallen back silently). A definition without the block (TRIM, CTL)
  runs as 0.7.3. The block `copy_builder` of 0.7.4 is refused with a message. A run whose settings differ from its definition file is a comparison run and stops (exit 2) when its output folder is the
  folder of the family. The settings go b2 -> b5 -> b4 (`run_family(..., pipeline=)`), into the b2 manifest and `<FAM>_family_switches.json`, and into `B4_run_info_<FAM>.json` (key `pipeline_settings`,
  written only when a value differs from 0.7.3, so the files of a default run keep their keys). `runcheck.assert_run_compatible` compares `pipeline_state` like `root_set`: two runs with different
  settings are never compatible, with or without `accept_equivalent`. `EQUIVALENT` + 0.7.5.
- **Kept copy = span of the gene model (F1)** (`copies._release_canonical`, `_resolve_overlaps`): with `canonical_model_anchor` on, a locus is core evidence of the kept copy only when it lies inside the
  span of the LiftOn model. A locus that overlaps the model >= the merge threshold but reaches beyond it is released: rule d makes it the alternative model of the copies it spans, or, when it is still
  a copy of its own, it is linked to the kept copy (`alternative_model` for a de novo model, `extends_beyond_model` for a window). 0.7.4 merged it into the copy (Gar LOC128534118: 1,722 bp became a row
  of 263,285 bp). `long_model_over_<n>kb` is computed on the copy row span. The flag does not touch the tree input; the optional eligibility rule `exclude_flag_prefixes` (setting
  `long_model_tree_input = exclude`) can take flagged rows out (default `keep`).
- **NEG- pool and floor (coordinator decision H39)** (`gfcgraph\negpool.py`, new; `ognet.build_network(floor=)`; `b5`): `neg_pool_rule = pfam_annotated_no_shared_domain` = C. gariepinus panel proteins
  of 100-1,500 residues that are not nodes, carry a Pfam hit and share no Pfam accession with any network node; `all_non_nodes` = the pool of before (TRIM / CTL record). `neg_floor = median_over_seeds`
  = per k, the median of the floors of `neg_floor_seeds` (200) draws; the distribution (median, 5-95 %, min, max), the pool size and the floor of the one seeded draw go into the network manifest.
- **Reference median of the length rule (F4)** (`eligibility.reference_median`; optional rule `reference_min_length_aa`, setting `length_reference_min_aa`): models under n residues are left out of the
  reference; both medians are written into the b2 manifest (`length_reference`). Default 0 = as before.
- **Stage 2 (F5)** (`L14 l14_20_stage2.py`): an empty 13-taxon cell gives an explicit skipped label; `stage-b4` writes `<subset>_13taxa_T1.REUSED_17taxon_tree.json` beside a reused tree; `plan` removes
  leftover `skip` / `reuse_of` keys of an earlier plan from a job that has an input of its own, and names the jobs of the state file that are no longer jobs of the subset table.
  `family_def.py blocks`: column `reuse_of` in a table that holds a reused label.
- Tests: `tests\test_l64_fixround.py`; three expectations of `tests\test_l64_fixes.py` and four literals of two older test files updated. Backups: `<file>_before_L64fix`.

## gfcgraph 0.7.4 (2026-12-01, lane L64: three bounded fixes found by the runs of lanes L59 and L60)
No TRIM / CTL value changed (T1 regression repeated under 0.7.4: see `L64_small_code_fixes_L08_L14\RESULTS\RECEIPT_L64_small_code_fixes_2026-12-01.md`). Tables of 0.7.4 carry `gfcgraph_0.7.4` in the scheme id.
- **Copy builder, rule g (SWITCH `settings['canonical_model_anchor']`, PROPOSAL)** (`copies.py`; `settings.OPTIONAL`): an OPTIONAL setting, absent from `DEFAULTS`, so a build that does not name it
  writes the settings block of before. OFF (absent / False) = rules a-f as in 0.7.3. ON: a gene model of the canonical annotation (kind `gene_model` of the first source of `id_anchor_order`: LiftOn)
  is always a copy row of its own and its anchor. Cause of the defect (lanes L59, L60): rule d ("a copy that covers >= 2 disjoint copies is not a copy") dissolved the provisional copy that held the
  gene model (a long gene over two short BRAKER3 models; a gene with alignment windows in its introns; a gene chained through overlapping candidate windows into one long component).
  With the switch: the gene model + the loci that overlap IT reciprocally >= the merge threshold are one copy (flag `canonical_model_kept`), the other loci of the component are regrouped; de novo-only
  copies it covers become its `alternative_model` (`merge_alt_ids`); alignment / candidate-only copies become `contained_fragment` when they touch its coding blocks and stay rows otherwise; annotated
  copies inside it keep their rows; a kept model longer than `long_spliced_alignment_max_span_bp` carries `long_model_over_30kb`. Rule f (long spliced alignment = chimera, excluded) is unchanged.
  **It changes catalogue rows**: default OFF for a family of record (TRIM, CTL), ON for any other family (`families.canonical_anchor_of`; NLR definition `copy_builder.canonical_model_anchor: true`);
  for the next catalogue build name it in the config (`"settings": {"canonical_model_anchor": true}`). `b2` / `b5`: `--canonical-anchor on|off` ('on' for a family of record is refused unless `b2 --out DIR`).
  Not changed by the switch: a pseudogene record dissolved by rule d; a gene model whose chained component is NOT dissolved keeps the span of the component.
- **13-taxon placeholder** (`families.file_13taxa`, `SAME_AS_17`, `REUSE_NOTE`): the cell `same as 17taxa` of `<FAM>_subsets.tsv` (written by `subsets.export_subsets` when the two sequence sets are
  equal) is read as "the 17-taxon file of the same subset". `L14 l14_20_stage2.py`: `plan` no longer stops with "same as 17taxa not in manifest"; the 13-taxon label gets no job
  (`skip` = "identical input to 17 taxa: not run twice, result reused", `reuse_of` = the 17-taxon job); `validate` shows the result of that job under the 13-taxon label; `stage-b4` copies its trees under
  the 13-taxon name; `plan --dry-run` prints the label and a count line of local / Galaxy / held jobs. `family_def.py blocks --scope 13` reads the 17-taxon alignment for such a subset.
  A cell `fewer than the minimum number of leaves` gives a skipped label; any other text stops with a message. Tests only: environment variable `GFC_L14_STAGE2_TEST_ROOT`.
- **Reason of an exclusion** (`eligibility.exclusion_reasons`; `subsets.select_sequences` / `domain_sequences`; `b4.REASON_CODES`): a row that carries the catalogue's `exclusion_names` gets
  "copy in an excluded assembly interval" only when a BED interval is named, and "excluded by rule long_spliced_alignment (span <n> bp > <limit>): a long spliced alignment is not a copy" for a row
  excluded by rule f (code `long_spliced_alignment_rule`). `b2` / `b5` put `exclusion_names` on the rows of a family that is not of record (or when the canonical anchor is on).
  **Not changed for TRIM / CTL**: their rows do not carry the names and keep the wording stored in the record (column `broad_eligibility_reasons` of `B4_copy_states` / `B4_end_to_end`: 21 TRIM and
  90 CTL rows excluded by the rule read "copy in an excluded assembly interval"; the columns `reason_code` / `reason_recorded_text` of the same rows already name the rule).
- **NOTE lines** (`families.proposal_line`, `families.note_in_use`): the line printed when a PROPOSAL definition is loaded now says it shows the DEFAULTS; `b2`, `b5` and `family_def.py dry-run` print
  one further line with the values IN USE in the step (every switch, "NOT the default" where an option was passed). `resolve_switches` reports the switch `copy_builder:canonical_model_anchor`.
- `validation\cut_domains.py`: `missing_inputs()` checked before anything is read: a family without a cut, or a missing raw table, stops with a message (was a `FileNotFoundError` traceback).
- **L22** `fc10_microsynteny.py compare`: `--family X` now compares that family (the option was read and ignored: the loop ran over TRIM, CTL) and the table carries the family id
  (`CANDIDATE_COMPARISON_main_facet_NLR_<date>.tsv`); without `--family` the name and the content are as before.
- Tests: `tests\test_l64_fixes.py` (23 tests). Backups of the files as they were before this lane: `<file>_before_L64`.

## gfcgraph 0.7.3 (2026-12-01, L58 fix round after the independent verifier; report `L58_NLR_third_family_pipeline_code\verifier\`)
No TRIM / CTL value changed (T1 regression repeated under 0.7.3: see `L58 RESULTS\RECEIPT_L58_fix_round_2026-12-01.md`). Tables of 0.7.3 carry `gfcgraph_0.7.3` in the scheme id.
- **One strict command line** (`families.script_args`, argparse without abbreviations; `families.refuse_overwrite`): `cut_domains.py`, `cut_pangenes.py`, `cut_7sp_trees.py`,
  `L14 l14_20_stage2.py`, `L13 l13_extend.py` no longer parse `--family` by hand. `--family X` and `--family=X` are read; a bare `--family`, `--family=`, an unknown flag in any
  spelling (`--Family`) or an unknown family id stop the script with exit code 2. The three cutters and `l14_20 plan` refuse to rewrite an existing cut / state file without `--overwrite`
  (**behaviour change**: a plain rerun of these commands for TRIM / CTL now stops).
- **Haplotype-partner rule** (`subsets.haplotype_partner_pass`): the best partner is taken among ALL groups (a closer mixed group vetoes the join); ties are refused and listed;
  the size check is binding for a join (union of the two joint-rule components); every join lists its components and sizes before / after; the control uses the same criteria and gives denominators.
- **Run compatibility** (`runcheck.assert_run_compatible`): every family of a `same_as` folder is compared with every family of the run folder (partial overlap no longer hides a different
  scheme) and the `same_as` folder must be consistent in itself. `EQUIVALENT` = (0.7.1, 0.7.2, 0.7.3); `EQUIVALENT_NOTE` says it rests on the T1 comparison only and is printed when the opt-in is used.
- **Loader refusals**: empty orthogroup snapshot; missing `table_md5`; PROPOSAL family with `in_default_runs` true; family of record with the haplotype-partner rule on; a tag, work folder or
  state tag shared with another family unless both are of record; a work folder inside that of a family of record. `check_domain_accessions`: a Pfam accession of the definition found in no gene
  of the annotation table is refused unless `domain_classes.allow_empty_class`. Loading a PROPOSAL family prints one NOTE line naming its PROPOSAL settings (stderr, once per process).
- **`families.preflight`** at the start of `l13_extend`, `cut_*`, `b2`, `b5`, `b4`, `l14_20 plan`: orthogroup snapshot against the run it names, Pfam accessions, and (l13_extend, b2, b5:
  `--min-free-mb`, default 1000) the memory stop of the tree runner. Exit code 3, nothing written.
- **NLR definition**: LRR class = PF13516 only (the three accessions with 0 labelled genes moved to `unused_accessions`); class `NACHT-associated` (PF17776, PF17779) only in the option
  `L47_proposal_plus_NACHT_associated` (off by default); `tree_jobs.local_max_min` 20.
- **L14** `l14_20_stage2.py`: `--local-max-min`; `plan` prints the local / Galaxy / held jobs; `plan --dry-run` says where each job would be placed; `submit` needs `--galaxy` for a family that is not of record.
- **L28**: `l28_lib.run_label_and_tag` (family ids in every output name unless the call is the default TRIM,CTL; a PROPOSAL family is labelled "PROPOSAL family run"); `l28_run.py` refuses to
  overwrite outputs of a record run without `--overwrite`; `l28_b4_residual_check.py` tree folder and `l28_figure.py` rows from the family list.
- **Blocks**: column `fragment model` renamed `fragment_flag_PROPOSAL`; the table header says the rule was fitted on TRIM_S06 and is not validated, with the verifier's three-subset comparison.
- `validation\family_def.py`: `check` prints genes per added Pfam accession; `dry-run` gives the placement of each proxy job under `plan` as coded and the joined-pair example.
- Tests: `tests\test_families.py` 40 tests (13 new: cases a-f of the verifier for the rule, partial overlap, one test per fix).
- Backups of the files as they were before this round: `<file>_before_L58fix`.

## gfcgraph 0.7.2 (2026-12-01, lane L58: the family is a parameter)
No TRIM / CTL value changed. A table written by 0.7.2 differs from the same table written by 0.7.1 in the version token of the
scheme id (`...|gfcgraph_0.7.2`; rule of 0.7.1: the scheme id carries the package version) and in the column `gfcgraph_version`
of `B4_trees`; in nothing else (regression: `L58_NLR_third_family_pipeline_code\RESULTS\REGRESSION_*`).

New
- `gfcgraph\families.py` + `families\<ID>.family.json` (schema `gfc_family_definition/1`): one definition file per family
  (id, catalogue unit labels, related labels, orthogroup snapshot with the run it was built on, domain classes, size check,
  flagged classes, subset rules, tree-job rules, output folders, reader names). `TRIM` and `CTL` hold the values the code had;
  `NLR` is a PROPOSAL (not in default runs).
- Refusals with a message (`FamilyDefinitionError`): unknown / malformed / reserved id, id that is not the file name, a unit label
  in two families or among the related labels, an orthogroup that is not in the named run, a snapshot built on another orthogroup
  table, a domain class without Pfam accessions, a Pfam accession in two classes, an unknown switch option, a flagged class given
  as a list instead of a rule.
- `validation\family_def.py`: `list`, `check`, `rebuild-orthogroups` (ONE command after a new OrthoFinder run), `dry-run`
  (proxy subsets, sizes, projected tree time; nothing computed), `blocks`.
- `gfcgraph\subsets.py :: haplotype_partner_pass` (PROPOSAL rule; off unless `subset_rules.haplotype_partner.enabled`): two revised
  groups that hold Gar copies only and Mac copies only, comparable in architecture, related above the NEG- floor in both
  directions and each other's best such partner, go into one tree subset. Control written with every run: the same criteria on
  same-haplotype pairs. `define_subsets(..., haplotype_partner=None, report=None)`: without the new arguments the result is
  the result of 0.7.1.
- `gfcgraph\blocks.py`: per-sequence block occupancy of a trimmed alignment and the flag column `fragment model` (PROPOSAL rule,
  thresholds 0.50 and 0.60 both reported). A table; nothing is filtered on it.
- `tests\test_families.py` (27 tests, synthetic inputs).

Changed
- `validation\b2_family_repertoire.py`: `FAMILIES` = the live registry (each value still answers `["fix"]`, `["unit_labels"]`);
  `default_families()`, `out_dir(name)`, `flagged_of`; `build_family(name, fixture_dir, flagged=None)`,
  `run_family(..., flagged=None)`; `--out` default per family; `--flagged`; a family without a frozen cut stops with the steps to run.
  For a family with flagged classes: column `flagged_class` in `<FAM>_candidates.tsv`, key `family_definition` in the manifest.
- `validation\b5_og_network_subsets.py`: domain classes / size check from the definition (`--domain-classes`, `--max-sequences`,
  `--flagged`); folders per family (`net_dir_of`, `sub_dir_of`); extra Pfam classes of a family passed as network settings;
  `<FAM>_family_switches.json` (switch values + control of the haplotype-partner rule) for a PROPOSAL family.
- `validation\b4_rebuilt_trees.py`: subset / network tables read from the folders of the family; `--out-root`; default families.
- `validation\cut_family_fixtures.py`, `cut_domains.py`, `cut_pangenes.py`, `cut_7sp_trees.py`: `--family`; `cut_family_fixtures.py`
  refuses to rewrite an existing frozen cut without `--overwrite` (before: it rewrote it).
- `gfcgraph\runcheck.py :: assert_run_compatible`: mixed versions are now also refused between folders that hold DIFFERENT
  families and between the families of one folder (before: only families present in both folders were compared).
  `accept_equivalent=True` (opt-in) accepts the pairs of `runcheck.EQUIVALENT` = (0.7.1, 0.7.2).
- `gfcgraph\__init__.py`: exports `families`, `FamilyDefinitionError`. `gfcgraph\version.py`: 0.7.2.

Behaviour to know
- A command without `--family` loops over `families.default_ids()` = CTL, TRIM (as `sorted(FAMILIES)` did). NLR runs only when named.
- The orthogroup ids of a definition are a snapshot for checks and projections. b2 / b5 / b4 never filter on them.
- Backups of every file as it was: `<file>_before_L58` beside it.

## gfcgraph 0.7.1 (2026-12-01) and earlier
`RESULTS\RECEIPT_L08_fixround_2026-12-01.md` (0.7.1), `RESULTS\RECEIPT_L08_B4_residual_rootset_2026-12-01.md` (0.7.0),
`RESULTS\RECEIPT_F-C03_hog_graph_2026-11-29.md`.

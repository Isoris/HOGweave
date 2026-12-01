# Hard-coded absolute paths in the copied code (HOGweave)

Scan of the code under `lanes/` on the sync date (patterns `F:\`, `D:\`, `C:\`, `E:\` with `\`, `\\` or `/`, and `/mnt/<x>/`).
These lines make the repository non-portable: they point to the author's disks. They were NOT edited (the lanes are the
working copies); a portable version needs each one turned into a setting, an argument or a path relative to the file.

Total: **182 lines in 44 files**.

## Per file

| file | lines |
|---|---|
| `lanes/L08_copy_catalogue_hog_graph/code/config/production_inputs.template.json` | 19 |
| `lanes/L08_copy_catalogue_hog_graph/code/tests/test_reconcile.py` | 1 |
| `lanes/L08_copy_catalogue_hog_graph/code/validation/b1_regression.py` | 1 |
| `lanes/L08_copy_catalogue_hog_graph/code/validation/b2_family_repertoire.py` | 5 |
| `lanes/L08_copy_catalogue_hog_graph/code/validation/b4_rebuilt_trees.py` | 1 |
| `lanes/L08_copy_catalogue_hog_graph/code/validation/b5_og_network_subsets.py` | 3 |
| `lanes/L08_copy_catalogue_hog_graph/code/validation/b6_open_items.py` | 2 |
| `lanes/L08_copy_catalogue_hog_graph/code/validation/cut_7sp_trees.py` | 1 |
| `lanes/L08_copy_catalogue_hog_graph/code/validation/cut_domains.py` | 3 |
| `lanes/L08_copy_catalogue_hog_graph/code/validation/cut_family_fixtures.py` | 12 |
| `lanes/L08_copy_catalogue_hog_graph/code/validation/cut_pangenes.py` | 1 |
| `lanes/L08_copy_catalogue_hog_graph/code/validation/r1_long_alignment_family.py` | 2 |
| `lanes/L18_hog_network_figures/code/l18_common.py` | 1 |
| `lanes/L19_FC04_rank_first_clusters/code/make_comment_replies.py` | 1 |
| `lanes/L19_FC04_rank_first_clusters/code/make_items.py` | 2 |
| `lanes/L19_FC04_rank_first_clusters/code/make_report.py` | 2 |
| `lanes/L19_FC04_rank_first_clusters/code/run_fc04.py` | 6 |
| `lanes/L20_FC05_correspondence_controls/code/components_by_setting.py` | 1 |
| `lanes/L20_FC05_correspondence_controls/code/config/inputs_w32_2026-11-30.json` | 9 |
| `lanes/L20_FC05_correspondence_controls/code/export_w32_step1_tables.py` | 2 |
| `lanes/L20_FC05_correspondence_controls/code/fc05_controls/graphio.py` | 1 |
| `lanes/L20_FC05_correspondence_controls/code/run_fc04_settings.py` | 1 |
| `lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap1.json` | 15 |
| `lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap2.json` | 15 |
| `lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap3.json` | 15 |
| `lanes/L21_FC09_cluster_architecture/code/config/run_W32_gap500kb_baseline.json` | 15 |
| `lanes/L21_FC09_cluster_architecture/code/gfcarch/modules.py` | 1 |
| `lanes/L21_FC09_cluster_architecture/code/tests/test_gfcarch.py` | 1 |
| `lanes/L21_FC09_cluster_architecture/code/tools/aerolysin_step_check.py` | 1 |
| `lanes/L21_FC09_cluster_architecture/code/tools/make_inputs_md.py` | 6 |
| `lanes/L21_FC09_cluster_architecture/code/tools/trim16_record.py` | 1 |
| `lanes/L22_FC10_microsynteny_hog_glyphs/code/fc10/config.py` | 8 |
| `lanes/L22_FC10_microsynteny_hog_glyphs/code/write_inputs.py` | 4 |
| `lanes/L28_duplication_age_bracketed/code/l28_b4_residual_check.py` | 1 |
| `lanes/L28_duplication_age_bracketed/code/l28_lib.py` | 5 |
| `lanes/L28_duplication_age_bracketed/code/l28_run.py` | 2 |
| `lanes/L35_HOGweave_cluster_matrices_network/code/explore2_gfc09_coordinator.py` | 2 |
| `lanes/L35_HOGweave_cluster_matrices_network/code/explore_gfc09_coordinator.py` | 2 |
| `lanes/L35_HOGweave_cluster_matrices_network/code/fig_matrices_network_coordinator.py` | 2 |
| `lanes/L35_HOGweave_cluster_matrices_network/code/hogweave/graphlayer.py` | 3 |
| `lanes/L35_HOGweave_cluster_matrices_network/code/hogweave/universe.py` | 1 |
| `lanes/L35_HOGweave_cluster_matrices_network/code/regressions.py` | 2 |
| `lanes/L35_HOGweave_cluster_matrices_network/code/run_gfc09.py` | 1 |
| `lanes/L35_HOGweave_cluster_matrices_network/code/run_hogweave.py` | 2 |

## Every line (file:line, text cut at 150 characters)

```text
lanes/L08_copy_catalogue_hog_graph/code/config/production_inputs.template.json:12: "genome_version": "fClaHyb v1.0.2 (coordinates unchanged from the deposit; LG15 duplicate intervals masked: D:\\fClaHyb_v1.0.2_2026-11-29\\MASK_INTERV
lanes/L08_copy_catalogue_hog_graph/code/config/production_inputs.template.json:14: "out_dir": "D:\\gfcgraph_out_PROVISIONAL",
lanes/L08_copy_catalogue_hog_graph/code/config/production_inputs.template.json:15: "exclusion_bed": "D:\\fClaHyb_v1.0.2_2026-11-29\\MASK_INTERVALS_v1.0.2.bed",
lanes/L08_copy_catalogue_hog_graph/code/config/production_inputs.template.json:17: {"loader": "gff_models", "hap": "Gar", "source": "lifton", "kind": "gene_model", "path": "F:\\data\\fClaHyb_func_annotation_v1.0\\fClaHyb_Gar\\fClaHyb
lanes/L08_copy_catalogue_hog_graph/code/config/production_inputs.template.json:18: {"loader": "gff_models", "hap": "Mac", "source": "lifton", "kind": "gene_model", "path": "F:\\data\\fClaHyb_func_annotation_v1.0\\fClaHyb_Mac\\fClaHyb
lanes/L08_copy_catalogue_hog_graph/code/config/production_inputs.template.json:19: {"loader": "gff_models", "hap": "Gar", "source": "lifton_pseudogene", "kind": "pseudogene_record", "path": "F:\\data\\fClaHyb_func_annotation_v1.0\\fC
lanes/L08_copy_catalogue_hog_graph/code/config/production_inputs.template.json:20: {"loader": "gff_models", "hap": "Mac", "source": "lifton_pseudogene", "kind": "pseudogene_record", "path": "F:\\data\\fClaHyb_func_annotation_v1.0\\fC
lanes/L08_copy_catalogue_hog_graph/code/config/production_inputs.template.json:21: {"loader": "gff_models", "hap": "Gar", "source": "braker3", "kind": "de_novo_model", "path": "D:\\fClaHyb_Gar_braker3_symmetric_2026-11-19\\fClaHyb_Ga
lanes/L08_copy_catalogue_hog_graph/code/config/production_inputs.template.json:22: {"loader": "gff_models", "hap": "Mac", "source": "braker3", "kind": "de_novo_model", "path": "F:\\data\\fClaHyb_func_annotation_v1.0\\fClaHyb_Mac\\fCl
lanes/L08_copy_catalogue_hog_graph/code/config/production_inputs.template.json:23: {"loader": "miniprot_gff", "hap": "Gar", "source": "miniprot", "path": "F:\\data\\fClaHyb_func_annotation_v1.0\\fClaHyb_Gar\\fClaHyb_Gar_genes_lifton\
lanes/L08_copy_catalogue_hog_graph/code/config/production_inputs.template.json:24: {"loader": "miniprot_gff", "hap": "Mac", "source": "miniprot", "path": "F:\\data\\fClaHyb_func_annotation_v1.0\\fClaHyb_Mac\\fClaHyb_Mac_genes_lifton\
lanes/L08_copy_catalogue_hog_graph/code/config/production_inputs.template.json:25: {"loader": "candidates_tsv", "source": "candidate", "path": "F:\\data\\manuscript_ready\\_worklines_2026-11-26\\W38_cluster_member_funnel\\RESULTS\\W3
lanes/L08_copy_catalogue_hog_graph/code/config/production_inputs.template.json:27: "labels": {"path": "F:\\data\\manuscript_ready\\_worklines_2026-11-26\\W33_family_graph_resolutions\\work\\units_per_row.tsv", "columns": {"label_id":
lanes/L08_copy_catalogue_hog_graph/code/config/production_inputs.template.json:28: "label_relations": {"path": "F:\\data\\manuscript_ready\\_worklines_2026-11-26\\W33_family_graph_resolutions\\RESULTS\\W33_label_relations_ABC_2026-11
lanes/L08_copy_catalogue_hog_graph/code/config/production_inputs.template.json:30: {"path": "F:\\data\\manuscript_ready\\_worklines_2026-11-26\\W33_family_graph_resolutions\\work\\membership_genome.tsv", "columns": {"label_id": "gfc_
lanes/L08_copy_catalogue_hog_graph/code/config/production_inputs.template.json:33: {"run": "of17", "format": "long", "hap_col": "hap", "id_col": "gid", "group_col": "og", "path": "F:\\data\\manuscript_ready\\_worklines_2026-11-26\\W3
lanes/L08_copy_catalogue_hog_graph/code/config/production_inputs.template.json:34: {"run": "genespace", "format": "wide", "columns": {"Gar": "fClaHybGar", "Mac": "fClaHybMac"}, "strip_prefix": {"Gar": "fClaHybGar_", "Mac": "fClaHybMa
lanes/L08_copy_catalogue_hog_graph/code/config/production_inputs.template.json:38: {"scheme": "DB_HOG_N8", "assignments": {"path": "F:\\data\\manuscript_ready\\_repetitive\\analysis_array_catalogue_lifton\\out\\hog_n8_membership.tsv"
lanes/L08_copy_catalogue_hog_graph/code/config/production_inputs.template.json:40: {"scheme": "ML_sh80_c0.5", "scheme_from_column": "slug", "assignments": {"path": "F:\\data\\manuscript_ready\\_repetitive\\analysis_array_catalogue_li
lanes/L08_copy_catalogue_hog_graph/code/tests/test_reconcile.py:309: D2_CODE = r"F:\data\manuscript_ready\_worklanes_2026-11-10_night\D2_dup_dating\code"
lanes/L08_copy_catalogue_hog_graph/code/validation/b1_regression.py:18: CKPT = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L08_validation_checkpoints"
lanes/L08_copy_catalogue_hog_graph/code/validation/b2_family_repertoire.py:22: PANEL = r"F:\data\Siluriformes_comparative_v1.0\_panel_annotations_2026-10\orthofinder_inputs_v5_noX"
lanes/L08_copy_catalogue_hog_graph/code/validation/b2_family_repertoire.py:23: OG17 = r"F:\data\Siluriformes_comparative_v1.0\_orthofinder_galaxy_17sp_bins_2026-10-29\Orthogroups_global17.tsv"
lanes/L08_copy_catalogue_hog_graph/code/validation/b2_family_repertoire.py:24: L07 = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L07_multik_protein_matcher\code"
lanes/L08_copy_catalogue_hog_graph/code/validation/b2_family_repertoire.py:27: OFG = r"F:\data\Siluriformes_comparative_v1.0\_hemizygous_arrays_2026-10-30\cache\of_genes_all.tsv"     # panel protein id -> gene and coordinates (re
lanes/L08_copy_catalogue_hog_graph/code/validation/b2_family_repertoire.py:35: MASK_V102 = r"D:\fClaHyb_v1.0.2_2026-11-29\MASK_INTERVALS_v1.0.2.bed"
lanes/L08_copy_catalogue_hog_graph/code/validation/b4_rebuilt_trees.py:60: OUT = os.path.join(LANE, "RESULTS", "rebuilt_trees_TRIM_CTL_2026-11-29"); SCR = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L08_b4_scratch"
lanes/L08_copy_catalogue_hog_graph/code/validation/b5_og_network_subsets.py:25: DDIR = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L08_og_network"
lanes/L08_copy_catalogue_hog_graph/code/validation/b5_og_network_subsets.py:26: OTO = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L07_multik_protein_matcher\RESULTS\otosynteny_2026-11-29\OTO_pairs_microsynteny_2026-11-29.tsv.gz"
lanes/L08_copy_catalogue_hog_graph/code/validation/b5_og_network_subsets.py:27: COSTFIT = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L14_tree_rebuild_TRIM_CTL\RESULTS\COST_MODEL_fit_2026-11-29.json"
lanes/L08_copy_catalogue_hog_graph/code/validation/b6_open_items.py:24: GS = r"D:\worklines_2026-11-27\W32\genespace_run"
lanes/L08_copy_catalogue_hog_graph/code/validation/b6_open_items.py:25: GFF = {h: rf"F:\data\fClaHyb_func_annotation_v1.0\fClaHyb_{h}\fClaHyb_{h}_genes_lifton\fClaHyb_{h}.lifton.gff3" for h in ("Gar", "Mac")}
lanes/L08_copy_catalogue_hog_graph/code/validation/cut_7sp_trees.py:12: BINS = r"F:\data\Siluriformes_comparative_v1.0\_orthofinder_galaxy_7sp_bins_2026-10-28\results"
lanes/L08_copy_catalogue_hog_graph/code/validation/cut_domains.py:11: ANN = r"F:\data\fClaHyb_func_annotation_v1.0"
lanes/L08_copy_catalogue_hog_graph/code/validation/cut_domains.py:13: CFUS = r"F:\data\Siluriformes_comparative_v1.0\_domain_comparison_2026-10-28\tables"
lanes/L08_copy_catalogue_hog_graph/code/validation/cut_domains.py:14: PANEL = r"F:\data\Siluriformes_comparative_v1.0\_panel_annotations_2026-10\orthofinder_inputs_v5_noX"
lanes/L08_copy_catalogue_hog_graph/code/validation/cut_family_fixtures.py:9: WL = r"F:\data\_WL_GFC_SD_closure_2026-11-29"
lanes/L08_copy_catalogue_hog_graph/code/validation/cut_family_fixtures.py:13: ANN = r"F:\data\fClaHyb_func_annotation_v1.0"
lanes/L08_copy_catalogue_hog_graph/code/validation/cut_family_fixtures.py:15: BRK = {"Gar": r"D:\fClaHyb_Gar_braker3_symmetric_2026-11-19\fClaHyb_Gar_LG.braker3.output_gff", "Mac": ANN + r"\fClaHyb_Mac\fClaHyb_Mac_genes_braker3\
lanes/L08_copy_catalogue_hog_graph/code/validation/cut_family_fixtures.py:16: W33 = r"F:\data\manuscript_ready\_worklines_2026-11-26\W33_family_graph_resolutions\work"
lanes/L08_copy_catalogue_hog_graph/code/validation/cut_family_fixtures.py:17: PANEL = r"F:\data\Siluriformes_comparative_v1.0\_panel_annotations_2026-10\orthofinder_inputs_v5_noX"
lanes/L08_copy_catalogue_hog_graph/code/validation/cut_family_fixtures.py:18: OFG = r"F:\data\Siluriformes_comparative_v1.0\_hemizygous_arrays_2026-10-30\cache\of_genes_all.tsv"
lanes/L08_copy_catalogue_hog_graph/code/validation/cut_family_fixtures.py:19: BED = r"F:\data\manuscript_ready\_assembly\known_assembly_duplicates_2026-10-31.bed"
lanes/L08_copy_catalogue_hog_graph/code/validation/cut_family_fixtures.py:20: B1 = r"F:\data\gene_trees_loci_2026-10-30"; B2 = r"F:\data\manuscript_ready\_gene_functional\_status_2026-10-31\family_trees_rerun\families"
lanes/L08_copy_catalogue_hog_graph/code/validation/cut_family_fixtures.py:21: D2T = r"F:\data\manuscript_ready\_worklanes_2026-11-10_night\D2_dup_dating\tables"
lanes/L08_copy_catalogue_hog_graph/code/validation/cut_family_fixtures.py:22: H1 = r"F:\data\manuscript_ready\_gene_functional\_status_2026-10-31\evol_registry_v02_2026-11-10\lanes\H1_recovery\tables\merge_missed_copies.tsv"
lanes/L08_copy_catalogue_hog_graph/code/validation/cut_family_fixtures.py:23: INV = r"F:\data\manuscript_ready\_inv_functional_NLR\figures\family_trees_v1"
lanes/L08_copy_catalogue_hog_graph/code/validation/cut_family_fixtures.py:24: HOGML = r"F:\data\manuscript_ready\_repetitive\analysis_array_catalogue_lifton\out\hog_n8_ml_sh80_c0.5_genes.tsv"
lanes/L08_copy_catalogue_hog_graph/code/validation/cut_pangenes.py:10: SRC = r"D:\worklines_2026-11-27\W32\genespace_run\pangenes\fClaHybGar_pangenes.txt.gz"
lanes/L08_copy_catalogue_hog_graph/code/validation/r1_long_alignment_family.py:12: D:\\_WL_GFC_SD_closure_2026-11-29_data\\L08_long_alignment_rule\\<label>\\. Read-only on every input.
lanes/L08_copy_catalogue_hog_graph/code/validation/r1_long_alignment_family.py:22: BULK = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L08_long_alignment_rule"
lanes/L19_FC04_rank_first_clusters/code/make_comment_replies.py:10: D = r"F:\data\manuscript_ready\_v150_lane_2026-11-24"
lanes/L19_FC04_rank_first_clusters/code/make_items.py:14: D = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L19_FC04_rank"
lanes/L19_FC04_rank_first_clusters/code/make_items.py:57: ("L19.21", "HOG.FC04.I021", F13 + " #5", "Preserve S001 and its values as historical evidence.", "W32 sweep untouched", "IMPLEMENTED", "", "", r"F:\da
lanes/L19_FC04_rank_first_clusters/code/make_report.py:14: BIG = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L19_FC04_rank"
lanes/L19_FC04_rank_first_clusters/code/make_report.py:108: w("Lane: F:\\data\\_WL_GFC_SD_closure_2026-11-29\\L19_FC04_rank_first_clusters\\ (WL12 sub-lane L19). Written by code\\make_report.py from the RESULTS
lanes/L19_FC04_rank_first_clusters/code/run_fc04.py:23: BIG = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L19_FC04_rank"
lanes/L19_FC04_rank_first_clusters/code/run_fc04.py:24: W33 = r"F:\data\manuscript_ready\_worklines_2026-11-26\W33_family_graph_resolutions\work"
lanes/L19_FC04_rank_first_clusters/code/run_fc04.py:31: "w32_clusters": r"F:\data\manuscript_ready\_worklines_2026-11-26\W32_GENESPACE_all_clusters\RESULTS\W32_clusters_all_2026-11-27.tsv",
lanes/L19_FC04_rank_first_clusters/code/run_fc04.py:32: "w38_members": r"F:\data\manuscript_ready\_worklines_2026-11-26\W38_cluster_member_funnel\RESULTS\W38_members_final_2026-11-28.tsv",
lanes/L19_FC04_rank_first_clusters/code/run_fc04.py:33: "genespace_combbed": r"D:\worklines_2026-11-27\W32\genespace_run\results\combBed.txt",
lanes/L19_FC04_rank_first_clusters/code/run_fc04.py:34: "mask_bed": r"D:\fClaHyb_v1.0.2_2026-11-29\MASK_INTERVALS_v1.0.2.bed",
lanes/L20_FC05_correspondence_controls/code/components_by_setting.py:8: FC04 = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L19_FC04_rank_first_clusters\RESULTS\FC04_candidate_membership_and_boundary_table_2026-11-30.tsv"
lanes/L20_FC05_correspondence_controls/code/export_w32_step1_tables.py:5: SRC = r"D:\worklines_2026-11-27\W32\work\step1_base.pkl"
lanes/L20_FC05_correspondence_controls/code/export_w32_step1_tables.py:6: OUT = r"D:\_WL12_L20_FC05_controls_2026-11-30\inputs_real"
lanes/L20_FC05_correspondence_controls/code/run_fc04_settings.py:17: FC04 = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L19_FC04_rank_first_clusters\RESULTS\FC04_candidate_membership_and_boundary_table_2026-11-30.tsv"
lanes/L20_FC05_correspondence_controls/code/config/inputs_w32_2026-11-30.json:3: "clusters": "F:/data/manuscript_ready/_worklines_2026-11-26/W32_GENESPACE_all_clusters/RESULTS/W32_clusters_all_2026-11-27.tsv",
lanes/L20_FC05_correspondence_controls/code/config/inputs_w32_2026-11-30.json:5: "genespace_synhits": "D:/worklines_2026-11-27/W32/genespace_run/syntenicHits/fClaHybGar_vs_fClaHybMac.synHits.txt.gz",
lanes/L20_FC05_correspondence_controls/code/config/inputs_w32_2026-11-30.json:6: "m105_gar_to_mac": "F:/data/locus_correspondence_2026-11-24/CONTROL_protein_coding_Gar_Mac_asm20.A_to_B.tsv",
lanes/L20_FC05_correspondence_controls/code/config/inputs_w32_2026-11-30.json:7: "m105_mac_to_gar": "F:/data/locus_correspondence_2026-11-24/CONTROL_protein_coding_Gar_Mac_asm20.B_to_A.tsv",
lanes/L20_FC05_correspondence_controls/code/config/inputs_w32_2026-11-30.json:8: "orthogroups": "D:/_WL12_L20_FC05_controls_2026-11-30/inputs_real/W32_step1_orthogroups.tsv",
lanes/L20_FC05_correspondence_controls/code/config/inputs_w32_2026-11-30.json:9: "members": "D:/_WL12_L20_FC05_controls_2026-11-30/inputs_real/W32_step1_members.tsv",
lanes/L20_FC05_correspondence_controls/code/config/inputs_w32_2026-11-30.json:10: "kmer_pairs": "D:/worklines_2026-11-27/W32/work/all_same_label_pairs.tsv",
lanes/L20_FC05_correspondence_controls/code/config/inputs_w32_2026-11-30.json:12: "w32_all_pairs_of_record": "D:/worklines_2026-11-27/W32/work/all_same_label_pairs.tsv",
lanes/L20_FC05_correspondence_controls/code/config/inputs_w32_2026-11-30.json:13: "w32_pairs_of_record": "F:/data/manuscript_ready/_worklines_2026-11-26/W32_GENESPACE_all_clusters/RESULTS/W32_cluster_pairs_all_2026-11-27.tsv"
lanes/L20_FC05_correspondence_controls/code/fc05_controls/graphio.py:6: L08_CODE = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\code"
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap1.json:3: "path": "F:/data/_WL_GFC_SD_closure_2026-11-29/L19_FC04_rank_first_clusters/RESULTS/FC04_candidate_membership_and_boundary_table_2026-11-30.tsv",
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap1.json:29: "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Gar/fClaHyb_Gar_genes_lifton/biotype_subsets/fClaHyb_Gar.lifton.protein_coding.sorted.gff3.gz"
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap1.json:32: "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Gar/fClaHyb_Gar_genes_lifton/biotype_subsets/fClaHyb_Gar.lifton.pseudogene.sorted.gff3.gz"
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap1.json:34: "protein_fasta": "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Gar/fClaHyb_Gar_genes_lifton/sequences/fClaHyb_Gar.lifton.protein.faa"
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap1.json:38: "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Mac/fClaHyb_Mac_genes_lifton/biotype_subsets/fClaHyb_Mac.lifton.protein_coding.sorted.gff3.gz"
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap1.json:41: "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Mac/fClaHyb_Mac_genes_lifton/biotype_subsets/fClaHyb_Mac.lifton.pseudogene.sorted.gff3.gz"
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap1.json:43: "protein_fasta": "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Mac/fClaHyb_Mac_genes_lifton/sequences/fClaHyb_Mac.lifton.protein.faa"
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap1.json:47: "Gar": "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Gar/fClaHyb_Gar_genome/fClaHyb_Gar_LG.gaps.fromFASTA.bed",
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap1.json:48: "Mac": "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Mac/fClaHyb_Mac_genome/fClaHyb_Mac_LG.gaps.fromFASTA.bed"
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap1.json:50: "excluded_bed": "D:/fClaHyb_v1.0.2_2026-11-29/MASK_INTERVALS_v1.0.2.bed",
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap1.json:52: "path": "F:/data/_WL_GFC_SD_closure_2026-11-29/L21_FC09_cluster_architecture/RESULTS/inputs_derived/pairs_carried_to_rank_gap1.tsv",
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap1.json:69: "path": "F:/data/_WL_GFC_SD_closure_2026-11-29/L04_SD_pair_groups/RESULTS/D09_SD_copies_2026-11-29.tsv",
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap1.json:77: "path": "F:/data/_WL_GFC_SD_closure_2026-11-29/L01_W34_idmap_fix/RESULTS/final_ruleB/W34_TMUDR_per_label_ruleB_2026-11-29.tsv",
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap1.json:251: "cache_dir": "D:/_WL_GFC_SD_closure_2026-11-29_data/L21_FC09_cache/rank_gap1",
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap1.json:252: "similarity_cache_dir": "D:/_WL_GFC_SD_closure_2026-11-29_data/L21_FC09_cache/similarity_store"
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap2.json:3: "path": "F:/data/_WL_GFC_SD_closure_2026-11-29/L19_FC04_rank_first_clusters/RESULTS/FC04_candidate_membership_and_boundary_table_2026-11-30.tsv",
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap2.json:29: "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Gar/fClaHyb_Gar_genes_lifton/biotype_subsets/fClaHyb_Gar.lifton.protein_coding.sorted.gff3.gz"
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap2.json:32: "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Gar/fClaHyb_Gar_genes_lifton/biotype_subsets/fClaHyb_Gar.lifton.pseudogene.sorted.gff3.gz"
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap2.json:34: "protein_fasta": "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Gar/fClaHyb_Gar_genes_lifton/sequences/fClaHyb_Gar.lifton.protein.faa"
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap2.json:38: "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Mac/fClaHyb_Mac_genes_lifton/biotype_subsets/fClaHyb_Mac.lifton.protein_coding.sorted.gff3.gz"
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap2.json:41: "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Mac/fClaHyb_Mac_genes_lifton/biotype_subsets/fClaHyb_Mac.lifton.pseudogene.sorted.gff3.gz"
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap2.json:43: "protein_fasta": "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Mac/fClaHyb_Mac_genes_lifton/sequences/fClaHyb_Mac.lifton.protein.faa"
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap2.json:47: "Gar": "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Gar/fClaHyb_Gar_genome/fClaHyb_Gar_LG.gaps.fromFASTA.bed",
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap2.json:48: "Mac": "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Mac/fClaHyb_Mac_genome/fClaHyb_Mac_LG.gaps.fromFASTA.bed"
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap2.json:50: "excluded_bed": "D:/fClaHyb_v1.0.2_2026-11-29/MASK_INTERVALS_v1.0.2.bed",
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap2.json:52: "path": "F:/data/_WL_GFC_SD_closure_2026-11-29/L21_FC09_cluster_architecture/RESULTS/inputs_derived/pairs_carried_to_rank_gap2.tsv",
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap2.json:69: "path": "F:/data/_WL_GFC_SD_closure_2026-11-29/L04_SD_pair_groups/RESULTS/D09_SD_copies_2026-11-29.tsv",
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap2.json:77: "path": "F:/data/_WL_GFC_SD_closure_2026-11-29/L01_W34_idmap_fix/RESULTS/final_ruleB/W34_TMUDR_per_label_ruleB_2026-11-29.tsv",
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap2.json:251: "cache_dir": "D:/_WL_GFC_SD_closure_2026-11-29_data/L21_FC09_cache/rank_gap2",
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap2.json:252: "similarity_cache_dir": "D:/_WL_GFC_SD_closure_2026-11-29_data/L21_FC09_cache/similarity_store"
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap3.json:3: "path": "F:/data/_WL_GFC_SD_closure_2026-11-29/L19_FC04_rank_first_clusters/RESULTS/FC04_candidate_membership_and_boundary_table_2026-11-30.tsv",
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap3.json:29: "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Gar/fClaHyb_Gar_genes_lifton/biotype_subsets/fClaHyb_Gar.lifton.protein_coding.sorted.gff3.gz"
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap3.json:32: "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Gar/fClaHyb_Gar_genes_lifton/biotype_subsets/fClaHyb_Gar.lifton.pseudogene.sorted.gff3.gz"
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap3.json:34: "protein_fasta": "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Gar/fClaHyb_Gar_genes_lifton/sequences/fClaHyb_Gar.lifton.protein.faa"
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap3.json:38: "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Mac/fClaHyb_Mac_genes_lifton/biotype_subsets/fClaHyb_Mac.lifton.protein_coding.sorted.gff3.gz"
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap3.json:41: "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Mac/fClaHyb_Mac_genes_lifton/biotype_subsets/fClaHyb_Mac.lifton.pseudogene.sorted.gff3.gz"
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap3.json:43: "protein_fasta": "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Mac/fClaHyb_Mac_genes_lifton/sequences/fClaHyb_Mac.lifton.protein.faa"
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap3.json:47: "Gar": "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Gar/fClaHyb_Gar_genome/fClaHyb_Gar_LG.gaps.fromFASTA.bed",
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap3.json:48: "Mac": "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Mac/fClaHyb_Mac_genome/fClaHyb_Mac_LG.gaps.fromFASTA.bed"
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap3.json:50: "excluded_bed": "D:/fClaHyb_v1.0.2_2026-11-29/MASK_INTERVALS_v1.0.2.bed",
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap3.json:52: "path": "F:/data/_WL_GFC_SD_closure_2026-11-29/L21_FC09_cluster_architecture/RESULTS/inputs_derived/pairs_carried_to_rank_gap3.tsv",
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap3.json:69: "path": "F:/data/_WL_GFC_SD_closure_2026-11-29/L04_SD_pair_groups/RESULTS/D09_SD_copies_2026-11-29.tsv",
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap3.json:77: "path": "F:/data/_WL_GFC_SD_closure_2026-11-29/L01_W34_idmap_fix/RESULTS/final_ruleB/W34_TMUDR_per_label_ruleB_2026-11-29.tsv",
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap3.json:251: "cache_dir": "D:/_WL_GFC_SD_closure_2026-11-29_data/L21_FC09_cache/rank_gap3",
lanes/L21_FC09_cluster_architecture/code/config/run_FC04_rank_gap3.json:252: "similarity_cache_dir": "D:/_WL_GFC_SD_closure_2026-11-29_data/L21_FC09_cache/similarity_store"
lanes/L21_FC09_cluster_architecture/code/config/run_W32_gap500kb_baseline.json:3: "path": "F:/data/manuscript_ready/_worklines_2026-11-26/W32_GENESPACE_all_clusters/RESULTS/W32_clusters_all_2026-11-27.tsv",
lanes/L21_FC09_cluster_architecture/code/config/run_W32_gap500kb_baseline.json:24: "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Gar/fClaHyb_Gar_genes_lifton/biotype_subsets/fClaHyb_Gar.lifton.protein_coding.sorted.gff3.gz"
lanes/L21_FC09_cluster_architecture/code/config/run_W32_gap500kb_baseline.json:27: "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Gar/fClaHyb_Gar_genes_lifton/biotype_subsets/fClaHyb_Gar.lifton.pseudogene.sorted.gff3.gz"
lanes/L21_FC09_cluster_architecture/code/config/run_W32_gap500kb_baseline.json:29: "protein_fasta": "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Gar/fClaHyb_Gar_genes_lifton/sequences/fClaHyb_Gar.lifton.protein.faa"
lanes/L21_FC09_cluster_architecture/code/config/run_W32_gap500kb_baseline.json:33: "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Mac/fClaHyb_Mac_genes_lifton/biotype_subsets/fClaHyb_Mac.lifton.protein_coding.sorted.gff3.gz"
lanes/L21_FC09_cluster_architecture/code/config/run_W32_gap500kb_baseline.json:36: "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Mac/fClaHyb_Mac_genes_lifton/biotype_subsets/fClaHyb_Mac.lifton.pseudogene.sorted.gff3.gz"
lanes/L21_FC09_cluster_architecture/code/config/run_W32_gap500kb_baseline.json:38: "protein_fasta": "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Mac/fClaHyb_Mac_genes_lifton/sequences/fClaHyb_Mac.lifton.protein.faa"
lanes/L21_FC09_cluster_architecture/code/config/run_W32_gap500kb_baseline.json:42: "Gar": "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Gar/fClaHyb_Gar_genome/fClaHyb_Gar_LG.gaps.fromFASTA.bed",
lanes/L21_FC09_cluster_architecture/code/config/run_W32_gap500kb_baseline.json:43: "Mac": "F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Mac/fClaHyb_Mac_genome/fClaHyb_Mac_LG.gaps.fromFASTA.bed"
lanes/L21_FC09_cluster_architecture/code/config/run_W32_gap500kb_baseline.json:45: "excluded_bed": "D:/fClaHyb_v1.0.2_2026-11-29/MASK_INTERVALS_v1.0.2.bed",
lanes/L21_FC09_cluster_architecture/code/config/run_W32_gap500kb_baseline.json:47: "path": "F:/data/manuscript_ready/_worklines_2026-11-26/W32_GENESPACE_all_clusters/RESULTS/W32_cluster_pairs_all_2026-11-27.tsv",
lanes/L21_FC09_cluster_architecture/code/config/run_W32_gap500kb_baseline.json:68: "path": "F:/data/_WL_GFC_SD_closure_2026-11-29/L04_SD_pair_groups/RESULTS/D09_SD_copies_2026-11-29.tsv",
lanes/L21_FC09_cluster_architecture/code/config/run_W32_gap500kb_baseline.json:76: "path": "F:/data/_WL_GFC_SD_closure_2026-11-29/L01_W34_idmap_fix/RESULTS/final_ruleB/W34_TMUDR_per_label_ruleB_2026-11-29.tsv",
lanes/L21_FC09_cluster_architecture/code/config/run_W32_gap500kb_baseline.json:87: "cache_dir": "D:/_WL_GFC_SD_closure_2026-11-29_data/L21_FC09_cache/W32_gap500kb",
lanes/L21_FC09_cluster_architecture/code/config/run_W32_gap500kb_baseline.json:88: "similarity_cache_dir": "D:/_WL_GFC_SD_closure_2026-11-29_data/L21_FC09_cache/similarity_store"
lanes/L21_FC09_cluster_architecture/code/gfcarch/modules.py:3: Approach taken from the ordered-token engine of SatChain (`F:\\data\\SatChain\\code\\module_order.py`, read 2026-11-30; the
lanes/L21_FC09_cluster_architecture/code/tests/test_gfcarch.py:34: orig = r"F:\data\manuscript_ready\_worklines_2026-11-26\W37_architecture_discovery\code\w37_lib.py"
lanes/L21_FC09_cluster_architecture/code/tools/aerolysin_step_check.py:6: FA = r"D:\fClaHyb_v1.0.2_2026-11-29\fClaHyb_v1.0.2_Mac_LG.fa"
lanes/L21_FC09_cluster_architecture/code/tools/make_inputs_md.py:25: for p in (r"D:\_APPENDUM_v2_full_unpack_2026-11-30\satdna_manuscript_package_v1.2\11_GENE_CLUSTER_INTERNAL_ARCHITECTURE_UNSUPERVISED_SPEC_v1.0.md",
lanes/L21_FC09_cluster_architecture/code/tools/make_inputs_md.py:26: r"D:\_APPENDUM_v2_full_unpack_2026-11-30\satdna_manuscript_package_v1.2\13_D01_D02_X002_RANK_BASED_DISCOVERY_UPGRADE_v1.0.md",
lanes/L21_FC09_cluster_architecture/code/tools/make_inputs_md.py:27: r"F:\data\manuscript_ready\_worklines_2026-11-26\W37_architecture_discovery\code\w37_lib.py (copied unchanged into code\gfcarch\)",
lanes/L21_FC09_cluster_architecture/code/tools/make_inputs_md.py:28: r"F:\data\SatChain\code\module_order.py (approach reimplemented, not imported)",
lanes/L21_FC09_cluster_architecture/code/tools/make_inputs_md.py:29: r"F:\data\_WL_GFC_SD_closure_2026-11-29\L19_FC04_rank_first_clusters\RESUME_STATE.md (table schema of the rank-first calls)",
lanes/L21_FC09_cluster_architecture/code/tools/make_inputs_md.py:30: r"D:\fClaHyb_v1.0.2_2026-11-29\fClaHyb_v1.0.2_Mac_LG.fa (aerolysin step check only, one interval of LG02)"):
lanes/L21_FC09_cluster_architecture/code/tools/trim16_record.py:20: HOG = r"F:\data\manuscript_ready\_repetitive\analysis_array_catalogue_lifton\out\hog_n8_ml_sh80_c0.5_genes.tsv"
lanes/L22_FC10_microsynteny_hog_glyphs/code/write_inputs.py:24: rows += ["", "Read for the design, not by the code: specification `D:\\_APPENDUM_v2_full_unpack_2026-11-30\\satdna_manuscript_package_v1.2\\19_MICROSY
lanes/L22_FC10_microsynteny_hog_glyphs/code/write_inputs.py:25: "original drawing code `F:\\data\\manuscript_ready\\_figure_upgrades_2026-11-26\\U2_gene_family_clusters\\code\\build_companion_figure.py`, `u2_common
lanes/L22_FC10_microsynteny_hog_glyphs/code/write_inputs.py:26: "manuscripts read only for numbering and comments: `Manuscript_draft_v202_30_NOV_2026_MAIN.docx`, `Manuscript_v163x_SHORT_SatDNA_30_NOV_2026.docx`, `S
lanes/L22_FC10_microsynteny_hog_glyphs/code/write_inputs.py:27: "Cache written by the code: `D:\\_WL_GFC_SD_closure_2026-11-29_data\\L22_cache\\genes_<hap>_*.tsv` (gene table parsed from the GFF3; can be deleted)."
lanes/L22_FC10_microsynteny_hog_glyphs/code/fc10/config.py:10: ANN = "F:/data/fClaHyb_func_annotation_v1.0/"
lanes/L22_FC10_microsynteny_hog_glyphs/code/fc10/config.py:11: REP = "F:/data/manuscript_ready/_repetitive/analysis_array_catalogue_lifton/out/"
lanes/L22_FC10_microsynteny_hog_glyphs/code/fc10/config.py:143: gene_cache="D:/_WL_GFC_SD_closure_2026-11-29_data/L22_cache",
lanes/L22_FC10_microsynteny_hog_glyphs/code/fc10/config.py:146: cluster_pairs="F:/data/manuscript_ready/_worklines_2026-11-26/W32_GENESPACE_all_clusters/RESULTS/W32_cluster_pairs_all_2026-11-27.tsv",
lanes/L22_FC10_microsynteny_hog_glyphs/code/fc10/config.py:147: clusters="F:/data/manuscript_ready/_worklines_2026-11-26/W32_GENESPACE_all_clusters/RESULTS/W32_clusters_all_2026-11-27.tsv",
lanes/L22_FC10_microsynteny_hog_glyphs/code/fc10/config.py:149: bulk="D:/_WL_GFC_SD_closure_2026-11-29_data/L22_FC10_outputs_2026-11-30",      # gallery pages, source data and audit files (F: is nearly full)
lanes/L22_FC10_microsynteny_hog_glyphs/code/fc10/config.py:150: bulk_2026_12="D:/_WL_GFC_SD_closure_2026-11-29_data/L22_FC10_2026-12-01",       # renders of the 1 Dec round (manuscript mode, Fig. 3C drafts)
lanes/L22_FC10_microsynteny_hog_glyphs/code/fc10/config.py:152: fasta_Gar="D:/fClaHyb_v1.0.2_2026-11-29/fClaHyb_v1.0.2_Gar_LG.fa", fasta_Mac="D:/fClaHyb_v1.0.2_2026-11-29/fClaHyb_v1.0.2_Mac_LG.fa",   # assembly gap
lanes/L35_HOGweave_cluster_matrices_network/code/regressions.py:24: W34_COPIES = r"F:\data\manuscript_ready\_worklines_2026-11-26\W34_copy_decomposition_TMUDR\work\01_copies.tsv"
lanes/L35_HOGweave_cluster_matrices_network/code/regressions.py:25: W34_CLUSTERS = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L01_W34_idmap_fix\work_ruleB\02_clusters.tsv"
lanes/L35_HOGweave_cluster_matrices_network/code/run_gfc09.py:24: BULK = "D:/_WL_GFC_SD_closure_2026-11-29_data/L35_2026-12-01/GFC09_2026-12-01"
lanes/L35_HOGweave_cluster_matrices_network/code/run_hogweave.py:9: Full tables: D:\\_WL_GFC_SD_closure_2026-11-29_data\\L35_2026-12-01\\<label>_<run folder>\\<FAM>\\ (F: is nearly full);
lanes/L35_HOGweave_cluster_matrices_network/code/run_hogweave.py:20: BULK = "D:/_WL_GFC_SD_closure_2026-11-29_data/L35_2026-12-01"          # full tables; the small summary files are copied to RESULTS
lanes/L35_HOGweave_cluster_matrices_network/code/explore2_gfc09_coordinator.py:10: R = os.path.join(HERE, "..", "RESULTS", f"GFC09_{D}"); BIG = rf"D:\_WL_GFC_SD_closure_2026-11-29_data\L35_2026-12-01\GFC09_{D}"
lanes/L35_HOGweave_cluster_matrices_network/code/explore2_gfc09_coordinator.py:81: att = pd.read_csv(r"F:\data\_WL_GFC_SD_closure_2026-11-29\L27_family_biological_attributes\RESULTS\FAMILY_ATTRIBUTES_2026-11-30.tsv", sep="\t", commen
lanes/L35_HOGweave_cluster_matrices_network/code/explore_gfc09_coordinator.py:13: R = os.path.join(HERE, "..", "RESULTS", f"GFC09_{D}"); BIG = rf"D:\_WL_GFC_SD_closure_2026-11-29_data\L35_2026-12-01\GFC09_{D}"
lanes/L35_HOGweave_cluster_matrices_network/code/explore_gfc09_coordinator.py:164: pf = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L09_nucleotide_kmer_engine\RESULTS\PERFISH_cohort_CC_genotype_estimates_2026-12-01.tsv"
lanes/L35_HOGweave_cluster_matrices_network/code/fig_matrices_network_coordinator.py:3: run_folder_name = a folder under D:\\_WL_GFC_SD_closure_2026-11-29_data\\L35_2026-12-01 (default: the CHECK T1 run).
lanes/L35_HOGweave_cluster_matrices_network/code/fig_matrices_network_coordinator.py:13: BASE = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L35_2026-12-01"
lanes/L35_HOGweave_cluster_matrices_network/code/hogweave/graphlayer.py:11: WL = r"F:\data\_WL_GFC_SD_closure_2026-11-29"
lanes/L35_HOGweave_cluster_matrices_network/code/hogweave/graphlayer.py:15: W32 = r"F:\data\manuscript_ready\_worklines_2026-11-26\W32_GENESPACE_all_clusters\RESULTS"
lanes/L35_HOGweave_cluster_matrices_network/code/hogweave/graphlayer.py:18: GENE_CACHE = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L35_2026-12-01\gene_cache"
lanes/L35_HOGweave_cluster_matrices_network/code/hogweave/universe.py:12: WL = r"F:\data\_WL_GFC_SD_closure_2026-11-29"
lanes/L28_duplication_age_bracketed/code/l28_b4_residual_check.py:16: ap = argparse.ArgumentParser(); ap.add_argument("--trees-dir", default=r"D:\_WL_tree_rebuild_TRIM_CTL_2026-11-29\b4_trees"); ap.add_argument("--date",
lanes/L28_duplication_age_bracketed/code/l28_lib.py:15: L08CODE = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\code"
lanes/L28_duplication_age_bracketed/code/l28_lib.py:22: WL = r"F:\data\_WL_GFC_SD_closure_2026-11-29"
lanes/L28_duplication_age_bracketed/code/l28_lib.py:28: GENE_CACHE = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L22_cache"
lanes/L28_duplication_age_bracketed/code/l28_lib.py:31: D1_PAIRS = r"F:\data\manuscript_ready\_worklanes_2026-11-10_night\D1_dup_modes\tables\D1_pairs_modes.tsv"
lanes/L28_duplication_age_bracketed/code/l28_lib.py:32: ORTH_KS = r"F:\data\Siluriformes_comparative_v1.0\_orthogroup_discovery_2026-10-29\E4_Ks_dNdS\ortholog_kaks.tsv"
lanes/L28_duplication_age_bracketed/code/l28_run.py:7: --trees-dir: folder with <subset>*_17taxa_T1.treefile (default D:\\_WL_tree_rebuild_TRIM_CTL_2026-11-29\\b4_trees)
lanes/L28_duplication_age_bracketed/code/l28_run.py:317: ap.add_argument("--trees-dir", default=r"D:\_WL_tree_rebuild_TRIM_CTL_2026-11-29\b4_trees")
lanes/L18_hog_network_figures/code/l18_common.py:11: ROOT = r"F:\data\_WL_GFC_SD_closure_2026-11-29"
```

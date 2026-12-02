"""gfcgraph: physical-copy catalogue and typed family / HOG graph (closure v4.5 task F-C03, lane L08, 2026-11-29).

    from gfcgraph import build_file, export, gate, View, build_view, view_table, find_copies, copy_record

Code only. No production run was made with it; the fixture results are not genome results.
"""
from .model import Graph, SCHEMA_VERSION, NODE_TYPES, EDGE_TYPES
from .settings import DEFAULTS, make as make_settings
from .evidence import EvidenceRecord, load_gff_models, load_miniprot_gff, load_candidates_tsv, load_bed
from .copies import build_copies
from .layers import (add_labels, add_label_relations, add_memberships, memberships_from_evidence, add_orthogroups, og_crosswalk,
                     read_orthogroups_wide, read_assignments_long, add_hogs, hog_lineage, hog_at_level, add_blocks, add_copy_pair_edges)
from .views import (View, build_view, drop_view, view_table, loci_table, view_loci, count_copies, chrom_ranks, ranked_copies,
                    add_locus_matches, add_locus_absence, composition_edges, build_components, r5_state, crosswalk_clusters,
                    gap_rule_caller, imported_caller, rejection_reasons, view_rejections, view_presets, annotation_axes)
from .reconcile import (NOT_ASSESSABLE, resolve_level, SpeciesTree, GeneTree, Rooted, RootError, gene_tree_from_newick, gene_tree_from_graph, roots, reconcile, partition_of,
                        compare_partitions, sensitivity, scheme_name, FROM_SETTINGS, resolve_min_support, prune_species_tree, scheme_partition, compare_schemes, drop_scheme, set_scheme_of_record, assign_hogs, root_sensitivity)
from .invariants import check, gate, rebuild_gate, GateError
from .integrate import (DIMENSIONS, RESOLUTIONS, POSITIONS, EVIDENCE_SETTINGS, catalogue_digest, reconcile_copy, reconcile_target,
                        import_dup_nodes, import_evidence, import_mapping, validate_spec, mark_conflicts, evidence_of, records_table,
                        evidence_counts, evidence_view_table, summarize, spec_from_inventory, check_evidence)
from .trees import (parse_newick, import_tree, TreeView, scheme_tree_agreement, nesting_vs_tree, link_dup_nodes_to_tree, tree_table, check_trees)
from .stability import (hog_stability, alternative_memberships, alternative_partitions, microsynteny_support, configurations_from_trees, recovered, STABILITY_SETTINGS)
from .b4 import (CORE_ROOTS, SENSITIVITY_ROOTS, RESIDUAL_TEXT, RESIDUAL_SCOPE, RESIDUAL_SCOPES, ONE_TO_ONE_NOTE, ASSIGNMENT_STATES, ASSIGNMENT_CAUSES, REASON_VOCABULARY, state_with_kind)      # 2026-12-01: names for readers of the B4 tables
from .eligibility import (ELIGIBILITY_RULES, membership_state, tree_eligibility, export_tree_inputs)
from .crosswalk import (CROSSWALK_SETTINGS, declare_node_taxa, node_taxa_from_species_tree, equivalent, node_equivalence_table, compare_schemes_at_nodes, compare_partitions_at_nodes, node_binding, genespace_id_crosswalk)
from .build import build, build_file, export, copy_record, find_copies, copies_table, evidence_table, schema_text

from .runcheck import assert_run_compatible, run_info, RunIncompatible                          # 0.7.1: reader-side check of a B4 run folder
from . import families                                                                           # 0.7.2 (L58): the family is a parameter; registry code/families/<ID>.family.json
from .families import FamilyDefinitionError
from .version import __version__      # 0.7.2 (L58, family as a parameter); 0.7.1 (2026-12-01 fix round): residual scope core_roots_all_configs by default, scheme id carries root set / scope / version, state_with_kind, group_kind in B4_views

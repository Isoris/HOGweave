"""gfcgraph settings block (F-C03, 2026-11-29).

EVERY number and list below is a PROPOSAL or a value inherited from an existing method card.
Nothing here is approved by the author. Change them in one place (or pass a dict to
`settings.make(...)`); every build writes the values it used into manifest.json.

origin tags:
  inherited:<card>  value taken from an existing method card / script, kept as the comparison baseline
  proposal          new in this module, awaiting the author
"""
import copy

DEFAULTS = {
    # ---- physical-copy merge -------------------------------------------------------------------
    # reciprocal overlap at which two source loci are one physical copy.
    # inherited: W33 07_double_records.py primary rule and M131 step 7 (0.5). Spec 16 calls it
    # "a candidate benchmark, not sufficient by itself": that is why bridging / nesting never merge.
    "merge_min_reciprocal_overlap": 0.5,
    # overlap is measured on coding blocks when BOTH loci carry CDS blocks, else on the spans.  proposal
    "overlap_basis": "cds_if_both_else_span",
    # chaining of alignment fragments of one target protein into one source locus.
    # inherited: M131 step 4 (gap <= 20 kb, protein position not stepping back > 30 aa).
    "fragment_max_gap_bp": 20000,
    "fragment_max_target_backstep_aa": 30,
    # share of a copy that a longer model must cover to count as "spanning" it (bridging test);
    # same value as the merge threshold.  proposal
    "bridge_min_cover_of_copy": 0.5,
    # ---- long spliced alignments (item HOG.FC03.I065; added 2026-12-01) --------------------------
    # AUTHOR DECISION (check pack X001 check 3, D04 / D10 rule; as quoted in L23_W38_followup\RESULTS\
    # REQUEST_for_coordinator_L08_long_spliced_alignment_2026-11-30.md): "spliced alignments spanning > 30 kb are chimeras
    # and are not copies" ("remove the 80-kb hatching alignment everywhere [yes]"). The VALUE is the author's; the way it is
    # applied is written in long_spliced_alignment_rule. An alignment or candidate record (never a gene model) whose genomic
    # span is LONGER than this value is not a copy: it is kept in the copy table as an excluded row with the flag
    # long_spliced_alignment and the reason "span <n> bp > <value>", and it never merges with, bridges or flags another copy
    # (the rule runs BEFORE the merge and BEFORE the bridging rule). None or 0 = rule off (the behaviour before 2026-12-01).
    "long_spliced_alignment_max_span_bp": 30000,
    "long_spliced_alignment_rule": {"by": "author", "value_bp": 30000, "status": "value decided by the author; application as coded here",
                                    "source": "check pack X001 check 3 (D04 / D10 rule), quoted in L23_W38_followup REQUEST_for_coordinator_L08_long_spliced_alignment_2026-11-30.md; item HOG.FC03.I065",
                                    "applies_to": "records whose kind is not in exclusive_kinds (protein_alignment, candidate), each record alone, before fragments are chained",
                                    "comparison": "span = end - start + 1 of the record; excluded when span > value (a span equal to the value is kept)"},
    # evidence kinds whose own locus boundaries are respected: two loci of the same source and of
    # one of these kinds are never fused into one copy.  proposal
    "exclusive_kinds": ["gene_model", "de_novo_model", "pseudogene_record"],
    # order used ONLY to pick the evidence record that names a copy (identifier convention; it is
    # not a preference for one annotation).  proposal
    "id_anchor_order": ["lifton", "lifton_pseudogene", "braker3", "miniprot", "candidate"],
    # ---- exclusion BED ------------------------------------------------------------------------
    # "any_overlap": a copy sharing >= 1 bp with an excluded interval is flagged excluded
    # (kept in the master tables, absent from every view).  AUTHOR DECISION decided 2026-11-29 (item HOG.FC03.I105,
    # answered in WL10 chat: "any overlap excludes, yes"): partial overlaps included; rows flagged, never deleted.
    "exclusion_rule": "any_overlap",
    # ---- baseline locus rule (only used when no rank-first caller / imported table is given) ----
    # inherited: M047 (>= 3 members, gap <= 500 kb). The cluster rule is an OPEN author decision
    # (>= 5 copies or >= 3 members); F-C04 replaces this caller.
    "locus_gap_rule": {"max_gap_bp": 500000, "min_members": 3},
    # ---- locus correspondence ----------------------------------------------------------------
    # evidence types that may connect loci into an R5 matched component.  proposal (names only)
    "positional_evidence_types": ["genespace_collinearity", "dna_anchor", "whole_genome_alignment",
                                  "flank_kmer_anchor"],
    # evidence types that describe composition only and can NEVER build a component (file 27, section 3).
    "composition_evidence_types": ["hog_composition", "orthogroup_composition", "transferred_id"],
    # ---- R3 (phylogenetic group) ------------------------------------------------------------------
    # AUTHOR DECISION 2026-11-29 (frozen): the reconciled ML gene tree, with HOGs cut at an explicit ancestral species-tree
    # node, is the PRIMARY R3 scheme and the default phylogenetic-group axis of every view. OrthoFinder N-level HOGs =
    # independent method comparison; DendroBLAST N8 groups = historical comparison; incompatible partitions are never merged.
    "r3_scheme_of_record": {"value": "ml_reconciled", "decided": "2026-11-29", "by": "author", "status": "frozen"},
    # AUTHOR DECISIONS 2026-11-29 (AUTHOR_TREE_RECONSTRUCTION_AND_HOG_DECISIONS, binding):
    "r3_levels": {"decided": "2026-11-29", "rule": "nested ancestral levels; the Gar-Mac last common ancestor is the PRIMARY comparative level",
                  "note": "the node NAME depends on the species tree (N12 in the 17-species ASTRAL tree, Clariidae in the WL05 topologies): given per run"},
    "r3_min_support": {"decided": "2026-11-29", "high_confidence": [80, 95], "labels": ["SH-aLRT", "UFBoot"],
                       "rule": "a duplication call under it is uncertain (unresolved), its descendants are kept, never deleted"},
    "r3_root_rule": {"decided": "2026-11-29", "rule": "all duplication-minimising roots, ties retained; loss-aware, midpoint and informative-outgroup roots as sensitivity; no tied root is picked"},
    "r3_species_tree": {"decided": "2026-11-29", "rule": "reference species tree pruned to the taxa with valid sequences in the tree; 17- and 13-taxon scopes compared"},
    "r3_family_boundary": {"decided": "2026-11-29", "rule": "start broad; membership resolved afterwards by sequence, domain, phylogenetic and positional evidence"},
    "r3_existing_trees": {"decided": "2026-11-29", "rule": "build-1 / build-2 trees = regression and historical comparison only; the two pilot families are rebuilt from the combined repertoire"},
    # STILL OPEN (PROPOSAL):
    "r3_group_not_one_branch_side": "report_and_keep",   # what happens to an imported group that is not one side of a branch
    "r3_node_call_rule": "species_overlap",              # rule of both existing codes; 'lca' is the alternative
    # ---- copy-pair edge types accepted from other lanes ------------------------------------------
    "copy_pair_edge_types": ["seq_similarity", "sd_link", "tree_event", "copy_correspondence"],
}


# ---- optional settings (gfcgraph 0.7.4, lane L64) --------------------------------------------------
# A setting listed here is NOT in DEFAULTS: a build that does not name it writes exactly the settings block of before (the TRIM /
# CTL record and every stored manifest stay comparable), and the code reads it with settings.get(name) -> the value below.
#   canonical_model_anchor (PROPOSAL of lane L64; requested by the coordinator after lanes L59 / L60): False = rules a-f of
#     copies.py as before. True = rule g: a gene model of the canonical annotation (kind gene_model of the first source of
#     id_anchor_order) is always a copy row of its own and its anchor; de novo models it covers become alternative models of it;
#     a kept model longer than long_spliced_alignment_max_span_bp is flagged long_model_over_<n>kb. It CHANGES catalogue rows:
#     since 0.7.5 the value for a family is the explicit setting of its definition file (block pipeline_settings; absent = off, as
#     for TRIM and CTL; NLR has it on), never its status (gfcgraph.families.pipeline_settings). The kept copy has the span of the
#     gene model (0.7.5). Meant to be on for the next catalogue build (config "settings": {"canonical_model_anchor": true}); the
#     author has not decided it.
OPTIONAL = {"canonical_model_anchor": False}


def make(overrides=None):
    s = copy.deepcopy(DEFAULTS)
    for k, v in (overrides or {}).items():
        if k not in s and k not in OPTIONAL:
            raise KeyError(f"unknown setting: {k}")
        if k in OPTIONAL and not isinstance(v, type(OPTIONAL[k])):
            raise TypeError(f"setting {k} must be {type(OPTIONAL[k]).__name__}, got {v!r}")
        s[k] = v
    return s

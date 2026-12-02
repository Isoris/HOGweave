"""Order F-C10 (lane L22): constants, input paths, status vocabulary. Nothing here is a biological result.
Every path can be replaced through a JSON file (--paths) or the keyword `overrides` of `paths()`."""
import os, json, glob, hashlib, datetime

VERSION = "fc10 0.3.1 (2026-12-01, family as a parameter: lane L58)"
DATE = datetime.date.today().isoformat()
LANE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
WL = os.path.dirname(LANE)
L08 = os.path.join(WL, "L08_copy_catalogue_hog_graph", "RESULTS")
ANN = "F:/data/fClaHyb_func_annotation_v1.0/"
REP = "F:/data/manuscript_ready/_repetitive/analysis_array_catalogue_lifton/out/"

ASSEMBLY = "fClaHyb v1.0.2"
SPECIES = {"Gar": "Clarias gariepinus", "Mac": "Clarias macrocephalus"}
MASKED = [("Gar", "C_gar_LG15", 1806486, 4039272), ("Mac", "C_mac_LG15", 26034390, 26947880)]

# reader names (figure text never shows an internal identifier)
FAMILY_NAME = {"TRIM": "TRIM (tripartite motif) family", "CTL": "C-type lectin family", "SYN": "synthetic family"}
FAMILY_SHORT = {"TRIM": "TRIM family", "CTL": "C-type lectin family", "SYN": "Synthetic family"}
# family labels of the supplementary cluster table (panels A / D) that belong to each broad family: matched by these words
LEGACY_KEYWORDS = {"TRIM": ("trim", "tripartite"), "CTL": ("lectin", "cd209"), "SYN": ("syn",)}


# fc10 0.3.1 (lane L58): the family is a parameter. Every family registered in the L08 family registry
# (L08 code\families\<ID>.family.json, read through gfcgraph.families) is accepted without a code edit: its reader names, the
# keywords of its legacy labels and its input folders come from its definition. The three literals above stay as they were
# (TRIM, CTL, SYN); a registered family that is not in them is added from the registry.
def family_registry():
    import sys
    code = os.path.join(WL, "L08_copy_catalogue_hog_graph", "code")
    try:
        if code not in sys.path:
            sys.path.insert(0, code)
        from gfcgraph import families as F
        return F.registry(), F
    except Exception as e:                      # the figure code still runs for the literal families when L08 cannot be read
        print(f"NOTE (fc10.config): family registry of L08 not read ({type(e).__name__}: {e}); only the families named in fc10/config.py are known")
        return {}, None


REGISTRY, _FAMREG = family_registry()
for _k, _d in REGISTRY.items():
    FAMILY_NAME.setdefault(_k, _d.label("fc10_long", _d["name"])); FAMILY_SHORT.setdefault(_k, _d.label("fc10_short", _d["name"]))
    LEGACY_KEYWORDS.setdefault(_k, tuple(_d.label("legacy_keywords", ())))
FAMILIES = tuple(_FAMREG.ordered_default_ids()) if _FAMREG else ("TRIM", "CTL")          # families of a run without --family (TRIM, CTL)
ALL_FAMILIES = tuple(sorted(set(FAMILIES) | set(REGISTRY)))                               # ids accepted by --family
CANDIDATE_LEGACY = {_k: _d.label("candidate_legacy", "") for _k, _d in REGISTRY.items()} or {"TRIM": "ubiquitin-protein ligase trim16-like", "CTL": "c-type lectin domain"}
LEGACY_TAG = "TRIM_CTL_2026-11-29"; FAMILY_FOLDER_KEYS = ("catalogue", "nodes", "position_edges", "leaf_map", "assignment_root")
LEVEL_NAME = {"N12": "last common ancestor of C. gariepinus and C. macrocephalus", "N0": "root of the catfish panel",
              "NX": "last common ancestor of the two species"}

# test and diagnostic runs of the assignment code: never the run of record
TEST_RUN_PREFIXES = ("B4fix_", "L14_diag_", "TEST_", "rebuilt_L14_partial_local")
# folders that can never be declared the run of record (--of-record is refused for them): check runs and runs of earlier code
NEVER_OF_RECORD = TEST_RUN_PREFIXES + ("L14_CHECK_", "L14_RECORD_T1_17taxa_2026-11-30", "L14_T2_2026-11-30", "L14_13taxa_2026-11-30")

# ============================================================ ONE BLOCK: columns and vocabularies of the upstream tables (2026-12-01)
# The five columns below are written by the L08 B4 code (RECEIPT_L08_B4_residual_rootset_2026-12-01.md, "SCHEMA FOR READERS").
# Each is looked for (1) in B4_copies_<FAM>.tsv of the run, (2) in the catalogue table. When a column is absent the documented
# fallback is used and the name of the fallback goes into column `fallbacks` of the plot table and into the page audit.
# Nothing here is derived from the look of a sequence: every value is a record of the pipeline.
SCHEMA = dict(
    columns=dict(group_kind="group_kind", group_flags="group_flags", assignment_state="assignment_state", reason_code="reason_code",
                 discovery_source="discovery_source", assignment_cause="assignment_cause"),
    copy_states_table="B4_copy_states_{fam}.tsv",        # per-copy companion table of the run folder: state, reason and discovery source of EVERY catalogue copy (join key copy_id)
    # values of group_kind / group_flags that mean "may contain more than one ancestral gene"
    residual_values=("residual", "residual_group", "residual_clade", "residual_root_stable"),
    # values of assignment_state -> internal status (keys of STATUS). A value not listed here is drawn as 'state_not_in_vocabulary'.
    state_values={
        "assigned_root_stable_group": "assigned", "in_residual_group": "assigned", "leaf_excluded_from_assignment": "excluded_interval",
        "assigned": "assigned", "grouped": "assigned", "root_stable": "assigned", "stable": "assigned",
        "residual": "assigned", "residual_group": "assigned",
        "residual_singleton": "residual_singleton", "single_copy": "residual_singleton",
        "unresolved_by_root": "unresolved_by_root", "level_not_assessable": "level_not_assessable",
        "unresolved": "unresolved", "unresolved_after_analysis": "unresolved",
        "analysis_not_completed": "assignment_pending", "not_yet_analysed": "assignment_pending", "pending": "assignment_pending",
        "not_tree_eligible": "not_tree_eligible", "not_in_tree": "not_in_a_tree", "not_in_a_tree": "not_in_a_tree",
        "excluded_interval": "excluded_interval"},
    # values of assignment_cause that name the kind of 'unresolved after analysis'
    cause_values={"unresolved_by_root": "unresolved_by_root", "gar_mac_level_not_assessable": "level_not_assessable", "no_requested_level_assessable": "level_not_assessable", "not_grouped_at_this_level": "unresolved"},
    # reason_code values of the upstream table -> two-letter code drawn on the figure (a value not listed is drawn 'ot'; the recorded text stays in the tables)
    reason_long={"no_protein_sequence": "np", "fragment_below_length_limit": "fr", "length_outlier_above_limit": "lo", "no_family_domain_in_annotation": "nd", "membership_rejected": "mr",
                 "internal_stop_codon": "sc", "unknown_residues_above_limit": "xr", "low_complexity_sequence": "lc", "long_spliced_alignment_rule": "la", "excluded_assembly_interval": "ex",
                 "duplicate_record_of_one_copy": "du", "isoform_not_chosen": "is", "subset_without_supported_candidate_or_family_domain": "ss", "subset_without_eligible_gar_mac_copy": "ss",
                 "subset_below_minimum_tree_size": "ss", "in_no_revised_group": "ng", "recorded_reason_without_code": "ot", "not_recorded": "nr"},
    # fallback for group_kind (column absent): list of copies in residual groups of the check run, written by the tree lane
    residual_copies_fallback=os.path.join(WL, "L14_tree_rebuild_TRIM_CTL", "RESULTS", "B4_CHECK_residual_copies_2026-11-30.tsv"),
    # fallback for reason_code (column absent): the text of catalogue column `reasons` (written by the tree-input step), matched
    # by these prefixes, first match wins; a text with no match gets code 'ot' and stays readable in the size / plot table
    reason_fallback=(("copy in an excluded assembly interval", "ex"), ("low-complexity", "lc"), ("membership rejected", "mr"), ("no protein sequence", "np"), ("fragment:", "fr"), ("no family-defining domain", "nd"),
                     ("length outlier", "lo"), ("disrupted", "dc"), ("insufficient alignable", "ia")),
    # fallback for discovery_source (column absent): tokens of catalogue column `sources_of_copy` (';'-joined)
    discovery_fallback_column="sources_of_copy",
    discovery_tokens={"lifton": "L", "braker3": "B", "lifton_pseudogene": "P", "wl06_h1": "A", "candidate": "K",
                      "miniprot": "M", "kmer": "S", "hmm": "H", "targeted_alignment": "T", "network": "N", "synteny": "Y"},
    orthogroup_column="orthogroup",
)
# reason codes (why a copy is not in a tree) -> reader words of the key. Codes are two lower-case letters.
REASON_CODES = {"np": "no usable protein sequence", "fr": "fragmented sequence", "dc": "disrupted coding sequence",
                "lo": "length outlier", "nd": "no family-defining domain", "ia": "insufficient alignable sequence", "mr": "membership rejected",
                "ot": "other recorded reason", "nr": "no reason recorded", "sc": "internal stop codon", "xr": "unknown residues above the limit", "lc": "low-complexity sequence",
                "la": "long spliced alignment rule", "ex": "excluded assembly interval", "du": "duplicate record of one copy", "is": "isoform not chosen", "ss": "subset tree not built (subset rule)",
                "ng": "in no revised group"}
# discovery routes (how a copy was found) -> reader words of the key. Codes are one capital letter; several can support one copy.
DISCOVERY_CODES = {"L": "LiftOn gene model", "B": "BRAKER3 gene model", "P": "LiftOn pseudogene record", "A": "missed-copy alignment route",
                   "K": "family candidate list", "M": "miniprot genomic search", "S": "k-mer sequence similarity", "H": "profile HMM search",
                   "T": "targeted sequence alignment", "N": "network-guided discovery", "Y": "synteny-guided discovery", "?": "route not in the vocabulary"}
# final classes of the publication legend: every internal status belongs to exactly one
STATE_CLASS = {"assigned": "group", "assigned_residual": "residual group", "residual_clade": "unresolved after analysis",
               "residual_singleton": "single copy at this level", "unresolved_by_root": "unresolved after analysis", "level_not_assessable": "unresolved after analysis",
               "unresolved": "unresolved after analysis", "assignment_pending": "analysis not yet completed", "not_tree_eligible": "not in a tree",
               "not_in_a_tree": "not in a tree", "excluded_interval": "on a masked assembly interval", "state_not_in_vocabulary": "state not in the vocabulary",
               "not_in_catalogue": "not among the catalogue copies", "excluded_from_assignment": "excluded from the assignment"}
# codes drawn beside the 'unresolved after analysis' mark (the state itself, from the assignment file)
UNRESOLVED_CODES = {"unresolved_by_root": ("ro", "group depends on the root"), "level_not_assessable": ("lv", "level not assessable in this subset tree"),
                    "unresolved": ("ug", "not grouped at this level"), "two_subset_trees": ("st", "groups differ between two subset trees"), "residual_clade": ("rc", "residual clade outside the groups")}
# ============================================================ end of the block


def label_prefix(of_record, level, primary="N12"):
    """decision 23: C (clade) until the assignment run of record exists; then H, at the Gar-Mac ancestor only"""
    return "H" if (of_record and str(level) == primary) else "C"


def run_is_refused_as_record(name):
    return str(name).startswith(NEVER_OF_RECORD)

# assignment status -> (reader words for the legend, marker, drawn as group pill)
STATUS = {
    "assigned":             ("group at the stated level (label and colour)", "pill", True),
    "assigned_residual":    ("residual group: may contain more than one ancestral gene (outlined label)", "pill_residual", True),
    "residual_clade":       ("residual clade (outside the groups)", "h", False),
    "residual_singleton":   ("single copy without a partner copy at this level", "D", False),
    "unresolved_by_root":   ("group not resolved: depends on the root", "o", False),
    "level_not_assessable": ("level not assessable in this subset", "s", False),
    "unresolved":           ("not grouped at this level", "p", False),
    "not_tree_eligible":    ("not in a tree: sequence not eligible", "v", False),
    "not_in_a_tree":        ("not in a tree", "^", False),
    "assignment_pending":   ("analysis not yet completed", "dotted", False),
    "excluded_interval":    ("on a masked assembly interval", "X", False),
    "state_not_in_vocabulary": ("state not in the vocabulary of the figure code", "*", False),
    "not_in_catalogue":     ("named copy not among the supported or candidate catalogue copies", "s", False),
}
STATUS["excluded_from_assignment"] = ("excluded from the assignment (code: recorded reason)", "p", False)
STATUS["nested_record"] = ("second record overlapping a drawn copy on the same strand (not counted as a copy)", ">", False)
GROUPED = ("assigned", "assigned_residual")
MIN_GFCGRAPH_OF_RECORD = (0, 7, 0)
# link types of the correspondence layer -> (reader words, main facet draws it, style)
LINKS = {
    "one_to_one_supported": ("one-to-one gene pair, neighbourhood and position supported", True, dict(color="#8e6bbf", lw=0.45, ls="-")),
    "one_to_one_not_supported": ("one-to-one gene pair, neighbourhood or position not supported", True, dict(color="#e8a33a", lw=0.55, ls=(0, (3, 1.6)))),
    "gene_based_pair": ("family copies joined by gene-based synteny only (one partner each)", True, dict(color="#2a9d8f", lw=0.5, ls=(0, (3, 1.6)))),
    "ambiguous_many": ("family copies with several gene-based partners (ambiguous)", False, dict(color="#8a939b", lw=0.4, ls=(0, (0.8, 1.4)))),
}
COPY_STATUS = {"annotated protein-coding": "annotated", "pseudogene record": "disrupted", "unannotated candidate": "unannotated",
               "de novo model only": "unannotated"}

DEFAULTS = dict(
    catalogue=os.path.join(L08, "tree_inputs_TRIM_CTL_2026-11-29", "{fam}_candidates.tsv"),
    nodes=os.path.join(L08, "og_network_TRIM_CTL_2026-11-29", "{fam}_nodes_sequences.tsv"),
    position_edges=os.path.join(L08, "og_network_TRIM_CTL_2026-11-29", "{fam}_edges_sequences_position.tsv.gz"),
    leaf_map=os.path.join(L08, "tree_inputs_TRIM_CTL_2026-11-29", "subsets", "{fam}_subset_leaf_map.tsv"),
    assignment_root=os.path.join(L08, "rebuilt_trees_TRIM_CTL_2026-11-29"),
    assignment_run="",                      # folder name of the run of record; empty = found by the rule of data.assignment_runs
    oto_pairs=os.path.join(WL, "L07_multik_protein_matcher", "RESULTS", "otosynteny_2026-11-29", "OTO_pairs_microsynteny_2026-11-29.tsv.gz"),
    oto_position=os.path.join(WL, "L07_multik_protein_matcher", "RESULTS", "otosynteny_2026-11-29", "OTO_pairs_position_2026-11-29.tsv.gz"),
    sd_copies=os.path.join(WL, "L04_SD_pair_groups", "RESULTS", "D09_SD_copies_2026-11-29.tsv"),
    genes_Gar=ANN + "fClaHyb_Gar/fClaHyb_Gar_genes_lifton/biotype_subsets/fClaHyb_Gar.lifton.protein_coding.gff3",
    genes_Mac=ANN + "fClaHyb_Mac/fClaHyb_Mac_genes_lifton/biotype_subsets/fClaHyb_Mac.lifton.protein_coding.gff3",
    gene_cache="D:/_WL_GFC_SD_closure_2026-11-29_data/L22_cache",
    legacy_clusters=REP + "S9_final_all_families.tsv",
    legacy_flanks=REP + "flank_synteny_final_arrays_all_families.tsv",
    cluster_pairs="F:/data/manuscript_ready/_worklines_2026-11-26/W32_GENESPACE_all_clusters/RESULTS/W32_cluster_pairs_all_2026-11-27.tsv",
    clusters="F:/data/manuscript_ready/_worklines_2026-11-26/W32_GENESPACE_all_clusters/RESULTS/W32_clusters_all_2026-11-27.tsv",
    results=os.path.join(LANE, "RESULTS"),
    bulk="D:/_WL_GFC_SD_closure_2026-11-29_data/L22_FC10_outputs_2026-11-30",      # gallery pages, source data and audit files (F: is nearly full)
    bulk_2026_12="D:/_WL_GFC_SD_closure_2026-11-29_data/L22_FC10_2026-12-01",       # renders of the 1 Dec round (manuscript mode, Fig. 3C drafts)
    of_record=False,                        # True only with --of-record: the named assignment run is the run of record (labels H at the Gar-Mac ancestor)
    fasta_Gar="D:/fClaHyb_v1.0.2_2026-11-29/fClaHyb_v1.0.2_Gar_LG.fa", fasta_Mac="D:/fClaHyb_v1.0.2_2026-11-29/fClaHyb_v1.0.2_Mac_LG.fa",   # assembly gaps (runs of N)
    trim16_facet_table=os.path.join(WL, "L21_FC09_cluster_architecture", "RESULTS", "TRIM16_locus", "TRIM16_locus_facet_table_per_gene_2026-11-30.tsv"),
    trim16_record_table=os.path.join(WL, "L21_FC09_cluster_architecture", "RESULTS", "TRIM16_locus", "TRIM16_locus_architecture_record_2026-11-30.tsv"),
)


STATUS_SHORT = {"residual_clade": "residual clade", "residual_singleton": "single copy at this level", "unresolved_by_root": "group depends on the root",
                "level_not_assessable": "level not assessable", "unresolved": "not grouped", "not_tree_eligible": "not in a tree (not eligible)", "not_in_a_tree": "not in a tree",
                "assignment_pending": "analysis not completed", "excluded_interval": "masked interval", "assigned_residual": "residual group",
                "state_not_in_vocabulary": "state not in vocabulary", "not_in_catalogue": "not a catalogue copy", "excluded_from_assignment": "excluded from the assignment", "nested_record": "nested record"}
LINKS_SHORT = {"one_to_one_supported": "one-to-one pair, supported", "one_to_one_not_supported": "one-to-one pair, not supported",
               "gene_based_pair": "family copies, gene-based pair", "ambiguous_many": "family copies, ambiguous partners"}


def paths(fam, overrides=None, paths_file=None):
    p = dict(DEFAULTS)
    tag = REGISTRY[fam]["outputs"]["tag"] if fam in REGISTRY else LEGACY_TAG          # 0.3.1: L08 folders of the family (TRIM / CTL: the tag is LEGACY_TAG, nothing changes)
    for k in FAMILY_FOLDER_KEYS:
        p[k] = p[k].replace(LEGACY_TAG, tag)
    if paths_file:
        p.update(json.load(open(paths_file, encoding="utf-8")))
    p.update(overrides or {})
    p = {k: (v.format(fam=fam) if isinstance(v, str) else v) for k, v in p.items()}
    p["family"] = fam
    return p


def md5(path, n=8):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()[:n]


def version_of(path):
    """file name ~ first 8 characters of the md5: the 'source version' written into every table"""
    return f"{os.path.basename(path)}~{md5(path)}" if path and os.path.exists(path) else ""

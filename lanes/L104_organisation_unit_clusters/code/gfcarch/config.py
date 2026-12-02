"""gfcarch configuration (order F-C09, spec 11 v1.0). EVERY number below is a PROPOSAL awaiting the author, or a value
inherited from a named earlier method. Nothing here is approved. A run writes the values it used to its manifest.

The cluster calls are an INPUT: `cluster_table` names one file, its version label and its rule label. Changing the calls
(for example to the rank-first calls of order F-C04) means changing this block in a JSON config, never the code.
"""
import copy
import json

VERSION = "gfcarch 0.1.0 (2026-11-30)"

DEFAULTS = {
    # ---------------------------------------------------------------- inputs
    "cluster_table": {
        "path": None,                     # TSV; '#' comment lines allowed
        "version_label": None,            # free text written on every output
        "rule_label": None,               # e.g. "cluster rule: gap 500 kb, baseline, superseded by spec 13"
        "layout": "wide",                 # wide = one row per cluster with a member list; long = one row per (cluster, member)
        "coordinate_base": 1,             # 1 = 1-based inclusive start; 0 = 0-based half-open
        "member_separator": ";",
        # standard column -> column name in the file
        "column_map": {"cluster_id": "cluster_id", "family_id": "family_id", "family_name": "family_name", "hap": "hap",
                       "chrom": "chrom", "start": "start", "end": "end", "members": "members"},
        "min_members": 3,                 # rows with fewer listed members are not read (the count is logged)
        "row_filters": {},                # column -> value: keep these rows (a file that holds several rules)
    },
    "genes": {},                          # hap -> {"gff": [protein-coding gff3(.gz)], "pseudogene_gff": [...], "protein_fasta": path}
    "gaps_bed": {},                       # hap -> BED of N runs (0-based)
    "excluded_bed": None,                 # BED of assembly intervals excluded / masked (flag only; rows are never deleted)
    "correspondence_table": None,         # {"path":, "column_map": {...}} homologous cluster pairs from independent anchors
    "external": {},                       # name -> {"path":, ...} overlays read AFTER discovery (never features)
    "cache_dir": None,                    # checkpoints of this run (module nulls, run state, full distance matrix; D: drive)
    "similarity_cache_dir": None,         # pair-similarity store shared by runs on different cluster rules (default: cache_dir/similarity)
    # ---------------------------------------------------------------- L1 sequence classes
    # local protein alignment (Smith-Waterman, BLOSUM62, gap open 11 / extend 1 = BLAST protein defaults; inherited convention)
    "align": {"matrix": "blosum62", "gap_open": 11, "gap_extend": 1},
    # identity = matches / alignment columns; coverage = alignment columns / LONGER protein (capped at 1)
    # PROPOSAL: the identity grid. 0.70 is in it as the historical candidate only; no value of the grid is the default.
    "class_identity_grid": [0.5, 0.6, 0.7, 0.8, 0.9],
    "class_min_coverage": 0.5,            # PROPOSAL
    "class_coverage_alt": 0.8,            # PROPOSAL: coverage sensitivity, run at class_display_identity
    # complete linkage: every pair inside a class passes the cut-off, so a chain a~b~c with a, c incompatible is never one class
    "class_linkage": "complete",
    "class_display_identity": 0.7,        # used ONLY to colour diagrams and to print one example path (historical candidate)
    # ---------------------------------------------------------------- L2 modules / periodicity
    "module": {"MA": 2, "MI": -2, "GP": -1,       # token alignment scores: inherited from SatChain module_order.py (prototype values)
               "min_tokens": 6,                   # inherited proposal (module_order MIN_TOKENS): fewer collapsed tokens = NOT TESTED
               "min_pairs": 3,                    # inherited proposal: aligned same-label token pairs of a block
               "min_labels": 2,                   # PROPOSAL (module_order uses 3 for satellite interruptions; an AB gene unit has 2)
               "n_shuffle": 199,                  # order-null draws; P floor 0.005
               "h_stop": 10,                      # early stop of the null at this many draws >= observed (P then >= 0.05 region)
               "alpha": 0.01,                     # inherited proposal (module_order ALPHA)
               "max_modules": 3,                  # blocks searched per path (mask and repeat)
               "max_lag": 20},
    "run_test": {"n_shuffle": 199, "alpha": 0.01, "min_members": 6},     # single-gene repetition (self-transition) vs order null
    "orientation_test": {"n_shuffle": 199, "alpha": 0.01, "min_members": 6},
    "spacing_test": {"n_draws": 199, "alpha": 0.01, "min_members": 6, "regular_tolerance": 0.25},   # 0.25 inherited from W37
    # ---------------------------------------------------------------- L3 fingerprint
    "shape_min_members": 5,               # OPEN author decision D01 / AD043 (3 or 5): both are run; this is only the first listed
    "shape_min_members_alt": [3],
    "feature_min_defined": 0.95,          # PROPOSAL: a feature enters the common subset if defined in >= this share of eligible loci
    "redundancy_max_abs_rho": 0.90,       # PROPOSAL: within a feature group, the later of two features above this |Spearman| is dropped
    "scale_clip": 5.0,                    # PROPOSAL: robust z clipped to +- this
    # a feature whose IQR and MAD are 0 (at least half of the loci share one value) has no robust scale.
    # "drop" (PROPOSAL, primary since the first run of 2026-11-30): it is not a model axis; it is reported as a rare pattern.
    # "sd": scaled by its standard deviation (the first run: one such feature then carried a whole feature group and
    # defined a two-group cut by itself). The other rule is always run as a sensitivity row.
    "zero_iqr_rule": "drop",
    # ---------------------------------------------------------------- clustering (a small predeclared set, not a search)
    "ward_k": [2, 3, 4, 5, 6, 7, 8],
    "hdbscan_min_cluster_size": [10, 20],
    "continuum_null_draws": 199,          # unimodal reference (Gaussian with the observed covariance); P floor 0.005
    "types_rule": {"alpha": 0.05, "min_subsample_ari": 0.80},   # PROPOSAL: both must hold at one k, else "continuum only"
    "stability": {"n_subsample": 100, "subsample_fraction": 0.8, "n_bootstrap": 100, "size_strata": 3},
    "seed": 20261130,
    # ---------------------------------------------------------------- controls
    "controls": {"reps": 30, "sizes": [4, 6, 10], "damage_levels": [0.01, 0.02, 0.05, 0.10, 0.20],
                 "pos_min": 0.80, "neg_max": 0.05},
    "homolog": {"n_perm": 499, "max_alternates": 1000},
}

PROPOSAL_NOTE = "all numeric settings are proposals or inherited values; none is approved by the author"


def make(overrides=None):
    cfg = copy.deepcopy(DEFAULTS)

    def merge(a, b, path=""):
        for k, v in b.items():
            if k not in a and path not in ("genes", "gaps_bed", "external", "cluster_table.column_map", "cluster_table.row_filters", "correspondence_table",
                                           "correspondence_table.column_map") and not path.startswith("external"):
                raise KeyError(f"unknown setting: {path + '.' if path else ''}{k}")
            if isinstance(v, dict) and isinstance(a.get(k), dict):
                merge(a[k], v, f"{path + '.' if path else ''}{k}")
            else:
                a[k] = v
    merge(cfg, overrides or {})
    return cfg


def load(path):
    with open(path, encoding="utf-8") as fh:
        return make(json.load(fh))

"""gfcrank: rank-first discovery of gene-family clusters and tandem arrays (closure v4.5 order F-C04, lane WL12 / L19, 2026-11-30).

    from gfcrank import build_rank_table, RankIndex, call_clusters, consecutive_gaps, rank_locus_caller, crosswalk, pos_recovery

Spec: 13_D01_D02_X002_RANK_BASED_DISCOVERY_UPGRADE_v1.0.md. No primary threshold is chosen in this code (AD042 / AD043 open).
"""
from .settings import DEFAULTS, make as make_settings
from .ranks import build_rank_table, RankIndex, overlapping_intervals, sort_key
from .caller import (position_members, consecutive_gaps, runs, describe_run, call_clusters, legacy_gap_clusters,
                     rank_locus_caller, cluster_id)
from .compare import crosswalk, pos_recovery
from .plug import rank_index_from_graph, rank_view_caller, RANKED_COPY_CLASSES
from . import null

__version__ = "0.1.0"

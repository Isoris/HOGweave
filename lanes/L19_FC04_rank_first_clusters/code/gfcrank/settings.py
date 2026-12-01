"""gfcrank settings (F-C04, 2026-11-30). One place for every number.

origin tags:
  spec13:<section>   value or definition written in 13_D01_D02_X002_RANK_BASED_DISCOVERY_UPGRADE_v1.0.md
  inherited:<card>   value of an existing method card, kept as a comparison lane
  proposal           new here, NOT approved by the author
Nothing below selects the primary rule: AD042 (rank-gap rule) and AD043 (headline minimum size) are open author decisions.
"""
import copy

DEFAULTS = {
    # delta_r = rank difference between consecutive members of one group; intervening ranked genes = delta_r - 1.
    # spec13:3 "strict adjacency, one-spacer, broader rank gaps (e.g. 0-20 intervening genes)" -> delta_r 1..21.
    # 50 = GENESPACE 1.3.1 arrayJump (synBuff 100 / 2) as recorded in the W32 report: comparison value only.
    "delta_r_grid": list(range(1, 22)) + [50],
    # sizes compared: 2 = broad catalogue (spec13:3), 3 = caption / catalogue, 5 = manuscript sentence (AD043).
    "min_size_grid": [2, 3, 5],
    # tandem descriptors, spec13:4 (definitions given by the spec; they describe arrays, they do not define clusters).
    "strict_delta_r": 1,
    "onespacer_delta_r": 2,
    # a rank-adjacent pair whose bp gap lies at or above this quantile of the chromosome-wide background of bp gaps
    # between ranked genes at the same rank difference (same haplotype) is flagged "bp_gap_outlier".  proposal
    "bp_gap_outlier_quantile": 0.99,
    # legacy comparison lanes (never the primary rule)
    "legacy_M047": {"max_gap_bp": 500000, "max_intervening": None, "min_members": 3},     # inherited:M047
    "legacy_M048": {"max_gap_bp": 250000, "max_intervening": 0, "min_members": 4},        # inherited:M048 (immune rule)
    "legacy_W32_array": {"delta_r_max": 2, "min_members": 3},                             # inherited:W32 / card D02
    # random-label null (NEG- control): gene positions shuffled within chromosome, labels stay on the genes.  proposal
    "null_replicates": 200,
    "null_seed": 20261130,
}


def make(overrides=None):
    s = copy.deepcopy(DEFAULTS)
    for k, v in (overrides or {}).items():
        if k not in s:
            raise KeyError(f"unknown setting: {k}")
        s[k] = v
    return s

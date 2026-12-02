"""gfcarch 0.2.0 ADDITIONS (brief L39 BRIEF_L21_additions_FABLE_2026-12-01.md, A1-A10 + coordinator points of 1 Dec).

A layer that runs AFTER a finished gfcarch run and reads its tables. Nothing of gfcarch 0.1.0 is changed: no feature, rule or
output column of the four runs of 30 Nov is touched (the regression test hashes the run tables before and after). The new
features are NOT predeclared shape-model features (`predeclared_in_shape_model = False` in the additions dictionary): they were
added after the continuum result was seen, so they enter the model only in a labelled sensitivity fit.

This file holds the pure functions (one cluster in, numbers out; no file access). `additions_run.py` does the reading and writing.
EVERY number in ADD is a PROPOSAL (coordinator decisions of 1 Dec are named), none is approved by the author.

Definitions used everywhere here
  step            the interval between two consecutive member genes of a cluster (member k -> member k + 1, coordinate order)
  step distance   max(0, start of member k + 1 - end of member k) in bp (the definition of features.py `intermember_dist_median`)
  spacer          the sequence of one step (end of member k to start of member k + 1), whatever lies in it
All statistics are unchanged by whole-locus reversal; Monte-Carlo P values use other draws after reversal (not bit-identical)."""
import bisect
import math
from collections import Counter

import numpy as np

from . import modules as M
from .paths import members

VERSION = "gfcarch 0.2.1 additions (2026-12-01, fix round after the verifier)"

ADD = {
    # ---- A2 subarrays / change points
    "segments": {"min_segment_members": 3,      # PROPOSAL (brief): a subarray has >= 3 genes
                 "min_members": 6,              # = 2 x min segment: below this NOT TESTED
                 "n_draws": 199, "alpha": 0.01, "h_stop": 10,
                 "min_gap_ratio": 5.0,          # PROPOSAL: boundary distance >= 5 x the larger of the two within-side medians (as the L39 proxy)
                 "max_depth": 3},               # recursion depth (at most 8 subarrays); every deeper cut is one more test, counted
    # ---- A3 density gradient
    "trend": {"min_steps": 6, "n_draws": 199, "alpha": 0.01, "h_stop": 10},
    # ---- A4 spacer homology
    "spacer": {"k_primary": 20, "k_second": 13,          # exact canonical k-mers (both strands); 20 as tools\aerolysin_step_check.py
               "max_spacer_bp": 50000, "min_spacer_bp": 200, "min_kmers": 50,
               "max_gene_body_bp": 50000,
               "parasail_max_bp": 10000, "parasail_scope": "adjacent",   # alignment identity only for neighbouring spacers (cost)
               "parasail_min_c13": 0.05,                 # PROPOSAL: neighbours sharing < 5 % of their 13-mers are not aligned (cover written as 0)
               "nt_match": 2, "nt_mismatch": -3, "nt_gap_open": 5, "nt_gap_extend": 2,   # PROPOSAL (blastn-like)
               "shared_threshold": 0.5,                  # PROPOSAL: 'shared' element pair = containment >= 0.5 at k = 20
               "neg_random_pairs": 2000},                # NEG- reference: spacer pairs of clusters on different chromosomes
    # ---- A5 TE interruptions
    "te": {"min_hit_bp": 100, "min_te_bp_in_step": 500},  # PROPOSAL: hits shorter than 100 bp ignored; a step 'holds a TE' from 500 bp
    # ---- A9 intra-cluster SD blocks
    "sd": {"min_member_overlap": 0.5},                    # PROPOSAL: a member is 'in a block' when >= half of the gene lies in a copy
    # ---- A6 / A7
    "family_test": {"n_perm": 499},
    "damage_real": {"levels": [0.01, 0.05, 0.10, 0.20], "draws": 30, "one_member_level": True},
    "seed": 20261201,
}

# name, group, unit, denominator, defined when, description   (predeclared_in_shape_model is False for every row)
ADD_FEATURES = [
    ("n_other_catalogue_families", "composition", "count", "-", "always", "A1: number of OTHER catalogue families among the non-member protein-coding genes inside the span"),
    ("other_family_gene_share", "composition", "fraction", "non-member protein-coding genes inside the span", ">= 1 intervening gene", "A1: share of the intervening genes that belong to another catalogue family"),
    ("steps_with_other_family_fraction", "composition", "fraction", "steps", "n >= 2", "A1: share of the steps that hold at least one gene of another catalogue family"),
    ("members_with_second_family_label", "composition", "count", "-", "always", "A1: member genes that also carry another catalogue family label"),
    ("n_subarrays", "partition", "count", "-", "n >= 6", "A2: subarrays after the spacing change-point test (1 = tested, not cut)"),
    ("largest_subarray_share", "partition", "fraction", "members", "n >= 6", "A2: members of the largest subarray / members"),
    ("spacing_cp_contrast", "partition", "log10 ratio", "-", "n >= 6", "A2: best boundary: log10(boundary distance + 1) minus the larger of the two within-side medians of log10(distance + 1)"),
    ("spacing_cp_p", "partition", "P", "-", "n >= 6", "A2: Monte-Carlo P of the contrast against random gene positions in the same span"),
    ("n_class_segments", "partition", "count", "-", "n >= 6 and >= 2 classes at >= 1 cut-off", "A2: segments of the class path after the composition change-point test, median over the identity grid"),
    ("class_cp_supported_cutoffs", "partition", "count", "-", "n >= 6", "A2: identity cut-offs of the grid at which a class change point is supported"),
    ("spacing_trend_abs_rho", "spacing_trend", "|Spearman rho|", "steps", ">= 6 steps", "A3: |rank correlation| of the step distance with the step order (density gradient; sign in spacing_trend_rho_chrom_order)"),
    ("spacing_trend_p", "spacing_trend", "P", "-", ">= 6 steps", "A3: Monte-Carlo P of |rho| against random gene positions in the same span"),
    ("identity_bp_distance_rho", "path_organisation", "Spearman rho", "member pairs with a protein", "n >= 4 with protein", "A10: rank correlation between the bp distance of two members (midpoints) and their protein similarity"),
    ("spacer_sim_median", "spacer_homology", "fraction", "usable spacer pairs", ">= 2 usable spacers", "A4: median k = 20 containment (shared canonical 20-mers / 20-mers of the smaller spacer) over spacer pairs"),
    ("spacer_sim_k13_median", "spacer_homology", "fraction", "usable spacer pairs", ">= 2 usable spacers", "A4: the same at k = 13 (tolerates more divergence; higher chance level)"),
    ("spacer_sim_te_excluded_median", "spacer_homology", "fraction", "usable spacer pairs after TE bases are set to N", ">= 2 usable spacers and a TE annotation", "A4 x A5: k = 20 containment with annotated TE bases removed (shared TE copies do not count)"),
    ("spacer_adjacent_minus_nonadjacent", "spacer_homology", "difference of fractions", "-", ">= 3 usable spacers", "A4: median containment of neighbouring spacers minus non-neighbouring spacers"),
    ("gene_body_sim_median", "spacer_homology", "fraction", "usable member gene-body pairs", ">= 2 usable gene bodies", "A4: median k = 20 containment between member gene bodies (genomic sequence, introns included)"),
    ("spacer_minus_gene_sim", "spacer_homology", "difference", "spacer pairs with flanking proteins", ">= 1 pair", "A4 (brief): median over spacer pairs of [spacer containment - mean protein similarity of the two flanking member pairs]; MIXED SCALES (k-mer containment vs protein identity)"),
    ("spacer_minus_genebody_kmer_sim", "spacer_homology", "difference", "spacer pairs with flanking gene bodies", ">= 1 pair", "A4: the same on ONE scale: spacer containment - mean gene-body containment of the flanking member pairs"),
    ("unit_pairs_spacer_shared_given_gene_shared", "spacer_homology", "fraction", "step pairs whose upstream gene bodies are shared", ">= 1 such pair", "nested / unit homology: among step pairs whose gene bodies share >= 0.5 of their 20-mers, the share whose following spacers also do"),
    ("spacer_adjacent_identity_median", "spacer_homology", "fraction", "aligned neighbouring spacer pairs <= 10 kb", ">= 1 aligned pair", "A4: local nucleotide alignment identity (matches / alignment columns) of the neighbouring spacers that were aligned (>= 5 % shared 13-mers)"),
    ("spacer_adjacent_aligned_cover_median", "spacer_homology", "fraction", "neighbouring spacer pairs <= 10 kb", ">= 1 pair", "A4: alignment columns / length of the shorter spacer, all neighbouring pairs <= 10 kb (a pair not aligned counts as 0)"),
    ("te_bp_share_of_spacers", "te", "fraction", "spacer bp (assembly gaps excluded)", "n >= 2 and a TE annotation", "A5: TE-annotated bp inside the steps / spacer bp"),
    ("steps_with_te_fraction", "te", "fraction", "steps", "n >= 2 and a TE annotation", "A5: share of the steps with >= 500 bp of TE annotation"),
    ("te_bp_share_of_member_bodies", "te", "fraction", "member gene bp", "a TE annotation", "A5: TE-annotated bp overlapping member genes (not an interruption; flagged)"),
    ("te_share_spacers_over_chrom", "te", "ratio", "TE bp share of the chromosome", "a TE annotation", "A5: te_bp_share_of_spacers divided by the chromosome-wide TE share (control reference)"),
    ("n_intra_cluster_sd_pairs", "nested", "count", "-", "an SD pair table", "A9: SD pairs with both copies inside the cluster span"),
    ("n_intra_cluster_blocks", "nested", "count", "-", "an SD pair table", "A9: merged intervals of those copies (blocks)"),
    ("n_intra_cluster_blocks_ge2_members", "nested", "count", "-", "an SD pair table", "A9: blocks that hold two or more member genes"),
    ("members_in_intra_cluster_sd_blocks", "nested", "count", "-", "an SD pair table", "A9: members with >= half of the gene inside a block"),
    ("members_in_intra_cluster_sd_blocks_share", "nested", "fraction", "members", "an SD pair table", "A9: the same / members"),
    ("members_with_L08_state", "integrity", "count", "-", "family covered by the L08 per-copy table", "integrity: members found in the L08 per-copy table (TRIM / C-type lectin candidate repertoires only)"),
    ("members_tree_eligible_share", "integrity", "fraction", "members with an L08 state", ">= 1 member with a state", "integrity: share with no exclusion reason (tree-eligible model)"),
    ("members_fragment_share", "integrity", "fraction", "members with an L08 state", ">= 1 member with a state", "integrity: share with reason 'fragment' (length < 0.5 x family median)"),
    ("members_other_reason_share", "integrity", "fraction", "members with an L08 state", ">= 1 member with a state", "integrity: share with another reason (length outlier, no family domain, internal stop, no protein in the panel ...)"),
]
ADD_F_NAMES = [f[0] for f in ADD_FEATURES]
ADD_F_GROUP = {f[0]: f[1] for f in ADD_FEATURES}

# ------------------------------------------------------------------------------------------------ pattern flags
# ONE block for BOTH lists of the advisor chat (set 2 = AUTHOR_INPUT section M; set 1 = first answer). Flags are DESCRIPTIVE,
# not mutually exclusive, never classes (coordinator decision of 1 Dec; L21: continuum). A flag = every condition true; a
# condition on an undefined value makes the flag 'not evaluable' (empty), never False.
# condition = (column, operator, value); operators: >=  <=  <  >  is_true
FLAG_RULES = [
    ("P1_homogeneous_tandem", "set 2", "one sequence subgroup, same orientation",
     [("raw__class_dominance", ">=", 0.8), ("raw__cooriented_fraction", ">=", 0.9), ("raw__uninterrupted_step_fraction", ">=", 0.8)], "L39 rule"),
    ("P2_multi_variant_tandem", "set 2", "different paralogous subgroups in one array",
     [("raw__class_dominance", "<", 0.8), ("n_classes_ge2_copies_display", ">=", 2), ("raw__uninterrupted_step_fraction", ">=", 0.8)], "L39 rule"),
    ("P3_composite_periodic", "set 2", "recurrent ordered blocks of several copies / subgroups",
     [("module_called_any_cutoff", "is_true", None)], "L39 rule; real-data block calls are not above the false-call expectation (L21 receipt 6.2)"),
    ("P4_mixed_orientation", "set 2", "members or blocks in opposing orientations",
     [("raw__cooriented_fraction", "<", 0.8)], "L39 rule"),
    ("P4s_strand_blocks_supported", "set 2 (strict variant)", "strand blocks beyond the strand-permutation null",
     [("orient_supported_display", "is_true", None)], "L39 strict variant"),
    ("P5_interrupted", "set 2", "unrelated genes interrupt the array",
     [("raw__intervening_unit_fraction", ">=", 0.25)], "L39 rule (genes only)"),
    ("P5u_interrupted_by_unrelated_genes", "set 2 (new variant)", "interrupted, and at most half of the intervening genes belong to another catalogue family",
     [("raw__intervening_unit_fraction", ">=", 0.25), ("other_family_unit_gene_share", "<=", 0.5)], "A1 / U03: other family UNIT only (own label, same unit and broad domain labels are not 'another family')"),
    ("P6_internally_partitioned", "set 2", "subarrays separated by large intervals",
     [("subarrays_called", "is_true", None)], "U01 rule: q <= 0.05 under BOTH nulls (random positions; own steps reshuffled; 999 draws; BH over clusters), ratio >= 5, >= 3 members each side, no other gene in the boundary step"),
    ("P6x_partitioned_L39_proxy", "set 2 (L39 proxy)", "largest step >= 5 x median and >= 50 kb, >= 2 members each side",
     [("largest_gap_proxy_L39", "is_true", None)], "L39 proxy rule, kept for comparison"),
    ("S1_regular", "set 1", "uniform spacing",
     [("spacing_regular_display", "is_true", None)], "L39 rule: L21 spacing statement"),
    ("S2_compartmentalized", "set 1", "dense subclusters separated by larger intervals",
     [("subarrays_called", "is_true", None)], "= P6 (U01 rule)"),
    ("S3_density_gradient", "set 1", "progressive change of spacing",
     [("spacing_trend_supported_testable", "is_true", None)], "A3 / U02: |rho| beyond random positions; evaluable only at a cluster size where the planted-gradient power at the observed spacing variability reaches 0.8"),
    ("S3x_gradient_L39_proxy", "set 1 (L39 proxy)", "|rho| >= 0.5, >= 6 steps, no null",
     [("spacing_trend_abs_rho", ">=", 0.5)], "L39 proxy rule, kept for comparison"),
    ("S4_sequence_partitioned", "set 1", "spatial segregation of paralogous subgroups",
     [("raw__identity_rank_distance_rho", "<=", -0.3)], "L39 rule"),
    ("S4c_class_change_point", "set 1 (new variant)", "the class path has a supported composition change point at >= 3 of 5 cut-offs",
     [("class_cp_supported_cutoffs", ">=", 3)], "A2 class segmentation"),
    ("S5_recurrent_composite_blocks", "set 1", "repeated associations of different subgroups",
     [("module_called_any_cutoff", "is_true", None)], "= P3"),
    ("S6_nested", "set 1", "repeated genes inside larger homologous DNA blocks",
     [("members_in_separate_copy_sd_blocks_share", ">=", 0.5)], "A9 / U05: SD pairs with SEPARATE copies only; a self-offset pair (array aligned against itself) is a tandem unit, not nesting"),
    ("S6x_nested_L39_proxy", "set 1 (L39 proxy)", ">= 50 % of members inside any SD copy",
     [("members_overlapping_sd_fraction", ">=", 0.5)], "L39 proxy rule, kept for comparison"),
    ("X1_multi_family_composite", "extra (dimension 'composition')", "other catalogue families between the copies",
     [("steps_with_other_family_unit_fraction", ">=", 0.25)], "A1 / U03: genes of another family UNIT only"),
    ("X2_spacers_share_20mers", "extra (dimension 'homology')", "spacers share exact 20-mers",
     [("spacer_sim_median", ">=", 0.5)], "A4: containment (smaller set); Jaccard and the low-complexity-removed value beside it; renamed from X2_spacer_homology"),
    ("X3_one_long_step", "extra (property of the joining rule)", "one intergenic step much longer than its neighbours",
     [("one_long_step", "is_true", None)], "U01: reported with its length and the genes inside; NOT a subarray call"),
]
FLAG_NAMES = [r[0] for r in FLAG_RULES]


def nan(x):
    return x is None or (isinstance(x, float) and math.isnan(x))


def evaluate_flags(row, rules=None):
    """row: {column: value}. -> {flag: True / False / None (not evaluable)}"""
    out = {}
    for name, _, _, conds, _ in (rules or FLAG_RULES):
        res = True
        for col, op, val in conds:
            x = row.get(col)
            if x is None or (isinstance(x, str) and x == "") or (isinstance(x, float) and math.isnan(x)):
                res = None
                break
            if op == "is_true":
                ok = (x is True) or (isinstance(x, (np.bool_,)) and bool(x)) or (isinstance(x, str) and x == "True")
            else:
                x = float(x)
                ok = x >= val if op == ">=" else x <= val if op == "<=" else x < val if op == "<" else x > val
            if not ok:
                res = False
                break
        out[name] = res
    return out


# ------------------------------------------------------------------------------------------------ small helpers
def step_distances(mem):
    return [max(0, b["start0"] - a["end"]) for a, b in zip(mem, mem[1:])]


def _median(v):
    return float(np.median(v)) if len(v) else float("nan")


def _rank(v):
    from scipy.stats import rankdata
    return rankdata(v)


def spearman(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    if len(x) < 3 or np.ptp(x) == 0 or np.ptp(y) == 0:
        return 0.0
    return float(np.corrcoef(_rank(x), _rank(y))[0, 1])


def random_gaps(total, m, rng):
    """m gap lengths of genes placed at random, non-overlapping, in the same span with the same end genes: the free bp
    (sum of the observed step distances) are split at m - 1 uniform points"""
    cuts = sorted(rng.random() for _ in range(m - 1))
    pts = [0.0] + cuts + [1.0]
    return [total * (b - a) for a, b in zip(pts, pts[1:])]


# ------------------------------------------------------------------------------------------------ A1
def multi_family(units):
    mem = members(units)
    n = len(mem)
    oth, _, _ = M.between_counts(units)
    idx = [i for i, u in enumerate(units) if u["is_core"]]
    fams = Counter()
    n_oth = n_fam = 0
    steps_fam = 0
    for a, b in zip(idx, idx[1:]):
        hit = False
        for u in units[a + 1:b]:
            if u["unit_kind"] != "other_gene":
                continue
            n_oth += 1
            f = [x for x in str(u.get("other_family_id") or "").split(";") if x and x != "nan"]
            if f:
                n_fam += 1
                hit = True
                fams.update(f)
        steps_fam += hit
    v = dict(n_other_catalogue_families=len(fams),
             other_family_gene_share=(n_fam / n_oth) if n_oth else float("nan"),
             steps_with_other_family_fraction=(steps_fam / (n - 1)) if n >= 2 else float("nan"),
             members_with_second_family_label=sum(1 for u in mem if any(x and x != "nan" for x in str(u.get("other_family_id") or "").split(";"))),
             n_intervening_genes_between_members=n_oth, n_intervening_genes_other_family=n_fam,
             other_families=";".join(f"{k}:{c}" for k, c in sorted(fams.items(), key=lambda kv: (-kv[1], kv[0]))))
    return v


# ------------------------------------------------------------------------------------------------ A3
def spacing_trend(units, rng, cfg=None):
    c = (cfg or ADD)["trend"]
    d = step_distances(members(units))
    out = dict(spacing_trend_rho_chrom_order=float("nan"), spacing_trend_abs_rho=float("nan"), spacing_trend_p=float("nan"),
               spacing_trend_tested=False, spacing_trend_supported=None, spacing_trend_reason="")
    if len(d) < c["min_steps"]:
        out["spacing_trend_reason"] = f"{len(d)} steps < {c['min_steps']}: not tested"
        return out
    rho = spearman(range(len(d)), d)
    out["spacing_trend_rho_chrom_order"] = rho
    out["spacing_trend_abs_rho"] = abs(rho)
    tot = float(sum(d))
    if tot <= 0:
        out["spacing_trend_reason"] = "all step distances are 0: not tested"
        return out
    m = len(d)
    order = list(range(m))
    p, k, _ = M.perm_p(abs(rho), lambda: abs(spearman(order, random_gaps(tot, m, rng))), c["n_draws"], h_stop=c["h_stop"])
    out.update(spacing_trend_p=p, spacing_trend_tested=True, spacing_trend_supported=bool(p <= c["alpha"]), spacing_trend_draws=k)
    return out


# ------------------------------------------------------------------------------------------------ A2 spacing
def _running_medians(v):
    """med[i] = median of v[:i + 1] (sorted insertion; the lists are short)"""
    srt, out = [], []
    for x in v:
        bisect.insort(srt, x)
        m = len(srt)
        out.append(srt[m // 2] if m % 2 else 0.5 * (srt[m // 2 - 1] + srt[m // 2]))
    return out


def _best_boundary(x, lo, hi, ms):
    """members lo..hi (inclusive); steps lo..hi-1; a boundary step i leaves members lo..i and i+1..hi, each >= ms.
    contrast = x[i] - max(median of the steps inside the left side, median of the steps inside the right side)"""
    seg = [float(v) for v in x[lo:hi]]
    m = len(seg)
    if m < 2 * ms - 1:
        return None
    pre = _running_medians(seg)                 # pre[j] = median(seg[:j + 1])
    suf = _running_medians(seg[::-1])           # suf[j] = median of the last j + 1 steps
    best = None
    for j in range(ms - 1, m - ms + 1):         # boundary step j (relative): left steps seg[:j], right steps seg[j + 1:]
        cst = seg[j] - max(pre[j - 1], suf[m - j - 2])
        if best is None or cst > best[0] + 1e-12:
            best = (cst, lo + j)
    return best


def spacing_segments(units, rng, cfg=None):
    """recursive binary segmentation of the member order at large steps. -> dict(features..., segments=[(first, last)], boundaries=[...])"""
    c = (cfg or ADD)["segments"]
    mem = members(units)
    n = len(mem)
    out = dict(n_subarrays=float("nan"), largest_subarray_share=float("nan"), spacing_cp_contrast=float("nan"), spacing_cp_p=float("nan"),
               spacing_cp_tested=False, spacing_cp_reason="", spacing_cp_tests=0, segments=[(0, n - 1)] if n else [], boundaries=[])
    if n < c["min_members"]:
        out["spacing_cp_reason"] = f"{n} members < {c['min_members']}: not tested"
        return out
    d = step_distances(mem)
    x = np.log10(np.asarray(d, float) + 1.0)
    ms, thr = c["min_segment_members"], math.log10(c["min_gap_ratio"])
    segs, bounds, ntests = [], [], [0]
    top = {}

    def rec(lo, hi, depth):
        if hi - lo + 1 < 2 * ms or depth >= c["max_depth"]:
            segs.append((lo, hi))
            return
        bb = _best_boundary(x, lo, hi, ms)
        tot = float(sum(d[lo:hi]))
        if bb is None or tot <= 0:
            segs.append((lo, hi))
            return
        m = hi - lo

        def draw():
            g = [math.log10(v + 1.0) for v in random_gaps(tot, m, rng)]
            r = _best_boundary(g, 0, m, ms)
            return r[0] if r else -1e9
        p, k, _ = M.perm_p(bb[0], draw, c["n_draws"], h_stop=c["h_stop"])
        ntests[0] += 1
        called = bool(p <= c["alpha"] and bb[0] >= thr)
        if depth == 0:
            top.update(contrast=bb[0], p=p)
        if not called:
            segs.append((lo, hi))
            return
        bounds.append(dict(step=bb[1], gap_bp=int(d[bb[1]]), contrast=bb[0], p=p, depth=depth, draws=k))
        rec(lo, bb[1], depth + 1)
        rec(bb[1] + 1, hi, depth + 1)
    rec(0, n - 1, 0)
    segs.sort()
    out.update(spacing_cp_tested=True, spacing_cp_tests=ntests[0], segments=segs, boundaries=sorted(bounds, key=lambda b: b["step"]),
               n_subarrays=len(segs), largest_subarray_share=max(b - a + 1 for a, b in segs) / n,
               spacing_cp_contrast=top.get("contrast", float("nan")), spacing_cp_p=top.get("p", float("nan")))
    # the L39 proxy, for comparison (largest step >= 5 x median and >= 50 kb, >= 2 members each side; needs >= 4 members)
    return out


def largest_gap_proxy(units):
    mem = members(units)
    if len(mem) < 4:
        return False
    d = step_distances(mem)
    i = int(np.argmax(d))
    med = float(np.median(d))
    return bool(d[i] >= 50000 and d[i] >= 5 * max(med, 1.0) and i + 1 >= 2 and len(mem) - (i + 1) >= 2)


# ------------------------------------------------------------------------------------------------ A2 class path
_CLOGC = [0.0] + [c * math.log2(c) for c in range(1, 4096)]


def _clogc(c):
    return _CLOGC[c] if c < 4096 else c * math.log2(c)


def _jsd_best(lab, lo, hi, ms):
    """best split of lab[lo..hi] into left / right (each >= ms): Jensen-Shannon divergence (bits) of the class counts.
    Entropy of counts c with total m: log2(m) - sum(c log2 c) / m; the sums are updated one gene at a time."""
    n = hi - lo + 1
    tot = Counter(lab[lo:hi + 1])
    if len(tot) < 2:
        return None
    Ht = math.log2(n) - sum(_clogc(v) for v in tot.values()) / n
    left = {}
    right = dict(tot)
    sl, sr = 0.0, sum(_clogc(v) for v in tot.values())
    best = None
    for i in range(lo, hi):
        k = lab[i]
        c = left.get(k, 0)
        sl += _clogc(c + 1) - _clogc(c)
        left[k] = c + 1
        c = right[k]
        sr += _clogc(c - 1) - _clogc(c)
        right[k] = c - 1
        nl = i - lo + 1
        nr = n - nl
        if nl < ms or nr < ms:
            continue
        j = Ht - (nl / n) * (math.log2(nl) - sl / nl) - (nr / n) * (math.log2(nr) - sr / nr)
        if best is None or j > best[0] + 1e-12:
            best = (j, i)
    return best


def class_segments(lab, rng, cfg=None):
    """lab: class labels of the members in order. Composition change points against the order null (labels permuted)."""
    c = (cfg or ADD)["segments"]
    n = len(lab)
    out = dict(tested=False, reason="", segments=[(0, n - 1)] if n else [], boundaries=[], top_jsd=float("nan"), top_p=float("nan"), tests=0)
    if n < c["min_members"]:
        out["reason"] = f"{n} members < {c['min_members']}: not tested"
        return out
    if len(set(lab)) < 2:
        out["reason"] = "one class: not tested"
        return out
    ms = c["min_segment_members"]
    segs, bounds, nt, top = [], [], [0], {}

    def rec(lo, hi, depth):
        if hi - lo + 1 < 2 * ms or depth >= c["max_depth"]:
            segs.append((lo, hi))
            return
        bb = _jsd_best(lab, lo, hi, ms)
        if bb is None:
            segs.append((lo, hi))
            return
        sub = list(lab[lo:hi + 1])

        def draw():
            rng.shuffle(sub)
            r = _jsd_best(sub, 0, len(sub) - 1, ms)
            return r[0] if r else 0.0
        p, k, _ = M.perm_p(bb[0], draw, c["n_draws"], h_stop=c["h_stop"])
        nt[0] += 1
        if depth == 0:
            top.update(j=bb[0], p=p)
        if p > c["alpha"]:
            segs.append((lo, hi))
            return
        bounds.append(dict(after_member=bb[1], jsd=bb[0], p=p, depth=depth, draws=k))
        rec(lo, bb[1], depth + 1)
        rec(bb[1] + 1, hi, depth + 1)
    rec(0, n - 1, 0)
    out.update(tested=True, segments=sorted(segs), boundaries=sorted(bounds, key=lambda b: b["after_member"]), top_jsd=top.get("j", float("nan")),
               top_p=top.get("p", float("nan")), tests=nt[0])
    return out


# ------------------------------------------------------------------------------------------------ A10
def identity_bp_distance_rho(mem, sim):
    """as features.identity_rank_distance_rho with the bp distance between gene midpoints instead of the rank distance"""
    n = len(mem)
    if sim is None or n < 4:
        return float("nan"), "fewer than 4 members" if n < 4 else "no sequence similarity evidence"
    ids = [u["gene_id"] for u in mem]
    mid = [(u["start0"] + u["end"]) / 2 for u in mem]
    S = np.array([[sim(a, b) if a != b else np.nan for b in ids] for a in ids], dtype=float)
    iu = np.triu_indices(n, 1)
    allp = S[iu]
    dist = np.abs(np.array(mid)[iu[1]] - np.array(mid)[iu[0]])
    okp = ~np.isnan(allp)
    nprot = int((~np.isnan(S).all(axis=1)).sum())
    if nprot < 4 or okp.sum() < 6:
        return float("nan"), "fewer than 4 members with a protein"
    if np.ptp(allp[okp]) < 1e-12:
        return 0.0, ""
    return spearman(dist[okp], allp[okp]), ""


# ------------------------------------------------------------------------------------------------ interval helpers (A5, A9)
def merge_intervals(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]:
            if e > out[-1][1]:
                out[-1][1] = e
        elif e > s:
            out.append([s, e])
    return out


def covered_bp(merged, s, e):
    """bp of [s, e) covered by a merged (sorted, disjoint) interval list"""
    if e <= s or not merged:
        return 0
    starts = [m[0] for m in merged] if not isinstance(merged, _Merged) else merged.starts
    ivs = merged if not isinstance(merged, _Merged) else merged.iv
    i = bisect.bisect_right(starts, s) - 1
    if i < 0:
        i = 0
    tot = 0
    while i < len(ivs) and ivs[i][0] < e:
        a, b = max(s, ivs[i][0]), min(e, ivs[i][1])
        if b > a:
            tot += b - a
        i += 1
    return tot


class _Merged:
    """merged intervals with a start index (built once per cluster)"""

    def __init__(self, iv):
        self.iv = merge_intervals(iv)
        self.starts = [m[0] for m in self.iv]

    def __bool__(self):
        return bool(self.iv)

    def __len__(self):
        return len(self.iv)


# ------------------------------------------------------------------------------------------------ A5
def te_features(units, te_hits, chrom_te_share=None, cfg=None):
    """te_hits: [(start0, end, entry, divergence)] inside the cluster span (TEs are annotated, NEVER masked or removed).
    -> (features dict, te unit rows [dict]): unit kind 'te_insertion' with its context"""
    c = (cfg or ADD)["te"]
    mem = members(units)
    n = len(mem)
    hits = [h for h in te_hits if h[1] - h[0] >= c["min_hit_bp"]]
    mg = _Merged([(h[0], h[1]) for h in hits])
    gaps = _Merged([(u["start0"], u["end"]) for u in units if u["unit_kind"] == "assembly_gap"])
    out = dict(te_bp_share_of_spacers=float("nan"), steps_with_te_fraction=float("nan"), te_bp_share_of_member_bodies=float("nan"),
               te_share_spacers_over_chrom=float("nan"), n_te_hits_in_span=len(hits))
    steps = [(a["end"], b["start0"]) for a, b in zip(mem, mem[1:])]
    if n >= 2:
        sp_bp = sum(max(0, e - s) - covered_bp(gaps, s, e) for s, e in steps)
        te_bp = [covered_bp(mg, s, e) for s, e in steps]
        out["te_bp_share_of_spacers"] = (sum(te_bp) / sp_bp) if sp_bp > 0 else float("nan")
        out["steps_with_te_fraction"] = sum(1 for x in te_bp if x >= c["min_te_bp_in_step"]) / len(steps)
        if chrom_te_share and not nan(out["te_bp_share_of_spacers"]):
            out["te_share_spacers_over_chrom"] = out["te_bp_share_of_spacers"] / chrom_te_share
    mb = _Merged([(u["start0"], u["end"]) for u in mem])
    mbp = sum(e - s for s, e in mb.iv)
    out["te_bp_share_of_member_bodies"] = (sum(covered_bp(mg, s, e) for s, e in mb.iv) / mbp) if mbp else float("nan")
    rows = []
    others = [(u["start0"], u["end"], u["gene_id"]) for u in units if u["unit_kind"] in ("other_gene", "pseudogene_record")]
    for s, e, ent, dv in hits:
        ctx, where = "outside the member range", ""
        mh = [u for u in mem if u["start0"] < e and s < u["end"]]
        if mh:
            ctx, where = "overlaps a member gene (not an interruption)", mh[0]["gene_id"]
        else:
            oh = [g for a, b, g in others if a < e and s < b]
            for k, (a, b) in enumerate(steps):
                if a <= s and e <= b or (s < b and a < e):
                    ctx = "inside a step, overlaps another gene" if oh else "inside a step (intergenic)"
                    where = f"step {k + 1}"
                    break
        rows.append(dict(unit_kind="te_insertion", start0=int(s), end=int(e), length_bp=int(e - s), te_entry=ent, divergence_pct=dv,
                         context=ctx, where=where))
    return out, rows


# ------------------------------------------------------------------------------------------------ A9
def sd_blocks(units, pairs, cfg=None):
    """pairs: [(s1, e1, s2, e2, pair_id)] 0-based half-open, same chromosome as the cluster. Kept: both copies inside the span.
    -> (features, block rows)"""
    c = (cfg or ADD)["sd"]
    mem = members(units)
    if not units:
        return {}, []
    lo, hi = min(u["start0"] for u in units), max(u["end"] for u in units)
    inside = [p for p in pairs if lo <= p[0] and p[1] <= hi and lo <= p[2] and p[3] <= hi]
    copies = [(p[0], p[1]) for p in inside] + [(p[2], p[3]) for p in inside]
    blocks = merge_intervals(copies)
    mg = _Merged(copies)

    def in_block(u):
        return (u["end"] - u["start0"]) > 0 and covered_bp(mg, u["start0"], u["end"]) / (u["end"] - u["start0"]) >= c["min_member_overlap"]
    inb = [u for u in mem if in_block(u)]
    rows = []
    n2 = 0
    for k, (s, e) in enumerate(blocks, 1):
        g = [u["gene_id"] for u in inb if u["start0"] < e and s < u["end"]]
        n2 += len(g) >= 2
        rows.append(dict(block=k, start0=int(s), end=int(e), length_bp=int(e - s), n_members=len(g), members=";".join(g),
                         pairs=";".join(str(p[4]) for p in inside if (p[0] < e and s < p[1]) or (p[2] < e and s < p[3]))))
    both = 0
    for p in inside:
        a = any(u["start0"] < p[1] and p[0] < u["end"] for u in inb)
        b = any(u["start0"] < p[3] and p[2] < u["end"] for u in inb)
        both += a and b
    f = dict(n_intra_cluster_sd_pairs=len(inside), n_intra_cluster_blocks=len(blocks), n_intra_cluster_blocks_ge2_members=n2,
             members_in_intra_cluster_sd_blocks=len(inb),
             members_in_intra_cluster_sd_blocks_share=(len(inb) / len(mem)) if mem else float("nan"),
             intra_cluster_sd_pairs_member_in_both_copies=both)
    return f, rows


# ------------------------------------------------------------------------------------------------ integrity (L08 per-copy states)
def integrity_state(reasons):
    """L08 `reasons` text of one copy -> short state. Never read from the LiftOn transfer flag (L39: not an integrity call)."""
    r = "" if reasons is None or (isinstance(reasons, float) and math.isnan(reasons)) else str(reasons)
    if not r.strip():
        return "tree_eligible_model"
    if "fragment" in r:
        return "fragment"
    if "internal stop" in r:
        return "internal_stop"
    if "length outlier" in r:
        return "length_outlier"
    if "no family-defining domain" in r:
        return "no_family_domain"
    if "no protein sequence" in r:
        return "no_protein_in_panel"
    return "other_reason"


def integrity(units, state_of_gene):
    mem = members(units)
    st = [state_of_gene.get(u["gene_id"]) for u in mem]
    k = [s for s in st if s]
    out = dict(members_with_L08_state=len(k), members_tree_eligible_share=float("nan"), members_fragment_share=float("nan"),
               members_other_reason_share=float("nan"), L08_states="")
    if k:
        cnt = Counter(k)
        out.update(members_tree_eligible_share=cnt["tree_eligible_model"] / len(k), members_fragment_share=cnt["fragment"] / len(k),
                   members_other_reason_share=(len(k) - cnt["tree_eligible_model"] - cnt["fragment"]) / len(k),
                   L08_states=";".join(f"{a}:{b}" for a, b in sorted(cnt.items())))
    return out


# ------------------------------------------------------------------------------------------------ A4 k-mers
_CODE = np.full(256, 4, dtype=np.uint8)
for _i, _ch in enumerate("ACGT"):
    _CODE[ord(_ch)] = _i
    _CODE[ord(_ch.lower())] = _i


def encode(seq):
    return _CODE[np.frombuffer(seq.encode("ascii", "replace") if isinstance(seq, str) else seq, dtype=np.uint8)]


def canon_kmers(codes, k):
    """sorted unique canonical k-mers (min of the k-mer and its reverse complement, 2 bits per base) of a code array;
    windows holding a base other than A C G T are left out. k <= 31."""
    n = len(codes) - k + 1
    if n <= 0:
        return np.zeros(0, dtype=np.uint64)
    bad = codes > 3
    c = np.where(bad, 0, codes).astype(np.uint64)
    f = np.zeros(n, dtype=np.uint64)
    r = np.zeros(n, dtype=np.uint64)
    three = np.uint64(3)
    for j in range(k):
        w = c[j:j + n]
        f = (f << np.uint64(2)) | w
        r = r | ((three - w) << np.uint64(2 * j))
    km = np.minimum(f, r)
    if bad.any():
        cs = np.concatenate(([0], np.cumsum(bad)))
        km = km[(cs[k:k + n] - cs[:n]) == 0]
    return np.unique(km)


def containment(a, b):
    """shared k-mers / k-mers of the smaller set (symmetric)"""
    m = min(len(a), len(b))
    if m == 0:
        return float("nan")
    return float(len(np.intersect1d(a, b, assume_unique=True))) / m      # measured: faster here than searchsorted on uint64


def revcomp_seq(s):
    return s[::-1].translate(str.maketrans("ACGTacgt", "TGCAtgca"))


_NT = {}


def nt_align(a, b, cfg=None):
    """local nucleotide alignment of a against b and against the reverse complement of b; the higher score is kept.
    -> (identity = matches / alignment columns, cover = alignment columns / shorter sequence, strand)"""
    import parasail
    c = (cfg or ADD)["spacer"]
    key = (c["nt_match"], c["nt_mismatch"])
    if key not in _NT:
        _NT[key] = parasail.matrix_create("ACGT", c["nt_match"], c["nt_mismatch"])
    mat = _NT[key]
    a, b = a.upper(), b.upper()
    best = None
    for strand, bb in (("+", b), ("-", revcomp_seq(b))):
        r = parasail.sw_stats_striped_16(a, bb, c["nt_gap_open"], c["nt_gap_extend"], mat)
        if r.saturated:
            r = parasail.sw_stats_striped_32(a, bb, c["nt_gap_open"], c["nt_gap_extend"], mat)
        if best is None or r.score > best[0]:
            best = (r.score, r.matches, r.length, strand)
    if not best[2]:
        return 0.0, 0.0, best[3]
    return best[1] / best[2], min(1.0, best[2] / min(len(a), len(b))), best[3]


def spacer_matrix(elements, cfg=None, sim=None, body_by_step=None):
    """elements: [dict(idx, name, seq, [masked_seq])] spacers (idx = step number, 0-based) or gene bodies of ONE cluster, already
    filtered for length and N. -> pair rows [dict(i, j, c20, c13, c20_te_excluded, adjacent)]"""
    c = (cfg or ADD)["spacer"]
    ks = []
    for el in elements:
        cd = encode(el["seq"])
        k20, k13 = canon_kmers(cd, c["k_primary"]), canon_kmers(cd, c["k_second"])
        km = None
        if el.get("masked_seq") is not None:
            km = canon_kmers(encode(el["masked_seq"]), c["k_primary"])
        ks.append((k20, k13, km))
    rows = []
    for a in range(len(elements)):
        for b in range(a + 1, len(elements)):
            A, B = ks[a], ks[b]
            ok = len(A[0]) >= c["min_kmers"] and len(B[0]) >= c["min_kmers"]
            r = dict(i=elements[a]["idx"], j=elements[b]["idx"], name_i=elements[a]["name"], name_j=elements[b]["name"],
                     len_i=len(elements[a]["seq"]), len_j=len(elements[b]["seq"]),
                     c20=containment(A[0], B[0]) if ok else float("nan"), c13=containment(A[1], B[1]) if ok else float("nan"),
                     c20_te_excluded=float("nan"), adjacent=bool(elements[b]["idx"] - elements[a]["idx"] == 1))
            if A[2] is not None and B[2] is not None and len(A[2]) >= c["min_kmers"] and len(B[2]) >= c["min_kmers"]:
                r["c20_te_excluded"] = containment(A[2], B[2])
            rows.append(r)
    return rows


def spacer_features(sp_rows, gb_rows, mem, sim, cfg=None):
    """per-cluster features from the pair rows of the spacers (idx = step k: between member k and k + 1) and of the gene
    bodies (idx = member k)."""
    c = (cfg or ADD)["spacer"]
    f = {k: float("nan") for k in ("spacer_sim_median", "spacer_sim_k13_median", "spacer_sim_te_excluded_median", "spacer_adjacent_minus_nonadjacent",
                                   "gene_body_sim_median", "spacer_minus_gene_sim", "spacer_minus_genebody_kmer_sim",
                                   "unit_pairs_spacer_shared_given_gene_shared", "spacer_adjacent_identity_median", "spacer_adjacent_aligned_cover_median")}
    ok = [r for r in sp_rows if not nan(r["c20"])]
    f["n_spacer_pairs"] = len(ok)
    if ok:
        f["spacer_sim_median"] = _median([r["c20"] for r in ok])
        f["spacer_sim_k13_median"] = _median([r["c13"] for r in ok])
        te = [r["c20_te_excluded"] for r in ok if not nan(r["c20_te_excluded"])]
        if te:
            f["spacer_sim_te_excluded_median"] = _median(te)
        adj = [r["c20"] for r in ok if r["adjacent"]]
        non = [r["c20"] for r in ok if not r["adjacent"]]
        if adj and non:
            f["spacer_adjacent_minus_nonadjacent"] = _median(adj) - _median(non)
        ev = [r for r in ok if "nt_cover" in r]                   # neighbouring pairs <= 10 kb (not aligned = cover 0)
        ali = [r for r in ev if not nan(r.get("nt_identity", float("nan")))]
        f["n_adjacent_spacer_pairs_evaluated"], f["n_adjacent_spacer_pairs_aligned"] = len(ev), len(ali)
        if ali:
            f["spacer_adjacent_identity_median"] = _median([r["nt_identity"] for r in ali])
        if ev:
            f["spacer_adjacent_aligned_cover_median"] = _median([r["nt_cover"] for r in ev])
    gb = {(r["i"], r["j"]): r["c20"] for r in gb_rows if not nan(r["c20"])}
    if gb:
        f["gene_body_sim_median"] = _median(list(gb.values()))
    ids = [u["gene_id"] for u in mem]
    dp, dk, sh, nsh = [], [], 0, 0
    for r in ok:
        i, j = r["i"], r["j"]               # spacer i lies between members i and i + 1
        if sim is not None:
            pv = [sim(ids[i], ids[j]), sim(ids[i + 1], ids[j + 1])]
            pv = [x for x in pv if not nan(x)]
            if pv:
                r["flank_protein_sim_mean"] = float(np.mean(pv))
                dp.append(r["c20"] - r["flank_protein_sim_mean"])
        gv = [gb.get((i, j)), gb.get((i + 1, j + 1))]
        gv = [x for x in gv if x is not None]
        if gv:
            r["flank_gene_body_c20_mean"] = float(np.mean(gv))
            dk.append(r["c20"] - r["flank_gene_body_c20_mean"])
        up = gb.get((i, j))
        if up is not None and up >= c["shared_threshold"]:
            nsh += 1
            sh += r["c20"] >= c["shared_threshold"]
    if dp:
        f["spacer_minus_gene_sim"] = _median(dp)
    if dk:
        f["spacer_minus_genebody_kmer_sim"] = _median(dk)
    if nsh:
        f["unit_pairs_spacer_shared_given_gene_shared"] = sh / nsh
    f["n_unit_pairs_gene_shared"] = nsh
    return f


# ------------------------------------------------------------------------------------------------ A6
def family_similarity_test(X, fam, chrom, rng, n_perm=499, different_chromosome=False):
    """X: weighted scaled fingerprint (rows = clusters of ONE haplotype); fam / chrom: per row.
    statistic = median over families (>= 2 clusters) of the mean fingerprint distance between the family's clusters;
    null = family labels permuted among the same clusters (family sizes kept). Lower = clusters of one family are more alike.
    different_chromosome: only pairs on different chromosomes count (independent loci; pieces of one array cannot count)."""
    from scipy.spatial.distance import pdist, squareform
    n = len(fam)
    if n < 4:
        return dict(state="not tested: fewer than 4 clusters"), []
    D = squareform(pdist(np.asarray(X, float)))
    chrom = np.asarray(chrom)
    okpair = (chrom[:, None] != chrom[None, :]) if different_chromosome else ~np.eye(n, dtype=bool)

    def stat(labels):
        by = {}
        for i, f in enumerate(labels):
            by.setdefault(f, []).append(i)
        per = {}
        for f, ix in by.items():
            if len(ix) < 2:
                continue
            ix = np.array(ix)
            sub = D[np.ix_(ix, ix)]
            m = okpair[np.ix_(ix, ix)] & np.triu(np.ones((len(ix), len(ix)), bool), 1)
            if m.any():
                per[f] = float(sub[m].mean())
        return (float(np.median(list(per.values()))) if per else float("nan")), per
    obs, per = stat(list(fam))
    if len(per) < 3:
        return dict(state=f"not tested: {len(per)} families with a usable cluster pair (< 3)", n_families=len(per)), []
    lab = list(fam)
    null = []
    fam_null = {f: [] for f in per}
    for _ in range(n_perm):
        pl = [lab[i] for i in rng.permutation(n)]
        s, pp = stat(pl)
        null.append(s)
        for f in per:
            if f in pp:
                fam_null[f].append(pp[f])
    null = np.array([x for x in null if not math.isnan(x)])
    p = (1 + int((null <= obs + 1e-12).sum())) / (1 + len(null))
    allpairs = D[okpair & np.triu(np.ones((n, n), bool), 1)]
    res = dict(state="tested", n_clusters=n, n_families=len(per), statistic=obs, NEG_permuted_labels_median=float(np.median(null)),
               NEG_permuted_labels_q05=float(np.percentile(null, 5)), NEG_permuted_labels_q95=float(np.percentile(null, 95)),
               ratio_to_permuted=obs / float(np.median(null)) if np.median(null) > 0 else float("nan"),
               p_more_alike_than_permuted_labels=p, n_perm=len(null), all_pairs_median_distance=float(np.median(allpairs)) if len(allpairs) else float("nan"))
    rows = []
    for f, v in sorted(per.items()):
        nv = np.array(fam_null[f]) if fam_null[f] else np.array([float("nan")])
        rows.append(dict(family_id=f, n_clusters=int(sum(1 for x in fam if x == f)), mean_distance_within_family=v,
                         NEG_permuted_labels_median=float(np.nanmedian(nv)),
                         share_of_permutations_at_least_as_alike=float((1 + (nv <= v + 1e-12).sum()) / (1 + len(nv))) if fam_null[f] else float("nan")))
    return res, rows


# ------------------------------------------------------------------------------------------------ per-cluster bundle (no sequence, no TE)
def path_additions(units, labels_by_cut, sim, rng, cfg=None, display_key="0.7"):
    """A1 + A2 + A3 + A10 of one cluster. -> (features, segment rows)"""
    cfg = cfg or ADD
    mem = members(units)
    n = len(mem)
    f = {}
    f.update({k: v for k, v in multi_family(units).items()})
    tr = spacing_trend(units, rng, cfg)
    f.update(tr)
    sg = spacing_segments(units, rng, cfg)
    f.update({k: v for k, v in sg.items() if k not in ("segments", "boundaries")})
    f["largest_gap_proxy_L39"] = largest_gap_proxy(units)
    d = step_distances(mem)
    rows = []
    dlab = labels_by_cut.get(display_key, {})
    bstep = {b["step"]: b for b in sg["boundaries"]}
    for k, (a, b) in enumerate(sg["segments"], 1):
        labs = [dlab.get(u["gene_id"], "?") for u in mem[a:b + 1]]
        top = Counter(labs).most_common(1)[0] if labs else ("", 0)
        bd = bstep.get(a - 1)
        rows.append(dict(segmentation="spacing", cutoff_key="", segment=k, first_member=mem[a]["gene_id"], last_member=mem[b]["gene_id"],
                         first_member_order=a + 1, last_member_order=b + 1, n_members=b - a + 1, start0=mem[a]["start0"], end=mem[b]["end"],
                         median_step_distance_bp=_median(d[a:b]) if b > a else float("nan"),
                         dominant_class_display=top[0], dominant_class_share=(top[1] / len(labs)) if labs else float("nan"),
                         boundary_before_gap_bp=bd["gap_bp"] if bd else "", boundary_before_contrast=bd["contrast"] if bd else "",
                         boundary_before_p=bd["p"] if bd else ""))
    nseg, nsup = [], 0
    for ck, labels in labels_by_cut.items():
        lab = [labels.get(u["gene_id"], "?") for u in mem]
        cs = class_segments(lab, rng, cfg)
        if cs["tested"]:
            nseg.append(len(cs["segments"]))
            nsup += len(cs["segments"]) >= 2
            f[f"class_cp_p@{ck}"] = cs["top_p"]
            f[f"class_cp_jsd@{ck}"] = cs["top_jsd"]
            bb = {b["after_member"]: b for b in cs["boundaries"]}
            for k, (a, b) in enumerate(cs["segments"], 1):
                top = Counter(lab[a:b + 1]).most_common(1)[0]
                bd = bb.get(a - 1)
                rows.append(dict(segmentation="class path", cutoff_key=ck, segment=k, first_member=mem[a]["gene_id"], last_member=mem[b]["gene_id"],
                                 first_member_order=a + 1, last_member_order=b + 1, n_members=b - a + 1, start0=mem[a]["start0"], end=mem[b]["end"],
                                 median_step_distance_bp=_median(d[a:b]) if b > a else float("nan"),
                                 dominant_class_display=top[0], dominant_class_share=top[1] / (b - a + 1),
                                 boundary_before_gap_bp=int(d[a - 1]) if a > 0 else "", boundary_before_contrast=bd["jsd"] if bd else "",
                                 boundary_before_p=bd["p"] if bd else ""))
    f["n_class_segments"] = float(np.median(nseg)) if nseg else float("nan")
    f["class_cp_supported_cutoffs"] = nsup if n >= cfg["segments"]["min_members"] else float("nan")
    f["class_cp_tested_cutoffs"] = len(nseg)
    rho, why = identity_bp_distance_rho(mem, sim)
    f["identity_bp_distance_rho"] = rho
    return f, rows


def dictionary_rows():
    return [dict(feature=n, feature_group=g, predeclared_in_shape_model=False, unit=u, denominator=d, defined_when=w,
                 missing_convention="NaN (never 0); a statement not tested is empty", description=desc, version=VERSION)
            for n, g, u, d, w, desc in ADD_FEATURES]

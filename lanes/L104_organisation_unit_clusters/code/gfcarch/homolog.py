"""Section 5: comparison of two HOMOLOGOUS clusters (the biological measurement). Independent of the global clustering:
nothing here reads a group assignment. Which clusters are homologous comes from an external correspondence table built on
independent anchors (collinearity, DNA anchors); architecture distance never decides it.

d(A, B) = Levenshtein(A, B) / max(len A, len B) on the signed class paths (classes pooled over both haplotypes of the
family, so labels are shared), minimised over whole-locus reversal of B with sign inversion.

Additive split of d (each term >= 0, they sum to d):
  copy_number   | nA - nB | / max            the part forced by the different copy counts
  class_turnover  (max - shared class multiset) / max - copy_number     classes present on one side only, beyond the count gap
  reordering    unsigned edit distance - composition part            same classes, different order
  orientation   signed edit distance - unsigned edit distance        same class at the same place, other strand
Repeated labels make copy-to-copy correspondence ambiguous: the number of co-optimal alignments is counted (capped) and the
state is unique / alternates / unresolved."""
import math
from collections import Counter

import numpy as np

from .paths import revcomp, unsigned


def levenshtein(a, b):
    """-> (distance, number of co-optimal alignments as float, one alignment [(i or None, j or None)])"""
    n, m = len(a), len(b)
    D = np.zeros((n + 1, m + 1), dtype=np.int64)
    C = np.zeros((n + 1, m + 1), dtype=float)
    D[:, 0] = np.arange(n + 1)
    D[0, :] = np.arange(m + 1)
    C[:, 0] = 1.0
    C[0, :] = 1.0
    for i in range(1, n + 1):
        ai = a[i - 1]
        for j in range(1, m + 1):
            s = D[i - 1, j - 1] + (0 if ai == b[j - 1] else 1)
            u = D[i - 1, j] + 1
            l = D[i, j - 1] + 1
            d = min(s, u, l)
            D[i, j] = d
            C[i, j] = (C[i - 1, j - 1] if s == d else 0.0) + (C[i - 1, j] if u == d else 0.0) + (C[i, j - 1] if l == d else 0.0)
    i, j, al = n, m, []
    while i > 0 or j > 0:
        if i > 0 and j > 0 and D[i, j] == D[i - 1, j - 1] + (0 if a[i - 1] == b[j - 1] else 1):
            al.append((i - 1, j - 1))
            i, j = i - 1, j - 1
        elif i > 0 and D[i, j] == D[i - 1, j] + 1:
            al.append((i - 1, None))
            i -= 1
        else:
            al.append((None, j - 1))
            j -= 1
    return int(D[n, m]), float(C[n, m]), al[::-1]


def distance(a, b):
    return levenshtein(a, b)[0]


def compare_paths(A, B, max_alternates=1000):
    """A, B: signed token lists (same class alphabet). -> dict of the comparison"""
    nA, nB = len(A), len(B)
    mx = max(nA, nB)
    if mx == 0:
        return dict(state="empty")
    Br = revcomp(B)
    df, cf, alf = levenshtein(A, B)
    dr, cr, alr = levenshtein(A, Br)
    if dr < df:
        d, c, al, Bu, orient = dr, cr, alr, Br, "reversed"
    else:
        d, c, al, Bu, orient = df, cf, alf, B, "as given"
    du = min(distance(unsigned(A), unsigned(B)), distance(unsigned(A), unsigned(Br)))
    ca, cb = Counter(unsigned(A)), Counter(unsigned(B))
    shared = sum(min(ca[k], cb[k]) for k in ca)
    comp = (mx - shared) / mx
    cn = abs(nA - nB) / mx
    out = dict(n_a=nA, n_b=nB, edit_distance=d, d_signed=d / mx, d_unsigned=du / mx, orientation_used=orient,
               orientation_tie=bool(df == dr), d_as_given=df / mx, d_reversed=dr / mx,
               part_copy_number=cn, part_class_turnover=comp - cn, part_reordering=du / mx - comp, part_orientation=(d - du) / mx,
               shared_class_copies=shared, classes_a=len(ca), classes_b=len(cb), classes_shared=len(set(ca) & set(cb)),
               class_jaccard=len(set(ca) & set(cb)) / len(set(ca) | set(cb)),
               n_cooptimal_alignments=min(c, float(max_alternates)) if c <= max_alternates else float("inf"))
    out["correspondence_state"] = ("unique" if c == 1 else f"alternates ({int(c)} co-optimal alignments)" if c <= max_alternates
                                   else f"unresolved (more than {max_alternates} co-optimal alignments)")
    # retained copies = aligned positions with the same class
    ret = [(i, j) for i, j in al if i is not None and j is not None and A[i][:-1] == Bu[j][:-1]]
    out["retained_copies"] = len(ret)
    out["retained_share_of_smaller"] = len(ret) / min(nA, nB) if min(nA, nB) else float("nan")
    out["retained_same_strand_share"] = (sum(A[i][-1] == Bu[j][-1] for i, j in ret) / len(ret)) if ret else float("nan")
    # adjacency and relative orientation, conditional on the retained copies
    adj = [(p, q) for p, q in zip(ret, ret[1:]) if q[0] == p[0] + 1]
    out["retained_neighbours_in_a"] = len(adj)
    out["neighbours_kept_share"] = (sum(q[1] == p[1] + 1 for p, q in adj) / len(adj)) if adj else float("nan")
    rel = [((A[p[0]][-1] == A[q[0]][-1]), (Bu[p[1]][-1] == Bu[q[1]][-1])) for p, q in zip(ret, ret[1:])]
    out["relative_orientation_kept_share"] = (sum(x == y for x, y in rel) / len(rel)) if rel else float("nan")
    out["alignment"] = " ".join(f"{A[i] if i is not None else '-'}|{Bu[j] if j is not None else '-'}" for i, j in al)
    return out


def paired_feature_conservation(pairs_values, rng, n_perm=499):
    """pairs_values: {feature: [(value in A, value in B)]} for INDEPENDENT pairs (one per family).
    Per feature: Spearman rho between the two members of a pair, the median absolute difference, and a NEG- reference in which
    the B members are re-paired at random (non-homologous pairs). P = share of re-pairings with a median |difference| at
    least as small. -> rows"""
    from scipy.stats import spearmanr
    rows = []
    for f, pv in pairs_values.items():
        pv = [(a, b) for a, b in pv if not (math.isnan(a) or math.isnan(b))]
        if len(pv) < 8:
            rows.append(dict(feature=f, n_pairs=len(pv), state="not tested: fewer than 8 independent pairs"))
            continue
        a = np.array([x for x, _ in pv])
        b = np.array([y for _, y in pv])
        obs = float(np.median(np.abs(a - b)))
        rho = float(spearmanr(a, b).statistic) if np.std(a) > 0 and np.std(b) > 0 else float("nan")
        null = np.array([float(np.median(np.abs(a - rng.permutation(b)))) for _ in range(n_perm)])
        p = (1 + int((null <= obs + 1e-12).sum())) / (1 + n_perm)
        rows.append(dict(feature=f, n_pairs=len(pv), state="tested", spearman_rho=rho, median_abs_difference=obs,
                         NEG_random_pairs_median_abs_difference=float(np.median(null)),
                         NEG_random_pairs_q05=float(np.percentile(null, 5)), p_more_alike_than_random_pairs=p, n_perm=n_perm,
                         ratio_to_random_pairs=obs / float(np.median(null)) if np.median(null) > 0 else float("nan")))
    return rows

"""Membership comparison of two cluster catalogues built on the SAME member universe (legacy vs new, or two neighbouring
settings of the sweep), and recovery of a known array (POS- control). Clusters are matched by shared member ids, never by
cluster id (file 13, section 5: Jaccard, reciprocal overlap, split / merge mappings, boundary movement in rank and bp)."""


def _cls(own, hits, other_sets):
    """mapping class of one cluster (member set `own`) against the clusters of the other catalogue that share a member"""
    if not hits:
        return "no_cluster_in_other"
    if len(hits) >= 2:
        return f"split_over_{len(hits)}"
    o = other_sets[hits[0]]
    if o == own:
        return "identical"
    if own < o:
        return "inside_larger_other"
    if o < own:
        return "other_is_subset"
    return "partial_overlap"


def crosswalk(a, b, name_a="a", name_b="b"):
    """a, b: lists of dicts with id, copy_ids [, hap, chrom, start, end, pos_first, pos_last, group].
    -> (rows, summary). One row per overlapping pair plus one row per unmatched cluster of either side.
    class_a / class_b: identical | inside_larger_other | other_is_subset | split_over_k | partial_overlap | no_cluster_in_other.
    Boundary movement = b minus a (bp on start / end; rank positions when both sides carry pos_first / pos_last)."""
    A = [set(x["copy_ids"]) for x in a]
    B = [set(x["copy_ids"]) for x in b]
    where = {}
    for j, s in enumerate(B):
        for c in s:
            where.setdefault(c, []).append(j)
    hits_a = [sorted({j for c in s for j in where.get(c, [])}) for s in A]
    hits_b = [[] for _ in B]
    for i, hs in enumerate(hits_a):
        for j in hs:
            hits_b[j].append(i)
    ca = [_cls(A[i], hits_a[i], B) for i in range(len(A))]
    cb = [_cls(B[j], hits_b[j], A) for j in range(len(B))]
    rows = []

    def mv(x, y, k):
        return y[k] - x[k] if isinstance(x.get(k), (int, float)) and isinstance(y.get(k), (int, float)) else ""

    for i, x in enumerate(a):
        for j in hits_a[i]:
            y = b[j]
            sh = len(A[i] & B[j])
            rows.append({f"id_{name_a}": x["id"], f"id_{name_b}": y["id"], "group": x.get("group", ""), "hap": x.get("hap", ""), "chrom": x.get("chrom", ""),
                         f"n_{name_a}": len(A[i]), f"n_{name_b}": len(B[j]), "n_shared": sh, "jaccard": round(sh / len(A[i] | B[j]), 4),
                         f"frac_{name_a}": round(sh / len(A[i]), 4), f"frac_{name_b}": round(sh / len(B[j]), 4),
                         f"n_hits_{name_a}": len(hits_a[i]), f"n_hits_{name_b}": len(hits_b[j]), f"class_{name_a}": ca[i], f"class_{name_b}": cb[j],
                         "start_move_bp": mv(x, y, "start"), "end_move_bp": mv(x, y, "end"),
                         "first_pos_move_ranks": mv(x, y, "pos_first"), "last_pos_move_ranks": mv(x, y, "pos_last"),
                         "copy_count_change": len(B[j]) - len(A[i])})
        if not hits_a[i]:
            rows.append({f"id_{name_a}": x["id"], f"id_{name_b}": "", "group": x.get("group", ""), "hap": x.get("hap", ""), "chrom": x.get("chrom", ""),
                         f"n_{name_a}": len(A[i]), f"n_{name_b}": 0, "n_shared": 0, "jaccard": 0.0, f"frac_{name_a}": 0.0, f"frac_{name_b}": 0.0,
                         f"n_hits_{name_a}": 0, f"n_hits_{name_b}": 0, f"class_{name_a}": ca[i], f"class_{name_b}": "", "start_move_bp": "",
                         "end_move_bp": "", "first_pos_move_ranks": "", "last_pos_move_ranks": "", "copy_count_change": -len(A[i])})
    for j, y in enumerate(b):
        if not hits_b[j]:
            rows.append({f"id_{name_a}": "", f"id_{name_b}": y["id"], "group": y.get("group", ""), "hap": y.get("hap", ""), "chrom": y.get("chrom", ""),
                         f"n_{name_a}": 0, f"n_{name_b}": len(B[j]), "n_shared": 0, "jaccard": 0.0, f"frac_{name_a}": 0.0, f"frac_{name_b}": 0.0,
                         f"n_hits_{name_a}": 0, f"n_hits_{name_b}": 0, f"class_{name_a}": "", f"class_{name_b}": cb[j], "start_move_bp": "",
                         "end_move_bp": "", "first_pos_move_ranks": "", "last_pos_move_ranks": "", "copy_count_change": len(B[j])})
    best_a = [max((len(A[i] & B[j]) / len(A[i] | B[j]) for j in hits_a[i]), default=0.0) for i in range(len(A))]
    best_b = [max((len(A[i] & B[j]) / len(A[i] | B[j]) for i in hits_b[j]), default=0.0) for j in range(len(B))]

    def tally(cs):
        t = {}
        for c in cs:
            k = "split" if c.startswith("split_over_") else c
            t[k] = t.get(k, 0) + 1
        return dict(sorted(t.items()))

    summary = {f"n_{name_a}": len(A), f"n_{name_b}": len(B), f"classes_{name_a}": tally(ca), f"classes_{name_b}": tally(cb),
               f"{name_a}_recovered_J05": sum(1 for x in best_a if x >= 0.5), f"{name_b}_recovered_J05": sum(1 for x in best_b if x >= 0.5),
               f"mean_best_jaccard_{name_a}": round(sum(best_a) / len(best_a), 4) if best_a else "",
               f"mean_best_jaccard_{name_b}": round(sum(best_b) / len(best_b), 4) if best_b else "",
               f"members_{name_a}": len(set().union(*A)) if A else 0, f"members_{name_b}": len(set().union(*B)) if B else 0,
               "members_in_both": len((set().union(*A) if A else set()) & (set().union(*B) if B else set()))}
    return rows, summary


def pos_recovery(positive_ids, clusters):
    """Recovery of ONE known array (one POS- cell) by one catalogue. clusters: dicts with id, copy_ids (kind = cluster only).
    state: recovered_exact | recovered_whole_with_extra_members | split_over_k | partly_recovered | not_recovered."""
    P = set(positive_ids)
    hit = [(len(P & set(c["copy_ids"])), c) for c in clusters if P & set(c["copy_ids"])]
    hit.sort(key=lambda t: (-t[0], t[1]["id"]))
    inside = len(P & set().union(*[set(c["copy_ids"]) for _, c in hit])) if hit else 0
    if not hit:
        state = "not_recovered"
    elif hit[0][0] == len(P):
        state = "recovered_exact" if len(hit[0][1]["copy_ids"]) == len(P) else "recovered_whole_with_extra_members"
    elif inside == len(P):
        state = f"split_over_{len(hit)}"
    else:
        state = "partly_recovered"
    best = hit[0][1] if hit else None
    return dict(n_positive=len(P), state=state, recovered_whole=bool(hit) and hit[0][0] == len(P), n_clusters_hit=len(hit),
                positives_in_clusters=inside, best_cluster=best["id"] if best else "", best_cluster_size=len(best["copy_ids"]) if best else 0,
                positives_in_best=hit[0][0] if hit else 0, extra_members_in_best=len(set(best["copy_ids"]) - P) if best else 0)

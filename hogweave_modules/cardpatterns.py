"""cardpatterns: patterns of the family locus cards, tested (28 Dec 2026, lane WL142; new method, not a port).

Input: the copies and links tables of familycard.py. Two levels.

PER CLUSTER (one row per cluster x pattern; P two-sided unless named; BH inside each pattern)
  group_neighbours    neighbouring copies of one ancestral group: more (blocks, tandem growth of one group) or fewer (interleaved) than when the group labels
                      are permuted along the cluster. Copies without a group are left out of the row of neighbours, not counted as a group.
  strand_neighbours   neighbours on one strand: more (head-to-tail runs) or fewer (alternating) than under permuted strands
  low_neighbours      copies that are low in >= --min-low samples stand beside each other (one-sided): permuted over the readable copies
PER PAIR OF CLUSTERS (clusters of two haplotypes with links; contradicted links are left out everywhere here)
  order_kept          Kendall tau between the ranks of linked copies, |tau| against permuted partners; copies with several links are left out
  one_group_growth    share of the net difference in copy number that lies in the group that differs most (description, no test)
ACROSS CLUSTERS (one row per question; the low calls are turned round INSIDE each cluster (circular shift), so size and family of a cluster cannot make the
signal, and low copies that stand side by side stay side by side: they are not counted as independent observations)
  is a copy more often low when it ... has no link | is not supported | lies at an end of the cluster | is in a group with one copy | has no group | is short
  against the other readable copies of its own cluster. Clusters where all readable copies are alike in either column add nothing and are counted.

A cluster too small to reach P <= 0.05 even in the best case is NOT_ASSESSABLE for that pattern, never 'no pattern'."""
import collections
import math

from . import familycard as FC
from .portcommon import draw_notes

NAME, VERSION = "cardpatterns", "0.1.0.dev0"
CLUSTER_COLS = ["family", "cluster", "haplotype", "copies", "pattern", "copies_used", "observed", "expected", "direction", "P", "q", "state", "reason"]
PAIR_COLS = ["family", "cluster_a", "cluster_b", "copies_a", "copies_b", "links", "links_supported", "links_used", "tau", "P", "q", "state", "reason", "difference", "group_differing_most", "share_of_difference", "crossing_links"]
GLOBAL_COLS = ["question", "copies_with", "low_with", "share_low_with", "copies_without", "low_without", "share_low_without", "clusters_informative", "clusters_left_out", "observed", "expected", "null_low", "null_high", "ratio", "P", "q"]
FAMILY_COLS = ["family", "clusters", "group_blocks_clusters", "group_interleaved_clusters", "one_strand_clusters", "alternating_strand_clusters", "low_neighbour_clusters", "order_kept_pairs", "order_turned_pairs", "low_share", "low_copies", "readable_copies"]


def bh(p):
    ok = sorted((x, i) for i, x in enumerate(p) if x is not None)
    q, m, best = [None] * len(p), len(ok), 1.0
    for r in range(m, 0, -1):
        x, i = ok[r - 1]
        best = min(best, x * m / r)
        q[i] = best
    return q


def neighbours(lab):
    """number of neighbouring pairs with one label"""
    return sum(a == b for a, b in zip(lab, lab[1:]))


def _limits(lab):
    """largest and smallest number of equal neighbours that any order of these labels can have"""
    n = collections.Counter(lab)
    top = max(n.values())
    return len(lab) - len(n), max(0, 2 * top - len(lab) - 1)


def perm_two(lab, rng, draws):
    """observed, expected, P two-sided (twice the smaller tail), smallest P two-sided that these labels could reach, P for more, smallest P for more"""
    import numpy as np
    code = np.unique(np.asarray(lab, str), return_inverse=True)[1]
    o = int((code[1:] == code[:-1]).sum())
    M = np.argsort(rng.random((draws, len(code))), axis=1)
    X = code[M]
    s = (X[:, 1:] == X[:, :-1]).sum(1)
    hi, lo = _limits(list(lab))
    up, dn = (1 + (s >= o).sum()) / (draws + 1), (1 + (s <= o).sum()) / (draws + 1)
    top = (1 + (s >= hi).sum()) / (draws + 1)
    best = min(top, (1 + (s <= lo).sum()) / (draws + 1))
    n = np.bincount(code)
    ex = float((n * (n - 1)).sum() / len(code))
    return o, ex, min(1.0, 2 * min(up, dn)), min(1.0, 2 * best), up, top


def label_orders(lab, alike=()):
    """different orders of these labels; alike = labels that count as one label (the copies that are not low have a label each)"""
    k = collections.Counter("" if x in alike else x for x in lab)
    n = math.factorial(sum(k.values()))
    for c in k.values():
        n //= math.factorial(c)
    return n


def kendall(y):
    n = len(y)
    s = sum((y[j] > y[i]) - (y[j] < y[i]) for i in range(n) for j in range(i + 1, n))
    return 2.0 * s / (n * (n - 1))


def per_cluster(copies, min_low, rng, draws, orders=None):
    """orders: a dict that gets, per pattern, the number of different orders of every tested cluster"""
    cl = collections.OrderedDict()
    for c in sorted(copies.values(), key=lambda c: (c["family"], c["cluster"], c["start0"], c["end"], c["copy_id"])):
        if c["cluster"]:
            cl.setdefault(c["cluster"], []).append(c)
    rows = []
    for k, cs in cl.items():
        low = [c for c in cs if c["reading"] == "readable"]
        for pat, lab in (("group_neighbours", [c["group"] for c in cs if c["group"]]), ("strand_neighbours", [c["strand"] for c in cs]), ("low_neighbours", ["low" if c["n_low"] >= min_low else "x%d" % i for i, c in enumerate(low)])):
            r = dict(family=cs[0]["family"], cluster=k, haplotype=cs[0]["haplotype"], copies=len(cs), pattern=pat, copies_used=len(lab), P=None, state="NOT_ASSESSABLE")
            rows.append(r)
            n = collections.Counter(lab)
            if pat == "low_neighbours":
                if len(low) < 3 or n["low"] < 2 or n["low"] == len(low):
                    r["reason"] = "no readable copy" if not low else "fewer than 3 readable copies, or fewer than 2 low copies, or all low"
                    continue
            elif len(lab) < 3 or max(n.values()) < 2:
                r["reason"] = "fewer than 3 copies with a label, or no label twice"
                continue
            elif len(n) == 1:
                r.update(observed=len(lab) - 1, expected=len(lab) - 1, state="ONE_LABEL", reason="all copies carry one label: no order to test")
                continue
            o, ex, P, best, up, top = perm_two(lab, rng, draws)
            if pat == "low_neighbours":
                P, best = up, top                                    # the question is one-sided: only the tail "more" can answer it
            r.update(observed=o, expected=round(ex, 3), direction="more" if o > ex else "fewer" if o < ex else "as expected")
            if best > 0.05:
                r["reason"] = "too few copies: the clearest possible order would have P %.2g" % best
                continue
            r.update(P=P, state="TESTED", reason="")
            if orders is not None:
                orders.setdefault(pat, []).append(label_orders(lab, set(lab) - {"low"} if pat == "low_neighbours" else ()))
    for pat in {r["pattern"] for r in rows}:
        s = [r for r in rows if r["pattern"] == pat]
        for r, q in zip(s, bh([r["P"] for r in s])):
            r["q"] = q
    return rows


def per_pair(copies, links, rng, draws):
    import numpy as np
    import itertools
    by, n = collections.OrderedDict(), collections.Counter()
    for c in copies.values():
        if c["cluster"]:
            n[c["cluster"]] += 1
    for l in links:
        a, b = copies[l["copy_a"]], copies[l["copy_b"]]
        if a["cluster"] and b["cluster"]:
            if a["haplotype"] > b["haplotype"]:
                a, b = b, a
            by.setdefault((a["cluster"], b["cluster"]), []).append((a, b, l["support"]))
    rows = []
    for (x, y), L in sorted(by.items()):
        da, db = collections.Counter(a["copy_id"] for a, _, _ in L), collections.Counter(b["copy_id"] for _, b, _ in L)
        U = sorted(((a["start0"], b["start0"]) for a, b, _ in L if da[a["copy_id"]] == 1 and db[b["copy_id"]] == 1))
        t = [p[1] for p in U]
        g = collections.Counter()
        for c in copies.values():
            if c["cluster"] in (x, y):
                g[c["group"] or "no group"] += 1 if c["cluster"] == x else -1
        d = n[x] - n[y]
        top = max(g, key=lambda k: (abs(g[k]), k)) if g else ""
        m = [(a["start0"], b["start0"]) for a, b, _ in L]
        cr = sum((p[0] - q[0]) * (p[1] - q[1]) < 0 for i, p in enumerate(m) for q in m[i + 1:])
        r = dict(family=L[0][0]["family"], cluster_a=x, cluster_b=y, copies_a=n[x], copies_b=n[y], links=len(L), links_supported=sum(s == "supported" for *_, s in L), links_used=len(t), P=None,
                 difference=d, group_differing_most=top if d else "", share_of_difference=round(g[top] / d, 3) if d else "", crossing_links=cr, state="NOT_ASSESSABLE")
        rows.append(r)
        if len(t) >= 2:
            r["tau"] = round(kendall(t), 3)
        if len(t) < 5:                                           # 4 one-to-one links reach P = 2/24 at best
            r["reason"] = "fewer than 5 one-to-one links"
            continue
        o = abs(kendall(t))
        if len(t) <= 7:
            s = [abs(kendall(p)) for p in itertools.permutations(range(len(t)))]
            r["P"] = sum(v >= o - 1e-9 for v in s) / len(s)
        else:
            y_ = np.argsort(np.argsort(t))
            M = np.argsort(rng.random((draws, len(t))), axis=1)
            s = np.zeros(draws)
            for i in range(len(t)):
                s += np.sign(M[:, i + 1:] - M[:, [i]]).sum(1)
            r["P"] = float((1 + (np.abs(s) * 2 / (len(t) * (len(t) - 1)) >= o - 1e-9).sum()) / (draws + 1))
            assert len(y_) == len(t)
        r.update(state="TESTED", reason="")
    for r, q in zip(rows, bh([r["P"] for r in rows])):
        r["q"] = q
    return rows


def across(copies, links, min_low, rng, draws, orders=None):
    """is a property more frequent among low copies than among the other readable copies of the same cluster?
    orders: a list that gets the number of different shifts of every question"""
    import numpy as np
    linked, sup, multi = set(), set(), collections.Counter(c["group"] for c in copies.values() if c["group"])
    paired = set()
    for l in links:
        for c in (l["copy_a"], l["copy_b"]):
            linked.add(c)
            paired.add(copies[c]["cluster"])
            if l["support"] == "supported":
                sup.add(c)
    cl = collections.OrderedDict()
    for c in sorted(copies.values(), key=lambda c: (c["cluster"], c["start0"], c["copy_id"])):
        if c["cluster"]:
            cl.setdefault(c["cluster"], []).append(c)
    Q = collections.OrderedDict()
    size = lambda c: c["end"] - c["start0"]

    def med(cs):
        s = sorted(map(size, cs))
        return s[len(s) // 2]
    Q["has no link to the other haplotype (clusters with links only)"] = lambda c, cs: None if c["cluster"] not in paired else c["copy_id"] not in linked
    Q["has a link, but not a supported one (linked copies only)"] = lambda c, cs: None if c["copy_id"] not in linked else c["copy_id"] not in sup
    Q["lies at an end of the cluster"] = lambda c, cs: c is cs[0] or c is cs[-1]
    Q["is the only copy of its ancestral group"] = lambda c, cs: None if not c["group"] else multi[c["group"]] == 1
    Q["has no ancestral group"] = lambda c, cs: not c["group"]
    Q["is shorter than half the median gene of its cluster"] = lambda c, cs: size(c) < 0.5 * med(cs)
    rows = []
    for name, f in Q.items():
        S, skip = [], 0
        for cs in cl.values():
            v = [(f(c, cs), c["n_low"] >= min_low) for c in cs if c["reading"] == "readable"]
            v = [(int(a), int(b)) for a, b in v if a is not None]
            if len(v) < 2 or len({a for a, _ in v}) < 2 or len({b for _, b in v}) < 2:
                skip += bool(v)
                continue
            S.append(v)
        r = dict(question="low copies: " + name, clusters_informative=len(S), clusters_left_out=skip)
        rows.append(r)
        if not S:
            continue
        if orders is not None:
            orders.append(math.prod(len(v) for v in S))
        w = [b for v in S for a, b in v if a]
        o_ = [b for v in S for a, b in v if not a]
        ob, null = sum(w), np.zeros(draws)
        for v in S:                                              # circular shift of the low calls along the cluster
            A, L = np.array([a for a, _ in v]), np.array([b for _, b in v])
            null += np.array([(A * np.roll(L, k)).sum() for k in range(len(v))])[rng.integers(0, len(v), draws)]
        ex = sum(sum(a for a, _ in v) * sum(b for _, b in v) / len(v) for v in S)
        r.update(copies_with=len(w), low_with=ob, share_low_with=round(ob / len(w), 4), copies_without=len(o_), low_without=sum(o_), share_low_without=round(sum(o_) / len(o_), 4), observed=ob, expected=round(ex, 2),
                 null_low=int(np.quantile(null, 0.025)), null_high=int(np.quantile(null, 0.975)), ratio=round(ob / ex, 3), P=min(1.0, 2 * min((1 + (null >= ob).sum()) / (draws + 1), (1 + (null <= ob).sum()) / (draws + 1))))
    for r, q in zip(rows, bh([r.get("P") for r in rows])):
        r["q"] = q
    return rows


def families(copies, C, P, fdr, min_low):
    out = collections.OrderedDict()
    for c in sorted(copies.values(), key=lambda c: c["family"]):
        r = out.setdefault(c["family"], dict.fromkeys(FAMILY_COLS, 0))
        r["family"] = c["family"]
        r.setdefault("_c", set()).add(c["cluster"])
        if c["reading"] == "readable" and c["cluster"]:
            r["readable_copies"] += 1
            r["low_copies"] += c["n_low"] >= min_low
    sig = lambda r: r["q"] is not None and r["q"] <= fdr
    for r in C:
        f = out[r["family"]]
        if r["pattern"] == "strand_neighbours" and r["state"] == "ONE_LABEL":
            f["one_strand_clusters"] += 1
        if sig(r):
            k = {("group_neighbours", "more"): "group_blocks_clusters", ("group_neighbours", "fewer"): "group_interleaved_clusters", ("strand_neighbours", "fewer"): "alternating_strand_clusters", ("low_neighbours", "more"): "low_neighbour_clusters"}.get((r["pattern"], r["direction"]))
            if k:
                f[k] += 1
    for r in P:
        if sig(r):
            out[r["family"]]["order_kept_pairs" if r["tau"] > 0 else "order_turned_pairs"] += 1
    for r in out.values():
        r["clusters"] = len(r.pop("_c") - {""})
        r["low_share"] = round(r["low_copies"] / r["readable_copies"], 3) if r["readable_copies"] else ""
    return list(out.values())


def run(copies, links, out, comment, min_low=3, draws=10000, seed=20261228, fdr=0.05):
    import os
    import numpy as np
    os.makedirs(out, exist_ok=True)
    links = [l for l in links if l["support"] != "contradicted"]
    rng = np.random.default_rng(seed)
    by_pattern, shifts, many = {}, [], max(draws, 100000)
    C, P, G = per_cluster(copies, min_low, rng, draws, by_pattern), per_pair(copies, links, rng, draws), across(copies, links, min_low, rng, many, shifts)
    few = []
    for pat, o in by_pattern.items():
        few += draw_notes("cardpatterns, " + pat, draws, len(o), fdr, 1 if pat == "low_neighbours" else 2, o)
    n = [r["links_used"] for r in P if r["state"] == "TESTED"]          # up to 7 links every order is used; an order and its reverse have one |tau|
    few += draw_notes("cardpatterns, order_kept", [draws for x in n if x > 7], len(n), fdr, arrangements=[math.factorial(x) // 2 for x in n])
    few += draw_notes("cardpatterns, across clusters", many, len(shifts), fdr, 2, shifts)
    F = families(copies, C, P, fdr, min_low)
    note = list(comment) + ["low copy = readable and low in at least %d samples; draws %d, seed %d; smallest P %.2g" % (min_low, draws, seed, 1 / (draws + 1)), "NOT_ASSESSABLE is not 'no pattern'"] + few
    W = lambda n, r, c: FC.write(os.path.join(out, n), [{k: ("%.4g" % v if isinstance(v, float) else v) for k, v in x.items()} for x in r], c, note)
    return dict(files=[W("PATTERNS_CLUSTERS.tsv", C, CLUSTER_COLS), W("PATTERNS_PAIRS.tsv", P, PAIR_COLS), W("PATTERNS_ACROSS.tsv", G, GLOBAL_COLS), W("PATTERNS_FAMILIES.tsv", F, FAMILY_COLS)], C=C, P=P, G=G, F=F)

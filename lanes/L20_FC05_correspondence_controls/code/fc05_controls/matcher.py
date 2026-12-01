"""fc05_controls.matcher - the M126 (W32 step 03) positional rule as a callable function with explicit parameters.

Nothing here is a new method. It is the rule of record of
`W32_GENESPACE_all_clusters\\code\\03_all_clusters_consensus.py` (2026-11-27), rewritten so that the tolerance, the number of
nearest anchors and the other constants are arguments (needed by the S009 sweep and by the C016 / C017 controls), and so
that the cluster table is an INPUT (W32 clusters today, the F-C04 calls later). `regression` in run_fc05_controls.py checks
that the defaults reproduce the W32 table of record pair by pair.

Evidence lines per cluster pair (Gar cluster X, Mac cluster Y, same group):
  A  composition : share of members whose orthogroup occurs in the other cluster (both directions). NEVER positional.
  B  collinearity: gene anchors in the flanks; each cluster edge = median target of the `near` anchors nearest the edge on
                   their dominant chromosome (share >= `dominance`); support when Y lies within `tol` of the projected
                   interval AND within `nearby` of the closest same-group cluster, in either direction.
  C1 DNA         : same edge rule on whole-genome-alignment projections of the non-member genes.
  C2 DNA         : recorded flank k-mer counterpart (coordinates of the two clusters); not parameterised here.
Standard library only.
"""
import bisect, collections, math
from dataclasses import dataclass, asdict

OTHER = {"Gar": "Mac", "Mac": "Gar"}
CLASSES = ["concordant counterpart", "syntenic counterpart with internal rearrangement", "one-to-many",
           "relocated candidate", "unresolved"]


@dataclass(frozen=True)
class Params:
    """defaults = the constants of W32 step 03 (card M126); none of them is approved as final"""
    flank: int = 1_000_000       # flank searched for anchors on each side of a cluster
    near: int = 10               # anchors nearest the edge used for the edge projection ("anchor count")
    dominance: float = 0.5       # share of those anchors on one target chromosome needed to project the edge
    tol: int = 1_000_000         # positional tolerance between projected interval and candidate cluster
    nearby: int = 100_000        # closest-cluster margin; None = rule switched off
    a_cut: float = 0.5           # orthogroup share needed for composition support (A)
    direct: int = 50_000         # window around Y for member projections (internal order)
    min_internal: int = 4        # projected members needed before internal order is judged
    rho_cut: float = 0.5         # |rho| below this = internal order not kept

    def proj_key(self):
        return (self.flank, self.near, self.dominance)


@dataclass
class Cluster:
    cluster_id: str
    group: str
    hap: str
    chrom: str
    start: int
    end: int
    members: tuple = ()
    n_members: int = 0
    is_largest: bool = False
    slot_group: str = ""         # group whose members are excluded from the C1 flank (the physical occupant of the slot)
    slot_id: str = ""            # id of the physical position (changes only in shuffles / plants)

    def __post_init__(self):
        self.start, self.end = int(self.start), int(self.end)
        self.members = tuple(self.members)
        self.n_members = int(self.n_members or len(self.members))
        self.slot_group = self.slot_group or self.group
        self.slot_id = self.slot_id or self.cluster_id


class Points:
    """point pairs of one direction: source (chrom, pos) -> target (chrom, pos) [, gene id of the source gene]"""
    def __init__(self, rows):
        d = {}
        for r in rows:
            d.setdefault(r[0], []).append((r[1], r[2], r[3], r[4] if len(r) > 4 else None))
        self.by = {}
        for ch, v in d.items():
            v.sort(key=lambda x: x[0])
            self.by[ch] = ([x[0] for x in v], [x[1] for x in v], [x[2] for x in v], [x[3] for x in v])
        self.n = sum(len(v[0]) for v in self.by.values())

    def reverse(self):
        return Points([(c2[i], p2[i], ch, p1[i]) for ch, (p1, c2, p2, _) in self.by.items() for i in range(len(p1))])


def median(v):
    v = sorted(v); n = len(v)
    return float(v[n // 2]) if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2.0


def _ranks(v):
    o = sorted(range(len(v)), key=lambda i: v[i]); r = [0.0] * len(v); i = 0
    while i < len(o):
        j = i
        while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]:
            j += 1
        for k in range(i, j + 1):
            r[o[k]] = (i + j) / 2.0 + 1
        i = j + 1
    return r


def spearman(x, y):
    """Spearman rho with average ranks for ties; nan when one side is constant or n < 2"""
    if len(x) < 2:
        return float("nan")
    a, b = _ranks(x), _ranks(y); ma, mb = sum(a) / len(a), sum(b) / len(b)
    sa = sum((u - ma) ** 2 for u in a); sb = sum((u - mb) ** 2 for u in b)
    if sa == 0 or sb == 0:
        return float("nan")
    return sum((u - ma) * (w - mb) for u, w in zip(a, b)) / math.sqrt(sa * sb)


def _edge(P, ch, lo, hi, side, excl, p):
    if ch not in P.by:
        return None
    p1, c2, p2, gid = P.by[ch]
    if side == "L":
        i0, i1 = bisect.bisect_left(p1, lo - p.flank), bisect.bisect_left(p1, lo)
    else:
        i0, i1 = bisect.bisect_right(p1, hi), bisect.bisect_right(p1, hi + p.flank)
    idx = [i for i in range(i0, i1) if gid[i] is None or gid[i] not in excl]
    if not idx:
        return dict(n=0)
    ref = lo if side == "L" else hi
    idx.sort(key=lambda i: abs(p1[i] - ref)); idx = idx[:p.near]
    cc = collections.Counter(c2[i] for i in idx); tc, nd = cc.most_common(1)[0]
    if nd < p.dominance * len(idx):
        return dict(n=len(idx), ndom=nd, chrom=None)
    return dict(n=len(idx), ndom=nd, chrom=tc, pos=median([p2[i] for i in idx if c2[i] == tc]))


def _flank(P, ch, lo, hi, excl, p):
    if ch not in P.by:
        return []
    p1, c2, p2, gid = P.by[ch]; out = []
    for a, b in ((bisect.bisect_left(p1, lo - p.flank), bisect.bisect_left(p1, lo)), (bisect.bisect_right(p1, hi), bisect.bisect_right(p1, hi + p.flank))):
        out += [(p1[i], c2[i], p2[i]) for i in range(a, b) if gid[i] is None or gid[i] not in excl]
    return out


def _inside(P, ch, lo, hi, only):
    if ch not in P.by:
        return []
    p1, c2, p2, gid = P.by[ch]
    return [(p1[i], c2[i], p2[i]) for i in range(bisect.bisect_left(p1, lo), bisect.bisect_right(p1, hi)) if gid[i] is not None and gid[i] in only]


class Evidence:
    """the evidence of one data set: B and C1 point sets per source haplotype, member lists, orthogroups, recorded C2 pairs"""
    def __init__(self, B, C1, og_of=None, members_of=None, kmer_pairs=(), label=""):
        self.P = {"B": B, "C1": C1}                       # {"Gar": Points, "Mac": Points}
        self.og_of = og_of or {"Gar": {}, "Mac": {}}
        self.members_of = members_of or {}                # (group, hap) -> set of gene ids (flank exclusion of the C1 line)
        self.kmer = {}                                    # recorded C2 counterparts, by coordinates
        for rec in kmer_pairs:                            # ((chrom, start, end), (chrom, start, end) [, group or ""])
            g, m = rec[0], rec[1]
            self.kmer.setdefault(g[0], []).append((int(g[1]), int(g[2]), m[0], int(m[1]), int(m[2]), rec[2] if len(rec) > 2 else ""))
        self.label = label
        self._proj = {}
        self._memo = {}                                   # pair-level results that do not depend on tol / nearby / a_cut (speed only)

    def excl(self, group, hap, clusters_members=()):
        return self.members_of.get((group, hap)) or set(clusters_members)

    def projection(self, c, p, fallback_members=()):
        """edges, projected intervals and flank points of one physical position (cached: independent of tol / nearby / a_cut)"""
        k = (c.hap, c.chrom, c.start, c.end, c.slot_group, p.proj_key())
        d = self._proj.get(k)
        if d is None:
            excl = self.excl(c.slot_group, c.hap, fallback_members); d = {}
            for line in ("B", "C1"):
                P = self.P[line][c.hap]; ex = excl if line == "C1" else ()
                L = _edge(P, c.chrom, c.start, c.end, "L", ex, p); R = _edge(P, c.chrom, c.start, c.end, "R", ex, p)
                if L and L.get("chrom") and R and R.get("chrom") and L["chrom"] == R["chrom"] and abs(L["pos"] - R["pos"]) <= max(2e6, 2 * (c.end - c.start)):
                    ivs = [(L["chrom"], min(L["pos"], R["pos"]), max(L["pos"], R["pos"]))]
                else:
                    ivs = [(e["chrom"], e["pos"], e["pos"]) for e in (L, R) if e and e.get("chrom")]
                d[line] = dict(L=L, R=R, ivs=ivs, n_anchor=sum(e["n"] for e in (L, R) if e))
            d["C1_flank"] = _flank(self.P["C1"][c.hap], c.chrom, c.start, c.end, excl, p)
            self._proj[k] = d
        return d

    def c2(self, x, y):
        for s, e, mc, ms, me, grp in self.kmer.get(x.chrom, ()):          # a record with a group only serves pairs of that group
            if s <= x.end and e >= x.start and mc == y.chrom and ms <= y.end and me >= y.start and (not grp or grp == x.group):
                return True
        return False


def _dist(ivs, c):
    ds = [max(0, a - c.end, c.start - b) for ch, a, b in ivs if ch == c.chrom]
    return min(ds) if ds else None


def _mdist(memo, ivs, c):
    k = ("d", id(ivs), c.chrom, c.start, c.end); v = memo.get(k)
    if v is None:
        v = memo[k] = (_dist(ivs, c), ivs)                # the list is kept so that its id stays unique
    return v[0]


def _og_share(a, b):
    A = [o for o in a if o]; B = set(o for o in b if o)
    return (sum(o in B for o in A) / len(A)) if A else float("nan")


def match(clusters, ev, p=Params(), keep_all=False):
    """-> (pairs, summary). pairs = one dict per same-group Gar x Mac cluster pair that gets a class (all pairs with keep_all).
    Classes exactly as W32 step 03 section 5; see the module docstring."""
    by = {}
    for c in clusters:
        by.setdefault(c.group, {"Gar": [], "Mac": []})[c.hap].append(c)
    fallback = {}
    for c in clusters:
        fallback.setdefault((c.slot_group, c.hap), set()).update(c.members)
    proj = {c.cluster_id: ev.projection(c, p, fallback.get((c.slot_group, c.hap), ())) for c in clusters}
    memo = ev._memo; _d = lambda ivs, c: _mdist(memo, ivs, c)

    def a_pair(x, y):
        k = ("A", id(x.members), id(y.members)); v = memo.get(k)
        if v is None:
            ox, oy = [ev.og_of[x.hap].get(g) for g in x.members], [ev.og_of[y.hap].get(g) for g in y.members]
            v = memo[k] = (_og_share(ox, oy), _og_share(oy, ox), x.members, y.members)
        return v[0], v[1]
    dmin = {}
    for c in clusters:
        oth = by[c.group][OTHER[c.hap]]
        for line in ("B", "C1"):
            ds = [d for d in (_d(proj[c.cluster_id][line]["ivs"], y) for y in oth) if d is not None]
            dmin[(c.cluster_id, line)] = min(ds) if ds else None

    def sup(cid, line, d):
        m = dmin[(cid, line)]
        return d is not None and d <= p.tol and m is not None and (p.nearby is None or d <= m + p.nearby)

    P = []
    for g in sorted(by):
        for x in by[g]["Gar"]:
            for y in by[g]["Mac"]:
                px, py = proj[x.cluster_id], proj[y.cluster_id]
                a1, a2 = a_pair(x, y)
                amax = max([a for a in (a1, a2) if a == a], default=float("nan"))
                e = dict(group=g, Gar_cluster=x.cluster_id, Mac_cluster=y.cluster_id, Gar_slot=x.slot_id, Mac_slot=y.slot_id,
                         A_GarToMac=a1, A_MacToGar=a2, A_support=bool(amax == amax and amax >= p.a_cut))
                for line in ("B", "C1"):
                    dG, dM = _d(px[line]["ivs"], y), _d(py[line]["ivs"], x)
                    e[f"{line}_dist_GarToMac"], e[f"{line}_dist_MacToGar"] = dG, dM
                    e[f"{line}_support"] = bool(sup(x.cluster_id, line, dG) or sup(y.cluster_id, line, dM))
                k2 = ("c2", x.chrom, x.start, x.end, x.group, y.chrom, y.start, y.end)
                if k2 not in memo:
                    memo[k2] = ev.c2(x, y)
                e["C2_support"] = memo[k2]
                e["C_support"] = e["C1_support"] or e["C2_support"]
                e["positional_any"] = e["B_support"] or e["C_support"]; e["B_and_C"] = e["B_support"] and e["C_support"]
                e["_x"], e["_y"] = x, y
                P.append(e)
    haspos = set()
    for e in P:
        if e["positional_any"]:
            haspos.add(e["Gar_cluster"]); haspos.add(e["Mac_cluster"])
    cand = []
    for e in P:
        x, y = e.pop("_x"), e.pop("_y"); base = None
        if e["B_and_C"] and e["A_support"]:
            px = proj[x.cluster_id]; ki = ("in", id(x.members), id(px["C1_flank"]), x.chrom, x.start, x.end, y.chrom, y.start, y.end, p.direct)
            if ki not in memo:
                only = set(x.members)
                pts = [(a, b) for a, c2, b in _inside(ev.P["C1"]["Gar"], x.chrom, x.start, x.end, only) if c2 == y.chrom and y.start - p.direct <= b <= y.end + p.direct]
                fl = [(a, b) for a, c2, b in px["C1_flank"] if c2 == y.chrom and y.start - 2e6 <= b <= y.end + 2e6]
                rin = spearman([a for a, _ in pts], [b for _, b in pts]) if len(pts) >= 4 else float("nan")
                rfl = spearman([a for a, _ in fl], [b for _, b in fl]) if len(fl) >= 4 else float("nan")
                rin, rfl = (round(rin, 2) if rin == rin else None), (round(rfl, 2) if rfl == rfl else None)   # W32 judges the rounded values
                memo[ki] = (len(pts), rin, rfl, x.members, px["C1_flank"])
            npts, rin, rfl = memo[ki][:3]
            pts = range(npts)
            e.update(n_members_projected=npts, internal_rho=rin, flank_rho=rfl)
            sgn = lambda v: (v > 0) - (v < 0)
            rearr = len(pts) >= p.min_internal and rin is not None and rfl is not None and (abs(rin) < p.rho_cut or sgn(rin) != sgn(rfl))
            base = "syntenic counterpart with internal rearrangement" if rearr else "concordant counterpart"
        elif e["positional_any"]:
            if e["B_and_C"]:
                why = "position by B and C, members share < 50% orthogroups"
            elif e["B_support"]:
                why = "collinearity (B) only" + ("" if e["A_support"] else "; orthology < 0.5")
            else:
                why = "DNA (C) only" + ("" if e["A_support"] else "; orthology < 0.5")
            base = "unresolved: " + why
        elif e["A_support"] and e["Gar_cluster"] not in haspos and e["Mac_cluster"] not in haspos:
            projected = any(proj[c][l]["ivs"] for c in (e["Gar_cluster"], e["Mac_cluster"]) for l in ("B", "C1"))
            base = "relocated candidate" if projected else "unresolved: no positional anchors for either cluster; orthology only"
        e["base_class"] = base
        if base is not None:
            cand.append(e)
    ng, nm = collections.Counter(), collections.Counter()
    for e in cand:
        e["consensus_position"] = bool(e["B_and_C"] and e["A_support"])
        if e["consensus_position"]:
            ng[e["Gar_cluster"]] += 1; nm[e["Mac_cluster"]] += 1
    for e in cand:
        if not e["consensus_position"]:
            e["class"] = e["base_class"].split(":")[0]
        else:
            e["class"] = "one-to-many" if ng[e["Gar_cluster"]] > 1 or nm[e["Mac_cluster"]] > 1 else e["base_class"]
            e["n_Mac_partners_of_Gar"], e["n_Gar_partners_of_Mac"] = ng[e["Gar_cluster"]], nm[e["Mac_cluster"]]
    summ = dict(n_clusters=len(clusters), n_pairs_scored=len(P), n_pairs_classed=len(cand),
                classes=dict(collections.Counter(e["class"] for e in cand)), params=asdict(p))
    return (P if keep_all else cand), summ


def consensus_pairs(pairs):
    return {(e["Gar_cluster"], e["Mac_cluster"]) for e in pairs if e.get("consensus_position")}


def positional_pairs(pairs):
    return {(e["Gar_cluster"], e["Mac_cluster"]) for e in pairs if e.get("positional_any") and e.get("base_class")}

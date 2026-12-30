"""correspondence: positional correspondence of the clusters of two genomes (rule M126 of W32 step 03 with its constants as parameters) and
its controls: in-silico relocation / identity swap (C016, POS-), shuffled partners (C017, NEG-), parameter grid side by side (S009).
Port of lane WL12 / L20 F-C05 (package fc05_controls; lane WL142 MS25).

    python -B hogweave_cli.py family correspondence --clusters RUN/clusters.tsv --haplotypes Gar,Mac --anchors-b B.tsv --anchors-c1 C1.tsv \
        --orthogroups OG.tsv --kmer-pairs K.tsv --tol 1000000 --near 10 --shuffles 20 --plants --out CORR

Evidence lines per cluster pair (cluster X of genome A, cluster Y of genome B, same unit), unchanged from the lane:
  A   composition: share of members whose orthogroup occurs in the other cluster (both directions); never positional.
  B   collinearity: anchors in the flanks; each cluster edge = median target of the `near` anchors nearest the edge on their dominant
      target contig (share >= dominance); support when Y lies within tol of the projected interval AND within `nearby` of the closest
      same-unit cluster, in either direction.
  C1  the same edge rule on whole-genome-alignment projections of the non-member genes (members of the slot's unit excluded).
  C2  a declared flank k-mer counterpart (coordinates of the two clusters).
Classes: concordant counterpart | syntenic counterpart with internal rearrangement | one-to-many | relocated candidate | unresolved (reason).
Controls on the given evidence (reference-side checks, not validation): C016 relocation of the B-side cluster of concordant pairs to another
contig and along its contig at declared distances, and identity exchange of two clusters of one unit; C017 identities of the B-side clusters
shuffled among positions (within contig and genome-wide). Verdict per cell alone: POS- passes at rate >= 0.80, NEG- at <= 0.05 (lane rule);
a move shorter than the tolerance is 'not judged'. Wilson 95 % intervals.
Genomes are declared (--haplotypes A,B); units are the cluster table's unit column: nothing assumes that a unit is a family.
Reviewer-proof defaults (PORT_RULES 11): every parameter setting of the grid side by side; scope line; sampling of shuffles and plants
(unit, n, rule, seed); dependency class of the B and C1 lines (declared, default unknown); unresolved pairs counted beside classed ones;
locus confounders of the clusters, class raw and stratified. Coordinates 0-based half-open (anchors: positions on the contig, 0-based)."""
import bisect
import collections
import math
import random

from . import contract as K
from . import portcommon as PC

__version__ = "0.1.0 (fc05_controls, L20 F-C05, 30 Nov 2026)"
CLASSES = ["concordant counterpart", "syntenic counterpart with internal rearrangement", "one-to-many", "relocated candidate", "unresolved"]
POS_MIN, NEG_MAX = 0.80, 0.05
INF = float("inf")
DEPENDENCY = ("independent", "shared", "partial", "circular", "unknown")


class Params:
    FIELDS = ("flank", "near", "dominance", "tol", "nearby", "a_cut", "direct", "min_internal", "rho_cut")

    def __init__(self, flank=1_000_000, near=10, dominance=0.5, tol=1_000_000, nearby=100_000, a_cut=0.5, direct=50_000, min_internal=4, rho_cut=0.5):
        self.flank, self.near, self.dominance, self.tol, self.nearby = flank, near, dominance, tol, nearby
        self.a_cut, self.direct, self.min_internal, self.rho_cut = a_cut, direct, min_internal, rho_cut

    def proj_key(self):
        return (self.flank, self.near, self.dominance)

    def label(self):
        return "tol %d; near %d; nearby %s; a_cut %g; flank %d; dominance %g" % (self.tol, self.near, "off" if self.nearby is None else self.nearby, self.a_cut, self.flank, self.dominance)


class Cluster:
    def __init__(self, cluster_id, group, hap, chrom, start, end, members=(), n_members=0, is_largest=False, slot_group="", slot_id=""):
        self.cluster_id, self.group, self.hap, self.chrom = cluster_id, group, hap, chrom
        self.start, self.end, self.members = int(start), int(end), tuple(members)
        self.n_members = int(n_members or len(self.members))
        self.is_largest = is_largest
        self.slot_group = slot_group or group
        self.slot_id = slot_id or cluster_id


class Points:
    """point pairs of one direction: source (contig, pos) -> target (contig, pos) [, id of the source gene]"""

    def __init__(self, rows):
        d = collections.defaultdict(list)
        for r in rows:
            d[r[0]].append((r[1], r[2], r[3], r[4] if len(r) > 4 else None))
        self.by = {}
        for ch, v in d.items():
            v.sort(key=lambda x: (x[0], str(x[1]), x[2], str(x[3])))        # one source position twice: by its target, not by the line order
            self.by[ch] = ([x[0] for x in v], [x[1] for x in v], [x[2] for x in v], [x[3] for x in v])
        self.n = sum(len(v[0]) for v in self.by.values())


def median(v):
    v = sorted(v)
    n = len(v)
    return float(v[n // 2]) if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2.0


def _ranks(v):
    o = sorted(range(len(v)), key=lambda i: v[i])
    r, i = [0.0] * len(v), 0
    while i < len(o):
        j = i
        while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]:
            j += 1
        for k in range(i, j + 1):
            r[o[k]] = (i + j) / 2.0 + 1
        i = j + 1
    return r


def spearman(x, y):
    if len(x) < 2:
        return float("nan")
    a, b = _ranks(x), _ranks(y)
    ma, mb = sum(a) / len(a), sum(b) / len(b)
    sa, sb = sum((u - ma) ** 2 for u in a), sum((u - mb) ** 2 for u in b)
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
    idx.sort(key=lambda i: abs(p1[i] - ref))
    idx = idx[:p.near]
    tc, nd = collections.Counter(c2[i] for i in idx).most_common(1)[0]
    if nd < p.dominance * len(idx):
        return dict(n=len(idx), ndom=nd, chrom=None)
    return dict(n=len(idx), ndom=nd, chrom=tc, pos=median([p2[i] for i in idx if c2[i] == tc]))


def _flank(P, ch, lo, hi, excl, p):
    if ch not in P.by:
        return []
    p1, c2, p2, gid = P.by[ch]
    out = []
    for a, b in ((bisect.bisect_left(p1, lo - p.flank), bisect.bisect_left(p1, lo)), (bisect.bisect_right(p1, hi), bisect.bisect_right(p1, hi + p.flank))):
        out += [(p1[i], c2[i], p2[i]) for i in range(a, b) if gid[i] is None or gid[i] not in excl]
    return out


def _inside(P, ch, lo, hi, only):
    if ch not in P.by:
        return []
    p1, c2, p2, gid = P.by[ch]
    return [(p1[i], c2[i], p2[i]) for i in range(bisect.bisect_left(p1, lo), bisect.bisect_right(p1, hi)) if gid[i] is not None and gid[i] in only]


class Evidence:
    """B and C1 point sets per source genome ({hap: Points}), orthogroup of every member ({hap: {member: group}}), members of every unit
    and genome (flank exclusion of C1), declared C2 pairs ((contigA, s, e), (contigB, s, e), unit or '')"""

    def __init__(self, B, C1, og_of, members_of=None, kmer_pairs=()):
        self.P = {"B": B, "C1": C1}
        self.og_of = og_of
        self.members_of = members_of or {}
        self.kmer = collections.defaultdict(list)
        for g, m, grp in kmer_pairs:
            self.kmer[g[0]].append((int(g[1]), int(g[2]), m[0], int(m[1]), int(m[2]), grp))
        self._proj, self._memo = {}, {}

    def projection(self, c, p, fallback=()):
        k = (c.hap, c.chrom, c.start, c.end, c.slot_group, p.proj_key())
        d = self._proj.get(k)
        if d is None:
            excl = self.members_of.get((c.slot_group, c.hap)) or set(fallback)
            d = {}
            for line in ("B", "C1"):
                P = self.P[line].get(c.hap) or Points([])
                ex = excl if line == "C1" else ()
                L, R = _edge(P, c.chrom, c.start, c.end, "L", ex, p), _edge(P, c.chrom, c.start, c.end, "R", ex, p)
                if L and L.get("chrom") and R and R.get("chrom") and L["chrom"] == R["chrom"] and abs(L["pos"] - R["pos"]) <= max(2e6, 2 * (c.end - c.start)):
                    ivs = [(L["chrom"], min(L["pos"], R["pos"]), max(L["pos"], R["pos"]))]
                else:
                    ivs = [(e["chrom"], e["pos"], e["pos"]) for e in (L, R) if e and e.get("chrom")]
                d[line] = dict(L=L, R=R, ivs=ivs, n_anchor=sum(e["n"] for e in (L, R) if e))
            d["C1_flank"] = _flank(self.P["C1"].get(c.hap) or Points([]), c.chrom, c.start, c.end, excl, p)
            self._proj[k] = d
        return d

    def c2(self, x, y):
        for s, e, mc, ms, me, grp in self.kmer.get(x.chrom, ()):
            if s < x.end and e > x.start and mc == y.chrom and ms < y.end and me > y.start and (not grp or grp == x.group):
                return True
        return False


def _dist(ivs, c):
    ds = [max(0, a - c.end, c.start - b) for ch, a, b in ivs if ch == c.chrom]
    return min(ds) if ds else None


def _og_share(a, b):
    A = [o for o in a if o]
    B = set(o for o in b if o)
    return (sum(o in B for o in A) / len(A)) if A else float("nan")


def match(clusters, ev, haps, p=None, keep_all=False):
    """-> (pairs, summary): one dict per same-unit A x B cluster pair that gets a class (all pairs with keep_all). Rule M126 unchanged."""
    p = p or Params()
    hA, hB = haps
    other = {hA: hB, hB: hA}
    by = collections.defaultdict(lambda: {hA: [], hB: []})
    for c in clusters:
        by[c.group][c.hap].append(c)
    fallback = collections.defaultdict(set)
    for c in clusters:
        fallback[(c.slot_group, c.hap)].update(c.members)
    proj = {c.cluster_id: ev.projection(c, p, fallback.get((c.slot_group, c.hap), ())) for c in clusters}
    dmin = {}
    for c in clusters:
        oth = by[c.group][other[c.hap]]
        for line in ("B", "C1"):
            ds = [d for d in (_dist(proj[c.cluster_id][line]["ivs"], y) for y in oth) if d is not None]
            dmin[(c.cluster_id, line)] = min(ds) if ds else None

    def sup(cid, line, d):
        m = dmin[(cid, line)]
        return d is not None and d <= p.tol and m is not None and (p.nearby is None or d <= m + p.nearby)
    P = []
    for g in sorted(by):
        for x in by[g][hA]:
            for y in by[g][hB]:
                px, py = proj[x.cluster_id], proj[y.cluster_id]
                ox, oy = [ev.og_of.get(x.hap, {}).get(m) for m in x.members], [ev.og_of.get(y.hap, {}).get(m) for m in y.members]
                a1, a2 = _og_share(ox, oy), _og_share(oy, ox)
                amax = max([a for a in (a1, a2) if a == a], default=float("nan"))
                e = dict(unit_id=g, cluster_A=x.cluster_id, cluster_B=y.cluster_id, A_AtoB=a1, A_BtoA=a2, A_support=bool(amax == amax and amax >= p.a_cut),
                         A_members_A=len(ox), A_members_A_without_orthogroup=sum(1 for o in ox if not o), A_members_B=len(oy),
                         A_members_B_without_orthogroup=sum(1 for o in oy if not o))
                e["_A_ok"] = any(ox) and any(oy)                   # composition is assessed only when both clusters have a member with an orthogroup
                for line in ("B", "C1"):
                    e["_%s_ok" % line] = bool(px[line]["ivs"] or py[line]["ivs"])
                for line in ("B", "C1"):
                    dG, dM = _dist(px[line]["ivs"], y), _dist(py[line]["ivs"], x)
                    e[line + "_dist_AtoB"], e[line + "_dist_BtoA"] = dG, dM
                    e[line + "_support"] = bool(sup(x.cluster_id, line, dG) or sup(y.cluster_id, line, dM))
                e["C2_support"] = ev.c2(x, y)
                e["C_support"] = e["C1_support"] or e["C2_support"]
                e["positional_any"] = e["B_support"] or e["C_support"]
                e["B_and_C"] = e["B_support"] and e["C_support"]
                e["_x"], e["_y"] = x, y
                P.append(e)
    no_c = not any(q.n for q in ev.P["C1"].values()) and not ev.kmer       # no C line declared at all

    def orth(e):
        return "" if e["A_support"] else ("; orthology < %g" % p.a_cut if e["_A_ok"] else "; orthology not assessed: a cluster has no member with an orthogroup")
    haspos = set()
    for e in P:
        if e["positional_any"]:
            haspos.update((e["cluster_A"], e["cluster_B"]))
    cand = []
    for e in P:
        x, y = e.pop("_x"), e.pop("_y")
        base = None
        e.update(n_members_projected="", internal_rho="", flank_rho="")
        if e["B_and_C"] and e["A_support"]:
            px = proj[x.cluster_id]
            only = set(x.members) | {m.split(":", 1)[-1] for m in x.members}
            pts = [(a, b) for a, c2, b in _inside(ev.P["C1"].get(hA) or Points([]), x.chrom, x.start, x.end, only) if c2 == y.chrom and y.start - p.direct <= b <= y.end + p.direct]
            fl = [(a, b) for a, c2, b in px["C1_flank"] if c2 == y.chrom and y.start - 2e6 <= b <= y.end + 2e6]
            rin = spearman([a for a, _ in pts], [b for _, b in pts]) if len(pts) >= 4 else float("nan")
            rfl = spearman([a for a, _ in fl], [b for _, b in fl]) if len(fl) >= 4 else float("nan")
            rin, rfl = (round(rin, 2) if rin == rin else None), (round(rfl, 2) if rfl == rfl else None)    # the lane judges the rounded values
            e.update(n_members_projected=len(pts), internal_rho=rin, flank_rho=rfl)

            def sgn(v):
                return (v > 0) - (v < 0)
            rearr = len(pts) >= p.min_internal and rin is not None and rfl is not None and (abs(rin) < p.rho_cut or sgn(rin) != sgn(rfl))
            base = "syntenic counterpart with internal rearrangement" if rearr else "concordant counterpart"
        elif e["positional_any"]:
            if e["B_and_C"]:
                why = ("position by B and C, members share < %g orthogroups" % p.a_cut) if e["_A_ok"] else "position by B and C" + orth(e)
            elif e["B_support"]:
                why = "collinearity (B) only" + ("; C not assessed: no alignment projection or k-mer pair given" if no_c else "") + orth(e)
            else:
                why = "DNA (C) only" + orth(e)
            base = "unresolved: " + why
        elif e["A_support"] and e["cluster_A"] not in haspos and e["cluster_B"] not in haspos:
            projected = any(proj[c][l]["ivs"] for c in (e["cluster_A"], e["cluster_B"]) for l in ("B", "C1"))
            base = "relocated candidate" if projected else "unresolved: no positional anchors for either cluster; orthology only"
        e["base_class"] = base
        if base is not None:
            cand.append(e)
    na, nb = collections.Counter(), collections.Counter()
    for e in cand:
        e["consensus_position"] = bool(e["B_and_C"] and e["A_support"])
        if e["consensus_position"]:
            na[e["cluster_A"]] += 1
            nb[e["cluster_B"]] += 1
    for e in cand:
        e["n_B_partners_of_A"], e["n_A_partners_of_B"] = (na[e["cluster_A"]], nb[e["cluster_B"]]) if e["consensus_position"] else ("", "")
        if not e["consensus_position"]:
            e["class"] = e["base_class"].split(":")[0]
        else:
            e["class"] = "one-to-many" if na[e["cluster_A"]] > 1 or nb[e["cluster_B"]] > 1 else e["base_class"]
    for e in P:
        e.setdefault("class", "")
        e.setdefault("consensus_position", False)
    summ = dict(n_clusters=len(clusters), n_pairs_scored=len(P), n_pairs_classed=len(cand), classes=dict(collections.Counter(e["class"] for e in cand)))
    return (P if keep_all else cand), summ


# --------------------------------------------------------------------------------------------- controls (fc05_controls.controls)
def wilson(k, n, z=1.96):
    if n == 0:
        return (float("nan"), float("nan"))
    ph = k / n
    d = 1 + z * z / n
    c = ph + z * z / (2 * n)
    h = z * math.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n))
    return (max(0.0, (c - h) / d), min(1.0, (c + h) / d))


def crow(control, cell, kind, n, k, p, expected, judged=True, note="", extra=None):
    rate = k / n if n else float("nan")
    lo, hi = wilson(k, n)
    if not judged or n == 0:
        verdict = "not judged"
    elif kind == "POS-":
        verdict = "PASS" if rate >= POS_MIN else "FAIL"
    else:
        verdict = "PASS" if rate <= NEG_MAX else "FAIL"
    r = dict(setting=p.label(), control=control, cell=kind + cell, n=n, observed=k, rate=round(rate, 4) if n else "", ci95_lo=round(lo, 4) if n else "",
             ci95_hi=round(hi, 4) if n else "", expected=expected, verdict=verdict, note=note)
    r.update(extra or {})
    return r


CONTROL_COLS = ["setting", "control", "cell", "n", "observed", "rate", "ci95_lo", "ci95_hi", "expected", "verdict", "B", "unshuffled", "shuffle_mean",
                "shuffle_sd", "shuffle_min", "shuffle_max", "perm_P", "note"]


def judged_reloc(d, p):
    if d >= 2 * p.tol and d > 0:
        return True, ""
    return False, ("move <= tolerance: the rule cannot separate it from the homologous position" if d <= p.tol else "transition zone (tolerance < move < 2 x tolerance)")


class SlotModel:
    """the same rule under many identity-to-position assignments of the B-side clusters (distances do not depend on the identity)"""

    def __init__(self, clusters, ev, haps, p):
        hA, hB = haps
        self.gar = [c for c in clusters if c.hap == hA]
        self.mac = [c for c in clusters if c.hap == hB]
        fb = collections.defaultdict(set)
        for c in clusters:
            fb[(c.slot_group, c.hap)].update(c.members)
        PG = [ev.projection(c, p, fb.get((c.slot_group, c.hap), ())) for c in self.gar]
        PM = [ev.projection(c, p, fb.get((c.slot_group, c.hap), ())) for c in self.mac]

        def nz(d):
            return INF if d is None else d
        self.dG = {l: [[nz(_dist(PG[i][l]["ivs"], s)) for s in self.mac] for i in range(len(self.gar))] for l in ("B", "C1")}
        self.dM = {l: [[nz(_dist(PM[j][l]["ivs"], x)) for x in self.gar] for j in range(len(self.mac))] for l in ("B", "C1")}
        self.c2 = [[ev.c2(x, s) for s in self.mac] for x in self.gar]
        OG_G = [[ev.og_of.get(c.hap, {}).get(g) for g in c.members] for c in self.gar]
        OG_M = [[ev.og_of.get(c.hap, {}).get(g) for g in c.members] for c in self.mac]
        self.groups = collections.defaultdict(lambda: ([], []))
        for i, c in enumerate(self.gar):
            self.groups[c.group][0].append(i)
        for j, c in enumerate(self.mac):
            self.groups[c.group][1].append(j)
        self.A = {}
        for g, (X, J) in self.groups.items():
            for i in X:
                for j in J:
                    a = [v for v in (_og_share(OG_G[i], OG_M[j]), _og_share(OG_M[j], OG_G[i])) if v == v]
                    self.A[(i, j)] = max(a) if a else float("nan")
        self.pools = collections.defaultdict(list)
        for j, c in enumerate(self.mac):
            self.pools[c.chrom].append(j)

    def evaluate(self, slot_of, p):
        out, nb = set(), INF if p.nearby is None else p.nearby
        for g, (X, J) in self.groups.items():
            if not X or not J:
                continue
            S = [slot_of[j] for j in J]
            mG = {l: {i: min(self.dG[l][i][s] for s in S) for i in X} for l in ("B", "C1")}
            mM = {l: {s: min(self.dM[l][s][i] for i in X) for s in S} for l in ("B", "C1")}
            for i in X:
                for j, s in zip(J, S):
                    a = self.A[(i, j)]
                    if not (a == a and a >= p.a_cut):
                        continue
                    sp = {}
                    for l in ("B", "C1"):
                        dg, dm = self.dG[l][i][s], self.dM[l][s][i]
                        sp[l] = (dg <= p.tol and dg <= mG[l][i] + nb) or (dm <= p.tol and dm <= mM[l][s] + nb)
                    if sp["B"] and (sp["C1"] or self.c2[i][s]):
                        out.add((i, j, s))
        return out

    def slot_dist(self, a, b):
        x, y = self.mac[a], self.mac[b]
        return max(0, x.start - y.end, y.start - x.end) if x.chrom == y.chrom else INF

    def shuffle(self, rnd, within_chrom=True):
        slot_of = list(range(len(self.mac)))
        for v in (self.pools.values() if within_chrom else [list(range(len(self.mac)))]):
            w = v[:]
            rnd.shuffle(w)
            for ident, s in zip(v, w):
                slot_of[ident] = s
        return slot_of


def _msd(v):
    m = sum(v) / len(v)
    return m, (math.sqrt(sum((x - m) ** 2 for x in v) / (len(v) - 1)) if len(v) > 1 else 0.0)


def c017_shuffles(M, p, B, seed):
    """identities of the B-side clusters shuffled among positions; reference = the unshuffled consensus calls"""
    rows = []
    base = M.evaluate(list(range(len(M.mac))), p)
    ref = {(i, s) for i, j, s in base}
    refs_of = collections.defaultdict(list)
    for i, s in ref:
        refs_of[i].append(s)
    obs = len({i for i, j, s in base})
    n_gar = len(M.gar)
    for name, within in (("within_contig", True), ("genome_wide", False)):
        rnd = random.Random(seed + (0 if within else 1))
        matched, newv, where = [], [], collections.Counter()
        for _ in range(B):
            ev = M.evaluate(M.shuffle(rnd, within), p)
            matched.append(len({i for i, j, s in ev}))
            new = collections.defaultdict(list)
            for i, j, s in ev:
                if (i, s) not in ref:
                    new[i].append(s)
            newv.append(len(new))
            for i, ss in new.items():
                if not refs_of.get(i):
                    where["no_reference_position"] += 1
                    continue
                d = min(M.slot_dist(s, r) for s in ss for r in refs_of[i])
                where["inside_tolerance_of_reference" if d <= p.tol else "beyond_tolerance_of_reference"] += 1
        m, sd = _msd(matched)
        mn, sdn = _msd(newv)
        ge = sum(1 for x in matched if x >= obs)
        pperm = (ge + 1) / (B + 1)
        rows.append(crow("C017", "shuffled_partners_%s_false_match" % name, "NEG-", n_gar * B, sum(newv), p,
                         "<= 0.05 of the A-side clusters get a consensus counterpart at a position that is not their reference position",
                         note="per shuffle: %.1f +- %.1f of %d clusters (range %d-%d)" % (mn, sdn, n_gar, min(newv), max(newv)),
                         extra=dict(B=B, shuffle_mean=round(mn, 2), shuffle_sd=round(sdn, 2), shuffle_min=min(newv), shuffle_max=max(newv))))
        rows.append(crow("C017", "shuffled_partners_%s_matched_vs_unshuffled" % name, "NEG-", n_gar, round(m), p,
                         "unshuffled: %d of %d clusters matched; shuffles fall below it" % (obs, n_gar), judged=False,
                         note="descriptive: shuffles >= unshuffled %d of %d; permutation P = %.4g (floor %.4g)" % (ge, B, pperm, 1 / (B + 1)),
                         extra=dict(B=B, unshuffled=obs, shuffle_mean=round(m, 2), shuffle_sd=round(sd, 2), shuffle_min=min(matched), shuffle_max=max(matched), perm_P=round(pperm, 5))))
        for k in ("inside_tolerance_of_reference", "beyond_tolerance_of_reference", "no_reference_position"):
            rows.append(crow("C017", "shuffled_partners_%s_false_match_%s" % (name, k), "NEG-", n_gar * B, where[k], p, "part of the false-match cell",
                             judged=False, note="breakdown of the false-match cell; the three parts add up to it", extra=dict(B=B)))
    return rows


def contig_lengths(ev, hap):
    """largest anchor position per contig of genome hap (the lane's stand-in for the contig length), or declared lengths"""
    out = {}
    for line in ("C1", "B"):
        P = ev.P[line].get(hap)
        for ch, v in (P.by.items() if P else ()):
            if v[0]:
                out[ch] = max(out.get(ch, 0), v[0][-1])
    return out


def c016_plants(clusters, ev, haps, p, seed, distances, clen, max_per_group=3, max_exchange_per_group=3):
    """in-silico events on the given evidence: relocation of the B-side cluster of a concordant pair (another contig; along the contig at
    each declared distance) and identity exchange of two B-side clusters of one unit; pairs drawn from the default-rule concordant pairs
    without another positional partner, at most max_per_group per unit (seeded)"""
    hA, hB = haps
    by = collections.defaultdict(list)
    for c in clusters:
        by[c.group].append(c)
    base, _ = match(clusters, ev, haps, Params())
    npos = collections.Counter()
    for e in base:
        if e["positional_any"]:
            npos[e["cluster_A"]] += 1
            npos[e["cluster_B"]] += 1
    cid = {c.cluster_id: c for c in clusters}
    eg = collections.defaultdict(list)
    for e in base:
        if e["class"] == "concordant counterpart" and npos[e["cluster_A"]] == 1 and npos[e["cluster_B"]] == 1:
            eg[e["unit_id"]].append(e)
    rsel, elig = random.Random(seed + 5), []
    for g in sorted(eg):
        v = eg[g][:]
        rsel.shuffle(v)
        elig += sorted(v[:max_per_group], key=lambda e: e["cluster_A"])
    chroms = sorted(clen)
    rnd, plan = random.Random(seed), []
    for e in elig:
        y = cid[e["cluster_B"]]
        span = y.end - y.start
        oc = [c for c in chroms if c != y.chrom and clen[c] > span + 200_000]
        if not oc:
            continue
        c = rnd.choice(oc)
        plan.append((e, c, rnd.randint(50_000, clen[c] - span - 50_000), rnd.choice((1, -1))))

    def run(group, y, chrom, lo):
        cs = [c for c in by[group] if c.cluster_id != y.cluster_id]
        cs.append(Cluster(y.cluster_id, y.group, hB, chrom, lo, lo + (y.end - y.start), y.members, y.n_members, y.is_largest, y.group, "planted"))
        return match(cs, ev, haps, p)[0]
    rows = []
    k = sum(any(q["cluster_A"] == e["cluster_A"] and q["cluster_B"] == e["cluster_B"] and q["class"] == "relocated candidate" for q in run(e["unit_id"], cid[e["cluster_B"]], oc, olo))
            for e, oc, olo, _ in plan)
    n_elig = sum(len(v) for v in eg.values())
    rows.append(crow("C016", "relocated_other_contig", "POS-", len(plan), k, p, "pair called relocated candidate",
                     note="in-silico move of the B-side cluster of a concordant pair to a random place on another contig; %d events, at most %d per unit, from %d eligible pairs in %d units" % (
                         len(plan), max_per_group, n_elig, len(eg))))
    for d in distances:
        n = k = 0
        other = collections.Counter()
        for e, oc, olo, dirn in plan:
            y = cid[e["cluster_B"]]
            span, lo = y.end - y.start, None
            for s in (dirn, -dirn):
                cand = y.end + d if s == 1 else y.start - d - span
                if 50_000 <= cand and cand + span <= clen.get(y.chrom, 0) - 50_000:
                    lo = cand
                    break
            if lo is None:
                continue
            pr = run(e["unit_id"], y, y.chrom, lo)
            n += 1
            cl = [q["class"] for q in pr if q["cluster_A"] == e["cluster_A"] and q["cluster_B"] == e["cluster_B"]]
            k += cl == ["relocated candidate"]
            other[cl[0] if cl else "no classed pair"] += 1
        j, why = judged_reloc(d, p)
        rows.append(crow("C016", "relocated_%dkb" % (d // 1000), "POS-", n, k, p, "pair called relocated candidate", judged=j,
                         note="; ".join(x for x in (why, "classes got: " + ", ".join("%s %d" % cm for cm in other.most_common())) if x)))
    n = k = ncons = 0
    for g in sorted(eg):
        v = eg[g]
        combos = [(x, y) for i, x in enumerate(v) for y in v[i + 1:]]
        random.Random(seed + len(combos)).shuffle(combos)
        for x, y in combos[:max_exchange_per_group]:
            y1, y2 = cid[x["cluster_B"]], cid[y["cluster_B"]]
            cs = [c for c in by[g] if c.cluster_id not in (y1.cluster_id, y2.cluster_id)]
            cs.append(Cluster(y2.cluster_id, g, hB, y1.chrom, y1.start, y1.end, y2.members, y2.n_members, False, y1.slot_group, y1.slot_id))
            cs.append(Cluster(y1.cluster_id, g, hB, y2.chrom, y2.start, y2.end, y1.members, y1.n_members, False, y2.slot_group, y2.slot_id))
            pr = match(cs, ev, haps, p, keep_all=True)[0]
            four = {(q["cluster_A"], q["cluster_B"]) for q in pr if q["B_and_C"] and q["cluster_A"] in (x["cluster_A"], y["cluster_A"]) and q["cluster_B"] in (y1.cluster_id, y2.cluster_id)}
            want = {(x["cluster_A"], y2.cluster_id), (y["cluster_A"], y1.cluster_id)}
            n += 1
            k += four == want
            ncons += sum(1 for q in pr if (q["cluster_A"], q["cluster_B"]) in want and q["A_support"])
    rows.append(crow("C016", "swap_identities_positions_followed", "POS-", n, k, p,
                     "after exchanging the identities of two B-side clusters of one unit, B and C support exactly the two pairs by position",
                     note="up to %d exchanges per unit; %d of %d exchanged pairs keep the orthogroup share (consensus)" % (max_exchange_per_group, ncons, 2 * n)))
    return rows, len(plan)


# --------------------------------------------------------------------------------------------- inputs and command
def display_states(e, kmer_given):
    """support columns for the table: yes / no only where the line was assessed"""
    r = dict(e)
    na = {"A": "not assessed: no member with an orthogroup in one of the clusters", "B": "not assessed: no anchor projects either cluster",
          "C1": "not assessed: no anchor projects either cluster"}
    ok = {k: e["_%s_ok" % k] for k in na}
    for k, why in na.items():
        if not ok[k]:
            r[k + "_support"] = why
    if not ok["A"]:
        r["A_AtoB"] = r["A_BtoA"] = na["A"]
    if not kmer_given:
        r["C2_support"] = "not assessed: no --kmer-pairs"
    ok_c = ok["C1"] or kmer_given
    if not e["C_support"] and not ok_c:
        r["C_support"] = "not assessed"
    if not e["positional_any"] and not (ok["B"] or ok_c):
        r["positional_any"] = "not assessed"
    if not e["B_and_C"] and not (ok["B"] and ok_c):
        r["B_and_C"] = "not assessed"
    return r


def read_points(path, haps, symmetric, all_haps, drop, what):
    """TSV: src_hap, src_contig, src_pos, tgt_contig, tgt_pos [, gene_id] -> {hap: Points}; symmetric adds every row reversed"""
    rows, cols, _, _ = K.read_tsv(path, with_meta=True)
    need = ["src_hap", "src_contig", "src_pos", "tgt_contig", "tgt_pos"]
    miss = [c for c in need if c not in cols]
    if miss:
        raise PC.PortError("%s: anchor table without %s" % (path, ", ".join(miss)))
    PC.need_rows(rows, path, "anchor table")
    PC.known({r["src_hap"] for r in rows}, all_haps, "haplotype (src_hap) of the anchor table", "the cluster table")
    d = collections.defaultdict(list)
    for r in rows:
        h = r["src_hap"]
        if h not in haps:
            drop.add(what, "%s %s:%s" % (h, r["src_contig"], r["src_pos"]), "haplotype not compared")
            continue
        d[h].append((r["src_contig"], int(float(r["src_pos"])), r["tgt_contig"], int(float(r["tgt_pos"])), r.get("gene_id") or None))
        if symmetric:
            o = haps[1] if h == haps[0] else haps[0]
            d[o].append((r["tgt_contig"], int(float(r["tgt_pos"])), r["src_contig"], int(float(r["src_pos"])), None))
    if not d:
        raise PC.PortError("%s: no anchor of %s" % (path, " or ".join(haps)))
    return {h: Points(d.get(h, [])) for h in haps}


def _grid(text, cast, what):
    out = []
    for x in str(text).split(","):
        x = x.strip()
        if not x:
            continue
        if x.lower() == "off" and what == "--nearby":
            out.append(None)
            continue
        try:
            out.append(cast(x))
        except ValueError:
            raise PC.PortError("%s: %r is not a number" % (what, x))
    if not out:
        raise PC.PortError("%s: empty grid" % what)
    return out


def cmd_correspondence(a):
    from . import family as F
    try:
        haps = tuple(x.strip() for x in a.haplotypes.split(",") if x.strip())
        if len(haps) != 2 or haps[0] == haps[1]:
            raise PC.PortError("--haplotypes needs two different genome names A,B (cluster_A from A, cluster_B from B)")
        if a.dependency_b_c1 not in DEPENDENCY:
            raise PC.PortError("--dependency-b-c1 must be one of %s" % ", ".join(DEPENDENCY))
        rows, cols, prov, com = K.read_tsv(a.clusters, with_meta=True)
        base = F.stated_base(a.clusters, prov, com)
        need = [a.id_col, a.unit_col, a.hap_col, "contig", a.members_col]
        miss = [c for c in need if c not in cols]
        if miss:
            raise PC.PortError("%s: cluster table without %s" % (a.clusters, ", ".join(miss)))
        PC.need_rows(rows, a.clusters, "cluster table")
        PC.option_range(a, ["shuffles", "flank"], 0)
        PC.option_range(a, ["dominance"], 0, 1)
        all_haps = {r[a.hap_col] for r in rows}
        PC.known(haps, all_haps, "haplotype of --haplotypes", "column %s of the cluster table" % a.hap_col)
        drop = PC.Dropped()
        if a.filter:
            for f in a.filter:
                k, _, v = f.partition("=")
                PC.known([k], cols, "column of --filter", a.clusters)
                rows = [r for r in rows if r.get(k) == v]
        clusters, seen = [], set()
        for r in rows:
            if r[a.hap_col] not in haps:
                drop.add("cluster table", r[a.id_col], "haplotype not compared")
                continue
            if PC.no_group(r[a.unit_col]):
                drop.add("cluster table", r[a.id_col], "unit is a state text (%s)" % (r[a.unit_col] or "blank"))
                continue
            if r[a.id_col] in seen:
                raise PC.PortError("cluster id %s listed twice" % r[a.id_col])
            seen.add(r[a.id_col])
            s0, e = F.to_half_open(base, r.get("start0", r.get("start")), r["end"])
            mem = [x for x in r[a.members_col].replace(",", ";").split(";") if x]
            if not mem:
                raise PC.PortError("%s: cluster %s has no member" % (a.clusters, r[a.id_col]))
            clusters.append(Cluster(r[a.id_col], r[a.unit_col], r[a.hap_col], r["contig"], s0, e, mem))
        PC.unique([(c.group, m if ":" in m else "%s:%s" % (c.hap, m)) for c in clusters for m in c.members], a.clusters,
                  "copy (unit / copy; one setting per run: --filter)")
        for h in haps:
            if not any(c.hap == h for c in clusters):
                raise PC.PortError("no cluster of %s with a unit in %s%s" % (h, a.clusters, " after --filter" if a.filter else ""))
        best = {}
        for c in clusters:
            k = (c.group, c.hap)
            if k not in best or (-c.n_members, c.chrom, c.start) < (-best[k].n_members, best[k].chrom, best[k].start):
                best[k] = c
        for c in best.values():
            c.is_largest = True
        B = read_points(a.anchors_b, haps, a.anchors_b_symmetric, all_haps, drop, "anchors B")
        C1 = read_points(a.anchors_c1, haps, False, all_haps, drop, "anchors C1") if a.anchors_c1 else {h: Points([]) for h in haps}
        og = {h: {} for h in haps}
        if a.orthogroups:
            orows, ocols, _, _ = K.read_tsv(a.orthogroups, with_meta=True)
            if "copy_id" not in ocols or a.orthogroup_col not in ocols:
                raise PC.PortError("%s: orthogroup table needs copy_id and %s" % (a.orthogroups, a.orthogroup_col))
            PC.need_rows(orows, a.orthogroups, "orthogroup table")
            PC.unique([r["copy_id"] for r in orows], a.orthogroups, "copy (one orthogroup per copy)")
            for r in orows:
                h = r["copy_id"].split(":", 1)[0]
                if h in og and not PC.no_group(r[a.orthogroup_col]):
                    og[h][r["copy_id"]] = r[a.orthogroup_col]
        members_of = collections.defaultdict(set)
        if a.unit_members:
            for r in K.read_tsv(a.unit_members):
                h = r["copy_id"].split(":", 1)[0]
                members_of[(r["unit_id"], h)].update((r["copy_id"], r["copy_id"].split(":", 1)[-1]))
        km = []
        if a.kmer_pairs:
            for r in K.read_tsv(a.kmer_pairs):
                km.append(((r["a_contig"], r["a_start0"], r["a_end"]), (r["b_contig"], r["b_start0"], r["b_end"]), r.get("unit_id", "")))
        tols, nears = _grid(a.tol, int, "--tol"), _grid(a.near, int, "--near")
        nearbys, acuts = _grid(a.nearby, int, "--nearby"), _grid(a.a_cut, float, "--a-cut")
        dists = _grid(a.reloc_distances, int, "--reloc-distances") if a.plants else []
        declared, dcols = PC.declared_confounders(a.confounders)
    except (PC.PortError, F.FamilyError, OSError, ValueError, KeyError) as e:
        return F._fail(e)
    for c in clusters:                                       # member ids are copy ids <hap>:<record id>; a bare record id gets its prefix
        c.members = tuple(m if ":" in m else "%s:%s" % (c.hap, m) for m in c.members)
    ev = Evidence(B, C1, og, dict(members_of), km)
    if not members_of:
        for c in clusters:
            ev.members_of.setdefault((c.group, c.hap), set()).update(set(c.members) | {m.split(":", 1)[-1] for m in c.members})
    settings = [Params(tol=t, near=n, nearby=nb, a_cut=ac, flank=a.flank, dominance=a.dominance) for n in nears for t in tols for nb in nearbys for ac in acuts]
    pairs_out, summ_rows, ctrl, per_cluster, few = [], [], [], {}, []
    base_cls = None
    clen = contig_lengths(ev, haps[1])
    for i, p in enumerate(settings):
        pairs, s = match(clusters, ev, haps, p, keep_all=True)
        cls = {(e["cluster_A"], e["cluster_B"]): e["class"] for e in pairs if e["class"]}
        if base_cls is None:
            base_cls = cls
        for e in pairs:
            pairs_out.append(dict(display_states(e, bool(km)), setting=p.label(), dependency_B_C1=a.dependency_b_c1))
        cons = {(e["cluster_A"], e["cluster_B"]) for e in pairs if e["consensus_position"]}
        both = [g for g in {c.group for c in clusters} if (g, haps[0]) in best and (g, haps[1]) in best]
        r = dict(setting=p.label(), n_pairs_scored=s["n_pairs_scored"], n_pairs_classed=s["n_pairs_classed"],
                 n_pairs_unclassed=s["n_pairs_scored"] - s["n_pairs_classed"], n_consensus_pairs=len(cons),
                 clusters_A=sum(1 for c in clusters if c.hap == haps[0]), clusters_A_with_consensus=len({x for x, _ in cons}),
                 clusters_B=sum(1 for c in clusters if c.hap == haps[1]), clusters_B_with_consensus=len({y for _, y in cons}),
                 largest_to_largest=sum((best[(g, haps[0])].cluster_id, best[(g, haps[1])].cluster_id) in cons for g in both), units_with_clusters_on_both=len(both))
        for k in CLASSES:
            r[k] = s["classes"].get(k, 0)
        keys = set(cls) | set(base_cls)
        r["pairs_class_differs_from_first_setting"] = sum(cls.get(k) != base_cls.get(k) for k in keys)
        summ_rows.append(r)
        if i == 0:
            for c in clusters:
                got = sorted({e["class"] for e in pairs if e["class"] and c.cluster_id in (e["cluster_A"], e["cluster_B"])})
                per_cluster[c.cluster_id] = dict(cluster_id=c.cluster_id, unit_id=c.group, haplotype=c.hap, contig=c.chrom, start0=c.start, end=c.end,
                                                 n_members=c.n_members, outcome="+".join(got) if got else "no classed pair")
        if a.shuffles:
            ctrl += c017_shuffles(SlotModel(clusters, ev, haps, p), p, a.shuffles, a.seed)
            few = few or PC.draw_notes("correspondence C017, permutation P", a.shuffles, 1, corrected=False)      # one number of shuffles for every setting
        if a.plants:
            ctrl += c016_plants(clusters, ev, haps, p, a.seed, dists, clen)[0]
    crows = list(per_cluster.values())
    for r in crows:
        r["n_members_conf"] = r["n_members"]
    conf = PC.attach_confounders(crows, PC.context_from_args(a, crows), declared, dcols)
    strat = PC.raw_and_stratified(crows, "haplotype", "outcome", conf + ["n_members_conf"], a.confounder_bins, resolved=lambda r: r["outcome"] != "no classed pair")
    assoc = PC.association(crows, "outcome", conf + ["n_members_conf"])
    params = dict(haplotypes=haps, tol=tols, near=nears, nearby=a.nearby, a_cut=acuts, flank=a.flank, dominance=a.dominance, shuffles=a.shuffles, plants=a.plants,
                  reloc_distances=dists, seed=a.seed, dependency_b_c1=a.dependency_b_c1, version=__version__)
    inputs = [a.clusters, a.anchors_b] + [x for x in (a.anchors_c1, a.orthogroups, a.unit_members, a.kmer_pairs, a.confounders, a.sampling) if x]
    S = F.Step(a.out, "correspondence", a.guard_config, False, inputs, params)
    S.ask(sorted({m for c in clusters for m in c.members if ":" in m}))
    n_mem = sum(len(c.members) for c in clusters)
    n_without = sum(1 for c in clusters for m in c.members if m not in og[c.hap])
    head = PC.standard_header(set(haps), a, dcols, [
        "every setting of the grid side by side (%d settings); the first setting is the reference of 'pairs_class_differs_from_first_setting'; no setting is chosen" % len(settings),
        "dependency of the evidence lines: B and C1 = %s (declared with --dependency-b-c1; 'unknown' when not declared); A (orthogroups) is never positional; C2 = declared k-mer pairs" % a.dependency_b_c1,
        ("composition (A): %d of %d cluster members have no orthogroup (state texts count as none); a share is over the members that have one (columns A_members_*_without_orthogroup); "
         "a pair with a cluster without any is 'not assessed', never below the cut" % (n_without, n_mem)) if a.orthogroups else
        "composition (A): not assessed, no orthogroup table; no pair can be a counterpart by the consensus rule (B and C and A)",
        drop.line(),
        "unresolved: pairs scored without a class are counted beside the classed ones (n_pairs_unclassed); 'unresolved: <reason>' pairs keep the reason in base_class",
        ("C017 sampling: unit = B-side cluster identity; identities shuffled among the B-side positions (within contig; genome-wide); B = %d shuffles per setting; seed %d / %d" % (a.shuffles, a.seed, a.seed + 1))
        if a.shuffles else "C017: not run (--shuffles 0)",
        ("C016 sampling: unit = concordant pair of the default rule with one positional partner; at most 3 per unit (seeded draw, seed %d + 5); relocation to a random place of another contig (seed %d) and along the contig at %s bp; at most 3 identity exchanges per unit"
         % (a.seed, a.seed, ",".join(map(str, dists)))) if a.plants else "C016: not run (no --plants)",
        "verdict per cell alone: POS- passes at rate >= %.2f, NEG- at <= %.2f (lane rule); 'not judged' = outside what the rule can resolve; Wilson 95 %% intervals" % (POS_MIN, NEG_MAX)])
    pcols = ["setting", "unit_id", "cluster_A", "cluster_B", "A_AtoB", "A_BtoA", "A_support", "A_members_A", "A_members_A_without_orthogroup", "A_members_B",
             "A_members_B_without_orthogroup", "B_dist_AtoB", "B_dist_BtoA", "B_support", "C1_dist_AtoB", "C1_dist_BtoA",
             "C1_support", "C2_support", "C_support", "positional_any", "B_and_C", "n_members_projected", "internal_rho", "flank_rho", "base_class", "consensus_position",
             "n_B_partners_of_A", "n_A_partners_of_B", "class", "dependency_B_C1"]
    S.write("correspondence_pairs.tsv", pairs_out, pcols, head)
    S.write("correspondence_settings.tsv", summ_rows, list(summ_rows[0].keys()), head)
    S.write("correspondence_controls.tsv", ctrl, CONTROL_COLS, head + few + ([] if ctrl else ["no control run (--shuffles 0, no --plants)"]))
    S.write("correspondence_clusters.tsv", crows, ["cluster_id", "unit_id", "haplotype", "contig", "start0", "end", "n_members", "outcome"] + conf, head + ["outcome at the first setting"])
    S.write("correspondence_stratified.tsv", strat, PC.RS_COLS, head + ["outcome per cluster at the first setting, raw and within every stratum of every confounder"])
    S.write("correspondence_confounder_association.tsv", assoc, PC.ASSOC_COLS, head)
    drop.write(S, "correspondence", head)
    S.finish()
    print("correspondence: %d clusters; %d settings; %d control rows" % (len(clusters), len(settings), len(ctrl)))
    return 0


def add_commands(sub, common):
    s = common(sub.add_parser("correspondence", help="positional correspondence of the clusters of two genomes (rule M126) with C016 / C017 controls over a parameter grid (port of L20)"))
    s.add_argument("--clusters", required=True, help="cluster table (cluster_id, unit_id, haplotype, contig, start0|start, end, members) with a stated coordinate base")
    s.add_argument("--haplotypes", required=True, help="A,B: the two genomes compared")
    s.add_argument("--id-col", default="cluster_id")
    s.add_argument("--unit-col", default="unit_id")
    s.add_argument("--hap-col", default="haplotype")
    s.add_argument("--members-col", default="members")
    s.add_argument("--filter", action="append", help="COL=VALUE: keep only these rows of the cluster table (e.g. delta_r_max=2)")
    s.add_argument("--anchors-b", required=True, help="collinearity anchors: src_hap, src_contig, src_pos, tgt_contig, tgt_pos [, gene_id]")
    s.add_argument("--anchors-b-symmetric", action="store_true", help="each B row also serves the reverse direction (one anchor table for both genomes)")
    s.add_argument("--anchors-c1", default="", help="whole-genome-alignment projections of genes, same columns, gene_id = copy or record id")
    s.add_argument("--orthogroups", default="", help="copy_id + orthogroup column (composition line A)")
    s.add_argument("--orthogroup-col", default="orthogroup")
    s.add_argument("--unit-members", default="", help="unit_id, copy_id of every member of a unit (excluded from the C1 flank); default: the cluster members")
    s.add_argument("--kmer-pairs", default="", help="C2: a_contig, a_start0, a_end, b_contig, b_start0, b_end [, unit_id]")
    s.add_argument("--tol", default="1000000", help="positional tolerance grid (comma list; every value written)")
    s.add_argument("--near", default="10", help="grid of anchors nearest the edge")
    s.add_argument("--nearby", default="100000", help="grid of closest-cluster margins ('off' switches the rule off)")
    s.add_argument("--a-cut", default="0.5", help="grid of orthogroup shares for composition support")
    s.add_argument("--flank", type=int, default=1_000_000)
    s.add_argument("--dominance", type=float, default=0.5)
    s.add_argument("--dependency-b-c1", default="unknown", help="dependency class of the B and C1 lines: %s" % " / ".join(DEPENDENCY))
    s.add_argument("--shuffles", type=int, default=20, help="C017 shuffles per setting (0 = none; the lane used 200)")
    s.add_argument("--plants", action="store_true", help="C016 in-silico relocations and identity exchanges")
    s.add_argument("--reloc-distances", default="100000,500000,2000000,5000000", help="distances of the moves along the contig (bp)")
    s.add_argument("--seed", type=int, default=20261130)
    PC.add_context_args(s)
    s.set_defaults(func=cmd_correspondence, guarded_by_step=True)
    return [s]

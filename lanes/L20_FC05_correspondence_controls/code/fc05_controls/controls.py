"""fc05_controls.controls - C016 (planted relocation / swap, POS-), C017 (shuffled partners, NEG-), S009 (tolerance sweep).

Every cell is reported alone: called / tested, Wilson 95% interval. Verdict rule (lane rule): a POS- cell passes at
>= 0.80, a NEG- category at <= 0.05. Cells that the rule cannot resolve by construction (a move shorter than the
tolerance) are shown with verdict 'not judged' and the reason. Standard library only."""
import math, random, collections
from dataclasses import replace
from .matcher import Params, Cluster, match, _dist, _og_share, OTHER
from . import fixtures as FX

POS_MIN, NEG_MAX = 0.80, 0.05
INF = float("inf")


def wilson(k, n, z=1.96):
    if n == 0:
        return (float("nan"), float("nan"))
    ph = k / n; d = 1 + z * z / n; c = ph + z * z / (2 * n); h = z * math.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n))
    return (max(0.0, (c - h) / d), min(1.0, (c + h) / d))


def row(dataset, control, cell, kind, n, k, p, expected, judged=True, note="", extra=None):
    rate = k / n if n else float("nan"); lo, hi = wilson(k, n)
    if not judged or n == 0:
        verdict = "not judged"
    elif kind == "POS-":
        verdict = "PASS" if rate >= POS_MIN else "FAIL"
    else:
        verdict = "PASS" if rate <= NEG_MAX else "FAIL"
    r = dict(dataset=dataset, control=control, cell=kind + cell, n=n, observed=k, rate=round(rate, 4) if n else "", ci95_lo=round(lo, 4) if n else "",
             ci95_hi=round(hi, 4) if n else "", expected=expected, verdict=verdict, tol=p.tol, near=p.near, nearby="off" if p.nearby is None else p.nearby,
             a_cut=p.a_cut, note=note)
    r.update(extra or {})
    return r


# ------------------------------------------------------------------------------------------------ fixtures
def make_genomes(n, seed0=20261130, spec=FX.FixtureSpec()):
    """n fixture genomes; a seed whose random layout finds no free site is replaced by seed + 1,000,000 (recorded)"""
    out = []
    for i in range(n):
        s = seed0 + i
        for _ in range(20):
            try:
                out.append(FX.make_genome(s, spec)); break
            except RuntimeError:
                s += 1_000_000
        else:
            raise RuntimeError("fixture generation failed 20 times")
    return out


def score_genome(G, p):
    """-> per planted family: scenario, expected set, set got (tags + class), recovered"""
    pairs, _ = match(G.clusters, G.evidence, p)
    got = {}
    for e in pairs:
        got.setdefault(e["group"], set()).add((G.tag[e["Gar_cluster"]], G.tag[e["Mac_cluster"]], e["class"]))
    out = []
    for t in G.truth:
        if t["fam"] in G.invalid:
            continue
        g = got.get(t["fam"], set())
        out.append(dict(seed=G.seed, fam=t["fam"], scenario=t["scenario"], expected=set(t["expected"]), got=g, recovered=g == set(t["expected"])))
    return out, pairs


def judged_reloc(scenario, p):
    """a move along the chromosome is a POS- cell only when it is clearly beyond the tolerance (d >= 2 x tol); d <= tol is
    below the resolution of the rule by construction; between the two the edge projection decides (transition)"""
    d = int(scenario.split("_")[1][:-2]) * 1000
    if d >= 2 * p.tol and d > 0:
        return True, ""
    return False, ("move <= tolerance: the rule cannot separate it from the homologous position" if d <= p.tol else "transition zone (tolerance < move < 2 x tolerance)")


def c016_fixture(genomes, p, dataset="fixture"):
    rows = []; res = []
    for G in genomes:
        res += score_genome(G, p)[0]
    by = collections.defaultdict(list)
    for r in res:
        by[r["scenario"]].append(r)
    for sc in FX.SCENARIOS:
        v = by.get(sc, []); k = sum(r["recovered"] for r in v)
        exp = "; ".join(sorted({f"{a}~{b}: {c}" for r in v[:1] for a, b, c in r["expected"]})) or "no classed pair"
        wrong = collections.Counter("; ".join(sorted(f"{a}~{b}: {c}" for a, b, c in r["got"])) or "no classed pair" for r in v if not r["recovered"])
        note = "not as expected: " + " | ".join(f"{n} x [{w}]" for w, n in wrong.most_common(3)) if wrong else ""
        if sc.startswith("NEG_"):
            rows.append(row(dataset, "C016", sc[4:] + "_any_classed_pair", "NEG-", len(v), len(v) - k, p, "no classed pair", note=note))
        elif sc.startswith("relocated_") and sc != "relocated_other_chrom":
            j, why = judged_reloc(sc, p)
            rows.append(row(dataset, "C016", sc, "POS-", len(v), k, p, exp, judged=j, note="; ".join(x for x in (why, note) if x)))
        else:
            rows.append(row(dataset, "C016", sc, "POS-", len(v), k, p, exp, note=note))
    return rows


def c016_fixture_components(genomes, p, dataset="fixture"):
    """the same plants read through the L08 API: component shape per scenario (consensus edges), composition never matches"""
    from . import graphio
    want = {"concordant": ("matched", "1:1"), "one_to_many": ("matched", "1:n"), "relocated_other_chrom": ("unresolved", None),
            "rank_swap": ("matched", "1:1"), "adjacent_pair": ("matched", "1:1"), "internal_rearrangement": ("matched", "1:1"),
            "content_swap": ("matched", "1:1")}
    cnt = collections.defaultdict(lambda: [0, 0]); comp_only = [0, 0]; nedges = collections.Counter()
    for G in genomes:
        pairs, _ = match(G.clusters, G.evidence, p)
        g, vid, lid, comps, n = graphio.to_graph(G.clusters, pairs, edges="consensus")
        nedges.update(n)
        sc_of = {t["fam"]: t["scenario"] for t in G.truth if t["fam"] not in G.invalid}
        fam_ok = collections.defaultdict(lambda: True)
        for c in G.clusters:
            sc = sc_of.get(c.group)
            if sc not in want or c.hap != "Gar":
                continue
            state, cm = graphio.component_of(g, lid[c.cluster_id])
            shape = cm["shape"] if cm else None
            if (state, shape) != want[sc]:
                fam_ok[c.group] = False
            else:
                fam_ok[c.group] = fam_ok[c.group] and True
        for fam, sc in sc_of.items():
            if sc in want:
                cnt[sc][0] += 1; cnt[sc][1] += bool(fam_ok[fam])
        for e in pairs:                                   # pairs with composition support and no positional line: never in a component
            if e["A_support"] and not e["positional_any"]:
                comp_only[0] += 1
                sa, ca = graphio.component_of(g, lid[e["Gar_cluster"]]); sb, cb = graphio.component_of(g, lid[e["Mac_cluster"]])
                same = ca is not None and cb is not None and ca is cb
                has_edge = bool(g.edges_of("locus_shared_composition", src=min(lid[e["Gar_cluster"]], lid[e["Mac_cluster"]]), dst=max(lid[e["Gar_cluster"]], lid[e["Mac_cluster"]])))
                comp_only[1] += bool(same or not has_edge)
    rows = [row(dataset, "C016", f"L08_component_{sc}", "POS-", n, k, p, f"Gar locus state {want[sc][0]}" + (f", component shape Gar:Mac {want[sc][1]}" if want[sc][1] else ", no component"),
                note="read through gfcgraph add_locus_matches + build_components (consensus edges)") for sc, (n, k) in sorted(cnt.items())]
    rows.append(row(dataset, "C017", "composition_only_pair_in_one_component", "NEG-", comp_only[0], comp_only[1], p,
                    "0: a pair with shared orthogroups and no positional line is never joined (dispatch rule)", note="called = joined in one component, or composition edge missing"))
    return rows


def permute_identities(clusters, rnd, within_chrom=True):
    """Mac cluster identities (id, group, members) are moved to other Mac positions; the positions and the number of
    clusters per chromosome stay. within_chrom: only among the positions of the same chromosome."""
    mac = [c for c in clusters if c.hap == "Mac"]; pools = collections.defaultdict(list)
    for i, c in enumerate(mac):
        pools[c.chrom if within_chrom else "all"].append(i)
    src = list(range(len(mac)))
    for v in pools.values():
        w = v[:]; rnd.shuffle(w)
        for a, b in zip(v, w):
            src[a] = b                                    # position a receives identity b
    out = [c for c in clusters if c.hap == "Gar"]
    for a, c in enumerate(mac):
        d = mac[src[a]]
        out.append(Cluster(d.cluster_id, d.group, "Mac", c.chrom, c.start, c.end, d.members, d.n_members, d.is_largest, c.slot_group, c.slot_id))
    return out


class SlotModel:
    """fast evaluation of the same rule under many identity-to-position assignments (shuffles): the distances between
    every Gar cluster's projection and every Mac position (and back) do not depend on which identity sits there."""
    def __init__(self, clusters, ev, p):
        self.gar = [c for c in clusters if c.hap == "Gar"]; self.mac = [c for c in clusters if c.hap == "Mac"]
        fb = {}
        for c in clusters:
            fb.setdefault((c.slot_group, c.hap), set()).update(c.members)
        pj = lambda c: ev.projection(c, p, fb.get((c.slot_group, c.hap), ()))
        PG = [pj(c) for c in self.gar]; PM = [pj(c) for c in self.mac]
        nz = lambda d: INF if d is None else d
        self.dG = {l: [[nz(_dist(PG[i][l]["ivs"], s)) for s in self.mac] for i in range(len(self.gar))] for l in ("B", "C1")}
        self.dM = {l: [[nz(_dist(PM[j][l]["ivs"], x)) for x in self.gar] for j in range(len(self.mac))] for l in ("B", "C1")}
        self.c2 = [[ev.c2(x, s) for s in self.mac] for x in self.gar]
        og = lambda c: [ev.og_of[c.hap].get(g) for g in c.members]
        OG_G = [og(c) for c in self.gar]; OG_M = [og(c) for c in self.mac]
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
        """slot_of[j] = index of the Mac position where identity j sits -> set of consensus (Gar index, identity j, position)"""
        out = set(); nb = INF if p.nearby is None else p.nearby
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
                    sup = {}
                    for l in ("B", "C1"):
                        dg, dm = self.dG[l][i][s], self.dM[l][s][i]
                        sup[l] = (dg <= p.tol and dg <= mG[l][i] + nb) or (dm <= p.tol and dm <= mM[l][s] + nb)
                    if sup["B"] and (sup["C1"] or self.c2[i][s]):
                        out.add((i, j, s))
        return out

    def slot_dist(self, a, b):
        """edge-to-edge distance between two Mac positions (inf on different chromosomes)"""
        x, y = self.mac[a], self.mac[b]
        return max(0, x.start - y.end, y.start - x.end) if x.chrom == y.chrom else INF

    def shuffle(self, rnd, within_chrom=True):
        slot_of = list(range(len(self.mac)))
        pools = self.pools.values() if within_chrom else [list(range(len(self.mac)))]
        for v in pools:
            w = v[:]; rnd.shuffle(w)
            for ident, s in zip(v, w):
                slot_of[ident] = s
        return slot_of


def slot_model(owner, clusters, ev, p):
    """SlotModel cached on `owner` per (flank, near, dominance): the distances do not depend on tol / nearby / a_cut"""
    c = owner.__dict__.setdefault("_slot_models", {})
    if p.proj_key() not in c:
        c[p.proj_key()] = SlotModel(clusters, ev, p)
    return c[p.proj_key()]


def _msd(v):
    m = sum(v) / len(v)
    return m, (math.sqrt(sum((x - m) ** 2 for x in v) / (len(v) - 1)) if len(v) > 1 else 0.0)


def c017_shuffles(models, p, B, seed, dataset, truth_pairs=None):
    """models = [SlotModel] (one per fixture genome, or one for the real data). Reference positions of a Gar cluster =
    truth_pairs[k] if given (fixture: planted homologous positions), else the unshuffled consensus calls.
    Per shuffle type: (a) Gar clusters with a consensus call at a position that is not one of their reference positions
    = false match; (b) all Gar clusters with a consensus call, against the unshuffled count (excess, permutation P)."""
    rows = []
    for name, within in (("within_chromosome", True), ("genome_wide", False)):
        rnd = random.Random(seed + (0 if within else 1)); tot_n = 0; tot_new = 0; obs = 0; matched = []; newv = []
        where = collections.Counter()                     # false matches by distance between the called position and the reference position
        for b in range(B):
            mb = 0; nw = 0
            for k, M in enumerate(models):
                ident = list(range(len(M.mac)))
                if b == 0:
                    base = M.evaluate(ident, p); M._base = base
                    M._ref = (truth_pairs[k] if truth_pairs is not None else {(i, s) for i, j, s in base})
                    obs += len({i for i, j, s in base})
                    M._refs_of = collections.defaultdict(list)
                    for i, s in M._ref:
                        M._refs_of[i].append(s)
                ev = M.evaluate(M.shuffle(rnd, within), p)
                mb += len({i for i, j, s in ev}); new = {}
                for i, j, s in ev:
                    if (i, s) not in M._ref:
                        new.setdefault(i, []).append(s)
                nw += len(new)
                for i, ss in new.items():
                    refs = M._refs_of.get(i)
                    if not refs:
                        where["no_reference_position"] += 1; continue
                    d = min(M.slot_dist(s, r) for s in ss for r in refs)
                    where["inside_tolerance_of_reference" if d <= p.tol else "beyond_tolerance_of_reference"] += 1
            matched.append(mb); newv.append(nw)
        n_gar = sum(len(M.gar) for M in models)
        tot_n = n_gar * B; tot_new = sum(newv); m, sd = _msd(matched); mn, sdn = _msd(newv)
        ge = sum(1 for x in matched if x >= obs); pperm = (ge + 1) / (B + 1)
        rows.append(row(dataset, "C017", f"shuffled_partners_{name}_false_match", "NEG-", tot_n, tot_new, p,
                        "<= 0.05 of Gar clusters get a consensus counterpart at a position that is not their reference position",
                        note=f"per shuffle: {mn:.1f} +- {sdn:.1f} of {n_gar} Gar clusters (range {min(newv)}-{max(newv)}); B = {B} shuffles",
                        extra=dict(shuffle_mean=round(mn, 2), shuffle_sd=round(sdn, 2), shuffle_min=min(newv), shuffle_max=max(newv), B=B)))
        rows.append(row(dataset, "C017", f"shuffled_partners_{name}_matched_vs_unshuffled", "NEG-", n_gar, round(m), p,
                        f"unshuffled: {obs} of {n_gar} Gar clusters matched; shuffles fall below it", judged=False,
                        note=f"descriptive (a shuffle can put a same-family identity back on the reference position): shuffles {m:.1f} +- {sd:.1f} (range {min(matched)}-{max(matched)}); "
                             f"shuffles >= unshuffled: {ge} of {B}; permutation P (excess of the unshuffled count) = {pperm:.4g} (floor 1 / (B + 1) = {1 / (B + 1):.4g})",
                        extra=dict(unshuffled=obs, shuffle_mean=round(m, 2), shuffle_sd=round(sd, 2), shuffle_min=min(matched), shuffle_max=max(matched), B=B, perm_P=round(pperm, 5))))
        for k, txt in (("inside_tolerance_of_reference", "called position lies within the tolerance of the reference position (a move the rule cannot see by construction)"),
                       ("beyond_tolerance_of_reference", "called position lies beyond the tolerance of the reference position"),
                       ("no_reference_position", "Gar cluster without a reference position")):
            rows.append(row(dataset, "C017", f"shuffled_partners_{name}_false_match_{k}", "NEG-", tot_n, where[k], p, "part of the false-match cell above: " + txt, judged=False,
                            note="breakdown of the false-match cell, descriptive; the three parts add up to it", extra=dict(B=B)))
    return rows


def fixture_truth_slots(G, M):
    """planted positional truth of one fixture genome as (Gar index, Mac position index) pairs"""
    gi = {c.cluster_id: i for i, c in enumerate(M.gar)}; mi = {c.cluster_id: j for j, c in enumerate(M.mac)}
    tg = collections.defaultdict(dict)
    for c in G.clusters:
        tg[(c.group, c.hap)][G.tag[c.cluster_id]] = c.cluster_id
    out = set()
    for t in G.truth:
        if t["scenario"] == "relocated_other_chrom" or t["fam"] in G.invalid:
            continue                                      # moved to another chromosome: no counterpart position. A move ALONG the
                                                          # chromosome stays a reference position here, so that the NEG- cells do not
                                                          # count the short moves (inside the tolerance by design) as false matches
        for a, b, _ in t["expected"]:
            x, y = tg[(t["fam"], "Gar")].get(a), tg[(t["fam"], "Mac")].get(b)
            if x and y:
                out.add((gi[x], mi[y]))
    return out


def c017_fixture(genomes, p, B=20, seed=7, dataset="fixture"):
    models = [slot_model(G, G.clusters, G.evidence, p) for G in genomes]
    truth = [fixture_truth_slots(G, M) for G, M in zip(genomes, models)]
    rows = c017_shuffles(models, p, B, seed, dataset, truth)
    # off-truth same-family pairs of the unshuffled fixture (registry wording: random same-family partners are not called concordant)
    n = k = 0
    for M, T in zip(models, truth):
        base = {(i, s) for i, j, s in M.evaluate(list(range(len(M.mac))), p)}
        for g, (X, J) in M.groups.items():
            for i in X:
                for j in J:
                    if (i, j) not in T:
                        n += 1; k += (i, j) in base
    rows.append(row(dataset, "C017", "same_family_pair_not_planted_called_consensus", "NEG-", n, k, p, "0: a same-family cluster pair that was not planted at one position gets no consensus position"))
    return rows


def c017_fixture_targets_shuffled(genomes, p, dataset="fixture"):
    n = k = 0
    for G in genomes:
        if not hasattr(G, "_shuffled_ev"):                # built once per genome; its projections are cached per anchor count
            G._shuffled_ev = FX.shuffled_target_evidence(G, G.seed + 99)
        ev = G._shuffled_ev
        pairs, _ = match(G.clusters, ev, p)
        hit = {e["Gar_cluster"] for e in pairs if e.get("consensus_position")}
        gar = [c for c in G.clusters if c.hap == "Gar"]; n += len(gar); k += len(hit)
    return [row(dataset, "C017", "point_targets_shuffled_consensus_call", "NEG-", n, k, p, "0: without collinearity / alignment signal no Gar cluster gets a consensus counterpart")]


# ------------------------------------------------------------------------------------------------ real inputs (in-silico plants)
def _chrom_len(ev, hap):
    return {ch: v[0][-1] for ch, v in ev.P["C1"][hap].by.items() if v[0]}


def real_plants(clusters, ev, p, seed=20261130, p_ref=Params(), max_per_group=3, max_exchange_per_group=3):
    """Planted events on the REAL evidence, one event per run of the rule (reference-side check: the evidence is real, the
    event is made in silico by giving a Mac cluster other coordinates). Events are drawn from the pairs that the rule of
    record (p_ref, defaults) calls 'concordant counterpart' and that have no other positional partner; at most
    `max_per_group` pairs per family (seeded draw), so that a few large families do not carry the cell."""
    by = collections.defaultdict(list)
    for c in clusters:
        by[c.group].append(c)
    base, _ = match(clusters, ev, p_ref)
    npos = collections.Counter()
    for e in base:
        if e["positional_any"]:
            npos[e["Gar_cluster"]] += 1; npos[e["Mac_cluster"]] += 1
    cid = {c.cluster_id: c for c in clusters}
    elig_all = [e for e in base if e["class"] == "concordant counterpart" and npos[e["Gar_cluster"]] == 1 and npos[e["Mac_cluster"]] == 1]
    eg = collections.defaultdict(list)
    for e in elig_all:
        eg[e["group"]].append(e)
    rsel = random.Random(seed + 5); elig = []
    for g in sorted(eg):
        v = eg[g][:]; rsel.shuffle(v); elig += sorted(v[:max_per_group], key=lambda e: e["Gar_cluster"])
    clen = _chrom_len(ev, "Mac"); chroms = sorted(clen)
    rows = []; rnd = random.Random(seed)
    plan = []
    for e in elig:                                        # the same planted coordinates in every sweep cell (drawn once from the seed)
        y = cid[e["Mac_cluster"]]; span = y.end - y.start
        oc = rnd.choice([c for c in chroms if c != y.chrom and clen[c] > span + 200_000]); olo = rnd.randint(50_000, clen[oc] - span - 50_000)
        dirn = rnd.choice((1, -1))
        plan.append((e, oc, olo, dirn))

    def run(group, y, chrom, lo):
        cs = [c for c in by[group] if c.cluster_id != y.cluster_id]
        cs.append(Cluster(y.cluster_id, y.group, "Mac", chrom, lo, lo + (y.end - y.start), y.members, y.n_members, y.is_largest, y.group, "planted"))
        return match(cs, ev, p)[0]

    k = 0
    for e, oc, olo, dirn in plan:
        pr = run(e["group"], cid[e["Mac_cluster"]], oc, olo)
        k += any(q["Gar_cluster"] == e["Gar_cluster"] and q["Mac_cluster"] == e["Mac_cluster"] and q["class"] == "relocated candidate" for q in pr)
    rows.append(row("real", "C016", "relocated_other_chrom", "POS-", len(plan), k, p, "pair called relocated candidate",
                    note=f"in-silico move of the Mac cluster of a concordant pair to a random place on another chromosome; {len(plan)} events = at most {max_per_group} per family, from {len(elig_all)} eligible pairs in {len(eg)} families"))
    for d in FX.RELOC_D:
        n = k = 0; other = collections.Counter()
        for e, oc, olo, dirn in plan:
            y = cid[e["Mac_cluster"]]; span = y.end - y.start; lo = None
            for s in (dirn, -dirn):
                cand = y.end + d if s == 1 else y.start - d - span
                if 50_000 <= cand and cand + span <= clen[y.chrom] - 50_000:
                    lo = cand; break
            if lo is None:
                continue
            pr = run(e["group"], y, y.chrom, lo); n += 1
            cl = [q["class"] for q in pr if q["Gar_cluster"] == e["Gar_cluster"] and q["Mac_cluster"] == e["Mac_cluster"]]
            k += cl == ["relocated candidate"]; other[cl[0] if cl else "no classed pair"] += 1
        sc = f"relocated_{d // 1000}kb"; j, why = judged_reloc(sc, p)
        rows.append(row("real", "C016", sc, "POS-", n, k, p, "pair called relocated candidate", judged=j,
                        note="; ".join(x for x in (why, "classes got: " + ", ".join(f"{c} {m}" for c, m in other.most_common())) if x)))
    # identity exchange between two Mac clusters of one family (planted swap): the positional pairs must follow the positions
    bygrp = eg
    n = k = 0; ncons = 0
    for g in sorted(bygrp):
        v = bygrp[g]; combos = [(a, b) for i, a in enumerate(v) for b in v[i + 1:]]
        rnd2 = random.Random(seed + len(combos)); rnd2.shuffle(combos)
        for a, b in combos[:max_exchange_per_group]:
            y1, y2 = cid[a["Mac_cluster"]], cid[b["Mac_cluster"]]
            cs = [c for c in by[g] if c.cluster_id not in (y1.cluster_id, y2.cluster_id)]
            cs.append(Cluster(y2.cluster_id, g, "Mac", y1.chrom, y1.start, y1.end, y2.members, y2.n_members, False, y1.slot_group, y1.slot_id))
            cs.append(Cluster(y1.cluster_id, g, "Mac", y2.chrom, y2.start, y2.end, y1.members, y1.n_members, False, y2.slot_group, y2.slot_id))
            pr = match(cs, ev, p, keep_all=True)[0]
            four = {(q["Gar_cluster"], q["Mac_cluster"]) for q in pr if q["B_and_C"] and q["Gar_cluster"] in (a["Gar_cluster"], b["Gar_cluster"]) and q["Mac_cluster"] in (y1.cluster_id, y2.cluster_id)}
            want = {(a["Gar_cluster"], y2.cluster_id), (b["Gar_cluster"], y1.cluster_id)}
            n += 1; k += four == want
            ncons += sum(1 for q in pr if (q["Gar_cluster"], q["Mac_cluster"]) in want and q["A_support"])
    rows.append(row("real", "C016", "swap_identities_positions_followed", "POS-", n, k, p, "after exchanging the identities of two Mac clusters of one family, B and C support exactly the two pairs by position",
                    note=f"in-silico exchange, up to {max_exchange_per_group} cluster pairs per family; {ncons} of {2 * n} exchanged pairs keep orthogroup share >= a_cut (consensus), the others become unresolved by the rule"))
    return rows, len(elig)

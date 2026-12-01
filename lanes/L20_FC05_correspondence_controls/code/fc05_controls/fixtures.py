"""fc05_controls.fixtures - synthetic two-haplotype genomes with PLANTED cluster relations (truth table of C016).

One fixture genome = `n_chrom` chromosomes per haplotype. The Mac haplotype is the Gar haplotype seen through a known map
(chromosome renamed, two inversions per chromosome). Background genes carry collinearity anchors (B line) and
whole-genome-alignment projections (C1 line) with drop-out and wrong-target noise. Family clusters are planted from an
"ancestral" member list per site; each haplotype keeps a subset. Clusters are then CALLED from the members with the M047
gap rule (>= 3 members, gap <= 500 kb), so the fixture enters the matcher through the same cluster-table shape as real data.

Fixture constants (FixtureSpec) are properties of the fixture, not estimates of the genome, except p_B and p_C1, which are
the real anchors-per-gene ratios of the W32 inputs (20,428 anchors and 23,387 projections for 24,335 Gar genes). The C2
(k-mer) line is not simulated: on fixtures C = C1.

Scenario -> expected classed pairs under the M126 rule AS WRITTEN (card M126, W32 step 03):
  concordant              one cluster per haplotype at the homologous position            -> concordant counterpart
  one_to_many             Mac lost the middle members: two Mac clusters, one Gar cluster   -> 2 x one-to-many
  relocated_other_chrom   Mac cluster on another chromosome, nothing at the homologous site -> relocated candidate
  relocated_<d>           Mac cluster moved by d along the chromosome (edge to edge)        -> relocated candidate
                          (judged only when d is beyond the tolerance: below it the rule cannot see a move)
  rank_swap               large Gar + small Mac at site 1, small Gar + large Mac at site 2  -> 2 x concordant, by position
  adjacent_pair           two same-family clusters 0.6-0.9 Mb apart in both haplotypes      -> 2 x concordant, no one-to-many
  internal_rearrangement  member order inverted inside the Mac cluster, flanks unchanged     -> syntenic counterpart with internal rearrangement
  content_swap            the orthogroup content of two sites exchanged in Mac              -> 2 x unresolved (position without orthology)
  NEG_elsewhere_other_og  same family label on another chromosome, other orthogroup          -> no classed pair
"""
import random
from dataclasses import dataclass
from .matcher import Cluster, Points, Evidence

RELOC_D = (300_000, 750_000, 1_500_000, 3_000_000, 6_000_000)
SCENARIOS = (["concordant", "one_to_many", "relocated_other_chrom"] + [f"relocated_{d // 1000}kb" for d in RELOC_D] +
             ["rank_swap", "adjacent_pair", "internal_rearrangement", "content_swap", "NEG_elsewhere_other_og"])
CONC, REARR, OTM, RELOC, UNRES = ("concordant counterpart", "syntenic counterpart with internal rearrangement", "one-to-many",
                                  "relocated candidate", "unresolved")


@dataclass(frozen=True)
class FixtureSpec:
    n_chrom: int = 4
    chrom_len: int = 40_000_000
    gene_spacing: int = 39_000           # mean distance between background genes (real: 960 Mb / 24,335 genes)
    p_B: float = 0.84                    # share of background genes with a collinearity anchor (real ratio)
    p_C1: float = 0.96                   # share with a whole-genome-alignment projection (real ratio)
    wrong_target: float = 0.02           # share of points sent to a random place (fixture assumption)
    dead_flank: float = 0.15             # share of sites with one flank of 1.2 Mb without any point (fixture assumption)
    member_proj: float = 0.9             # share of shared members with a C1 member projection (fixture assumption)
    member_misproj: float = 0.05         # share of member projections sent to another member of the cluster (fixture assumption)
    no_og: float = 0.15                  # share of members without an orthogroup (fixture assumption)
    per_scenario: int = 3                # families per scenario in one genome
    gap_bp: int = 500_000                # M047
    min_members: int = 3                 # M047


class Genome:
    pass


def _call_clusters(members, spec):
    """M047 gap rule on (fam, hap) member lists -> Cluster list, ids ranked by size like W32 step 03"""
    out = []
    by = {}
    for m in members:
        by.setdefault((m["fam"], m["hap"]), []).append(m)
    for (fam, hap), ms in sorted(by.items()):
        runs = []; chroms = {}
        for m in ms:
            chroms.setdefault(m["chrom"], []).append(m)
        for ch in sorted(chroms):
            v = sorted(chroms[ch], key=lambda m: m["start"]); cur = [v[0]]; mx = v[0]["end"]
            for m in v[1:]:
                if m["start"] - mx > spec.gap_bp:
                    runs.append(cur); cur = []
                cur.append(m); mx = max(mx, m["end"])
            runs.append(cur)
        runs = [r for r in runs if len(r) >= spec.min_members]
        runs.sort(key=lambda r: (-len(r), r[0]["chrom"], r[0]["start"]))
        for i, r in enumerate(runs, 1):
            sites = sorted({m["site"] for m in r})
            c = Cluster(f"{fam}_{hap}_C{i:02d}", fam, hap, r[0]["chrom"], min(m["start"] for m in r), max(m["end"] for m in r),
                        tuple(m["gid"] for m in r), len(r), i == 1)
            c.sites = sites
            out.append(c)
    return out


def make_genome(seed, spec=FixtureSpec(), scenarios=SCENARIOS):
    rnd = random.Random(seed); G = Genome(); G.seed = seed; G.spec = spec
    n = spec.n_chrom; perm = list(range(n)); rnd.shuffle(perm)
    inv = {}
    for i in range(n):                                   # two inversions per chromosome, non-overlapping
        a = rnd.randint(2_000_000, 12_000_000); b = a + rnd.randint(2_000_000, 8_000_000)
        c = rnd.randint(b + 1_000_000, spec.chrom_len - 10_000_000); d = c + rnd.randint(2_000_000, 8_000_000)
        inv[i] = [(a, b), (c, d)]
    breaks = {i: [x for ab in inv[i] for x in ab] for i in range(n)}

    def f(i, pos):                                       # Gar (chrom index, pos) -> Mac (chrom name, pos)
        for a, b in inv[i]:
            if a <= pos <= b:
                pos = a + b - pos; break
        return f"M{perm[i] + 1}", pos

    def finv_chrom(mname):
        return perm.index(int(mname[1:]) - 1)

    def clear(i, lo, hi, pad=100_000):                   # the span holds no inversion breakpoint
        return lo > 50_000 and hi < spec.chrom_len - 50_000 and not any(lo - pad <= x <= hi + pad for x in breaks[i])

    used = []                                            # (hap, chrom name, lo, hi) of planted spans

    def free(hap, ch, lo, hi, pad=300_000):
        return not any(h == hap and c == ch and lo - pad <= b and hi + pad >= a for h, c, a, b in used)

    def site(span, extra_ok=None):
        for _ in range(5000):
            i = rnd.randrange(n); lo = rnd.randint(60_000, spec.chrom_len - span - 60_000); hi = lo + span
            mc, a = f(i, lo); _, b = f(i, hi); mlo, mhi = min(a, b), max(a, b)
            if clear(i, lo, hi) and free("Gar", f"G{i + 1}", lo, hi) and free("Mac", mc, mlo, mhi) and (extra_ok is None or extra_ok(i, lo, hi)):
                return i, lo
        raise RuntimeError("fixture: no free site")

    members, mproj, truth, dead = [], [], [], []
    fam_n = [0]

    def layout(k, lo_gap, hi_gap):
        pos = [0]
        for _ in range(k - 1):
            pos.append(pos[-1] + rnd.randint(lo_gap, hi_gap))
        return pos

    def plant(fam, tag, i, lo, offs, keep_g, keep_m, og, mac_at=None, reverse=False):
        """ancestral members at Gar (i, lo + offs); Mac copy at the mapped position, or at mac_at = (mac chrom, lo) for a move"""
        span = offs[-1] + 2000
        used.append(("Gar", f"G{i + 1}", lo, lo + span))
        mpos = {}
        for k, o in enumerate(offs):
            if mac_at is None:
                kk = len(offs) - 1 - k if reverse else k
                mc, p = f(i, lo + offs[kk] + 1000)
            else:
                mc, p = mac_at[0], mac_at[1] + o + 1000
            mpos[k] = (mc, p)
        ms = [p for _, p in mpos.values()]; used.append(("Mac", mpos[0][0], min(ms) - 1000, max(ms) + 1000))
        gp = {}
        for k, o in enumerate(offs):
            o_k = og[k] if rnd.random() >= spec.no_og else None
            if k in keep_g:
                gid = f"{fam}.{tag}.g{k}"; members.append(dict(fam=fam, hap="Gar", chrom=f"G{i + 1}", start=lo + o, end=lo + o + 2000, gid=gid, og=o_k, site=tag)); gp[k] = gid
            if k in keep_m:
                mc, p = mpos[k]
                members.append(dict(fam=fam, hap="Mac", chrom=mc, start=p - 1000, end=p + 1000, gid=f"{fam}.{tag}.m{k}", og=o_k, site=tag))
        shared = [k for k in offs_idx(offs) if k in keep_g and k in keep_m]
        for k in shared:
            if rnd.random() < spec.member_proj:
                t = k if rnd.random() >= spec.member_misproj else rnd.choice(shared)
                mproj.append(("Gar", f"G{i + 1}", lo + offs[k] + 1000, mpos[t][0], mpos[t][1], gp[k]))
                mproj.append(("Mac", mpos[k][0], mpos[k][1], f"G{i + 1}", lo + offs[t] + 1000, f"{fam}.{tag}.m{k}"))
        if rnd.random() < spec.dead_flank:
            dead.append((i, lo - 1_200_000, lo) if rnd.random() < 0.5 else (i, lo + span, lo + span + 1_200_000))

    def offs_idx(offs):
        return range(len(offs))

    def subset(k, lo_frac=0.6, must=3):
        m = max(must, int(round(k * rnd.uniform(lo_frac, 1.0))))
        return set(rnd.sample(range(k), min(k, m)))

    def other_site(span, i0):
        """a free position on a Mac chromosome that is not the homologue of Gar chromosome i0"""
        for _ in range(5000):
            j = rnd.choice([x for x in range(n) if x != i0]); lo = rnd.randint(60_000, spec.chrom_len - span - 60_000)
            mc = f"M{perm[j] + 1}"
            if free("Mac", mc, lo, lo + span):
                return mc, lo
        raise RuntimeError("fixture: no free Mac site")

    order = [s for s in scenarios for _ in range(spec.per_scenario)]
    rnd.shuffle(order)
    for sc in order:
        fam_n[0] += 1; fam = f"F{fam_n[0]:03d}"; og1, og2 = fam + ".ogA", fam + ".ogB"; exp = []
        if sc == "concordant":
            k = rnd.randint(4, 12); offs = layout(k, 8_000, 60_000); i, lo = site(offs[-1] + 2000)
            plant(fam, "a", i, lo, offs, subset(k), subset(k), [og1] * k); exp = [("a", "a", CONC)]
        elif sc == "one_to_many":
            k = rnd.randint(10, 14); offs = layout(k, 90_000, 130_000); i, lo = site(offs[-1] + 2000)
            mid = k // 2; drop = set()
            for w in range(1, k):                        # drop middle members until the Mac gap exceeds the cluster rule
                drop = set(range(mid - (w // 2), mid - (w // 2) + w))
                left, right = max(x for x in range(k) if x < min(drop)), min(x for x in range(k) if x > max(drop))
                if offs[right] - offs[left] - 2000 > spec.gap_bp + 50_000:
                    break
            plant(fam, "a", i, lo, offs, set(range(k)), set(range(k)) - drop, [og1] * k); exp = [("a", "a#1", OTM), ("a", "a#2", OTM)]
        elif sc == "relocated_other_chrom":
            k = rnd.randint(4, 12); offs = layout(k, 8_000, 60_000); i, lo = site(offs[-1] + 2000)
            mac_at = other_site(offs[-1] + 2000, i)
            plant(fam, "a", i, lo, offs, subset(k), subset(k), [og1] * k, mac_at=mac_at); exp = [("a", "a", RELOC)]
        elif sc.startswith("relocated_"):
            d = int(sc.split("_")[1][:-2]) * 1000; k = rnd.randint(4, 12); offs = layout(k, 8_000, 60_000); span = offs[-1] + 2000
            ok = lambda i, lo, hi: clear(i, lo - 300_000, hi + d + span + 300_000)       # the move stays inside one collinear block
            i, lo = site(span, ok); mc, a = f(i, lo); _, b = f(i, lo + span)
            a2, b2 = f(i, lo + span + d)[1], f(i, lo + span + d + span)[1]               # mapped target span, d beyond the homologous span
            mac_lo = min(a2, b2)
            if not free("Mac", mc, mac_lo, mac_lo + span, pad=0):
                raise RuntimeError("fixture: relocation target not free")
            plant(fam, "a", i, lo, offs, subset(k), subset(k), [og1] * k, mac_at=(mc, mac_lo)); exp = [("a", "a", RELOC)]
        elif sc == "rank_swap":
            k = 12; o1 = layout(k, 8_000, 60_000); o2 = layout(k, 8_000, 60_000)
            i1, lo1 = site(o1[-1] + 2000); big = lambda: set(rnd.sample(range(k), rnd.randint(8, 11))); small = lambda: set(rnd.sample(range(k), rnd.randint(3, 5)))
            plant(fam, "a", i1, lo1, o1, big(), small(), [og1] * k)
            i2, lo2 = site(o2[-1] + 2000)
            plant(fam, "b", i2, lo2, o2, small(), big(), [og1] * k); exp = [("a", "a", CONC), ("b", "b", CONC)]
        elif sc == "adjacent_pair":
            k1, k2 = rnd.randint(4, 9), rnd.randint(4, 9); o1 = layout(k1, 8_000, 50_000); gap = rnd.randint(600_000, 900_000)
            o2 = [o1[-1] + 2000 + gap + x for x in layout(k2, 8_000, 50_000)]
            i, lo = site(o2[-1] + 2000)
            plant(fam, "a", i, lo, o1, subset(k1), subset(k1), [og1] * k1)
            plant(fam, "b", i, lo + o2[0], [x - o2[0] for x in o2], subset(k2), subset(k2), [og1] * k2); exp = [("a", "a", CONC), ("b", "b", CONC)]
        elif sc == "internal_rearrangement":
            k = rnd.randint(8, 12); offs = layout(k, 8_000, 60_000); i, lo = site(offs[-1] + 2000)
            kg = subset(k, 0.85, 7); plant(fam, "a", i, lo, offs, kg, set(kg), [og1] * k, reverse=True); exp = [("a", "a", REARR)]
        elif sc == "content_swap":
            k1, k2 = rnd.randint(4, 10), rnd.randint(4, 10); o1 = layout(k1, 8_000, 60_000); o2 = layout(k2, 8_000, 60_000)
            i1, lo1 = site(o1[-1] + 2000); s1 = subset(k1); plant(fam, "a", i1, lo1, o1, s1, set(), [og1] * k1)
            i2, lo2 = site(o2[-1] + 2000); s2 = subset(k2); plant(fam, "b", i2, lo2, o2, s2, set(), [og2] * k2)
            for tag, i, lo, offs, og in (("a", i1, lo1, o1, og2), ("b", i2, lo2, o2, og1)):   # Mac members at each site carry the OTHER site's orthogroup
                for kk in subset(len(offs)):
                    mc, p = f(i, lo + offs[kk] + 1000)
                    members.append(dict(fam=fam, hap="Mac", chrom=mc, start=p - 1000, end=p + 1000, gid=f"{fam}.{tag}.m{kk}", og=og, site=tag))
            exp = [("a", "a", UNRES), ("b", "b", UNRES)]
        elif sc == "NEG_elsewhere_other_og":
            k = rnd.randint(4, 12); offs = layout(k, 8_000, 60_000); i, lo = site(offs[-1] + 2000)
            plant(fam, "a", i, lo, offs, subset(k), set(), [og1] * k)
            mc, mlo = other_site(offs[-1] + 2000, i)
            for kk in subset(k):
                members.append(dict(fam=fam, hap="Mac", chrom=mc, start=mlo + offs[kk], end=mlo + offs[kk] + 2000, gid=f"{fam}.x.m{kk}", og=og2, site="x"))
            used.append(("Mac", mc, mlo, mlo + offs[-1] + 2000)); exp = []
        else:
            raise ValueError(sc)
        truth.append(dict(fam=fam, scenario=sc, expected=exp))

    # background genes and their points (both directions; B is one anchor set read both ways, C1 is drawn per direction)
    def is_dead(i, pos):
        return any(j == i and a <= pos <= b for j, a, b in dead)

    def rand_target(hap):
        return (f"{'M' if hap == 'Gar' else 'G'}{rnd.randrange(n) + 1}", rnd.randint(1, spec.chrom_len))

    B, C1g, C1m = [], [], []
    for i in range(n):
        pos = rnd.randint(1000, spec.gene_spacing)
        k = 0
        while pos < spec.chrom_len - 3000:
            mc, mp = f(i, pos); mp += rnd.randint(-3000, 3000); k += 1
            if not is_dead(i, pos):
                if rnd.random() < spec.p_B:
                    B.append((f"G{i + 1}", pos) + (rand_target("Gar") if rnd.random() < spec.wrong_target else (mc, mp)))
                if rnd.random() < spec.p_C1:
                    C1g.append((f"G{i + 1}", pos) + (rand_target("Gar") if rnd.random() < spec.wrong_target else (mc, mp)) + (f"bg.G{i + 1}.{k}",))
                if rnd.random() < spec.p_C1:
                    C1m.append((mc, mp) + (rand_target("Mac") if rnd.random() < spec.wrong_target else (f"G{i + 1}", pos)) + (f"bg.M.{i}.{k}",))
            pos += max(2000, int(rnd.expovariate(1.0 / spec.gene_spacing)))
    C1g += [(c, p, tc, tp, gid) for hap, c, p, tc, tp, gid in mproj if hap == "Gar"]
    C1m += [(c, p, tc, tp, gid) for hap, c, p, tc, tp, gid in mproj if hap == "Mac"]
    Bp = Points(B)
    og_of = {"Gar": {}, "Mac": {}}; members_of = {}
    for m in members:
        if m["og"]:
            og_of[m["hap"]][m["gid"]] = m["og"]
        members_of.setdefault((m["fam"], m["hap"]), set()).add(m["gid"])
    G.members = members; G.truth = truth
    G.clusters = _call_clusters(members, spec)
    G.evidence = Evidence({"Gar": Bp, "Mac": Bp.reverse()}, {"Gar": Points(C1g), "Mac": Points(C1m)}, og_of, members_of, (), f"fixture seed {seed}")
    G.points_raw = dict(B=B, C1g=C1g, C1m=C1m, og_of=og_of, members_of=members_of)
    # tags: cluster -> site tag (+ #n along the chromosome when one site gives several clusters of one haplotype)
    tag = {}
    grp = {}
    for c in G.clusters:
        grp.setdefault((c.group, c.hap, tuple(c.sites)), []).append(c)
    for (fam, hap, sites), cs in grp.items():
        cs.sort(key=lambda c: (c.chrom, c.start))
        for j, c in enumerate(cs, 1):
            tag[c.cluster_id] = "+".join(sites) + (f"#{j}" if len(cs) > 1 else "")
    G.tag = tag
    # fixture check: the called clusters are the planted ones
    G.invalid = []
    have = {}
    for c in G.clusters:
        have.setdefault(c.group, {"Gar": set(), "Mac": set()})[c.hap].add(tag[c.cluster_id])
    for t in truth:
        h = have.get(t["fam"], {"Gar": set(), "Mac": set()})
        if t["scenario"] == "NEG_elsewhere_other_og":
            ok = h["Gar"] == {"a"} and h["Mac"] == {"x"}
        else:
            ok = h["Gar"] == {g for g, _, _ in t["expected"]} and h["Mac"] == {m for _, m, _ in t["expected"]}
        t["planted_gar"] = sorted(h["Gar"]); t["planted_mac"] = sorted(h["Mac"])
        if not ok:
            G.invalid.append(t["fam"])
    return G


def shuffled_target_evidence(G, seed):
    """NEG-: the target positions of all points are permuted among the points (collinearity and alignment destroyed, the
    numbers of points per source chromosome unchanged)"""
    rnd = random.Random(seed); raw = G.points_raw; out = {}
    for k in ("B", "C1g", "C1m"):
        v = raw[k]; t = [(r[2], r[3]) for r in v]; rnd.shuffle(t)
        out[k] = [(r[0], r[1], t[j][0], t[j][1]) + tuple(r[4:]) for j, r in enumerate(v)]
    Bp = Points(out["B"])
    return Evidence({"Gar": Bp, "Mac": Bp.reverse()}, {"Gar": Points(out["C1g"]), "Mac": Points(out["C1m"])}, raw["og_of"], raw["members_of"], (), "fixture, targets shuffled")

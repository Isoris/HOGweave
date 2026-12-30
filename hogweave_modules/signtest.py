"""signtest: sign test of copy-number differences between two genomes over the groups shared by both, with dependence-aware versions
(port of lane WL12 / L86 s1_sign_test_dependence.py, 2 Dec 2026; lane WL142 MS25).

    python -B hogweave_cli.py family sign-test --copies COPIES.tsv --haplotypes Gar,Mac --group-col hog --step-col step --out SIGN

Per counting step (a column of the copy table; steps are cumulative only if the table says so):
  groups    shared = a group with >= 1 copy in each genome; d = copies(A) - copies(B); unequal groups enter the group-level sign test
            (two-sided exact binomial, p = 0.5); equal groups are counted, not tested.
  loci      copies of one genome within --gap of each other on one contig form a physical locus (single linkage from the running end);
            groups with a copy in one physical locus (either genome) are joined (union-find). One sign per joined locus = sign of the summed d
            of its unequal groups; sum 0 is counted apart; binomial sign test over loci. Majority variant: sign of the summed group signs.
  blocks    the same with groups joined when they share a contig in either genome.
  flip      statistic S = (groups A more) - (groups B more); null: every joined locus flips the signs of all its groups together; exact
            enumeration up to --exact-max loci, else --draws random draws (seed --seed); P = share of |S*| >= |S| (MC: (hits + 1) / (draws + 1)).
  LOCO      each group is assigned to the contig of genome A holding most of its A copies; one contig left out at a time; min-max of the
            group-level and the locus-level P.
No P value is chosen: the group-level P (independence of groups assumed) and the dependence-aware ones stand side by side.
Reviewer-proof defaults (PORT_RULES 11): scope line, sampling statement of the flip, unresolved (equal, sum-0 loci) beside resolved,
dependence of the tests stated (same groups, different units of independence)."""
import collections
import itertools
import math
import random

from . import contract as K
from . import portcommon as PC

__version__ = "0.1.0 (L86 s1, 2 Dec 2026)"


def binom_p(k, n):
    """two-sided exact binomial test at p = 0.5 (symmetric: twice the smaller tail, at most 1)"""
    if n <= 0:
        return None
    k = min(k, n - k)
    tail = sum(math.comb(n, i) for i in range(0, k + 1)) / 2 ** n
    return min(1.0, 2 * tail)


class UF:
    def __init__(self):
        self.p = {}

    def f(self, x):
        self.p.setdefault(x, x)
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def u(self, a, b):
        self.p[self.f(a)] = self.f(b)


def phys_loci(copies, gap):
    """copy index -> physical locus id (per genome and contig, single linkage: start0 - running end <= gap)"""
    order = sorted(range(len(copies)), key=lambda i: (copies[i]["haplotype"], copies[i]["contig"], copies[i]["start0"], copies[i]["end"]))
    out, cur, last = {}, -1, (None, None, None)
    for i in order:
        c = copies[i]
        if (c["haplotype"], c["contig"]) != last[:2] or c["start0"] - last[2] > gap:
            cur += 1
            last = (c["haplotype"], c["contig"], c["end"])
        else:
            last = (last[0], last[1], max(last[2], c["end"]))
        out[i] = cur
    return out


def joined(copies, groups, key_of):
    uf = UF()
    for g in groups:
        uf.f(g)
    by = collections.defaultdict(list)
    for i, c in enumerate(copies):
        if c["group"] in groups:
            by[(c["haplotype"], key_of(i))].append(c["group"])
    for k in sorted(by, key=str):
        gs = list(dict.fromkeys(by[k]))
        for x in gs[1:]:
            uf.u(gs[0], x)
    return {g: uf.f(g) for g in groups}


def locus_test(d_of, loc):
    s = collections.defaultdict(int)
    for g, d in d_of.items():
        s[loc[g]] += d
    a = sum(1 for v in s.values() if v > 0)
    b = sum(1 for v in s.values() if v < 0)
    z = sum(1 for v in s.values() if v == 0)
    return a, b, z, binom_p(a, a + b)


def flip_p(sign_of, loc, rng, exact_max, draws):
    s = collections.defaultdict(int)
    for g, v in sign_of.items():
        s[loc[g]] += v
    S = sum(s.values())
    L = [v for v in s.values() if v != 0]
    n = len(L)
    if n == 0:
        return None, 0, "no locus with a non-zero sum"
    if n <= exact_max:
        tot = [abs(sum(e * v for e, v in zip(es, L))) >= abs(S) for es in itertools.product((-1, 1), repeat=n)]
        return sum(tot) / len(tot), n, "exact"
    hits = 0
    for _ in range(draws):
        hits += abs(sum(v if rng.random() < 0.5 else -v for v in L)) >= abs(S)
    return (hits + 1) / (draws + 1), n, "MC %d" % draws


def test_step(copies, hA, hB, gap, rng, exact_max, draws):
    cnt = collections.Counter((c["group"], c["haplotype"]) for c in copies)
    groups_all = sorted({c["group"] for c in copies})
    both = [g for g in groups_all if cnt[(g, hA)] > 0 and cnt[(g, hB)] > 0]
    d_of = {g: cnt[(g, hA)] - cnt[(g, hB)] for g in both if cnt[(g, hA)] != cnt[(g, hB)]}
    na, nb = sum(1 for v in d_of.values() if v > 0), sum(1 for v in d_of.values() if v < 0)
    groups = set(d_of)
    sh = [c for c in copies if c["group"] in set(both)]
    pl = phys_loci(sh, gap)
    loc = joined(sh, groups, lambda i: pl[i])
    blk = joined(sh, groups, lambda i: sh[i]["contig"])
    sg = {g: (1 if v > 0 else -1) for g, v in d_of.items()}
    lg, lm, lz, lp = locus_test(d_of, loc)
    vg, vm, vz, vp = locus_test(sg, loc)
    cg, cm, cz, cp = locus_test(d_of, blk)
    fp, nfl, how = flip_p(sg, loc, rng, exact_max, draws)
    fpc, nflc, howc = flip_p(sg, blk, rng, exact_max, draws)
    main = {}
    for g in groups:
        cc = collections.Counter(c["contig"] for c in sh if c["group"] == g and c["haplotype"] == hA)
        main[g] = sorted(cc.items(), key=lambda kv: (-kv[1], kv[0]))[0][0] if cc else ""
    lo_g, lo_l = [], []
    for ch in sorted(set(main.values())):
        keep = [g for g in groups if main[g] != ch]
        kg, km = sum(d_of[g] > 0 for g in keep), sum(d_of[g] < 0 for g in keep)
        p1 = binom_p(kg, kg + km)
        _, _, _, p2 = locus_test({g: d_of[g] for g in keep}, loc)
        if p1 is not None:
            lo_g.append((p1, ch))
        if p2 is not None:
            lo_l.append((p2, ch))
    sizes = collections.Counter(loc.values())
    row = dict(shared_groups=len(both), groups_only_in_one_genome=len(groups_all) - len(both), equal_groups=len(both) - len(d_of), groups_A_more=na, groups_B_more=nb,
               P_groups=binom_p(na, na + nb), joined_loci=len(set(loc.values())), loci_A_more=lg, loci_B_more=lm, loci_sum0=lz, P_loci=lp,
               loci_majority="%d vs %d (%d tied)" % (vg, vm, vz), P_loci_majority=vp, largest_locus_groups=max(sizes.values()) if sizes else 0,
               loci_with_1_group=sum(1 for v in sizes.values() if v == 1), contig_blocks=len(set(blk.values())), blocks_A_more=cg, blocks_B_more=cm,
               P_blocks=cp, P_flip_loci=fp, flip_nonzero_loci=nfl, flip_method=how, P_flip_blocks=fpc, flip_nonzero_blocks=nflc,
               LOCO_groups_P_min=min(lo_g)[0] if lo_g else None, LOCO_groups_P_max=max(lo_g)[0] if lo_g else None,
               LOCO_groups_P_min_contig=min(lo_g)[1] if lo_g else "", LOCO_groups_P_max_contig=max(lo_g)[1] if lo_g else "",
               LOCO_loci_P_min=min(lo_l)[0] if lo_l else None, LOCO_loci_P_max=max(lo_l)[0] if lo_l else None, contigs_left_out=len(lo_g))
    detail = [dict(group=g, d_A_minus_B=d_of[g], joined_locus=loc[g], contig_block=blk[g], main_contig_A=main[g]) for g in sorted(groups)]
    return row, detail


def cmd_sign_test(a):
    from . import family as F
    try:
        haps = [x.strip() for x in a.haplotypes.split(",") if x.strip()]
        if len(haps) != 2 or haps[0] == haps[1]:
            raise PC.PortError("--haplotypes needs two different genome names A,B (d = A minus B)")
        rows, cols, prov, com = K.read_tsv(a.copies, with_meta=True)
        base = F.stated_base(a.copies, prov, com)
        need = [a.group_col, a.hap_col, "contig", "end"] + ([a.step_col] if a.step_col else [])
        miss = [c for c in need if c not in cols]
        if miss:
            raise PC.PortError("%s: copy table without %s" % (a.copies, ", ".join(miss)))
        PC.need_rows(rows, a.copies, "copy table")
        PC.option_range(a, ["draws"], 1)
        PC.option_range(a, ["exact_max", "gap"], 0)
        PC.known(haps, {r[a.hap_col] for r in rows}, "haplotype", "column %s of the copy table" % a.hap_col)
        copies, skipped, keys = [], 0, []
        drop, places = PC.Dropped(), collections.defaultdict(set)
        for r in rows:
            s0, e = F.to_half_open(base, r.get("start0", r.get("start")), r["end"])
            name = r.get("copy_id") or "%s:%s:%d-%d" % (r[a.hap_col], r["contig"], s0, e)
            if r[a.hap_col] not in haps:
                drop.add("copy table", name, "haplotype %s not compared" % r[a.hap_col])
                continue
            g = r[a.group_col].strip()
            if PC.no_group(g):
                skipped += 1
                drop.add("copy table", name, "no group (%s)" % (g or "blank"))
                continue
            st = r.get(a.step_col, "").strip() if a.step_col else "all"
            if a.step_col and PC.no_group(st):
                raise PC.PortError("%s: copy %s has no counting step (%s)" % (a.copies, name, st or "blank"))
            keys.append(r["copy_id"] if r.get("copy_id") else (g, r[a.hap_col], r["contig"], s0, e))
            copies.append(dict(group=g, haplotype=r[a.hap_col], contig=r["contig"], start0=s0, end=e, step=st))
            if r.get("copy_id"):
                places[(r[a.hap_col], r["contig"], s0, e)].add(r["copy_id"])
        PC.unique(keys, a.copies, "copy")
        for h in haps:
            if not any(c["haplotype"] == h for c in copies):
                raise PC.PortError("%s: no copy of %s has a group: nothing to test" % (a.copies, h))
        steps = sorted({c["step"] for c in copies})
        if a.step_order:
            order = [x.strip() for x in a.step_order.split(",") if x.strip()]
            bad = [s for s in steps if s not in order]
            if bad:
                raise PC.PortError("steps %s are not in --step-order" % ", ".join(bad))
            PC.unique(order, "--step-order", "step")
            PC.known(order, steps, "step of --step-order", "the copies with a group")
            steps = order
    except (PC.PortError, F.FamilyError, OSError, ValueError, KeyError) as e:
        return F._fail(e)
    rng = random.Random(a.seed)
    out, det = [], []
    for i, s in enumerate(steps):
        sel = [c for c in copies if (c["step"] in steps[:i + 1] if a.cumulative else c["step"] == s)]
        if not sel:
            continue
        row, detail = test_step(sel, haps[0], haps[1], a.gap, rng, a.exact_max, a.draws)
        out.append(dict(step=s, copies=len(sel), **row))
        det += [dict(step=s, **d) for d in detail]
    params = dict(haplotypes=haps, group_col=a.group_col, step_col=a.step_col, step_order=a.step_order, cumulative=a.cumulative, gap=a.gap, exact_max=a.exact_max,
                  draws=a.draws, seed=a.seed, version=__version__)
    S = F.Step(a.out, "sign-test", a.guard_config, False, [a.copies] + [x for x in (a.sampling,) if x], params)
    S.ask([])
    double = sorted((k, v) for k, v in places.items() if len(v) > 1)
    head = PC.standard_header(set(haps), a, [], [
        "d = %s minus %s per shared group; groups with copies in one genome only and equal groups are counted, not tested" % tuple(haps),
        "tests side by side, none chosen; they use the SAME groups and differ in the unit of independence (group, joined physical locus, contig block): dependent, not independent evidence",
        "flip sampling: unit = joined locus (all its groups flip together); exact enumeration up to %d loci, else %d draws, seed %d (Python random)" % (a.exact_max, a.draws, a.seed),
        "copies without a group (empty or a state text) left out: %d" % skipped, drop.line(),
        "places that carry two or more copy ids (same haplotype, contig, start and end; every id is counted as a copy): %s" % (
            "not assessed, no copy_id column" if "copy_id" not in cols else "%d%s" % (len(double), " (%s)" % PC.short_list(["%s:%s:%d-%d %s" % (*k, "+".join(sorted(v))) for k, v in double]) if double else "")),
        "steps %s (%s)" % (", ".join(steps), "cumulative: each step adds the copies of the steps before" if a.cumulative else "each step alone")])
    n = [x for r in out for x in (r["flip_nonzero_loci"], r["flip_nonzero_blocks"]) if x]      # all signs turned give the same |S|
    head_t = head + PC.draw_notes("sign-test, flip P", [a.draws for x in n if x > a.exact_max], len(n), corrected=False, arrangements=[2 ** (x - 1) for x in n])
    S.write("sign_tests.tsv", out, list(out[0].keys()) if out else ["step"], head_t)
    S.write("sign_test_groups.tsv", det, ["step", "group", "d_A_minus_B", "joined_locus", "contig_block", "main_contig_A"], head)
    drop.write(S, "sign_test", head)
    S.finish()
    for r in out:
        print("sign-test %s: groups %d vs %d (P %s); loci %d vs %d (P %s); flip P %s" % (r["step"], r["groups_A_more"], r["groups_B_more"], r["P_groups"], r["loci_A_more"],
                                                                                        r["loci_B_more"], r["P_loci"], r["P_flip_loci"]))
    return 0


def add_commands(sub, common):
    s = common(sub.add_parser("sign-test", help="sign test of copy-number differences of shared groups between two genomes, with locus / contig-block / flip / LOCO versions (port of L86)"))
    s.add_argument("--copies", required=True, help="one row per copy: group column, haplotype, contig, start0|start, end (stated base) [, step]")
    s.add_argument("--haplotypes", required=True, help="A,B: d = A minus B")
    s.add_argument("--group-col", required=True, help="the group compared (orthogroup, HOG, tree group, ...)")
    s.add_argument("--hap-col", default="haplotype")
    s.add_argument("--step-col", default="", help="counting step of each copy (e.g. annotated / disrupted / unannotated)")
    s.add_argument("--step-order", default="", help="comma list: order of the steps")
    s.add_argument("--cumulative", action="store_true", help="each step adds the copies of the steps before it (the lane's a, b, c)")
    s.add_argument("--gap", type=int, default=500_000, help="physical locus: single linkage within this many bp")
    s.add_argument("--exact-max", type=int, default=20)
    s.add_argument("--draws", type=int, default=20_000, help="random flips when there are more loci than --exact-max (the lane used 200,000)")
    s.add_argument("--seed", type=int, default=86)
    s.add_argument("--scope", default="")
    s.add_argument("--sampling", default="")
    s.set_defaults(func=cmd_sign_test, guarded_by_step=True)
    return [s]

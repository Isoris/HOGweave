"""subsettrees: topology weights of gene trees over declared groups, and group co-membership over bootstrap replicate trees
(port of lane WL22 topoweight.py + A01_busco_topology_weights.py part A core, and C01_hog_comembership.py; 30 Nov 2026; lane WL142 MS25).

    python -B hogweave_cli.py comparative topo-weights --trees TREES.tsv --tip-groups TIPS.tsv --groups A,B,C,D --out TW
    python -B hogweave_cli.py family comembership --ml-tree ML.nwk --replicates REPS.nwk --leaf-map LEAVES.tsv \\
        --species-tree SPECIES.nwk --levels N12,N13 --out CM

topo-weights (own implementation of the definition of Martin & Van Belleghem 2017, not the Twisst program): for every combination of
  one tip per group (complete enumeration) the unrooted topology of the induced subtree is read from the bipartitions of the tree; the
  weight of a topology is the share of combinations that show it. A combination whose induced subtree is not fully resolved (polytomy,
  or a branch collapsed below --min-support) is 'unresolved' and kept apart, never split among topologies. 4 or 5 groups.
  Tips are put in groups by a declared table (tip label -> group); a tip without a row is ignored, never guessed from its label.
  Optional: --positions (tree_id, contig, start0|start, end) + --regions (BED) -> inside / outside summaries and a permutation test of
  the declared reference topology's weight (all shifts along the genome; single trees shuffled beside it, seeded); a label-shuffle NEG control per tree (seeded).
comembership: per replicate tree, gene-tree / species-tree reconciliation (species overlap) under every root of the declared root set;
  groups at each species-tree level = groups identical under every root; a copy whose group changes with the root is
  'unresolved_by_root'. Outputs: share of the assessable replicate trees in which two copies share a group (long table), per-copy
  stability against the ML tree cut by the same rule, recovery of the ML duplication nodes, POS (ML tree repeated) and NEG (leaf labels
  shuffled within each tree) controls. Replicate trees carry no support values, so every tree here is cut without a support threshold;
  a declared support rule on the ML tree (--record-support) is reported beside, never mixed.
Reconciliation = hogweave_modules.reconcile (moved from L08 gfcgraph.reconcile 0.1); group cutting at a level = the L08 Rooted.hogs
rule, re-implemented here on that class. Standard library only (numpy / Bio.Phylo removed)."""
import collections
import itertools
import math
import random

from . import contract as K
from . import portcommon as PC
from . import reconcile as R

__version__ = "0.1.0 (WL22 topoweight + A01 core + C01, 30 Nov 2026)"


# ------------------------------------------------------------------------------------------------ topology weights (topoweight.py)
def _canon(side, groups):
    other = frozenset(groups) - side
    if len(side) != len(other):
        return side if len(side) < len(other) else other
    return side if groups[0] in side else other


def all_topologies(groups):
    g = list(groups)
    if len(g) == 4:
        return [frozenset([_canon(frozenset((g[0], b)), g)]) for b in g[1:]]
    if len(g) == 5:
        out = set()
        for p1 in itertools.combinations(g, 2):
            rest = [x for x in g if x not in p1]
            for p2 in itertools.combinations(rest, 2):
                out.add(frozenset([_canon(frozenset(p1), g), _canon(frozenset(p2), g)]))
        return sorted(out, key=topo_str)
    raise ValueError("topology weights need 4 or 5 groups")


def topo_str(t):
    return " ; ".join("(" + ",".join(s) + ")" for s in sorted(sorted(s) for s in t))


def splits_of(text, min_support=None, support_index=0, info=None):
    """light Newick reader -> (leaf set, clade leaf-sets that survive the support filter); internal labels 'a' or 'a/b'. info (a dict) gets
    leaves (list), supports (list, None where an internal branch has none) and zero_length (internal branches of length 0)"""
    s = text.strip().split(";")[0]
    stack, leaves, splits, i, n = [[]], [], [], 0, len(s)

    def label(i):
        j = i
        while j < n and s[j] not in ",():;":
            j += 1
        lab = s[i:j].strip().strip("'")
        length[0] = ""
        if j < n and s[j] == ":":
            k = j + 1
            while k < n and s[k] not in ",();":
                k += 1
            length[0] = s[j + 1:k]
            j = k
        return lab, j
    length, sups, zero = [""], [], 0
    while i < n:
        ch = s[i]
        if ch == "(":
            stack.append([])
            i += 1
        elif ch == ",":
            i += 1
        elif ch == ")":
            members = stack.pop()
            lab, i = label(i + 1)
            sup = None
            if lab:
                try:
                    sup = float(lab.split("/")[support_index])
                except (ValueError, IndexError):
                    sup = None
            if len(stack) > 1 or i < n:
                sups.append((frozenset(members), sup))
                try:
                    zero += float(length[0]) == 0
                except ValueError:
                    pass
                if min_support is None or (sup is not None and sup >= min_support):
                    splits.append(frozenset(members))
            stack[-1].extend(members)
        elif ch.isspace():
            i += 1
        else:
            lab, i = label(i)
            leaves.append(lab)
            stack[-1].append(lab)
    L = frozenset(leaves)
    if info is not None:
        info.update(leaves=leaves, supports=[v for c, v in sups if 1 < len(c) < len(L) - 1], zero_length=zero)
    return L, [c for c in splits if 1 < len(c) < len(L) - 1]


def induced_topology(splits, chosen):
    gs = list(chosen)
    inv = {v: k for k, v in chosen.items()}
    tips = frozenset(chosen.values())
    found = set()
    for sp in splits:
        side = frozenset(inv[t] for t in sp & tips)
        if 2 <= len(side) <= len(gs) - 2:
            found.add(_canon(side, gs))
    return frozenset(found) if len(found) == len(gs) - 3 else None


def weights(text, groups, min_support=None, support_index=0, max_comb=1_000_000):
    """groups: {group: [tip labels]} in order -> dict(weights, unresolved, n_combinations, missing, state)"""
    leaves, splits = splits_of(text, min_support, support_index)
    present = {g: [t for t in tips if t in leaves] for g, tips in groups.items()}
    missing = [g for g, t in present.items() if not t]
    topos = all_topologies(list(groups))
    if missing:
        return dict(weights={t: None for t in topos}, unresolved=None, n_combinations=0, missing=missing, state="group missing")
    n_comb = 1
    for g in groups:
        n_comb *= len(present[g])
    if n_comb > max_comb:
        return dict(weights={t: None for t in topos}, unresolved=None, n_combinations=n_comb, missing=[], state="too many combinations (> %d)" % max_comb)
    order = list(groups)
    counts = {t: 0 for t in topos}
    unres = 0
    for combo in itertools.product(*(present[g] for g in order)):
        t = induced_topology(splits, dict(zip(order, combo)))
        if t is None:
            unres += 1
        else:
            counts[t] += 1
    return dict(weights={t: counts[t] / n_comb for t in topos}, unresolved=unres / n_comb, n_combinations=n_comb, missing=[], state="ok")


def _wilson(k, n, z=1.959964):
    if n <= 0:
        return None, None
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * math.sqrt(max(0.0, p * (1 - p) / n + z * z / (4 * n * n)))
    return max(0.0, (c - h) / d), min(1.0, (c + h) / d)


def _pct(xs, q):
    xs = sorted(xs)
    if not xs:
        return None
    k = (len(xs) - 1) * q
    lo, hi = int(math.floor(k)), int(math.ceil(k))
    return xs[lo] + (xs[hi] - xs[lo]) * (k - lo)


def summarise(rows, topo_cols, rng, B):
    ok = [r for r in rows if r["state"] == "ok"]
    n = len(ok)
    W = [[r[c] for c in topo_cols] for r in ok]
    tot = [sum(w[j] for w in W) for j in range(len(topo_cols))]
    res = sum(tot)
    boots = []
    for _ in range(B if n else 0):
        idx = [rng.randrange(n) for _ in range(n)]
        s = [sum(W[i][j] for i in idx) for j in range(len(topo_cols))]
        t = sum(s)
        boots.append([x / t if t else 0.0 for x in s])
    out = []
    for j, c in enumerate(topo_cols):
        lo, hi = _wilson(round(tot[j]), round(res)) if res else (None, None)
        out.append(dict(topology=c, weight_sum=round(tot[j], 4), share_of_resolved=round(tot[j] / res, 4) if res else "",
                        wilson95_lo=_r(lo), wilson95_hi=_r(hi),
                        gene_bootstrap95_lo=_r(_pct([b[j] for b in boots], 0.025)), gene_bootstrap95_hi=_r(_pct([b[j] for b in boots], 0.975)),
                        trees_total=len(rows), trees_all_groups_present=n, trees_not_weighted=len(rows) - n,
                        unresolved_weight_sum=round(sum(r["unresolved"] for r in ok), 4), resolved_weight_sum=round(res, 4)))
    return out


def _r(x, k=4):
    return "" if x is None else round(x, k)


def _shuffle_groups(groups, rng):
    """NEG: the declared tips of one tree permuted among the groups (sizes kept)"""
    tips = [t for g in groups for t in groups[g]]
    rng.shuffle(tips)
    out, i = {}, 0
    for g in groups:
        out[g] = tips[i:i + len(groups[g])]
        i += len(groups[g])
    return out


def shift_test(y, inside):
    """Is the mean of y inside different from outside, when neighbours may be alike? y, inside: in order along the genome, contigs one after
    another. The values are shifted along the places by every possible step (the end joins the start), so neighbours stay neighbours.
    P = steps, with step 0, whose difference is at least as far from 0 as the observed one / number of steps. No random numbers."""
    n, ni = len(y), sum(map(bool, inside))
    if not 0 < ni < n:
        return None
    pre, tot = [0.0], 0.0
    for v in list(y) + list(y):
        tot += v
        pre.append(tot)
    runs, i = [], 0
    while i < n:
        j = i
        while j < n and bool(inside[j]) == bool(inside[i]):
            j += 1
        if inside[i]:
            runs.append((i, j))
        i = j
    total = pre[n]
    def d(r):
        s = sum(pre[b + r] - pre[a + r] for a, b in runs)
        return s / ni - (total - s) / (n - ni)
    d0 = d(0)
    return dict(difference=d0, P=sum(abs(d(r)) >= abs(d0) - 1e-9 for r in range(n)) / float(n), steps=n)


def read_trees(path):
    """TSV tree_id, newick | or one Newick per line (tree_id = line number, 1-based)"""
    with open(path, encoding="utf-8") as fh:
        lines = [l.rstrip("\r\n") for l in fh if l.strip() and not l.startswith("#")]
    if lines and "\t" in lines[0] and lines[0].split("\t")[0] == "tree_id":
        out = []
        for l in lines[1:]:
            tid, nwk = l.split("\t", 1)
            out.append((tid, nwk.strip()))
    else:
        out = [(str(i + 1), l.strip()) for i, l in enumerate(lines)]
    ids = [t for t, _ in out]
    if len(set(ids)) != len(ids):
        raise PC.PortError("%s: duplicated tree ids" % path)
    return out


def check_trees(trees, cutoffs, support_index):
    """a leaf twice in one tree is refused; a support cut-off on another scale than the support values is refused; -> {tree id: info}"""
    out, top = {}, None
    for tid, nwk in trees:
        info = {}
        PC.one_tree(nwk, "tree %s" % tid)
        splits_of(nwk, None, support_index, info)
        if not info["leaves"]:
            raise PC.PortError("tree %s has no leaf" % tid)
        PC.unique(info["leaves"], "tree %s" % tid, "leaf")
        for v in info["supports"]:
            if v is not None:
                if v < 0 or v > 100:
                    raise PC.PortError("tree %s: support value %g is outside 0 to 100" % (tid, v))
                top = v if top is None else max(top, v)
        out[tid] = info
    for c in cutoffs:
        if c is not None and top is not None and ((0 < c <= 1 < top) or (c > 1 >= top)):
            raise PC.PortError("support cut-off %g against support values up to %g: two scales (0 to 1 and 0 to 100)" % (c, top))
    return out


def cmd_topo_weights(a):
    from . import family as F
    try:
        order = [x.strip() for x in a.groups.split(",") if x.strip()]
        if len(order) not in (4, 5) or len(set(order)) != len(order):
            raise PC.PortError("--groups needs 4 or 5 different group names")
        trees = PC.need_rows(read_trees(a.trees), a.trees, "tree table")
        tg = PC.need_rows(K.read_tsv(a.tip_groups), a.tip_groups, "tip table")
        if not {"tip", "group"} <= set(tg[0]):
            raise PC.PortError("%s: tip table needs the columns tip, group (tree_id optional)" % a.tip_groups)
        sup = [None if x.strip().lower() in ("none", "") else PC.number(x, "--min-support", 0, 100) for x in a.min_support.split(",")]
        PC.option_range(a, ["support_index", "bootstrap"], 0)
        PC.option_range(a, ["permutations", "max_combinations"], 1)
        tinfo = check_trees(trees, sup, a.support_index)
        PC.unique([(r.get("tree_id", "") or "every tree", r["tip"]) for r in tg], a.tip_groups, "tip (one group per tip)")
        PC.known({r["tree_id"] for r in tg if r.get("tree_id")}, tinfo, "tree id of the tip table", "the trees")
        PC.known(order, {r["group"] for r in tg}, "group of --groups", "the tip table")
        drop = PC.Dropped()
        in_trees = {t for i in tinfo.values() for t in i["leaves"]}
        per_tree = collections.defaultdict(dict)
        for r in sorted(tg, key=lambda r: bool(r.get("tree_id"))):              # rows for every tree first
            tid = r.get("tree_id", "") or "*"
            if tid != "*" and per_tree["*"].get(r["tip"], r["group"]) != r["group"]:
                raise PC.PortError("%s: tip %s is in two groups in tree %s (%s for every tree, %s for this tree)" % (a.tip_groups, r["tip"], tid, per_tree["*"][r["tip"]], r["group"]))
            if r["tip"] not in (in_trees if tid == "*" else tinfo[tid]["leaves"]):
                drop.add("tip table", r["tip"], "tip in no tree" if tid == "*" else "tip not in tree %s" % tid)
            elif r["group"] not in order:
                drop.add("tip table", r["tip"], "no group (state text)" if PC.no_group(r["group"]) else "group not compared")
            per_tree[tid][r["tip"]] = r["group"]
        ref = None
        if a.reference:
            ref = tuple(sorted(x.strip() for x in a.reference.split(",")))
            if len(order) != 4 or len(ref) != 2 or not set(ref) <= set(order):
                raise PC.PortError("--reference is a pair of the 4 groups (e.g. B,A: the quartet pairing (A,B) of the species tree)")
        pos = {}
        if a.positions:
            rows, cols, prov, com = K.read_tsv(a.positions, with_meta=True)
            base = F.stated_base(a.positions, prov, com)
            PC.need_rows(rows, a.positions, "position table")
            PC.unique([r["tree_id"] for r in rows], a.positions, "tree id")
            PC.known({r["tree_id"] for r in rows}, tinfo, "tree id of the position table", "the trees")
            for r in rows:
                pos[r["tree_id"]] = (r["contig"],) + F.to_half_open(base, r.get("start0", r.get("start")), r["end"])
        regions = PC.need_rows(PC.read_bed_intervals(a.regions), a.regions, "region BED") if a.regions else None
        if regions and pos and not {v[0] for v in pos.values()} & set(regions):
            raise PC.PortError("unknown contig: no contig of %s carries a positioned tree (%s)" % (a.regions, PC.short_list(sorted(regions))))
    except (PC.PortError, F.FamilyError, OSError, ValueError, KeyError) as e:
        return F._fail(e)
    topos = all_topologies(order)
    tcols = [topo_str(t) for t in topos]
    ref_col = topo_str(frozenset([_canon(frozenset(ref), order)])) if ref else ""
    rng = random.Random(a.seed)
    rows, neg = [], []
    for tid, nwk in trees:
        tm = dict(per_tree.get("*", {}))
        tm.update(per_tree.get(tid, {}))
        groups = {g: [] for g in order}
        for tip, g in sorted(tm.items()):
            if g in groups:
                groups[g].append(tip)
        cls = "no position"
        if tid in pos and regions is not None:
            c, s0, e = pos[tid]
            cls = "inside" if any(s0 < re_ and s_ < e for s_, re_ in regions.get(c, [])) else "outside"
        elif tid in pos:
            cls = "positioned"
        for ms in sup:
            w = weights(nwk, groups, ms, a.support_index, a.max_combinations)
            sv = tinfo[tid]["supports"]
            if ms is not None and w["state"] == "ok" and sv and all(v is None for v in sv):
                w = dict(w, weights={t: None for t in topos}, unresolved=None, state="not assessed: tree without support values")
            row = dict(tree_id=tid, min_support="none" if ms is None else ms, region_class=cls, state=w["state"], n_combinations=w["n_combinations"],
                       missing=";".join(w["missing"]), zero_length_internal_branches=tinfo[tid]["zero_length"], unresolved=w["unresolved"] if w["unresolved"] is not None else "")
            for t, c in zip(topos, tcols):
                row[c] = w["weights"][t] if w["weights"][t] is not None else ""
            rows.append(row)
            if a.neg_control and ms is None and w["state"] == "ok":
                wn = weights(nwk, _shuffle_groups(groups, rng), None, a.support_index, a.max_combinations)
                if wn["state"] == "ok":
                    neg.append(dict(tree_id=tid, **{c: wn["weights"][t] for t, c in zip(topos, tcols)}, unresolved=wn["unresolved"]))
    summ = []
    for ms in sup:
        key = "none" if ms is None else ms
        sel = [r for r in rows if r["min_support"] == key]
        classes = ["all"] + sorted({r["region_class"] for r in sel} - ({"positioned"} if pos else {"no position", "positioned"}))
        for cl in classes:
            sub = sel if cl == "all" else [r for r in sel if r["region_class"] == cl]
            for s in summarise(sub, tcols, rng, a.bootstrap):
                summ.append(dict(min_support=key, region_class=cl, **s))
    perm = []
    if ref and regions is not None:
        for ms in sup:
            key = "none" if ms is None else ms
            sel = [r for r in rows if r["min_support"] == key and r["state"] == "ok" and r["region_class"] in ("inside", "outside")]
            y = [r[ref_col] for r in sel]
            m = [r["region_class"] == "inside" for r in sel]
            ni = sum(m)
            if ni and ni < len(y):
                def diff(yy):
                    return sum(v for v, k in zip(yy, m) if k) / ni - sum(v for v, k in zip(yy, m) if not k) / (len(yy) - ni)
                d0 = diff(y)
                along = sorted(sel, key=lambda r: pos[r["tree_id"]] + (r["tree_id"],))     # along the genome, so that neighbours stay neighbours
                yy = list(y)
                ge = 0
                for _ in range(a.permutations):
                    rng.shuffle(yy)
                    ge += abs(diff(yy)) >= abs(d0) - 1e-12
                perm.append(dict(min_support=key, reference_topology=ref_col, trees_inside=ni, trees_outside=len(y) - ni,
                                 mean_inside=round(sum(v for v, k in zip(y, m) if k) / ni, 4), mean_outside=round(sum(v for v, k in zip(y, m) if not k) / (len(y) - ni), 4),
                                 difference=round(d0, 4), P_two_sided=round(shift_test([r[ref_col] for r in along], [r["region_class"] == "inside" for r in along])["P"], 6), steps=len(y),
                                 P_if_trees_were_independent=round((ge + 1) / (a.permutations + 1), 6), permutations=a.permutations))
    params = dict(groups=order, min_support=a.min_support, support_index=a.support_index, reference=a.reference, seed=a.seed, bootstrap=a.bootstrap,
                  permutations=a.permutations, neg_control=a.neg_control, max_combinations=a.max_combinations, version=__version__)
    S = F.Step(a.out, "topo-weights", a.guard_config, False, [a.trees, a.tip_groups] + [x for x in (a.positions, a.regions, a.sampling) if x], params, module="comparative")
    S.ask([])
    nstate = collections.Counter(r["state"] for r in rows if r["min_support"] == ("none" if sup[0] is None else sup[0]))
    head = PC.standard_header(set(), a, [], [
        "topology weights: own implementation of the definition of Martin & Van Belleghem 2017 (complete enumeration; unrooted); not the Twisst program",
        "unresolved combinations (polytomy or branch below the support cut-off) are kept apart and never split among topologies; trees with a group missing or too many combinations are counted, not weighted",
        "tree states at the first cut-off: %s" % ", ".join("%s %d" % kv for kv in sorted(nstate.items())),
        "support cut-offs side by side: %s (support value %d of 'a/b' labels)" % (a.min_support, a.support_index),
        "summary sampling: gene bootstrap %d resamples of trees, seed %d; Wilson on rounded weight sums (trees are not independent when they share loci: dependence not modelled)" % (a.bootstrap, a.seed),
        "tips in groups by the declared table only; tips without a row ignored", drop.line(),
        "positions: %s" % ("%d of %d trees have one; the others are in class 'all' and 'no position', never inside or outside" % (len(pos), len(trees)) if pos else "not declared"),
        "internal branches of length 0 (read as resolved, as in the lane; such a split can be an arbitrary resolution): %d branches in %d trees"
        % (sum(i["zero_length"] for i in tinfo.values()), sum(1 for i in tinfo.values() if i["zero_length"]))])
    pcols = ["tree_id", "min_support", "region_class", "state", "n_combinations", "missing", "unresolved"] + tcols + ["zero_length_internal_branches"]
    S.write("topo_weights_per_tree.tsv", [{k: (_r(v, 6) if isinstance(v, float) else v) for k, v in r.items()} for r in rows], pcols, head)
    S.write("topo_weights_summary.tsv", summ, ["min_support", "region_class", "topology", "weight_sum", "share_of_resolved", "wilson95_lo", "wilson95_hi", "gene_bootstrap95_lo",
                                               "gene_bootstrap95_hi", "trees_total", "trees_all_groups_present", "trees_not_weighted", "unresolved_weight_sum", "resolved_weight_sum"], head)
    if perm:
        few = PC.draw_notes("topo-weights, inside against outside", 10 ** 9, len(perm), corrected=False,  # every step is taken, nothing is drawn: only the number of steps limits P
                            arrangements=[r["steps"] for r in perm])
        S.write("topo_weights_inside_outside.tsv", perm, list(perm[0]), head + [
            "P_two_sided: the weights of the reference topology are shifted along the positioned trees (contig, start) by every possible step, so neighbouring trees stay neighbours; "
            "P = steps, with step 0, at least as far from 0 as the observed difference / steps; no random numbers. With few trees that are like their neighbours a real difference is rarely found",
            "P_if_trees_were_independent: single trees shuffled, seed %d; far too small when neighbouring trees are alike, so not for a conclusion" % a.seed] + few)
    if a.neg_control:
        nr = len(neg)
        crow = [dict(control="NEG- tips shuffled among groups within each tree (no support cut-off)", trees=nr,
                     **{c: _r(sum(x[c] for x in neg) / nr if nr else None) for c in tcols}, expected="%.4f each when the tree carries no group signal" % (1 / len(tcols)))]
        S.write("topo_weights_controls.tsv", crow, ["control", "trees"] + tcols + ["expected"], head)
    drop.write(S, "topo_weights", head)
    S.finish()
    print("topo-weights: %d trees x %d cut-offs; states %s" % (len(trees), len(sup), dict(nstate)))
    return 0


# ------------------------------------------------------------------------------------------------ co-membership (C01)
def hogs(rd, X):
    """groups at species-tree node X of one rooted reading (the L08 Rooted.hogs rule) -> list of dict(anchor, kind, flags, leaves)"""
    st = rd.st
    mx = st.mask[X]
    grp = {}
    todo = [("root", "root", frozenset())]

    def below(k):
        out, s = [], [k]
        while s:
            x = s.pop()
            out.append(x)
            s.extend(rd.kids[x])
        return out
    while todo:
        k, anchor, fl = todo.pop()
        if not rd.mask[k] & mx:
            continue
        ch = rd.kids[k]
        M = rd.M[k]
        above = bool(ch) and M is not None and st.at_or_above(M, X)
        if ch and rd.call[k] == "duplication" and above:
            todo.extend((c, c, fl | ({"polytomy"} if len(ch) > 2 else frozenset())) for c in ch)
            continue
        if ch and rd.call[k] == "speciation" and above and M != X:
            inx = [c for c in ch if rd.mask[c] & mx]
            todo.extend((c, c, fl | ({"discordant"} if len(inx) > 1 else frozenset())) for c in ch)
            continue
        d = grp.setdefault(anchor, dict(leaves=[], flags=set(), unresolved=False))
        d["flags"] |= fl
        if ch and rd.call[k] == "unresolved" and above:
            d["unresolved"] = True
            todo.extend((c, anchor, fl) for c in ch)
            continue
        d["leaves"] += [i for i in rd.leaves(k) if st.bit.get(rd.gt.leaf[i], 0) & mx]
        if any(rd.kids[x] and rd.call[x] == "unresolved" for x in below(k)):
            d["flags"].add("low_support_inside")
    out = []
    for anchor, d in grp.items():
        if d["leaves"]:
            kind = "residual" if d["unresolved"] else ("singleton" if len(d["leaves"]) == 1 else "hog")
            flags = d["flags"] | ({"unresolved_node_inside", "low_support_inside"} if d["unresolved"] else set())
            out.append(dict(anchor=anchor, kind=kind, flags=sorted(flags), leaves=sorted(d["leaves"])))
    return sorted(out, key=lambda g: g["leaves"])


def core(parts):
    """groups identical under every partition, over the members present in all -> (core sets, unresolved members)"""
    if not parts:
        return [], []
    common = set.intersection(*(set(p) for p in parts))
    sets = []
    for p in parts:
        g = {}
        for m, k in p.items():
            if m in common:
                g.setdefault(k, set()).add(m)
        sets.append({frozenset(v) for v in g.values()})
    cs = set.intersection(*sets)
    return sorted(cs, key=lambda s: sorted(s)), sorted(common - {m for s in cs for m in s})


def level_node(full, X, pruned, taxa):
    """the node of the pruned species tree that stands for level X of the full tree, or (None, reason)"""
    state, reason = R.level_state(full, X, taxa)
    if state != "present":
        return None, reason
    present = [s for s in full.taxa(X) if s in taxa and s in pruned.bit]
    m = 0
    for s in present:
        m |= pruned.bit[s]
    node = pruned.lca(m)
    if set(pruned.taxa(node)) & set(taxa) != set(present):
        return None, "level %s: no node of the pruned species tree has the same sampled taxa below it" % X
    return node, ""


def analyse_tree(text, species_of, full, levels, roots, outgroup, min_support=None):
    """-> ({level: dict(state, groups [frozenset of leaf labels], unresolved [labels])}, duplication leaf sets under every root, n readings)"""
    gt = R.gene_tree_from_newick(text, species_of=species_of)
    taxa = set(gt.leaf.values())
    st, _, _ = R.prune_species_tree(full, taxa)
    specs = list(roots) + ([{"outgroup": list(outgroup)}] if outgroup and set(outgroup) & taxa else [])
    readings = []
    for sp in specs:
        try:
            readings += [(k, R.Rooted(gt, st, r, "species_overlap", min_support, 0)) for k, r in R.roots(gt, st, sp, "species_overlap")]
        except R.RootError:
            continue
    res = {}
    for X in levels:
        node, reason = level_node(full, X, st, taxa)
        if node is None or not readings:
            res[X] = dict(state="NOT_ASSESSABLE", reason=reason or "no root could be applied", groups=[], unresolved=[])
            continue
        parts = []
        for _, rd in readings:
            p = {}
            for g in hogs(rd, node):
                for i in g["leaves"]:
                    p[gt.label[i]] = g["anchor"]
            parts.append(p)
        cs, un = core(parts)
        res[X] = dict(state="present" if node == X else "mapped_equivalent", groups=[frozenset(s) for s in cs], unresolved=list(un), reason="")
    dsets = None
    for _, rd in readings:
        s = {frozenset(gt.label[i] for i in rd.leaves(k)) for k in rd.order if rd.kids[k] and rd.call[k] == "duplication"}
        dsets = s if dsets is None else dsets & s
    return res, (dsets or set()), len(readings)


def read_newick_lines(path):
    with open(path, encoding="utf-8") as fh:
        return [l.strip() for l in fh if l.strip() and not l.startswith("#")]


def cmd_comembership(a):
    from . import family as F
    try:
        lrows = PC.need_rows(K.read_tsv(a.leaf_map), a.leaf_map, "leaf map")
        if not {"leaf_id", "species", "copy_id"} <= set(lrows[0]):
            raise PC.PortError("%s: leaf map needs leaf_id, species, copy_id" % a.leaf_map)
        PC.unique([r["leaf_id"] for r in lrows], a.leaf_map, "leaf")
        PC.unique([r["copy_id"] for r in lrows], a.leaf_map, "copy id (one leaf per copy)")
        for r in lrows:
            if PC.no_group(r["copy_id"]) or PC.no_group(r["species"]):
                raise PC.PortError("%s: leaf %s without a copy id or species" % (a.leaf_map, r["leaf_id"]))
        lm = {r["leaf_id"]: r for r in lrows}
        with open(a.species_tree, encoding="utf-8") as fh:
            full = R.SpeciesTree(PC.one_tree(fh.read(), "species tree %s" % a.species_tree))
        levels = [x.strip() for x in a.levels.split(",") if x.strip()]
        bad = [X for X in levels if X not in full.mask]
        if bad:
            raise PC.PortError("levels not in the species tree: %s" % ", ".join(bad))
        roots = [x.strip() for x in a.roots.split(",") if x.strip()]
        outgroup = [x.strip() for x in a.outgroup.split(",") if x.strip()]
        focus = set(x.strip() for x in a.focus_species.split(",") if x.strip()) or {r["species"] for r in lm.values()}
        PC.known(focus, {r["species"] for r in lm.values()}, "focus species", "the leaf map")
        PC.known({r["species"] for r in lm.values()} | set(outgroup), full.bit, "species of the leaf map or --outgroup", "the species tree")
        PC.option_range(a, ["pos_repeats", "neg_trees"], 1)
        if a.n != "all":
            PC.number(a.n, "--n", 1, None, True)
        if a.control_level:
            PC.known([a.control_level], levels, "level of --control-level", "--levels")
        with open(a.ml_tree, encoding="utf-8") as fh:
            ml_text = PC.one_tree(fh.read(), "ML tree %s" % a.ml_tree).strip()
        boots = PC.need_rows(read_newick_lines(a.replicates), a.replicates, "replicate-tree file")
        infos = check_trees([("ML", ml_text)] + [("replicate %d" % (i + 1), t) for i, t in enumerate(boots)], [], 0)
        ml_set = set(infos["ML"]["leaves"])
        PC.known(ml_set, lm, "leaf of the ML tree", "the leaf map")
        boot_leaves = [frozenset(infos["replicate %d" % (i + 1)]["leaves"]) for i in range(len(boots))]
        PC.known(set().union(*boot_leaves), ml_set, "leaf of the replicate trees", "the ML tree")
        if not any(lm[x]["species"] in focus for x in ml_set):
            raise PC.PortError("no leaf of the focus species (%s) in the ML tree" % ", ".join(sorted(focus)))
        rec = [None if x.strip().lower() == "none" else float(x) for x in a.record_support.split(",")] if a.record_support else None
    except (PC.PortError, F.FamilyError, OSError, ValueError, KeyError) as e:
        return F._fail(e)
    rng = random.Random(a.seed)
    if a.n == "all" or int(a.n) >= len(boots):
        idx = list(range(len(boots)))
        sample = "all %d replicate trees" % len(boots)
    else:
        idx = sorted(rng.sample(range(len(boots)), int(a.n)))
        sample = "random %s of %d replicate trees, seed %d (Python random.sample)" % (a.n, len(boots), a.seed)

    def species_of(lab):
        if lab not in lm:
            raise PC.PortError("tree leaf %s has no row in the leaf map" % lab)
        return lm[lab]["species"]
    try:
        ml_res, ml_dup, nr = analyse_tree(ml_text, species_of, full, levels, roots, outgroup)
        rec_res = analyse_tree(ml_text, species_of, full, levels, roots, outgroup, rec)[0] if rec else None
    except (PC.PortError, ValueError) as e:
        return F._fail(e)
    ml_leaves = R.gene_tree_from_newick(ml_text, species_of=species_of)
    ids = sorted(l for l in set(ml_leaves.label[i] for i in ml_leaves.leaf) if lm[l]["species"] in focus)
    pos = {x: i for i, x in enumerate(ids)}

    def fo(S):
        return frozenset(x for x in S if lm[x]["species"] in focus)

    def tally(texts, leaves_of, relabel=None):
        co = {X: collections.Counter() for X in levels}
        same = {X: collections.Counter() for X in levels}
        unr = {X: collections.Counter() for X in levels}
        assess = {X: 0 for X in levels}
        dupc, dupf = collections.Counter(), collections.Counter()
        both = {X: collections.Counter() for X in levels}           # trees in which the pair of leaves (or the leaf: x, x) is present and the level assessable
        nd, ndf = collections.Counter(), collections.Counter()      # trees holding every leaf of a duplication node of the ML tree
        mlg = {X: {x: fo(S) for S in ml_res[X]["groups"] for x in S if x in pos} for X in levels}
        mldf = {fo(S) for S in ml_dup if fo(S)}
        for k, t in enumerate(texts):
            so = species_of if relabel is None else (lambda lab, m=relabel[k]: lm[m[lab]]["species"])
            r, ds, _ = analyse_tree(t, so, full, levels, roots, outgroup)
            if relabel is not None:
                m = relabel[k]
                r = {X: dict(v, groups=[frozenset(m[x] for x in S) for S in v["groups"]], unresolved=[m[x] for x in v["unresolved"]]) for X, v in r.items()}
                ds = {frozenset(m[x] for x in S) for S in ds}
            for X in levels:
                if r[X]["state"] == "NOT_ASSESSABLE":
                    continue
                assess[X] += 1
                T = leaves_of[k]
                if T == ml_set:
                    both[X]["full"] += 1
                else:
                    here = [x for x in ids if x in T]
                    for i, x in enumerate(here):
                        for y in here[i:]:
                            both[X][(x, y)] += 1
                for S in r[X]["groups"]:
                    g = sorted(x for x in S if x in pos)
                    for i in range(len(g)):
                        for j in range(i, len(g)):
                            co[X][(g[i], g[j])] += 1
                    sg = fo(S)
                    for x in S:
                        if x in pos and x in mlg[X] and mlg[X][x] & T == sg:
                            same[X][x] += 1
                for x in r[X]["unresolved"]:
                    if x in pos:
                        unr[X][x] += 1
            for S in ml_dup:
                nd[S] += S <= leaves_of[k]
                if S in ds:
                    dupc[S] += 1
            dg = {fo(S) for S in ds}
            for S in mldf:
                ndf[S] += S <= leaves_of[k]
                if S in dg:
                    dupf[S] += 1
        return co, same, unr, assess, dupc, dupf, both, nd, ndf

    try:
        co, same, unr, assess, dupc, dupf, both, nd, ndf = tally([boots[i] for i in idx], [boot_leaves[i] for i in idx])
    except (PC.PortError, ValueError) as e:
        return F._fail(e)
    nb = len(idx)

    def npair(X, x, y):
        return both[X]["full"] + both[X][(x, y)]

    def share(v, n, why="not assessed: in no assessable replicate tree"):
        return round(v / n, 4) if n else why
    co_rows, st_rows, info = [], [], []
    for X in levels:
        info.append(dict(level=X, ml_state=ml_res[X]["state"], ml_reason=ml_res[X].get("reason", ""), ml_groups_with_focus_copies=sum(1 for S in ml_res[X]["groups"] if fo(S)),
                         ml_focus_copies_unresolved_by_root=sum(1 for x in ml_res[X]["unresolved"] if x in pos), replicate_trees_used=nb, replicate_trees_assessable=assess[X], replicate_trees_lacking_a_leaf=sum(1 for i in idx if boot_leaves[i] != ml_set),
                         roots_in_ML_ensemble=nr))
        if not assess[X]:
            continue
        for (x, y), v in sorted(co[X].items()):
            co_rows.append(dict(level=X, copy_a=lm[x]["copy_id"], copy_b=lm[y]["copy_id"], leaf_a=x, leaf_b=y, share_same_group=share(v, npair(X, x, y)),
                                together_in_ML=("diagonal" if x == y else ("yes" if any(x in S and y in S for S in ml_res[X]["groups"]) else "no")), trees=npair(X, x, y)))
        for i, x in enumerate(ids):                              # pairs never in one tree: listed, never read as share 0
            for y in ids[i:]:
                if not npair(X, x, y):
                    co_rows.append(dict(level=X, copy_a=lm[x]["copy_id"], copy_b=lm[y]["copy_id"], leaf_a=x, leaf_b=y, share_same_group=share(0, 0),
                                        together_in_ML="diagonal" if x == y else ("yes" if any(x in S and y in S for S in ml_res[X]["groups"]) else "no"), trees=0))
        mlg = {x: fo(S) for S in ml_res[X]["groups"] for x in S}
        recg = {x: fo(S) for S in rec_res[X]["groups"] for x in S} if rec_res else {}
        for x in ids:
            g = mlg.get(x)
            st_rows.append(dict(level=X, copy_id=lm[x]["copy_id"], leaf_id=x, species=lm[x]["species"],
                                ml_group_focus_members=";".join(sorted(lm[y]["copy_id"] for y in g)) if g else "unresolved_by_root in the ML tree",
                                ml_group_size_focus=len(g) if g else 0, share_same_group_as_ML=share(same[X][x], npair(X, x, x)) if g else "not assessed: no group in the ML tree",
                                share_unresolved_by_root=share(unr[X][x], npair(X, x, x)),
                                record_rule_group_size=(len(recg[x]) if x in recg else "unresolved or none") if rec_res else "not requested", trees=npair(X, x, x)))
    drows = []
    for S in sorted(ml_dup, key=lambda s: (-len(s), sorted(s))):
        f = fo(S)
        drows.append(dict(n_leaves=len(S), n_focus=len(f), focus_copies=";".join(sorted(lm[y]["copy_id"] for y in f)),
                          share_replicates_same_leaf_set=share(dupc[S], nd[S]), share_replicates_same_focus_set=share(dupf[f], ndf[f]) if f else "",
                          replicates_with_all_leaves=nd[S],
                          leaves=";".join(sorted(S))))
    ctrl = []
    if a.controls and levels:
        X = a.control_level or levels[-1]
        co0, _, _, as0 = tally([ml_text] * a.pos_repeats, [frozenset(ml_set)] * a.pos_repeats)[:4]
        vals = sorted({round(v / as0[X], 6) for v in co0[X].values()}) if as0.get(X) else []
        ctrl.append(dict(control="POS- ML tree repeated %d times" % a.pos_repeats, level=X, value="shares seen: %s" % ", ".join(str(v) for v in vals),
                         judged="PASS" if as0.get(X) and set(vals) <= {0.0, 1.0} else ("not assessable" if not as0.get(X) else "FAIL")))
        rr = random.Random(a.seed + 1)
        texts, maps = [], []
        for i in idx[:a.neg_trees]:
            t = boots[i]
            gt = R.gene_tree_from_newick(t, species_of=species_of)
            labs = sorted(gt.label[k] for k in gt.leaf)
            perm = labs[:]
            rr.shuffle(perm)
            texts.append(t)
            maps.append(dict(zip(labs, perm)))
        coN, _, _, asN = tally(texts, [boot_leaves[i] for i in idx[:a.neg_trees]], maps)[:4]
        pairs = [(x, y) for S in ml_res[X]["groups"] for x in S for y in S if x < y and x in pos and y in pos]
        if pairs and asN.get(X) and assess.get(X):
            real = sum(co[X][p] for p in pairs) / len(pairs) / assess[X]
            negv = sum(coN[X][p] for p in pairs) / len(pairs) / asN[X]
            ctrl.append(dict(control="NEG- leaf labels shuffled within each of %d replicate trees (seed %d)" % (len(texts), a.seed + 1), level=X,
                             value="mean co-membership of the %d ML co-pairs: real %.4f, shuffled %.4f" % (len(pairs), real, negv),
                             judged="PASS (shuffled lower)" if negv < real else "FAIL"))
        else:
            ctrl.append(dict(control="NEG- leaf labels shuffled", level=X, value="no ML co-pair of focus copies or no assessable tree", judged="not assessable"))
    params = dict(levels=levels, roots=roots, outgroup=outgroup, focus=sorted(focus), n=a.n, seed=a.seed, record_support=a.record_support, controls=a.controls,
                  pos_repeats=a.pos_repeats, neg_trees=a.neg_trees, version=__version__)
    S = F.Step(a.out, "comembership", a.guard_config, False, [a.ml_tree, a.replicates, a.leaf_map, a.species_tree] + [x for x in (getattr(a, "sampling", ""),) if x], params)
    S.ask([])
    head = PC.standard_header(set(), a, [], [
        "replicate-tree sampling: %s" % sample,
        "reconciliation: species overlap under every root of {%s}%s; groups at a level = groups identical under every root; a copy whose group changes with the root is unresolved_by_root (counted beside)"
        % (", ".join(roots), (" + outgroup " + ",".join(outgroup)) if outgroup else ""),
        "no support threshold on any tree here (replicate trees carry none); the declared rule on the ML tree (%s) is reported beside, never mixed" % (a.record_support or "not requested"),
        "focus copies (species %s): %d; shares are over the assessable replicate trees of each level that hold the leaf (or both leaves); %d of %d trees used lack a leaf of the ML tree; a group is compared over the leaves present" % (", ".join(sorted(focus)), len(ids), sum(1 for i in idx if boot_leaves[i] != ml_set), nb),
        "a level NOT_ASSESSABLE in a tree (only one lineage below it sampled, or no equivalent node) is not counted for that tree; never guessed"])
    S.write("comembership_info.tsv", info, ["level", "ml_state", "ml_reason", "ml_groups_with_focus_copies", "ml_focus_copies_unresolved_by_root", "replicate_trees_used",
                                             "replicate_trees_assessable", "replicate_trees_lacking_a_leaf", "roots_in_ML_ensemble"], head)
    S.write("comembership_pairs.tsv", co_rows, ["level", "copy_a", "copy_b", "leaf_a", "leaf_b", "share_same_group", "together_in_ML", "trees"], head)
    S.write("comembership_per_copy.tsv", st_rows, ["level", "copy_id", "leaf_id", "species", "ml_group_focus_members", "ml_group_size_focus", "share_same_group_as_ML",
                                                    "share_unresolved_by_root", "record_rule_group_size", "trees"], head)
    S.write("comembership_duplication_nodes.tsv", drows, ["n_leaves", "n_focus", "focus_copies", "share_replicates_same_leaf_set", "share_replicates_same_focus_set", "replicates_with_all_leaves", "leaves"], head)
    if ctrl:
        S.write("comembership_controls.tsv", ctrl, ["control", "level", "value", "judged"], head)
    S.finish()
    print("comembership: %d replicate trees, %d focus copies, levels %s; controls %s" % (nb, len(ids), ",".join(levels), "; ".join(c["judged"] for c in ctrl) or "not run"))
    return 0


def add_commands(sub, common):
    """family comembership"""
    c = common(sub.add_parser("comembership", help="share of bootstrap replicate trees in which two copies fall in the same root-stable group per species-tree level (port of WL22 C01)"))
    c.add_argument("--ml-tree", required=True, help="the ML gene tree (Newick)")
    c.add_argument("--replicates", required=True, help="replicate trees, one Newick per line (e.g. IQ-TREE -wbtl .ufboot)")
    c.add_argument("--leaf-map", required=True, help="table leaf_id, species, copy_id: every tree leaf")
    c.add_argument("--species-tree", required=True, help="species tree with named internal nodes")
    c.add_argument("--levels", required=True, help="comma list of species-tree nodes")
    c.add_argument("--roots", default="min_dup,min_dup_min_loss,midpoint", help="root set (all are applied; groups must agree under every root)")
    c.add_argument("--outgroup", default="", help="comma list of outgroup species: added to the root set when present in a tree")
    c.add_argument("--focus-species", default="", help="species whose copies are reported (default all)")
    c.add_argument("--n", default="all", help="replicate trees used: all, or a number drawn with --seed")
    c.add_argument("--seed", type=int, default=20261130)
    c.add_argument("--record-support", default="", help="support rule of record on the ML tree, reported beside (e.g. 80,95)")
    c.add_argument("--controls", action="store_true", help="POS (ML tree repeated) and NEG (labels shuffled) controls")
    c.add_argument("--control-level", default="", help="level of the controls (default the last level)")
    c.add_argument("--pos-repeats", type=int, default=20)
    c.add_argument("--sampling", default="", help="declared sampling table (what, value)")
    c.add_argument("--scope", default="", help="scope line")
    c.add_argument("--neg-trees", type=int, default=50)
    c.set_defaults(func=cmd_comembership)


def add_comparative(sub, common):
    """comparative topo-weights"""
    t = common(sub.add_parser("topo-weights", help="topology weights of gene trees over 4 or 5 declared groups, unresolved kept apart (port of WL22 topoweight / A01)"))
    t.add_argument("--trees", required=True, help="TSV tree_id, newick, or one Newick per line")
    t.add_argument("--tip-groups", required=True, help="table tip, group [, tree_id]: a row without tree_id holds for every tree")
    t.add_argument("--groups", required=True, help="comma list of 4 or 5 group names, in order")
    t.add_argument("--min-support", default="none", help="comma list of support cut-offs side by side ('none' = no collapse)")
    t.add_argument("--support-index", type=int, default=0, help="which value of 'a/b' support labels")
    t.add_argument("--reference", default="", help="4 groups: the pair of the reference (species-tree) quartet, for the inside / outside test")
    t.add_argument("--positions", default="", help="table tree_id, contig, start0|start, end (stated base)")
    t.add_argument("--regions", default="", help="BED of declared regions (inside / outside)")
    t.add_argument("--scope", default="", help="scope line")
    t.add_argument("--bootstrap", type=int, default=2000)
    t.add_argument("--permutations", type=int, default=9999)
    t.add_argument("--neg-control", action="store_true", help="tips shuffled among groups in every tree")
    t.add_argument("--max-combinations", type=int, default=1_000_000)
    t.add_argument("--seed", type=int, default=20261130)
    t.set_defaults(func=cmd_topo_weights)

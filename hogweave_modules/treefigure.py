"""treefigure: `family tree-figure`: one gene tree drawn with its duplication and speciation nodes and the tree groups of `family trees`
(WL142, 18 Dec 2026). Nothing about an organism, family or label column is in the code: species, short names, colours and labels are declared.

    python -B hogweave_cli.py family tree-figure --tree U01.treefile --leaf-map LEAVES.tsv --species-tree SP.nwk \
        --tree-groups RUN/tree_group_levels.tsv --level N12 --support 80,95 --select old_label=FAM1 --before-label "one label" --out FIG

Leaf map: leaf_id | tip_id, species, copy_id (blank = panel leaf) [, tree_id, species_label (short name on the figure), colour, any label column].
Order of work:
  1 the root(s) of `family trees` (default: every fewest-duplication root, ties kept) are applied to the FULL tree; every internal node is called
    there by species overlap with the grouping code (reconcile.Rooted): a species on two sides of the node = duplication, else speciation;
  2 a node whose call changes with the tied root is 'not assessed', with the number of roots on each side;
  3 the support of the branch above the node is held against the cuts of --support, as in the grouping; it never changes the event, it is shown;
  4 the selected copies are cut out of the full tree under the display root (the first tied root = the one with the fewest losses), and the same
    overlap is read on the drawn copies alone. The symbol is the event of the FULL tree; a node whose event on the drawn copies is another one is
    marked, listed and counted.
A block of copies of one species can come from later duplication or from gene conversion between older copies: the tree alone does not separate them.
Out: tree_figure.png (300 dpi), tree_figure.pdf, tree_figure_nodes.tsv (every internal node of the full tree), tree_figure_values_shown.tsv (one row
per drawn copy), tree_figure_blocks.tsv, tree_figure_caption.txt. matplotlib is needed for the figure only (--no-figure: tables and caption)."""
import collections
import os
import re

from . import contract as K
from . import portcommon as PC
from . import reconcile as R
from . import treefolder as TF

__version__ = "0.1.0 (WL142, 18 Dec 2026)"
INK, GREY, LIGHT, DUP = "#17212E", "#8A949C", "#D1D5DB", "#F2B705"
GROUP_COLOURS = ["#2A9D8F", "#E08A1E", "#8E5EA9", "#B23A6B", "#66a61e", "#a6761d", "#4393c3", "#7f7f00", "#d6604d", "#313695", "#fb8072", "#8c510a"]
SPECIES_COLOURS = ["#2F7FC4", "#DB4530", "#3B3B3B", "#E6AB02", "#1B9E77", "#A6559D", "#80B1D3", "#A6761D"]
NODE_COLS = ["node", "drawn", "symbol_drawn", "event", "event_on_drawn_copies", "events_differ", "event_note", "roots_duplication", "roots_speciation", "species_side_1", "species_side_2",
             "species_other_sides", "shared_species", "species_tree_node", "support", "support_meets_cutoffs", "leaves_below", "drawn_copies_below", "drawn_copies_below_over_roots",
             "drawn_species_side_1", "drawn_species_side_2", "drawn_species_other_sides", "drawn_shared_species", "drawn_class"]
VALUE_COLS = ["row", "leaf_id", "copy_id", "species", "species_label", "species_colour", "group_label", "group", "group_kind", "group_state", "group_colour"]
BLOCK_COLS = ["block", "group_label", "group", "group_kind", "first_row", "last_row", "copies", "copies_per_species", "by_species", "colour"]
NA_EVENT = "not assessed"


# --------------------------------------------------------------------------------------------- events
def overlap(sides):
    """species on more than one side"""
    c = collections.Counter(s for x in sides for s in set(x))
    return sorted(s for s, n in c.items() if n > 1)


def induced(rd, keep):
    """the tree of the kept leaves under one rooted reading -> (top key, {key: kept child keys}, {key: kept leaves}); a key is a branch of the reading"""
    n = {}
    for k in reversed(rd.order):
        n[k] = sum((n[c] for c in rd.kids[k]), []) if rd.kids[k] else ([rd.end[k]] if rd.end[k] in keep else [])

    def down(k):
        while rd.kids[k]:
            c = [x for x in rd.kids[k] if n[x]]
            if len(c) > 1:
                return k
            k = c[0]
        return k
    top, kids = down("root"), {}
    todo = [top]
    while todo:
        k = todo.pop()
        kids[k] = [down(c) for c in rd.kids[k] if n[c]] if rd.kids[k] else []
        todo += kids[k]
    return top, kids, {k: n[k] for k in kids}


def vertex(rd, k):
    return "root" if k == "root" else rd.end[k]


def call_over_roots(calls):
    """calls of one node under every tied root -> (event, note, n duplication, n speciation)"""
    d, s = calls.count("duplication"), calls.count("speciation")
    if d and s:
        return NA_EVENT, "depends on the root: duplication under %d and speciation under %d of the tied roots" % (d, s), d, s
    return ("duplication" if d else "speciation"), "", d, s


def analyse(gt, st, root_list, keep, support):
    """-> dict(nodes, top, kids, rd, leaves): every internal node of the full tree under the display root, with the drawn tree of the kept leaves"""
    full_calls, drawn_calls, drawn_sets = collections.defaultdict(list), collections.defaultdict(list), collections.defaultdict(set)
    show = None
    for _, root in root_list:
        rd = R.Rooted(gt, st, root, "species_overlap", None, 0)
        for k in rd.order:
            if len(rd.kids[k]) > 1:                                       # the top of a file that was rooted elsewhere keeps one branch: not a node
                full_calls[vertex(rd, k)].append(rd.call[k])
        top, kids, below = induced(rd, keep)
        for k, ch in kids.items():
            if ch:
                name = "top" if k == top else vertex(rd, k)                   # the oldest drawn node is one node, wherever the tied root puts it
                drawn_calls[name].append("duplication" if overlap([{gt.leaf[i] for i in below[c]} for c in ch]) else "speciation")
                drawn_sets[name].add(len(below[k]))
        if show is None:
            show = (rd, top, kids, below)
    rd, top, kids, below = show
    cut = R.Rooted(gt, st, root_list[0][1], "species_overlap", support, 0) if support else None
    side = lambda xs, i: ",".join(sorted(xs[i])) if len(xs) > i else ""
    rest = lambda xs: " | ".join(",".join(sorted(x)) for x in xs[2:])
    out = []
    for k in rd.order:
        if len(rd.kids[k]) < 2:
            continue
        sp =[{gt.leaf[i] for i in rd.leaves(c)} for c in rd.kids[k]]
        ev, note, nd, ns = call_over_roots(full_calls[vertex(rd, k)])
        sup = rd.sup[k]
        if cut is None:
            ok = "not assessed: no cut-off declared"
        elif not sup:
            ok = "not assessed: no support value" + (" (the root lies on the branch of a leaf)" if k in cut.terminal else "")
        else:
            ok = "yes" if R._sup_ok(sup, support) else "no"
        r = dict(node="root" if k == "root" else "n%d" % rd.end[k], key=k, drawn="no", symbol_drawn="", event=ev, event_note=note, roots_duplication=nd, roots_speciation=ns,
                 species_side_1=side(sp, 0), species_side_2=side(sp, 1), species_other_sides=rest(sp), shared_species=",".join(overlap(sp)), species_tree_node=rd.M[k],
                 support="/".join("%g" % x for x in sup) if sup else "", support_meets_cutoffs=ok, leaves_below=len(rd.leaves(k)), drawn_copies_below=0,
                 event_on_drawn_copies="not drawn", events_differ="")
        if len(rd.kids[k]) > 2:
            r["event_note"] = "; ".join(x for x in (note, "polytomy of %d branches" % len(rd.kids[k])) if x)
        if kids.get(k):
            name = "top" if k == top else vertex(rd, k)
            ds = [{gt.leaf[i] for i in below[c]} for c in kids[k]]
            de, _, _, _ = call_over_roots(drawn_calls[name])
            one = set().union(*ds)
            r.update(drawn="yes", event_on_drawn_copies=de, events_differ="yes" if de != ev else "no", drawn_copies_below=len(below[k]),
                     drawn_copies_below_over_roots="/".join(map(str, sorted(drawn_sets[name]))), drawn_species_side_1=side(ds, 0), drawn_species_side_2=side(ds, 1),
                     drawn_species_other_sides=rest(ds), drawn_shared_species=",".join(overlap(ds)),
                     drawn_class="speciation" if de == "speciation" else NA_EVENT if de == NA_EVENT else
                     ("later duplication, copies of one species below: %s" % next(iter(one)) if len(one) == 1 else "older duplication, copies of %d drawn species below" % len(one)))
        out.append(r)
    return dict(nodes=out, top=top, kids=kids, below=below, rd=rd)


# --------------------------------------------------------------------------------------------- inputs
def read_leaves(path, tid, tree_leaves):
    rows, cols, _, _ = K.read_tsv(path, with_meta=True)
    lc = "leaf_id" if "leaf_id" in cols else "tip_id"
    miss = [c for c in (lc, "species", "copy_id") if c not in cols]
    if miss:
        raise PC.PortError("%s: leaf map without %s" % (path, ", ".join(miss)))
    if "tree_id" in cols:
        rows = [r for r in rows if r["tree_id"] == tid]
    PC.need_rows(rows, path, "leaf map (rows of tree %s)" % tid)
    PC.unique([r[lc] for r in rows], path, "leaf")
    PC.known(tree_leaves, {r[lc] for r in rows}, "leaf of tree %s" % tid, "the leaf map")
    PC.known({r[lc] for r in rows}, tree_leaves, "leaf of the leaf map", "tree %s" % tid)
    PC.real_ids([r["species"] for r in rows], path, "species of a leaf")
    PC.real_ids([r["copy_id"] for r in rows if r["copy_id"]], path, "copy_id")
    PC.unique([r["copy_id"] for r in rows if r["copy_id"]], path, "copy (one leaf per copy)")
    name, colour = {}, {}
    for what, col, d in (("short name", "species_label", name), ("colour", "colour", colour)):
        for r in rows:
            v = r.get(col) or ""
            if v and d.setdefault(r["species"], v) != v:
                raise PC.PortError("%s: species %s has two values of the %s (column %s): %s, %s" % (path, r["species"], what, col, d[r["species"]], v))
    used = collections.defaultdict(list)
    for s, v in name.items():
        used[v].append(s)
    bad = [v for v, s in used.items() if len(s) > 1]
    if bad:
        raise PC.PortError("%s: species_label %s stands for two species: %s" % (path, bad[0], ", ".join(sorted(used[bad[0]]))))
    bad = sorted(v for v in colour.values() if not re.match(r"^#[0-9A-Fa-f]{6}$", v))
    if bad:
        raise PC.PortError("%s: colour %r is not #RRGGBB" % (path, bad[0]))
    return {r[lc]: r for r in rows}, name, colour, cols


def select(a, leaves, cols):
    """leaf ids of the drawn copies, and the sentence that says how they were chosen"""
    copies = {r["copy_id"]: x for x, r in leaves.items() if r["copy_id"]}
    how, ids = "every copy of the tree with a copy_id", set(copies)
    if a.copies:
        want = [x.strip() for x in a.copies.split(",") if x.strip()]
        how = "%d copies given by id" % len(want)
        if os.path.isfile(a.copies):
            rows = PC.need_rows(K.read_tsv(a.copies), a.copies, "copy list")
            if "copy_id" not in rows[0]:
                raise PC.PortError("%s: copy list without copy_id" % a.copies)
            want = [r["copy_id"] for r in rows]
            how = "%d copies of the list %s" % (len(want), os.path.basename(a.copies))
        PC.unique(want, "--copies", "copy")
        PC.known(want, copies, "copy of --copies", "the tree")
        ids = set(want)
    if a.select:
        col, sep, v = a.select.partition("=")
        if not sep or not v or col not in cols:
            raise PC.PortError("--select needs COLUMN=VALUE with a column of the leaf map (%s)" % ", ".join(cols))
        ids = {c for c in ids if leaves[copies[c]][col] == v}
        how += "" if not a.copies else " and"
        how = ("" if not a.copies else how + " ") + "copies with %s = %s" % (col, v)
    if len(ids) < 2:
        raise PC.PortError("the selection holds %d copies of the tree: a tree needs at least two" % len(ids))
    return {copies[c] for c in ids}, how


def read_groups(path, tid, level, copies):
    rows, cols, _, _ = K.read_tsv(path, with_meta=True)
    miss = [c for c in ("copy_id", "level", "group", "state") if c not in cols]
    if miss:
        raise PC.PortError("%s: tree-group table without %s (give tree_group_levels.tsv of `family trees`)" % (path, ", ".join(miss)))
    PC.need_rows(rows, path, "tree-group table")
    PC.known([level], {r["level"] for r in rows}, "level", "the tree-group table")
    rows = [r for r in rows if r["level"] == level and (not r.get("tree_id") or r["tree_id"] == tid)]
    PC.unique([r["copy_id"] for r in rows], path, "copy at level %s" % level)
    g = {r["copy_id"]: r for r in rows}
    PC.known(copies, g, "copy", "the tree-group table at level %s for tree %s" % (level, tid))
    return g


def parse_root(text):
    if text in ("min_dup", "given", "midpoint"):
        return text
    if text.startswith("outgroup:"):
        sp = [x.strip() for x in text[9:].split(",") if x.strip()]
        if sp:
            return {"outgroup": sp}
    raise PC.PortError("--root is min_dup (the rule of `family trees`), given, midpoint or outgroup:SPECIES[,SPECIES]; not %r" % text)


# --------------------------------------------------------------------------------------------- command
def cmd_tree_figure(a):
    from . import family as F
    try:
        if not a.no_figure:
            try:
                import matplotlib                                       # noqa: F401
            except ImportError:
                raise PC.PortError("the figure needs matplotlib (an optional package of the portable commands): install it, or give --no-figure for the tables and the caption")
        PC.option_range(a, ["width_mm", "row_mm", "dpi"], 1)
        tid = a.tree_id or os.path.splitext(os.path.basename(a.tree))[0]
        with open(a.tree, encoding="utf-8") as fh:
            text = PC.one_tree(fh.read(), "tree file %s" % os.path.basename(a.tree))
        support = None if a.support.strip().lower() == "none" else [PC.number(x, "--support", 0, 100) for x in a.support.split(",")]
        if support and None in support:
            raise PC.PortError("--support needs one number per support value, e.g. 80,95, or none")
        here = TF._check_supports(tid, text, support) if support else [n.label for n in R.parse_newick(text) if not n.children]
        PC.unique(here, "tree %s" % tid, "leaf")
        leaves, name, colour, cols = read_leaves(a.leaf_map, tid, here)
        chosen, how = select(a, leaves, cols)
        group = read_groups(a.tree_groups, tid, a.level, {leaves[x]["copy_id"] for x in chosen})
        with open(a.species_tree, encoding="utf-8") as fh:
            full = R.SpeciesTree(PC.one_tree(fh.read(), "species tree %s" % os.path.basename(a.species_tree)))
        PC.known({r["species"] for r in leaves.values()}, full.bit, "species of the leaf map", "the species tree")
        root = parse_root(a.root)
        gt = R.gene_tree_from_newick(text, species_of=lambda lab: leaves[lab]["species"])
        st = R.prune_species_tree(full, set(gt.leaf.values()))[0]
        root_list = R.roots(gt, st, root, "species_overlap")
        stated = {r["n_tied_roots"] for r in group.values() if r.get("n_tied_roots")}
        if root == "min_dup" and stated and stated != {str(len(root_list))}:
            raise PC.PortError("%s was made with %s tied roots, this tree and species tree give %d: the groups belong to another tree, leaf map or species tree" % (
                a.tree_groups, "/".join(sorted(stated)), len(root_list)))
    except (PC.PortError, F.FamilyError, R.RootError, OSError, ValueError, KeyError) as e:
        return F._fail(e)
    res = analyse(gt, st, root_list, {i for i in gt.leaf if gt.label[i] in chosen}, support)
    page = layout(a, gt, res, leaves, group, name, colour)
    nodes, tips, blocks = res["nodes"], page["tips"], page["blocks"]
    drawn = [r for r in nodes if r["drawn"] == "yes"]
    differ = [r for r in drawn if r["events_differ"] == "yes"]
    cls = collections.Counter(r["drawn_class"].split(",")[0] if not r["drawn_class"].startswith("later") else r["drawn_class"] for r in drawn)
    low = [r for r in drawn if r["support_meets_cutoffs"] != "yes"]
    moves = [r for r in drawn if "/" in r["drawn_copies_below_over_roots"]]
    S_ = F.Step(a.out, "tree-figure", a.guard_config, False, [a.tree, a.leaf_map, a.tree_groups, a.species_tree] + ([a.copies] if a.copies and os.path.isfile(a.copies) else []),
                dict(tree_id=tid, level=a.level, root=a.root, support=a.support, copies=a.copies, select=a.select, later=a.later, version=__version__))
    S_.ask([r["copy_id"] for r in tips])
    count = "; ".join("%s %d" % kv for kv in sorted(cls.items()))
    head = ["tree %s: %d leaves; drawn: %d copies (%s)" % (tid, len(gt.leaf), len(tips), how),
            "event = species overlap on the FULL tree (a species on two sides of the node = duplication, else speciation), the call of the grouping code; under %s" % (
                "every one of %d tied fewest-duplication roots, 'not assessed' when the call changes with the root" % len(root_list) if root == "min_dup" else "the declared root %s" % a.root),
            "event_on_drawn_copies = the same overlap read on the drawn copies alone; %d of %d drawn nodes differ%s" % (len(differ), len(drawn), ": " + PC.short_list([r["node"] for r in differ], 20) if differ else ""),
            "support = value(s) of the branch above the node, cut-offs %s; it does not change the event; drawn nodes that do not reach the cut-offs or have no value: %d of %d" % (a.support, len(low), len(drawn)),
            "display root: %s; drawn nodes that hold other copies under another tied root: %d (%s)" % (root_list[0][0], len(moves), PC.short_list([r["node"] for r in moves], 20) or "none"),
            "on the drawn copies: %s" % count,
            "copies of one species in one block can come from later duplication or from gene conversion between older copies; the tree alone does not separate them"]
    figures = [] if a.no_figure else draw(a, gt, res, page, S_.page.mark, S_.out)       # sets symbol_drawn of every drawn node
    for r in drawn:
        r["symbol_drawn"] = r["symbol_drawn"] or "no figure (--no-figure)"
    S_.write("tree_figure_nodes.tsv", nodes, NODE_COLS, head)
    S_.write("tree_figure_values_shown.tsv", tips, VALUE_COLS, head)
    S_.write("tree_figure_blocks.tsv", blocks, BLOCK_COLS, head)
    cap = os.path.join(S_.out, "tree_figure_caption.txt")
    with open(cap, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(caption(a, gt, res, tips, blocks, len(root_list), how, page, name) + "\n")
    S_.files += [cap] + figures
    S_.finish()
    print("tree-figure: %d copies in %d blocks; %s; events that differ between full and drawn tree: %d; tied roots %d" % (len(tips), len(blocks), count, len(differ), len(root_list)))
    return 0


def layout(a, gt, res, leaves, group, name, colour):
    """order of the drawn copies, colours, blocks, position along the branches -> dict"""
    rd, kids, below = res["rd"], res["kids"], res["below"]
    lab = lambda k: min(gt.label[i] for i in below[k])
    for k in kids:
        kids[k].sort(key=lambda c: (-len(below[c]), lab(c)))
    order, todo = [], [res["top"]]
    while todo:
        k = todo.pop()
        if kids[k]:
            todo += reversed(kids[k])
        else:
            order.append(k)
    species = sorted({leaves[gt.label[rd.end[k]]]["species"] for k in order})
    free = [c for c in SPECIES_COLOURS if c.lower() not in {x.lower() for x in colour.values()}]
    col = {s: colour.get(s) or free.pop(0) if colour.get(s) or free else GREY for s in species}
    tips, glab, gcol = [], {}, {}
    for i, k in enumerate(order):
        r = leaves[gt.label[rd.end[k]]]
        g = group[r["copy_id"]]
        gid = "" if PC.no_group(g["group"]) else g["group"]
        if gid and gid not in glab:
            glab[gid] = "%s %d" % (a.group_name, len(glab) + 1)
            gcol[gid] = GROUP_COLOURS[(len(glab) - 1) % len(GROUP_COLOURS)]
        tips.append(dict(row=i + 1, key=k, leaf_id=gt.label[rd.end[k]], copy_id=r["copy_id"], species=r["species"], species_label=name.get(r["species"], r["species"]),
                         species_colour=col[r["species"]], group_label=glab.get(gid, "no group"), group=gid, group_kind=g.get("kind", ""), group_state=g["state"], group_colour=gcol.get(gid, GREY)))
    blocks = []
    for t in tips:
        if not blocks or blocks[-1]["group"] != t["group"]:
            blocks.append(dict(block=len(blocks) + 1, group_label=t["group_label"], group=t["group"], group_kind=t["group_kind"], first_row=t["row"], colour=t["group_colour"], rows=[]))
        blocks[-1]["rows"].append(t)
    parts = collections.Counter(b["group"] for b in blocks)
    seen = collections.Counter()
    for b in blocks:
        n = collections.Counter(t["species_label"] for t in b["rows"])
        b.update(n=n, last_row=b["rows"][-1]["row"], copies=len(b["rows"]), copies_per_species=", ".join("%d %s" % (n[s], s) for s in sorted(n)))
        if b["group"] and parts[b["group"]] > 1:                         # one group in several places of the drawn tree is said, never merged
            seen[b["group"]] += 1
            b["group_label"] += " (part %d of %d)" % (seen[b["group"]], parts[b["group"]])
        runs = sum(1 for x, y in zip([None] + [t["species"] for t in b["rows"]], [t["species"] for t in b["rows"]]) if x != y)
        b["by_species"] = "yes" if len(n) > 1 and runs == len(n) and max(n.values()) > 1 else "no"
    # branch positions: distance from the oldest drawn node; a tree without lengths is drawn by steps
    par = {c: k for k in kids for c in kids[k]}
    dist = {}

    def length(k):
        if k == "root":
            return 0.0
        u, v = (int(x) for x in k[1:].split("-"))
        e = gt.len.get(frozenset((u, v)), 0.0)
        return e / 2 if rd.par[k] == "root" else e
    for k in kids:                                                       # parents come before children
        d, x = 0.0, k
        while k != res["top"] and x != par[k]:
            d += length(x)
            x = rd.par[x]
        dist[k] = 0.0 if k == res["top"] else dist[par[k]] + d
    has_len = max(dist.values()) > 0
    if not has_len:
        for k in kids:
            dist[k] = 0 if k == res["top"] else dist[par[k]] + 1
    gof = {t["key"]: t["group"] for t in tips}
    one = {}
    for k in sorted(kids, key=lambda k: len(below[k])):
        one[k] = {gof[k]} if not kids[k] else set().union(*[one[c] for c in kids[k]])
    return dict(tips=tips, blocks=blocks, dist=dist, has_length=has_len, par=par, branch={k: gcol.get(next(iter(s)), INK) if len(s) == 1 else INK for k, s in one.items()},
                species=[(s, name.get(s, s), col[s]) for s in species], hidden=0)


def caption(a, gt, res, tips, blocks, n_roots, how, page, name):
    drawn = [r for r in res["nodes"] if r["drawn"] == "yes"]
    d = collections.Counter(r["event"] for r in drawn)
    low = sum(1 for r in drawn if r["support_meets_cutoffs"] != "yes")
    differ = [r["node"] for r in drawn if r["events_differ"] == "yes"]
    later = collections.Counter(name.get(r["drawn_class"].rsplit(": ", 1)[1], r["drawn_class"].rsplit(": ", 1)[1]) for r in drawn if r["drawn_class"].startswith("later"))
    moves = sum(1 for r in drawn if "/" in r["drawn_copies_below_over_roots"])
    s = ["DRAFT CAPTION (numbers computed from the tables of this run; edit the wording).",
         "Gene tree of %d copies (%s), cut out of a tree of %d sequences. Squares, duplication nodes (%d); open circles, speciation nodes (%d)%s." % (
             len(tips), how, len(gt.leaf), d["duplication"], d["speciation"], "; diamonds, nodes whose event is not assessed because it changes with the root (%d)" % d[NA_EVENT] if d[NA_EVENT] else ""),
         "A node is a duplication when a species stands on two sides of it in the full tree, and a speciation otherwise; %s." % (
             "the call holds under every one of %d tied fewest-duplication roots unless marked" % n_roots if a.root == "min_dup" else "the tree was rooted as declared (%s)" % a.root),
         "Grey symbols (%d of %d nodes): the branch above the node does not reach the support cut-offs (%s) or has no support value." % (low, len(drawn), a.support)]
    if later:
        s.append("Duplications with copies of one drawn species only below them: %s.%s" % (", ".join("%d %s" % (n, k) for k, n in sorted(later.items())),
                                                                                 " Where they lie too close to draw, the first node of the clade carries the symbol and %d later nodes have none." % page["hidden"] if page["hidden"] else ""))
    if differ:
        s.append("At %d nodes (%s; asterisk) the event of the full tree differs from the event read on the drawn copies alone; the symbol shows the full tree." % (len(differ), ", ".join(differ)))
    if moves:
        s.append("The position of the root is not settled: %d of the drawn nodes hold other copies under another tied root." % moves)
    s.append("Coloured bars, tree groups at level %s: %s." % (a.level, "; ".join("%s%s, %s" % (b["group_label"], " (%s)" % b["group_kind"] if b["group_kind"] not in ("", "hog") else "", b["copies_per_species"]) for b in blocks)))
    s.append("A block in which the copies of one species stand together can mean duplication after the species split or gene conversion between older copies; the tree alone does not separate them.")
    s.append("Dots, copies by species. %s" % ("Horizontal branches are to scale; grey lines only lead to the dots." if page["has_length"] else "The tree has no branch lengths; nodes are drawn by steps."))
    return "\n".join(s)


# --------------------------------------------------------------------------------------------- drawing
def pretty(s):
    """a Latin binomial (Genus_species) in italics; any other name as given"""
    return r"$\mathit{%s}$" % re.sub(r"[_ ]", r"\\ ", s) if re.match(r"^[A-Z][a-z]*\.?[_ ][a-z]+$", s) else s


def draw(a, gt, res, page, mark, out):
    from . import figstyle as S
    from matplotlib.patches import Rectangle
    S.setup()
    tips, blocks, kids, dist, par = page["tips"], page["blocks"], res["kids"], page["dist"], page["par"]
    nodes = {r["key"]: r for r in res["nodes"] if r["drawn"] == "yes"}
    fs, M = a.font_size, 2.3                                              # text size (pt), symbol size (mm)
    probe = S.new_figure(100, 100)
    wide = lambda s, bold=False: S.text_width_mm(probe, S.text_mm(probe, 0, 0, s, fontsize=fs, fontweight="bold" if bold else "normal"))
    title = lambda b: b["group_label"] + (" (%s)" % b["group_kind"] if b["group_kind"] not in ("", "hog") else "")
    per = lambda b: ", ".join("%d %s" % (b["n"][s], pretty(s)) for s in sorted(b["n"]))
    note = "copies stand together by species *"
    tw = max(wide(title(b), True) for b in blocks) + 3
    right = 5 + tw + max([wide(per(b)) for b in blocks] + [wide(note) - tw if any(b["by_species"] == "yes" for b in blocks) else 0]) + 1
    ids = max(wide(t["copy_id"]) for t in tips) + 1.5 if a.show_copy_ids else 0
    n = "%d copies" % len(tips)
    left = max(wide(x, True) for x in (a.before_label, n, "Before")) + 13 if a.before_label else 2.5
    W = max(a.width_mm, left + 45 + ids + right + 2)                      # the page grows when the texts need it; nothing is cut
    # key entries, only for what is on the page
    later = collections.defaultdict(list)
    for k in kids:                                                        # one-species clades: the first node of each, and all its later duplications
        if k in nodes and nodes[k]["drawn_class"].startswith("later"):
            x = k
            while x in par and nodes[par[x]]["drawn_class"].startswith("later"):
                x = par[x]
            later[x].append(k)
    row, y, cur = a.row_mm, {}, 0.0
    for i, t in enumerate(tips):
        cur += row * (1.6 if i and t["group"] != tips[i - 1]["group"] else 1.0) if i else 0.0
        y[t["key"]] = cur
    for k in sorted(kids, key=lambda k: len(res["below"][k])):
        if kids[k]:
            y[k] = (y[kids[k][0]] + y[kids[k][-1]]) / 2
    x0, x1 = left + M, W - right - ids - 4
    mx = max(dist.values())
    X = {k: x0 + dist[k] / mx * (x1 - x0 - 2) for k in kids}
    shown, hidden = set(nodes), 0
    for first, ks in later.items():
        close = any(abs(X[p] - X[q]) < 1.5 * M and abs(y[p] - y[q]) < 1.5 * M for i, p in enumerate(ks) for q in ks[i + 1:])
        if len(ks) > 1 and (a.later == "first" or (a.later == "auto" and close)):
            shown -= set(ks) - {first}
            hidden += len(ks) - 1
    grey = lambda r: r["support_meets_cutoffs"] != "yes"

    def style(r):
        ev, low = r["event"], grey(r)
        return dict(marker={"duplication": "s", "speciation": "o"}.get(ev, "D"), facecolor="white" if low or ev != "duplication" else DUP, edgecolor=GREY if low else INK)
    ev = {(nodes[k]["event"], grey(nodes[k])) for k in shown}
    key = [(dict(marker=m, facecolor=fc, edgecolor=ec), t) for e, lo, m, fc, ec, t in (
        ("duplication", False, "s", DUP, INK, "duplication: a species on both sides"), ("speciation", False, "o", "white", INK, "speciation: no species on both sides"),
        ("duplication", True, "s", "white", GREY, "duplication, support below cut-off or none"), ("speciation", True, "o", "white", GREY, "speciation, support below cut-off or none"),
        (NA_EVENT, False, "D", "white", INK, "event not assessed: changes with the root"), (NA_EVENT, True, "D", "white", GREY, "event not assessed (root), low support"))
        if (e, lo) in ev]
    key += [(dict(marker="o", facecolor=c, edgecolor=c), pretty(nm)) for _, nm, c in page["species"]]
    foot = []
    if hidden:
        foot.append("Later duplications lie too close to draw: in a dense clade of one species only the first node has a symbol; %d later nodes have none (node table)." % hidden)
    if any(nodes[k]["events_differ"] == "yes" for k in shown):
        foot.append("* at a node: the event on the drawn copies alone differs from the full tree; the symbol shows the full tree.")
    if any(b["by_species"] == "yes" for b in blocks):
        foot.append("* at a block: later duplication or gene conversion; the tree alone does not separate them.")
    if mark != "IDENTITY BOUND":
        foot.append("guard: " + mark)
    # break the key and the foot lines to the page width
    lines, x = [[]], 2.0
    for st_, t in key:
        w = 4.5 + wide(t) + 4
        if x + w > W and lines[-1]:
            lines.append([])
            x = 2.0
        lines[-1].append((x, st_, t))
        x += w
    wrapped = []
    for t in foot:
        cur_ = ""
        for word in t.split(" "):
            if cur_ and wide(cur_ + " " + word) > W - 4:
                wrapped.append(cur_)
                cur_ = word
            else:
                cur_ = (cur_ + " " + word).strip()
        wrapped.append(cur_)
    lh = fs * 0.3528 * 1.45
    top = 2 + len(lines) * (lh + 1) + 3
    H = top + max(y.values()) + 6 + (4 if page["has_length"] else 0) + len(wrapped) * lh + 2
    import matplotlib.pyplot as plt
    plt.close(probe)
    fig = S.new_figure(W, H)
    ax = S.canvas_mm(fig, 0, 0, W, H)
    size = (M / 25.4 * 72) ** 2
    for i, ln in enumerate(lines):
        for x, st_, t in ln:
            yy = 2 + lh / 2 + i * (lh + 1)
            ax.scatter([x + 1.5], [yy], s=size * 0.8, lw=1.0, zorder=5, **st_)
            ax.text(x + 4, yy, t, fontsize=fs, va="center")
    Y = lambda k: top + y[k]
    for k in kids:
        if not kids[k]:
            continue
        ax.plot([X[k]] * 2, [Y(kids[k][0]), Y(kids[k][-1])], color=page["branch"][k], lw=1.1, solid_capstyle="round", zorder=2)
        for c in kids[k]:
            ax.plot([X[k], X[c]], [Y(c)] * 2, color=page["branch"][c], lw=1.1, solid_capstyle="round", zorder=2)
    dot = x1 + 1.5
    for t in tips:
        ax.plot([X[t["key"]], dot], [Y(t["key"])] * 2, color=LIGHT, lw=0.4, zorder=1)
        ax.scatter([dot], [Y(t["key"])], s=size * 0.55, color=t["species_colour"], lw=0, zorder=3)
        if a.show_copy_ids:
            ax.text(dot + 1.6, Y(t["key"]), t["copy_id"], fontsize=fs, va="center", color=INK)
    for k, r in nodes.items():
        r["symbol_drawn"] = "yes" if k in shown else "no: later duplication, the first node of the clade stands for it"
        if k in shown:
            ax.scatter([X[k]], [Y(k)], s=size, lw=1.0, zorder=6, **style(r))
            if r["events_differ"] == "yes":
                ax.text(X[k] + M * 0.7, Y(k) - M * 0.5, "*", fontsize=fs + 3, va="center", fontweight="bold", zorder=7)
    bx = dot + 2.5 + ids
    for b in blocks:
        y0, y1 = Y(b["rows"][0]["key"]), Y(b["rows"][-1]["key"])
        ax.add_patch(Rectangle((bx, y0 - row * 0.38), 1.1, y1 - y0 + row * 0.76, fc=b["colour"], lw=0))
        two = b["by_species"] == "yes" and b["copies"] > 2
        mid = (y0 + y1) / 2 - (lh / 2 if two else 0)
        ax.text(bx + 2.5, mid, title(b), fontsize=fs, fontweight="bold", color=b["colour"], va="center")
        ax.text(bx + 2.5 + tw, mid, per(b), fontsize=fs, va="center")
        if two:
            ax.text(bx + 2.5, mid + lh, note, fontsize=fs, va="center", color=GREY)
    if a.before_label:
        mid = Y(res["top"])
        bw = left - 9
        ax.add_patch(Rectangle((1.5, mid - 2 * lh), bw, 4 * lh, fc="#EEF1F4", lw=0))
        for dy, t, c in ((-lh, "Before", GREY), (0.1, a.before_label, INK), (lh, n, INK)):
            ax.text(1.5 + bw / 2, mid + dy, t, fontsize=fs, fontweight="bold", ha="center", va="center", color=c)
        ax.annotate("", xy=(left - 0.6, mid), xytext=(1.5 + bw + 0.8, mid), arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.0, shrinkA=0, shrinkB=0))
    yy = top + max(y.values()) + 4
    if page["has_length"]:
        step = S.nice_step(mx, 5)
        ax.plot([x0, x0 + step / mx * (x1 - x0 - 2)], [yy] * 2, color=INK, lw=0.8)
        ax.text(x0 + step / mx * (x1 - x0 - 2) + 1.2, yy, "%g (branch length of the tree file)" % step, fontsize=fs, va="center")
        yy += 4
    for i, t in enumerate(wrapped):
        ax.text(2, yy + lh / 2 + i * lh, t, fontsize=fs, va="center", color=INK)
    files = S.save(fig, os.path.join(out, "tree_figure"), dpi=int(a.dpi))
    plt.close(fig)
    page["hidden"] = hidden
    return files


def add_commands(sub, common):
    s = common(sub.add_parser("tree-figure", help="figure of one gene tree: duplication and speciation nodes called on the full tree, tree groups as blocks, selected copies drawn"))
    s.add_argument("--tree", required=True, help="one gene tree (Newick)")
    s.add_argument("--tree-id", default="", help="id of the tree in the leaf map and the tree-group table (default: file name without suffix)")
    s.add_argument("--leaf-map", required=True, help="leaf_id | tip_id, species, copy_id (blank = panel leaf) [, tree_id, species_label, colour #RRGGBB, any label column]: every leaf")
    s.add_argument("--species-tree", required=True, help="species tree of `family trees` (Newick, named internal nodes)")
    s.add_argument("--tree-groups", required=True, help="tree_group_levels.tsv of `family trees`")
    s.add_argument("--level", required=True, help="level of the groups drawn as blocks")
    s.add_argument("--copies", default="", help="drawn copies: comma list of copy ids, or a table with copy_id")
    s.add_argument("--select", default="", help="drawn copies: COLUMN=VALUE on the leaf map (e.g. an old label)")
    s.add_argument("--root", default="min_dup", help="min_dup (default: the rule of `family trees`, ties kept) | given | midpoint | outgroup:SPECIES[,SPECIES]")
    s.add_argument("--support", default="80,95", help="one cut per support value of the branch labels, or none")
    s.add_argument("--later", choices=["auto", "all", "first"], default="auto", help="symbols of later duplications inside a one-species clade: auto = the first node only when they would overlap")
    s.add_argument("--group-name", default="Group", help="word before the number of a block, e.g. 'Ancestral gene'")
    s.add_argument("--before-label", default="", help="text of the box 'Before' (e.g. 'one label'); the number of copies is added; default no box")
    s.add_argument("--show-copy-ids", action="store_true")
    s.add_argument("--font-size", type=float, default=7.0)
    s.add_argument("--row-mm", type=float, default=3.4)
    s.add_argument("--width-mm", type=float, default=183.0, help="least page width; the page grows when the texts need it")
    s.add_argument("--dpi", type=float, default=300)
    s.add_argument("--no-figure", action="store_true", help="tables and caption only (no matplotlib)")
    s.set_defaults(func=cmd_tree_figure, guarded_by_step=True)
    return [s]

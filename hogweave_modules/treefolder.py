"""treefolder: the second entry of `family trees`: tree groups of every catalogue copy from a folder of gene trees, a leaf map and the
catalogue; no B4 folder, no family file, no fixed path (core of lane WL142 MS09 ms09_groups.py, 18 Dec 2026).

    python -B hogweave_cli.py family trees --catalogue RUN/catalogue.tsv --tree-folder TREES --leaf-map LEAVES.tsv --species-tree SP.nwk \
        --levels N12,N0 --support 80,95 --scratch SCRATCH --out RUN

Tree files: <tree folder>/<tree_id><suffix> or <tree folder>/<tree_id>/<tree_id><suffix> (suffix default .treefile). One tree per file; trees are
read, never built. Leaf map: tree_id (may be left out for ONE tree), leaf_id | tip_id, species, copy_id [, member_id]. copy_id is the catalogue id of
the leaf; blank = a panel leaf of another species. A copy_id that is not in the catalogue stops the run.
Rule (gfcgraph 0.7.7, the author's root rule): every fewest-duplication root, ties kept; a node is a duplication when its sides share a species; it
counts only when every support value reaches its cut (--support, one cut per value of 'a/b' labels), else it is unresolved and its group is
'residual'. Groups are cut at each level (a node of the species tree) and held over the catalogue copies only. A copy has a group when its member set
is the same under every tied root, else it is unresolved_by_root. Group id = <level>.g + 8 hex of the md5 of the sorted member ids (member_id when the
leaf map has it, else copy_id), so ids are comparable between runs. Not run here: stability over other panels or topologies.
--scratch is required: one file per finished tree is kept there, and a rerun with the same tree, leaf map, species tree and settings takes it from
there."""
import collections
import hashlib
import json
import os

from . import contract as K
from . import portcommon as PC
from . import reconcile as R
from . import subsettrees as ST

__version__ = "0.1.0 (WL142 MS09 group core, 18 Dec 2026)"
LEVEL_COLS = ["copy_id", "tree_id", "leaf_id", "level", "group", "kind", "group_size", "group_leaves_all_species", "flags", "state", "n_tied_roots"]


def _md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def group_id(level, members):
    return "%s.g%s" % (level, hashlib.md5(";".join(sorted(members)).encode()).hexdigest()[:8])


def groups_of_tree(text, leaves, full, levels, support):
    """text: Newick; leaves: {leaf id: dict(species, copy_id, member)} (copy_id '' = panel leaf) -> rows of every catalogue copy x level, number of
    tied roots"""
    gt = R.gene_tree_from_newick(text, species_of=lambda lab: leaves[lab]["species"])
    taxa = set(gt.leaf.values())
    st = R.prune_species_tree(full, taxa)[0] if len(taxa) < len(full.leaves) else full
    nodes = {X: ST.level_node(full, X, st, taxa) for X in levels}
    root_list = R.roots(gt, st, "min_dup", "species_overlap")
    got = {X: collections.defaultdict(list) for X in levels}
    for _, root in root_list:
        reading = R.Rooted(gt, st, root, "species_overlap", support, 0)
        for X, (node, _why) in nodes.items():
            if node is None:
                continue
            for g in ST.hogs(reading, node):
                cat = [gt.label[i] for i in g["leaves"] if leaves[gt.label[i]]["copy_id"]]
                mem = tuple(sorted(leaves[x]["member"] for x in cat))
                for x in cat:
                    got[X][x].append((mem, g["kind"], ";".join(g["flags"]), len(g["leaves"])))
    out, n = [], len(root_list)
    for leaf in sorted(leaves):
        if not leaves[leaf]["copy_id"]:
            continue
        for X, (node, why) in nodes.items():
            r = dict(copy_id=leaves[leaf]["copy_id"], leaf_id=leaf, level=X, group="", kind="", group_size="", group_leaves_all_species="", flags="", n_tied_roots=n)
            v = got[X][leaf]
            sets = {x[0] for x in v}
            if node is None:
                r["state"] = "not assessed: " + why
            elif len(v) < n:
                r["state"] = "not assessed: species of the copy is not below the level"
            elif len(sets) > 1:
                r["state"] = "unresolved_by_root (%d different member sets over %d tied roots)" % (len(sets), n)
            else:
                kind = "residual" if any(x[1] == "residual" for x in v) else v[0][1]
                r.update(group=group_id(X, v[0][0]), kind=kind, group_size=len(v[0][0]), group_leaves_all_species="/".join(sorted({str(x[3]) for x in v})),
                         flags=v[0][2], state="in_residual_group" if kind == "residual" else "assigned_root_stable_group")
            out.append(r)
    return out, n


def find_trees(folder, suffix):
    if not os.path.isdir(folder):
        raise PC.PortError("--tree-folder %s is not a folder" % folder)
    out = []
    for n in sorted(os.listdir(folder)):
        p = os.path.join(folder, n)
        if os.path.isfile(p) and n.endswith(suffix):
            out.append((n[:-len(suffix)], p))
        elif os.path.isfile(os.path.join(p, n + suffix)):
            out.append((n, os.path.join(p, n + suffix)))
    PC.need_rows(out, folder, "tree folder (files *%s)" % suffix)
    PC.unique([t for t, _ in out], folder, "tree")
    return dict(out)


def read_leaf_map(path, trees, cat_ids):
    rows, cols, _, _ = K.read_tsv(path, with_meta=True)
    lc = "leaf_id" if "leaf_id" in cols else "tip_id"
    miss = [c for c in (lc, "species", "copy_id") if c not in cols]
    if miss:
        raise PC.PortError("%s: leaf map without %s" % (path, ", ".join(miss)))
    PC.need_rows(rows, path, "leaf map")
    if "tree_id" not in cols and len(trees) > 1:
        raise PC.PortError("%s: leaf map without tree_id for %d trees" % (path, len(trees)))
    only = next(iter(trees)) if "tree_id" not in cols else ""
    for r in rows:
        r["_tree"] = only or r["tree_id"]
        if PC.no_group(r["_tree"]) or PC.no_group(r["species"]):
            raise PC.PortError("%s: leaf %s has no tree or no species" % (path, r[lc]))
    PC.unique([(r["_tree"], r[lc]) for r in rows], path, "tree / leaf")
    PC.unique([r["copy_id"] for r in rows if r["copy_id"]], path, "copy (one leaf per copy)")
    PC.real_ids([r["member_id"] for r in rows if r["copy_id"] and r.get("member_id")], path, "member_id of a catalogue copy")
    PC.unique([r.get("member_id") or r["copy_id"] for r in rows if r["copy_id"]], path, "id used for the group ids (member_id, else copy_id)")
    PC.known({r["copy_id"] for r in rows if r["copy_id"]}, cat_ids, "copy of the leaf map", "the catalogue; a panel leaf has a blank copy_id")
    PC.known({r["_tree"] for r in rows}, trees, "tree of the leaf map", "the tree folder")
    PC.known(trees, {r["_tree"] for r in rows}, "tree of the tree folder", "the leaf map")
    out = collections.defaultdict(dict)
    for r in rows:
        out[r["_tree"]][r[lc]] = dict(species=r["species"], copy_id=r["copy_id"], member=r.get("member_id") or r["copy_id"])
    return out


def _check_supports(tid, text, support):
    """duplicate leaves, one support value per cut, the same scale -> leaves of the tree"""
    for i, cut in enumerate(support):
        info = ST.check_trees([(tid, text)], [cut], i)[tid]
        if info["supports"] and all(v is None for v in info["supports"]):
            raise PC.PortError("tree %s has no support value %d on its internal branches, but --support asks for %d" % (tid, i + 1, len(support)))
    return info["leaves"]


def _inside(p, folder):
    p, folder = (os.path.normcase(os.path.realpath(x)) for x in (p, folder))
    return p == folder or p.startswith(folder + os.sep)


def cmd_tree_folder(a):
    from . import family as F
    try:
        for n in ("tree_folder", "leaf_map", "species_tree", "levels", "scratch"):
            if not getattr(a, n):
                raise PC.PortError("--%s is required (or give --b4-dir and --family for a B4 folder)" % n.replace("_", "-"))
        if a.b4_dir:
            raise PC.PortError("--tree-folder and --b4-dir are two entries: give one")
        if _inside(a.scratch, a.out) or _inside(a.scratch, a.tree_folder):
            raise PC.PortError("--scratch must lie outside --out and the tree folder")
        cat, prov = F.read_catalogue(a.catalogue)
        PC.need_rows(cat, a.catalogue, "catalogue")
        trees = find_trees(a.tree_folder, a.tree_suffix)
        leaves = read_leaf_map(a.leaf_map, trees, {c["copy_id"] for c in cat})
        with open(a.species_tree, encoding="utf-8") as fh:
            full = R.SpeciesTree(PC.one_tree(fh.read(), "species tree %s" % os.path.basename(a.species_tree)))
        levels = [x.strip() for x in a.levels.split(",") if x.strip()]
        PC.need_rows(levels, "--levels", "level list")
        PC.unique(levels, "--levels", "level")
        PC.known(levels, full.mask, "level", "the species tree")
        PC.known({v["species"] for d in leaves.values() for v in d.values()}, full.bit, "species of the leaf map", "the species tree")
        support = [PC.number(x, "--support", 0, 100) for x in a.support.split(",")]
        if None in support:
            raise PC.PortError("--support needs one number per support value, e.g. 80,95")
        os.makedirs(a.scratch, exist_ok=True)
        rows, info, reused, sp_md5 = [], [], 0, _md5(a.species_tree)
        for tid, path in trees.items():
            with open(path, encoding="utf-8") as fh:
                text = PC.one_tree(fh.read(), "tree file %s" % os.path.basename(path))
            here = _check_supports(tid, text, support)
            PC.known(here, leaves[tid], "leaf of tree %s" % tid, "the leaf map")
            PC.known(leaves[tid], here, "leaf of the leaf map", "tree %s" % tid)
            members = sorted((x, v["species"], v["copy_id"], v["member"]) for x, v in leaves[tid].items())
            key = hashlib.md5(json.dumps([__version__, _md5(path), members, sp_md5, levels, support]).encode()).hexdigest()
            part, done = os.path.join(a.scratch, "tree_groups_%s.json" % tid), None
            if os.path.isfile(part):
                with open(part, encoding="utf-8") as fh:
                    done = json.load(fh)
            if done and done.get("key") == key:
                got, n_roots = done["rows"], done["n_tied_roots"]
                reused += 1
            else:
                got, n_roots = groups_of_tree(text, leaves[tid], full, levels, support)
                with open(part + ".part", "w", encoding="utf-8", newline="\n") as fh:
                    json.dump(dict(key=key, rows=got, n_tied_roots=n_roots), fh)
                os.replace(part + ".part", part)
            rows += [dict(r, tree_id=tid) for r in got]
            info.append(dict(tree_id=tid, leaves=len(here), catalogue_copies=sum(1 for v in leaves[tid].values() if v["copy_id"]), n_tied_roots=n_roots, tree_md5=_md5(path)))
    except (PC.PortError, F.FamilyError, R.RootError, OSError, ValueError, KeyError) as e:
        return F._fail(e)
    by = {(r["copy_id"], r["level"]): r for r in rows}
    out = []
    for c in cat:
        r = by.get((c["copy_id"], levels[0]))
        if r is None:
            out.append(dict(copy_id=c["copy_id"], unit_ids=c["unit_ids"], tree_group="", state="not assessed: copy is a leaf of no tree of the folder"))
            continue
        out.append(dict(copy_id=c["copy_id"], unit_ids=c["unit_ids"], subset_id=r["tree_id"], leaf_id=r["leaf_id"], tree_group=r["group"], group_kind=r["kind"],
                        group_N0=by.get((c["copy_id"], "N0"), {}).get("group", ""), assignment_state=r["state"].split(" (")[0],
                        state=("in a tree group (kind %s)" % r["kind"]) if r["group"] else "not in a tree group: " + r["state"]))
    S = F.Step(a.out, "trees", a.guard_config, bool(prov.get("label_seeded")), [a.catalogue, a.leaf_map, a.species_tree] + list(trees.values()),
               dict(levels=levels, support=support, roots="min_dup, ties kept", call="species_overlap", version=__version__))
    S.ask([r["copy_id"] for r in out])
    cnt = collections.Counter(r["state"].split(" (")[0] for r in out)
    head = ["trees are read from --tree-folder, not built here; every catalogue copy has a row",
            "groups under the author root rule: every fewest-duplication root, ties kept; a duplication counts only with every support value >= its cut (%s), else its group is residual" % a.support,
            "tree_group is at level %s (the first of --levels %s); every level in tree_group_levels.tsv; groups are held over the catalogue copies" % (levels[0], a.levels),
            "not run: stability over other taxon panels or topologies; a group is a statement about these trees",
            "copies: %s" % "; ".join("%s %d" % kv for kv in sorted(cnt.items()))]
    S.write("tree_groups.tsv", out, F.TREE_COLS, head)
    S.write("tree_group_levels.tsv", rows, LEVEL_COLS, head)
    S.write("tree_folder_trees.tsv", info, ["tree_id", "leaves", "catalogue_copies", "n_tied_roots", "tree_md5"], head)
    S.finish()
    print("trees: %d trees (%d taken from the scratch folder); %d copies, %d in a tree group at %s" % (
        len(trees), reused, len(out), sum(1 for r in out if r["tree_group"]), levels[0]))
    return 0


def add_arguments(t):
    t.add_argument("--tree-folder", default="", help="folder of gene trees: <tree_id>.treefile or <tree_id>/<tree_id>.treefile")
    t.add_argument("--tree-suffix", default=".treefile")
    t.add_argument("--leaf-map", default="", help="table tree_id (not needed for one tree), leaf_id | tip_id, species, copy_id (blank = panel leaf) [, member_id]")
    t.add_argument("--species-tree", default="", help="species tree (Newick) with named internal nodes")
    t.add_argument("--levels", default="", help="comma list of species-tree nodes; the first one gives tree_group")
    t.add_argument("--support", default="80,95", help="one cut per support value of the branch labels (default 80,95 for SH-aLRT / UFBoot)")
    t.add_argument("--scratch", default="", help="required with --tree-folder: one file per finished tree; a rerun takes unchanged trees from it")

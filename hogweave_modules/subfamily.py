"""subfamily: subfamily tables of a declared unit table (port of lane WL52, s10 layer 1 and the s22b domain-variation grouping; lane WL142 MS25).

    python -B hogweave_cli.py family subfamilies --units U.tsv --catalogue OUT/catalogue.tsv --levels OUT/levels.tsv \
        --tree-groups OUT/tree_groups.tsv --out SUB
    python -B hogweave_cli.py family subfamilies --units U.tsv --reference-tree REF.nwk --leaf-map LEAVES.tsv --references REFS.tsv \
        --outgroup-class OUTGROUP --architecture ARCH.tsv --class-requires REQ.tsv --out SUB
    python -B hogweave_cli.py family subfamilies --units U.tsv --declared D.tsv --declared-col subfamily --out SUB

A subfamily comes from ONE source per run, never from a keyword or a name:
  tree        the tree group of each copy (table of `family trees`); one tree-group scheme per run, mixed schemes refused;
  reference   the reference-anchored clade rule of WL52 (R1-R2): root on the edge above the declared outgroup class; for each copy leaf
              the first ancestor holding a reference ("reference clade"); clade > max-clade-fraction of all leaves -> unresolved (deep
              node); first support value < min-support -> unresolved (support); references of exactly one DECLARED class -> that class;
              otherwise unresolved with the classes. The class of a reference is a column of the reference table (declared), so a
              conserved one-to-one reference carries its own class id; the code never compares names;
  declared    a column of a table keyed by copy_id (for example an architecture group made by a domain classifier upstream).
Architecture check (R3, optional): a class -> tokens table (`--class-requires`); a copy whose architecture tokens (`--architecture`)
hold one of them is "architecture consistent", else "architecture differs"; no architecture row -> "architecture not assessable".
Tokens are compared whole (accessions or the declared tokens of the architecture table), never as substrings.

Not ported: the member hypothesis of WL52 (built from product names of the annotation); member names belong to NameWeave.
Outputs (each with provenance, coordinates line, maturity, guard mark, scope / sampling / confounder header):
  subfamily_per_copy.tsv            one row per copy of the unit table, with state, evidence tier, levels and locus confounders
  subfamily_table.tsv               unit x subfamily x haplotype counts, the unresolved / not-assessed count beside every resolved count
  subfamily_by_level.tsv            subfamily x level group (orthogroup, hog, tree_group, unit): shows labels that cut across groups
  subfamily_stratified.tsv          haplotype x subfamily counts raw and in every stratum of every confounder, side by side
  subfamily_confounder_association.tsv   per subfamily: median / counts of each confounder (descriptive)"""
import collections
import os

from . import contract as K
from . import maturity as MT
from . import newick as NW
from . import portcommon as PC
from . import weaveguard as WG

OUT_COLS = ["copy_id", "unit_ids", "haplotype", "contig", "start0", "end", "subfamily", "subfamily_state", "subfamily_source", "scheme",
            "clade_leaves", "clade_support", "clade_reference_classes", "architecture_check", "evidence_tier", "orthogroup", "hog", "network"]
TABLE_COLS = ["unit_id", "haplotype", "subfamily", "n_copies", "n_unresolved_or_not_assessed_in_unit_haplotype", "n_copies_in_unit_haplotype"]
LEVEL_COLS = ["subfamily", "level", "group", "n_copies", "n_groups_of_level_in_subfamily", "n_subfamilies_in_group", "cuts_across"]
RESOLVED = "resolved"


# --------------------------------------------------------------------------------------------- the three sources
def from_tree_groups(paths, scheme_col=""):
    """-> ({copy_id: (subfamily, state, detail)}, scheme). One scheme over all files, or refused."""
    rows_all, schemes = [], []
    for p in paths:
        rows, cols, prov, _ = K.read_tsv(p, with_meta=True)
        if scheme_col:
            if scheme_col not in cols:
                raise PC.PortError("%s: no scheme column %s" % (p, scheme_col))
            schemes.append(PC.one_scheme(rows, scheme_col))
        else:
            par = (prov or {}).get("parameters", {}) or {}
            schemes.append(str(par.get("gfcgraph_version") or par.get("scheme") or "not recorded"))
        rows_all += rows
    if len(set(schemes)) > 1:
        raise PC.PortError("tree-group tables of %d schemes (%s); one scheme per run, mixed schemes are refused" % (len(set(schemes)), ", ".join(sorted(set(schemes)))))
    out = {}
    for r in rows_all:
        g, kind = r.get("tree_group", ""), r.get("group_kind", "")
        if g and kind == "residual":
            out[r["copy_id"]] = (g, "unresolved: residual group (may hold more than one ancestral gene)", kind)
        elif g:
            out[r["copy_id"]] = (g, RESOLVED, kind)
        else:
            out[r["copy_id"]] = ("", r.get("state", "") or "not in a tree group", kind)
    return out, schemes[0] if schemes else ""


def from_declared(path, col):
    rows, cols, _, _ = K.read_tsv(path, with_meta=True)
    if "copy_id" not in cols or col not in cols:
        raise PC.PortError("%s: declared table needs copy_id and %s" % (path, col))
    out = {}
    for r in rows:
        v = r[col].strip()
        out[r["copy_id"]] = (v, RESOLVED, "declared") if v and not K.is_state(v) else ("", v or "not declared", "declared")
    return out, "declared column %s of %s" % (col, os.path.basename(path))


def reference_calls(tree_text, leaf_map, ref_class, outgroup_class="", outgroup_fallback_leaf="", max_clade_fraction=0.5, min_support=0.80, support_index=0):
    """the WL52 R1-R2 rule. leaf_map: {leaf label: object id}; ref_class: {object id: class} for the references.
    -> ({object id: dict(call, state, clade_leaves, clade_support, classes)}, rooting statement)"""
    tr = NW.parse(tree_text)
    leaves = tr.leaves()
    unknown = [l.name for l in leaves if l.name not in leaf_map]
    if unknown:
        raise PC.PortError("%d tree leaves are not in the leaf map, first %s" % (len(unknown), unknown[0]))
    cls_of = lambda leaf: ref_class.get(leaf_map.get(leaf.name, ""))
    rooting = "unrooted input kept as given (no --outgroup-class)"
    if outgroup_class:
        og = [l for l in leaves if cls_of(l) == outgroup_class]
        if not og:
            raise PC.PortError("no reference of the outgroup class %s in the tree" % outgroup_class)
        m = NW.mrca(og)
        if m is not None and m is not tr and len(m.leaves()) == len(og):
            tr = NW.reroot_above(m)
            rooting = "rooted on the edge above the %s clade (%d leaves)" % (outgroup_class, len(og))
        elif outgroup_fallback_leaf:
            fb = [l for l in og if l.name == outgroup_fallback_leaf]
            if not fb:
                raise PC.PortError("fallback leaf %s is not an outgroup reference" % outgroup_fallback_leaf)
            tr = NW.reroot_above(fb[0])
            rooting = "%s (%d leaves) not monophyletic: re-hung at the parent of the declared fallback leaf %s" % (outgroup_class, len(og), outgroup_fallback_leaf)
        else:
            raise PC.PortError("the outgroup class %s is not monophyletic in the unrooted tree and no --outgroup-fallback-leaf is declared" % outgroup_class)
    leaves = tr.leaves()
    N = len(leaves)
    out = {}
    for l in leaves:
        oid = leaf_map.get(l.name, "")
        if not oid or oid in ref_class:
            continue
        node, refs = l.parent, []
        while node is not None:
            refs = [cls_of(x) for x in node.leaves() if cls_of(x)]
            if refs:
                break
            node = node.parent
        nl = len(node.leaves()) if node is not None else N
        sp = NW.support(node) if node is not None else None
        s = sp[support_index] if sp and len(sp) > support_index else float("nan")
        cnt = collections.Counter(refs)
        if nl > max_clade_fraction * N:
            call, state = "", "unresolved (deep node: clade of %d of %d leaves)" % (nl, N)
        elif not (s >= min_support):
            call, state = "", "unresolved (support < %s)" % min_support
        elif len(cnt) == 1:
            call, state = next(iter(cnt)), RESOLVED
        else:
            call, state = "", "unresolved: " + "+".join(sorted(cnt))
        out[oid] = dict(call=call, state=state, clade_leaves=nl, clade_support=s, classes=";".join("%s:%d" % kv for kv in sorted(cnt.items())))
    return out, rooting


def read_leaf_map(path):
    rows, cols, _, _ = K.read_tsv(path, with_meta=True)
    for c in ("leaf", "object_id"):
        if c not in cols:
            raise PC.PortError("%s: leaf map needs the columns leaf, object_id" % path)
    return {r["leaf"]: r["object_id"] for r in rows}


def read_ref_classes(path):
    rows, cols, _, _ = K.read_tsv(path, with_meta=True)
    for c in ("reference_id", "reference_class"):
        if c not in cols:
            raise PC.PortError("%s: reference table needs the columns reference_id, reference_class" % path)
    return {r["reference_id"]: r["reference_class"] for r in rows if r["reference_class"]}


def architecture_check(call, tokens, requires):
    """requires: {class: set of tokens}; tokens: set of the copy or None (no row)"""
    if not call or call not in requires:
        return ""
    if tokens is None:
        return "architecture not assessable (no architecture row)"
    return "architecture consistent" if tokens & requires[call] else "architecture differs (none of %s)" % ";".join(sorted(requires[call]))


def read_architecture(path, col="tokens", sep=";"):
    rows, cols, _, _ = K.read_tsv(path, with_meta=True)
    if "copy_id" not in cols or col not in cols:
        raise PC.PortError("%s: architecture table needs copy_id and %s" % (path, col))
    return {r["copy_id"]: {t.strip() for t in r[col].split(sep) if t.strip()} for r in rows}


def read_requires(path, sep=";"):
    rows, cols, _, _ = K.read_tsv(path, with_meta=True)
    if "subfamily" not in cols or "requires_any" not in cols:
        raise PC.PortError("%s: class table needs subfamily, requires_any" % path)
    return {r["subfamily"]: {t.strip() for t in r["requires_any"].split(sep) if t.strip()} for r in rows}


# --------------------------------------------------------------------------------------------- tables
def build(units, cat, levels, calls, source, scheme, arch=None, requires=None, placement=None):
    ubc = collections.defaultdict(set)
    for u in units:
        ubc[u["copy_id"]].add(u["unit_id"])
    catd = {c["copy_id"]: c for c in cat}
    rows = []
    for cid in sorted(ubc):
        c = catd.get(cid, {})
        hap = c.get("haplotype") or cid.split(":", 1)[0]
        got = calls.get(cid)
        if got is None:
            sub, state, det = "", "not assessed: copy not in the %s source" % source, {}
        else:
            sub, state, det = got
        det = det if isinstance(det, dict) else {"kind": det}
        ac = architecture_check(sub if state == RESOLVED else "", (arch or {}).get(cid) if arch is not None else None, requires or {}) if requires else ""
        if state == RESOLVED:
            tier = {"reference": "tree + architecture" if ac.startswith("architecture consistent") else "tree only", "tree": "tree group",
                    "declared": "declared column"}[source]
        elif placement and placement.get(cid):
            tier = "sequence-similarity candidate (no branch position)"
        else:
            tier = "none"
        lv = levels.get(cid, {})
        rows.append(dict(copy_id=cid, unit_ids=";".join(sorted(ubc[cid])), haplotype=hap, contig=c.get("contig", ""), start0=c.get("start0", ""), end=c.get("end", ""),
                         source=c.get("model_source") or c.get("source", ""), subfamily=sub if state == RESOLVED else "", subfamily_state=state, subfamily_source=source,
                         scheme=scheme, clade_leaves=det.get("clade_leaves", ""), clade_support=det.get("clade_support", ""), clade_reference_classes=det.get("classes", ""),
                         architecture_check=ac, evidence_tier=tier, orthogroup=lv.get("orthogroup", "not assessed: no levels table"),
                         hog=lv.get("hog", "not assessed: no levels table"), network=lv.get("network", "not assessed: no levels table")))
    return rows


def unit_table(rows):
    c, u, tot = collections.Counter(), collections.Counter(), collections.Counter()
    for r in rows:
        for unit in r["unit_ids"].split(";"):
            tot[(unit, r["haplotype"])] += 1
            if r["subfamily_state"] == RESOLVED:
                c[(unit, r["haplotype"], r["subfamily"])] += 1
            else:
                u[(unit, r["haplotype"])] += 1
    out = []
    keys = sorted(tot)
    for unit, hap in keys:
        subs = sorted(s for (a, b, s) in c if a == unit and b == hap)
        for s in subs:
            out.append(dict(unit_id=unit, haplotype=hap, subfamily=s, n_copies=c[(unit, hap, s)], n_unresolved_or_not_assessed_in_unit_haplotype=u[(unit, hap)],
                            n_copies_in_unit_haplotype=tot[(unit, hap)]))
        out.append(dict(unit_id=unit, haplotype=hap, subfamily="(unresolved or not assessed)", n_copies=u[(unit, hap)],
                        n_unresolved_or_not_assessed_in_unit_haplotype=u[(unit, hap)], n_copies_in_unit_haplotype=tot[(unit, hap)]))
    return out


def by_level(rows, level_names=("orthogroup", "hog", "unit_ids")):
    out = []
    for lv in level_names:
        pairs = collections.Counter()
        for r in rows:
            if r["subfamily_state"] != RESOLVED:
                continue
            v = r.get(lv, "")
            for g in (v.split(";") if v and not K.is_state(v) else ["(no group: %s)" % (v or "empty")]):
                pairs[(r["subfamily"], g)] += 1
        g_of_s, s_of_g = collections.defaultdict(set), collections.defaultdict(set)
        for s, g in pairs:
            g_of_s[s].add(g)
            s_of_g[g].add(s)
        for (s, g), n in sorted(pairs.items()):
            out.append(dict(subfamily=s, level="unit" if lv == "unit_ids" else lv, group=g, n_copies=n, n_groups_of_level_in_subfamily=len(g_of_s[s]),
                            n_subfamilies_in_group=len(s_of_g[g]),
                            cuts_across=("subfamily spans %d %s groups" % (len(g_of_s[s]), lv) if len(g_of_s[s]) > 1 else "") +
                                        (("; " if len(g_of_s[s]) > 1 else "") + "group holds %d subfamilies" % len(s_of_g[g]) if len(s_of_g[g]) > 1 else "")))
    return out


# --------------------------------------------------------------------------------------------- command
def cmd_subfamilies(a):
    from . import family as F
    try:
        units, seeded = F.read_units(a.units, F._allow(a))
        cat = F.read_catalogue(a.catalogue)[0] if a.catalogue else []
        levels = {r["copy_id"]: r for r in K.read_tsv(a.levels)} if a.levels else {}
        chosen = [x for x in (a.tree_groups, a.reference_tree, a.declared) if x]
        if len(chosen) != 1:
            raise PC.PortError("give exactly ONE subfamily source: --tree-groups, --reference-tree or --declared (mixing sources mixes schemes)")
        inputs = [a.units] + [x for x in (a.catalogue, a.levels, a.architecture, a.class_requires, a.placement, a.confounders, a.sampling) if x]
        rooting = ""
        if a.tree_groups:
            calls, scheme = from_tree_groups(a.tree_groups, a.scheme_col)
            source = "tree"
            inputs += list(a.tree_groups)
        elif a.declared:
            if not a.declared_col:
                raise PC.PortError("--declared needs --declared-col")
            calls, scheme = from_declared(a.declared, a.declared_col)
            source = "declared"
            inputs.append(a.declared)
        else:
            if not (a.leaf_map and a.references):
                raise PC.PortError("--reference-tree needs --leaf-map and --references")
            with open(a.reference_tree, encoding="utf-8") as fh:
                rc, rooting = reference_calls(fh.read(), read_leaf_map(a.leaf_map), read_ref_classes(a.references), a.outgroup_class, a.outgroup_fallback_leaf,
                                              a.max_clade_fraction, a.min_support, a.support_index)
            calls = {k: (v["call"], v["state"], v) for k, v in rc.items()}
            scheme = "reference tree %s" % os.path.basename(a.reference_tree)
            source = "reference"
            inputs += [a.reference_tree, a.leaf_map, a.references]
        arch = read_architecture(a.architecture, a.architecture_col) if a.architecture else None
        req = read_requires(a.class_requires) if a.class_requires else None
        if req and arch is None:
            raise PC.PortError("--class-requires needs --architecture")
        placement = {r["copy_id"]: str(r.get(a.placement_col, "")).lower() in ("yes", "true", "1") for r in K.read_tsv(a.placement)} if a.placement else None
        declared, dcols = PC.declared_confounders(a.confounders)
    except (PC.PortError, F.FamilyError, NW.NewickError, OSError) as e:
        return F._fail(e)
    rows = build(units, cat, levels, calls, source, scheme, arch, req, placement)
    ctx = PC.context_from_args(a, rows)
    conf = PC.attach_confounders(rows, ctx, declared, dcols)
    params = dict(source=source, scheme=scheme, max_clade_fraction=a.max_clade_fraction, min_support=a.min_support, support_index=a.support_index,
                  outgroup_class=a.outgroup_class, outgroup_fallback_leaf=a.outgroup_fallback_leaf, confounder_bins=a.confounder_bins)
    S = F.Step(a.out, "subfamilies", a.guard_config, seeded, inputs + ctx.inputs, params)
    S.ask([r["copy_id"] for r in rows])
    for r in rows:
        r.update(S.page.identity(r["copy_id"]))
    haps = {r["haplotype"] for r in rows}
    head = PC.standard_header(haps, a, dcols, ["subfamily source: %s; scheme: %s%s" % (source, scheme, ("; " + rooting) if rooting else ""),
                                               "a subfamily is a tree group, a reference class or a declared column value; never a keyword or a name"])
    n_res = sum(1 for r in rows if r["subfamily_state"] == RESOLVED)
    S.write("subfamily_per_copy.tsv", rows, OUT_COLS + conf + WG.IDENTITY_COLS, head + ["%d copies: %d resolved, %d unresolved or not assessed" % (len(rows), n_res, len(rows) - n_res)])
    S.write("subfamily_table.tsv", unit_table(rows), TABLE_COLS, head)
    S.write("subfamily_by_level.tsv", by_level(rows), LEVEL_COLS, head + ["a subfamily that spans several orthogroups / HOGs / units, or a group that holds several subfamilies, is marked in cuts_across"])
    S.write("subfamily_stratified.tsv", PC.raw_and_stratified(rows, "haplotype", "subfamily", conf, a.confounder_bins, lambda r: r["subfamily_state"] == RESOLVED),
            PC.RS_COLS, head + ["raw counts first, then the same counts in every stratum of every confounder; descriptive, no test"])
    S.write("subfamily_confounder_association.tsv", PC.association([dict(r, subfamily=r["subfamily"] or "(unresolved or not assessed)") for r in rows], "subfamily", conf),
            PC.ASSOC_COLS, head)
    S.finish()
    print("subfamilies (%s): %d copies, %d resolved, %d unresolved or not assessed" % (source, len(rows), n_res, len(rows) - n_res))
    return 0


def add_commands(sub, common):
    s = common(sub.add_parser("subfamilies", help="subfamily per copy and unit x subfamily x haplotype tables from ONE source: tree groups, a reference tree or a declared column"))
    s.add_argument("--units", required=True)
    s.add_argument("--catalogue", default="", help="catalogue.tsv of the family run (intervals and model source for the confounders)")
    s.add_argument("--levels", default="", help="levels.tsv of `family levels` (orthogroup, hog, network per copy)")
    s.add_argument("--tree-groups", action="append", help="tree_groups.tsv of `family trees` (one scheme over all files)")
    s.add_argument("--scheme-col", default="", help="column holding the tree-group scheme (default: the gfcgraph_version of the provenance line)")
    s.add_argument("--reference-tree", default="", help="Newick of copies + references (WL52 rule R1-R2)")
    s.add_argument("--leaf-map", default="", help="leaf, object_id (copy id or reference id)")
    s.add_argument("--references", default="", help="reference_id, reference_class (declared class of each reference)")
    s.add_argument("--outgroup-class", default="", help="reference class that roots the tree (edge above its clade)")
    s.add_argument("--outgroup-fallback-leaf", default="", help="leaf whose parent edge roots the tree when the outgroup class is not monophyletic")
    s.add_argument("--max-clade-fraction", type=float, default=0.5)
    s.add_argument("--min-support", type=float, default=0.80)
    s.add_argument("--support-index", type=int, default=0, help="which value of an 'a/b' support label is compared (0 = first)")
    s.add_argument("--declared", default="", help="table keyed by copy_id with a declared subfamily column")
    s.add_argument("--declared-col", default="")
    s.add_argument("--architecture", default="", help="copy_id + a column of architecture tokens (accessions) for the architecture check")
    s.add_argument("--architecture-col", default="tokens")
    s.add_argument("--class-requires", default="", help="subfamily, requires_any (tokens; one of them makes the architecture consistent)")
    s.add_argument("--placement", default="", help="copy_id + a yes/no column: sequence-similarity placement (candidate tier, no branch position)")
    s.add_argument("--placement-col", default="placed")
    PC.add_context_args(s)
    s.set_defaults(func=cmd_subfamilies, guarded_by_step=True)
    return [s]


def selftest():
    from .plugin import check_row
    kk = "external known answer"
    t = "((A1:1,(R1:1,R2:1)0.95:1)0.9:1,(B1:1,R3:1)0.99:1,(O1:1,O2:1)1:1);"
    lm = {x: x for x in ("A1", "R1", "R2", "B1", "R3", "O1", "O2")}
    rc = {"R1": "X", "R2": "X", "R3": "Y", "O1": "OUT", "O2": "OUT"}
    calls, _ = reference_calls(t, lm, rc, "OUT", max_clade_fraction=0.9)
    return [check_row("reference rule: copy next to two X references is X (planted)", kk, "X", calls["A1"]["call"]),
            check_row("reference rule: copy next to one Y reference is Y (planted)", kk, "Y", calls["B1"]["call"])]

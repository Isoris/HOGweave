"""HOG stability (author decisions 2026-11-29, section 3): is a group an evolutionary group, or does it exist only under one
analytical configuration?

A configuration = one partition {copy: group} obtained with one root, one topology (tree), one taxon panel and one repertoire
(set of leaves). No configuration is chosen: tied roots are all configurations.

Definitions (cut-offs are PROPOSALS in STABILITY_SETTINGS):
 recovered(S, c)   group S (a member set seen in at least one configuration) is recovered in configuration c when the copies of S
                   that are present in c form exactly one whole group of c (restricted to the copies present in c). If no copy of
                   S is present in c, c is not evaluable for S.
 base              the declared base values of topology, panel and repertoire (a root is never part of the base).
 root score        share of the root configurations of the base (all tied roots + the sensitivity roots) in which S is recovered.
 other dimensions  for d in topology | panel | repertoire: the configurations that keep the two other base values; for every value
                   v of d, the share of its root configurations that recover S; the score is the mean of these shares over the
                   values of d (base value included).
 overall score     share of all evaluable configurations in which S is recovered.
 core members      copies of S that stay together with each other in every evaluable configuration (the largest such subset that
                   holds the first member in sort order is reported, with the others as unstable members).
 state             stable: every dimension score >= stable_min; conditional: every dimension score >= conditional_min;
                   unstable: otherwise. Microsynteny support is reported beside it and never changes membership or state.
 primary of a copy its group under the base slice of the ROOT dimension if that group has the same members under every root of the
                   slice (its "core group"); otherwise 'unresolved_by_root'. A tied root is never picked.
"""
import hashlib, json

DIMENSIONS = ("root", "topology", "panel", "repertoire")
STABILITY_SETTINGS = {"stable_min": 0.95, "conditional_min": 0.5}      # PROPOSALS, not approved


def _groups(partition, present=None):
    g = {}
    for m, k in partition.items():
        if present is None or m in present:
            g.setdefault(k, set()).add(m)
    return [frozenset(v) for v in g.values()]


def _gid(members):
    return "G" + hashlib.sha1("\n".join(sorted(members)).encode()).hexdigest()[:10]


def recovered(S, partition):
    """True / False / None (not evaluable): see the module text"""
    here = S & set(partition)
    if not here:
        return None
    ks = {partition[m] for m in here}
    if len(ks) != 1:
        return False
    k = next(iter(ks))
    return all((m in S) for m, kk in partition.items() if kk == k)


def hog_stability(configs, base, micro=None, cutoffs=None, level=""):
    """configs: list of dict(name, root, topology, panel, repertoire, partition {copy: group}); base: dict of the four dimension
    values that define the base configuration slice; micro: optional function(members) -> (pairs, supported pairs).
    Returns dict(groups, copies, partitions, slices): tables (lists of dicts)."""
    cut = dict(STABILITY_SETTINGS); cut.update(cutoffs or {})
    for c in configs:
        for d in DIMENSIONS:
            if d not in c:
                raise ValueError(f"configuration {c.get('name')} lacks the dimension '{d}'")
    NR = ("topology", "panel", "repertoire")
    slices = {d: [c for c in configs if all(c[x] == base[x] for x in NR if x != d)] for d in DIMENSIONS}
    if not slices["root"]:
        raise ValueError("no configuration matches the base values of topology, panel and repertoire")
    sets = {}
    for c in configs:
        for S in _groups(c["partition"]):
            sets.setdefault(S, []).append(c["name"])
    groups = []
    for S in sorted(sets, key=lambda s: (-len(s), sorted(s))):
        ev = [(c, recovered(S, c["partition"])) for c in configs]; ok = [c for c, r in ev if r]; evaluable = [c for c, r in ev if r is not None]
        row = dict(level=level, group=_gid(S), n_members=len(S), members=sorted(S), seen_in_configurations=len(sets[S]), evaluable_configurations=len(evaluable),
                   overall_score=round(len(ok) / len(evaluable), 4))
        dims = []
        for d in DIMENSIONS:
            sl = [(c, recovered(S, c["partition"])) for c in slices[d]]; e = [c for c, r in sl if r is not None]
            if d == "root" or not e:
                sc = round(sum(1 for c, r in sl if r) / len(e), 4) if e else ""
            else:
                per = {}
                for c, r in sl:
                    if r is not None:
                        per.setdefault(c[d], []).append(bool(r))
                sc = round(sum(sum(v) / len(v) for v in per.values()) / len(per), 4); row[f"{d}_by_value"] = {str(k): round(sum(v) / len(v), 4) for k, v in sorted(per.items(), key=lambda t: str(t[0]))}
            row[f"{d}_score"] = sc; row[f"{d}_configurations"] = len(e); row[f"{d}_values"] = len({c[d] for c in e})
            if sc != "":
                dims.append(sc)
        core = set(S)
        for c, r in ev:
            if r is None:
                continue
            p = c["partition"]; here = sorted(S & set(p)); first = here[0]
            core -= {m for m in here if p[m] != p[first]}           # keep those that stay with the first member present
        row["core_members"] = sorted(core); row["unstable_members"] = sorted(S - core)
        row["state"] = "stable" if dims and min(dims) >= cut["stable_min"] else "conditional" if dims and min(dims) >= cut["conditional_min"] else "unstable"
        if micro:
            n, s = micro(S); row["microsynteny_pairs"] = n; row["microsynteny_supported_pairs"] = s; row["microsynteny_support"] = round(s / n, 4) if n else "not_measurable"
        groups.append(row)
    # per copy: alternative plausible groups and the primary assignment (never a tied root picked)
    copies = []; allc = sorted({m for c in configs for m in c["partition"]}); rs = slices["root"]
    for m in allc:
        alt = {}
        for c in configs:
            if m in c["partition"]:
                S = frozenset(x for x, k in c["partition"].items() if k == c["partition"][m]); alt.setdefault(S, []).append(c["name"])
        inroot = [frozenset(x for x, k in c["partition"].items() if k == c["partition"][m]) for c in rs if m in c["partition"]]
        if not inroot:
            primary, state = "", "not_in_base_tree"
        elif len(set(inroot)) == 1:
            primary, state = _gid(inroot[0]), "core_group"
        else:
            primary, state = "", "unresolved_by_root"
        companions = sorted(set.intersection(*[set(s) for s in inroot]) - {m}) if inroot else []
        copies.append(dict(level=level, copy_id=m, primary_group=primary, primary_state=state, always_with_under_all_roots=companions, n_alternative_groups=len(alt),
                           alternative_groups=[dict(group=_gid(S), n_members=len(S), configurations=len(v), share=round(len(v) / sum(len(x) for x in alt.values()), 4))
                                               for S, v in sorted(alt.items(), key=lambda t: (-len(t[1]), sorted(t[0])))]))
    parts = {}
    for c in configs:
        key = frozenset(_groups(c["partition"])); parts.setdefault(key, []).append(c)
    partitions = []
    for i, (key, cs) in enumerate(sorted(parts.items(), key=lambda t: (-len(t[1]), sorted(sorted(g) for g in t[0])))):
        partitions.append(dict(level=level, partition=f"P{i + 1}", n_configurations=len(cs), share=round(len(cs) / len(configs), 4), n_groups=len(key), n_copies=sum(len(g) for g in key),
                               configurations=[c["name"] for c in cs], groups=sorted(_gid(g) for g in key),
                               **{f"{d}_values": sorted({str(c[d]) for c in cs}) for d in DIMENSIONS}))
    return dict(groups=groups, copies=copies, partitions=partitions, slices={d: [c["name"] for c in v] for d, v in slices.items()}, cutoffs=cut, base=dict(base))


def alternative_memberships(result, copy_id):
    """the alternative plausible groups of one copy, with the members of each: for marker-specificity tests against them"""
    mem = {g["group"]: g["members"] for g in result["groups"]}
    for r in result["copies"]:
        if r["copy_id"] == copy_id:
            return [dict(a, members=mem[a["group"]]) for a in r["alternative_groups"]]
    return []


def alternative_partitions(result, configs):
    """{partition id: {copy: group id}} for every distinct plausible partition (same ids as result['partitions'])"""
    by = {c["name"]: c for c in configs}; out = {}
    for p in result["partitions"]:
        c = by[p["configurations"][0]]
        out[p["partition"]] = {m: _gid(frozenset(x for x, k in c["partition"].items() if k == c["partition"][m])) for m in c["partition"]}
    return out


def microsynteny_support(graph, view_id, evidence_types=None):
    """-> function(members) -> (cross-haplotype member pairs whose two loci exist in the view, pairs whose loci are joined by a
    positional locus_match edge of the view). Reported beside the stability; it never changes a group."""
    loc = {}
    for e in graph.edges_of("in_locus"):
        if e["role"] == "member" and graph.nodes[e["dst"]]["view"] == view_id:
            loc.setdefault(e["src"], set()).add(e["dst"])
    matched = set()
    for e in graph.edges_of("locus_match"):
        if e["eligible"] and (not evidence_types or e["evidence_type"] in evidence_types):
            matched.add((e["src"], e["dst"])); matched.add((e["dst"], e["src"]))

    def f(members):
        ms = sorted(m for m in members if m in loc); n = s = 0
        for i, a in enumerate(ms):
            for b in ms[i + 1:]:
                if graph.nodes[a]["hap"] == graph.nodes[b]["hap"]:
                    continue
                n += 1; s += any((x, y) in matched for x in loc[a] for y in loc[b])
        return n, s
    return f


def configurations_from_trees(graph, specs, level, name_of_copy=True):
    """Build configurations by running the SAME extraction (reconcile.Rooted.hogs at `level`) for every combination named in specs.
    specs: list of dict(topology (label), tree_id, species_tree (newick text), panel (label), drop_species [..], repertoire (label),
    drop_leaves [..leaf labels], roots [root specs], rule, min_support, support_index, max_tied). Every tied root is one
    configuration; a root that cannot be applied is listed in the returned `skipped`. Nothing is stored in the graph.
    B4 node fix (2026-11-30): `level` is a node name of the species tree as given in the spec. It is resolved against the species
    tree pruned to the taxa of THIS configuration (reconcile.resolve_level). When the level is not a node there (a panel or a
    repertoire that leaves one side of the split without a taxon), the configuration gives NO partition: it is listed in `skipped`
    with state NOT_ASSESSABLE, the reason and the missing taxa, and the other configurations are still run.
    Residual fix (2026-12-01): every configuration also carries group_kinds {anchor: (kind, flags)} of reconcile.Rooted.hogs for
    the groups that hold a copy (kind 'residual' = an unresolved duplication at or above the level lies inside) and root_spec
    (the root specification that gave the root). The partition is the one of reconcile.partition_of, unchanged."""
    import importlib
    R = importlib.import_module(__package__ + ".reconcile")        # the package also exports a function named reconcile
    configs, skipped = [], []; N = graph.nodes
    for s in specs:
        st = R.SpeciesTree(s["species_tree"]); gt = R.gene_tree_from_graph(graph, s["tree_id"], s.get("drop_leaves", ()), s.get("drop_species", ()))
        ref = st
        if s.get("prune", True):                # reference species tree pruned to the taxa of this gene tree (17 / 13 taxa)
            st = R.prune_species_tree(st, set(gt.leaf.values()))[0]
        lv = R.resolve_level(ref, level, st, set(gt.leaf.values()) if s.get("prune", True) else None)
        if lv["state"] == R.NOT_ASSESSABLE:
            skipped.append(dict(topology=s["topology"], panel=s["panel"], repertoire=s["repertoire"], root="every root", reason=f"{R.NOT_ASSESSABLE}: {lv['reason']}",
                                state=R.NOT_ASSESSABLE, level=level, taxa_missing=lv["taxa_missing"], tree_id=s["tree_id"])); continue
        node = lv["node"]
        ms = R.resolve_min_support(graph, s.get("min_support", R.FROM_SETTINGS), f"configurations_from_trees({s['tree_id']}, {s['topology']})")
        copy_of = {N[e["src"]]["index"]: e["dst"] for e in graph.edges_of("leaf_is_copy") if N[e["src"]]["tree_id"] == s["tree_id"] and e["eligible"] and not N[e["dst"]]["excluded"]}
        for spec in s["roots"]:
            try:
                rs = R.roots(gt, st, spec, s.get("rule", "species_overlap"))
            except R.RootError as err:
                skipped.append(dict(topology=s["topology"], panel=s["panel"], repertoire=s["repertoire"], root=json.dumps(spec) if isinstance(spec, dict) else spec, reason=str(err))); continue
            if s.get("max_tied") and len(rs) > s["max_tied"]:
                skipped.append(dict(topology=s["topology"], panel=s["panel"], repertoire=s["repertoire"], root=str(spec), reason=f"{len(rs)} tied roots: first {s['max_tied']} run (stated limit)"))
                rs = rs[:s["max_tied"]]
            for key, r in rs:
                rooted = R.Rooted(gt, st, r, s.get("rule", "species_overlap"), ms, s.get("support_index", 0))
                # residual fix (2026-12-01): the kind and flags of Rooted.hogs are kept beside the partition (same loop as
                # reconcile.partition_of, so the partition is unchanged): group_kinds {anchor: (kind, flags)} for the groups that hold a copy
                part = {}; kinds = {}
                for g in rooted.hogs(node):
                    for i in g["leaves"]:
                        if copy_of.get(i) is not None:
                            part[copy_of[i]] = g["anchor"]; kinds[g["anchor"]] = (g["kind"], tuple(g["flags"]))
                configs.append(dict(name=f"{s['topology']}|{s['panel']}|{s['repertoire']}|{key}", root=key, topology=s["topology"], panel=s["panel"], repertoire=s["repertoire"], partition=part,
                                    group_kinds=kinds, root_spec=json.dumps(spec, sort_keys=True) if isinstance(spec, dict) else spec))
    return configs, skipped

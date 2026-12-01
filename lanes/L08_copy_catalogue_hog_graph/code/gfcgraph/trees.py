"""Import of EXISTING gene trees (Newick with support values) as typed nodes. Standard library only.

Nothing is inferred: no rerooting, no reconciliation, no new group. The tree is stored as it is serialised in the file; the top
node of the file is not treated as a root. Alternative roots named by a source are kept as attributes of the tree and none is
chosen. Groups of an imported scheme are only COMPARED with the tree (is the group one side of a branch?): a group that is not
is reported, never forced.

Node index: position of the node in the depth-first order "top node first, then the LAST child first" over the parsed file.
It is stable under re-reading of the same file, and it is the gene_tree_node number written by WL05 D2 (d2_common.iter_nodes),
so D2 duplication nodes can be found again in the same tree file. split_id identifies the branch by its leaf bipartition and
does not depend on the order of children in the file.
"""
import hashlib, json, os, re
from .model import read_tsv
from .integrate import catalogue_digest, reconcile_copy, _f


class _N:
    __slots__ = ("label", "children", "parent", "length", "idx")

    def __init__(self):
        self.label = ""; self.children = []; self.parent = None; self.length = None; self.idx = -1


def parse_newick(text):
    """-> list of nodes in index order (top first, last child first). Labels are kept as given (quotes removed)."""
    s = text.strip().split(";")[0]
    tokens = re.findall(r"\(|\)|,|:[^,();]*|'[^']*'|[^,():;]+", s)
    if not tokens or tokens.count("(") != tokens.count(")"):
        raise ValueError("not a Newick tree: unbalanced brackets")
    top = _N(); cur = top
    for t in tokens:
        if t == "(":
            n = _N(); n.parent = cur; cur.children.append(n); cur = n
        elif t == ",":
            n = _N(); n.parent = cur.parent; cur.parent.children.append(n); cur = n
        elif t == ")":
            cur = cur.parent
        elif t.startswith(":"):
            try:
                cur.length = float(t[1:])
            except ValueError:
                cur.length = None
        else:
            cur.label = t.strip().strip("'")
    out, st = [], [top]
    while st:
        n = st.pop(); n.idx = len(out); out.append(n); st.extend(n.children)
    return out


def _support(label):
    """'96.3/100' -> [96.3, 100.0]; '0.98' -> [0.98]; anything else -> []"""
    m = re.match(r"^([0-9.eE+-]+)(?:/([0-9.eE+-]+))?$", label or "")
    try:
        return [float(x) for x in m.groups() if x is not None] if m else []
    except ValueError:
        return []


def _led(graph, tree_id, item, reason, detail=""):
    graph.ledger("tree_import").append(dict(tree=tree_id, item=str(item), reason=reason, detail=str(detail)))


def import_tree(graph, spec, base="."):
    """spec: tree_id, file, source_lane, method_label, support_labels [first, second] (e.g. ["SH-aLRT", "UFBoot"]),
    leaf {"sep": "|", "species": 0, "id": 1, "og": 2} (positions in the leaf label; "id" alone = whole label),
    hap_of_species {species or id prefix: hap}, bridge {"file", "from", "to"} (leaf id -> gene / transcript id; optional),
    rooting_as_given (text of the source), alternative_roots: list of dicts, or {"file", "where", "keep"} rows of a source table.
    Leaves of the catalogue haplotypes are mapped to copies through the alias reconciliation; every leaf that cannot be mapped
    to exactly one copy is listed in the ledger 'tree_import'."""
    tid = spec["tree_id"]; path = spec["file"] if os.path.isabs(spec["file"]) else os.path.join(base, spec["file"])
    with open(path, encoding="utf-8") as f:
        text = f.read()
    nodes = parse_newick(text); leaves = [n for n in nodes if not n.children]
    if f"TR|{tid}" in graph.nodes:
        raise ValueError(f"tree {tid} is already imported")
    L = spec.get("leaf", {"id": 0}); sep = L.get("sep", "|")
    bridge = None
    if spec.get("bridge"):
        bp = spec["bridge"]["file"] if os.path.isabs(spec["bridge"]["file"]) else os.path.join(base, spec["bridge"]["file"])
        bridge = {}
        for r in read_tsv(bp):
            bridge.setdefault(r[spec["bridge"]["from"]], set()).add(r[spec["bridge"]["to"]])
    alt = spec.get("alternative_roots", [])
    if isinstance(alt, dict):
        ap = alt["file"] if os.path.isabs(alt["file"]) else os.path.join(base, alt["file"])
        alt = [{k: r.get(k, "") for k in alt.get("keep", list(r))} for r in read_tsv(ap) if all(r.get(k) == v for k, v in alt.get("where", {}).items())]
    # bipartition id of the branch above every node
    all_leaves = sorted(n.label for n in leaves); below = {}
    for n in reversed(nodes):       # children have larger indices than their parent in this order
        below[n.idx] = [n.label] if not n.children else sorted(x for c in n.children for x in below[c.idx])

    def split_id(n):
        a = below[n.idx]; b = sorted(set(all_leaves) - set(a)) if len(set(all_leaves)) == len(all_leaves) else None
        side = a if b is None else min((a, b), key=lambda s: (len(s), s))
        return hashlib.sha1("\n".join(side).encode()).hexdigest()[:12]
    top = nodes[0]
    graph.add_node(f"TR|{tid}", "tree", tree_id=tid, source_file=os.path.basename(path), source_lane=spec.get("source_lane", ""),
                   method_label=spec.get("method_label", ""), md5=hashlib.md5(text.encode()).hexdigest(), n_leaves=len(leaves), n_internal=len(nodes) - len(leaves),
                   top_node_children=len(top.children), serialisation="unrooted (top node of the file has 3 or more children)" if len(top.children) >= 3 else "top node of the file has 2 children",
                   rooting_as_given=spec.get("rooting_as_given", ""), alternative_roots=alt, chosen_root="", support_labels=spec.get("support_labels", []),
                   status="PROVISIONAL", catalogue_digest=catalogue_digest(graph))
    count = {}
    for n in leaves:
        count[n.label] = count.get(n.label, 0) + 1
    hos = spec.get("hap_of_species", {}); per_copy = {}
    for n in nodes:
        nid = f"TN|{tid}|n{n.idx}"; sup = _support(n.label) if n.children else []
        a = dict(tree_id=tid, index=n.idx, is_leaf=not n.children, label_as_given=n.label, length=n.length, support=sup,
                 support_1=sup[0] if sup else None, support_2=sup[1] if len(sup) > 1 else None, split_id=split_id(n) if n.parent is not None else "",
                 species="", leaf_id="", og="", hap="")
        if not n.children:
            parts = n.label.split(sep) if sep else [n.label]
            g = lambda k: parts[L[k]] if k in L and L[k] < len(parts) else ""
            a.update(species=g("species"), leaf_id=g("id") or n.label, og=g("og"))
            a["hap"] = hos.get(a["species"], hos.get(a["leaf_id"].split("_")[0], ""))
        graph.add_node(nid, "tree_node", **a)
        if n.parent is not None:
            graph.add_edge("tree_edge", nid, f"TN|{tid}|n{n.parent.idx}", evidence_source=spec.get("source_lane", ""), metric="branch_length",
                           value="" if n.length is None else n.length, direction="as serialised in the file, not a root")
        if n.children or not a["hap"]:
            continue
        if count[n.label] > 1:
            _led(graph, tid, n.label, "duplicated leaf label in the tree: not mapped", nid); continue
        ids = sorted(bridge.get(a["leaf_id"], [])) if bridge is not None else [a["leaf_id"]]
        if not ids:
            _led(graph, tid, n.label, "unmapped: leaf id is not in the bridge table", nid); continue
        hits, why = set(), ""
        for i in ids:
            c, w = reconcile_copy(graph, {"h": a["hap"], "i": i}, {"hap": "h", "id": "i"})
            if c is None and "excluded assembly interval" in w:
                c = graph.resolve(a["hap"], i)
            if c:
                hits.add(c)
            else:
                why = w
        if len(hits) != 1:
            _led(graph, tid, n.label, ("unmapped: " + why.replace("unmatched: ", "")) if not hits else f"ambiguous: leaf maps to {len(hits)} copies", ";".join(sorted(hits)) or ";".join(ids)); continue
        c = hits.pop(); ex = graph.nodes[c]["excluded"]
        graph.add_edge("leaf_is_copy", nid, c, evidence_source=spec.get("source_lane", ""), eligible=not ex,
                       uncertainty="copy in an excluded assembly interval" if ex else "")
        per_copy.setdefault(c, []).append(n.label)
        if ex:
            _led(graph, tid, n.label, "leaf maps to a copy in an excluded assembly interval: kept and flagged, not eligible", c)
    for c, ls in sorted(per_copy.items()):
        if len(ls) > 1:
            _led(graph, tid, ";".join(sorted(ls)), f"note: {len(ls)} leaves map to the same copy (all kept)", c)
    graph.ledger("tree_import").sort(key=lambda r: json.dumps(r, sort_keys=True))
    return f"TR|{tid}"


class TreeView:
    """read-only unrooted view of an imported tree: sides of every branch as sets of copies / leaves"""
    def __init__(self, graph, tree_id, eligible_only=True):
        self.g, self.tid = graph, tree_id; self.nbr = {}
        self.nodes = [n for n in graph.nodes_of("tree_node") if graph.nodes[n]["tree_id"] == tree_id]
        if not self.nodes:
            raise KeyError(f"tree {tree_id} is not imported")
        for n in self.nodes:
            self.nbr.setdefault(n, [])
        for e in graph.edges_of("tree_edge"):
            if e["src"] in self.nbr:
                self.nbr[e["src"]].append(e["dst"]); self.nbr[e["dst"]].append(e["src"])
        self.copy_of = {}
        for e in graph.edges_of("leaf_is_copy"):
            if e["src"] in self.nbr and (e["eligible"] or not eligible_only):
                self.copy_of[e["src"]] = e["dst"]
        self.copies = set(self.copy_of.values()); self._side = {}

    def leaves_beyond(self, u, v):
        """leaf nodes reached from v without going back through u"""
        k = (u, v)
        if k not in self._side:
            out, st = [], [(u, v)]
            while st:
                a, b = st.pop()
                if self.g.nodes[b]["is_leaf"]:
                    out.append(b)
                else:
                    st.extend((b, w) for w in self.nbr[b] if w != a)
            self._side[k] = frozenset(out)
        return self._side[k]

    def copies_beyond(self, u, v):
        return {self.copy_of[x] for x in self.leaves_beyond(u, v) if x in self.copy_of}

    def branch_for(self, copies, scope=None):
        """directed branch (u, v) whose far side holds exactly `copies` among the mapped copies in `scope` (default: all mapped
        copies of the tree); the smallest such side. None if the copies are not one side of any branch."""
        want = set(copies); scope = self.copies if scope is None else set(scope); best = None
        if not want or not want <= self.copies:
            return None
        for u in sorted(self.nbr):
            for v in self.nbr[u]:
                if self.copies_beyond(u, v) & scope == want:
                    k = (len(self.leaves_beyond(u, v)), v, u)
                    if best is None or k < best[0]:
                        best = (k, (u, v))
        return best[1] if best else None


def scheme_tree_agreement(graph, scheme, tree_id, anchor=False, primary_only=True):
    """Compare the groups of an imported scheme with an imported tree. One row per group: copies, copies that are leaves of the
    tree, one_branch_side (True / False / 'not_testable'), the branch. With anchor = True a hog_at_tree_node edge is stored for
    every group that is one side of a branch; a group that is not is listed in the ledger and nothing is changed."""
    T = TreeView(graph, tree_id); rows = []
    for h in graph.nodes_of("hog"):
        if graph.nodes[h]["scheme"] != scheme:
            continue
        cps = sorted({e["src"] for e in graph.edges_of("in_hog", dst=h) if (e["assignment"] == "primary" or not primary_only) and not graph.nodes[e["src"]]["excluded"]})
        if not cps:
            continue
        inside = [c for c in cps if c in T.copies]; br = T.branch_for(inside) if inside else None
        state = "not_testable" if not inside else bool(br)
        row = dict(scheme=scheme, tree=tree_id, group=graph.nodes[h]["hog_id"], copies=len(cps), copies_in_tree=len(inside), copies_not_in_tree=len(cps) - len(inside),
                   one_branch_side=state, tree_node=br[1] if br else "", away_from=br[0] if br else "",
                   support=graph.nodes[br[1]]["support"] if br else [])
        rows.append(row)
        if anchor and br:
            graph.add_edge("hog_at_tree_node", h, br[1], evkey=tree_id, away_from=br[0], evidence_source=f"tree {tree_id}", metric="copies_in_tree", value=len(inside),
                           uncertainty="" if len(inside) == len(cps) else f"{len(cps) - len(inside)} copies of the group are not leaves of this tree")
        elif anchor and state is False:
            _led(graph, tree_id, f"{scheme}:{graph.nodes[h]['hog_id']}", "group is not one side of any branch of this tree: reported, not anchored, not changed", ";".join(inside))
    return sorted(rows, key=lambda r: r["group"])


def nesting_vs_tree(graph, tree_id, add_from_tree=None):
    """Check every imported hog_nested_in edge against the tree: the child's copies must lie on the parent's side of the tree.
    Rows: child, parent, agrees (True / False / 'not_testable'). add_from_tree = (child scheme, parent scheme): ALSO add nesting
    edges between the two imported schemes where the tree shows it (child side inside parent side, both groups being one side of
    a branch); no group is created or changed."""
    T = TreeView(graph, tree_id)

    def side(h):
        cps = [e["src"] for e in graph.edges_of("in_hog", dst=h) if e["assignment"] == "primary" and e["src"] in T.copies]
        if not cps:        # a group without own copies (declared parent): the union of its children
            cps = sorted({c for k in graph.sources(h, "hog_nested_in") for c in (side(k)[0] or [])})
        br = T.branch_for(cps) if cps else None
        return (set(cps) if cps else None), br
    if add_from_tree:
        kids = [h for h in graph.nodes_of("hog") if graph.nodes[h]["scheme"] == add_from_tree[0]]
        pars = [h for h in graph.nodes_of("hog") if graph.nodes[h]["scheme"] == add_from_tree[1]]
        for k in kids:
            ck, bk = side(k)
            if not bk or graph.targets(k, "hog_nested_in"):
                continue
            fit = sorted((len(cp), p) for p in pars for cp, bp in [side(p)] if bp and ck < cp)
            if fit:
                graph.add_edge("hog_nested_in", k, fit[0][1], evidence_source=f"tree {tree_id}: child branch side inside parent branch side", method_version="gfcgraph.trees.nesting_vs_tree")
    rows = []
    for e in graph.edges_of("hog_nested_in"):
        ck, bk = side(e["src"]); cp, bp = side(e["dst"])
        ok = "not_testable" if not ck or not cp else bool(bk and bp and ck <= cp)
        rows.append(dict(tree=tree_id, child=graph.nodes[e["src"]]["hog_id"], parent=graph.nodes[e["dst"]]["hog_id"], agrees=ok, source=e["evidence_source"],
                         child_one_branch_side=bool(bk), parent_one_branch_side=bool(bp)))
    return sorted(rows, key=lambda r: (r["child"], r["parent"]))


def link_dup_nodes_to_tree(graph, spec):
    """Tie imported duplication nodes (WL05 D2: tree + node number) to the copies below them THROUGH the leaves of an imported tree.
    spec: dup_tree (tree id of the duplication nodes), tree (imported tree id), same_file (must be true: the mapping states that
    the duplication nodes were computed on this very tree file), expect {hap: kept column with the number of leaves of that
    haplotype below the node}, drop_species [species pruned by the source before it counted].
    The node number gives the node; the SIDE that is 'below' depends on the root the source used, so it is taken only when the
    leaf counts of the source fit exactly one side. Otherwise the node is linked without copies and the case is in the ledger."""
    tid = spec["tree"]; n = dict(linked=0, node_only=0, not_linked=0)
    dns = [d for d in graph.nodes_of("dup_node") if graph.nodes[d]["tree_id"] == spec["dup_tree"]]
    if not spec.get("same_file"):
        for d in dns:
            _led(graph, tid, d, "duplication node of another tree (the mapping does not state the same tree file): not linked"); n["not_linked"] += 1
        return n
    T = TreeView(graph, tid); drop = set(spec.get("drop_species", [])); N = graph.nodes
    for d in dns:
        node = f"TN|{tid}|n{N[d]['node_id']}"
        if not str(N[d]["node_id"]).isdigit() or node not in N or N[node]["is_leaf"]:
            _led(graph, tid, d, "no internal node with this number in the tree (e.g. the 'root' event of the source): not linked", N[d]["node_id"]); n["not_linked"] += 1; continue
        exp = {h: int(float(N[d]["src_attrs"].get(col) or -1)) for h, col in spec.get("expect", {}).items()}
        fits = []
        for u in T.nbr[node]:
            lv = [x for w in T.nbr[node] if w != u for x in T.leaves_beyond(node, w) if N[x]["species"] not in drop]
            cnt = {}
            for x in lv:
                cnt[N[x]["hap"]] = cnt.get(N[x]["hap"], 0) + 1
            if exp and all(cnt.get(h, 0) == k for h, k in exp.items()):
                fits.append(u)
        if len(fits) != 1:
            graph.add_edge("dup_node_at_tree_node", d, node, evkey=tid, away_from="", evidence_source="node number of the source", uncertainty="side below the node not determined")
            _led(graph, tid, d, ("no leaf counts given" if not exp else "leaf counts of the source fit no side of the node" if not fits else f"leaf counts fit {len(fits)} sides") + ": node linked, copies not", node)
            n["node_only"] += 1; continue
        u = fits[0]
        graph.add_edge("dup_node_at_tree_node", d, node, evkey=tid, away_from=u, evidence_source="node number of the source; side fixed by its leaf counts")
        for w in T.nbr[node]:
            if w != u:
                for c in sorted(T.copies_beyond(node, w)):
                    graph.add_edge("copy_under_dup_node", c, d, evkey=tid, evidence_source=f"leaves of tree {tid}", method_version="gfcgraph.trees.link_dup_nodes_to_tree")
        n["linked"] += 1
    graph.ledger("tree_import").sort(key=lambda r: json.dumps(r, sort_keys=True))
    return n


def tree_table(graph, tree_id):
    rows = []
    for n in graph.nodes_of("tree_node"):
        a = graph.nodes[n]
        if a["tree_id"] == tree_id:
            rows.append(dict(node=n, index=a["index"], parent=(graph.targets(n, "tree_edge") or [""])[0], is_leaf=a["is_leaf"], label_as_given=a["label_as_given"],
                             support_1=a["support_1"], support_2=a["support_2"], length=a["length"], split_id=a["split_id"], species=a["species"], hap=a["hap"],
                             leaf_id=a["leaf_id"], copy=(graph.targets(n, "leaf_is_copy") or [""])[0]))
    return sorted(rows, key=lambda r: r["index"])


def check_trees(graph):
    N = graph.nodes; out = []; dig = catalogue_digest(graph)

    def add(name, what, bad):
        bad = sorted(str(b) for b in bad); out.append(dict(name=name, ok=not bad, n_violations=len(bad), examples=bad[:5], what=what))
    tn = graph.nodes_of("tree_node"); par = {}; cp = {}
    for e in graph.edges_of("tree_edge"):
        par.setdefault(e["src"], []).append(e["dst"])
    for e in graph.edges_of("leaf_is_copy"):
        cp.setdefault(e["src"], []).append(e["dst"])
    add("T01_tree_structure", "every tree node belongs to an imported tree and has one parent in the file, except the top node (none)",
        [n for n in tn if f"TR|{N[n]['tree_id']}" not in N or len(par.get(n, [])) != (0 if N[n]["index"] == 0 else 1)
         or any(N[p]["tree_id"] != N[n]["tree_id"] for p in par.get(n, []))])
    add("T02_leaf_one_copy", "a leaf maps to at most one copy, of its own haplotype; internal nodes map to none",
        [n for n in tn if len(cp.get(n, [])) > 1 or (cp.get(n) and (not N[n]["is_leaf"] or N[cp[n][0]]["hap"] != N[n]["hap"]))])
    add("T03_leaf_on_excluded_copy_flagged", "a leaf that maps to an excluded copy is flagged not eligible",
        [e["src"] for e in graph.edges_of("leaf_is_copy") if N[e["dst"]]["excluded"] == e["eligible"]])
    add("T04_no_root_chosen", "no root is chosen for an imported tree; alternative roots are attributes only", [t for t in graph.nodes_of("tree") if N[t]["chosen_root"]])
    add("T05_tree_current", "every imported tree is PROVISIONAL and carries the digest of the current copy catalogue",
        [t for t in graph.nodes_of("tree") if N[t]["status"] != "PROVISIONAL" or N[t]["catalogue_digest"] != dig])
    comp = {k: m for k, m in graph.meta.get("hog_schemes", {}).items() if m.get("kind_of_scheme") == "ML-tree reconciliation (computed here)"}
    add("T07_no_group_for_an_excluded_copy", "a copy in an excluded assembly interval has no assignment in a computed (ML-reconciliation) scheme, and no group counts such a copy",
        [(e["src"], e["dst"]) for e in graph.edges_of("in_hog") if e["evkey"] in comp and N[e["src"]]["excluded"]]
        + [h for h in graph.nodes_of("hog") if N[h].get("scheme") in comp and N[h]["level"] == comp[N[h]["scheme"]]["levels"][-1]
           and N[h].get("n_copies") != len({e["src"] for e in graph.edges_of("in_hog", dst=h)})])
    add("T06_links_within_one_tree", "group and duplication-node anchors point to a node of the tree they name",
        [(e["src"], e["dst"]) for t in ("hog_at_tree_node", "dup_node_at_tree_node") for e in graph.edges_of(t) if N[e["dst"]]["tree_id"] != e["evkey"]])
    return out

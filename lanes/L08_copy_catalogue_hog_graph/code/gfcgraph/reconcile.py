"""Gene-tree / species-tree reconciliation and extraction of hierarchical groups (HOGs) at chosen species-tree nodes.
Standard library only. This is the evolutionary ASSIGNMENT step; the graph stores its result as one named scheme beside the
imported ones. No scheme is canonical: every view names the scheme it reads.

Method (minimal adapter of the two existing local methods, see the receipt: array-catalogue scripts 21 + 25 and WL05 D2b):
 rooting      explicit input, never chosen silently. Kinds: given (the file is rooted) | edge (u, v) | outgroup (species) |
              midpoint | min_dup (fewest duplications; ALL tied roots are returned, ordered by LCA-mapping losses as WL05 D2b).
 node call    species_overlap: duplication when two child subtrees share a species (rule of both existing codes, as OrthoFinder);
              lca: duplication when a child maps to the same species-tree node as its parent (classic LCA reconciliation).
              Every node is mapped to M = the lowest species-tree node that holds all species below it.
 support      a duplication call whose branch support is under the threshold is 'unresolved': it is neither cut nor counted
              as a duplication. No threshold is approved; the caller gives it.
 HOG at X     walking down from the root: a supported duplication mapped to X or to an ancestor of X is cut (it happened before
              the speciation at X); a speciation above X is passed through; the first node reached that is not cut is one group
              at X = the genes that descend from one gene of the ancestor X. Groups at a deeper node contain the groups at a
              shallower node (nesting is exact, from the same rooted tree).
 kinds        hog | singleton (one leaf) | residual (an unresolved node at or above X is inside: the group may hold > 1 ancestral
              gene) ; flags: discordant (species of X split by a speciation above X), polytomy, low_support_inside.
 not grouped  leaves of species outside X (out of scope) and copies that are not leaves of the tree (unresolved; never forced
              into a group, never read as a loss).
Same HOG never implies one-to-one orthology: a group can hold several copies per haplotype.
"""
import hashlib, json, re
from .trees import parse_newick, _support
from .integrate import catalogue_digest

METHOD = "gfcgraph.reconcile 0.1"
RULES = ("species_overlap", "lca")


class RootError(ValueError):
    pass


# ---------------------------------------------------------------------------------------------- species tree
class SpeciesTree:
    def __init__(self, newick):
        ns = parse_newick(newick); self.text = newick.strip()
        self.leaves = sorted(n.label for n in ns if not n.children)
        if len(set(self.leaves)) != len(self.leaves):
            raise ValueError("species tree: duplicated species")
        self.bit = {s: 1 << i for i, s in enumerate(self.leaves)}; self.mask = {}; self.parent = {}; self.depth = {}
        for n in reversed(ns):
            if n.children and (not n.label or _support(n.label)):
                raise ValueError("species tree: every internal node needs a name (e.g. N0, N12)")
            if n.label in self.mask:
                raise ValueError(f"species tree: node name {n.label} used twice")
            self.mask[n.label] = self.bit[n.label] if not n.children else sum(self.mask[c.label] for c in n.children)
        for n in ns:
            self.parent[n.label] = n.parent.label if n.parent else None
            self.depth[n.label] = 0 if n.parent is None else self.depth[n.parent.label] + 1
        self.root = ns[0].label
        self._order = sorted(self.mask, key=lambda k: (bin(self.mask[k]).count("1"), k))
        self.md5 = hashlib.md5(self.text.encode()).hexdigest()

    def lca(self, m):
        for k in self._order:
            if self.mask[k] & m == m:
                return k
        return self.root

    def at_or_above(self, a, x):
        """a is x or an ancestor of x"""
        return self.mask[x] & self.mask[a] == self.mask[x]

    def within(self, a, x):
        return self.mask[a] & self.mask[x] == self.mask[a]


# ---------------------------------------------------------------------------------------------- unrooted gene tree
class GeneTree:
    """unrooted view of a parsed tree. Nodes keep the index of the file; a rooted reading names a node by the directed branch
    that leads to it: 'e<parent>-<node>' (or 'root')."""
    def __init__(self, nodes, species_of, drop_leaves=(), drop_species=()):
        self.nbr = {n.idx: [] for n in nodes}; self.leaf = {}; self.sup = {}; self.len = {}; self.label = {n.idx: n.label for n in nodes}
        for n in nodes:
            if n.parent is not None:
                self.nbr[n.idx].append(n.parent.idx); self.nbr[n.parent.idx].append(n.idx); k = frozenset((n.idx, n.parent.idx))
                self.sup[k] = _support(n.label) if n.children else None; self.len[k] = n.length or 0.0
            if not n.children:
                self.leaf[n.idx] = species_of(n.label)
        self.top = nodes[0].idx; self.rooted_file = len(nodes[0].children) == 2; self.dropped = []
        for i in [i for i in self.leaf if self.label[i] in set(drop_leaves) or self.leaf[i] in set(drop_species)]:
            self.dropped.append(self.label[i]); self._remove(i); del self.leaf[i]
        changed = bool(self.dropped)
        while changed:                               # as WL05 D2b: drop emptied nodes, join the two branches of a degree-2 node
            changed = False
            for i in sorted(self.nbr):
                if i in self.leaf or i not in self.nbr:
                    continue
                d = len(self.nbr[i])
                if d <= 1:
                    self._remove(i); changed = True
                elif d == 2 and not (i == self.top and self.rooted_file):
                    a, b = self.nbr[i]; sa, sb = self.sup.get(frozenset((a, i))), self.sup.get(frozenset((b, i)))
                    s = [x for x in (sa, sb) if x]; ln = self.len.get(frozenset((a, i)), 0) + self.len.get(frozenset((b, i)), 0)
                    self._remove(i); self.nbr[a].append(b); self.nbr[b].append(a)
                    self.sup[frozenset((a, b))] = [min(v) for v in zip(*s)] if s else None; self.len[frozenset((a, b))] = ln; changed = True
        self.rooted_file = self.top in self.nbr and len(self.nbr[self.top]) == 2 and self.rooted_file
        self.edges = sorted((u, v) for u in self.nbr for v in self.nbr[u] if u < v)

    def _remove(self, i):
        for j in self.nbr.pop(i):
            if j in self.nbr:
                self.nbr[j].remove(i)

    def leaves_beyond(self, u, v):
        out, st = [], [(u, v)]
        while st:
            a, b = st.pop()
            if b in self.leaf:
                out.append(b)
            else:
                st.extend((b, w) for w in self.nbr[b] if w != a)
        return out


def gene_tree_from_newick(text, species_of=None, drop_leaves=(), drop_species=()):
    return GeneTree(parse_newick(text), species_of or (lambda lab: lab.split("|")[0]), drop_leaves, drop_species)


def gene_tree_from_graph(graph, tree_id, drop_leaves=(), drop_species=()):
    """the imported tree of the graph (same node indices as its TN nodes)"""
    class _N:
        pass
    N = graph.nodes; by = {}
    for n in graph.nodes_of("tree_node"):
        if N[n]["tree_id"] == tree_id:
            x = _N(); x.idx = N[n]["index"]; x.label = N[n]["label_as_given"]; x.length = N[n]["length"]; x.children = []; x.parent = None; x.species = N[n]["species"]; by[n] = x
    if not by:
        raise KeyError(f"tree {tree_id} is not imported")
    for e in graph.edges_of("tree_edge"):
        if e["src"] in by:
            by[e["src"]].parent = by[e["dst"]]; by[e["dst"]].children.append(by[e["src"]])
    nodes = sorted(by.values(), key=lambda x: x.idx); sp = {x.label: x.species for x in nodes if not x.children}
    return GeneTree(nodes, lambda lab: sp[lab], drop_leaves, drop_species)


# ---------------------------------------------------------------------------------------------- decided defaults
FROM_SETTINGS = "from_settings"          # default of min_support: the decided high-confidence rule in settings.r3_min_support


def resolve_min_support(graph, min_support, where):
    """Author decision 2026-11-29 (HOG.AUTH.I010): SH-aLRT >= 80 AND UFBoot >= 95 is the DEFAULT of every stored or compared
    extraction. A call without a threshold must say so (min_support=None) and is written to the ledger hog_settings."""
    if isinstance(min_support, str) and min_support == FROM_SETTINGS:
        from .settings import DEFAULTS
        return list((graph.settings.get("r3_min_support") or DEFAULTS["r3_min_support"])["high_confidence"])
    if min_support is None:
        graph.ledger("hog_settings").append(dict(function=where, setting="min_support", value="none",
                                                 note="explicit argument: no support threshold; the decided default (SH-aLRT >= 80 and UFBoot >= 95) was NOT applied"))
    return min_support


def prune_species_tree(species_tree, keep):
    """reference species tree pruned to the taxa present (author decision, HOG.AUTH.I013 / I014). Internal nodes left with one
    child are removed; the names of the remaining internal nodes are unchanged. -> (SpeciesTree, removed species, collapsed node names)"""
    st = species_tree if isinstance(species_tree, SpeciesTree) else SpeciesTree(species_tree); keep = set(keep) & set(st.leaves)
    if keep == set(st.leaves) or len(keep) < 2:
        return st, [], []
    ns = parse_newick(st.text); gone = []
    def build(n):
        if not n.children:
            return n.label if n.label in keep else None
        kids = [x for x in (build(c) for c in n.children) if x]
        if not kids:
            return None
        if len(kids) == 1:
            gone.append(n.label); return kids[0]
        return "(" + ",".join(kids) + ")" + n.label
    return SpeciesTree(build(ns[0]) + ";"), sorted(set(st.leaves) - keep), gone


NOT_ASSESSABLE = "NOT_ASSESSABLE"        # state of a requested level that cannot be cut in one tree (B4 node fix, 2026-11-30)


def resolve_level(reference, level, tree, taxa=None):
    """Is the requested ancestral level (a node NAME of the reference species tree) a node of `tree` (the species tree pruned to
    the taxa of one gene tree, or another species tree)? Never a guess, never silent. -> dict(level, node, state, rule, reason,
    taxa_below_reference, taxa_present, taxa_missing, lineages_without_taxon).

    Rule (the descendant-taxon rule of crosswalk.equivalent, plus the condition that the split itself is sampled):
     (a) at least TWO child lineages of `level` in the reference tree keep a taxon in `tree`. If not, the node was collapsed into
         its child by the pruning: the node that now holds the same taxa is a different, shallower split and is NOT used;
     (b) `tree` has a node whose descendant taxa, restricted to the taxa both trees sample, are the same non-empty set as those
         of `level` (crosswalk.equivalent). That node is used: state 'present' when it carries the same name, 'mapped_equivalent'
         when it carries another name (the mapping is in `node` and `rule`).
    Otherwise state NOT_ASSESSABLE with the reason and the missing taxa; `node` is empty and nothing is cut at this level.
    taxa: the species that are leaves of the gene tree, when `tree` may hold more (prune_species_tree returns the tree unpruned
    when fewer than two species are left): only these count as sampled."""
    from .crosswalk import equivalent, node_taxa_from_species_tree
    ref = reference if isinstance(reference, SpeciesTree) else SpeciesTree(reference)
    if level not in ref.mask:
        raise ValueError(f"{level} is not a node of the reference species tree")
    below, _ = node_taxa_from_species_tree(ref, level); shared = set(ref.leaves) & set(tree.leaves) & (set(taxa) if taxa is not None else set(tree.leaves))
    present = sorted(set(below) & shared); missing = sorted(set(below) - shared)
    kids = sorted(k for k, p in ref.parent.items() if p == level) or [level]
    side = {k: sorted(s for s in ref.leaves if ref.bit[s] & ref.mask[k] and s in shared) for k in kids}
    empty = [k for k in kids if not side[k]]
    out = dict(level=level, node="", state=NOT_ASSESSABLE, rule="", reason="", taxa_below_reference=sorted(below), taxa_present=present, taxa_missing=missing, lineages_without_taxon=empty)
    if not present:
        out["reason"] = f"level {level} absent after pruning: no taxon below it is in this tree (taxa missing: {', '.join(missing)})"
        return out
    if len(kids) > 1 and len(kids) - len(empty) < 2:
        out["reason"] = (f"level {level} absent after pruning: only one of its {len(kids)} descendant lineages has a taxon in this tree (lineage(s) without a taxon: {', '.join(empty)}; "
                         f"taxa missing: {', '.join(missing)}). The node left with the taxa {', '.join(present)} is a different, shallower split and is not used")
        return out
    m = 0
    for s in present:
        m |= tree.bit[s]
    node = tree.lca(m); nb, _ = node_taxa_from_species_tree(tree, node); ok, _, ra, rb = equivalent(below, ref.leaves, nb, sorted(shared))
    if not ok:
        out["reason"] = f"level {level}: no node of this species tree has the same taxa below it on the shared sampling ({', '.join(ra)}); the nearest node {node} holds {', '.join(rb)}"
        return out
    out.update(node=node, state="present" if node == level else "mapped_equivalent",
               rule="same node name and same taxa below it" if node == level else f"{level} -> {node}: same taxa below both nodes on the shared sampling ({', '.join(ra)}), and two or more descendant lineages of {level} are sampled")
    return out


# ---------------------------------------------------------------------------------------------- rooting
def _sup_ok(sup, min_support, support_index):
    """min_support None = no filter; a number = that value at support_index; a list = one minimum per support value (all must pass)"""
    if min_support is None:
        return True
    if not sup:
        return False
    if isinstance(min_support, (list, tuple)):
        return len(sup) >= len(min_support) and all(m is None or s >= m for s, m in zip(sup, min_support))
    return len(sup) > support_index and sup[support_index] >= min_support


def roots(gt, st, root, rule="species_overlap"):
    """root spec -> list of (root key, root) where root = ('node', i) or ('edge', u, v). Explicit; several for min_dup ties.
    root: 'given' | 'midpoint' | 'min_dup' | 'min_dup_min_loss' (loss-aware) | {'edge': [u, v]} | {'outgroup': [species ...]}"""
    if root == "given":
        if not gt.rooted_file:
            raise RootError("the tree file is not rooted (its top node has 3 or more children): give a root")
        return [("given", ("node", gt.top))]
    if isinstance(root, dict) and "edge" in root:
        u, v = sorted(root["edge"])
        if (u, v) not in gt.edges:
            raise RootError(f"no branch {u}-{v} in the tree")
        return [(f"edge:e{u}-{v}", ("edge", u, v))]
    if isinstance(root, dict) and "outgroup" in root:
        want = sorted(i for i, s in gt.leaf.items() if s in set(root["outgroup"]))
        if not want:
            raise RootError("no leaf of the outgroup species in the tree")
        for u, v in gt.edges:
            for a, b in ((u, v), (v, u)):
                if sorted(gt.leaves_beyond(a, b)) == want:
                    return [("outgroup:" + "+".join(sorted(root["outgroup"])), ("edge", u, v))]
        raise RootError("the outgroup leaves are not one side of a branch: this root cannot be applied")
    if root == "midpoint":
        def far(start):
            dist = {start: 0.0}; prev = {}; st_ = [start]
            while st_:
                x = st_.pop()
                for y in gt.nbr[x]:
                    if y not in dist:
                        dist[y] = dist[x] + gt.len.get(frozenset((x, y)), 0.0); prev[y] = x; st_.append(y)
            end = max(sorted(gt.leaf), key=lambda i: dist[i]); return end, dist, prev
        a, _, _ = far(min(gt.leaf)); b, dist, prev = far(a); half = dist[b] / 2.0; x = b
        if a == b or dist[b] <= 0:
            raise RootError("midpoint rooting needs branch lengths: this root cannot be applied")
        while x != a and dist[prev[x]] > half:
            x = prev[x]
        u, v = sorted((x, prev[x]))
        return [("midpoint", ("edge", u, v))]
    if root in ("min_dup", "min_dup_min_loss"):
        scored = []
        for u, v in gt.edges:
            R = Rooted(gt, st, ("edge", u, v), rule, None, 0)
            scored.append((R.n_dup_calls, R.losses, u, v))
        best = min(s[0] for s in scored); tied = sorted(s for s in scored if s[0] == best)
        if root == "min_dup_min_loss":           # loss-aware root (sensitivity): the fewest-duplication roots with the fewest losses, ties kept
            lo = min(s[1] for s in tied); tied = [s for s in tied if s[1] == lo]
            return [(f"min_dup_min_loss#{k + 1}of{len(tied)}:e{u}-{v}", ("edge", u, v)) for k, (_, _, u, v) in enumerate(tied)]
        return [(f"min_dup#{k + 1}of{len(tied)}:e{u}-{v}", ("edge", u, v)) for k, (_, _, u, v) in enumerate(tied)]
    raise RootError(f"unknown root specification {root!r}")


# ---------------------------------------------------------------------------------------------- reconciliation of one rooted reading
class Rooted:
    """one rooted reading of the gene tree, every internal node called speciation / duplication / unresolved and mapped to M"""
    def __init__(self, gt, st, root, rule="species_overlap", min_support=None, support_index=0):
        if rule not in RULES:
            raise ValueError(f"rule must be one of {RULES}")
        self.gt, self.st, self.rule, self.min_support, self.support_index = gt, st, rule, min_support, support_index
        self.kids = {}; self.mask = {}; self.M = {}; self.call = {}; self.sup = {}; self.par = {}; unknown = set()
        if root[0] == "node":
            self.root_id = "root"; top = [(root[1], w) for w in gt.nbr[root[1]]]; self.sup["root"] = None; self.terminal = {"root"}
        else:
            _, u, v = root; self.root_id = "root"; top = [(u, v), (v, u)]; self.sup["root"] = gt.sup.get(frozenset((u, v)))
            self.terminal = {"root"} if (u in gt.leaf or v in gt.leaf) else set()
        self.kids["root"] = [f"e{a}-{b}" for a, b in top]; order = []; st_ = list(top)
        for a, b in top:
            self.par[f"e{a}-{b}"] = "root"
        self.end = {"root": None}
        while st_:
            a, b = st_.pop(); k = f"e{a}-{b}"; order.append(k); self.end[k] = b
            if a in gt.leaf:
                self.terminal.add(k)                # the branch above this node is a terminal branch (root placed on a leaf branch)
            self.sup[k] = gt.sup.get(frozenset((a, b)))
            ch = [] if b in gt.leaf else [(b, w) for w in gt.nbr[b] if w != a]
            self.kids[k] = [f"e{x}-{y}" for x, y in ch]
            for x, y in ch:
                self.par[f"e{x}-{y}"] = k
            st_.extend(ch)
        self.order = ["root"] + order
        for k in reversed(self.order):
            if not self.kids[k]:
                sp = gt.leaf[self.end[k]]
                if sp not in st.bit:
                    unknown.add(sp)
                self.mask[k] = st.bit.get(sp, 0)
            else:
                self.mask[k] = 0
                for c in self.kids[k]:
                    self.mask[k] |= self.mask[c]
            self.M[k] = st.lca(self.mask[k]) if self.mask[k] else None
        self.unknown_species = sorted(unknown); self.n_dup_calls = 0; self.losses = 0
        for k in self.order:
            ch = self.kids[k]
            if not ch:
                self.call[k] = "leaf"; continue
            ms = [self.mask[c] for c in ch]
            if rule == "species_overlap":
                dup = any(ms[i] & ms[j] for i in range(len(ms)) for j in range(i + 1, len(ms)))
            else:
                dup = any(self.kids[c] and self.M[c] == self.M[k] for c in ch) or any(ms[i] & ms[j] for i in range(len(ms)) for j in range(i + 1, len(ms)))
            self.n_dup_calls += dup
            self.call[k] = "speciation" if not dup else ("duplication" if _sup_ok(self.sup[k], min_support, support_index) or k in self.terminal else "unresolved")
        for k in self.order[1:]:                          # LCA-mapping loss count, as WL05 D2b (used only to order tied roots)
            p = self.par[k]
            if self.M[k] and self.M[p]:
                dd = st.depth[self.M[k]] - st.depth[self.M[p]]; self.losses += max(0, dd - (0 if self.call[p] != "speciation" else 1))

    def leaves(self, k):
        out, st_ = [], [k]
        while st_:
            x = st_.pop()
            if not self.kids[x]:
                out.append(self.end[x])
            else:
                st_.extend(self.kids[x])
        return sorted(out)

    def node_table(self):
        rows = []
        for k in self.order:
            if self.kids[k]:
                rows.append(dict(node=k, tree_index=self.end[k], call=self.call[k], species_tree_node=self.M[k], support=self.sup[k] or [],
                                 n_children=len(self.kids[k]), n_leaves=len(self.leaves(k)), polytomy=len(self.kids[k]) > 2))
        return rows

    def hogs(self, X):
        """groups at species-tree node X -> list of dict(anchor, kind, flags, leaves (tree indices), M). See the module text."""
        st = self.st
        if X not in st.mask:
            raise ValueError(f"{X} is not a node of the species tree")          # callers that prune per configuration ask resolve_level() first
        # Every group has an ANCHOR (the node where it was opened). A supported duplication at or above X opens one group per
        # child; a speciation above X does the same (its children are different lineages at X). An UNRESOLVED node at or above X
        # opens nothing: it is passed through, supported duplications below it still cut, and the leaves left over stay in the
        # enclosing group, which becomes 'residual' (author decision 2026-11-29: weaker nodes are kept as uncertain, their
        # descendants are never deleted; same outcome as script 25 on one root).
        mx = st.mask[X]; grp = {}; todo = [("root", "root", frozenset())]
        def g_(anchor, fl):
            d = grp.setdefault(anchor, dict(leaves=[], flags=set(), unresolved=False)); d["flags"] |= fl; return d
        while todo:
            k, anchor, fl = todo.pop()
            if not self.mask[k] & mx:
                continue                                   # no species of X below: out of scope at X
            ch = self.kids[k]; M = self.M[k]; above = bool(ch) and st.at_or_above(M, X)
            if ch and self.call[k] == "duplication" and above:
                todo.extend((c, c, fl | ({"polytomy"} if len(ch) > 2 else frozenset())) for c in ch); continue
            if ch and self.call[k] == "speciation" and above and M != X:
                inx = [c for c in ch if self.mask[c] & mx]
                todo.extend((c, c, fl | ({"discordant"} if len(inx) > 1 else frozenset())) for c in ch); continue
            if ch and self.call[k] == "unresolved" and above:
                g_(anchor, fl)["unresolved"] = True
                todo.extend((c, anchor, fl) for c in ch); continue
            d = g_(anchor, fl); d["leaves"] += [i for i in self.leaves(k) if st.bit.get(self.gt.leaf[i], 0) & mx]
            if any(self.kids[x] and self.call[x] == "unresolved" for x in self._below(k)):
                d["flags"].add("low_support_inside")
        out = []
        for anchor, d in grp.items():
            if not d["leaves"]:
                continue
            flags = set(d["flags"])
            if d["unresolved"]:
                kind = "residual"; flags |= {"unresolved_node_inside", "low_support_inside"}
            else:
                kind = "singleton" if len(d["leaves"]) == 1 else "hog"
            out.append(dict(level=X, anchor=anchor, tree_index=self.end[anchor], kind=kind, flags=sorted(flags), leaves=sorted(d["leaves"]), M=self.M[anchor]))
        return sorted(out, key=lambda g: g["leaves"])

    def _below(self, k):
        out, st_ = [], [k]
        while st_:
            x = st_.pop(); out.append(x); st_.extend(self.kids[x])
        return out


def reconcile(gt, st, root, rule="species_overlap", min_support=None, support_index=0):
    """-> list of (root key, Rooted): one per root that the specification names (several for tied min_dup roots)"""
    return [(key, Rooted(gt, st, r, rule, min_support, support_index)) for key, r in roots(gt, st, root, rule)]


# ---------------------------------------------------------------------------------------------- partitions and comparisons
def partition_of(rooted, X, name_of=None):
    """{leaf label or mapped name: anchor} for the leaves grouped at X"""
    name_of = name_of or (lambda i: rooted.gt.label[i]); out = {}
    for g in rooted.hogs(X):
        for i in g["leaves"]:
            if name_of(i) is not None:
                out[name_of(i)] = g["anchor"]
    return out


def compare_partitions(A, B, name_a="A", name_b="B"):
    """Two assignments {member: group} compared on SHARED members only. Returns (summary, group rows).
    summary: members, pairs grouped together in A / in B / in both, share of each kept in the other, groups identical.
    group rows (one per group of A and of B): relation = identical | nested_in (inside one group of the other scheme) |
    split_into (exactly the union of several groups of the other) | incompatible (overlaps a group of the other without
    containing it or being contained). Incompatible partitions are reported; nothing is merged."""
    shared = sorted(set(A) & set(B)); ga, gb = {}, {}
    for m in shared:
        ga.setdefault(A[m], set()).add(m); gb.setdefault(B[m], set()).add(m)
    pairs = lambda g: {(x, y) for s in g.values() for x in s for y in s if x < y}
    pa, pb = pairs(ga), pairs(gb); both = pa & pb
    rows = []
    for me, other, own, oth in ((name_a, name_b, ga, gb), (name_b, name_a, gb, ga)):
        for k in sorted(own, key=str):
            s = own[k]; hit = sorted((o for o in oth if oth[o] & s), key=str)
            if len(hit) == 1 and oth[hit[0]] == s:
                rel = "identical"
            elif len(hit) == 1:
                rel = "nested_in"
            elif all(oth[o] <= s for o in hit):
                rel = "split_into"
            else:
                rel = "incompatible"
            rows.append(dict(scheme=me, group=k, shared_members=len(s), relation=rel, other_scheme=other, other_groups=[str(o) for o in hit]))
    summary = dict(scheme_a=name_a, scheme_b=name_b, members_a=len(A), members_b=len(B), shared_members=len(shared), groups_a=len(ga), groups_b=len(gb),
                   pairs_together_a=len(pa), pairs_together_b=len(pb), pairs_together_both=len(both),
                   share_of_a_pairs_kept_in_b=round(len(both) / len(pa), 4) if pa else "", share_of_b_pairs_kept_in_a=round(len(both) / len(pb), 4) if pb else "",
                   groups_identical=sum(1 for r in rows if r["scheme"] == name_a and r["relation"] == "identical"),
                   groups_incompatible_a=sum(1 for r in rows if r["scheme"] == name_a and r["relation"] == "incompatible"),
                   groups_incompatible_b=sum(1 for r in rows if r["scheme"] == name_b and r["relation"] == "incompatible"),
                   pairs_only_a=sorted(pa - pb)[:50], pairs_only_b=sorted(pb - pa)[:50])
    return summary, rows


def sensitivity(partitions):
    """partitions: {setting name: {member: group}}. -> (pair table, stable groups). Pair table: for every two settings, the
    pairs of members grouped together under one and not the other (shared members only). Stable groups: member sets that are
    one whole group under EVERY setting (on the members present under all settings)."""
    names = sorted(partitions); common = set.intersection(*(set(p) for p in partitions.values())) if partitions else set()
    table = []
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            s, _ = compare_partitions(partitions[a], partitions[b], a, b)
            table.append({k: s[k] for k in ("scheme_a", "scheme_b", "shared_members", "groups_a", "groups_b", "pairs_together_a", "pairs_together_b",
                                            "pairs_together_both", "groups_identical", "groups_incompatible_a", "pairs_only_a", "pairs_only_b")})
    sets = []
    for n in names:
        g = {}
        for m, k in partitions[n].items():
            if m in common:
                g.setdefault(k, set()).add(m)
        sets.append({frozenset(v) for v in g.values()})
    stable = sorted((sorted(s) for s in set.intersection(*sets)), key=lambda s: (-len(s), s)) if sets else []
    return table, stable


# ---------------------------------------------------------------------------------------------- graph side
def scheme_name(tree_id, md5, root_key, rule, min_support, support_index, prefix="MLREC"):
    sup = "none" if min_support is None else ("+".join("x" if m is None else f"{m:g}" for m in min_support) if isinstance(min_support, (list, tuple)) else f"{min_support:g}i{support_index}")
    return f"{prefix}|{tree_id}~{md5[:8]}|{root_key}|{rule}|s{sup}"


def scheme_partition(graph, scheme, level=None, include_excluded=False):
    """{copy: group id} of a scheme stored in the graph (primary assignments). level: lift every group to its imported / computed
    ancestor at that level; copies without a group at that level are left out."""
    from .layers import hog_at_level
    out = {}
    for e in graph.edges_of("in_hog"):
        if e["evkey"] != scheme or e["assignment"] != "primary" or (graph.nodes[e["src"]]["excluded"] and not include_excluded):
            continue
        h = e["dst"] if level is None else hog_at_level(graph, e["dst"], level)
        if h:
            out[e["src"]] = graph.nodes[h]["hog_id"]
    return out


def compare_schemes(graph, scheme_a, scheme_b, level_a=None, level_b=None, scope=None):
    """compare two stored schemes on shared members (optionally only the copies in `scope`)"""
    A, B = scheme_partition(graph, scheme_a, level_a), scheme_partition(graph, scheme_b, level_b)
    if scope is not None:
        A = {c: g for c, g in A.items() if c in scope}; B = {c: g for c, g in B.items() if c in scope}
    return compare_partitions(A, B, scheme_a + (f"@{level_a}" if level_a else ""), scheme_b + (f"@{level_b}" if level_b else ""))


def set_scheme_of_record(graph, scheme):
    """Name a stored ML-reconciliation scheme as the R3 scheme of record of this graph (author decision 2026-11-29: the reconciled
    ML gene tree is the primary scheme). Several schemes can be of record (one per family tree). Imported label schemes are
    refused. Views with family_level 'R3' or 'R3@<level>' then read these schemes; every table still carries the scheme name."""
    meta = graph.meta.get("hog_schemes", {}).get(scheme)
    if not meta or meta.get("kind_of_scheme") != "ML-tree reconciliation (computed here)":
        raise ValueError(f"{scheme} is not a stored ML-reconciliation scheme: only the scheme kind of record ({graph.settings.get('r3_scheme_of_record', {}).get('value')}) can be set")
    cur = graph.meta.setdefault("r3_schemes_of_record", [])
    same_tree = [s for s in cur if graph.meta["hog_schemes"].get(s, {}).get("tree_id") == meta["tree_id"]]
    if same_tree and same_tree != [scheme]:
        raise ValueError(f"tree {meta['tree_id']} already has a scheme of record ({same_tree[0]}): remove it first (two readings of one tree are never both of record)")
    if scheme not in cur:
        cur.append(scheme); cur.sort()
    return cur


def drop_scheme(graph, scheme):
    if scheme in graph.meta.get("r3_schemes_of_record", []):
        graph.meta["r3_schemes_of_record"].remove(scheme)
    graph.remove_nodes([n for n in graph.nodes_of("hog") if graph.nodes[n]["scheme"] == scheme] + [n for n in graph.nodes_of("dup_node") if graph.nodes[n].get("scheme") == scheme])
    graph.meta.get("hog_schemes", {}).pop(scheme, None)


def assign_hogs(graph, tree_id, species_tree, levels, root, rule="species_overlap", min_support=FROM_SETTINGS, support_index=0, split_node=None,
                hap_species=None, drop_leaves=(), scope=None, prefix="MLREC", which_root=None, prune=True):
    """Reconcile the imported tree `tree_id` and store the groups as ONE named scheme of the graph.
    levels: species-tree nodes, deepest first (e.g. ["N2", "N12"]); root: see roots(); which_root: index among tied roots (min_dup);
    split_node + hap_species ({hap: species}): gives each duplication node its position relative to that split;
    scope: copies whose state is reported (default: all non-excluded copies with a leaf, plus nothing else).
    Returns dict(scheme, root_key, n_roots, table (one row per copy in scope), nodes (calls), groups)."""
    min_support = resolve_min_support(graph, min_support, f"assign_hogs({tree_id})")
    st = species_tree if isinstance(species_tree, SpeciesTree) else SpeciesTree(species_tree)
    for a, b in zip(levels, levels[1:]):
        if not st.at_or_above(a, b) or a == b:
            raise ValueError("levels must run from a deeper species-tree node to a shallower one inside it")
    gt = gene_tree_from_graph(graph, tree_id, drop_leaves); N = graph.nodes; T = N[f"TR|{tree_id}"]; removed = collapsed = []
    if prune:
        st, removed, collapsed = prune_species_tree(st, set(gt.leaf.values()))
        if [x for x in levels if x not in st.mask]:
            raise ValueError(f"level(s) {[x for x in levels if x not in st.mask]} do not exist in the species tree pruned to the taxa of the gene tree (removed: {removed})")
    all_roots = roots(gt, st, root, rule)
    if len(all_roots) > 1 and which_root is None:
        raise RootError(f"{len(all_roots)} tied roots under '{root}': name one with which_root (no root is chosen silently): " + ", ".join(k for k, _ in all_roots[:8]))
    root_key, r = all_roots[which_root or 0]
    R = Rooted(gt, st, r, rule, min_support, support_index)
    scheme = scheme_name(tree_id, T["md5"], root_key, rule, min_support, support_index, prefix) + (f"|drop{len(gt.dropped)}" if gt.dropped else "")
    drop_scheme(graph, scheme)
    copy_of = {}; excl_leaf = {}             # a leaf on a copy in an excluded assembly interval gets NO group assignment and is not counted
    for e in graph.edges_of("leaf_is_copy"):
        if N[e["src"]]["tree_id"] == tree_id:
            (copy_of if e["eligible"] and not N[e["dst"]]["excluded"] else excl_leaf)[N[e["src"]]["index"]] = e["dst"]
    dig = catalogue_digest(graph); per_copy = {}; groups = []
    common = dict(scheme=scheme, tree_id=tree_id, tree_md5=T["md5"], root=root_key, rule=rule, min_support=min_support, support_index=support_index,
                  species_tree_md5=st.md5, method=METHOD, status="PROVISIONAL", catalogue_digest=dig)
    prev = {}
    for X in levels:
        cur = {}
        for g in R.hogs(X):
            hid = f"{X}.{g['anchor']}"; node = f"HG|{scheme}|{hid}"; cps = sorted({copy_of[i] for i in g["leaves"] if i in copy_of})
            graph.add_node(node, "hog", hog_id=hid, kind=g["kind"], level=X, ancestral_node=X, anchor=g["anchor"], lca_species_tree_node=g["M"], flags=g["flags"],
                           n_leaves=len(g["leaves"]), n_copies=len(cps), n_leaves_on_excluded_copies=sum(1 for i in g["leaves"] if i in excl_leaf), **common)
            if f"TN|{tree_id}|n{g['tree_index']}" in N:
                graph.add_edge("hog_at_tree_node", node, f"TN|{tree_id}|n{g['tree_index']}", evkey=tree_id, away_from=g["anchor"], evidence_source=scheme, method_version=METHOD)
            for i in g["leaves"]:
                cur[i] = node
                if i in prev:
                    graph.add_edge("hog_nested_in", node, prev[i], evidence_source=scheme, method_version=METHOD)
                if i in copy_of:
                    per_copy.setdefault(copy_of[i], {}).setdefault(X, set()).add(node)
            groups.append(dict(scheme=scheme, level=X, group=hid, kind=g["kind"], flags=g["flags"], n_leaves=len(g["leaves"]), n_copies=len(cps), copies=cps))
        prev = cur
    for c, by in sorted(per_copy.items()):
        X = [x for x in levels if x in by][-1]; hs = sorted(by[X])
        for h in hs:
            graph.add_edge("in_hog", c, h, evkey=scheme, scheme=scheme, assignment="primary" if len(hs) == 1 else "ambiguous", evidence_source=scheme, method_version=METHOD,
                           uncertainty="" if len(hs) == 1 else "several leaves of this copy fall in different groups")
    # duplication nodes of this reading
    for row in R.node_table():
        if row["call"] != "duplication":
            continue
        pos = "not_applicable"
        if split_node and row["species_tree_node"]:
            M = row["species_tree_node"]
            if st.at_or_above(M, split_node):
                pos = "before_split"
            else:
                side = [h for h, sp in (hap_species or {}).items() if st.mask[M] & st.bit.get(sp, 0)]
                pos = f"within_{side[0]}_lineage" if len(side) == 1 and st.within(M, split_node) else "not_applicable"
        d = f"DN|{scheme}|{row['node']}"
        graph.add_node(d, "dup_node", tree_id=scheme, node_id=row["node"], position=pos, position_as_given=row["species_tree_node"], support=";".join(f"{x:g}" for x in row["support"]),
                       basis="reconciliation", source_lane="gfcgraph", source_file=T["source_file"], method_label=f"{METHOD}: {rule}, root {root_key}", src_attrs={}, scheme=scheme,
                       status="PROVISIONAL", catalogue_digest=dig)
        if row["tree_index"] is not None and f"TN|{tree_id}|n{row['tree_index']}" in N:
            graph.add_edge("dup_node_at_tree_node", d, f"TN|{tree_id}|n{row['tree_index']}", evkey=tree_id, away_from=row["node"], evidence_source=scheme)
        for i in R.leaves(row["node"]):
            if i in copy_of:
                graph.add_edge("copy_under_dup_node", copy_of[i], d, evkey=scheme, evidence_source=scheme, method_version=METHOD)
    in_tree = set(copy_of.values()) | set(excl_leaf.values()); table = []
    scope = sorted(scope) if scope is not None else sorted(in_tree)
    for c in scope:
        by = per_copy.get(c, {})
        state = "excluded_interval" if N[c]["excluded"] else "assigned" if by else ("in_tree_out_of_scope" if c in in_tree else "not_in_tree")
        table.append(dict(scheme=scheme, copy_id=c, hap=N[c]["hap"], state=state, **{f"group_{X}": ";".join(sorted(N[h]["hog_id"] for h in by.get(X, []))) for X in levels}))
    graph.meta.setdefault("hog_schemes", {})[scheme] = dict(common, levels=list(levels), split_node=split_node or "", n_roots_of_this_rule=len(all_roots),
                                                           species_tree_pruned=bool(prune), species_removed_by_pruning=removed, species_tree_nodes_collapsed=collapsed,
                                                           copies_on_excluded_intervals_not_assigned=sorted(set(excl_leaf.values())),
                                                           dropped_leaves=list(gt.dropped), unknown_species=R.unknown_species, kind_of_scheme="ML-tree reconciliation (computed here)",
                                                           counts={k: sum(1 for n in R.node_table() if n["call"] == k) for k in ("duplication", "speciation", "unresolved")})
    return dict(scheme=scheme, root_key=root_key, n_roots=len(all_roots), table=table, nodes=R.node_table(), groups=groups, rooted=R)


def root_sensitivity(graph, tree_id, species_tree, level, root_specs, rule="species_overlap", min_support=FROM_SETTINGS, support_index=0, drop_leaves=(), max_tied=None, prune=True):
    """The SAME extraction under every root named in root_specs (each tied min_dup root is its own setting). Nothing is stored and
    no root is chosen. Returns (settings rows, pair table, stable groups); a root that cannot be applied is a row with its reason."""
    min_support = resolve_min_support(graph, min_support, f"root_sensitivity({tree_id})")
    st = species_tree if isinstance(species_tree, SpeciesTree) else SpeciesTree(species_tree)
    gt = gene_tree_from_graph(graph, tree_id, drop_leaves); N = graph.nodes; copy_of = {}
    if prune:
        st = prune_species_tree(st, set(gt.leaf.values()))[0]
    for e in graph.edges_of("leaf_is_copy"):
        if N[e["src"]]["tree_id"] == tree_id and e["eligible"] and not N[e["dst"]]["excluded"]:
            copy_of[N[e["src"]]["index"]] = e["dst"]
    parts, rows = {}, []
    for spec in root_specs:
        try:
            rs = roots(gt, st, spec, rule)
        except RootError as err:
            rows.append(dict(root=json.dumps(spec) if isinstance(spec, dict) else spec, applied=False, reason=str(err), groups="", duplications="", unresolved="")); continue
        for key, r in (rs if max_tied is None else rs[:max_tied]):
            R = Rooted(gt, st, r, rule, min_support, support_index); parts[key] = partition_of(R, level, lambda i: copy_of.get(i))
            calls = [n["call"] for n in R.node_table()]
            rows.append(dict(root=key, applied=True, reason="" if max_tied is None or len(rs) <= max_tied else f"{len(rs)} tied roots, first {max_tied} run",
                             groups=len(set(parts[key].values())), duplications=calls.count("duplication"), unresolved=calls.count("unresolved")))
    table, stable = sensitivity(parts) if parts else ([], [])
    return rows, table, stable

"""reconcile: gene-tree / species-tree reconciliation for the ported duplication-age command (WL142 MS25).

Moved into the package from the lane code of L08 (gfcgraph.reconcile 0.1: SpeciesTree, GeneTree, roots, Rooted,
prune_species_tree, the level check) so that `family dup-ages` imports nothing from lanes/. The method is unchanged:
 rooting      explicit; kinds: given | midpoint | min_dup (fewest duplications; ALL tied roots, ordered by LCA-mapping losses) |
              min_dup_min_loss (the fewest-duplication roots with the fewest losses, ties kept) | {'outgroup': [species]} | {'edge': [u, v]}
 node call    species_overlap: duplication when two child subtrees share a species; every node mapped to M = the lowest species-tree
              node holding all species below it
 support      a duplication whose branch support fails the threshold (one minimum per support value, all must pass) is 'unresolved',
              except on a terminal branch (root placed on a leaf branch)
Standard library only. Node indices follow the file (top first, last child first), so tied roots come in the order of the lane code."""
import hashlib
import re

RULES = ("species_overlap", "lca")
NOT_ASSESSABLE = "NOT_ASSESSABLE"


class RootError(ValueError):
    pass


class _N:
    __slots__ = ("label", "length", "children", "parent", "idx")

    def __init__(self):
        self.label, self.length, self.children, self.parent, self.idx = "", None, [], None, -1


def parse_newick(text):
    """-> list of nodes in index order (top first, last child first). Labels as given (quotes removed)."""
    s = text.strip().split(";")[0]
    tokens = re.findall(r"\(|\)|,|:[^,();]*|'[^']*'|[^,():;]+", s)
    if not tokens or tokens.count("(") != tokens.count(")"):
        raise ValueError("not a Newick tree: unbalanced brackets")
    top = _N()
    cur = top
    for t in tokens:
        if t == "(":
            n = _N()
            n.parent = cur
            cur.children.append(n)
            cur = n
        elif t == ",":
            n = _N()
            n.parent = cur.parent
            cur.parent.children.append(n)
            cur = n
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
        n = st.pop()
        n.idx = len(out)
        out.append(n)
        st.extend(n.children)
    return out


def support_of(label):
    m = re.match(r"^([0-9.eE+-]+)(?:/([0-9.eE+-]+))?$", label or "")
    try:
        return [float(x) for x in m.groups() if x is not None] if m else []
    except ValueError:
        return []


class SpeciesTree:
    def __init__(self, newick):
        ns = parse_newick(newick)
        self.text = newick.strip()
        self.leaves = sorted(n.label for n in ns if not n.children)
        if len(set(self.leaves)) != len(self.leaves):
            raise ValueError("species tree: duplicated species")
        self.bit = {s: 1 << i for i, s in enumerate(self.leaves)}
        self.mask, self.parent, self.depth = {}, {}, {}
        for n in reversed(ns):
            if n.children and (not n.label or support_of(n.label)):
                raise ValueError("species tree: every internal node needs a name (e.g. N0, N12)")
            if n.label in self.mask:
                raise ValueError("species tree: node name %s used twice" % n.label)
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
        return self.mask[x] & self.mask[a] == self.mask[x]

    def taxa(self, node):
        return sorted(s for s in self.leaves if self.bit[s] & self.mask[node])

    def children(self, node):
        return sorted(k for k, p in self.parent.items() if p == node)


class GeneTree:
    """unrooted view of a parsed tree; a rooted reading names a node by its directed branch 'e<parent>-<node>' (or 'root')"""

    def __init__(self, nodes, species_of):
        self.nbr = {n.idx: [] for n in nodes}
        self.leaf, self.sup, self.len, self.label = {}, {}, {}, {n.idx: n.label for n in nodes}
        for n in nodes:
            if n.parent is not None:
                self.nbr[n.idx].append(n.parent.idx)
                self.nbr[n.parent.idx].append(n.idx)
                k = frozenset((n.idx, n.parent.idx))
                self.sup[k] = support_of(n.label) if n.children else None
                self.len[k] = n.length or 0.0
            if not n.children:
                self.leaf[n.idx] = species_of(n.label)
        self.top = nodes[0].idx
        self.rooted_file = len(nodes[0].children) == 2
        self.edges = sorted((u, v) for u in self.nbr for v in self.nbr[u] if u < v)

    def leaves_beyond(self, u, v):
        out, st = [], [(u, v)]
        while st:
            a, b = st.pop()
            if b in self.leaf:
                out.append(b)
            else:
                st.extend((b, w) for w in self.nbr[b] if w != a)
        return out


def gene_tree_from_newick(text, species_of=None):
    return GeneTree(parse_newick(text), species_of or (lambda lab: lab.split("|")[0]))


def prune_species_tree(st, keep):
    """species tree pruned to the taxa present; internal nodes left with one child removed, names kept. -> (tree, removed, collapsed)"""
    keep = set(keep) & set(st.leaves)
    if keep == set(st.leaves) or len(keep) < 2:
        return st, [], []
    ns = parse_newick(st.text)
    gone = []

    def build(n):
        if not n.children:
            return n.label if n.label in keep else None
        kids = [x for x in (build(c) for c in n.children) if x]
        if not kids:
            return None
        if len(kids) == 1:
            gone.append(n.label)
            return kids[0]
        return "(" + ",".join(kids) + ")" + n.label
    return SpeciesTree(build(ns[0]) + ";"), sorted(set(st.leaves) - keep), gone


def level_state(full, level, taxa):
    """Is the split `level` of the full species tree sampled in a gene tree with these taxa? present when at least two child lineages of
    `level` keep a taxon (else the node collapsed into a shallower split, which is not used). -> (state, reason)"""
    if level not in full.mask:
        raise ValueError("%s is not a node of the species tree" % level)
    kids = full.children(level) or [level]
    side = {k: [s for s in full.taxa(k) if s in taxa] for k in kids}
    empty = [k for k in kids if not side[k]]
    if not any(side.values()):
        return NOT_ASSESSABLE, "no taxon below %s in this tree" % level
    if len(kids) > 1 and len(kids) - len(empty) < 2:
        return NOT_ASSESSABLE, "only one descendant lineage of %s is sampled (lineages without a taxon: %s)" % (level, ", ".join(empty))
    return "present", ""


def _sup_ok(sup, min_support, support_index=0):
    if min_support is None:
        return True
    if not sup:
        return False
    if isinstance(min_support, (list, tuple)):
        return len(sup) >= len(min_support) and all(m is None or s >= m for s, m in zip(sup, min_support))
    return len(sup) > support_index and sup[support_index] >= min_support


def roots(gt, st, root, rule="species_overlap"):
    if root == "given":
        if not gt.rooted_file:
            raise RootError("the tree file is not rooted: give a root")
        return [("given", ("node", gt.top))]
    if isinstance(root, dict) and "edge" in root:
        u, v = sorted(root["edge"])
        if (u, v) not in gt.edges:
            raise RootError("no branch %s-%s in the tree" % (u, v))
        return [("edge:e%d-%d" % (u, v), ("edge", u, v))]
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
            dist, prev, st_ = {start: 0.0}, {}, [start]
            while st_:
                x = st_.pop()
                for y in gt.nbr[x]:
                    if y not in dist:
                        dist[y] = dist[x] + gt.len.get(frozenset((x, y)), 0.0)
                        prev[y] = x
                        st_.append(y)
            end = max(sorted(gt.leaf), key=lambda i: dist[i])
            return end, dist, prev
        a, _, _ = far(min(gt.leaf))
        b, dist, prev = far(a)
        half = dist[b] / 2.0
        x = b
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
        best = min(s[0] for s in scored)
        tied = sorted(s for s in scored if s[0] == best)
        if root == "min_dup_min_loss":
            lo = min(s[1] for s in tied)
            tied = [s for s in tied if s[1] == lo]
            return [("min_dup_min_loss#%dof%d:e%d-%d" % (k + 1, len(tied), u, v), ("edge", u, v)) for k, (_, _, u, v) in enumerate(tied)]
        return [("min_dup#%dof%d:e%d-%d" % (k + 1, len(tied), u, v), ("edge", u, v)) for k, (_, _, u, v) in enumerate(tied)]
    raise RootError("unknown root specification %r" % (root,))


class Rooted:
    """one rooted reading: every internal node called speciation / duplication / unresolved and mapped to M"""

    def __init__(self, gt, st, root, rule="species_overlap", min_support=None, support_index=0):
        if rule not in RULES:
            raise ValueError("rule must be one of %s" % (RULES,))
        self.gt, self.st = gt, st
        self.kids, self.mask, self.M, self.call, self.sup, self.par = {}, {}, {}, {}, {}, {}
        if root[0] == "node":
            top = [(root[1], w) for w in gt.nbr[root[1]]]
            self.sup["root"] = None
            self.terminal = {"root"}
        else:
            _, u, v = root
            top = [(u, v), (v, u)]
            self.sup["root"] = gt.sup.get(frozenset((u, v)))
            self.terminal = {"root"} if (u in gt.leaf or v in gt.leaf) else set()
        self.kids["root"] = ["e%d-%d" % (a, b) for a, b in top]
        order, st_ = [], list(top)
        for a, b in top:
            self.par["e%d-%d" % (a, b)] = "root"
        self.end = {"root": None}
        while st_:
            a, b = st_.pop()
            k = "e%d-%d" % (a, b)
            order.append(k)
            self.end[k] = b
            if a in gt.leaf:
                self.terminal.add(k)
            self.sup[k] = gt.sup.get(frozenset((a, b)))
            ch = [] if b in gt.leaf else [(b, w) for w in gt.nbr[b] if w != a]
            self.kids[k] = ["e%d-%d" % (x, y) for x, y in ch]
            for x, y in ch:
                self.par["e%d-%d" % (x, y)] = k
            st_.extend(ch)
        self.order = ["root"] + order
        for k in reversed(self.order):
            if not self.kids[k]:
                self.mask[k] = st.bit.get(gt.leaf[self.end[k]], 0)
            else:
                self.mask[k] = 0
                for c in self.kids[k]:
                    self.mask[k] |= self.mask[c]
            self.M[k] = st.lca(self.mask[k]) if self.mask[k] else None
        self.n_dup_calls = 0
        self.losses = 0
        for k in self.order:
            ch = self.kids[k]
            if not ch:
                self.call[k] = "leaf"
                continue
            ms = [self.mask[c] for c in ch]
            if rule == "species_overlap":
                dup = any(ms[i] & ms[j] for i in range(len(ms)) for j in range(i + 1, len(ms)))
            else:
                dup = any(self.kids[c] and self.M[c] == self.M[k] for c in ch) or any(ms[i] & ms[j] for i in range(len(ms)) for j in range(i + 1, len(ms)))
            self.n_dup_calls += dup
            self.call[k] = "speciation" if not dup else ("duplication" if _sup_ok(self.sup[k], min_support, support_index) or k in self.terminal else "unresolved")
        for k in self.order[1:]:
            p = self.par[k]
            if self.M[k] and self.M[p]:
                dd = st.depth[self.M[k]] - st.depth[self.M[p]]
                self.losses += max(0, dd - (0 if self.call[p] != "speciation" else 1))

    def leaves(self, k):
        out, st_ = [], [k]
        while st_:
            x = st_.pop()
            if not self.kids[x]:
                out.append(self.end[x])
            else:
                st_.extend(self.kids[x])
        return sorted(out)

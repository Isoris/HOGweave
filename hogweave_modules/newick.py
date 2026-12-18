"""newick: a small Newick reader for the ported tree commands (lane WL142, item MS25; method of the WL52 / L28 lane helpers, moved here).

Leaf labels, branch lengths and internal labels ('0.954' FastTree SH-like; '97.9/100' IQ-TREE SH-aLRT / UFBoot) are kept.
Rerooting on an edge, most recent common ancestor, leaf sets. Standard library only."""


class Node:
    __slots__ = ("name", "length", "children", "parent")

    def __init__(self, name="", parent=None):
        self.name, self.length, self.children, self.parent = name, 0.0, [], parent

    def leaves(self):
        out, st = [], [self]
        while st:
            n = st.pop()
            if n.children:
                st.extend(reversed(n.children))
            else:
                out.append(n)
        return out

    def nodes(self):
        out, st = [], [self]
        while st:
            n = st.pop()
            out.append(n)
            st.extend(n.children)
        return out

    def is_leaf(self):
        return not self.children


class NewickError(ValueError):
    pass


def parse(text):
    s = text.strip()
    if not s.endswith(";"):
        s += ";"
    s = s[:-1]
    root = Node()
    cur, i, n, depth = root, 0, len(s), 0
    while i < n:
        c = s[i]
        if c == "(":
            ch = Node(parent=cur)
            cur.children.append(ch)
            cur, i, depth = ch, i + 1, depth + 1
        elif c == ",":
            if cur.parent is None:
                raise NewickError("comma outside a clade at %d" % i)
            ch = Node(parent=cur.parent)
            cur.parent.children.append(ch)
            cur, i = ch, i + 1
        elif c == ")":
            cur, i, depth = cur.parent, i + 1, depth - 1
            if cur is None:
                raise NewickError("unbalanced ')' at %d" % i)
        elif c == "'":
            j = s.index("'", i + 1)
            cur.name, i = s[i + 1:j], j + 1
        elif c == ":":
            k = i + 1
            while k < n and s[k] not in ",()":
                k += 1
            try:
                cur.length = float(s[i + 1:k])
            except ValueError:
                pass
            i = k
        else:
            j = i
            while j < n and s[j] not in ",():":
                j += 1
            cur.name, i = s[i:j].strip(), j
    if depth != 0:
        raise NewickError("unbalanced parentheses")
    return root


def mrca(nodes):
    paths = []
    for x in nodes:
        p = []
        while x is not None:
            p.append(x)
            x = x.parent
        paths.append(p[::-1])
    m = None
    for lvl in zip(*paths):
        if all(y is lvl[0] for y in lvl):
            m = lvl[0]
        else:
            break
    return m


def support(node):
    """-> tuple of floats from the internal label, or None"""
    if not node.name:
        return None
    try:
        return tuple(float(x) for x in node.name.split("/"))
    except ValueError:
        return None


def reroot_above(child):
    """root the tree on the edge above `child` (the lane rule: re-hang at the parent of `child`; the support label of an edge moves with
    the edge). -> the new root (the old parent of `child`). The tree object is changed in place."""
    path, x = [], child.parent
    if x is None:
        return child
    while x is not None:
        path.append(x)
        x = x.parent
    for i in range(len(path) - 1, 0, -1):
        parent, ch = path[i], path[i - 1]
        parent.children.remove(ch)
        ch.children.append(parent)
        parent.parent = ch
        parent.length = ch.length
        parent.name = ch.name
    path[0].parent = None
    return path[0]                       # a former root left with one child stays as a degree-2 node (lane behaviour, kept for parity)

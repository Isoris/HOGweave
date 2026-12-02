"""Minimal rooted-tree helpers for L78 (no external tree library).
Newick parsing (labels, lengths, [comments] stripped), pruning, ages, MPL ultrametrisation, writing."""
import re


class Node:
    def __init__(self, name=None, length=0.0):
        self.name = name
        self.length = length
        self.children = []
        self.parent = None

    def is_tip(self):
        return not self.children

    def tips(self):
        if self.is_tip():
            return [self]
        out = []
        for c in self.children:
            out.extend(c.tips())
        return out

    def nodes(self):
        out = [self]
        for c in self.children:
            out.extend(c.nodes())
        return out


def parse(s):
    s = re.sub(r"\[[^\]]*\]", "", s.strip())
    s = s.rstrip(";")
    pos = 0

    def node():
        nonlocal pos
        n = Node()
        if s[pos] == "(":
            pos += 1
            while True:
                c = node()
                c.parent = n
                n.children.append(c)
                if s[pos] == ",":
                    pos += 1
                    continue
                if s[pos] == ")":
                    pos += 1
                    break
        m = re.match(r"[^:,();]*", s[pos:])
        lab = m.group(0)
        pos += len(lab)
        n.name = lab if lab else None
        if pos < len(s) and s[pos] == ":":
            pos += 1
            m = re.match(r"[-+0-9.eE]+", s[pos:])
            n.length = float(m.group(0))
            pos += len(m.group(0))
        return n

    root = node()
    root.length = 0.0
    return root


def depth_to_tips(n):
    """mean path length from node to its tips (MPL)"""
    tips = n.tips()
    tot = 0.0
    for t in tips:
        d = 0.0
        x = t
        while x is not n:
            d += x.length
            x = x.parent
        tot += d
    return tot / len(tips)


def heights(root):
    """height of each node above the deepest tip assuming ultrametric: use distance root->node and max root->tip"""
    dist = {}

    def rec(n, d):
        dist[id(n)] = d
        for c in n.children:
            rec(c, d + c.length)
    rec(root, 0.0)
    H = max(dist[id(t)] for t in root.tips())
    return {id(n): H - dist[id(n)] for n in root.nodes()}, dist, H


def prune(root, drop):
    """remove tips with names in drop; suppress unary nodes (sum lengths)."""
    drop = set(drop)
    for t in root.tips():
        if t.name in drop:
            p = t.parent
            p.children.remove(t)
    changed = True
    while changed:
        changed = False
        for n in root.nodes():
            if not n.is_tip() or n is root:
                continue
        for n in root.nodes():
            if n is not root and not n.children and n.name is None:
                n.parent.children.remove(n)
                changed = True
                break
            if len(n.children) == 1:
                c = n.children[0]
                if n is root:
                    c.parent = None
                    c.length = 0.0
                    root = c
                else:
                    c.length += n.length
                    p = n.parent
                    i = p.children.index(n)
                    p.children[i] = c
                    c.parent = p
                changed = True
                break
    return root


def from_ages(root, age):
    """set branch lengths from a dict id(node)->age"""
    for n in root.nodes():
        if n.parent is not None:
            n.length = age[id(n.parent)] - age[id(n)]


def write(n, digits=4, internal_names=False):
    def rec(x):
        if x.is_tip():
            s = x.name
        else:
            s = "(" + ",".join(rec(c) for c in x.children) + ")"
            if internal_names and x.name:
                s += x.name
        if x.parent is not None:
            s += ":" + format(round(x.length, digits), "." + str(digits) + "f")
        return s
    return rec(n) + ";"


def mpl_ages(root, root_age):
    """Britton et al. 2002 mean-path-length dating: age(n) = age(parent) * mpl(n) / (len(n) + mpl(n))."""
    age = {id(root): root_age}

    def rec(n):
        for c in n.children:
            if c.is_tip():
                age[id(c)] = 0.0
            else:
                m = depth_to_tips(c)
                age[id(c)] = age[id(n)] * m / (c.length + m) if (c.length + m) > 0 else age[id(n)]
            rec(c)
    rec(root)
    return age


def clock_ages(root, root_age):
    """strict-clock style: age(n) proportional to MPL from node (Grafen-free); age = mpl(n)/mpl(root)*root_age, forced below parent."""
    mr = depth_to_tips(root)
    age = {}
    for n in root.nodes():
        age[id(n)] = 0.0 if n.is_tip() else depth_to_tips(n) / mr * root_age

    def rec(n):
        for c in n.children:
            if age[id(c)] >= age[id(n)]:
                age[id(c)] = age[id(n)] - 0.01
            rec(c)
    rec(root)
    return age


def mrca(root, names):
    names = set(names)
    best = root
    for n in root.nodes():
        tn = {t.name for t in n.tips()}
        if names <= tn and len(tn) < len({t.name for t in best.tips()}):
            best = n
    return best

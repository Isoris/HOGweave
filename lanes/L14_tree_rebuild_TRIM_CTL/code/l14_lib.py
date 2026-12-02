"""Small shared helpers for L14 (2026-11-29): Newick parser (labels with '|', internal labels 'SH/UF' or 'UF'), unrooted splits, md5, FASTA io.
Standard library only."""
import hashlib, re


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_fasta(p):
    d = {}; n = None
    for l in open(p, encoding="utf-8"):
        l = l.rstrip("\r\n")
        if l.startswith(">"):
            n = l[1:].split()[0]; d[n] = []
        elif n is not None:
            d[n].append(l.strip())
    return {k: "".join(v) for k, v in d.items()}


def write_fasta(p, d):
    with open(p, "w", encoding="utf-8", newline="\n") as f:
        for k, v in d.items():
            f.write(f">{k}\n{v}\n")


class Node:
    __slots__ = ("children", "name", "label", "length", "parent")

    def __init__(self):
        self.children = []; self.name = None; self.label = None; self.length = None; self.parent = None


def parse_newick(s):
    """Return root Node. Leaf names may contain any char except ( ) , : ; and quotes are stripped."""
    import sys
    sys.setrecursionlimit(100000)
    s = s.strip()
    if s.endswith(";"):
        s = s[:-1]
    n = len(s); pos = [0]

    def read_token():
        i = pos[0]
        if i < n and s[i] == "'":
            k = s.index("'", i + 1); pos[0] = k + 1; return s[i + 1:k]
        j = i
        while j < n and s[j] not in "(),:;":
            j += 1
        pos[0] = j; return s[i:j].strip()

    def read_length(nd):
        if pos[0] < n and s[pos[0]] == ":":
            j = pos[0] + 1
            while j < n and s[j] not in "(),;":
                j += 1
            nd.length = float(s[pos[0] + 1:j]); pos[0] = j

    def sub():
        nd = Node()
        if s[pos[0]] == "(":
            pos[0] += 1
            while True:
                c = sub(); c.parent = nd; nd.children.append(c)
                ch = s[pos[0]]; pos[0] += 1
                if ch == ",":
                    continue
                if ch == ")":
                    break
                raise ValueError(f"unexpected {ch!r} at {pos[0]}")
            tok = read_token()
            nd.label = tok or None
        else:
            nd.name = read_token()
        read_length(nd)
        return nd

    root = sub()
    if pos[0] != n:
        raise ValueError(f"trailing text at {pos[0]} of {n}")
    return root


def leaves(node):
    out = []; st = [node]
    while st:
        x = st.pop()
        if x.children:
            st.extend(x.children)
        else:
            out.append(x.name)
    return out


def internal_nodes(node):
    out = []; st = [node]
    while st:
        x = st.pop()
        if x.children:
            out.append(x); st.extend(x.children)
    return out


def splits(root):
    """Unrooted non-trivial bipartitions: {frozenset(side without ref leaf): label}. ref = lexicographically first leaf."""
    allL = leaves(root); A = frozenset(allL); ref = min(allL); N = len(A); out = {}
    memo = {}
    # post-order leaf sets
    order = []; st = [root]
    while st:
        x = st.pop(); order.append(x); st.extend(x.children)
    for x in reversed(order):
        if x.children:
            ls = set()
            for c in x.children:
                ls |= memo[id(c)]
            memo[id(x)] = ls
        else:
            memo[id(x)] = {x.name}
    for x in order:
        if x is root or not x.children:
            continue
        side = frozenset(memo[id(x)])
        if len(side) < 2 or len(side) > N - 2:
            continue
        key = side if ref not in side else A - side
        if key not in out:
            out[key] = x.label
    return out, A


def parse_support(label):
    """'95.8/100' -> (95.8, 100.0); '100' -> (None, 100.0); None -> (None, None)."""
    if not label:
        return None, None
    m = re.match(r"^([0-9.]+)/([0-9.]+)$", label)
    if m:
        return float(m.group(1)), float(m.group(2))
    try:
        return None, float(label)
    except ValueError:
        return None, None

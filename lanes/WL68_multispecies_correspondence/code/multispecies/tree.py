"""Species tree with labelled internal nodes (OrthoFinder species_tree_label.newick). Node ids are always taken from the MRCA
of named species in the tree that is read, never from a label written elsewhere."""


class Node:
    __slots__ = ("name", "children", "parent")

    def __init__(self):
        self.name, self.children, self.parent = "", [], None


def parse_newick(text):
    text = text.strip()
    if not text.endswith(";"):
        raise ValueError("newick text does not end with ';'")
    root = cur = Node()
    i, n = 0, len(text)
    while i < n:
        c = text[i]
        if c == "(":
            ch = Node(); ch.parent = cur; cur.children.append(ch); cur = ch; i += 1
        elif c == ",":
            ch = Node(); ch.parent = cur.parent; cur.parent.children.append(ch); cur = ch; i += 1
        elif c == ")":
            cur = cur.parent; i += 1
        elif c == ";":
            break
        else:
            j = i
            while j < n and text[j] not in "(),;":
                j += 1
            cur.name = text[i:j].split(":")[0].strip()
            i = j
    return root


class SpeciesTree:
    def __init__(self, text):
        self.root = parse_newick(text)
        self.leaves, self.nodes = {}, {}
        self._walk(self.root)
        self.species = {name: frozenset(self._leafset(nd)) for name, nd in self.nodes.items()}

    @classmethod
    def from_file(cls, path):
        with open(path, encoding="utf-8") as fh:
            return cls(fh.read())

    def _walk(self, nd):
        if nd.children:
            if not nd.name:
                raise ValueError("an internal node has no label: the labelled species tree is needed")
            if nd.name in self.nodes:
                raise ValueError("node label twice: " + nd.name)
            self.nodes[nd.name] = nd
            for c in nd.children:
                self._walk(c)
        else:
            if nd.name in self.leaves:
                raise ValueError("species twice: " + nd.name)
            self.leaves[nd.name] = nd

    def _leafset(self, nd):
        if not nd.children:
            return [nd.name]
        out = []
        for c in nd.children:
            out += self._leafset(c)
        return out

    def path(self, species):
        """node labels from the root down to the parent of the species"""
        out, nd = [], self.leaves[species].parent
        while nd is not None:
            out.append(nd.name); nd = nd.parent
        return out[::-1]

    def mrca(self, species_list):
        paths = [self.path(s) for s in species_list]
        last = None
        for names in zip(*paths):
            if len(set(names)) != 1:
                break
            last = names[0]
        return last

    def depth_order(self):
        """node labels, root first (breadth first)"""
        out, q = [], [self.root]
        while q:
            nd = q.pop(0)
            if nd.children:
                out.append(nd.name); q += nd.children
        return out

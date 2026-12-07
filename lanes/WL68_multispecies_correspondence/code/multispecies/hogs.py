"""OrthoFinder N-level HOG tables (one file per species-tree node: N0, N1, ...).

Each file: HOG, OG, Gene Tree Parent Clade, then one column per species (genes separated by ', ').
A gene is in at most one HOG of a node; a gene in no HOG of a node is 'not found' at that node (never 'absent')."""
import os
import sys
from array import array


class Members:
    """members of the HOGs of one node as one flat integer array (small in memory); m[h] -> the gene integers of HOG h"""

    def __init__(self):
        self.flat, self.off = array("i"), array("i", [0])

    def add(self, mem):
        self.flat.extend(mem)
        self.off.append(len(self.flat))

    def __len__(self):
        return len(self.off) - 1

    def __getitem__(self, h):
        return self.flat[self.off[h]:self.off[h + 1]]

    def __iter__(self):
        for h in range(len(self)):
            yield self[h]


class HogSet:
    """gene -> HOG at every node, held as integer arrays (one per node) to stay small in memory"""

    def __init__(self, tree):
        self.tree = tree
        self.gene_index = {}            # gene id (as in the HOG files) -> integer
        self.genes = []                 # integer -> gene id
        self.gene_species = []          # integer -> species
        self.node_hog = {}              # node -> array('i'): gene integer -> hog integer or -1
        self.hog_ids = {}               # node -> [hog id]
        self.hog_og = {}                # node -> [orthogroup id]
        self.hog_members = {}           # node -> Members
        self._sc = {}                   # cache of species_counts
        self.files = {}
        self.problems = []              # (node, hog, gene, what)

    def _gi(self, gene, species):
        i = self.gene_index.get(gene)
        if i is None:
            i = len(self.genes)
            self.gene_index[gene] = i
            self.genes.append(gene)
            self.gene_species.append(species)
        return i

    def read_node(self, node, path):
        if node not in self.tree.nodes:
            raise ValueError("%s is not a node of the species tree" % node)
        allowed = self.tree.species[node]
        ids, ogs, members, pairs = [], [], Members(), array("i")
        with open(path, encoding="utf-8") as fh:
            head = fh.readline().rstrip("\r\n").split("\t")
            if head[:3] != ["HOG", "OG", "Gene Tree Parent Clade"]:
                raise ValueError("%s: not an OrthoFinder N-level HOG table (header %r)" % (path, head[:3]))
            species = head[3:]
            unknown = [s for s in species if s not in self.tree.leaves]
            if unknown:
                raise ValueError("%s: species columns not in the species tree: %s" % (path, unknown))
            for line in fh:
                f = line.rstrip("\r\n").split("\t")
                if len(f) < 3 or not f[0]:
                    continue
                h = len(ids)
                ids.append(f[0]); ogs.append(sys.intern(f[1]))
                mem = []
                for sp, cellv in zip(species, f[3:]):
                    if not cellv.strip():
                        continue
                    for g in cellv.split(","):
                        g = g.strip()
                        if not g:
                            continue
                        if sp not in allowed:
                            self.problems.append((node, f[0], g, "gene of a species outside the clade of the node"))
                            continue
                        gi = self._gi(g, sp)
                        mem.append(gi); pairs.append(gi); pairs.append(h)
                members.add(mem)
        arr = array("i", [-1]) * len(self.genes)
        for j in range(0, len(pairs), 2):
            gi, h = pairs[j], pairs[j + 1]
            if arr[gi] != -1 and arr[gi] != h:
                self.problems.append((node, ids[h], self.genes[gi], "gene in two HOGs of one node"))
                continue
            arr[gi] = h
        self.node_hog[node], self.hog_ids[node], self.hog_og[node], self.hog_members[node] = arr, ids, ogs, members
        self.files[node] = path
        self._pad()
        return len(ids)

    def _pad(self):
        # arrays read early are shorter than the final gene list
        for arr in self.node_hog.values():
            if len(arr) < len(self.genes):
                arr.extend([-1] * (len(self.genes) - len(arr)))

    def read_dir(self, hog_dir, nodes=None, log=None):
        for node in (nodes or self.tree.depth_order()):
            p = None
            for name in (node, node + ".tsv"):
                if os.path.exists(os.path.join(hog_dir, name)):
                    p = os.path.join(hog_dir, name)
            if p is None:
                raise FileNotFoundError("no HOG table for node %s in %s {missing runtime dependency}" % (node, hog_dir))
            n = self.read_node(node, p)
            if log:
                log("  HOG table %s: %d HOGs" % (node, n))

    def hog_of(self, gene, node):
        """HOG id of a gene at a node, or '' (not found at that node)"""
        gi = self.gene_index.get(gene)
        if gi is None or node not in self.node_hog:
            return ""
        h = self.node_hog[node][gi]
        return self.hog_ids[node][h] if h >= 0 else ""

    def preassign(self, pairs):
        """give gene integers in the order of a protein list ((gene id, species) pairs) BEFORE the HOG tables are read:
        a later pass over the same list then reads the arrays front to back (little memory has to stay resident)"""
        for gene, species in pairs:
            if species in self.tree.leaves:
                self._gi(gene, species)

    def path_of(self, gene):
        """[(node, HOG id or '')] from the root down, for the nodes above the gene's species that were read"""
        gi = gene if isinstance(gene, int) else self.gene_index.get(gene)
        if gi is None:
            return []
        out = []
        for node in self.tree.path(self.gene_species[gi]):
            if node in self.node_hog:
                h = self.node_hog[node][gi]
                out.append((node, self.hog_ids[node][h] if h >= 0 else ""))
        return out

    def parents_of(self, node, h, upper):
        """HOG ids at the node `upper` (an ancestor of `node`) that hold members of HOG integer h; one id is the expected case"""
        arr, ids = self.node_hog[upper], self.hog_ids[upper]
        return sorted({ids[arr[gi]] for gi in self.hog_members[node][h] if arr[gi] >= 0})

    def species_counts(self, node, h):
        c = self._sc.get((node, h))
        if c is None:
            c = {}
            for gi in self.hog_members[node][h]:
                sp = self.gene_species[gi]
                c[sp] = c.get(sp, 0) + 1
            self._sc[(node, h)] = c
        return c

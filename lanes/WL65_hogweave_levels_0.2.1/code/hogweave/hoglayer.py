"""HOG layer of HOGweave (0.2.1, 2026-12-07; 0.2.0 + verify findings F1-F3): hierarchical orthogroups (HOGs) as a level of their own.

A HOG is NOT a tree group and NOT a network community:
  orthogroup (OG)        whole-panel cluster of the OrthoFinder run (17 species), no node attached
  HOG at a node          the members of ONE orthogroup that descend from one gene at a named node of the species tree,
                         as the ORTHOGROUP RUN's own gene trees say (OrthoFinder; DendroBLAST trees). A HOG is nested in
                         its orthogroup BY DEFINITION: two orthogroups of the same run can never share a HOG of that run.
  tree group             HOGweave group at the same node read from a reconciled ML tree of a PHYLOGENETIC SUBSET; a subset
                         can join several orthogroups, so a tree group can hold members of two orthogroups.
  network community      a set of sequences from the k-mer similarity network: no tree, no node.

Two HOG sources are read, both kept, never merged:
  HOG17r   RECONSTRUCTION from the 17-species OrthoFinder run (Duplications.tsv of the run): the N-level HOG files of that
           run are not on disk (Galaxy kept neither the gene trees nor the hogs output; lane L13). Rule (the rule of
           15_hog_n8.py, 2026-10-30, generalised to every node of the path root -> focal node and made deterministic):
           an orthogroup is cut at its duplications that map to the focal node or to an ancestor of it; a gene belongs to
           the SMALLEST daughter set of such a duplication that holds it; genes in no daughter set form the root part of
           the orthogroup. Duplications are used at support >= min_support (0.5, the rule of record of that script) and,
           as a sensitivity, at every support: a gene whose co-members differ between the two is 'support-sensitive'.
  HOG7     the N-level HOG files of the 7-species OrthoFinder run (same proteins and ids; another clustering, so its
           orthogroup ids are not those of the 17-species run): an OrthoFinder output as written, used as the comparison.

The focal node is never taken from its name: it is the most recent common ancestor of the two focal species in the species
tree of each run (verify_focal_nodes), and the member species of the node are written beside its label.
Nothing here builds a tree. Wording of the states: 'not assessed' (no input for this copy) and 'not found' are never 'absent'.
"""
import csv, os

# review 2026-12-08: the three input folders can be given by the environment (HOGWEAVE_OF17, HOGWEAVE_OF7, HOGWEAVE_ASTRAL17); the defaults are unchanged
OF17 = os.environ.get("HOGWEAVE_OF17", r"F:\data\Siluriformes_comparative_v1.0\_orthofinder_galaxy_17sp_dendroblast_2026-10-29")
OF7 = os.environ.get("HOGWEAVE_OF7", r"F:\data\Siluriformes_comparative_v1.0\_orthofinder_galaxy_7sp_dendroblast_2026-10-28")
ASTRAL17 = os.environ.get("HOGWEAVE_ASTRAL17", r"F:\data\gene_trees_loci_2026-10-30\species_tree\species_tree_17sp_ASTRAL_collapsed.nwk")
FOCAL = ("Clarias_gariepinus", "Clarias_macrocephalus")
HAP_SPECIES = {"Gar": "Clarias_gariepinus", "Mac": "Clarias_macrocephalus"}
MIN_SUPPORT = 0.5
NO_PROTEIN = "not assessed: copy without a protein in the OrthoFinder input"
NO_OG = "not assessed: protein not assigned to an orthogroup by the 17-species run"
NO_HOG7 = "not assessed: protein not in a row of the 7-species HOG table of this node"
SENS_LOW = 0.2
LABEL17 = "reconstructed 17-species HOG (rule-based approximation of OrthoFinder HOGs)"
NEST = ("HOGs nest in the orthogroups of their own run by definition: two orthogroups of one run can never share a HOG of that run, so neither HOG layer can test "
        "whether two orthogroups hold one lineage {definition}")
SOURCES = {"HOG17r": LABEL17 + ": rebuilt from Duplications.tsv of the 17-species OrthoFinder run; NOT an OrthoFinder output (the N-level HOG files of that run are not on disk)",
           "HOG7": "N-level HOG files of the 7-species OrthoFinder run, as written by OrthoFinder"}


# ------------------------------------------------------------------------------------------------ species trees
def parse_newick(text):
    """-> (root label, children {label: [labels]}, leaves {label: frozenset of leaf names}). Internal nodes need a label."""
    s = text.strip().rstrip(";"); pos = 0; children = {}; anon = [0]

    def name():
        nonlocal pos
        a = pos
        while pos < len(s) and s[pos] not in ",():;":
            pos += 1
        lab = s[a:pos]
        if pos < len(s) and s[pos] == ":":
            pos += 1
            while pos < len(s) and s[pos] not in ",()":
                pos += 1
        return lab

    def node():
        nonlocal pos
        if s[pos] == "(":
            pos += 1; kids = [node()]
            while s[pos] == ",":
                pos += 1; kids.append(node())
            if s[pos] != ")":
                raise ValueError("newick: ')' expected at %d" % pos)
            pos += 1; lab = name()
            if not lab:
                anon[0] += 1; lab = "_unnamed%d" % anon[0]
            children[lab] = kids; return lab
        return name()

    root = node(); leaves = {}

    def fill(n):
        if n not in children:
            leaves[n] = frozenset([n]); return leaves[n]
        acc = frozenset()
        for c in children[n]:
            acc |= fill(c)
        leaves[n] = acc; return acc
    fill(root)
    return root, children, leaves


def mrca_path(tree, species):
    """-> (label of the most recent common ancestor of the species, path of labels root -> that node)"""
    root, children, leaves = tree; want = set(species)
    if not want <= leaves[root]:
        raise ValueError("species not in the tree: %s" % sorted(want - leaves[root]))
    path = [root]; n = root
    while True:
        nxt = [c for c in children.get(n, []) if want <= leaves[c]]
        if not nxt:
            return n, path
        n = nxt[0]; path.append(n)


def read_tree(path):
    with open(path, encoding="utf-8") as f:
        return parse_newick(f.read())


def verify_focal_nodes(of17=OF17, of7=OF7, astral=ASTRAL17, focal=FOCAL):
    """-> rows (one per species tree): tree, file, focal node = MRCA of the focal species, its member species, the path from the
    root, and whether the member species equal those of the reference tree of the tree groups (ASTRAL, 17 species)."""
    rows = []; ref = None
    for key, role, p in (("ASTRAL17", "species tree of the tree groups (gfcgraph; 17 species, collapsed ASTRAL)", astral),
                         ("STAG17", "species tree of the 17-species OrthoFinder run (node labels of Duplications.tsv)", os.path.join(of17, "species_tree_label.newick")),
                         ("STAG7", "species tree of the 7-species OrthoFinder run (node labels of hogs/N*.tsv)", os.path.join(of7, "species_tree_label.newick"))):
        if not os.path.exists(p):
            rows.append(dict(tree=key, role=role, file=p, focal_node="not assessed: species tree file not found", member_species="", n_member_species="", path_root_to_focal="",
                             all_species_of_the_tree="", same_member_species_as_ASTRAL17="not assessed")); continue
        t = read_tree(p); n, path = mrca_path(t, focal); mem = sorted(t[2][n])
        if key == "ASTRAL17":
            ref = set(mem)
        same = "reference" if key == "ASTRAL17" else ("yes" if ref is not None and set(mem) == ref else
                                                      "no: members restricted to the species of this panel" if ref is not None and set(mem) == ref & set(t[2][t[0]]) else "no")
        rows.append(dict(tree=key, role=role, file=p, focal_node=n, member_species=";".join(mem), n_member_species=len(mem), path_root_to_focal=";".join(path),
                         all_species_of_the_tree=len(t[2][t[0]]), same_member_species_as_ASTRAL17=same))
    return rows


# ------------------------------------------------------------------------------------------------ 17-species reconstruction
def _strip(gene, species):
    """'Clarias_gariepinus_Cgari_002825' -> ('Clarias_gariepinus', 'Cgari_002825')"""
    for sp in species:
        if gene.startswith(sp + "_"):
            return sp, gene[len(sp) + 1:]
    return "", gene


def read_orthogroups17(of17=OF17, species=None):
    """-> (gene -> orthogroup for the genes of `species` (all species when None), members {og: {species: [genes]}} for the orthogroups touched)"""
    og_of = {}; members = {}
    with open(os.path.join(of17, "orthogroups2.tsv"), encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            og = r["Orthogroup"]; hit = False; row = {}
            for sp, cell in r.items():
                if sp == "Orthogroup" or not cell:
                    continue
                genes = [x.strip() for x in cell.split(",") if x.strip()]; row[sp] = genes
                if species is None or sp in species:
                    for gname in genes:
                        og_of[gname] = og
                    hit = hit or bool(genes)
            if hit:
                members[og] = row
    return og_of, members


def read_duplications17(of17=OF17, ogs=None):
    """-> {og: [(species tree node, support, frozenset genes 1, frozenset genes 2)]} with the species prefix removed from the gene ids"""
    t = read_tree(os.path.join(of17, "species_tree_label.newick")); species = sorted(t[2][t[0]], key=len, reverse=True); out = {}
    with open(os.path.join(of17, "duplications.tsv"), encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if ogs is not None and r["Orthogroup"] not in ogs:
                continue
            a = frozenset(_strip(x.strip(), species)[1] for x in r["Genes 1"].split(",") if x.strip())
            b = frozenset(_strip(x.strip(), species)[1] for x in r["Genes 2"].split(",") if x.strip())
            out.setdefault(r["Orthogroup"], []).append((r["Species Tree Node"], float(r["Support"]), a, b))
    return out


def reconstruct(og, genes, dups, presplit, level, min_support=MIN_SUPPORT):
    """HOGs of one orthogroup at one level. genes: the genes to assign; dups: rows of read_duplications17 for the orthogroup;
    presplit: labels of the level node and of its ancestors. -> ({gene: hog id}, {hog id: kind}) with kind =
    'daughter set of a duplication before the node' | 'root part (genes outside every such daughter set)' |
    'whole orthogroup (no duplication before the node at this support)'. Ids are deterministic (daughter sets ordered by
    size, then by their sorted members) but they are labels of member sets: compare runs on membership, not on ids."""
    pre = set(presplit); sets = set()
    for node, sup, a, b in dups:
        if node in pre and sup >= min_support:
            for x in (a, b):
                if x:
                    sets.add(x)
    order = sorted(sets, key=lambda x: (len(x), tuple(sorted(x)))); hog = {}; kind = {}
    for gname in genes:
        lab = None
        for i, x in enumerate(order):
            if gname in x:
                lab = "%s.%s.d%03d" % (og, level, i + 1); kind[lab] = "daughter set of a duplication before the node"; break
        if lab is None:
            lab = "%s.%s.root" % (og, level)
            kind[lab] = "root part (genes outside every such daughter set)" if order else "whole orthogroup (no duplication before the node at this support)"
        hog[gname] = lab
    return hog, kind


def partition_of(assign):
    """{gene: label} -> {gene: frozenset of the genes with the same label}"""
    by = {}
    for gname, lab in assign.items():
        by.setdefault(lab, set()).add(gname)
    return {gname: frozenset(by[lab]) for gname, lab in assign.items()}


class Layer17:
    """HOG17r for the Gar / Mac proteins: per level of the path root -> focal node."""
    def __init__(self, of17=OF17, focal=FOCAL, min_support=MIN_SUPPORT):
        self.of17 = of17; self.min_support = min_support; self.focal_pair = tuple(focal)          # review 2026-12-08: of_orthogroup read the module constant FOCAL, so another focal pair got no genes
        self.tree = read_tree(os.path.join(of17, "species_tree_label.newick")); self.focal, self.path = mrca_path(self.tree, focal)
        self.focal_species = sorted(self.tree[2][self.focal])
        self.og_of, self.members = read_orthogroups17(of17, set(focal))
        self.unassigned = set()
        pu = os.path.join(of17, "unassigned_genes.tsv")
        if os.path.exists(pu):
            with open(pu, encoding="utf-8", newline="") as f:
                for r in csv.DictReader(f, delimiter="\t"):
                    for sp in focal:
                        if r.get(sp):
                            self.unassigned.add(r[sp].strip())
        self._cache = {}

    def of_orthogroup(self, og):
        """-> {level: ({gene: hog}, {hog: kind}, {gene: support-sensitive bool})} for the Gar / Mac genes of the orthogroup"""
        if og in self._cache:
            return self._cache[og]
        if not hasattr(self, "_dups"):
            self._dups = {}
        if og not in self._dups:
            self._dups.update(read_duplications17(self.of17, {og})); self._dups.setdefault(og, [])
        genes = sorted(x for sp in self.focal_pair for x in self.members.get(og, {}).get(sp, [])); out = {}
        for i, level in enumerate(self.path):
            pre = self.path[:i + 1]
            h, k = reconstruct(og, genes, self._dups[og], pre, level, self.min_support)
            h0, _ = reconstruct(og, genes, self._dups[og], pre, level, 0.0)
            h2, _ = reconstruct(og, genes, self._dups[og], pre, level, SENS_LOW)
            p, p0, p2 = partition_of(h), partition_of(h0), partition_of(h2)
            out[level] = (h, k, {x: p[x] != p0[x] for x in genes}, {x: p[x] != p2[x] for x in genes})
        self._cache[og] = out; return out

    def preload(self, ogs):
        """one pass over Duplications.tsv for a set of orthogroups"""
        if not hasattr(self, "_dups"):
            self._dups = {}
        need = set(ogs) - set(self._dups)
        if need:
            got = read_duplications17(self.of17, need)
            for og in need:
                self._dups[og] = got.get(og, [])

    def assign(self, protein, level=None):
        """-> (orthogroup or state, hog id or state, kind, co-members change when duplications of every support are used 'yes' / 'no' / '',
        co-members change already with duplications of support >= SENS_LOW 'yes' / 'no' / '')"""
        level = level or self.focal
        if not protein:
            return NO_PROTEIN, NO_PROTEIN, "", "", ""
        og = self.og_of.get(protein)
        if not og:
            return NO_OG, NO_OG, "", "", ""
        h, k, sens, sens2 = self.of_orthogroup(og)[level]
        if protein not in h:
            return og, NO_OG, "", "", ""
        return og, h[protein], k[h[protein]], "yes" if sens[protein] else "no", "yes" if sens2[protein] else "no"

    def species_composition(self, og):
        """-> {species: n genes} of one orthogroup of the 17-species run (all species of the panel)"""
        return {sp: len(g) for sp, g in self.members.get(og, {}).items() if g}


def external_rule_check(of7=OF7, focal=FOCAL, subset_ogs=None, supports=(MIN_SUPPORT, SENS_LOW, 0.0)):
    """EXTERNAL KNOWN ANSWER for the reconstruction rule (verify finding F1): the rule of `reconstruct` applied to Duplications.tsv of
    the 7-SPECIES run at its focal node, compared with the HOG file that OrthoFinder itself wrote for that node (hogs/<node>.tsv),
    over the genes of the focal species. A gene 'differs' when its set of co-members (focal-species genes of its orthogroup) is not
    the same in the two partitions. -> rows (scope, min support, n orthogroups, n orthogroups with every gene in the same member set,
    n genes, n genes in another member set, share). subset_ogs: orthogroup ids of the 7-species run that form the family scope."""
    tree = read_tree(os.path.join(of7, "species_tree_label.newick")); node, path = mrca_path(tree, focal)
    species = sorted(tree[2][tree[0]], key=len, reverse=True)
    hog = {}
    with open(os.path.join(of7, "hogs", node + ".tsv"), encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            for sp in focal:
                for x in (r.get(sp) or "").split(","):
                    if x.strip():
                        hog[x.strip()] = r["HOG"]
    mem = {}
    with open(os.path.join(of7, "orthogroups2.tsv"), encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            g = [x.strip() for sp in focal for x in (r.get(sp) or "").split(",") if x.strip()]
            g = [x for x in g if x in hog]
            if len(g) >= 2:
                mem[r["Orthogroup"]] = g
    dups = {}
    with open(os.path.join(of7, "duplications.tsv"), encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["Orthogroup"] in mem and r["Species Tree Node"] in path:
                a = frozenset(_strip(x.strip(), species)[1] for x in r["Genes 1"].split(",") if x.strip())
                b = frozenset(_strip(x.strip(), species)[1] for x in r["Genes 2"].split(",") if x.strip())
                dups.setdefault(r["Orthogroup"], []).append((r["Species Tree Node"], float(r["Support"]), a, b))
    rows = []
    for ms in supports:
        acc = {"all orthogroups with 2 or more focal-species genes": [0, 0, 0, 0], "orthogroups of the family": [0, 0, 0, 0]}
        for og, g in mem.items():
            p = partition_of(reconstruct(og, g, dups.get(og, []), path, node, ms)[0]); q = partition_of({x: hog[x] for x in g})
            nd = sum(1 for x in g if p[x] != q[x])
            for key, use in (("all orthogroups with 2 or more focal-species genes", True), ("orthogroups of the family", subset_ogs is not None and og in subset_ogs)):
                if use:
                    a = acc[key]; a[0] += 1; a[1] += nd == 0; a[2] += len(g); a[3] += nd
        for key, a in acc.items():
            if key == "orthogroups of the family" and subset_ogs is None:
                continue
            rows.append(dict(scope=key, run="7-species OrthoFinder run", node=node, min_support=ms, n_orthogroups=a[0], n_orthogroups_same_partition=a[1], n_genes=a[2], n_genes_in_another_member_set=a[3],
                             share_of_genes_in_another_member_set=round(a[3] / a[2], 4) if a[2] else ""))
    return rows


# ------------------------------------------------------------------------------------------------ 7-species HOG files
class Layer7:
    def __init__(self, of7=OF7, focal=FOCAL):
        self.of7 = of7; self.tree = read_tree(os.path.join(of7, "species_tree_label.newick")); self.focal, self.path = mrca_path(self.tree, focal)
        self.focal_species = sorted(self.tree[2][self.focal]); self.hog = {}; self.og = {}; self.size = {}
        for level in self.path:
            p = os.path.join(of7, "hogs", level + ".tsv"); m = {}; o = {}
            if os.path.exists(p):
                with open(p, encoding="utf-8", newline="") as f:
                    for r in csv.DictReader(f, delimiter="\t"):
                        for sp, cell in r.items():
                            if sp in ("HOG", "OG", "Gene Tree Parent Clade") or not cell:
                                continue
                            for x in cell.split(","):
                                x = x.strip()
                                if x:
                                    m[x] = r["HOG"]; o[x] = r["OG"]
            self.hog[level] = m; self.og[level] = o

    def assign(self, protein, level=None):
        level = level or self.focal
        if not protein:
            return NO_PROTEIN
        return self.hog.get(level, {}).get(protein) or NO_HOG7


# ------------------------------------------------------------------------------------------------ crosswalks
def crosswalk(rows, a, b, haps=("Gar", "Mac")):
    """long crosswalk of two level columns over copy rows -> rows (a, b, n per haplotype, n, copy ids). No empty key: every row
    of `rows` must carry a value or a state text in both columns."""
    acc = {}
    for r in rows:
        va, vb = r[a], r[b]
        if va in ("", None) or vb in ("", None):
            raise ValueError("crosswalk %s x %s: copy %s has an empty level value (a state text is required)" % (a, b, r.get("copy_id")))
        acc.setdefault((va, vb), []).append(r)
    out = []
    for (va, vb), rs in sorted(acc.items(), key=lambda x: (-len(x[1]), x[0])):
        d = {a: va, b: vb}
        for h in haps:
            d["n_copies_" + h] = sum(1 for r in rs if r["hap"] == h)
        d["n_copies"] = len(rs); d["copy_ids"] = ";".join(sorted(r["copy_id"] for r in rs)); out.append(d)
    return out


def nesting(rows, inner, outer):
    """is every value of `inner` (state texts left out) inside ONE value of `outer`? -> (n inner values, n in more than one outer value, examples)"""
    by = {}
    for r in rows:
        if not is_state(r[inner]):
            by.setdefault(r[inner], set()).add(r[outer])
    bad = sorted(k for k, v in by.items() if len(v) > 1)
    return len(by), len(bad), bad[:5]


def is_state(v):
    """a level value that is a state text (not assessed / not found / unresolved ...), not a group id"""
    v = str(v)
    return v.startswith(("not assessed", "not found", "unresolved", "not in ", "isolated", "no ", "excluded"))

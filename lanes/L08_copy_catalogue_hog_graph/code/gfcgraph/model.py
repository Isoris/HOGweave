"""Typed multilayer graph: schema, container, digest, TSV round trip. Plain dicts, no networkx."""
import bisect, csv, hashlib, json, os

SCHEMA_VERSION = "gfcgraph-schema-0.1"

# node type -> (id prefix, resolution level or "", meaning)
NODE_TYPES = {
    "copy":           ("", "R6", "physical copy on one haplotype (unit of counting); id = <hap>:<gene id>, or <hap>:<source>:<chrom>:<start>-<end>:<strand> without a transferred gene"),
    "evidence":       ("EV", "",   "one source record (isoform, model, alignment, candidate row), original coordinates"),
    "label":          ("LB", "R1", "catalogue label (may be an alias of / nested in another label)"),
    "family_unit":    ("FU", "R1", "broad family unit = labels merged by imported relations"),
    "orthogroup":     ("OG", "R2", "orthogroup of one named OrthoFinder run (proxy for evolutionary subfamily)"),
    "hog":            ("HG", "R3", "imported ancestral group / HOG / tree clade of one named scheme"),
    "locus":          ("LC", "R4", "physical locus of one family group in one view"),
    "physical_locus": ("PL", "R4", "overlap-merged loci of all groups in one view"),
    "component":      ("CM", "R5", "matched component of loci (positional evidence only)"),
    "block":          ("BL", "R7", "internal genomic block (imported)"),
    "dup_node":       ("DN", "",   "duplication node of an imported tree: tree id, node id, position relative to the Gar-Mac split, support (imported)"),
    "tree":           ("TR", "",   "imported gene tree (file, md5, support labels, rooting as given, alternative roots kept as attributes, no root chosen)"),
    "tree_node":      ("TN", "",   "node of an imported tree: index in the file, support values, branch length, split id; leaves carry species, id, haplotype"),
    "measure":        ("MS", "",   "one evidence record of one source (dimension, measure, value, units, resolution, provenance, conflict slot)"),
}

# edge type -> (source node type, target node type, layer, meaning)
EDGE_TYPES = {
    "evidence_of":              ("evidence", "copy", "provenance", "record merged into the copy (core evidence)"),
    "alt_model_of":             ("evidence", "copy", "provenance", "record linked without merging (bridging / contained / alternative model)"),
    "member_of_label":          ("copy", "label", "membership", "copy carries the catalogue label (rule in evidence_source)"),
    "label_in_unit":            ("label", "family_unit", "membership", "imported label -> family unit"),
    "label_relation":           ("label", "label", "membership", "imported relation class between labels (alias / nested / ...)"),
    "in_orthogroup":            ("copy", "orthogroup", "orthology", "membership in an orthogroup of one run"),
    "og_shares_members":        ("orthogroup", "orthogroup", "orthology", "two runs reconciled through shared copies"),
    "in_hog":                   ("copy", "hog", "ancestral", "imported HOG / clade assignment (primary or alternative)"),
    "hog_nested_in":            ("hog", "hog", "ancestral", "imported nesting of ancestral groups"),
    "hog_in_orthogroup":        ("hog", "orthogroup", "ancestral", "imported HOG -> orthogroup of its run"),
    "in_locus":                 ("copy", "locus", "physical", "copy inside a locus, role member or context"),
    "locus_in_physical_locus":  ("locus", "physical_locus", "physical", "locus belongs to an overlap-merged physical locus"),
    "locus_match":              ("locus", "locus", "correspondence", "positional correspondence, one edge per evidence type"),
    "locus_shared_composition": ("locus", "locus", "composition", "shared HOG / orthogroup composition; never builds a component"),
    "locus_in_component":       ("locus", "component", "correspondence", "locus belongs to a matched component"),
    "block_in_locus":           ("block", "locus", "physical", "block overlaps the locus"),
    "copy_overlaps_block":      ("copy", "block", "physical", "copy overlaps the block"),
    "seq_similarity":           ("copy", "copy", "sequence", "pairwise sequence score from another lane (optional)"),
    "sd_link":                  ("copy", "copy", "sd", "copies joined by a segmental-duplication pair (optional)"),
    "tree_event":               ("copy", "copy", "evolution", "imported duplication / speciation relation (optional)"),
    "copy_correspondence":      ("copy", "copy", "correspondence", "imported copy-level correspondence (optional)"),
    "measure_on":               ("measure", "*", "evidence", "evidence record attached to its target (copy, pair = two edges, locus, physical locus, HOG, orthogroup, family unit, label, duplication node)"),
    "tree_edge":                ("tree_node", "tree_node", "tree", "child -> parent as serialised in the file (not a root)"),
    "leaf_is_copy":             ("tree_node", "copy", "tree", "tree leaf mapped to a physical copy through the alias reconciliation"),
    "hog_at_tree_node":         ("hog", "tree_node", "ancestral", "imported group is one side of this branch of the tree (compared, not inferred)"),
    "dup_node_at_tree_node":    ("dup_node", "tree_node", "evolution", "imported duplication node found again in the same tree file"),
    "copy_under_dup_node":      ("copy", "dup_node", "evolution", "imported: copy descends from the duplication node"),
}

# attributes every edge carries (spec 16, section 2)
EDGE_STD = {"metric": "", "value": "", "units": "", "evidence_source": "", "method_version": "",
            "uncertainty": "", "eligible": True}


class Graph:
    def __init__(self, settings=None, meta=None):
        self.nodes = {}          # id -> {"type": ..., attrs}
        self.edges = {}          # (type, src, dst, evkey) -> {"type","src","dst","evkey", attrs}
        self.settings = settings or {}
        self.meta = meta or {}
        self.ledgers = {}        # name -> list of dict rows (merge, exclusion, unresolved inputs ...)
        self.alias = {}          # (hap, any source id) -> copy id
        self._out = None
        self._in = None
        self._bytype = {}

    # ---- construction ----
    def add_node(self, nid, ntype, **attrs):
        if ntype not in NODE_TYPES:
            raise ValueError(f"unknown node type {ntype}")
        if nid in self.nodes:
            if self.nodes[nid]["type"] != ntype:
                raise ValueError(f"node {nid} exists with type {self.nodes[nid]['type']}")
            self.nodes[nid].update(attrs)
        else:
            self.nodes[nid] = dict(type=ntype, **attrs)
            self._bytype.setdefault(ntype, set()).add(nid)
        return nid

    def remove_nodes(self, ids):
        """remove nodes and every edge that touches them (used for view-scoped nodes only)"""
        ids = set(ids)
        for n in ids:
            self._bytype.get(self.nodes[n]["type"], set()).discard(n); del self.nodes[n]
        for k in [k for k in self.edges if k[1] in ids or k[2] in ids]:
            del self.edges[k]
        self._out = self._in = None

    def add_edge(self, etype, src, dst, evkey="", **attrs):
        if etype not in EDGE_TYPES:
            raise ValueError(f"unknown edge type {etype}")
        e = dict(EDGE_STD); e.update(attrs)
        e.update(type=etype, src=src, dst=dst, evkey=str(evkey))
        k = (etype, src, dst, str(evkey)); new = k not in self.edges
        self.edges[k] = e
        if new and self._out is not None:
            bisect.insort(self._out.setdefault((src, etype), []), k); bisect.insort(self._in.setdefault((dst, etype), []), k)
        return e

    def ledger(self, name):
        return self.ledgers.setdefault(name, [])

    # ---- queries ----
    def _index(self):
        if self._out is None:
            o, i = {}, {}
            for k in sorted(self.edges):
                o.setdefault((k[1], k[0]), []).append(k)
                i.setdefault((k[2], k[0]), []).append(k)
            self._out, self._in = o, i

    def nodes_of(self, ntype):
        return sorted(self._bytype.get(ntype, ()))

    def edges_of(self, etype, src=None, dst=None):
        self._index()
        if src is not None:
            ks = self._out.get((src, etype), [])
            return [self.edges[k] for k in ks if dst is None or k[2] == dst]
        if dst is not None:
            return [self.edges[k] for k in self._in.get((dst, etype), [])]
        return [self.edges[k] for k in sorted(self.edges) if k[0] == etype]

    def targets(self, src, etype, **where):
        return [e["dst"] for e in self.edges_of(etype, src=src) if all(e.get(k) == v for k, v in where.items())]

    def sources(self, dst, etype, **where):
        return [e["src"] for e in self.edges_of(etype, dst=dst) if all(e.get(k) == v for k, v in where.items())]

    def resolve(self, hap, any_id):
        """copy id for a copy id, a gene id, a transcript id or any other source id seen at build time"""
        if any_id in self.nodes and self.nodes[any_id]["type"] == "copy":
            return any_id
        return self.alias.get((hap, norm_id(any_id)))

    # ---- identity ----
    def digest(self):
        h = hashlib.sha256()
        for n in sorted(self.nodes):
            h.update(json.dumps([n, self.nodes[n]], sort_keys=True, default=_js).encode())
        for k in sorted(self.edges):
            h.update(json.dumps([list(k), self.edges[k]], sort_keys=True, default=_js).encode())
        return h.hexdigest()

    # ---- TSV round trip ----
    def save(self, folder):
        os.makedirs(folder, exist_ok=True)
        with open(os.path.join(folder, "nodes.tsv"), "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n"); w.writerow(["node_id", "type", "attrs_json"])
            for n in sorted(self.nodes):
                a = dict(self.nodes[n]); t = a.pop("type")
                w.writerow([n, t, json.dumps(a, sort_keys=True, default=_js)])
        with open(os.path.join(folder, "edges.tsv"), "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n"); w.writerow(["type", "src", "dst", "evkey", "attrs_json"])
            for k in sorted(self.edges):
                a = {x: y for x, y in self.edges[k].items() if x not in ("type", "src", "dst", "evkey")}
                w.writerow(list(k) + [json.dumps(a, sort_keys=True, default=_js)])
        with open(os.path.join(folder, "graph_state.json"), "w", encoding="utf-8") as f:
            json.dump({"schema": SCHEMA_VERSION, "settings": self.settings, "meta": self.meta, "ledgers": self.ledgers,
                       "alias": sorted([h, i, c] for (h, i), c in self.alias.items()), "digest": self.digest()},
                      f, indent=1, sort_keys=True, default=_js)

    @classmethod
    def load(cls, folder):
        with open(os.path.join(folder, "graph_state.json"), encoding="utf-8") as f:
            st = json.load(f)
        g = cls(st["settings"], st["meta"]); g.ledgers = st["ledgers"]
        g.alias = {(h, i): c for h, i, c in st["alias"]}
        for r in read_tsv(os.path.join(folder, "nodes.tsv")):
            g.add_node(r["node_id"], r["type"], **json.loads(r["attrs_json"]))
        for r in read_tsv(os.path.join(folder, "edges.tsv")):
            e = json.loads(r["attrs_json"]); e.update(type=r["type"], src=r["src"], dst=r["dst"], evkey=r["evkey"])
            g.edges[(r["type"], r["src"], r["dst"], r["evkey"])] = e
        if g.digest() != st["digest"]:
            raise ValueError("graph digest differs from the saved one: the export was edited")
        return g


def _js(o):
    if isinstance(o, (set, frozenset)):
        return sorted(o)
    if isinstance(o, tuple):
        return list(o)
    return str(o)


def norm_id(x):
    """source ids are compared without the GFF 'gene-' / 'rna-' prefixes"""
    x = str(x).strip()
    for p in ("gene-", "rna-"):
        if x.startswith(p):
            return x[len(p):]
    return x


def read_tsv(path, comment="#"):
    rows = []
    with open(path, encoding="utf-8", newline="") as f:
        lines = (l for l in f if not l.startswith(comment) and l.strip())
        for r in csv.DictReader(lines, delimiter="\t"):
            rows.append({k: (v if v is not None else "") for k, v in r.items()})
    return rows


def write_tsv(path, rows, cols=None, comment=None):
    cols = cols or sorted({k for r in rows for k in r})
    with open(path, "w", newline="", encoding="utf-8") as f:
        if comment:
            for l in comment.splitlines():
                f.write("# " + l + "\n")
        w = csv.writer(f, delimiter="\t", lineterminator="\n"); w.writerow(cols)
        for r in rows:
            w.writerow([_cell(r.get(c, "")) for c in cols])


def _cell(v):
    if isinstance(v, (list, tuple, set, frozenset)):
        return ";".join(str(x) for x in (sorted(v) if isinstance(v, (set, frozenset)) else v))
    if isinstance(v, dict):
        return json.dumps(v, sort_keys=True)
    return v

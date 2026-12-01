"""Author decisions on the L13 inventory (2026-11-29), points 2 and 5.

 node equivalence   two grouping schemes are compared only at EQUIVALENT ancestral nodes: the taxa below node A and below node B,
                    each restricted to the taxa that BOTH schemes sample, must be the same non-empty set. A comparison at nodes
                    that are not declared equivalent is refused. The shared-copy universe size is written with every comparison.
 id crosswalk       GENESPACE writes gene ids with ':' and '/' replaced by '_'. No blanket replacement: an original id is mapped
                    to a current gene id only if the mapping is unique on both sides inside the same haplotype, and coordinates
                    (or, failing them, sequences) agree where they are given. Everything else is REJECTED with its reason and the
                    original id is always kept.
"""
import re

CROSSWALK_SETTINGS = {"min_sequence_identity": 0.95}        # PROPOSAL (ungapped identity over the shorter sequence; lengths must agree within 5 %)


# ---------------------------------------------------------------------------------------------- node equivalence
def declare_node_taxa(graph, scheme, level, taxa_below, taxa_sampled, source=""):
    """record, for a scheme of the graph, the taxa below its node `level` and all taxa the scheme samples (from its species tree)"""
    m = graph.meta.setdefault("hog_schemes", {}).setdefault(scheme, {})
    m.setdefault("node_taxa", {})[level] = dict(below=sorted(taxa_below), sampled=sorted(taxa_sampled), source=source)


def node_taxa_from_species_tree(st, node, sampled=None):
    below = [s for s in st.leaves if st.bit[s] & st.mask[node]]; sampled = list(sampled) if sampled is not None else list(st.leaves)
    return [s for s in below if s in sampled], sampled


def equivalent(below_a, sampled_a, below_b, sampled_b):
    """-> (equivalent?, shared taxa, A restricted, B restricted)"""
    shared = set(sampled_a) & set(sampled_b); a = set(below_a) & shared; b = set(below_b) & shared
    return bool(a) and a == b, sorted(shared), sorted(a), sorted(b)


def node_equivalence_table(st_a, st_b, name_a="A", name_b="B", sampled_a=None, sampled_b=None):
    """every pair of internal nodes of two species trees that is equivalent on the shared taxa"""
    rows = []
    for na in sorted(st_a.mask):
        if na in st_a.bit:
            continue
        ba, sa = node_taxa_from_species_tree(st_a, na, sampled_a)
        for nb in sorted(st_b.mask):
            if nb in st_b.bit:
                continue
            bb, sb = node_taxa_from_species_tree(st_b, nb, sampled_b); ok, shared, ra, rb = equivalent(ba, sa, bb, sb)
            if ok:
                rows.append({f"node_{name_a}": na, f"node_{name_b}": nb, "taxa_below_on_shared_sampling": ra, "n_shared_taxa_sampled": len(shared),
                             f"taxa_below_{name_a}_all": sorted(ba), f"taxa_below_{name_b}_all": sorted(bb)})
    return rows


def node_binding(species_tree, node, sampled=None, label=""):
    """the node a partition was cut at, as data: dict(node, below, sampled, label). species_tree: SpeciesTree (already pruned to the
    taxa of the gene tree where that applies)."""
    below, smp = node_taxa_from_species_tree(species_tree, node, sampled)
    return dict(node=node, below=sorted(below), sampled=sorted(smp), label=label)


def compare_partitions_at_nodes(A, node_a, B, node_b, name_a="A", name_b="B"):
    """compare_partitions for two plain partitions {copy: group}, allowed ONLY when the nodes they were cut at (node_binding dicts)
    are equivalent on the taxa both schemes sample (author decision on the L13 inventory, point 2). A refused comparison raises
    ValueError; an accepted one returns (summary with the node equivalence and the shared-copy universe, group rows)."""
    from .reconcile import compare_partitions
    ok, shared, ra, rb = equivalent(node_a["below"], node_a["sampled"], node_b["below"], node_b["sampled"])
    if not ok:
        raise ValueError(f"nodes are not equivalent on the shared taxa: {name_a}@{node_a['node']} -> {ra}; {name_b}@{node_b['node']} -> {rb}. Comparison refused.")
    s, rows = compare_partitions(A, B, name_a, name_b)
    s.update(node_a=node_a["node"], node_b=node_b["node"], node_equivalence="taxa below both nodes on the shared sampling: " + ", ".join(ra), n_shared_taxa_sampled=len(shared),
             shared_copy_universe=s["shared_members"], copies_only_in_a=s["members_a"] - s["shared_members"], copies_only_in_b=s["members_b"] - s["shared_members"])
    return s, rows


def compare_schemes_at_nodes(graph, scheme_a, level_a, scheme_b, level_b, scope=None, lift_a=None, lift_b=None):
    """compare_schemes, allowed only when the two nodes were declared (declare_node_taxa) and are equivalent on the shared taxa.
    Returns (summary with the shared-universe size and the node equivalence, group rows)."""
    from .reconcile import compare_schemes
    H = graph.meta.get("hog_schemes", {})
    try:
        a = H[scheme_a]["node_taxa"][level_a]; b = H[scheme_b]["node_taxa"][level_b]
    except KeyError:
        raise ValueError(f"no node taxa declared for {scheme_a}@{level_a} or {scheme_b}@{level_b}: declare them before comparing (no comparison at undeclared nodes)")
    ok, shared, ra, rb = equivalent(a["below"], a["sampled"], b["below"], b["sampled"])
    if not ok:
        raise ValueError(f"nodes are not equivalent on the shared taxa: {scheme_a}@{level_a} -> {ra}; {scheme_b}@{level_b} -> {rb}. Comparison refused.")
    s, rows = compare_schemes(graph, scheme_a, scheme_b, lift_a, lift_b, scope)
    s.update(node_a=level_a, node_b=level_b, node_equivalence="taxa below both nodes on the shared sampling: " + ", ".join(ra), n_shared_taxa_sampled=len(shared),
             shared_copy_universe=s["shared_members"], copies_only_in_a=s["members_a"] - s["shared_members"], copies_only_in_b=s["members_b"] - s["shared_members"])
    return s, rows


# ---------------------------------------------------------------------------------------------- GENESPACE id crosswalk
def _norm(x):
    return re.sub(r"[:/]", "_", x)


def _identity(a, b):
    if not a or not b or abs(len(a) - len(b)) > 0.05 * max(len(a), len(b)):
        return 0.0
    n = min(len(a), len(b)); return sum(1 for i in range(n) if a[i] == b[i]) / n


def genespace_id_crosswalk(originals, genes, prefix_of_hap, settings=None):
    """originals: list of dict(original_id [, chrom, start, end, sequence]); genes: {hap: {gene_id: dict(chrom, start, end [, sequence])}};
    prefix_of_hap: {hap: prefix of the GENESPACE id, e.g. 'fClaHybGar_'}. Returns one row per original id:
    original_id, hap, gene_id ('' if rejected), status accepted / rejected, rule, reason. Nothing is guessed."""
    S = dict(CROSSWALK_SETTINGS); S.update(settings or {}); rows = []; taken = {}
    norm = {h: {} for h in genes}
    for h, gs in genes.items():
        for gid in gs:
            norm[h].setdefault(_norm(gid), []).append(gid)
    for o in originals:
        oid = o["original_id"]; hap = next((h for h, p in prefix_of_hap.items() if oid.startswith(p)), None)
        r = dict(original_id=oid, hap=hap or "", gene_id="", status="rejected", rule="", reason="")
        if hap is None or hap not in genes:
            r["reason"] = "identifier prefix names no haplotype of the catalogue"; rows.append(r); continue
        core = oid[len(prefix_of_hap[hap]):]; cands = norm[hap].get(_norm(core), [])
        other = [h for h in genes if h != hap and _norm(core) in norm[h]]
        if not cands:
            r["reason"] = "not found in the current gene set of this haplotype" + (f" (the name exists in {', '.join(other)}: other haplotype, not used)" if other else ""); rows.append(r); continue
        if len(cands) > 1:
            r["reason"] = f"ambiguous: {len(cands)} genes of this haplotype normalise to the same id ({'; '.join(sorted(cands))})"; rows.append(r); continue
        gid = cands[0]; g = genes[hap][gid]; r["rule"] = "exact id" if gid == core else "':' or '/' written as '_'"
        if o.get("chrom"):
            same = o["chrom"] == g["chrom"] and int(o["end"]) >= int(g["start"]) and int(o["start"]) <= int(g["end"])
            if not same:
                idn = _identity(o.get("sequence", ""), g.get("sequence", ""))
                if idn < S["min_sequence_identity"]:
                    r["reason"] = "coordinates disagree" + (f" and sequence identity {idn:.3f} is under {S['min_sequence_identity']:g}" if o.get("sequence") and g.get("sequence") else " and no sequence to check"); rows.append(r); continue
                r["rule"] += "; coordinates disagree, sequence identity checked"
            else:
                r["rule"] += "; coordinates agree"
        elif o.get("sequence") and g.get("sequence"):
            idn = _identity(o["sequence"], g["sequence"])
            if idn < S["min_sequence_identity"]:
                r["reason"] = f"no coordinates and sequence identity {idn:.3f} is under {S['min_sequence_identity']:g}"; rows.append(r); continue
            r["rule"] += "; no coordinates, sequence identity checked"
        else:
            r["rule"] += "; unique on both sides (no coordinates or sequence given to check)"
        r.update(gene_id=gid, status="accepted"); taken.setdefault((hap, gid), []).append(r); rows.append(r)
    for (hap, gid), rs in taken.items():                    # uniqueness on the other side: two original ids must not reach one gene
        if len(rs) > 1:
            for r in rs:
                r.update(gene_id="", status="rejected", reason=f"ambiguous: {len(rs)} original ids map to the gene {gid}")
    return rows

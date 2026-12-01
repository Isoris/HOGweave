"""fc05_controls.graphio - pass the matcher's pairs through the L08 (F-C03) correspondence API, unchanged:
locus nodes of a view -> add_locus_matches (one edge per positional evidence type; composition as its own edge type)
-> build_components -> r5_state. Read-only use of the gfcgraph package; nothing in L08 is edited."""
import sys

L08_CODE = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\code"
EVTYPE = {"B": "genespace_collinearity", "C1": "whole_genome_alignment", "C2": "flank_kmer_anchor"}


def gfcgraph():
    if L08_CODE not in sys.path:
        sys.path.insert(0, L08_CODE)
    sys.dont_write_bytecode = True
    import gfcgraph as G
    return G


def to_graph(clusters, pairs, edges="all", view_name="fc05_controls"):
    """edges = 'all': every supported positional line of every pair; 'consensus': only pairs where B and C agree.
    A (orthogroup share) goes in as a composition edge and can never build a component (L08 rule).
    -> (graph, view id, locus id per cluster id, component ids)"""
    G = gfcgraph()
    from gfcgraph import settings, model
    g = model.Graph(settings.make()); vid = view_name; lid = {}
    for c in clusters:
        n = f"LC|{vid}|{c.group}|{c.hap}|{c.chrom}:{c.start}-{c.end}"; k = 1
        while n in g.nodes:
            k += 1; n = n.split("#")[0] + f"#{k}"
        g.add_node(n, "locus", view=vid, group="LB|" + c.group, group_kind="label", hap=c.hap, chrom=c.chrom, start=c.start, end=c.end,
                   kind="cluster", n_members=c.n_members, attrs={"source_cluster_id": c.cluster_id})
        lid[c.cluster_id] = n
    g.meta.setdefault("views", {})[vid] = dict(name=view_name, locus_source="imported cluster calls", n_loci=len(lid))
    rows = []
    for e in pairs:
        a, b = lid[e["Gar_cluster"]], lid[e["Mac_cluster"]]
        if edges == "all" or e.get("B_and_C"):
            for line in ("B", "C1", "C2"):
                if e.get(f"{line}_support"):
                    rows.append(dict(evidence_type=EVTYPE[line], locus_a=a, locus_b=b, method_version="fc05_controls.matcher (M126 rule)"))
        if e.get("A_support"):
            am = max(x for x in (e["A_GarToMac"], e["A_MacToGar"]) if x == x)
            rows.append(dict(evidence_type="orthogroup_composition", locus_a=a, locus_b=b, metric="max_orthogroup_share", value=round(am, 3), units="share"))
    n = G.add_locus_matches(g, vid, rows, source="fc05_controls")
    comps = G.build_components(g, vid, "all")
    return g, vid, lid, comps, n


def component_of(g, locus):
    G = gfcgraph()
    state, cm = G.r5_state(g, locus)
    return state, (g.nodes[cm] if cm else None)

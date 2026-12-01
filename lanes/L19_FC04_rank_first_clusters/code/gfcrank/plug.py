"""Bridge to the F-C03 graph (gfcgraph, lane L08): rank universe taken from the graph copies, and the caller handed to
gfcgraph.views.build_view through its `locus_caller` plug. gfcgraph is not imported here: the graph object is passed in.
gap_rule_caller of gfcgraph stays untouched as the legacy M047 comparison."""
from .ranks import build_rank_table, RankIndex
from .caller import rank_locus_caller

# copies ranked by default: gene models of the transferred annotation. Pseudogene records, de novo-only models and
# unannotated candidates get no rank; they are positioned between ranks (file 13: "explicit positional handling, not silent
# rank insertion"). PROPOSAL: the list is an argument.
RANKED_COPY_CLASSES = ("annotated protein-coding",)


def rank_index_from_graph(graph, ranked_classes=RANKED_COPY_CLASSES, lane="graph_models", keep=None):
    """RankIndex over the copies of a gfcgraph Graph (ids = copy ids). Excluded copies are not ranked.
    keep: optional extra filter function(copy attrs) -> '' | reason (QC lane)."""
    genes = []
    for c in graph.nodes_of("copy"):
        a = graph.nodes[c]
        genes.append(dict(hap=a["hap"], chrom=a["chrom"], start=a["start"], end=a["end"], strand=a["strand"], gene_id=c,
                          flags=a.get("flags", []), copy_class=a["copy_class"], excluded=a["excluded"], attrs=a))

    def k(g):
        if g["excluded"]:
            return "excluded assembly interval"
        if g["copy_class"] not in ranked_classes:
            return f"copy class '{g['copy_class']}' is not ranked in lane {lane}"
        return keep(g["attrs"]) if keep else ""
    rows = build_rank_table(genes, lane=lane, keep=k)
    return RankIndex(rows), rows


def rank_view_caller(graph, delta_r_max, min_members, ranked_classes=RANKED_COPY_CLASSES, lane="graph_models", keep=None):
    """-> (locus_caller, rank_rows) for build_view(graph, View(name, level, locus_source='caller'), locus_caller=locus_caller)"""
    index, rows = rank_index_from_graph(graph, ranked_classes, lane, keep)
    return rank_locus_caller(index, delta_r_max, min_members, universe="view"), rows

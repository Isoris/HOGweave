"""Where the inputs are (paths file, auto-resolved) and the rule OUTPUTS FOLLOW INPUTS (which output needs which input)."""
import os, json, glob
from . import util as U

HERE = os.path.dirname(os.path.abspath(__file__))
PATHS_FILE = os.path.join(os.path.dirname(HERE), "hogweave_export_paths.json")

# output -> inputs it needs (keys of `inputs_found`). Printed by --dry-run, written to tables/outputs_not_produced.tsv when missing.
OUTPUT_RULES = [
    ("tables/copies.tsv, clusters.tsv, components.tsv, families.tsv", ["cluster table"], "the cluster calls and their member genes"),
    ("tables/cluster_edges.tsv; components", ["cluster table", "positional pairs between clusters"], "without pairs every cluster is a component of one, state 'positional pairs not given'"),
    ("tables/tree_groups.tsv, tree_group_membership.tsv, group_presence_absence.* (tree-group rows)", ["tree-group tables (gfcgraph B4)"], "classes without them get orthogroup rows and the state 'no tree group of record for this class'"),
    ("T = M + U + D + R per component", ["hogweave tables (locus_membership)"], "state 'not assessed: no hogweave tables for this class'"),
    ("tables/orthogroups.tsv, orthogroup_membership.tsv, orthogroup_x_haplotype_counts.tsv", ["OrthoFinder Orthogroups.tsv"], ""),
    ("tables/orthogroup_x_species_counts.tsv", ["species count table (CAFE input)"], "or counted from Orthogroups.tsv when the count table is not given"),
    ("orthogroup_clusters_all/ (clusters of every orthogroup)", ["OrthoFinder Orthogroups.tsv", "annotation GFF3"], "command from-orthofinder"),
    ("tables/hogweave_features.*.gff3, hogweave_clusters.bed, clusters.bed, copies.bed", ["cluster table"], "no genome FASTA needed (sequence-region lines need the genome index or the GFF3)"),
    ("cluster.gff3, annotation/<haplotype>.hogweave.gff3, members.bed", ["annotation GFF3"], ""),
    ("cluster_region.fna, members.genomic_loci.fna, sequences/clusters.regions.fna", ["genome FASTA"], ""),
    ("members.protein.faa, members.cds.fna, sequences/all_copies.*", ["annotation GFF3", "genome FASTA"], "CDS cut from the genome by the GFF3 and translated; a supplied protein / CDS FASTA is not read by this version"),
    ("tables/copy_annotation.tsv, cluster_annotation.tsv", ["annotation GFF3"], "domain columns need the functional annotation table"),
    ("copy_annotation: InterPro / Pfam columns", ["functional annotation table"], ""),
    ("families/<family>/trees/ (tree files, tip tables, tree pages), tree_tips.tsv, tree_excerpt.nwk, groups/<group>.faa", ["gene trees", "tree-group tables (gfcgraph B4)"], ""),
    ("locus_map pages per component", ["locus-map pages (fc10 renderer)"], "state 'locus map not rendered'"),
    ("tables/genespace_positional_pairs.tsv; counterpart windows", ["one-to-one neighbour pairs"], ""),
    ("cluster card figure per cluster", ["cluster table"], "always made"),
    ("families/<family>/population/", ["per-fish layers"], "optional; only the TRIM16-like locus has one today (not exported by this version)"),
]


def load_paths(paths_file=None):
    f = paths_file or PATHS_FILE
    if not os.path.exists(f):
        raise SystemExit(f"paths file not found: {f} (it names the inputs; see hogweave_export_paths.json in the lane)")
    P = U.read_json(f)
    here = os.path.dirname(os.path.abspath(f))
    P = json.loads(json.dumps(P).replace("{HERE}", json.dumps(here)[1:-1]))          # {HERE} = folder of the paths file (portable fixtures)

    def res(v):
        if isinstance(v, str):
            v = v.replace("{WL}", P["WL"]).replace("{DATA}", P["DATA"])
            if "*" in v:
                n = U.newest(v)
                return n or v
            return v
        if isinstance(v, dict):
            return {k: res(x) for k, x in v.items()}
        if isinstance(v, list):
            return [res(x) for x in v]
        return v
    Q = {k: res(v) for k, v in P.items() if k not in ("WL", "DATA")}
    Q["WL"], Q["DATA"], Q["paths_file"] = P["WL"], P["DATA"], f
    U.CACHE_DIR = Q.get("cache_dir", "")
    return Q


def exists(p):
    return bool(p) and "*" not in p and os.path.exists(p)


def inputs_found(P, run):
    """{input name: (found yes/no, what)} for one run entry"""
    g = P.get("genomes", {})
    cat = run.get("catalogue") or {}
    units = run.get("units", [])
    haps = [h for h in ("Gar", "Mac") if h in g]
    out = {}
    out["cluster table"] = (exists(cat.get("cluster_table")) or any(exists(u.get("hogweave_dir")) for u in units), cat.get("cluster_table") or "; ".join(u.get("hogweave_dir", "") for u in units))
    out["positional pairs between clusters"] = (exists(cat.get("cluster_pairs")) or any(exists(u.get("hogweave_dir")) for u in units), cat.get("cluster_pairs", "") or "hogweave cluster_network_edges")
    out["tree-group tables (gfcgraph B4)"] = (any(exists(u.get("b4_dir")) for u in units), "; ".join(u.get("b4_dir", "") for u in units))
    out["hogweave tables (locus_membership)"] = (any(exists(u.get("hogweave_dir")) for u in units), "; ".join(u.get("hogweave_dir", "") for u in units))
    out["OrthoFinder Orthogroups.tsv"] = (exists(P.get("orthofinder", {}).get("orthogroups")), P.get("orthofinder", {}).get("orthogroups", ""))
    out["species count table (CAFE input)"] = (exists(P.get("cafe_family_table")), P.get("cafe_family_table", ""))
    out["annotation GFF3"] = (bool(haps) and all(exists(g[h].get("gff3")) for h in haps), "; ".join(g[h].get("gff3", "") for h in haps))
    out["genome FASTA"] = (bool(haps) and all(exists(g[h].get("fasta")) for h in haps), "; ".join(g[h].get("fasta", "") for h in haps))
    out["functional annotation table"] = (bool(haps) and all(exists(g[h].get("functional")) for h in haps), "; ".join(g[h].get("functional", "") for h in haps))
    out["gene trees"] = (any(exists(u.get("tree_files_dir")) for u in units), "; ".join(u.get("tree_files_dir", "") for u in units))
    out["locus-map pages (fc10 renderer)"] = (any(exists(u.get("locus_index")) for u in units) or exists(cat.get("locus_index")), "")
    out["one-to-one neighbour pairs"] = (exists(P.get("positional_pairs")), P.get("positional_pairs", ""))
    out["per-fish layers"] = (False, "not an input of this version")
    return out


def plan_outputs(found):
    rows = []
    for out, needs, note in OUTPUT_RULES:
        miss = [n for n in needs if not found.get(n, (False, ""))[0]]
        rows.append(dict(output=out, needs="; ".join(needs), produced="no" if miss else "yes", missing_input="; ".join(miss) if miss else "none", note=note or "none"))
    return rows

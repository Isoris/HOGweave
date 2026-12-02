"""U10: list of joint-library entries whose hits lie over member genes of gene-family clusters, for the TE library filter.
Reads (streaming) the additions table cluster_te_units.tsv of one run (rows 'overlaps a member gene') and the protein-coding
GFF of the run's config (CDS of the member genes; CDS -> mRNA -> gene through Parent). Per entry: hits, bp over member gene
bodies, bp over member CDS, clusters and families hit. No TE number is derived here; the table is an input for the filter.
usage (from code\\):  python -B tools\\te_entries_over_members.py --run run_L24_gap500kb_record [--add ..\\RESULTS\\additions_fix_2026-12-01] [--big D:\\...]"""
import argparse
import bisect
import gzip
import json
import os
import re
from collections import defaultdict

ap = argparse.ArgumentParser()
ap.add_argument("--run", required=True)
ap.add_argument("--add", default=r"F:\data\_WL_GFC_SD_closure_2026-11-29\L21_FC09_cluster_architecture\RESULTS\additions_fix_2026-12-01")
ap.add_argument("--big", default=r"D:\_WL_GFC_SD_closure_2026-11-29_data\L21_additions_fix_2026-12-01")
a = ap.parse_args()
RES = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L21_FC09_cluster_architecture\RESULTS"
cfg = json.load(open(os.path.join(RES, a.run, "cluster_architecture_config_used.json"), encoding="utf-8"))["config"]

# ---- member genes of the clusters (gene id -> cluster, family) from the path table
member = {}
with open(os.path.join(RES, a.run, "cluster_gene_path.tsv"), encoding="utf-8") as fh:
    head = None
    for line in fh:
        if line.startswith("#"):
            continue
        c = line.rstrip("\n").split("\t")
        if head is None:
            head = {k: i for i, k in enumerate(c)}
            continue
        if c[head["is_core"]] == "True":
            member[(c[head["haplotype"]], c[head["gene_id"]])] = (c[head["cluster_id"]], c[head["family_id"]], c[head["chrom"]])

# ---- CDS intervals of the member genes
ATTR = re.compile(r"(\w+)=([^;]+)")
cds = defaultdict(list)                     # (hap, gene) -> [(start0, end)]
n_gene_cds = 0
for hap, g in cfg["genes"].items():
    tx = {}
    for p in g["gff"]:
        op = gzip.open if p.endswith(".gz") else open
        with op(p, "rt", encoding="utf-8") as fh:
            for line in fh:
                if line[0] == "#":
                    continue
                c = line.split("\t", 9)
                if len(c) < 9:
                    continue
                if c[2] == "mRNA":
                    at = dict(ATTR.findall(c[8]))
                    gid = at.get("Parent", "").replace("gene-", "", 1)
                    if (hap, gid) in member:
                        tx[at.get("ID", "")] = gid
                elif c[2] == "CDS":
                    m = re.search(r"Parent=([^;\s]+)", c[8])
                    if m and m.group(1) in tx:
                        cds[(hap, tx[m.group(1)])].append((int(c[3]) - 1, int(c[4])))
for k in cds:
    iv = sorted(cds[k])
    mg = []
    for s, e in iv:
        if mg and s <= mg[-1][1]:
            mg[-1][1] = max(mg[-1][1], e)
        else:
            mg.append([s, e])
    cds[k] = mg
n_gene_cds = len(cds)


def cov(mg, s, e):
    t = 0
    i = max(0, bisect.bisect_right([m[0] for m in mg], s) - 1)
    while i < len(mg) and mg[i][0] < e:
        t += max(0, min(e, mg[i][1]) - max(s, mg[i][0]))
        i += 1
    return t


hap_of = {}
with open(os.path.join(RES, a.run, "cluster_architecture_qc_clusters.tsv"), encoding="utf-8") as fh:
    head = None
    for line in fh:
        if line.startswith("#"):
            continue
        c = line.rstrip("\n").split("\t")
        if head is None:
            head = {k: i for i, k in enumerate(c)}
            continue
        hap_of[c[head["cluster_id"]]] = (c[head["hap"]], c[head["family_id"]])

E = defaultdict(lambda: dict(hits=0, bp_gene=0, bp_cds=0, clusters=set(), families=set()))
with open(os.path.join(a.big, a.run, "cluster_te_units.tsv"), encoding="utf-8") as fh:
    for line in fh:
        if line.startswith("#") or line.startswith("cluster_id"):
            continue
        c = line.rstrip("\n").split("\t")
        if not c[7].startswith("overlaps a member"):
            continue
        hap, fam = hap_of[c[0]]
        s, e = int(c[2]), int(c[3])
        r = E[c[5]]
        r["hits"] += 1
        r["bp_gene"] += e - s          # hit length (the hit overlaps the member gene; it can extend past it)
        mg = cds.get((hap, c[8]))
        if mg:
            r["bp_cds"] += cov(mg, s, e)
        r["clusters"].add(c[0])
        r["families"].add(fam)
out = os.path.join(a.add, a.run, "te_library_entries_over_member_genes.tsv")
tot_cds = sum(r["bp_cds"] for r in E.values())
with open(out, "w", encoding="utf-8", newline="\n") as fh:
    fh.write(f"# U10: joint-library entries (D:\\_WL25_L03_TE_joint_hits_2026-12-01) whose hits (>= 100 bp) overlap member genes of the clusters of {a.run}; INPUT FOR THE LIBRARY FILTER, not a TE result\n")
    fh.write(f"# bp_over_member_cds = hit bp inside annotated CDS of the member gene (CDS found for {n_gene_cds} of {len(member)} member genes); hit_bp = summed hit length (a hit can extend past the gene)\n")
    fh.write("# candidate_gene_family_entry = >= 1,000 bp over member CDS and >= half of those bp in <= 2 families: an entry built from gene-family sequence (PROPOSAL rule; to be checked by the TE lane)\n")
    fh.write("te_entry\thits_over_member_genes\thit_bp\tbp_over_member_cds\tshare_of_all_cds_bp\tn_clusters\tn_families\tfamilies\tcandidate_gene_family_entry\n")
    for k, r in sorted(E.items(), key=lambda t: -t[1]["bp_cds"]):
        fam = sorted(r["families"])
        cand = r["bp_cds"] >= 1000 and len(fam) <= 2
        fh.write(f"{k}\t{r['hits']}\t{r['bp_gene']}\t{r['bp_cds']}\t{(r['bp_cds'] / tot_cds if tot_cds else 0):.5f}\t{len(r['clusters'])}\t{len(fam)}\t{';'.join(fam[:12])}\t{cand}\n")
print(len(E), "entries; member genes with CDS", n_gene_cds, "of", len(member), "; candidate entries", sum(1 for r in E.values() if r["bp_cds"] >= 1000 and len(r["families"]) <= 2))
print(out)

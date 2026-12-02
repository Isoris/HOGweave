"""L14 step 04 (2026-11-29): candidate boundary inputs for the coding worker (TABLE ONLY, no membership decision).
Rows = Gar / Mac LiftOn genes of the additional candidate families named by the author's Q5:
  TRIM side : GFC036 (trim39-like), GFC056 (trim35-like), GFC094 (tripartite motif-containing 75-like)  [W33 genome-wide membership, name + orthogroup rule M046]
              A9_TRIM, A17_TRIM inversion-chapter local tree tip sets (Gar / Mac tips of tip_set.tsv; in_tree from tree.treefile)
  CTL side  : GFC029 (macrophage mannose receptor), GFC048 (lactose-binding lectin l-2-like)                [W33 genome-wide membership]
Per gene: coordinates, description, run-1 17-species orthogroup(s), run-1 protein id(s) (og_lookup chain), whether it is already a copy of the
W33 unit tables of L13 (TRIM16_CTL_GROUPS: unit GFC007 / GFC003), whether it is a leaf of the build-1 tree of its own label, Pfam + InterPro accessions
(locus union, analysis_immune_cluster_definition/out/locus_domains.tsv.gz = InterProScan 5.78-109.0 genome-wide run + 5.59 rescue / patch), domain flags
with the accession sets written in the header, and coiled-coil (COILS rows) from the raw InterProScan 5.78 TSVs of both haplotypes (streamed, read only).
Output: ../RESULTS/CANDIDATE_FAMILY_INPUTS_2026-11-29.tsv (+ coils cache ../RESULTS/_coils_cache_2026-11-29.tsv)
usage: python l14_04_candidate_family_inputs.py"""
import os, sys, re, csv, gzip
import pandas as pd
sys.path.insert(0, r"F:\data\manuscript_ready\_repetitive\analysis_array_catalogue_lifton\code")
from og_lookup import og_of_gene
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, "..", "RESULTS")
sys.path.insert(0, HERE)
from l14_lib import parse_newick, leaves
W33 = r"F:\data\manuscript_ready\_worklines_2026-11-26\W33_family_graph_resolutions\work"
B1 = "F:/data/gene_trees_loci_2026-10-30/families"
INV = r"F:\data\manuscript_ready\_inv_functional_NLR\figures\family_trees_v1"
L13 = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L13_orthogroup_HOG_inputs_inventory\RESULTS\TRIM16_CTL_GROUPS_2026-11-29.tsv"
IPR_RAW = {"Gar": r"F:\data\fClaHyb_func_annotation_v1.0\fClaHyb_Gar\fClaHyb_Gar_interpro\fClaHyb_Gar.genomewide.proteins.interproscan.tsv",
           "Mac": r"F:\data\fClaHyb_func_annotation_v1.0\fClaHyb_Mac\fClaHyb_Mac_interpro\fClaHyb_Mac.genomewide.proteins.interproscan.tsv"}
LABELS = {"GFC036": ("TRIM", "ubiquitin_protein_ligase_trim39_like"), "GFC056": ("TRIM", "ubiquitin_protein_ligase_trim35_like"),
          "GFC094": ("TRIM", "tripartite_motif_containing_75_like"), "GFC029": ("CTL", "macrophage_mannose_receptor"),
          "GFC048": ("CTL", "lactose_binding_lectin_l_2_like")}
DOM = {  # flag: (Pfam set, InterPro set)
    "RING": ({"PF00097", "PF13445", "PF15227", "PF13923", "PF13920", "PF13639", "PF14634"}, {"IPR001841", "IPR017907", "IPR018957", "IPR027370"}),
    "Bbox": ({"PF00643"}, {"IPR000315"}),
    "PRY": ({"PF13765"}, {"IPR006574"}),
    "SPRY": ({"PF00622"}, {"IPR003877", "IPR001870", "IPR043136"}),
    "CTLD": ({"PF00059"}, {"IPR001304", "IPR016186", "IPR016187", "IPR018378"}),
}

ga = pd.read_csv(f"{W33}/genes_all.tsv", sep="\t", comment="#", dtype=str, keep_default_na=False)
ga = ga.drop_duplicates(["hap", "gid"]).set_index(["hap", "gid"])
mg = pd.read_csv(f"{W33}/membership_genome.tsv", sep="\t", comment="#", dtype=str, keep_default_na=False)
u2 = pd.read_csv(f"{W33}/membership_catalogue_u2.tsv", sep="\t", comment="#", dtype=str, keep_default_na=False)
u2k = set(zip(u2.gfc_id, u2.hap, u2.gid))
OG = og_of_gene(); pid = {h: OG[h].dropna(subset=["gid"]).groupby("gid").p.agg(lambda s: ";".join(sorted(set(s)))).to_dict() for h in OG}
dom = pd.read_csv(r"F:\data\manuscript_ready\_repetitive\analysis_immune_cluster_definition\out\locus_domains.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
dom["gid"] = dom.gene_rec.str.replace("^gene-", "", regex=True)
domk = {(r.species, r.gid): (r.pfam, r.ipr, r.ipr_src) for r in dom.itertuples()}
l13 = pd.read_csv(L13, sep="\t", dtype=str, keep_default_na=False)
l13k = {}
for r in l13.itertuples():
    l13k.setdefault((r.hap, r.copy_id), []).append(("TRIM unit GFC007" if r.unit.startswith("TRIM") else "CTL unit GFC003") + f" ({r.copy_kind})")

def tree_leaf_p(slug):
    p = f"{B1}/{slug}/{slug}.treefile"
    if not os.path.exists(p):
        return set()
    return {x.split("|")[1] for x in leaves(parse_newick(open(p).read()))}

rows = []
for gfc, (side, slug) in LABELS.items():
    lp = tree_leaf_p(slug)
    for r in mg[mg.gfc_id == gfc].itertuples():
        ps = pid.get(r.hap, {}).get(r.gid, "")
        rows.append(dict(candidate_set=gfc, candidate_label=r.fam, side=side, hap=r.hap, gid=r.gid, chrom=r.chrom, start=r.start, end=r.end,
                         membership_rule=r.rule, in_catalogue_U2_largest_cluster=(gfc, r.hap, r.gid) in u2k, cluster_id=r.cluster_id,
                         run1_protein=ps, in_build1_tree_of_label=bool(ps) and any(p in lp for p in ps.split(";")), build1_tree_slug=slug))
for loc in ("A9_TRIM", "A17_TRIM"):
    ts = pd.read_csv(f"{INV}/{loc}/tip_set.tsv", sep="\t", dtype=str, keep_default_na=False)
    tl = set(leaves(parse_newick(open(f"{INV}/{loc}/work/tree.treefile").read())))
    for r in ts.itertuples():
        if r.sp not in ("Gar", "Mac"):
            continue
        g = r.gene; rec = ga.loc[(r.sp, g)] if (r.sp, g) in ga.index else None
        rows.append(dict(candidate_set=loc, candidate_label=f"inversion-chapter local TRIM tree {loc}", side="TRIM", hap=r.sp, gid=g,
                         chrom=rec["chrom"] if rec is not None else "", start=rec["start"] if rec is not None else "", end=rec["end"] if rec is not None else "",
                         membership_rule="tip_set.tsv of the local tree (Gar cluster genes + Mac members of the same 17-sp orthogroups, see family_trees_v1 README)",
                         in_catalogue_U2_largest_cluster="", cluster_id="", run1_protein=r.p, in_build1_tree_of_label=r.tip in tl,
                         build1_tree_slug=f"{loc} local tree (in_build1_tree_of_label = tip kept in tree.treefile)"))
T = pd.DataFrame(rows)

# coiled-coil (COILS) from the raw InterProScan TSVs, streamed once per haplotype, cached
cache = os.path.join(RES, "_coils_cache_2026-11-29.tsv")
want = {h: set(T[T.hap == h].gid) for h in ("Gar", "Mac")}
if os.path.exists(cache):
    cc = pd.read_csv(cache, sep="\t", dtype=str, keep_default_na=False)
else:
    out = []
    rx = re.compile(r"^(Gar|Mac)_(.+?)_((?:XM|NM|XR|NR)_\d+\.\d+.*)$")
    for h, p in IPR_RAW.items():
        seen = {}; coil = {}
        with open(p, encoding="utf-8", errors="replace") as f:
            for l in f:
                pr = l.split("\t", 1)[0]
                m = rx.match(pr)
                if not m or m.group(2) not in want[h]:
                    continue
                g = m.group(2); seen[g] = seen.get(g, 0) + 1
                parts = l.split("\t")
                if len(parts) > 7 and parts[3] == "Coils":
                    coil.setdefault(g, []).append(f"{m.group(3)}:{parts[6]}-{parts[7]}")
        for g in want[h]:
            out.append(dict(hap=h, gid=g, ipr_raw_rows=seen.get(g, 0), coils=";".join(coil.get(g, []))))
        print(h, "scanned", len(seen), "of", len(want[h]), "genes with rows", flush=True)
    cc = pd.DataFrame(out); cc.to_csv(cache, sep="\t", index=False)
ck = {(r.hap, r.gid): (int(r.ipr_raw_rows), r.coils) for r in cc.itertuples()}

def flags(h, g):
    pf, ip, src = domk.get((h, g), ("", "", ""))
    P = set(x for x in pf.split(";") if x); I = set(x for x in ip.split(";") if x); d = {"pfam": pf, "interpro": ip, "ipr_source_version": src}
    for k, (ps, iset) in DOM.items():
        d[f"has_{k}"] = bool(P & ps or I & iset)
    n, c = ck.get((h, g), (0, ""))
    d["ipr578_raw_rows"] = n; d["coiled_coil_COILS"] = (c != "") if n else "no rows in raw 5.78 TSV"; d["coils_segments"] = c
    d["domain_evidence_available"] = bool(pf or ip or n)
    return d

D = pd.DataFrame([flags(r.hap, r.gid) for r in T.itertuples()])
T = pd.concat([T.reset_index(drop=True), D], axis=1)
T["desc"] = [ga.loc[(h, g)]["desc"] if (h, g) in ga.index else "" for h, g in zip(T.hap, T.gid)]
T["og_run1_17sp"] = [ga.loc[(h, g)]["og"] if (h, g) in ga.index else "" for h, g in zip(T.hap, T.gid)]
T["in_current_LiftOn_PC_genes_all"] = [(h, g) in ga.index for h, g in zip(T.hap, T.gid)]
T["already_in_L13_unit_table"] = ["; ".join(l13k.get((h, g), [])) for h, g in zip(T.hap, T.gid)]
T["also_candidate_in_sets"] = T.groupby(["hap", "gid"]).candidate_set.transform(lambda s: ";".join(sorted(set(s))))
T["TRIM_architecture_RING_Bbox_PRYSPRY"] = T.has_RING & T.has_Bbox & (T.has_PRY | T.has_SPRY)
cols = ["candidate_set", "candidate_label", "side", "hap", "gid", "desc", "chrom", "start", "end", "in_current_LiftOn_PC_genes_all", "membership_rule",
        "in_catalogue_U2_largest_cluster", "cluster_id", "og_run1_17sp", "run1_protein", "build1_tree_slug", "in_build1_tree_of_label", "already_in_L13_unit_table",
        "also_candidate_in_sets", "pfam", "interpro", "ipr_source_version", "has_RING", "has_Bbox", "has_PRY", "has_SPRY", "TRIM_architecture_RING_Bbox_PRYSPRY",
        "has_CTLD", "coiled_coil_COILS", "coils_segments", "ipr578_raw_rows", "domain_evidence_available"]
hdr = ("# L14 candidate boundary inputs 2026-11-29 (table only; no membership decision). Domain flags = any listed accession in the locus union of "
       "locus_domains.tsv.gz: " + "; ".join(f"{k}: Pfam {sorted(a)} / InterPro {sorted(b)}" for k, (a, b) in DOM.items()) +
       "; coiled_coil_COILS = COILS rows in the raw InterProScan 5.78-109.0 TSV (all transcripts of the gene). Code: code/l14_04_candidate_family_inputs.py\n")
with open(os.path.join(RES, "CANDIDATE_FAMILY_INPUTS_2026-11-29.tsv"), "w", encoding="utf-8", newline="\n") as f:
    f.write(hdr); T[cols].to_csv(f, sep="\t", index=False, lineterminator="\n")
s = T.groupby(["candidate_set", "hap"]).agg(n=("gid", "size"), in_tree=("in_build1_tree_of_label", "sum"), in_unit=("already_in_L13_unit_table", lambda x: (x != "").sum()),
                                           RING=("has_RING", "sum"), Bbox=("has_Bbox", "sum"), PRYSPRY=("TRIM_architecture_RING_Bbox_PRYSPRY", "sum"),
                                           CTLD=("has_CTLD", "sum"), coils=("coiled_coil_COILS", lambda x: (x == True).sum()), nodom=("domain_evidence_available", lambda x: (~x).sum()))
print(s.to_string())
s.to_csv(os.path.join(RES, "_candidate_summary_2026-11-29.tsv"), sep="\t")

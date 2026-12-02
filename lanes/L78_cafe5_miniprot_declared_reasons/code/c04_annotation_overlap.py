"""L78 B2 added check (written after the first b03 output showed that several own proteins can share one best-hit locus when copies
are near-identical, so the best-hit definition of "annotated locus" under-counts annotated loci and over-counts "new" loci in
multi-copy families): coordinate-based annotation overlap for the genomes whose gene coordinates are local:
  Gar / Mac   E5 genes_context tables (LiftOn v1.0, every gene with its orthogroup)
  C. fuscus   GWH GWHBKKP00000000 GFF (maker); GWH sequence ids matched to the panel FASTA (C_fuscus|n) by exact length
A miniprot locus (B2_loci) is "annotated (coordinates)" if it overlaps an annotated gene of the SAME orthogroup; else if it overlaps
a gene of another orthogroup it is "other-orthogroup gene"; else "no annotated gene".
outputs RESULTS\\B_miniprot\\B2_loci_annotation_overlap_2026-12-02.tsv and B2_counts_coordinate_based_2026-12-02.tsv
usage: python c04_annotation_overlap.py   (light; streams the GWH GFF / genome)
"""
import os, re, gzip
import pandas as pd
RES = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L78_cafe5_miniprot_declared_reasons\RESULTS\B_miniprot"
E5 = r"F:\data\Siluriformes_comparative_v1.0\_orthogroup_discovery_2026-10-29\E5_tandem_arrays"
GWH = r"F:\data\Siluriformes_comparative_v1.0\_panel_annotations_2026-10\downloads\GWHBKKP00000000_Cfuscus"
FAI = r"F:\data\Siluriformes_comparative_v1.0\_panel_genomes\genomes\C_fuscus.fa.fai"
IDMAP = r"F:\data\Siluriformes_comparative_v1.0\_panel_annotations_2026-10\orthofinder_inputs_v5_noX\ID_MAP.tsv"
OG = r"D:\_WL_orthofinder_17sp_rerun_2026-12-01\galaxy_of17_v255\orthogroups2.tsv"
L = pd.read_csv(os.path.join(RES, "B2_loci_2026-12-02.tsv"), sep="\t")

genes = {}
for hap in ("Gar", "Mac"):
    g = pd.read_csv(os.path.join(E5, f"genes_context_{hap}.tsv"), sep="\t", usecols=["id", "chrom", "start", "end", "og"])
    g["key"] = "LG" + g.chrom.str.extract(r"LG(\d+)")[0].astype(int).astype(str)
    genes[hap] = g
# C. fuscus: GWH seq lengths -> panel names
lens = {}; name = None; n = 0
with gzip.open(os.path.join(GWH, "GWHBKKP00000000.genome.fasta.gz"), "rt") as f:
    for line in f:
        if line.startswith(">"):
            if name: lens[name] = n
            name = line[1:].split()[0]; n = 0
        else:
            n += len(line.strip())
    if name: lens[name] = n
fai = pd.read_csv(FAI, sep="\t", header=None, usecols=[0, 1], names=["panel", "len"])
bylen = {}
for k, v in lens.items(): bylen.setdefault(v, []).append(k)
p2g = {r.panel: bylen[r.len][0] for r in fai.itertuples() if r.len in bylen and len(bylen[r.len]) == 1}
print("C. fuscus panel sequences matched to GWH ids by length:", len(p2g), "of", len(fai))
idm = pd.read_csv(IDMAP, sep="\t", usecols=["species", "id_v4", "default_id"])
idm = idm[idm.species == "Clarias_fuscus"]
idm["gene"] = idm.default_id.str.replace(r"^rna-", "gene-", regex=True).str.replace(r"\.\d+$", "", regex=True)
og = pd.read_csv(OG, sep="\t", usecols=["Orthogroup", "Clarias_fuscus"], dtype=str).fillna("")
o2 = {}
for r in og.itertuples():
    for gid in [x.strip() for x in r.Clarias_fuscus.split(",") if x.strip()]:
        o2[gid] = r.Orthogroup
idm["og"] = idm.id_v4.map(o2)
gene_og = dict(zip(idm.gene, idm.og))
rows = []
with gzip.open(os.path.join(GWH, "GWHBKKP00000000.gff.gz"), "rt") as f:
    for line in f:
        if line.startswith("#"): continue
        c = line.split("\t")
        if len(c) > 8 and c[2] == "gene":
            gid = re.search(r"ID=([^;]+)", c[8]).group(1)
            rows.append((c[0], int(c[3]), int(c[4]), gid, gene_og.get(gid, "")))
fg = pd.DataFrame(rows, columns=["chrom", "start", "end", "id", "og"])
g2p = {v: k for k, v in p2g.items()}
fg["key"] = fg.chrom.map(g2p)
genes["C_fuscus"] = fg

def key_of(genome, target):
    if genome in ("Gar", "Mac"):
        m = re.search(r"LG_?(\d+)", str(target)); return "LG" + str(int(m.group(1))) if m else None
    return target

out = []
for r in L.itertuples():
    st = "not checked (no local coordinates)"; ov_same = ov_other = ""
    if r.genome in genes:
        g = genes[r.genome]; k = key_of(r.genome, r.target)
        gg = g[(g.key == k) & (g.start <= r.end) & (g.end >= r.start)]
        same = gg[gg.og == r.orthogroup]; other = gg[(gg.og != r.orthogroup)]
        ov_same = ";".join(same.id); ov_other = ";".join(other.id + ":" + other.og.fillna("").astype(str))
        st = "annotated (coordinates)" if len(same) else ("other-orthogroup gene" if len(other) else "no annotated gene")
    out.append(dict(genome=r.genome, orthogroup=r.orthogroup, locus=r.locus, target=r.target, start=r.start, end=r.end, intact=r.intact,
                    best_identity=r.best_identity, span_kb=r.span_kb, coord_state=st, same_og_genes=ov_same, n_same_og_genes=len(ov_same.split(";")) if ov_same else 0,
                    other_genes=ov_other))
O = pd.DataFrame(out)
O.to_csv(os.path.join(RES, "B2_loci_annotation_overlap_2026-12-02.tsv"), sep="\t", index=False, lineterminator="\n")
S = O[O.genome.isin(genes)].groupby(["genome", "orthogroup"]).apply(lambda x: pd.Series(dict(
    loci=len(x), loci_intact=int(x.intact.sum()),
    annotated_coord=int((x.coord_state == "annotated (coordinates)").sum()),
    annotated_coord_genes=int(x.n_same_og_genes.sum()),
    loci_with_ge2_same_og_genes=int((x.n_same_og_genes >= 2).sum()),
    other_og_gene=int((x.coord_state == "other-orthogroup gene").sum()),
    no_gene=int((x.coord_state == "no annotated gene").sum()),
    no_gene_intact=int(((x.coord_state == "no annotated gene") & x.intact).sum())))).reset_index()
S.to_csv(os.path.join(RES, "B2_counts_coordinate_based_2026-12-02.tsv"), sep="\t", index=False, lineterminator="\n")
pd.set_option("display.width", 250)
print(S.to_string())

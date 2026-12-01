"""Writes the synthetic fixture of gfcgraph into fixtures/synth/ (deterministic; no random numbers, no real data).
Run once; the written files are the frozen fixture. Cases are named POS- (must be merged / kept / found) and NEG- (must not).

Haplotype Gar: chromosomes G1, G2. Haplotype Mac: chromosomes M1, M2.
Family alpha = labels GFCX01 (broad), GFCX02 (alias of GFCX01), GFCX03 (nested in GFCX01), unit FUX01. Family beta = GFCX04, unit FUX04.

 G1  gA1  1000-2000 +   POS-isoforms: 2 LiftOn isoforms + 2 BRAKER3 isoforms + 1 miniprot alignment = ONE copy
     gB1  2300-2800 +   beta member inside the alpha cluster (context for alpha; alpha copies are context for beta)
     gA2  3000-4000 +   NEG-adjacent-paralogues: gA2 and gA3 are joined by one fused BRAKER3 model (b2) and each has a
     gA3  5000-6000 +     full-length miniprot alignment of the same protein -> must stay TWO copies, flagged
     gB2  4200-4800 +, gB3 6100-6400 +   beta members
     gC1  6500-7200 -   context gene (no family)
     MPf1 8000-8400 + protA 1-150, MPf2 8900-9300 + protA 151-300   POS-split-fragments -> ONE unannotated copy
 G2  gA4  50000-51000 +     POS-dispersed member (alone on another chromosome)
     gX1  50200-50800 -     NEG-antisense gene overlapping gA4 -> separate copy
     b3   300000-301000 +   BRAKER3 model without LiftOn -> copy of class "de novo model only"
     gA5, gA6, gA7  900000-905000   second alpha cluster: POS-distinct-loci-same-HOG (with the G1 cluster)
     MPpart 900100-900400   partial alignment inside gA5 -> linked evidence (contained_fragment), no new copy
     gA8  2010000-2011000   POS-excluded (inside the BED interval G2:2000000-2100000)
     gA9  2099500-2100500   POS-excluded (partial overlap)
     gA10 2100600-2101600   NEG-excluded (just outside)
 M1  mA1, mA2, mA3 cluster; candidate row 7000-7600 (unannotated, one route); candidate row on mA1 (must not make a second copy)
 M2  mA4 100000 single; mA5 + mA6 at 900000 (two members: below the minimum of the baseline rule)
"""
import json, os

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "synth")
os.makedirs(OUT, exist_ok=True)


def w(name, text):
    with open(os.path.join(OUT, name), "w", encoding="utf-8", newline="\n") as f:
        f.write(text)


def tsv(name, header, rows):
    w(name, "\t".join(header) + "\n" + "".join("\t".join(str(x) for x in r) + "\n" for r in rows))


def gff(name, src, genes):
    """genes: (chrom, gene id, strand, [(transcript id, [(cds start, cds end), ...]), ...], description)"""
    L = ["##gff-version 3"]
    for chrom, gid, strand, txs, desc in genes:
        s = min(c[0] for _, cds in txs for c in cds); e = max(c[1] for _, cds in txs for c in cds)
        L.append(f"{chrom}\t{src}\tgene\t{s}\t{e}\t.\t{strand}\t.\tID=gene-{gid};description={desc};gene_biotype=protein_coding")
        for tid, cds in txs:
            L.append(f"{chrom}\t{src}\tmRNA\t{min(c[0] for c in cds)}\t{max(c[1] for c in cds)}\t.\t{strand}\t.\tID=rna-{tid};Parent=gene-{gid};mutation=synonymous")
            for i, (a, b) in enumerate(cds):
                L.append(f"{chrom}\t{src}\tCDS\t{a}\t{b}\t.\t{strand}\t0\tID=cds-{tid}-{i};Parent=rna-{tid}")
    w(name, "\n".join(L) + "\n")


def one(chrom, gid, s, e, strand="+", desc="alpha"):
    return (chrom, gid, strand, [(gid + ".t1", [(s, e)])], desc)


gar_lifton = [
    ("G1", "gA1", "+", [("gA1.t1", [(1000, 1400), (1600, 2000)]), ("gA1.t2", [(1000, 1400), (1600, 1800)])], "alpha"),
    one("G1", "gB1", 2300, 2800, desc="beta"), one("G1", "gA2", 3000, 4000), one("G1", "gB2", 4200, 4800, desc="beta"),
    one("G1", "gA3", 5000, 6000), one("G1", "gB3", 6100, 6400, desc="beta"), one("G1", "gC1", 6500, 7200, "-", "context gene"),
    one("G2", "gA4", 50000, 51000), one("G2", "gX1", 50200, 50800, "-", "antisense gene"),
    one("G2", "gA5", 900000, 901000), one("G2", "gA6", 902000, 903000), one("G2", "gA7", 904000, 905000),
    one("G2", "gA8", 2010000, 2011000), one("G2", "gA9", 2099500, 2100500), one("G2", "gA10", 2100600, 2101600),
]
gff("Gar.lifton.gff3", "LiftOn", gar_lifton)
mac_lifton = [one("M1", "mA1", 1000, 2000), one("M1", "mA2", 3000, 4000), one("M1", "mA3", 5000, 6000),
              one("M2", "mA4", 100000, 101000), one("M2", "mA5", 900000, 901000), one("M2", "mA6", 902000, 903000)]
gff("Mac.lifton.gff3", "LiftOn", mac_lifton)

# BRAKER3 (Gar only: absence of a de novo model must exclude nothing in Mac)
L = ["##gff-version 3"]
for chrom, g, txs in [("G1", "g1", [("g1.t1", [(1000, 1400), (1600, 2000)]), ("g1.t2", [(1000, 1400), (1600, 1900)])]),
                      ("G1", "g2", [("g2.t1", [(3000, 4000), (4050, 4100), (5000, 6000)])]),          # fused model over gA2 + gA3
                      ("G2", "g3", [("g3.t1", [(300000, 301000)])])]:
    s = min(c[0] for _, cds in txs for c in cds); e = max(c[1] for _, cds in txs for c in cds)
    L.append(f"{chrom}\tAUGUSTUS\tgene\t{s}\t{e}\t.\t+\t.\tID={g};")
    for tid, cds in txs:
        L.append(f"{chrom}\tAUGUSTUS\tmRNA\t{min(c[0] for c in cds)}\t{max(c[1] for c in cds)}\t1\t+\t.\tID={tid};Parent={g};")
        for i, (a, b) in enumerate(cds):
            L.append(f"{chrom}\tAUGUSTUS\tCDS\t{a}\t{b}\t1\t+\t0\tID={tid}.CDS{i + 1};Parent={tid};")
w("Gar.braker3.gff3", "\n".join(L) + "\n")

# miniprot (Gar): full-length alignments of protA on gA1, gA2, gA3; two fragments; one partial alignment inside gA5
L = ["##gff-version 3"]
mp = [("MP000001", "G1", [(1000, 1400), (1600, 2000)], 1, 300), ("MP000002", "G1", [(3000, 4000)], 1, 300), ("MP000003", "G1", [(5000, 6000)], 1, 300),
      ("MP000004", "G1", [(8000, 8400)], 1, 150), ("MP000005", "G1", [(8900, 9300)], 151, 300), ("MP000006", "G2", [(900100, 900400)], 1, 100)]
for mid, chrom, cds, ts, te in mp:
    s, e = cds[0][0], cds[-1][1]
    L.append(f"##PAF\tprotA\t300\t{ts - 1}\t{te}\t+\t{chrom}\t5000000\t{s - 1}\t{e}\t{e - s}\t{e - s + 1}\t0\tAS:i:100")
    L.append(f"{chrom}\tminiprot\tmRNA\t{s}\t{e}\t100\t+\t.\tID={mid};Rank=1;Identity=0.9500;Positive=0.9700;Target=protA {ts} {te}")
    for a, b in cds:
        L.append(f"{chrom}\tminiprot\tCDS\t{a}\t{b}\t100\t+\t0\tParent={mid};Rank=1;Identity=0.9500;Target=protA {ts} {te}")
w("Gar.miniprot.gff3", "\n".join(L) + "\n")

# candidate rows in the layout of W38_members_final (subset of its columns)
tsv("candidates.tsv", ["label", "gfc_id", "hap", "chrom", "start", "end", "copy_class", "gene_ids", "routes", "n_routes", "orf_status", "W33_copy_id"], [
    ("alpha", "GFCX01", "Gar", "G1", 8000, 9300, "unannotated candidate", "", "Rc+Re", 2, "partial", "unannot:G1:8000-9300"),
    ("alpha", "GFCX01", "Mac", "M1", 1000, 2000, "annotated protein-coding", "mA1", "Ra+Rb", 2, "intact ORF", "Mac:mA1"),
    ("alpha", "GFCX01", "Mac", "M1", 7000, 7600, "unannotated candidate", "", "Rc", 1, "undetermined", "unannot:M1:7000-7600"),
])

w("exclusion.bed", "# fixture exclusion BED, 0-based half-open\nG2\t1999999\t2100000\tFIX_G2_duplicate_interval\n")

tsv("labels.tsv", ["gfc_id", "family_label", "family_unit", "family_unit_label"], [
    ("GFCX01", "alpha", "FUX01", "alpha"), ("GFCX02", "alpha-like", "FUX01", "alpha"), ("GFCX03", "alpha subtype", "FUX01", "alpha"), ("GFCX04", "beta", "FUX04", "beta")])
tsv("label_relations.tsv", ["label_a", "label_b", "relation", "relation_name"], [("GFCX02", "GFCX01", "A", "redundant alias"), ("GFCX03", "GFCX01", "B", "nested")])

gA = [f"gA{i}" for i in range(1, 11)]; mA = [f"mA{i}" for i in range(1, 7)]
mem = [("GFCX01", "Gar", g, "name hit") for g in gA] + [("GFCX01", "Mac", g, "name hit") for g in mA]
mem += [("GFCX02", "Gar", g, "name hit") for g in gA] + [("GFCX02", "Mac", g, "name hit") for g in mA]
mem += [("GFCX03", h, g, "name hit") for h, g in (("Gar", "gA1"), ("Gar", "gA2"), ("Mac", "mA1"), ("Mac", "mA2"))]
mem += [("GFCX04", "Gar", g, "name hit") for g in ("gB1", "gB2", "gB3")]
mem += [("GFCX01", "Gar", "gZZ", "name hit")]                                  # NEG-unknown id: must go to the unresolved ledger
tsv("membership.tsv", ["gfc_id", "hap", "gid", "rule"], mem)

# orthogroup run "of17" (long layout of W33 genes_all.tsv); gA7 carries two orthogroups (POS-ambiguous mapping)
og = [("Gar", g, "OG0000001") for g in gA if g != "gA7"] + [("Gar", "gA7", "OG0000001;OG0000009")] + [("Mac", g, "OG0000001") for g in mA]
og += [("Gar", g, "OG0000002") for g in ("gB1", "gB2", "gB3")] + [("Gar", "gC1", "OG0000003")]
tsv("genes_og_of17.tsv", ["hap", "gid", "og"], og)
# orthogroup run "gs" (wide OrthoFinder layout). NEG-same-id: OG0000001 here is the beta family.
tsv("Orthogroups_gs.tsv", ["Orthogroup", "fxGar", "fxMac"], [
    ("OG0000001", "fxGar_gB1, fxGar_gB2, fxGar_gB3", ""),
    ("OG0000005", "fxGar_gA1, fxGar_gA2, fxGar_gA3", "fxMac_mA1, fxMac_mA2, fxMac_mA3"),
    ("OG0000006", "fxGar_gA4, fxGar_gA5, fxGar_gA6, fxGar_gA7, fxGar_gA8, fxGar_gA9, fxGar_gA10", "fxMac_mA4, fxMac_mA5, fxMac_mA6"),
    ("OG0000007", "fxGar_gC1", "")])

# imported HOG scheme "DBN8": nested groups, a residual clade, a singleton, an alternative assignment, an assignment without primary
tsv("hog_groups.tsv", ["hog", "parent_hog", "kind", "level", "ancestral_node", "tree_id", "root"], [
    ("OG0000001.1", "OG0000001.N5.0", "hog", "N8", "N8", "tree_OG0000001", "fixture rooting"),
    ("OG0000001.2", "OG0000001.N5.0", "hog", "N8", "N8", "tree_OG0000001", "fixture rooting"),
    ("OG0000001.N5.0", "", "hog", "N5", "N5", "tree_OG0000001", "fixture rooting"),
    ("OG0000001.res", "", "residual_clade", "N8", "N8", "tree_OG0000001", "fixture rooting"),
    ("OG0000001.s1", "", "singleton", "N8", "N8", "tree_OG0000001", "fixture rooting")])
hg = [("Gar", g, "OG0000001.1", "", "") for g in ("gA1", "gA2", "gA5", "gA8")] + [("Mac", g, "OG0000001.1", "", "") for g in ("mA1", "mA2", "mA5")]
hg += [("Gar", "gA6", "OG0000001.1", "0.6", "primary"), ("Gar", "gA6", "OG0000001.2", "0.4", "alternative")]
hg += [("Gar", "gA10", "OG0000001.1", "0.5", ""), ("Gar", "gA10", "OG0000001.2", "0.5", "")]
hg += [("Gar", g, "OG0000001.2", "", "") for g in ("gA3", "gA7")] + [("Mac", "mA3", "OG0000001.2", "", "")]
hg += [("Gar", "gA4", "OG0000001.s1", "", ""), ("Mac", "mA4", "OG0000001.res", "", ""), ("Mac", "mA6", "OG0000001.res", "", "")]
tsv("hog_membership.tsv", ["hap", "gid", "hog", "support", "assignment"], hg)

tsv("blocks.tsv", ["block_id", "hap", "chrom", "start", "end", "kind"], [("BLK1", "Gar", "G1", 2900, 6100, "fixture block")])
tsv("pair_scores.tsv", ["hap_a", "id_a", "hap_b", "id_b", "metric", "k", "value"], [
    ("Gar", "gA1", "Mac", "mA1", "set_jaccard", 4, 0.82), ("Gar", "gA1", "Mac", "mA1", "containment_a_in_b", 4, 0.90),
    ("Gar", "gA1", "Mac", "mZZ", "set_jaccard", 4, 0.10)])
tsv("imported_clusters.tsv", ["group", "hap", "chrom", "start", "end", "cluster_id"], [
    ("GFCX01", "Gar", "G1", 1000, 9300, "GFCX01_Gar_C01"), ("GFCX01", "Gar", "G2", 900000, 905000, "GFCX01_Gar_C02"), ("GFCX01", "Mac", "M1", 1000, 6000, "GFCX01_Mac_C01")])
H = ["evidence_type", "group", "hap_a", "chrom_a", "start_a", "end_a", "hap_b", "chrom_b", "start_b", "end_b", "metric", "value"]
tsv("locus_matches.tsv", H, [
    ("genespace_collinearity", "FUX01", "Gar", "G1", 900, 9400, "Mac", "M1", 900, 7700, "anchors", 5),
    ("dna_anchor", "FUX01", "Gar", "G1", 900, 9400, "Mac", "M1", 900, 7700, "anchors", 3),
    ("hog_composition", "FUX01", "Gar", "G2", 899000, 906000, "Mac", "M1", 900, 7700, "shared_groups", 2),     # NEG: must build no component
    ("dna_anchor", "FUX01", "Gar", "G2", 899000, 906000, "Mac", "M2", 899000, 904000, "anchors", 2),
    ("genespace_collinearity", "FUX01", "Gar", "G2", 2100600, 2101600, "Mac", "M2", 899000, 904000, "anchors", 1),
    ("dna_anchor", "FUX01", "Gar", "G2", 4000000, 4000100, "Mac", "M2", 899000, 904000, "anchors", 1)])            # NEG: no locus there -> unresolved ledger

cfg = {
    "name": "synthetic_fixture", "status": "FIXTURE", "genome_version": "synthetic (no genome)", "universe_freeze_id": "",
    "exclusion_bed": "exclusion.bed",
    "evidence": [
        {"loader": "gff_models", "path": "Gar.lifton.gff3", "hap": "Gar", "source": "lifton", "kind": "gene_model"},
        {"loader": "gff_models", "path": "Mac.lifton.gff3", "hap": "Mac", "source": "lifton", "kind": "gene_model"},
        {"loader": "gff_models", "path": "Gar.braker3.gff3", "hap": "Gar", "source": "braker3", "kind": "de_novo_model"},
        {"loader": "miniprot_gff", "path": "Gar.miniprot.gff3", "hap": "Gar", "source": "miniprot"},
        {"loader": "candidates_tsv", "path": "candidates.tsv", "source": "candidate"}],
    "labels": {"path": "labels.tsv", "columns": {"label_id": "gfc_id", "label_name": "family_label", "family_unit_name": "family_unit_label"}, "source": "fixture units"},
    "label_relations": {"path": "label_relations.tsv", "source": "fixture relations"},
    "memberships": [{"path": "membership.tsv", "columns": {"label_id": "gfc_id", "id": "gid"}, "source": "fixture member table"}],
    "orthogroup_runs": [
        {"run": "of17", "format": "long", "path": "genes_og_of17.tsv", "hap_col": "hap", "id_col": "gid", "group_col": "og"},
        {"run": "gs", "format": "wide", "path": "Orthogroups_gs.tsv", "columns": {"Gar": "fxGar", "Mac": "fxMac"}, "strip_prefix": {"Gar": "fxGar_", "Mac": "fxMac_"}}],
    "og_crosswalks": [["of17", "gs"]],
    "hog_schemes": [{"scheme": "DBN8", "assignments": {"path": "hog_membership.tsv", "columns": {"id": "gid"}}, "groups": {"path": "hog_groups.tsv"},
                     "meta": {"method": "imported fixture groups", "ancestral_node": "N8", "level": "N8", "root": "fixture rooting"}, "source": "fixture HOG table"}],
    "blocks": {"path": "blocks.tsv", "source": "fixture blocks"},
    "pair_scores": [{"edge_type": "seq_similarity", "path": "pair_scores.tsv", "source": "L07_fixture", "method_version": "fixture"}],
    "views": [
        {"name": "units", "family_level": "R1_unit"},
        {"name": "labels", "family_level": "R1_label"},
        {"name": "og_gs", "family_level": "R2:gs"},
        {"name": "hog_dbn8", "family_level": "R3:DBN8", "scope_labels": ["GFCX01"]},
        {"name": "hog_n5", "family_level": "R3:DBN8@N5", "scope_labels": ["GFCX01"]},
        {"name": "alpha_imported", "family_level": "R1_label", "scope_labels": ["GFCX04", "GFCX01"], "locus_source": "imported", "clusters": {"path": "imported_clusters.tsv"}}],
    "locus_matches": [{"view": "units", "path": "locus_matches.tsv", "source": "fixture"}],
    "composition_edges": [{"view": "units", "level": "R3:DBN8"}],
    "components": [{"view": "units", "component_set": "all"}, {"view": "units", "component_set": "dna_only", "evidence_types": ["dna_anchor"]}],
}
w("config.json", json.dumps(cfg, indent=1) + "\n")
print("fixture written to", OUT)

"""Writes the synthetic evidence fixture into fixtures/synth_evidence/ (tables of "historical results" + mapping.json).
It is attached to the graph of fixtures/synth/config.json. Deterministic, no real data. Each row is a POS- or NEG- case:

 phys_copies.tsv     physical organisation per copy: POS- by id (gA1, gA2), POS- by coordinates only (gA4 interval is NEG- one-to-many
                     with the antisense gene gX1), NEG- excluded copy gA8, NEG- unknown id, NEG- id and coordinates disagree
 phys_other.tsv      a second source that gives gA1 another class (POS- conflict kept)
 pairs_seq.tsv       sequence divergence per pair: POS- gA1-gA2, POS- cross-haplotype gA1-mA1, not estimable dS (gA2-gA3),
                     NEG- two transcripts of one copy, NEG- pair with an excluded copy, a 'selection_call' column (NEG- never imported)
 pairs_other.tsv     second source, identity of gA1-gA2 differs by more than the tolerance (POS- conflict kept)
 dup_nodes.tsv       duplication nodes of an imported tree: before the split, within the Gar lineage, a value outside the vocabulary,
                     a duplicated node id
 node_measures.tsv   a measure on a duplication node (POS-) and on a node that was never imported (NEG-)
 population.tsv      SNP density per copy with a 'unique' column: POS- distinguishable (gA1, gA4 = measured zero, gA5 = not estimable),
                     POS- not distinguishable (gA2, gB1) -> reported at the locus; gA6, gA7 have no row (= not measured)
 hog_records.tsv     HOG-level records: POS- by member genes, NEG- id alone, NEG- id names another group, NEG- members in two groups
 og_records.tsv      orthogroup records of the same run checked by member counts: POS- OG0000005, NEG- OG0000006 (counts differ)
 locus_hist.tsv      historical cluster records: POS- by coordinates + group, POS- by member genes, NEG- cluster id alone,
                     NEG- one-to-many (two families at the interval), NEG- interval in the excluded region
"""
import json, os

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "synth_evidence")
os.makedirs(OUT, exist_ok=True)


def tsv(name, header, rows):
    with open(os.path.join(OUT, name), "w", encoding="utf-8", newline="\n") as f:
        f.write("\t".join(header) + "\n" + "".join("\t".join(str(x) for x in r) + "\n" for r in rows))


tsv("phys_copies.tsv", ["hap", "gene", "chrom", "start", "end", "org_class", "MECH_PRIMARY", "n_intervening"], [
    ("Gar", "gene-gA1", "G1", 1000, 2000, "tandem", "MECH_TAND", 0), ("Gar", "gA2", "", "", "", "tandem", "MECH_TAND", 1),
    ("Gar", "", "G2", 900000, 901000, "tandem", "MECH_TAND", 0), ("Gar", "", "G2", 50000, 51000, "dispersed", "MECH_DISP", "NA"),
    ("Gar", "gA8", "G2", 2010000, 2011000, "dispersed", "MECH_DISP", 0), ("Gar", "gZZ", "", "", "", "tandem", "MECH_TAND", 0),
    ("Gar", "gA3", "G1", 3000, 4000, "tandem", "MECH_TAND", 0)])
tsv("phys_other.tsv", ["hap", "gene", "class"], [("Gar", "gA1", "proximal"), ("Gar", "gA2", "tandem")])
tsv("pairs_seq.tsv", ["hap_a", "a", "hap_b", "b", "identity", "dS", "dNdS", "selection_call"], [
    ("Gar", "rna-gA1.t1", "Gar", "rna-gA2.t1", 0.90, 0.10, 0.40, "positive selection"), ("Gar", "gA2", "Gar", "gA3", 0.80, "NA", "NA", ""),
    ("Gar", "gA1", "Mac", "mA1", 0.95, 0.05, 0.20, ""), ("Gar", "gA1.t1", "Gar", "gA1.t2", 1.0, 0.0, "NA", ""),
    ("Gar", "gA1", "Gar", "gA8", 0.70, 0.60, 0.30, "")])
tsv("pairs_other.tsv", ["hap", "gene_a", "gene_b", "pident"], [("Gar", "gA1", "gA2", 0.70), ("Gar", "gA2", "gA3", 0.81)])
tsv("dup_nodes.tsv", ["tree", "node", "category", "support", "leaves"], [
    ("T_alpha", "n1", "pre_split", 95, "gA1;gA3"), ("T_alpha", "n2", "Gar_lineage", 80, "gA1;gA2"), ("T_alpha", "n3", "odd_value", 10, ""),
    ("T_alpha", "n1", "pre_split", 95, "")])
tsv("node_measures.tsv", ["tree", "node", "gar_leaves"], [("T_alpha", "n2", 2), ("T_alpha", "n9", 4)])
tsv("population.tsv", ["hap", "gene", "snp_per_kb", "unique"], [
    ("Gar", "gA1", 2.5, "True"), ("Gar", "gA4", 0, "True"), ("Gar", "gA5", "NA", "True"), ("Gar", "gA2", 4.0, "False"), ("Gar", "gB1", 1.0, "False")])
tsv("hog_records.tsv", ["hog", "hap", "members", "n_markers"], [
    ("OG0000001.1", "Gar", "gA1;gA2", 3), ("OG0000001.1", "Gar", "", 5), ("OG0000001.2", "Gar", "gA1;gA2", 7), ("", "Gar", "gA1;gA3", 9)])
tsv("og_records.tsv", ["orthogroup", "Gar_genes", "Mac_genes", "firm_events_before_split"], [("OG0000005", 3, 3, 2), ("OG0000006", 7, 3, 1)])
tsv("locus_hist.tsv", ["cluster_id", "hap", "chrom", "start", "end", "group", "members", "neighbourhood"], [
    ("X_C01", "Gar", "G1", 900, 9400, "FUX01", "", "conserved"), ("X_C02", "Gar", "", "", "", "", "gA5;gA6", "conserved"),
    ("X_C03", "Gar", "", "", "", "", "", "conserved"), ("X_C04", "Gar", "G1", 900, 9400, "", "", "not conserved"),
    ("X_C05", "Gar", "G2", 2000500, 2050000, "FUX01", "", "conserved")])

copy = {"type": "copy", "hap": "hap", "id": "gene", "chrom": "chrom", "start": "start", "end": "end"}
mapping = {
    "dup_nodes": [{"file": "dup_nodes.tsv", "source_lane": "FIX-D2", "method_label": "fixture reconciliation", "basis": "reconciliation",
                   "tree": "tree", "node": "node", "position": "category",
                   "position_map": {"pre_split": "before_split", "Gar_lineage": "within_Gar_lineage", "Mac_lineage": "within_Mac_lineage"},
                   "support": "support", "keep": ["category"], "members": {"col": "leaves", "hap": {"const": "Gar"}}}],
    "evidence": [
        {"file": "phys_copies.tsv", "source_lane": "FIX-D1", "method_label": "fixture organisation classes", "dimension": "physical_organization",
         "target": copy, "row_key": "gene",
         "measures": [{"column": "org_class", "name": "organization_class", "type": "category"},
                      {"column": "n_intervening", "name": "intervening_genes", "units": "genes"},
                      {"column": "MECH_PRIMARY", "name": "MECH_PRIMARY", "type": "category"}]},
        {"file": "phys_other.tsv", "source_lane": "FIX-O1", "method_label": "fixture relabel", "dimension": "physical_organization",
         "target": {"type": "copy", "hap": "hap", "id": "gene"}, "row_key": "gene",
         "measures": [{"column": "class", "name": "organization_class", "type": "category"}]},
        {"file": "pairs_seq.tsv", "source_lane": "FIX-D1", "method_label": "fixture codon alignment", "dimension": "sequence_divergence",
         "target": {"type": "pair", "a": {"id": "a", "hap": "hap_a"}, "b": {"id": "b", "hap": "hap_b"}},
         "measures": [{"column": "identity", "name": "aa_identity", "units": "fraction", "conflict_tolerance": 0.05},
                      {"column": "dS", "name": "dS", "units": "substitutions per synonymous site"},
                      {"column": "dNdS", "name": "dN_dS", "units": "ratio"},
                      {"column": "selection_call", "name": "selection_call", "type": "category"}]},
        {"file": "pairs_other.tsv", "source_lane": "FIX-V3", "method_label": "fixture protein alignment", "dimension": "sequence_divergence",
         "target": {"type": "pair", "hap": "hap", "a": {"id": "gene_a"}, "b": {"id": "gene_b"}},
         "measures": [{"column": "pident", "name": "aa_identity", "units": "fraction", "conflict_tolerance": 0.05}]},
        {"file": "node_measures.tsv", "source_lane": "FIX-D2", "method_label": "fixture reconciliation", "dimension": "duplication_history",
         "basis": "reconciliation", "target": {"type": "dup_node", "tree": "tree", "node": "node"},
         "measures": [{"column": "gar_leaves", "name": "gar_leaves_below", "units": "genes"}]},
        {"file": "population.tsv", "source_lane": "FIX-V1", "method_label": "fixture SNP density", "dimension": "population_variation",
         "target": {"type": "copy", "hap": "hap", "id": "gene"}, "row_key": "gene", "distinguishable": {"col": "unique"},
         "aggregate_to": {"type": "locus", "view": "units"},
         "measures": [{"column": "snp_per_kb", "name": "snp_per_kb", "units": "SNPs per callable kb"}]},
        {"file": "hog_records.tsv", "source_lane": "FIX-R2", "method_label": "fixture marker count", "dimension": "population_variation",
         "target": {"type": "hog", "scheme": "DBN8", "id": "hog", "hap": "hap", "members": {"col": "members"}},
         "measures": [{"column": "n_markers", "name": "hog_specific_markers", "units": "markers"}]},
        {"file": "og_records.tsv", "source_lane": "FIX-D2", "method_label": "fixture event profile", "dimension": "duplication_history",
         "basis": "reconciliation", "target": {"type": "orthogroup", "run": "gs", "id": "orthogroup", "expect_members": {"Gar": "Gar_genes", "Mac": "Mac_genes"}},
         "row_key": "orthogroup", "measures": [{"column": "firm_events_before_split", "name": "firm_events_before_split", "units": "events"}]},
        {"file": "locus_hist.tsv", "source_lane": "FIX-WL06", "method_label": "fixture sister-genome outcome", "dimension": "physical_organization",
         "target": {"type": "locus", "view": "units", "hap": "hap", "chrom": "chrom", "start": "start", "end": "end", "group": "group", "members": {"col": "members"}},
         "row_key": "cluster_id", "measures": [{"column": "neighbourhood", "name": "neighbourhood_conservation", "type": "category"}]},
    ]}
with open(os.path.join(OUT, "mapping.json"), "w", encoding="utf-8", newline="\n") as f:
    json.dump(mapping, f, indent=1); f.write("\n")
print("evidence fixture written to", OUT)

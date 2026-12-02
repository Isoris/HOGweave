"""Tiny SYNTHETIC fixture for hogweave_export: 2 families, 3 clusters, 2 toy 'haplotypes' of 60 kb. No real data.
  python -B -X utf8 make_fixture.py        (writes tests/fixture_tiny/)
Family FAMA: one cluster on each haplotype, matched (one component). Family FAMB: one cluster on the first haplotype only
(counterpart not placed) and a single member gene on the second haplotype (not in a cluster). Two more FAMB members sit on a second
toy chromosome of the second haplotype (no cluster): mB2 (+ strand) and mB3 (- strand) have a SPLIT coding sequence whose first
CDS segment has phase 1 / phase 2 (a 5'-partial model); expected_proteins.tsv holds their expected translation."""
import os, json, random

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, "fixture_tiny")
COMP = str.maketrans("ACGT", "TGCA")


def main():
    os.makedirs(D, exist_ok=True)
    rnd = random.Random(20261202)
    genes = [  # hap, chrom, gene, start, strand, family, og
        ("Gar", "C_gar_LG01", "gA1", 5001, "+", "FAMA", "OG0000001"), ("Gar", "C_gar_LG01", "gA2", 12001, "-", "FAMA", "OG0000001"), ("Gar", "C_gar_LG01", "gA3", 20001, "+", "FAMA", "OG0000002"),
        ("Gar", "C_gar_LG01", "gX1", 15001, "+", "", "OG0000009"),
        ("Gar", "C_gar_LG01", "gB1", 35001, "+", "FAMB", "OG0000003"), ("Gar", "C_gar_LG01", "gB2", 40001, "+", "FAMB", "OG0000003"), ("Gar", "C_gar_LG01", "gB3", 45001, "-", "FAMB", "OG0000003"),
        ("Mac", "C_mac_LG01", "mA1", 7001, "+", "FAMA", "OG0000001"), ("Mac", "C_mac_LG01", "mA2", 13001, "+", "FAMA", "OG0000001"), ("Mac", "C_mac_LG01", "mA3", 22001, "-", "FAMA", "OG0000002"),
        ("Mac", "C_mac_LG01", "mB1", 41001, "+", "FAMB", "OG0000003")]
    seqs = {c: [rnd.choice("ACGT") for _ in range(60000)] for c in ("C_gar_LG01", "C_mac_LG01")}
    seqs["C_mac_LG02"] = [rnd.choice("ACGT") for _ in range(20000)]
    codon = lambda n: "".join(rnd.choice(["GCT", "GAA", "AAA", "CTG", "TCC", "GGT", "ACC", "GTG"]) for _ in range(n))
    AA = {"GCT": "A", "GAA": "E", "AAA": "K", "CTG": "L", "TCC": "S", "GGT": "G", "ACC": "T", "GTG": "V"}
    tr = lambda s: "".join(AA[s[i:i + 3]] for i in range(0, len(s), 3))
    rc = lambda s: s.translate(COMP)[::-1]
    e1, e2 = codon(33), codon(66)          # mB2, + strand: first CDS = 'G' + 33 codons (phase 1), intron, second CDS = 66 codons + stop (phase 0)
    seqs["C_mac_LG02"][2000:2100] = list("G" + e1); seqs["C_mac_LG02"][2300:2501] = list(e2 + "TAA")
    f1, f2 = codon(33), codon(66)          # mB3, - strand: first CDS (highest coordinates) = 'GC' + 33 codons (phase 2); second CDS = 66 codons + stop
    seqs["C_mac_LG02"][8400:8501] = list(rc("GC" + f1)); seqs["C_mac_LG02"][8000:8201] = list(rc(f2 + "TAA"))
    split = [("mB2", "+", [(2001, 2100, 1), (2301, 2501, 0)], tr(e1 + e2)), ("mB3", "-", [(8401, 8501, 2), (8001, 8201, 0)], tr(f1 + f2))]
    with open(os.path.join(D, "expected_proteins.tsv"), "w", newline="\n") as fh:
        fh.write("copy_id\tprotein\n" + "".join(f"Mac:{g}\t{p}\n" for g, _, _, p in split))
    for hap, ch, g, s, st, fam, og in genes:
        cds = "ATG" + "".join(rnd.choice(["GCT", "GAA", "AAA", "CTG", "TCC", "GGT", "ACC", "GTG"]) for _ in range(98)) + "TAA"          # 300 bp
        if st == "-":
            cds = cds.translate(COMP)[::-1]
        seqs[ch][s - 1:s - 1 + 300] = list(cds)
    for hap, ch in (("Gar", "C_gar_LG01"), ("Mac", "C_mac_LG01")):
        with open(os.path.join(D, f"toy_{hap}.fa"), "w", newline="\n") as fh:
            for c2 in ([ch, "C_mac_LG02"] if hap == "Mac" else [ch]):
                s = "".join(seqs[c2]); fh.write(f">{c2}\n" + "\n".join(s[i:i + 80] for i in range(0, len(s), 80)) + "\n")
        fai = os.path.join(D, f"toy_{hap}.fa.fai")
        if os.path.exists(fai):
            os.remove(fai)
        with open(os.path.join(D, f"toy_{hap}.gff3"), "w", newline="\n") as fh:
            fh.write("##gff-version 3\n")
            for h2, c2, g, s, st, fam, og in sorted([x for x in genes if x[0] == hap], key=lambda x: x[3]):
                e = s + 299
                fh.write(f"{ch}\ttoy\tgene\t{s}\t{e}\t.\t{st}\t.\tID=gene-{g};Name={g};description=toy protein {fam or 'other'};gene_biotype=protein_coding\n")
                fh.write(f"{ch}\ttoy\tmRNA\t{s}\t{e}\t.\t{st}\t.\tID=rna-{g}.1;Parent=gene-{g};product=toy protein {fam or 'other'}\n")
                fh.write(f"{ch}\ttoy\texon\t{s}\t{e}\t.\t{st}\t.\tID=exon-{g}.1;Parent=rna-{g}.1\n")
                fh.write(f"{ch}\ttoy\tCDS\t{s}\t{e}\t.\t{st}\t0\tID=cds-{g}.1;Parent=rna-{g}.1\n")
            if hap == "Mac":
                for g, st, cdss, _ in split:
                    lo, hi = min(c[0] for c in cdss), max(c[1] for c in cdss)
                    fh.write(f"C_mac_LG02\ttoy\tgene\t{lo}\t{hi}\t.\t{st}\t.\tID=gene-{g};Name={g};description=toy protein FAMB, 5'-partial;gene_biotype=protein_coding\n")
                    fh.write(f"C_mac_LG02\ttoy\tmRNA\t{lo}\t{hi}\t.\t{st}\t.\tID=rna-{g}.1;Parent=gene-{g};product=toy protein FAMB, 5'-partial;partial=true\n")
                    for a_, b_, ph in sorted(cdss):
                        fh.write(f"C_mac_LG02\ttoy\texon\t{a_}\t{b_}\t.\t{st}\t.\tID=exon-{g}.{a_};Parent=rna-{g}.1\n")
                        fh.write(f"C_mac_LG02\ttoy\tCDS\t{a_}\t{b_}\t.\t{st}\t{ph}\tID=cds-{g}.1;Parent=rna-{g}.1\n")
    with open(os.path.join(D, "membership.tsv"), "w", newline="\n") as fh:
        fh.write("# toy catalogue membership (synthetic)\ngfc_id\tfam\thap\tgid\tchrom\tstart\tend\tstrand\tog\n")
        for hap, ch, g, s, st, fam, og in genes:
            if fam:
                fh.write(f"{fam}\ttoy family {fam[-1]}\t{hap}\t{g}\t{ch}\t{s}\t{s + 299}\t{st}\t{og}\n")
        for g, st, cdss, _ in split:
            fh.write(f"FAMB\ttoy family B\tMac\t{g}\tC_mac_LG02\t{min(c[0] for c in cdss)}\t{max(c[1] for c in cdss)}\t{st}\tOG0000003\n")
    with open(os.path.join(D, "clusters.tsv"), "w", newline="\n") as fh:
        fh.write("# toy cluster table: gap 500 kb, >= 3 members (synthetic)\ncluster_id\tgfc_id\tfamily\thap\tchrom\tstart\tend\tcopies\tgids\n")
        fh.write("FAMA_Gar_C01\tFAMA\ttoy family A\tGar\tC_gar_LG01\t5001\t20300\t3\tgA1;gA2;gA3\n")
        fh.write("FAMA_Mac_C01\tFAMA\ttoy family A\tMac\tC_mac_LG01\t7001\t22300\t3\tmA1;mA2;mA3\n")
        fh.write("FAMB_Gar_C01\tFAMB\ttoy family B\tGar\tC_gar_LG01\t35001\t45300\t3\tgB1;gB2;gB3\n")
    with open(os.path.join(D, "cluster_pairs.tsv"), "w", newline="\n") as fh:
        fh.write("pair_id\tcluster_a\tcluster_b\tklass\tsupport\tsource_pair\nP1\tFAMA_Gar_C01\tFAMA_Mac_C01\tconcordant counterpart\tTrue\ttoy pair 1\n")
    with open(os.path.join(D, "Orthogroups.tsv"), "w", newline="\n") as fh:
        fh.write("Orthogroup\tToy_gar\tToy_mac\tToy_out\n")
        fh.write("OG0000001\trna-gA1.1, rna-gA2.1\trna-mA1.1, rna-mA2.1\tout_1\nOG0000002\trna-gA3.1\trna-mA3.1\t\nOG0000003\trna-gB1.1, rna-gB2.1, rna-gB3.1\trna-mB1.1, rna-mB2.1, rna-mB3.1\tout_2, out_3\nOG0000009\trna-gX1.1\t\tout_4\n")
    P = {"_note": "paths file of the tiny synthetic fixture; {HERE} = folder of this file", "WL": "{HERE}", "DATA": "{HERE}", "out_root": "{HERE}\\out", "default_run": "TOY_RUN",
         "genomes": {"assembly": "toy assembly (synthetic)",
                     "Gar": {"species": "toy haplotype 1", "fasta": "{HERE}\\toy_Gar.fa", "gff3": "{HERE}\\toy_Gar.gff3", "orthofinder_column": "Toy_gar"},
                     "Mac": {"species": "toy haplotype 2", "fasta": "{HERE}\\toy_Mac.fa", "gff3": "{HERE}\\toy_Mac.gff3", "orthofinder_column": "Toy_mac"}},
         "orthofinder": {"orthogroups": "{HERE}\\Orthogroups.tsv"},
         "runs": {"TOY_RUN": {"kind": "check run, not of record", "rules": {"cluster_rule": "gap 500 kb, minimum 3 members"}, "units": [],
                              "catalogue": {"cluster_table": "{HERE}\\clusters.tsv", "cluster_pairs": "{HERE}\\cluster_pairs.tsv", "membership": "{HERE}\\membership.tsv",
                                            "expected": {"clusters_counted_once": {"Gar": 2, "Mac": 1}, "family_labels_with_a_counted_cluster": 2}}}}}
    json.dump(P, open(os.path.join(D, "toy_paths.json"), "w", encoding="utf-8", newline="\n"), indent=1)
    print("fixture written:", D)


if __name__ == "__main__":
    main()

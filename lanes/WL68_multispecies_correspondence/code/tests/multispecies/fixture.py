"""Planted fixture: 4 species (O outgroup, A and B with genomes and GENESPACE tables, C in the focus clade without them),
one extra gene-model set X known to GENESPACE only. Every planted case has one known state (EXPECTED)."""
import gzip
import json
import os

TREE = "(O:1,((A:1,C:1)N2:1,B:1)N1:1)N0;"

# gene -> (start0, end, strand, has protein, biotype)
GENES = {
    "A": {"a1": (100, 200, "+"), "a2": (300, 400, "+"), "a3": (450, 550, "+"), "a4": (600, 700, "+"), "a5": (800, 900, "-"),
          "a6": (1000, 1100, "+"), "a7": (1200, 1300, "+"), "a8": (1400, 1450, "+"), "a10": (1600, 1700, "+"), "a11": (1800, 1900, "+")},
    "B": {"b1": (100, 200, "+"), "b2": (300, 400, "+"), "b5": (5000, 5100, "+"), "b8": (1400, 1500, "+"), "b9": (1550, 1590, "+"),
          "b10": (1600, 1700, "+"), "b11": (1800, 1900, "+"), "b12": (1950, 1990, "+")},
}
NO_PROTEIN = {"a8"}                      # an ncRNA gene
# HOG at N1 (focus) -> proteins; O is outside N1
N1 = {"N1.HOG0000001": ["A_a1", "B_b1", "C_c1"], "N1.HOG0000002": ["A_a2", "A_a3", "B_b2"], "N1.HOG0000003": ["A_a4", "C_c4"],
      "N1.HOG0000004": ["A_a5", "B_b5"], "N1.HOG0000005": ["A_a6"], "N1.HOG0000006": ["B_b8"], "N1.HOG0000007": ["A_a10", "B_b10"],
      "N1.HOG0000008": ["B_b9"], "N1.HOG0000009": ["A_a11", "B_b11", "C_c11"], "N1.HOG0000010": ["B_b12"]}
N0 = {"N0.HOG0000001": ["O_o1", "A_a1", "B_b1", "C_c1"], "N0.HOG0000002": ["A_a2", "A_a3", "B_b2", "O_o2", "O_o2b"], "N0.HOG0000003": ["A_a4", "C_c4"],
      "N0.HOG0000004": ["A_a5", "B_b5"], "N0.HOG0000005": ["A_a6"], "N0.HOG0000006": ["B_b8"], "N0.HOG0000007": ["A_a10", "B_b10"],
      "N0.HOG0000008": ["B_b9"], "N0.HOG0000009": ["O_o11", "A_a11", "B_b11", "C_c11"], "N0.HOG0000010": ["B_b12"]}
N2 = {"N2.HOG0000001": ["A_a1", "C_c1"], "N2.HOG0000002": ["A_a2", "A_a3"], "N2.HOG0000003": ["A_a4", "C_c4"]}
SPECIES = ["A", "B", "C", "O"]
PROTEINS = {"A": ["a1", "a2", "a3", "a4", "a5", "a6", "a7", "a10", "a11"], "B": ["b1", "b2", "b5", "b8", "b9", "b10", "b11", "b12"],
            "C": ["c1", "c4", "c11", "c99"], "O": ["o1", "o2", "o2b", "o11"]}
# pangenes of the reference frame gsA: (pgID, genome, gene, flag); coordinates from GENES unless given
PG_REF = [(1, "gsA", "a1", "PASS"), (1, "gsB", "b1", "PASS"), (1, "gsX", "x1", "PASS"),
          (2, "gsA", "a2", "PASS"), (2, "gsA", "a3", "array"), (2, "gsB", "b2", "PASS"),
          (3, "gsA", "a4", "PASS"),
          (5, "gsA", "a5", "PASS"), (6, "gsB", "b5", "PASS"),
          (7, "gsA", "a6", "PASS"), (8, "gsA", "a6", "PASS"),
          (9, "gsA", "a7", "PASS"),
          (10, "gsB", "b8", "PASS"),
          (11, "gsA", "a10", "PASS"), (11, "gsB", "b10", "PASS"),
          (12, "gsA", "a11", "PASS"), (12, "gsB", "b11", "PASS"),
          (13, "gsB", "b12", "PASS"), (13, "gsX", "x12", "PASS")]
PG_ALT = [(1, "gsB", "b1", "PASS"), (1, "gsA", "a1", "PASS"), (2, "gsB", "b2", "PASS"), (2, "gsA", "a2", "PASS"), (2, "gsA", "a3", "array"),
          (3, "gsA", "a4", "PASS"), (5, "gsA", "a5", "PASS"), (6, "gsB", "b5", "PASS"), (7, "gsA", "a6", "PASS"), (9, "gsA", "a7", "PASS"),
          (10, "gsB", "b8", "PASS"), (14, "gsB", "b9", "PASS"),
          (15, "gsA", "a10", "PASS"), (16, "gsB", "b10", "PASS"),
          (12, "gsA", "a11", "PASS"), (12, "gsB", "b11", "PASS"), (13, "gsB", "b12", "PASS")]
GS_COORD_OVERRIDE = {"b8": (9000, 9100)}                   # the GENESPACE record of b8 lies elsewhere: the crosswalk must refuse it
X_COORD = {"x1": (10, 90), "x12": (500, 600)}

EXPECTED = {
    "A:a1": "ASSIGNED", "B:b1": "ASSIGNED",                 # one-to-one, one slot
    "A:a2": "AMBIGUOUS", "A:a3": "AMBIGUOUS", "B:b2": "ASSIGNED",   # tandem pair in A
    "A:a4": "ASSIGNED",                                     # no copy of B found in the slot
    "A:a5": "ASSIGNED", "B:b5": "ASSIGNED",                 # one HOG, two syntenic positions: two slots
    "A:a6": "AMBIGUOUS",                                    # two pangene entries
    "A:a7": "NOT_FOUND",                                    # protein, pangene entry, no HOG at the focus node
    "A:a8": "NOT_TESTABLE",                                 # no protein
    "B:b8": "NOT_TESTABLE",                                 # GENESPACE id refused by the crosswalk
    "B:b9": "NOT_FOUND",                                    # no pangene entry in the reference frame
    "A:a10": "AMBIGUOUS", "B:b10": "AMBIGUOUS",             # the two frames disagree
    "A:a11": "ASSIGNED", "B:b11": "ASSIGNED",
    "B:b12": "ASSIGNED",
    "C:C_c1": "NOT_TESTABLE", "O:O_o1": "NOT_TESTABLE", "gsgsX:gsX_x1": "NOT_TESTABLE",
}
SAME_SLOT = [("A:a1", "B:b1"), ("A:a2", "B:b2"), ("A:a3", "B:b2"), ("A:a11", "B:b11")]
DIFFERENT_SLOT = [("A:a5", "B:b5"), ("A:a1", "B:b2")]


def _w(path, text):
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)


def make(d):
    os.makedirs(os.path.join(d, "hogs"), exist_ok=True)
    os.makedirs(os.path.join(d, "pangenes"), exist_ok=True)
    _w(os.path.join(d, "species_tree_label.newick"), TREE + "\n")
    for node, hogs in (("N0", N0), ("N1", N1), ("N2", N2)):
        lines = ["HOG\tOG\tGene Tree Parent Clade\t" + "\t".join(SPECIES)]
        for i, (hid, mem) in enumerate(hogs.items()):
            cells = [", ".join(m for m in mem if m.startswith(sp + "_")) for sp in SPECIES]
            lines.append("%s\tOG%07d\tn%d\t%s" % (hid, int(hid[-3:]), i, "\t".join(cells)))
        _w(os.path.join(d, "hogs", node + ".tsv"), "\n".join(lines) + "\n")
    idm = ["species\tfile\tid_v4\tid_v3\tdefault_id\tset"]
    for sp in SPECIES:
        for g in PROTEINS[sp]:
            idm.append("%s\t%s.faa\t%s_%s\tx\trna-%s\trepresentative" % (sp, sp, sp, g, g))
    _w(os.path.join(d, "ID_MAP.tsv"), "\n".join(idm) + "\n")
    _w(os.path.join(d, "SPECIES.tsv"), "file\tproteome\tannotation_source\tprojected\nA.faa\tA\ttest\tno\nB.faa\tB\ttest\tno\nC.faa\tC\tminiprot from A\tyes\nO.faa\tO\ttest\tno\n")
    for sp in ("A", "B"):
        out = ["##gff-version 3"]
        for g, (s, e, st) in GENES[sp].items():
            bio = "ncRNA" if g in NO_PROTEIN else "protein_coding"
            out.append("chr%s\tt\tgene\t%d\t%d\t.\t%s\t.\tID=gene-%s;gene_biotype=%s" % (sp, s + 1, e, st, g, bio))
            out.append("chr%s\tt\t%s\t%d\t%d\t.\t%s\t.\tID=rna-%s;Parent=gene-%s" % (sp, "ncRNA" if g in NO_PROTEIN else "mRNA", s + 1, e, st, g, g))
            out.append("chr%s\tt\texon\t%d\t%d\t.\t%s\t.\tID=exon-%s;Parent=rna-%s" % (sp, s + 1, e, st, g, g))
        _w(os.path.join(d, sp + ".gff3"), "\n".join(out) + "\n")
    for frame, rows in (("gsA", PG_REF), ("gsB", PG_ALT)):
        lines = ["ofID\tpgID\tinterpChr\tinterpOrd\tpgRepID\tgenome\tog\tflag\tid\tchr\tstart\tend\tord"]
        for pg, genome, g, flag in rows:
            sp = genome[2:]
            if sp == "X":
                s, e = X_COORD[g]
            else:
                s, e = GS_COORD_OVERRIDE.get(g, GENES[sp][g][:2])
            st = "1e+02" if s == 100 else str(s)             # R writes round numbers in scientific notation
            lines.append("0_%d\t%d\tchr%s\t%d\t0_0\t%s\t%d\t%s\t%s_%s\tchr%s\t%s\t%d\t%d" % (pg, pg, frame[2:], pg, genome, pg, flag, genome, g, sp, st, e, pg))
        with gzip.open(os.path.join(d, "pangenes", frame + "_pangenes.txt.gz"), "wt", encoding="utf-8", newline="\n") as fh:
            fh.write("\n".join(lines) + "\n")
    _w(os.path.join(d, "copies.tsv"),
       "# test catalogue; coordinates 1-based, closed\n"
       "copy_id\tgene_id\thaplotype\tchromosome\tstart\tend\tstrand\tfamily_unit\tfamily_labels\torthogroup\tall_cluster_ids\thas_gene_model\n"
       "A:a2\ta2\tA\tchrA\t301\t400\t+\tnone\tFAM1\tOG0000002\tFAM1-G01\tyes\n"
       "A:a3\ta3\tA\tchrA\t451\t550\t+\tnone\tFAM1\tOG0000002\tFAM1-G01\tyes\n"
       "B:b2\tb2\tB\tchrB\t301\t400\t+\tnone\tFAM1\tOG0000002\tFAM1-M01\tyes\n"
       "A:cand1:chrA:2001-2100:+\tno gene model (unannotated candidate)\tA\tchrA\t2001\t2100\t+\tnone\tFAM1\tno orthogroup\tnot in a cluster\tno\n")
    cfg = {
        "species_tree": os.path.join(d, "species_tree_label.newick"), "hog_dir": os.path.join(d, "hogs"), "focus_species": ["A", "B"],
        "expected_focus_node": "N1", "id_map": os.path.join(d, "ID_MAP.tsv"), "species_table": os.path.join(d, "SPECIES.tsv"),
        "genomes": {"A": {"species": "A", "haplotype": "A", "assembly": "asmAB v1", "phase_status": "phased haplotype", "gff3": os.path.join(d, "A.gff3"), "genespace_genome": "gsA", "genespace_prefix": "gsA_"},
                    "B": {"species": "B", "haplotype": "B", "gff3": os.path.join(d, "B.gff3"), "genespace_genome": "gsB", "genespace_prefix": "gsB_"}},
        "genespace": {"pangenes_dir": os.path.join(d, "pangenes"), "reference": "gsA", "alt_reference": "gsB"},
        "catalogue_copies": os.path.join(d, "copies.tsv"), "out_dir": os.path.join(d, "out"),
        "validation_loci": [{"name": "FAM1", "family_labels": ["FAM1"]},
                            {"name": "window", "intervals": [{"genome": "A", "contig": "chrA", "start0": 0, "end": 250}],
                             "expected_partner_intervals": [{"from_genome": "A", "contig": "chrB", "start0": 0, "end": 250}]}],
    }
    with open(os.path.join(d, "config.json"), "w", encoding="utf-8") as fh:
        json.dump(cfg, fh, indent=1)
    _w(os.path.join(d, "variants.tsv"), "CHROM\tPOS\tID\tREF\tALT\nchrA\t101\tv1\tA\tG\nchrA\t200\tv2\tC\tT\nchrA\t201\tv3\tC\tT\nchrA\t320\tv4\tG\tA\n"
                                         "chrA\t500\tv5\tG\tA\nchrA\t1420\tv6\tT\tC\nchrA\t99999\tv7\tT\tC\n")
    return cfg

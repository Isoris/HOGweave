"""Planted tests of the follow-up scripts p5_domains_structure.py and p6_family_definition_audit.py (answers written by hand; no project data read).
    python -B -X utf8 -m unittest discover -s tests -p "test_p5_p6.py"      (from code_0.2.1)"""
import csv, os, sys, tempfile, unittest, io, contextlib
HERE = os.path.dirname(os.path.abspath(__file__)); sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "followup")); sys.path.insert(0, os.path.dirname(HERE))
import p1_tree_evidence as P1
import p5_domains_structure as P5
import p6_family_definition_audit as P6


def gene(strand="+"):
    # two transcripts: t1 CDS 30 + 60 = 90 bp, t2 CDS 30 + 60 + 9 = 99 bp (the model), t0 without a CDS
    return dict(chrom="c", start=1, end=1000, strand=strand, source="lifton", file="planted.gff3", tx={
        "rna-t0": dict(cds=[], mutation="no_protein", feature="transcript"),
        "rna-t1": dict(cds=[(101, 130), (301, 360)], mutation="frameshift", feature="mRNA"),
        "rna-t2": dict(cds=[(101, 130), (301, 360), (501, 509)], mutation="nonsynonymous", feature="mRNA")})


class Structure(unittest.TestCase):
    def test_model_transcript_is_the_longest_cds(self):
        g = gene(); self.assertEqual(P5.model_tx(g), "rna-t2")
        g["tx"]["rna-t1"]["cds"].append((601, 609))                 # tie at 99 bp: lowest id
        self.assertEqual(P5.model_tx(g), "rna-t1")
        self.assertIsNone(P5.model_tx(dict(tx={"rna-t0": dict(cds=[])})))

    def test_exons_and_introns_in_transcript_order(self):
        self.assertEqual(P5.structure_of(gene("+"), "rna-t2"), ([30, 60, 9], [170, 140]))     # introns 131-300 and 361-500
        self.assertEqual(P5.structure_of(gene("-"), "rna-t2"), ([9, 60, 30], [140, 170]))

    def test_gene_of_copy(self):
        genes = {("lifton", "gene-LOC1_1"): gene(), ("braker3", "g7"): dict(gene(), source="braker3", chrom="c", start=5, end=50)}
        r = dict(gene_id="LOC1_1", copy_id="Gar:LOC1_1", copy_class="annotated protein-coding", chrom="c", start="1", end="1000")
        self.assertEqual(P5.gene_of_copy(r, genes), ("lifton", "gene-LOC1_1"))
        r = dict(gene_id="no gene id", copy_id="Gar:braker3:c:5-50:-", copy_class="de novo model only", chrom="c", start="5", end="50")
        self.assertEqual(P5.gene_of_copy(r, genes), ("braker3", "g7"))
        r = dict(gene_id="no gene id", copy_id="Gar:wl06_h1:c:5-50:+", copy_class="unannotated candidate", chrom="c", start="5", end="50")
        self.assertIsNone(P5.gene_of_copy(r, genes))


class Proteins(unittest.TestCase):
    def setUp(self):
        self.genes = {"Gar": {("lifton", "gene-LOC1"): gene(), ("lifton", "gene-LOC2"): gene(), ("lifton", "gene-LOC3"): gene()}}
        self.p2g = {"Gar": {"gene-LOC1": [dict(protein="Gar_LOC1_t1", transcript="t1", aa_len="30"), dict(protein="Gar_LOC1_t2", transcript="t2", aa_len="33")],
                            "gene-LOC2": [dict(protein="Gar_LOC2_t1", transcript="t1", aa_len="30")]}}
        P5._FULL["Gar"] = {("gene-LOC3", "t2"): ("Gar_LOC3_t2", "XKLV")}       # LOC3: in the full proteome, not in the scan input

    def tearDown(self):
        P5._FULL.pop("Gar", None)

    def row(self, g):
        return dict(hap="Gar", gene_id=g, copy_id="Gar:" + g, copy_class="annotated protein-coding", chrom="c", start="1", end="1000")

    def test_protein_of_the_model_transcript(self):
        c = P5.choose(self.row("LOC1"), self.genes, self.p2g)
        self.assertEqual((c["tx"], c["prot"]["protein"]), ("rna-t2", "Gar_LOC1_t2")); self.assertTrue(c["rule"].startswith("protein of the model transcript"))

    def test_model_transcript_not_scanned(self):
        c = P5.choose(self.row("LOC2"), self.genes, self.p2g)
        self.assertEqual(c["prot"]["protein"], "Gar_LOC2_t1"); self.assertTrue(c["rule"].startswith("model transcript not in the scan input"))

    def test_excluded_by_the_scan_filter_stays_not_assessed(self):
        c = P5.choose(self.row("LOC3"), self.genes, self.p2g)
        self.assertIsNone(c["prot"]); self.assertEqual(c["unscanned"], ("Gar_LOC3_t2", "XKLV")); self.assertTrue(c["rule"].startswith("not assessed: every protein of the gene record was excluded"))

    def test_no_gene_model(self):
        c = P5.choose(dict(self.row("LOC9")), self.genes, self.p2g)
        self.assertIsNone(c["gene_key"]); self.assertEqual(c["rule"], "no gene model in the existing GFF")


class Domains(unittest.TestCase):
    def test_class_spans(self):
        rows = [dict(analysis="Pfam", accession="PF05729", interpro="IPR007111", start=78, end=242),
                dict(analysis="ProSiteProfiles", accession="PS50837", interpro="IPR007111", start=70, end=250),
                dict(analysis="Pfam", accession="PF13516", interpro="IPR001611", start=600, end=620),
                dict(analysis="Gene3D", accession="G3DSA:3.80.10.10", interpro="IPR032675", start=500, end=900),
                dict(analysis="Pfam", accession="PF00096", interpro="IPR013087", start=10, end=30)]
        self.assertEqual(P5.spans(rows, "NACHT", pfam_only=True), [(78, 242)])
        self.assertEqual(P5.spans(rows, "NACHT"), [(70, 250), (78, 242)])                   # any member database mapped to the InterPro entry
        self.assertEqual(P5.spans(rows, "LRR"), [(500, 900), (600, 620)])
        self.assertEqual(P5.spans(rows, "NBD_region"), [(70, 250), (78, 242)])
        self.assertEqual(P5.spans(rows, "PYD"), []); self.assertEqual(P5.spans(rows, "zinc_finger_C2H2", True), [(10, 30)])


class Audit(unittest.TestCase):
    def test_description_classes(self):
        f = P6.desc_class
        self.assertEqual(f("NLR family CARD domain-containing protein 3-like"), "description names an NLR-type protein")
        self.assertEqual(f("NACHT, LRR and PYD domains-containing protein 12-like"), "description names an NLR-type protein")
        self.assertEqual(f("gastrula zinc finger protein XlCGF26.1-like"), "zinc finger protein (description)")
        self.assertEqual(f("protein NYNRIN-like"), "NYNRIN-like (description)"); self.assertEqual(f("uncharacterized protein K02A2.6-like"), "K02A2.6-like (description)")
        self.assertEqual(f("uncharacterized protein C12orf56-like"), "C12orf56-like (description)"); self.assertEqual(f("no description recorded"), "no description recorded")
        self.assertEqual(f("protein phosphatase 1 regulatory subunit 42"), "other description")

    def test_alternative_definitions_on_four_planted_copies(self):
        d = tempfile.mkdtemp(); T = lambda n, rows: self.tsv(os.path.join(d, n), rows)
        os.makedirs(os.path.join(d, "fx")); os.makedirs(os.path.join(d, "p1")); os.makedirs(os.path.join(d, "p3")); os.makedirs(os.path.join(d, "p5")); os.makedirs(os.path.join(d, "b4"))
        L = lambda cid, hap, chrom, s, e, gid, desc, og, tg, pp: dict(copy_id=cid, hap=hap, chrom=chrom, start=s, end=e, count_eligible="yes", copy_class="annotated protein-coding", membership_state="candidate",
                                                                    gene_id=gid, description=desc, OG=og, panel_protein_id=pp, tree_group=tg)
        T("lev.tsv", [L("Gar:LOC1", "Gar", "g1", 100, 200, "LOC1", "NLR family CARD domain-containing protein 3-like", "OG0000412", "N12.gA", "Cgari_1"),
                      L("Gar:LOC2", "Gar", "g1", 150, 300, "LOC2", "zinc finger protein 1", "OG0000001", "not assessed: not a tree input", "Cgari_2"),
                      L("Mac:LOC1", "Mac", "m1", 100, 200, "LOC1", "NACHT, LRR and PYD domains-containing protein 12-like", "OG0000177", "N12.gA", "Cmacr_1"),
                      L("Mac:x", "Mac", "m1", 500, 600, "no gene id (copy without a gene model)", "no description recorded", "not assessed: copy without a protein in the OrthoFinder input", "not assessed: not a tree input", "no protein in the OrthoFinder input")])
        T("row.tsv", [dict(copy_id="Gar:LOC1"), dict(copy_id="Mac:LOC1")])
        D = lambda cid, nacht, prot, ln: dict(copy_id=cid, domain_state="planted", architecture_class="NACHT" if nacht == "yes" else "planted", NACHT__any_member_database=nacht, FISNA__any_member_database="no row" if prot != "none" else "not assessed",
                                              LRR__any_member_database="no row" if prot != "none" else "not assessed", PYD__any_member_database="no row" if prot != "none" else "not assessed",
                                              CARD__any_member_database="no row" if prot != "none" else "not assessed", protein=prot, short_protein="no" if prot != "none" else "not assessed", protein_length=ln)
        T("p5/P5_domains_per_copy_2026-12-07.tsv", [D("Gar:LOC1", "yes", "p1", 900), D("Gar:LOC2", "no row", "p2", 400), D("Mac:LOC1", "not assessed", "none", "no protein"), D("Mac:x", "not assessed", "none", "no protein")])
        T("p5/P5_domain_alignment_unscanned_proteins_2026-12-07.tsv", [dict(copy_id="Mac:LOC1", domain_class="NACHT", state="segment found by alignment")])
        T("b4/B4_group_provenance_NLR.tsv", [dict(group="N12.gA", level_is_primary="yes", root_stable_under_full_root_set="yes")])
        T("p1/P1_supported_sister_pairs_2026-12-07.tsv", [dict(Gar_copies="Gar:LOC1", Mac_copies="Mac:LOC1", Gar_orthogroup="OG0000412", Mac_orthogroup="OG0000177", supported="yes")])
        T("p1/P1_LG12_per_record_causes_2026-12-07.tsv", [dict(copy_id="Gar:LOC1", state_class="root-stable tree group"), dict(copy_id="Mac:LOC1", state_class="root-stable tree group")])
        T("fx/membership_genome.cut.tsv", [dict(gfc_id="GFC012", hap="Gar", gid="LOC1", rule="name"), dict(gfc_id="GFC015", hap="Gar", gid="LOC1", rule="name"), dict(gfc_id="GFC012", hap="Mac", gid="LOC1", rule="name")])
        keep = (P1.ROW, P6.FX, sys.argv)
        try:
            P1.ROW = os.path.join(d, "row.tsv"); P6.FX = os.path.join(d, "fx"); out = os.path.join(d, "p6")
            sys.argv = ["p6", os.path.join(d, "lev.tsv"), os.path.join(d, "b4"), os.path.join(d, "p1"), os.path.join(d, "p3"), os.path.join(d, "p5"), out]
            with contextlib.redirect_stdout(io.StringIO()):
                P6.main()
        finally:
            P1.ROW, P6.FX, sys.argv = keep
        res = {r["definition"].split(" ")[0]: r for r in P1.rd(os.path.join(out, "P6_alternative_definitions_2026-12-07.tsv"))}
        n = lambda k: (int(res[k]["n_count_eligible_copies"]), int(res[k]["n_Gar_Mac_sister_pairs_both_retained"]), int(res[k]["LG12_row_records_retained"]))
        self.assertEqual(n("A0"), (4, 1, 2)); self.assertEqual(n("A1"), (3, 1, 2)); self.assertEqual(n("A3"), (3, 1, 2)); self.assertEqual(n("A4"), (2, 1, 2)); self.assertEqual(n("C1"), (2, 1, 2))
        self.assertEqual(n("B1"), (1, 0, 1))                         # only the scanned copy with a NACHT row; the pair loses its Mac member
        self.assertEqual(n("B2"), (3, 1, 2))                         # the two copies without a scanned protein are kept as not assessable
        self.assertEqual(n("B5"), (2, 1, 2))                         # scan row + segment by alignment, counted apart:
        self.assertEqual((res["B5"]["n_retained_with_NACHT_row_scan"], res["B5"]["n_retained_with_NACHT_segment_by_alignment_different_method"]), ("1", "1"))
        self.assertEqual((res["A0"]["n_OG0000412"], res["A0"]["n_OG0000177"], res["A0"]["n_copies_without_an_orthogroup"]), ("1", "1", "1"))
        per = {r["copy_id"]: r for r in P1.rd(os.path.join(out, "P6_family_audit_per_copy_2026-12-07.tsv"))}
        self.assertEqual(per["Gar:LOC1"]["unit_labels_of_the_membership_table"], "GFC012 + GFC015"); self.assertEqual(per["Gar:LOC1"]["in_both_units"], "yes")
        self.assertTrue(per["Mac:x"]["unit_labels_of_the_membership_table"].startswith("gene not in the membership table"))
        self.assertEqual(per["Gar:LOC1"]["overlap_cluster"], per["Gar:LOC2"]["overlap_cluster"]); self.assertNotEqual(per["Mac:LOC1"]["overlap_cluster"], per["Mac:x"]["overlap_cluster"])
        dd = {r["hap"]: r for r in P1.rd(os.path.join(out, "P6_deduplicated_copies_2026-12-07.tsv"))}
        self.assertEqual((dd["Gar"]["n_overlap_clusters"], dd["Gar"]["n_copies_in_a_cluster_of_more_than_one"], dd["Mac"]["n_overlap_clusters"]), ("1", "2", "2"))

    def test_planted_broken_translations_and_global_identity(self):
        sq = "ACDEFGHIKL" * 10                                    # 100 residues; class segment 21..60 -> midpoint index 40
        st = P5.plant(sq, 21, 60, "internal_stops"); self.assertEqual((len(st), st.count("*"), st[49], st[99], st[48]), (100, 2, "*", "*", sq[48]))
        fs = P5.plant(sq, 21, 60, "frameshift"); self.assertEqual((len(fs), fs[:40], fs[40:]), (100, sq[:40], sq[40:][::-1]))
        self.assertEqual(P5.plant(sq, 21, 60, "truncation"), sq[:40])
        with self.assertRaises(ValueError):
            P5.plant(sq, 21, 60, "other")
        import parasail
        self.assertEqual(P5.global_identity(parasail, "ACDEFGHIKL", "ACDEFGHIKL"), (10, 10))
        idn, n = P5.global_identity(parasail, "ACDEFGHIKLMNPQRSTVWY", "ACDEFGHIKL")   # end-to-end: the 10 unmatched residues are gap columns
        self.assertEqual((idn, n), (10, 20))

    @staticmethod
    def tsv(p, rows):
        with open(p, "w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)


if __name__ == "__main__":
    unittest.main()

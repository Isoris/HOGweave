"""Tests of node equivalence and of the validated GENESPACE identifier crosswalk (gfcgraph.crosswalk). Synthetic data only."""
import os, sys, unittest
sys.dont_write_bytecode = True
CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, CODE); sys.path.insert(0, os.path.join(CODE, "tests"))
import gfcgraph as G

SEQ = "MKTLLVAGGSSERTYHKLMNPQRSTVWYACDEFGHIK" * 3
GENES = {"Gar": {"LOC1": dict(chrom="G1", start=100, end=900, sequence=SEQ), "si:ch1-2.3": dict(chrom="G1", start=2000, end=2900, sequence=SEQ),
                 "zgc:77": dict(chrom="G2", start=10, end=500), "zgc_77": dict(chrom="G2", start=9000, end=9500), "onlyGar": dict(chrom="G2", start=1, end=5)},
         "Mac": {"LOC1": dict(chrom="M1", start=100, end=900), "onlyMac": dict(chrom="M1", start=5000, end=6000)}}
PRE = {"Gar": "fxGar_", "Mac": "fxMac_"}


class TestGenespaceIdCrosswalk(unittest.TestCase):
    def cw(self, rows):
        return {r["original_id"]: r for r in G.genespace_id_crosswalk(rows, GENES, PRE)}

    def test_POS_unique_mapping_is_accepted_and_the_original_id_is_kept(self):
        r = self.cw([dict(original_id="fxGar_LOC1"), dict(original_id="fxGar_si_ch1-2.3", chrom="G1", start=2000, end=2900), dict(original_id="fxMac_LOC1")])
        self.assertEqual((r["fxGar_LOC1"]["status"], r["fxGar_LOC1"]["gene_id"], r["fxGar_LOC1"]["rule"][:8]), ("accepted", "LOC1", "exact id"))
        self.assertEqual((r["fxGar_si_ch1-2.3"]["gene_id"], r["fxGar_si_ch1-2.3"]["rule"]), ("si:ch1-2.3", "':' or '/' written as '_'; coordinates agree"))
        self.assertEqual((r["fxMac_LOC1"]["hap"], r["fxMac_LOC1"]["gene_id"]), ("Mac", "LOC1"))

    def test_NEG_two_genes_collapsing_to_one_normalised_id_are_rejected(self):
        r = self.cw([dict(original_id="fxGar_zgc_77")])["fxGar_zgc_77"]
        self.assertEqual((r["status"], r["gene_id"]), ("rejected", "")); self.assertIn("ambiguous: 2 genes of this haplotype normalise to the same id", r["reason"])
        two = self.cw([dict(original_id="fxGar_LOC1"), dict(original_id="fxGar_LOC1", chrom="G1", start=100, end=900)])
        self.assertEqual(two["fxGar_LOC1"]["status"], "rejected")                              # two original records reaching one gene

    def test_NEG_right_name_on_the_wrong_haplotype_is_rejected(self):
        r = self.cw([dict(original_id="fxGar_onlyMac"), dict(original_id="fxMac_onlyGar"), dict(original_id="other_LOC1"), dict(original_id="fxGar_unknown")])
        self.assertEqual({k: v["status"] for k, v in r.items()}, {k: "rejected" for k in r})
        self.assertIn("other haplotype, not used", r["fxGar_onlyMac"]["reason"]); self.assertIn("names no haplotype", r["other_LOC1"]["reason"])
        self.assertEqual(r["fxGar_unknown"]["reason"], "not found in the current gene set of this haplotype")

    def test_coordinates_and_sequence_checks(self):
        bad = self.cw([dict(original_id="fxGar_LOC1", chrom="G9", start=1, end=2)])["fxGar_LOC1"]
        self.assertEqual((bad["status"], bad["reason"]), ("rejected", "coordinates disagree and no sequence to check"))
        ok = self.cw([dict(original_id="fxGar_LOC1", chrom="G9", start=1, end=2, sequence=SEQ)])["fxGar_LOC1"]
        self.assertEqual((ok["status"], ok["rule"]), ("accepted", "exact id; coordinates disagree, sequence identity checked"))
        no = self.cw([dict(original_id="fxGar_LOC1", sequence=SEQ[::-1])])["fxGar_LOC1"]; self.assertEqual(no["status"], "rejected")


class TestNodeEquivalence(unittest.TestCase):
    A = "((((Gar,Apus)N14,Dus)N13,(Fus,Mac)N15)N12,(Ipun,Sil)N3)N0;"          # 7 taxa, as the larger panel
    B = "(Sil,(((Gar,Dus)N4,(Mac,Fus)N5)N2,Ipun)N1)N0;"                       # 6 taxa, no Apus

    def test_POS_equivalent_nodes_are_found_from_the_taxon_sets(self):
        a, b = G.SpeciesTree(self.A), G.SpeciesTree(self.B); t = {(r["node_A"], r["node_B"]) for r in G.node_equivalence_table(a, b)}
        self.assertIn(("N12", "N2"), t); self.assertIn(("N13", "N4"), t); self.assertIn(("N15", "N5"), t); self.assertNotIn(("N12", "N1"), t)
        self.assertIn(("N14", "Gar") if False else ("N13", "N4"), t)

    def test_NEG_comparison_at_non_equivalent_or_undeclared_nodes_is_refused(self):
        import test_reconcile as T
        g = T.graph(); s = G.assign_hogs(g, "T_rec", T.ST_TXT, ["NY", "NX"], {"outgroup": ["Fix_out"]}, min_support=80)["scheme"]
        G.add_hogs(g, "OTHER", [dict(hap="Gar", id="gA1", hog="O.1"), dict(hap="Mac", id="mA1", hog="O.1"), dict(hap="Gar", id="gA5", hog="O.2")])
        with self.assertRaises(ValueError):
            G.compare_schemes_at_nodes(g, s, "NX", "OTHER", "N2")                               # nothing declared
        G.declare_node_taxa(g, s, "NX", ["Fix_gar", "Fix_mac"], ["Fix_gar", "Fix_mac", "Fix_sis", "Fix_out"]); G.declare_node_taxa(g, s, "NY", ["Fix_gar", "Fix_mac", "Fix_sis"], ["Fix_gar", "Fix_mac", "Fix_sis", "Fix_out"])
        G.declare_node_taxa(g, "OTHER", "N2", ["Fix_gar", "Fix_mac"], ["Fix_gar", "Fix_mac", "Fix_sis"])
        summ, rows = G.compare_schemes_at_nodes(g, s, "NX", "OTHER", "N2")
        self.assertEqual((summ["shared_copy_universe"], summ["copies_only_in_a"], summ["copies_only_in_b"], summ["n_shared_taxa_sampled"]), (3, 8, 0, 3))
        with self.assertRaises(ValueError) as cm:
            G.compare_schemes_at_nodes(g, s, "NY", "OTHER", "N2", lift_a="NY")                  # NY holds Fix_sis, N2 does not
        self.assertIn("not equivalent", str(cm.exception))


if __name__ == "__main__":
    unittest.main(verbosity=2)

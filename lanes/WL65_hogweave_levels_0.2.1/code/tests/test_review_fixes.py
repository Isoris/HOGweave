"""Review fixes of 2026-12-08 (hogweave 0.2.2): planted orthogroup run in a temporary folder, answers written by hand.
   python -B -X utf8 -m unittest tests.test_review_fixes -v      (from the code folder)"""
import os, sys, tempfile, unittest
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from hogweave import hoglayer as HL, universe as U


class RootSchemeGate(unittest.TestCase):
    """root-rule verify of 2026-12-08, fix 5: a run folder says which root rule made its groups; the record gate can require the author's rule"""
    TOK = {"author": "MLREC|F_S01~ab|every_fewest_duplication_root|species_overlap|s80+95|residual_core_roots_all_configs|gfcgraph_0.7.7",
           "author076": "MLREC|F_S01~ab|every_fewest_duplication_root+outgroup|species_overlap|s80+95|residual_core_roots_all_configs|gfcgraph_0.7.6",
           "loss": "MLREC|F_S01~ab|every_loss_aware_root+outgroup|species_overlap|s80+95|residual_core_roots_all_configs|gfcgraph_0.7.1"}

    def folder(self, d, key, version):
        p = os.path.join(d, key); os.makedirs(p)
        with open(os.path.join(p, "B4_end_to_end_F.tsv"), "w", encoding="utf-8") as f:
            f.write("# a comment line" + chr(10) + "copy_id" + chr(9) + "group_scheme" + chr(10) + "Gar:a" + chr(9) + self.TOK[key] + chr(10) + "Gar:b" + chr(9) + chr(10))
        with open(os.path.join(p, "B4_run_info_F.json"), "w", encoding="utf-8") as f:
            f.write('{"gfcgraph_version": "%s"}' % version)
        return p

    def test_scheme_is_read_from_the_scheme_ids(self):
        with tempfile.TemporaryDirectory() as d:
            a, b, c = self.folder(d, "author", "0.7.7"), self.folder(d, "author076", "0.7.6"), self.folder(d, "loss", "0.7.1")
            self.assertEqual(U.root_scheme_of_run(a, "F"), "author"); self.assertEqual(U.root_scheme_caution(a, "F"), "")
            self.assertEqual(U.root_scheme_of_run(b, "F"), "author + outgroup root in the primary set (gfcgraph 0.7.6)")
            self.assertEqual(U.root_scheme_of_run(c, "F"), "loss-aware")
            self.assertTrue(U.root_scheme_caution(c, "F").startswith("CAUTION [METHOD NOT YET CORRECT]"))
            self.assertTrue(U.root_scheme_caution(b, "F").startswith("CAUTION [METHOD NOT YET CORRECT]"))
            self.assertEqual(U.root_scheme_of_run(d, "F"), "not recorded")

    def test_gate_refuses_another_scheme_only_when_the_switch_is_on(self):
        with tempfile.TemporaryDirectory() as d:
            a, b, c = self.folder(d, "author", "0.7.7"), self.folder(d, "author076", "0.7.6"), self.folder(d, "loss", "0.7.1")
            scheme = lambda why: [w for w in why if "root scheme" in w or "author's root rule needs" in w]
            self.assertEqual(scheme(U.record_gate(a, ["F"], require_author_scheme=True)), [])                       # POS-: the author's rule passes this part of the gate
            self.assertEqual(len(scheme(U.record_gate(c, ["F"], require_author_scheme=True))), 2)                   # NEG-: loss-aware scheme and version 0.7.1
            self.assertEqual(len(scheme(U.record_gate(b, ["F"], require_author_scheme=True))), 2)                   # NEG-: the 0.7.6 run with the outgroup root in the primary set
            self.assertEqual(scheme(U.record_gate(c, ["F"], require_author_scheme=False)), [])                      # switch off: accepted as before (and labelled by the caution)
            self.assertFalse(U.REQUIRE_AUTHOR_SCHEME)                                                               # the default until the rerun is taken over


class FocalPair(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.TemporaryDirectory(); d = self.d.name
        with open(os.path.join(d, "species_tree_label.newick"), "w") as f:
            f.write("(O:1,((A:1,X:1)N3:1,(B:1,Y:1)N4:1)N2:1)N0;")
        with open(os.path.join(d, "orthogroups2.tsv"), "w") as f:
            f.write("Orthogroup\tA\tB\tX\tY\tO\nOG1\ta1, a2\tb1\tx1\t\to1\n")
        with open(os.path.join(d, "duplications.tsv"), "w") as f:
            f.write("Orthogroup\tSpecies Tree Node\tGene Tree Node\tSupport\tType\tGenes 1\tGenes 2\nOG1\tN2\tn1\t0.9\tT\tA_a1, B_b1\tA_a2\n")

    def tearDown(self):
        self.d.cleanup()

    def test_a_focal_pair_other_than_the_default_gets_its_genes(self):
        L = HL.Layer17(self.d.name, focal=("A", "B"))
        self.assertEqual(L.focal, "N2")
        og, hog, kind, s0, s2 = L.assign("a1")
        self.assertEqual(og, "OG1"); self.assertTrue(hog.startswith("OG1.N2.d")); self.assertEqual(kind, "daughter set of a duplication before the node")
        self.assertEqual(L.assign("b1")[1], hog)                           # a1 and b1: one daughter set
        self.assertNotEqual(L.assign("a2")[1], hog)                        # a2: the other daughter set
        self.assertFalse(HL.is_state(L.assign("a2")[1]))

    def test_a_gene_outside_the_orthogroups_is_a_state(self):
        L = HL.Layer17(self.d.name, focal=("A", "B"))
        self.assertEqual(L.assign("zz")[1], HL.NO_OG); self.assertEqual(L.assign("")[1], HL.NO_PROTEIN)


if __name__ == "__main__":
    unittest.main()

"""Review fixes of 2026-12-08 (hogweave 0.2.2): planted orthogroup run in a temporary folder, answers written by hand.
   python -B -X utf8 -m unittest tests.test_review_fixes -v      (from the code folder)"""
import os, sys, tempfile, unittest
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from hogweave import hoglayer as HL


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

"""Planted tests of the follow-up scripts p1_tree_evidence.py and p1c_domain_blocks.py (answers written by hand; no project data read).
    python -B -X utf8 -m unittest discover -s tests -p "test_followup.py"      (from code_0.2.1)"""
import os, sys, unittest
HERE = os.path.dirname(os.path.abspath(__file__)); sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "followup")); sys.path.insert(0, os.path.dirname(HERE))
import p1_tree_evidence as P1
import p1c_domain_blocks as P1C

# 7 leaves; internal branches (unrooted): {G1,M1} 99/100, {M2,M3} 70/80, {G2,M2,M3} 90/96, {O1,O2} 50/50
T3 = "((G1:0.1,M1:0.1)99/100:0.1,(G2:0.1,(M2:0.1,M3:0.1)70/80:0.1)90/96:0.1,(O1:0.1,O2:0.1)50/50:0.1);"
# the same tree written with a two-way root on the branch above {O1,O2}: the root branch appears on both children
T2 = "(((G1:0.1,M1:0.1)99/100:0.1,(G2:0.1,(M2:0.1,M3:0.1)70/80:0.1)90/96:0.1)50/50:0.05,(O1:0.1,O2:0.1)50/50:0.05);"
F = frozenset


class Tree(unittest.TestCase):
    def test_support_labels(self):
        self.assertEqual(P1.sup("99.9/100"), (99.9, 100.0)); self.assertEqual(P1.sup("98"), (None, 98.0)); self.assertEqual(P1.sup(""), (None, None))

    def test_splits_and_cherries_do_not_depend_on_the_root(self):
        for t in (T3, T2):
            nodes, root = P1.parse(t); sp = {F([a, b]): (sh, uf) for a, b, sh, uf in P1.splits(nodes, root)}
            self.assertEqual(len(sp), 4, t)                                           # 7 leaves: 4 internal branches, the root branch counted once
            ch = P1.cherries(nodes, root)
            self.assertEqual(set(ch), {F(["G1", "M1"]), F(["M2", "M3"]), F(["O1", "O2"])})
            self.assertEqual(ch[F(["G1", "M1"])], (99.0, 100.0)); self.assertEqual(ch[F(["M2", "M3"])], (70.0, 80.0))

    def test_supported_rule(self):
        self.assertFalse(P1.below_rule(80.0, 95.0)); self.assertTrue(P1.below_rule(79.9, 100.0)); self.assertTrue(P1.below_rule(100.0, 94.0)); self.assertTrue(P1.below_rule(None, 98.0))

    def test_group_side(self):
        for t in (T3, T2):
            nodes, root = P1.parse(t)
            a = P1.side_test(nodes, root, ["G1", "M1"])                               # a sister pair: no internal branch inside, so 'low support inside' cannot hold
            self.assertEqual((len(a["side"]), a["n_inside"], a["n_below"]), (2, 0, 0))
            b = P1.side_test(nodes, root, ["G2", "M2"])                               # smallest side {G2,M2,M3}; inside: {M2,M3} at 70/80, below the rule
            self.assertEqual((b["side"], b["n_inside"], b["n_below"]), (F(["G2", "M2", "M3"]), 1, 1))
            c = P1.side_test(nodes, root, ["G1", "G2"])                               # smallest side = the 5 leaves opposite {O1,O2}; inside 3 branches, 1 below the rule
            self.assertEqual((len(c["side"]), c["n_inside"], c["n_below"]), (5, 3, 1))
            d = P1.side_test(nodes, root, ["G1", "O1"])                               # smallest side = the 4 leaves opposite {G2,M2,M3}; inside {G1,M1} and {O1,O2} (50/50, below the rule)
            self.assertEqual((d["side"], d["n_inside"], d["n_below"]), (F(["G1", "M1", "O1", "O2"]), 2, 1))
            e = P1.side_test(nodes, root, ["G1", "G2", "O1"])                         # smallest side = the 5 leaves opposite {M2,M3}; inside {G1,M1}, {O1,O2} and the branch {G2,M2,M3} | rest (90/96)
            self.assertEqual((len(e["side"]), e["n_inside"], e["n_below"]), (5, 3, 1))
            path = [(sh, uf) for sub, sh, uf in b["inner"] if "M2" in sub]; self.assertEqual(path, [(70.0, 80.0)])
            self.assertEqual([x for x in b["inner"] if "G2" in x[0]], [])              # G2 hangs on the group node itself

    def test_residual_basis(self):
        p = dict(core_readings_residual="0", n_roots_with_group="8", sensitivity_readings_residual="0", n_sensitivity_roots_with_group="34", other_configurations_residual="6", other_configurations_with_group="15")
        self.assertTrue(P1.residual_basis(p).startswith("residual only under other configurations / sensitivity roots"))
        p.update(core_readings_residual="0", sensitivity_readings_residual="3", n_roots_with_group="1", n_sensitivity_roots_with_group="10")
        self.assertTrue(P1.residual_basis(p).startswith("residual only under other configurations / sensitivity roots"))
        p.update(core_readings_residual="8", n_roots_with_group="8", sensitivity_readings_residual="27", n_sensitivity_roots_with_group="27")
        self.assertTrue(P1.residual_basis(p).startswith("residual under every core root and every root of the full set that has the group"))
        p.update(core_readings_residual="5")
        self.assertTrue(P1.residual_basis(p).startswith("residual under some roots"))


class Blocks(unittest.TestCase):
    def test_block_columns(self):
        aln = dict(A="MK-LLQ", B="MKALLQ", C="--ALL-", D="------", E="------")
        dom = dict(A=[("PFX", 1, 2), ("PFY", 3, 5)], B=[("PFX", 1, 2), ("PFY", 4, 6)])     # residue coordinates of the ungapped proteins
        r = P1C.block_columns(aln, dom, dict(X=("PFX",), Y=("PFY",)))
        self.assertEqual(r["X"], ([0, 1], []))                  # columns 0-1 belong to X; 3 of 5 sequences are gaps there: dropped
        self.assertEqual(r["Y"], ([3, 4, 5], [3, 4]))           # column 2: only B has a residue (its residue 3, outside PFY): in no block; column 5: 3 of 5 gaps: dropped

    def test_half_rule(self):
        aln = dict(A="MKL", B="MKL", C="MKL")
        dom = dict(A=[("PFX", 1, 3)], B=[("PFX", 1, 1)])       # column 0: 2 of 2 inside; columns 1-2: 1 of 2 inside = exactly half: in the block
        self.assertEqual(P1C.block_columns(aln, dom, dict(X=("PFX",)))["X"][0], [0, 1, 2])
        dom["C"] = [("PFZ", 1, 3)]                              # third annotated protein outside the block: columns 1-2 fall to 1 of 3
        self.assertEqual(P1C.block_columns(aln, dom, dict(X=("PFX",)))["X"][0], [0])

    def test_window_ties_are_kept(self):
        aln = dict(L="AAAA", M1="AAAT", M2="AAAT", M3="TTTT", M4="A---")
        d, tied, ncmp = P1C.window_nearest(aln, "L", 0, win=4)
        self.assertEqual((d, tied, ncmp), (0.25, ["M1", "M2"], 4))                    # M4 shares 1 column (fewer than half of the window): not a candidate
        aln["M0"] = "AAA-"                                                            # distance 0 on 3 shared columns: the single nearest
        self.assertEqual(P1C.window_nearest(aln, "L", 0, win=4), (0.0, ["M0"], 3))
        self.assertIsNone(P1C.window_nearest(dict(L="AAAA", M4="A---"), "L", 0, win=4))


if __name__ == "__main__":
    unittest.main()

"""Planted tests of the 0.2.0 levels code (answers written by hand; no real data read).
   python -B -X utf8 -m unittest tests.test_levels -v      (from the code folder)"""
import os, sys, unittest
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from hogweave import hoglayer as HL, seqnet as SN, levels as LV


class Focal(unittest.TestCase):
    T = HL.parse_newick("(O:1,((A:1,X:1)N3:1,(B:1,Y:1)N4:1)N2:1)N0;")

    def test_mrca_is_found_from_the_tree_not_from_a_label(self):
        self.assertEqual(HL.mrca_path(self.T, ("A", "B")), ("N2", ["N0", "N2"]))
        self.assertEqual(HL.mrca_path(self.T, ("A", "X")), ("N3", ["N0", "N2", "N3"]))
        self.assertEqual(sorted(self.T[2]["N2"]), ["A", "B", "X", "Y"])

    def test_species_outside_the_tree_stops(self):
        with self.assertRaises(ValueError):
            HL.mrca_path(self.T, ("A", "Q"))

    def test_polytomy_root(self):
        t = HL.parse_newick("(O:1,P:1,((A:1,X:1)N3:1,B:1)N2:1)N0;")
        self.assertEqual(HL.mrca_path(t, ("A", "B"))[0], "N2")


class Reconstruct(unittest.TestCase):
    """orthogroup of 7 genes; duplication D1 before the focal node (N2) with daughters {a1,b1,a2} | {a3,b3}; nested duplication D2 before
    the node inside the first daughter {a1,b1} | {a2}; a duplication AFTER the node (N3) {a3} | {a4}: must not cut; a low-support one before the node."""
    G = ["a1", "a2", "a3", "a4", "b1", "b3", "c9"]
    D = [("N0", 0.9, frozenset(["a1", "b1", "a2"]), frozenset(["a3", "b3", "a4"])),
         ("N2", 0.8, frozenset(["a1", "b1"]), frozenset(["a2"])),
         ("N3", 1.0, frozenset(["a3"]), frozenset(["a4"])),
         ("N2", 0.2, frozenset(["a3", "a4"]), frozenset(["b3"]))]

    def test_cut_at_duplications_before_the_node_only(self):
        h, k = HL.reconstruct("OG1", self.G, self.D, ["N0", "N2"], "N2", 0.5)
        p = HL.partition_of(h)
        self.assertEqual(p["a1"], frozenset(["a1", "b1"]))
        self.assertEqual(p["a2"], frozenset(["a2"]))
        self.assertEqual(p["a3"], frozenset(["a3", "a4", "b3"]))            # the N3 duplication is after the node; the 0.2 one is under the support
        self.assertEqual(p["c9"], frozenset(["c9"]))                       # outside every daughter set: root part
        self.assertTrue(h["c9"].endswith(".root")); self.assertIn("root part", k[h["c9"]])

    def test_deeper_level_is_coarser(self):
        h, _ = HL.reconstruct("OG1", self.G, self.D, ["N0"], "N0", 0.5); p = HL.partition_of(h)
        self.assertEqual(p["a1"], frozenset(["a1", "b1", "a2"]))

    def test_support_sensitivity_is_detected(self):
        p5 = HL.partition_of(HL.reconstruct("OG1", self.G, self.D, ["N0", "N2"], "N2", 0.5)[0])
        p0 = HL.partition_of(HL.reconstruct("OG1", self.G, self.D, ["N0", "N2"], "N2", 0.0)[0])
        self.assertEqual({g for g in self.G if p5[g] != p0[g]}, {"a3", "a4", "b3"})

    def test_two_sensitivity_levels(self):
        # the 0.2-support duplication {a3,a4}|{b3}: seen at support >= 0.2 and at every support, not at 0.5
        p5 = HL.partition_of(HL.reconstruct("OG1", self.G, self.D, ["N0", "N2"], "N2", 0.5)[0])
        p2 = HL.partition_of(HL.reconstruct("OG1", self.G, self.D, ["N0", "N2"], "N2", 0.2)[0])
        p3 = HL.partition_of(HL.reconstruct("OG1", self.G, self.D, ["N0", "N2"], "N2", 0.3)[0])
        self.assertEqual({g for g in self.G if p5[g] != p2[g]}, {"a3", "a4", "b3"}); self.assertEqual(p5, p3)

    def test_no_duplication_gives_the_whole_orthogroup(self):
        h, k = HL.reconstruct("OG2", ["x", "y"], [], ["N0", "N2"], "N2")
        self.assertEqual(set(h.values()), {"OG2.N2.root"}); self.assertIn("whole orthogroup", k["OG2.N2.root"])

    def test_ids_do_not_depend_on_the_order_of_the_rows(self):
        a = HL.reconstruct("OG1", self.G, self.D, ["N0", "N2"], "N2")[0]; b = HL.reconstruct("OG1", self.G[::-1], self.D[::-1], ["N0", "N2"], "N2")[0]
        self.assertEqual(a, b)


class Crosswalk(unittest.TestCase):
    R = [dict(copy_id="c1", hap="Gar", OG="OG1", HOG="h1"), dict(copy_id="c2", hap="Mac", OG="OG1", HOG="h1"), dict(copy_id="c3", hap="Gar", OG="OG1", HOG="h2"),
         dict(copy_id="c4", hap="Mac", OG="OG2", HOG="not assessed: no protein"), dict(copy_id="c5", hap="Mac", OG="OG2", HOG="h1")]

    def test_states_are_rows_of_their_own_and_counts_add_up(self):
        cw = HL.crosswalk(self.R, "OG", "HOG"); self.assertEqual(sum(x["n_copies"] for x in cw), 5)
        st = [x for x in cw if HL.is_state(x["HOG"])]; self.assertEqual(len(st), 1); self.assertEqual(st[0]["n_copies_Mac"], 1)

    def test_nesting_counts_the_exceptions(self):
        self.assertEqual(HL.nesting(self.R, "HOG", "OG")[:2], (2, 1))      # h1 lies in OG1 and OG2; the state is not a group
        self.assertEqual(HL.nesting(self.R, "OG", "HOG")[:2], (2, 2))

    def test_empty_value_is_refused(self):
        with self.assertRaises(ValueError):
            HL.crosswalk([dict(copy_id="c", hap="Gar", OG="", HOG="h")], "OG", "HOG")


class Network(unittest.TestCase):
    def test_components(self):
        cs = SN.components(6, [(0, 1), (1, 2), (3, 4)])
        self.assertEqual(cs, [[0, 1, 2], [3, 4], [5]])

    def test_two_cliques_joined_by_one_weak_pair_are_one_component_and_two_communities(self):
        ed = [(i, j) for i in range(5) for j in range(i + 1, 5)] + [(i, j) for i in range(5, 10) for j in range(i + 1, 10)] + [(4, 5)]
        w = [1.0] * 20 + [0.05]
        self.assertEqual(len(SN.components(10, ed)), 1)
        c = SN.community_levels(10, ed, w, seeds=(1, 2, 3))
        self.assertEqual(c["n_communities"], 2); self.assertTrue(all(c["stable"].values()))
        self.assertEqual(len({c["label"][i] for i in range(5)}), 1); self.assertNotEqual(c["label"][0], c["label"][9])

    def test_adjusted_rand(self):
        self.assertEqual(SN.adjusted_rand([1, 1, 2, 2], [5, 5, 7, 7]), 1.0)
        self.assertLess(SN.adjusted_rand([1, 1, 2, 2], [1, 2, 1, 2]), 0.01)


class Values(unittest.TestCase):
    def test_tree_group_states(self):
        f = LV.tree_group_value
        self.assertEqual(f(dict(hog="N12.g1", hog_kind="hog", tree_axis="grouped")), "N12.g1")
        self.assertIn("residual group", f(dict(hog="N12.g2", hog_kind="residual", tree_axis="grouped")))
        self.assertTrue(HL.is_state(f(dict(hog="", hog_kind="", tree_axis="pending"))))
        self.assertTrue(f(dict(hog="", hog_kind="", tree_axis="leaf_without_group", assignment_state="x")).startswith("unresolved"))
        self.assertFalse(HL.is_state("N12.g1 [residual group: may hold more than one ancestral gene]"))

    def test_group_of_another_node_is_a_state_at_the_focal_level(self):
        f = LV.tree_group_value; c = dict(hog="N0.gabc", hog_kind="residual", tree_axis="grouped", assignment_state="unresolved_after_analysis")
        self.assertTrue(HL.is_state(f(c, "N12"))); self.assertIn("N0.gabc", f(c, "N12"))
        self.assertEqual(f(dict(hog="N12.g1", hog_kind="hog", tree_axis="grouped"), "N12"), "N12.g1")

    def test_default_pairs_need_one_subset_and_opposite_haplotypes(self):
        r = lambda og, hap, sub: dict(count_eligible="yes", OG=og, hap=hap, subset=sub)
        rows = [r("A", "Gar", "S1"), r("A", "Gar", "S1"), r("B", "Mac", "S1"), r("C", "Mac", "S2"), r("D", "Gar", "S1"), r("D", "Mac", "S1")]
        self.assertEqual(LV.og_pairs_default(rows), [("A", "B")])


if __name__ == "__main__":
    unittest.main()

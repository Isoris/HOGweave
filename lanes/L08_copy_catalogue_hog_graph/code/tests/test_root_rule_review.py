"""Root rule by name (review branch of 2026-12-08). Since 0.7.6 the author's rule is the default; since 0.7.7 its primary set is the
fewest-duplication roots ONLY (the outgroup root is a sensitivity root). The earlier loss-aware scheme (decision H19, outgroup root
in the primary set) stays selectable. Synthetic trees with planted histories only.

    python -B -W error -m unittest tests.test_root_rule_review -v        (from the code folder)

The planted-cell class reads the 17-species collapsed ASTRAL species tree: fixtures/family_trim/... in the lane copy, or the same
file (same md5) of the tracked folder fixtures/family_nlr/trees/ in the HOGweave repository. It is not skipped in either copy.
"""
import os, sys, unittest
sys.dont_write_bytecode = True
CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, CODE)
from gfcgraph import b4
from tests import test_reconcile as T

AUTHOR, H19 = "author_2026-11-29", "H19_loss_aware_2026-12-01"
FULL = ["min_dup", "min_dup_min_loss", "midpoint", {"outgroup": ["Fix_out"]}]


class TestRootRule(unittest.TestCase):
    def test_default_is_the_author_rule_and_the_outgroup_root_is_not_primary(self):
        self.assertEqual(b4.ROOT_RULE_DEFAULT, AUTHOR); self.assertEqual(b4.CORE_ROOTS, ("min_dup",))
        self.assertEqual(b4.root_rule(), dict(roots=("min_dup",), sensitivity_roots=("min_dup", "min_dup_min_loss", "midpoint"), outgroup_primary=False))
        r = b4.process_tree(T.graph(), "T_rec", T.ST_TXT, ["NY", "NX"], outgroup=["Fix_out"])           # no roots named: the default
        self.assertEqual(r["root_specs"], ["min_dup"])                                                    # NEG-: the outgroup root decides no stored group
        self.assertEqual(r["sensitivity_root_specs"], FULL)                                               # it is run as a sensitivity root
        self.assertEqual(r["root_set"], b4.ROOT_SET_AUTHOR); self.assertNotIn("outgroup", r["root_set"])
        self.assertIn("|every_fewest_duplication_root|", r["scheme"]); self.assertNotIn("+outgroup", r["scheme"])
        self.assertTrue(r["scheme"].endswith("gfcgraph_0.7.7"))

    def test_the_earlier_loss_aware_scheme_stays_selectable_with_its_outgroup_root(self):
        r = b4.process_tree(T.graph(), "T_rec", T.ST_TXT, ["NY", "NX"], outgroup=["Fix_out"], **b4.root_rule(H19))
        self.assertEqual(r["root_specs"], ["min_dup_min_loss", {"outgroup": ["Fix_out"]}])
        self.assertEqual(r["root_set"], b4.ROOT_SET_LOSS_AWARE); self.assertIn("|every_loss_aware_root+outgroup|", r["scheme"])
        self.assertEqual({c["root_set"] for c in r["copies"]}, {b4.ROOT_SET_LOSS_AWARE})

    def test_author_rule_by_name_says_what_was_run(self):
        r = b4.process_tree(T.graph(), "T_rec", T.ST_TXT, ["NY", "NX"], outgroup=["Fix_out"], **b4.root_rule(AUTHOR))
        self.assertEqual(r["root_specs"], ["min_dup"]); self.assertEqual(r["sensitivity_root_specs"], FULL)
        self.assertEqual({c["root_set"] for c in r["copies"]}, {b4.ROOT_SET_AUTHOR})                      # NEG-: the loss-aware text is not written for roots that were not run
        self.assertNotIn("loss-aware", r["root_set"])

    def test_the_scheme_of_0_7_6_can_still_be_named(self):
        # 0.7.6 ran the author's roots WITH the outgroup root in the primary set: reproducible, and labelled as such
        r = b4.process_tree(T.graph(), "T_rec", T.ST_TXT, ["NY", "NX"], outgroup=["Fix_out"], roots=b4.AUTHOR_ROOTS, outgroup_primary=True)
        self.assertEqual(r["root_specs"], ["min_dup", {"outgroup": ["Fix_out"]}]); self.assertIn("|every_fewest_duplication_root+outgroup|", r["scheme"])
        self.assertIn("outgroup root (as run in 0.7.6)", r["root_set"])

    def test_every_loss_aware_root_is_a_fewest_duplication_root(self):
        # the loss-aware roots are a subset of the fewest-duplication roots: a copy grouped under the author's rule is grouped under the
        # loss-aware rule too (same primary roots apart from the outgroup root, compared here without an outgroup)
        a = b4.process_tree(T.graph(), "T_rec", T.ST_TXT, ["NX"], **b4.root_rule(AUTHOR))
        h = b4.process_tree(T.graph(), "T_rec", T.ST_TXT, ["NX"], **b4.root_rule(H19))
        ga = {c["copy_id"] for c in a["copies"] if c["group"]}; gh = {c["copy_id"] for c in h["copies"] if c["group"]}
        self.assertLessEqual(ga, gh)
        self.assertTrue(all(c["assignment_cause"] == "unresolved_by_root" for c in a["copies"] if c["copy_id"] in gh - ga))

    def test_unknown_rule_stops(self):
        with self.assertRaises(KeyError):
            b4.root_rule("midpoint_only")
        self.assertEqual(b4.root_set_label(["midpoint"]), "roots midpoint (every tie kept; + outgroup root where applicable)")


class TestPlantedCellsUnderTheAuthorRule(unittest.TestCase):
    """the 11 planted cells (seed 20261130, first 20 replicates) with the author's rule as the stored scheme (fewest-duplication roots only).
    The numbers below are PINS of this fixed-seed run (regression values), read against the planted truth of each cell:
      NEG-  no cell has a wrong group written stable, also LIMIT-1 (reciprocal loss), which the loss-aware scheme wrote wrong and stable in 20 of 20;
      POS-  duplications before the Gar-Mac split come back in B4-1, B4-5, B4-10 (>= 0.80); B4-6 (Mac lost from one paralogue) reaches 0.70,
            BELOW the 0.80 threshold (the loss-aware scheme: 0.95); B4-7 (low support on other branches) is right in 0.40 and returned as residual in 0.55;
      consequence of the rule: a duplication AFTER the split (B4-2, B4-3, B4-4, B4-8) is never returned as a group: recovery 0 of 20, where the
            loss-aware scheme recovered 20 of 20. By design of the author's rule; stated, not hidden."""
    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, os.path.join(CODE, "validation"))
        import b4_planted_cells as PC
        cls.sptree = PC.SPTREE
        rows, _ = PC.run_cells(20, root_rule=AUTHOR)
        cls.core = {r["cell"].split(" ")[0]: r for r in rows if r["root_set"].startswith("STORED SCHEME")}
        cls.label = {r["root_set"] for r in rows if r["root_set"].startswith("STORED SCHEME")}

    def get(self, cell):
        r = self.core[cell]
        return (r["right_partition"], r["returned_as_residual_not_stable"], r["unresolved_by_root_no_wrong_claim"], r["wrong_and_stable"])

    def test_the_species_tree_fixture_is_found_and_the_label_names_the_rule(self):
        self.assertTrue(os.path.exists(self.sptree), self.sptree)
        self.assertEqual(self.label, {"STORED SCHEME: " + b4.ROOT_SET_AUTHOR + "; residual kind carried"})

    def test_NEG_no_cell_has_a_wrong_and_stable_group(self):
        self.assertEqual(len(self.core), 11)
        self.assertEqual({c: r["wrong_and_stable"] for c, r in self.core.items() if r["wrong_and_stable"] != 0.0}, {})

    def test_NEG_reciprocal_loss_is_unresolved_not_wrong_and_stable(self):
        self.assertEqual(self.get("LIMIT-1"), (0.0, 0.0, 1.0, 0.0))

    def test_POS_duplications_before_the_split_come_back_at_or_above_the_threshold(self):
        for c, right in (("B4-1", 0.95), ("B4-5", 1.0), ("B4-10", 0.85)):
            self.assertEqual(self.core[c]["right_partition"], right, c); self.assertGreaterEqual(right, 0.80)

    def test_B4_6_is_below_the_threshold_and_B4_7_is_mostly_residual(self):
        self.assertEqual(self.get("B4-6"), (0.7, 0.0, 0.3, 0.0)); self.assertLess(self.core["B4-6"]["right_partition"], 0.80)
        self.assertEqual(self.get("B4-7"), (0.4, 0.55, 0.05, 0.0))
        self.assertEqual(self.get("B4-9"), (0.0, 0.0, 1.0, 0.0))

    def test_duplications_after_the_split_are_reported_unresolved_not_grouped(self):
        for c in ("B4-2", "B4-3", "B4-4", "B4-8"):
            self.assertEqual(self.get(c), (0.0, 0.0, 1.0, 0.0), c)


if __name__ == "__main__":
    unittest.main()

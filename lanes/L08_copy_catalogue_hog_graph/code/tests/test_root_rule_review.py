"""Root rule by name (review branch of 2026-12-08): the author's rule can be selected, the labels of the tables follow the roots
that were run. Since 0.7.6 the author's rule is the default; the earlier loss-aware scheme (decision H19) stays selectable. Synthetic tree with a planted history only.

    python -B -W error -m unittest tests.test_root_rule_review -v        (from the code folder)
"""
import os, sys, unittest
sys.dont_write_bytecode = True
CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, CODE)
from gfcgraph import b4
from tests import test_reconcile as T


class TestRootRule(unittest.TestCase):
    def test_default_is_the_author_rule_since_0_7_6(self):
        self.assertEqual(b4.ROOT_RULE_DEFAULT, "author_2026-11-29"); self.assertEqual(b4.CORE_ROOTS, ("min_dup",))
        self.assertEqual(b4.root_rule(), dict(roots=("min_dup",), sensitivity_roots=("min_dup", "min_dup_min_loss", "midpoint")))
        r = b4.process_tree(T.graph(), "T_rec", T.ST_TXT, ["NY", "NX"], outgroup=["Fix_out"])           # no roots named: the default
        self.assertEqual(r["root_specs"], ["min_dup", {"outgroup": ["Fix_out"]}])
        self.assertEqual(r["root_set"], b4.ROOT_SET_AUTHOR); self.assertIn("|every_fewest_duplication_root+outgroup|", r["scheme"])
        self.assertTrue(r["scheme"].endswith("gfcgraph_0.7.6"))

    def test_the_earlier_loss_aware_scheme_stays_selectable(self):
        r = b4.process_tree(T.graph(), "T_rec", T.ST_TXT, ["NY", "NX"], outgroup=["Fix_out"], **b4.root_rule("H19_loss_aware_2026-12-01"))
        self.assertEqual(r["root_specs"], ["min_dup_min_loss", {"outgroup": ["Fix_out"]}])
        self.assertEqual(r["root_set"], b4.ROOT_SET_LOSS_AWARE); self.assertIn("|every_loss_aware_root+outgroup|", r["scheme"])
        self.assertEqual({c["root_set"] for c in r["copies"]}, {b4.ROOT_SET_LOSS_AWARE})

    def test_author_rule_runs_the_fewest_duplication_roots_and_says_so(self):
        r = b4.process_tree(T.graph(), "T_rec", T.ST_TXT, ["NY", "NX"], outgroup=["Fix_out"], **b4.root_rule("author_2026-11-29"))
        self.assertEqual(r["root_specs"], ["min_dup", {"outgroup": ["Fix_out"]}])
        self.assertEqual(r["sensitivity_root_specs"], ["min_dup", "min_dup_min_loss", "midpoint", {"outgroup": ["Fix_out"]}])
        self.assertEqual(r["root_set"], b4.ROOT_SET_AUTHOR); self.assertIn("|every_fewest_duplication_root+outgroup|", r["scheme"])
        self.assertEqual({c["root_set"] for c in r["copies"]}, {b4.ROOT_SET_AUTHOR})          # NEG-: the loss-aware text is not written for roots that were not run
        self.assertNotIn("loss-aware", r["root_set"])

    def test_every_loss_aware_root_is_a_fewest_duplication_root(self):
        # the loss-aware roots are a subset of the fewest-duplication roots, so a copy grouped under the author's rule is grouped
        # under the loss-aware rule too, and never the other way round by construction: copies that lose their group are 'unresolved_by_root'
        a = b4.process_tree(T.graph(), "T_rec", T.ST_TXT, ["NX"], **b4.root_rule("author_2026-11-29"))
        h = b4.process_tree(T.graph(), "T_rec", T.ST_TXT, ["NX"], **b4.root_rule("H19_loss_aware_2026-12-01"))
        ga = {c["copy_id"] for c in a["copies"] if c["group"]}; gh = {c["copy_id"] for c in h["copies"] if c["group"]}
        self.assertLessEqual(ga, gh)
        lost = gh - ga
        self.assertTrue(all(c["assignment_cause"] == "unresolved_by_root" for c in a["copies"] if c["copy_id"] in lost))

    def test_unknown_rule_stops(self):
        with self.assertRaises(KeyError):
            b4.root_rule("midpoint_only")
        self.assertEqual(b4.root_set_label(["midpoint"]), "roots midpoint (every tie kept; + outgroup root where applicable)")


@unittest.skipUnless(os.path.exists(os.path.join(CODE, "fixtures", "family_trim", "trees", "species_tree_17sp_ASTRAL_collapsed.nwk")),
                     "species tree of the planted cells (real-data fixture folder) not in this copy")
class TestPlantedCellsUnderTheAuthorRule(unittest.TestCase):
    """the 11 planted cells (seed 20261130, first 20 replicates) with the author's rule as the stored scheme. POS-: duplications before the
    Gar-Mac split come back; NEG-: no cell has a wrong group written stable; stated consequence of the rule: a duplication AFTER the split
    leaves its copies unresolved by root (the loss-aware roots resolved them: cells B4-2, B4-3, B4-4, B4-8)."""
    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, os.path.join(CODE, "validation"))
        import b4_planted_cells as PC
        rows, _ = PC.run_cells(20, root_rule="author_2026-11-29")
        cls.core = {r["cell"].split(" ")[0]: r for r in rows if r["root_set"].startswith("STORED SCHEME")}
        cls.label = {r["root_set"] for r in rows if r["root_set"].startswith("STORED SCHEME")}

    def test_label_names_the_rule(self):
        self.assertEqual(self.label, {"STORED SCHEME: " + b4.ROOT_SET_AUTHOR + "; residual kind carried"})

    def test_NEG_no_cell_has_a_wrong_and_stable_group(self):
        self.assertEqual(len(self.core), 11)
        self.assertEqual({c: r["wrong_and_stable"] for c, r in self.core.items() if r["wrong_and_stable"] != 0.0}, {})

    def test_POS_duplications_before_the_split_come_back(self):
        self.assertEqual({c: self.core[c]["right_partition"] for c in ("B4-1", "B4-5", "B4-10")}, {"B4-1": 0.95, "B4-5": 1.0, "B4-10": 0.85})

    def test_duplications_after_the_split_are_reported_unresolved_not_grouped(self):
        for c in ("B4-2", "B4-3", "B4-4", "B4-8"):
            self.assertEqual((self.core[c]["right_partition"], self.core[c]["unresolved_by_root_no_wrong_claim"]), (0.0, 1.0), c)


if __name__ == "__main__":
    unittest.main()

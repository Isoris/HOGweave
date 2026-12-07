"""Root rule by name (review branch of 2026-12-08): the author's rule can be selected, the labels of the tables follow the roots
that were run, and the default (loss-aware roots, decision H19) is unchanged. Synthetic tree with a planted history only.

    python -B -W error -m unittest tests.test_root_rule_review -v        (from the code folder)
"""
import os, sys, unittest
sys.dont_write_bytecode = True
CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, CODE)
from gfcgraph import b4
from tests import test_reconcile as T


class TestRootRule(unittest.TestCase):
    def test_default_is_unchanged(self):
        self.assertEqual(b4.ROOT_RULE_DEFAULT, "H19_loss_aware_2026-12-01")
        self.assertEqual(b4.root_rule(), dict(roots=("min_dup_min_loss",), sensitivity_roots=("min_dup", "min_dup_min_loss", "midpoint")))
        r = b4.process_tree(T.graph(), "T_rec", T.ST_TXT, ["NY", "NX"], outgroup=["Fix_out"])
        self.assertEqual(r["root_set"], b4.ROOT_SET_CORE); self.assertIn("|every_loss_aware_root+outgroup|", r["scheme"])
        self.assertEqual({c["root_set"] for c in r["copies"]}, {b4.ROOT_SET_CORE})

    def test_author_rule_runs_the_fewest_duplication_roots_and_says_so(self):
        r = b4.process_tree(T.graph(), "T_rec", T.ST_TXT, ["NY", "NX"], outgroup=["Fix_out"], **b4.root_rule("author_2026-11-29"))
        self.assertEqual(r["root_specs"], ["min_dup", {"outgroup": ["Fix_out"]}])
        self.assertEqual(r["sensitivity_root_specs"], ["min_dup", "min_dup_min_loss", "midpoint", {"outgroup": ["Fix_out"]}])
        self.assertEqual(r["root_set"], b4.ROOT_SET_AUTHOR); self.assertIn("|every_root_of_min_dup+outgroup|", r["scheme"])
        self.assertEqual({c["root_set"] for c in r["copies"]}, {b4.ROOT_SET_AUTHOR})          # NEG-: the loss-aware text is not written for roots that were not run
        self.assertNotIn("loss-aware", r["root_set"])

    def test_every_loss_aware_root_is_a_fewest_duplication_root(self):
        # the loss-aware roots are a subset of the fewest-duplication roots, so a copy grouped under the author's rule is grouped
        # under the loss-aware rule too, and never the other way round by construction: copies that lose their group are 'unresolved_by_root'
        a = b4.process_tree(T.graph(), "T_rec", T.ST_TXT, ["NX"], **b4.root_rule("author_2026-11-29"))
        h = b4.process_tree(T.graph(), "T_rec", T.ST_TXT, ["NX"])
        ga = {c["copy_id"] for c in a["copies"] if c["group"]}; gh = {c["copy_id"] for c in h["copies"] if c["group"]}
        self.assertLessEqual(ga, gh)
        lost = gh - ga
        self.assertTrue(all(c["assignment_cause"] == "unresolved_by_root" for c in a["copies"] if c["copy_id"] in lost))

    def test_unknown_rule_stops(self):
        with self.assertRaises(KeyError):
            b4.root_rule("midpoint_only")
        self.assertEqual(b4.root_set_label(["midpoint"]), "roots midpoint (every tie kept; + outgroup root where applicable)")


if __name__ == "__main__":
    unittest.main()

"""Tests on the frozen cuts of the two pilot families (fixtures/family_trim, fixtures/family_ctl): candidate repertoire ->
physical copies -> membership state -> tree eligibility -> export. Real annotation rows, cut for the test; the numbers are
regression values of the METHOD on an unfrozen catalogue, not family counts. Outgroup sequences and multi-k are not read here.

    python -B -m unittest tests.test_family_cuts -v
"""
import json, os, sys, tempfile, unittest
sys.dont_write_bytecode = True
CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, CODE); sys.path.insert(0, os.path.join(CODE, "validation"))
import gfcgraph as G
import b2_family_repertoire as B2


class FamilyCase:
    name = None; fix = None

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.g, cls.el, cls.man = B2.run_family(cls.name, os.path.join(CODE, "fixtures", cls.fix), cls.tmp.name, outgroups=False, multik=False)
        cls.cat = [r for r in cls.el if r.get("catalogue") and r.get("copy_id") and not r["seq_id"].startswith(("L13|", "H1|", "ADD|"))]

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_POS_gate_passes_and_every_candidate_record_is_kept(self):
        G.gate(self.g)
        ev = self.g.nodes_of("evidence")
        self.assertTrue(all(self.g.targets(e, "evidence_of") or self.g.targets(e, "alt_model_of") for e in ev))
        self.assertEqual(len(self.el), self.man["candidates"]["rows"])

    def test_POS_copies_in_the_excluded_interval_are_flagged_ineligible_and_absent_from_the_view(self):
        ex = [r for r in self.cat if r["excluded"]]
        self.assertEqual(sorted(r["copy_id"] for r in ex), self.man["excluded_interval_copies"]); self.assertTrue(ex)
        self.assertTrue(all((not r["eligible"]) and "copy in an excluded assembly interval" in r["reasons"] for r in ex))
        vid = [v for k, v in self.g.meta["views"].items()]; in_view = {r["copy_id"] for v in self.g.meta["views"] for r in G.view_table(self.g, v)}
        self.assertFalse({r["copy_id"] for r in ex} & in_view)

    def test_NEG_nothing_without_a_protein_or_rejected_is_a_tree_input_and_it_stays_listed(self):
        for r in self.cat:
            if r["eligible"]:
                self.assertTrue(r["sequence"]); self.assertIn(r["membership_state"], ("supported", "candidate")); self.assertFalse(r["excluded"])
            else:
                self.assertTrue(r["reasons"]); self.assertEqual(r["tree_state"], "not_in_tree")
        self.assertEqual(len({r["leaf_id"] for r in self.el if r["eligible"]}), sum(1 for r in self.el if r["eligible"]))

    def test_regression_counts_of_the_cut(self):
        m = self.man
        self.assertEqual((m["catalogue_copies"], m["catalogue_copies_eligible"], m["catalogue_copies_by_state"]), self.expected)

    def test_long_spliced_alignment_rule_on_the_cut_and_the_counts_before_it(self):
        """2026-12-01: the rows excluded by the rule are kept, flagged and named; with the rule off the cut gives the counts of 2026-11-29, and the tree inputs are the same"""
        N = self.g.nodes; lr = [c for c in self.g.nodes_of("copy") if "long_spliced_alignment" in N[c]["flags"]]
        self.assertEqual(len(lr), self.long_rows); self.assertTrue(all(N[c]["excluded"] and N[c]["end"] - N[c]["start"] + 1 > 30000 and N[c]["copy_class"] == "unannotated candidate" for c in lr))
        self.assertFalse([r for r in self.el if r["eligible"] and r.get("copy_id") in set(lr)])
        from gfcgraph import settings as S
        old = S.DEFAULTS["long_spliced_alignment_max_span_bp"]; S.DEFAULTS["long_spliced_alignment_max_span_bp"] = None
        try:
            with tempfile.TemporaryDirectory() as tmp:
                g0, el0, m0 = B2.run_family(self.name, os.path.join(CODE, "fixtures", self.fix), tmp, outgroups=False, multik=False)
        finally:
            S.DEFAULTS["long_spliced_alignment_max_span_bp"] = old
        self.assertEqual((m0["catalogue_copies"], m0["catalogue_copies_eligible"], m0["catalogue_copies_by_state"]), self.expected_rule_off)
        key = lambda el: sorted((r["leaf_id"], r["copy_id"], r.get("sequence", "")) for r in el if r["eligible"])
        self.assertEqual(key(el0), key(self.el))                               # same tree-eligible copies, leaf ids and sequences with and without the rule


class TestTRIMCut(FamilyCase, unittest.TestCase):
    name = "TRIM"; fix = "family_trim"
    # 2026-12-01, long spliced alignment rule (settings.long_spliced_alignment_max_span_bp = 30000, item HOG.FC03.I065): 21 candidate rows longer than 30 kb are
    # now excluded rows of the table (9 of them were dissolved or merged before). Tree-eligible copies unchanged (204 / 158). Values before the rule:
    # (852, {"Gar": 204, "Mac": 158}, {"Gar": {"supported": 136, "candidate": 170, "rejected": 151}, "Mac": {"supported": 121, "candidate": 151, "rejected": 123}})
    expected = (861, {"Gar": 204, "Mac": 158}, {"Gar": {"supported": 137, "candidate": 171, "rejected": 151}, "Mac": {"supported": 125, "candidate": 154, "rejected": 123}})
    expected_rule_off = (852, {"Gar": 204, "Mac": 158}, {"Gar": {"supported": 136, "candidate": 170, "rejected": 151}, "Mac": {"supported": 121, "candidate": 151, "rejected": 123}})
    long_rows = 21


class TestCTLCut(FamilyCase, unittest.TestCase):
    name = "CTL"; fix = "family_ctl"
    # 2026-12-01, long spliced alignment rule: 90 candidate rows longer than 30 kb are now excluded rows (60 of them were dissolved or merged before).
    # Tree-eligible copies unchanged (170 / 125). Values before the rule:
    # (1791, {"Gar": 170, "Mac": 125}, {"Gar": {"supported": 128, "candidate": 240, "rejected": 315}, "Mac": {"supported": 137, "candidate": 231, "rejected": 740}})
    expected = (1850, {"Gar": 170, "Mac": 125}, {"Gar": {"supported": 136, "candidate": 243, "rejected": 326}, "Mac": {"supported": 158, "candidate": 233, "rejected": 754}})
    expected_rule_off = (1791, {"Gar": 170, "Mac": 125}, {"Gar": {"supported": 128, "candidate": 240, "rejected": 315}, "Mac": {"supported": 137, "candidate": 231, "rejected": 740}})
    long_rows = 90

    def test_POS_the_mac_LG15_copies_come_out_flagged(self):
        ex = [r["copy_id"] for r in self.cat if r["excluded"] and r["copy_class"] == "annotated protein-coding"]
        self.assertEqual(len(ex), 5); self.assertTrue(all(self.g.nodes[c]["chrom"] == "C_mac_LG15" for c in ex))


if __name__ == "__main__":
    unittest.main(verbosity=2)

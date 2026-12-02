"""The rules of the fix round of 3 Dec 2026: nc, SD member rule, counterpart state, module text, tiers, dictionary units, index cache. Synthetic values only.
  cd tests ; python -B -X utf8 -W ignore -m unittest test_export test_fix_rules -v"""
import os, sys, shutil, tempfile, unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "code"))
sys.dont_write_bytecode = True
from hogweave_export import util as U


class FixRules(unittest.TestCase):
    def test_nc_token(self):
        from hogweave_export.orgsd import nc_text, nc_row
        self.assertEqual(nc_text("C+ B+ BP+ J+ I+ uBG+ J+"), "C+ B+ BP+ J+ I+ nc+ J+")
        self.assertEqual(nc_text("uA- A+ uFE."), "nc- A+ nc.")
        self.assertEqual(nc_text("UA+ AU+ B-"), "UA+ AU+ B-")          # a class whose letters hold U is not an own class
        r = nc_row(dict(unit_kind="member", label_path="uBG", signed_token="uBG+", strand_rel="+", flags="member, no sequence class (no protein: own class uBG in gfcarch)"))
        self.assertEqual((r["label_path"], r["signed_token"], r["flags"]), ("nc", "nc+", "member, no sequence class (no protein)"))
        r = nc_row(dict(unit_kind="member", label_path="no sequence class", signed_token="nc-", strand_rel="-", flags=""))
        self.assertEqual((r["label_path"], r["signed_token"]), ("nc", "nc-"))
        self.assertEqual(nc_row(dict(unit_kind="other_gene", label_path="other_gene", signed_token="", strand_rel="+", flags=""))["label_path"], "other_gene")

    def test_sd_member_rule(self):
        from hogweave_export.orgsd import hold_member
        mem = [("c", 100, 200), ("c", 900, 1000)]
        p = lambda a, b, so=False: dict(A=("c",) + a, B=("c",) + b, self_overlap=so)
        self.assertTrue(hold_member(p((50, 100), (1000, 1200)), mem))          # 1 bp at each end is enough
        self.assertFalse(hold_member(p((50, 99), (1000, 1200)), mem))          # one end holds no member
        self.assertFalse(hold_member(p((100, 950), (150, 1000), True), mem))          # ends that overlap each other do not count
        self.assertTrue(hold_member(p((100, 120), (150, 180)), mem))          # two ends in one member
        self.assertFalse(hold_member(dict(A=("c", 100, 120), B=None, self_overlap=False), mem))

    def test_sd_second_recount(self):
        from hogweave_export.checks import sd_recount
        d = tempfile.mkdtemp()
        try:
            f = os.path.join(d, "sd_pairs.tsv"); cols = ["A_chromosome", "A_start", "A_end", "B_chromosome", "B_start", "B_end"]
            U.write_tsv(f, [dict(zip(cols, ("c", 50, 100, "c", 1000, 1200))), dict(zip(cols, ("c", 120, 130, "x", 1, 2))), dict(zip(cols, ("c", 300, 500, "c", 400, 600)))], cols)
            r = sd_recount(f, [dict(cluster_id="K", chromosome="c", start="100", end="1000")], [dict(cluster_id="K", member_start="100", member_end="200"), dict(cluster_id="K", member_start="900", member_end="1000")])["K"]
            self.assertEqual((r["end"], r["both"], r["both_sep"], r["cont"], r["cont_sep"], r["hold"]), (3, 2, 1, 1, 0, 1))
        finally:
            shutil.rmtree(d)

    def test_module_text(self):
        from hogweave_export.orgsd import module_text, label_call
        w = "candidate module C+ B+ x2 (order test, nominal P 0.01 from 199 draws; BH q 0.08 over the 72 order tests of the run; the copies agree at 4 of 7 positions); copies 36-49"
        t = module_text([w], 4, 5)
        self.assertEqual(t, w + "; 4 more blocks tested, not called"); self.assertEqual(t.count("("), t.count(")"))
        c = label_call(dict(kind="single_gene_run", unit="uA+", n_repeats="4", order_p="0.005", first_member_order="", last_member_order=""))
        self.assertEqual(c, "candidate run of one class nc+ x4 (order test, nominal P 0.005; BH q not computed for this run)"); self.assertNotIn("not given", c)
        c = label_call(dict(kind="multigene_unit_tandem", unit="A+ B+", n_repeats="2", order_p="0.01", first_member_order="35", last_member_order="48"), "0.08")
        self.assertTrue(c.endswith("BH q 0.08); copies 36-49"))
        self.assertEqual(module_text([], 1, 1), "1 block tested, not called")

    def test_counterpart_state(self):
        from hogweave_export.model import Model
        M = Model.__new__(Model)
        k = lambda h, f="F": dict(haplotype=h, family_id=f, partner_clusters=[], hw_state="")
        M.clusters = {"F-G01": k("Gar"), "F-G02": k("Gar"), "F-G03": k("Gar"), "F-M03": k("Mac"), "F-G04": k("Gar"), "F-G05": dict(k("Gar"), partner_clusters=["F-M05"]), "F-G06": k("Gar"), "F-M06": k("Mac")}
        pg = lambda lead, cl, fl, w="c:1-2": dict(lead=lead, clusters=cl, flags=fl, page_id="P_" + lead, windows={"Gar": w, "Mac": w})
        M.page_rows = [pg("F-G01", ["F-G01"], "counterpart region placed from 9 one-to-one pairs of neighbouring genes; no cluster of the class in it (not evidence of absence) | track drawn right to left"),
                       pg("F-G02", ["F-G02"], "counterpart not placed", "counterpart not placed"), pg("F-G03", ["F-G03", "F-M03"], "track drawn right to left"),
                       pg("F-G06", ["F-G06", "F-M06"], "counterpart window of the record from 7 one-to-one pairs | F-M06 lies 21 kb beyond the counterpart window of the record")]
        got = {c: M._counterpart(c, M.clusters[c])[0] for c in M.clusters}
        self.assertEqual(got, {"F-G01": "counterpart_region_placed_no_cluster_of_the_family", "F-G02": "counterpart_not_placed", "F-G03": "counterpart_cluster", "F-M03": "counterpart_cluster", "F-G04": "counterpart_not_placed", "F-G05": "counterpart_cluster",
                               "F-G06": "counterpart_region_placed_no_cluster_of_the_family", "F-M06": "counterpart_not_placed"})
        self.assertFalse(M._counterpart("F-G01", M.clusters["F-G01"])[1].startswith("counterpart not placed"))

    def test_tier_rule(self):
        from hogweave_export.release import copy_tier
        c = dict(counted="yes", has_gene_model="yes", annotated="yes"); a = lambda lab, **k: dict(dict(model_label=lab, internal_stop_codons="0", partial="no", transcript_id="rna-1"), **k)
        self.assertEqual([copy_tier(c, a(x)) for x in ("synonymous", "inframe_deletion", "frameshift", "start_lost", "stop_missing")], ["1", "1", "2", "2", "2"])
        self.assertEqual(copy_tier(c, dict(transcript_id="none: no transcript with CDS", internal_stop_codons="not available")), "2")
        self.assertEqual(copy_tier(c, a("synonymous", internal_stop_codons="1")), "2"); self.assertEqual(copy_tier(dict(c, counted="no"), a("synonymous")), "0"); self.assertEqual(copy_tier(dict(c, has_gene_model="no"), {}), "3")

    def test_dictionary_units(self):
        from hogweave_export import dictionary as D
        self.assertEqual([D.unit_of(x) for x in ("sd_pairs_one_end_in_cluster", "sd_org__sd_pairs_with_an_end_in_cluster", "evidence_tier", "n_shared_groups", "shared_groups", "start", "te_bp_share_of_spacers", "sd_org__cluster_inside_one_SD_end")],
                         ["count", "count", "ordinal 0 to 3 (0 = not counted; 1 to 3 in falling order of evidence)", "count", "none", "bp", "fraction 0 to 1", "none"])
        self.assertIn("candidate_locus", D.allowed(["protein_coding"] * 6000 + ["candidate_locus_no_gene_model"], "text"))

    def test_arcs_stacked(self):
        from hogweave_export.cardfig import stack_arcs
        q = lambda a, b: dict(a=a, b=b)
        st = stack_arcs([q((0, 1), (5, 6)), q((0, 1), (5, 6)), q((0, 1), (5, 6)), q((2, 3), (6, 7))], lambda p: p)
        self.assertEqual(sorted(x[2] for x in st[:3]), [0, 1, 2]); self.assertEqual(st[3][3], 1)

    def test_index_never_beside_the_input(self):
        d = tempfile.mkdtemp(); old = U.CACHE_DIR
        try:
            f = os.path.join(d, "a.fa"); U.write_text(f, ">s1\nACGT\nACGT\nAC\n>s2\nTTTT\n"); U.CACHE_DIR = os.path.join(d, "cache")
            fa = U.Fasta(f); self.assertEqual(fa.fetch("s1", 4, 9), "TACGTA"); fa.close(); self.assertFalse(os.path.exists(f + ".fai")); self.assertTrue(os.listdir(U.CACHE_DIR))
            g = os.path.join(d, "b.fa"); U.write_text(g, ">s1\nACGT\nAC\nACGT\n")
            with self.assertRaises(SystemExit):
                U.Fasta(g)
        finally:
            U.CACHE_DIR = old; shutil.rmtree(d)

    def test_yes_no(self):
        self.assertEqual([U.clean(x) for x in (True, "True", "False", "Trueish")], ["yes", "yes", "no", "Trueish"])


if __name__ == "__main__":
    unittest.main()

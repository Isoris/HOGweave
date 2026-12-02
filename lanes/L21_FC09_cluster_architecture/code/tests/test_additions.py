"""Unit tests of the gfcarch 0.2.0 additions (A1-A10). Fixture evidence only.
Run from code\\:  python -B -W error -m unittest tests.test_additions"""
import hashlib
import math
import os
import random
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

import numpy as np                                     # noqa: E402

from gfcarch import additions as A                     # noqa: E402
from gfcarch import additions_fixture as X             # noqa: E402
from gfcarch import controls as C                      # noqa: E402
from gfcarch.paths import members                      # noqa: E402

# md5 of the gfcarch 0.1.0 modules as they made the four runs of 30 Nov (recorded 2026-12-01 before any addition was written)
MD5_010 = {"alt_tables.py": "96166924b153c61c3d2b2787db1900f4", "config.py": "e19a9eb21b079b758902781bc923c64e",
           "controls.py": "a3473b0c32140015df58ffa19184a144", "features.py": "794702ebc047153424b98e7e181191af",
           "figures.py": "59d1bc7a171729f9063ca2c6d79bf207", "fixture.py": "48b94e6ca0bc314873dac8367ea7fbf6",
           "homolog.py": "becd825f548e38a6c3d7d1612815a9d1", "inputs.py": "4a7f01843874335fa7481d1b9af9fac9",
           "modules.py": "a75743cc0ca1825f9cbc84310a909528", "paths.py": "140f388478993424db161ef12b946a00",
           "pipeline.py": "25b496dbcd0a60d593ba58c3d85aa7a2", "selftest.py": "0c027af08be45400f60079190c7b2f7e",
           "seqclass.py": "a531298604e99170f469cc54a1d97a15", "shape.py": "71722b272809ab86866acffc88a679c9",
           "w37_lib.py": "ccc5101a4da33aba45c27e25b08d8954"}


class TestRegression(unittest.TestCase):
    def test_modules_of_010_are_byte_identical(self):
        d = os.path.join(os.path.dirname(HERE), "gfcarch")
        for f, m in MD5_010.items():
            with open(os.path.join(d, f), "rb") as fh:
                self.assertEqual(hashlib.md5(fh.read()).hexdigest(), m, f"{f} was changed: the runs of 30 Nov would not reproduce")

    def test_no_added_feature_is_predeclared(self):
        self.assertTrue(all(r["predeclared_in_shape_model"] is False for r in A.dictionary_rows()))
        from gfcarch import features as F
        self.assertFalse(set(A.ADD_F_NAMES) & set(F.F_NAMES))


class TestA1(unittest.TestCase):
    def test_h2b_like_exact(self):
        u, _, _ = X.h2b_like()
        v = A.multi_family(u)
        self.assertEqual(v["n_other_catalogue_families"], 3)
        self.assertAlmostEqual(v["other_family_gene_share"], 3 / 5)
        self.assertAlmostEqual(v["steps_with_other_family_fraction"], 3 / 5)
        self.assertEqual(v["n_intervening_genes_between_members"], 5)

    def test_unrelated_genes_exact(self):
        u, _, _ = X.unrelated_like()
        v = A.multi_family(u)
        self.assertEqual((v["n_other_catalogue_families"], v["other_family_gene_share"], v["steps_with_other_family_fraction"]), (0, 0.0, 0.0))

    def test_no_intervening_gene_is_nan_not_zero(self):
        u, _, _ = C.make_locus(["A+"] * 4)
        self.assertTrue(math.isnan(A.multi_family(u)["other_family_gene_share"]))

    def test_reversal_invariant(self):
        for u, r, _, _ in X.reversal_pairs():
            a, b = A.multi_family(u), A.multi_family(r)
            for k in ("n_other_catalogue_families", "other_family_gene_share", "steps_with_other_family_fraction"):
                self.assertTrue(a[k] == b[k] or (math.isnan(a[k]) and math.isnan(b[k])), k)


class TestA2(unittest.TestCase):
    def test_two_planted_subarrays_found_at_the_gap(self):
        rng = random.Random(1)
        u, _, _ = X.two_subarrays(3, rng)
        s = A.spacing_segments(u, rng)
        self.assertEqual(s["segments"], [(0, 2), (3, 5)])
        self.assertEqual(s["boundaries"][0]["gap_bp"], 300000)
        self.assertAlmostEqual(s["largest_subarray_share"], 0.5)
        self.assertLessEqual(s["spacing_cp_p"], 0.01)

    def test_three_subarrays(self):
        rng = random.Random(2)
        sp = [4000, 5000, 250000, 5000, 6000, 4000, 400000, 5000, 4500]
        u, _, _ = C.make_locus(["A+"] * 10, spacing=sp)
        s = A.spacing_segments(u, rng)
        self.assertEqual(s["segments"], [(0, 2), (3, 6), (7, 9)])

    def test_regular_and_gradient_not_cut(self):
        rng = random.Random(3)
        for gen in (X.regular_array, X.gradient_array):
            u, _, _ = gen(12, rng)
            self.assertEqual(A.spacing_segments(u, rng)["n_subarrays"], 1, gen.__name__)

    def test_below_six_not_tested_and_nan(self):
        u, _, _ = C.make_locus(["A+"] * 5, spacing=[1000, 1000, 500000, 1000])
        s = A.spacing_segments(u, random.Random(1))
        self.assertFalse(s["spacing_cp_tested"])
        self.assertTrue(math.isnan(s["n_subarrays"]))

    def test_contrast_reversal_invariant(self):
        for u, r, _, _ in X.reversal_pairs():
            a, b = A.spacing_segments(u, random.Random(5)), A.spacing_segments(r, random.Random(5))
            if a["spacing_cp_tested"]:
                self.assertAlmostEqual(a["spacing_cp_contrast"], b["spacing_cp_contrast"], places=9)

    def test_class_blocks_and_shuffle(self):
        rng = random.Random(4)
        u, lab, _ = X.class_blocks(10, rng)
        cs = A.class_segments([lab[x["gene_id"]] for x in u], rng)
        self.assertEqual(cs["segments"], [(0, 9), (10, 19)])
        self.assertAlmostEqual(cs["top_jsd"], 1.0)
        one = A.class_segments(["A"] * 12, rng)
        self.assertFalse(one["tested"])

    def test_proxy_rule_of_L39(self):
        u, _, _ = C.make_locus(["A+"] * 6, spacing=[5000, 5000, 300000, 5000, 5000])
        self.assertTrue(A.largest_gap_proxy(u))
        u, _, _ = C.make_locus(["A+"] * 6, spacing=[5000, 5000, 20000, 5000, 5000])
        self.assertFalse(A.largest_gap_proxy(u))


class TestA3(unittest.TestCase):
    def test_monotone_supported_random_not(self):
        rng = random.Random(7)
        u, _, _ = X.gradient_array(10, rng)
        t = A.spacing_trend(u, rng)
        self.assertAlmostEqual(t["spacing_trend_abs_rho"], 1.0)
        self.assertTrue(t["spacing_trend_supported"])
        u, _, _ = X.regular_array(10, rng)
        self.assertFalse(A.spacing_trend(u, rng)["spacing_trend_supported"])

    def test_sign_flips_abs_kept_on_reversal(self):
        for u, r, _, _ in X.reversal_pairs():
            a, b = A.spacing_trend(u, random.Random(1)), A.spacing_trend(r, random.Random(1))
            if a["spacing_trend_tested"]:
                self.assertAlmostEqual(a["spacing_trend_abs_rho"], b["spacing_trend_abs_rho"], places=9)
                self.assertAlmostEqual(a["spacing_trend_rho_chrom_order"], -b["spacing_trend_rho_chrom_order"], places=9)

    def test_too_few_steps_not_tested(self):
        u, _, _ = C.make_locus(["A+"] * 6)
        t = A.spacing_trend(u, random.Random(1))
        self.assertFalse(t["spacing_trend_tested"])
        self.assertIsNone(t["spacing_trend_supported"])


class TestA4(unittest.TestCase):
    def test_kmers_equal_naive(self):
        rng = random.Random(9)
        s = X.dna(400, rng)
        s = s[:100] + "N" + s[101:]
        for k in (13, 20):
            naive = set()
            for i in range(len(s) - k + 1):
                w = s[i:i + k]
                if "N" in w:
                    continue
                naive.add(min(w, A.revcomp_seq(w)))
            got = A.canon_kmers(A.encode(s), k)
            self.assertEqual(len(got), len(naive))
            # the 2-bit code of a k-mer orders like the string (A < C < G < T), so the canonical choice is the same
            enc = sorted(int("".join(str("ACGT".index(c)) for c in w), 4) for w in naive)
            self.assertEqual([int(x) for x in got], enc)

    def test_identical_insertion_shuffled(self):
        rows = {(r["i"], r["j"]): r for r in A.spacer_matrix(X.spacer_fixture())}
        self.assertEqual(rows[(0, 1)]["c20"], 1.0)
        self.assertEqual(rows[(0, 2)]["c20"], 1.0)                 # reverse complement copy: canonical k-mers
        self.assertGreaterEqual(rows[(0, 3)]["c20"], (2981 - 19) / 2981 - 1e-9)   # at most 19 20-mers cross the insertion point
        self.assertLess(rows[(0, 3)]["c20"], 1.0)
        self.assertEqual(rows[(0, 4)]["c20"], 0.0)                 # NEG- shuffled bases
        self.assertLess(rows[(0, 4)]["c13"], 0.01)

    def test_nt_alignment(self):
        el = X.spacer_fixture()
        idn, cov, strand = A.nt_align(el[0]["seq"][:1200], el[2]["seq"][-1200:])
        self.assertEqual((round(idn, 3), round(cov, 3), strand), (1.0, 1.0, "-"))
        idn, cov, _ = A.nt_align(el[0]["seq"][:1200], el[4]["seq"][:1200])
        self.assertLess(cov, 0.1)

    def test_te_excluded_variant(self):
        rng = random.Random(3)
        te = X.dna(800, rng)
        a, b = X.dna(1500, rng), X.dna(1500, rng)
        el = [dict(idx=0, name="a", seq=a + te + a[:200], masked_seq=a + "N" * 800 + a[:200]),
              dict(idx=1, name="b", seq=b + te, masked_seq=b + "N" * 800)]
        r = A.spacer_matrix(el)[0]
        self.assertGreater(r["c20"], 0.3)                          # the shared TE copy
        self.assertEqual(r["c20_te_excluded"], 0.0)

    def test_features_from_pairs(self):
        el = X.spacer_fixture()[:4]
        sp = A.spacer_matrix(el)
        u, lab, sim = C.make_locus(["A+"] * 5)
        f = A.spacer_features(sp, [], members(u), sim)
        self.assertAlmostEqual(f["spacer_sim_median"], 1.0, places=2)
        self.assertAlmostEqual(f["spacer_minus_gene_sim"], 1.0 - 0.9, places=2)
        self.assertTrue(math.isnan(f["gene_body_sim_median"]))


class TestA5A9(unittest.TestCase):
    def test_te_known_answer(self):
        u, hits = X.te_fixture()
        f, rows = A.te_features(u, hits, chrom_te_share=0.2)
        self.assertAlmostEqual(f["te_bp_share_of_spacers"], 1000 / 9000)
        self.assertAlmostEqual(f["steps_with_te_fraction"], 1 / 3)
        self.assertAlmostEqual(f["te_bp_share_of_member_bodies"], 600 / 6000)
        self.assertAlmostEqual(f["te_share_spacers_over_chrom"], (1000 / 9000) / 0.2)
        ctx = {r["te_entry"]: r["context"] for r in rows}
        self.assertEqual(ctx["TE_one"], "inside a step (intergenic)")
        self.assertTrue(ctx["TE_two"].startswith("overlaps a member gene"))
        self.assertNotIn("TE_short", ctx)

    def test_sd_blocks_known_answer(self):
        u, pairs = X.sd_fixture()
        f, rows = A.sd_blocks(u, pairs)
        self.assertEqual((f["n_intra_cluster_sd_pairs"], f["n_intra_cluster_blocks"], f["n_intra_cluster_blocks_ge2_members"],
                          f["members_in_intra_cluster_sd_blocks"]), (2, 3, 3, 6))
        self.assertAlmostEqual(f["members_in_intra_cluster_sd_blocks_share"], 0.75)
        self.assertEqual(f["intra_cluster_sd_pairs_member_in_both_copies"], 2)

    def test_integrity_states(self):
        self.assertEqual(A.integrity_state(float("nan")), "tree_eligible_model")
        self.assertEqual(A.integrity_state("fragment: length 198 < 0.5 x median 544.5"), "fragment")
        self.assertEqual(A.integrity_state("no protein sequence (annotated protein-coding)"), "no_protein_in_panel")
        u, _, _ = C.make_locus(["A+"] * 4)
        ids = [x["gene_id"] for x in u]
        f = A.integrity(u, {ids[0]: "tree_eligible_model", ids[1]: "fragment", ids[2]: "tree_eligible_model"})
        self.assertEqual(f["members_with_L08_state"], 3)
        self.assertAlmostEqual(f["members_fragment_share"], 1 / 3)
        self.assertTrue(math.isnan(A.integrity(u, {})["members_tree_eligible_share"]))


class TestA6A10Flags(unittest.TestCase):
    def test_family_test_pos_and_neg(self):
        rng = np.random.default_rng(1)
        Xm, fam, chrom = X.family_fixture(rng, planted=True)
        res, rows = A.family_similarity_test(Xm, fam, chrom, rng, n_perm=499)
        self.assertEqual(res["p_more_alike_than_permuted_labels"], 1 / 500)
        self.assertEqual(len(rows), 3)
        Xm, fam, chrom = X.family_fixture(rng, planted=False)
        res, _ = A.family_similarity_test(Xm, fam, chrom, rng, n_perm=499)
        self.assertGreater(res["p_more_alike_than_permuted_labels"], 0.05)
        self.assertGreaterEqual(res["p_more_alike_than_permuted_labels"], 1 / 500)

    def test_family_test_same_chromosome_pairs_excluded(self):
        rng = np.random.default_rng(2)
        Xm, fam, chrom = X.family_fixture(rng, planted=True)
        res, _ = A.family_similarity_test(Xm, fam, ["one"] * len(fam), rng, n_perm=99, different_chromosome=True)
        self.assertTrue(res["state"].startswith("not tested"))

    def test_bp_distance_rho(self):
        u, lab, _ = C.make_locus(["A+"] * 6, spacing=[1000, 2000, 4000, 8000, 16000])
        mem = members(u)
        mid = {x["gene_id"]: (x["start0"] + x["end"]) / 2 for x in mem}
        sim = lambda a, b: 1.0 / (1.0 + abs(mid[a] - mid[b]))       # noqa: E731
        rho, _ = A.identity_bp_distance_rho(mem, sim)
        self.assertAlmostEqual(rho, -1.0)
        for uu, r, _l, s in X.reversal_pairs(6):
            a, b = A.identity_bp_distance_rho(members(uu), s)[0], A.identity_bp_distance_rho(members(r), s)[0]
            self.assertTrue((math.isnan(a) and math.isnan(b)) or abs(a - b) < 1e-9)

    def test_flags_engine(self):
        row = {"raw__class_dominance": 0.9, "raw__cooriented_fraction": 1.0, "raw__uninterrupted_step_fraction": 1.0,
               "raw__intervening_unit_fraction": 0.0, "n_subarrays": float("nan"), "module_called_any_cutoff": False}
        fl = A.evaluate_flags(row)
        self.assertIs(fl["P1_homogeneous_tandem"], True)
        self.assertIs(fl["P5_interrupted"], False)
        self.assertIsNone(fl["P6_internally_partitioned"])            # not evaluable, never False
        self.assertIs(fl["P3_composite_periodic"], False)
        self.assertEqual(len(A.FLAG_NAMES), len(set(A.FLAG_NAMES)))

    def test_path_additions_bundle(self):
        rng = random.Random(1)
        u, lab, sim = X.two_subarrays(4, rng)
        f, rows = A.path_additions(u, {"0.7": lab}, sim, rng)
        self.assertEqual(f["n_subarrays"], 2)
        self.assertEqual(sum(r["segmentation"] == "spacing" for r in rows), 2)
        self.assertEqual(rows[0]["n_members"], 4)


class TestControlsQuick(unittest.TestCase):
    def test_cells_at_10_reps(self):
        rows = X.run(reps=10)
        self.assertEqual(len(rows), 29)
        bad = [r for r in rows if not r["passed"] and "OUTSIDE" not in r["note"]]
        self.assertEqual(bad, [], bad)


class TestRunLayerOnTheFixtureRun(unittest.TestCase):
    """the readers and the steps that need no genome sequence, on a gfcarch 0.1.0 run of the synthetic fixture"""

    @classmethod
    def setUpClass(cls):
        import tempfile
        from gfcarch import config as CFG
        from gfcarch import fixture, pipeline
        from gfcarch import additions_run as AR
        cls.AR = AR
        d = tempfile.mkdtemp(prefix="gfcarch_addtest_")
        ov, _, _ = fixture.write(os.path.join(d, "fx"))
        ov["cache_dir"] = os.path.join(d, "cache")
        cls.run_dir = os.path.join(d, "run_fixture")
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")          # the 0.1.0 pipeline itself is not under test here
            pipeline.run(CFG.make(ov), cls.run_dir, nulls=True, log=lambda *a: None)
        cls.before = cls.hashes()
        from gfcarch import additions_fix as XF
        cls._power = dict(XF.FIX["power"])
        XF.FIX["power"] = {"sizes": [8, 25], "folds": [10.0], "reps": 6, "target": 0.8}      # the full power grid takes 2 minutes per call: not a test matter
        cls.ad = AR.Additions(cls.run_dir, os.path.join(d, "out"), os.path.join(d, "big"), log=lambda *a: None, min_free_mb=0, te_dir=None)

    @classmethod
    def hashes(cls):
        out = {}
        for f in sorted(os.listdir(cls.run_dir)):
            p = os.path.join(cls.run_dir, f)
            if os.path.isfile(p):
                with open(p, "rb") as fh:
                    out[f] = hashlib.md5(fh.read()).hexdigest()
        return out

    def test_1_path_step_and_checkpoint_resume(self):
        rows = self.ad.step_path()
        self.assertEqual(len(rows), len(self.ad.R.ids(3)))
        self.assertTrue(all("n_subarrays" in r and "n_other_catalogue_families" in r for r in rows))
        ck = self.AR.Checkpoint(self.ad.big, "path", dict(self.ad.key, te=None), heavy=("te_units",))
        self.assertTrue(all("te_units" not in r for r in ck.done.values()))      # long row lists stay on disk
        self.assertEqual(len(ck.done), len(rows))                 # a second call recomputes nothing
        ck.close()
        rows2 = self.ad.step_path()
        self.assertEqual([r["cluster_id"] for r in rows], [r["cluster_id"] for r in rows2])

    def test_2_matrix_and_flags(self):
        n = self.ad.step_matrix()
        self.assertGreater(n, 0)
        df = self.ad.step_flags()
        self.assertTrue(set(A.FLAG_NAMES) <= set(df.columns))
        self.assertTrue(set(df["P1_homogeneous_tandem"].unique()) <= {True, False, ""})

    def test_3_damage_level_zero_reproduces_the_run(self):
        A.ADD["damage_real"]["draws"] = 2
        try:
            rows = self.ad.step_damage(max_seconds=60)
        finally:
            A.ADD["damage_real"]["draws"] = 30
        self.assertLess(rows[0]["value"], 2e-4)                   # tables hold 6 significant digits
        sh = [r for r in rows if "axis 1" in r["statistic"] and r["level"] == "one member removed"][0]
        self.assertGreater(sh["value"], 0.0)

    def test_4_family_named_plot(self):
        self.ad.step_family()
        self.ad.step_named()
        self.ad.step_plot()
        self.assertTrue(os.path.exists(os.path.join(self.ad.out, "plot_ready", "PLOT_i_fingerprint_map.tsv")))

    def test_9_run_folder_untouched(self):
        self.assertEqual(self.before, self.hashes())

    @classmethod
    def tearDownClass(cls):
        from gfcarch import additions_fix as XF
        XF.FIX["power"] = cls._power


if __name__ == "__main__":
    unittest.main()

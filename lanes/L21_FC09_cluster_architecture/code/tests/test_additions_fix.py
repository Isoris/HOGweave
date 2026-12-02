"""Tests of the fix round after the verifier (gfcarch 0.2.1): one test (or more) per fix U01-U09. Fixture evidence only.
Run from code\\:  python -B -W error -m unittest tests.test_additions_fix"""
import math
import os
import random
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

import numpy as np                                     # noqa: E402

from gfcarch import additions as A                     # noqa: E402
from gfcarch import additions_fix as X                 # noqa: E402
from gfcarch import additions_fixture as FX            # noqa: E402
from gfcarch import controls as C                      # noqa: E402
from gfcarch.paths import reverse_units                # noqa: E402

QUICK = {"structure": dict(X.FIX["structure"], n_draws=199), "power": {"sizes": [8, 40], "folds": [10.0], "reps": 12, "target": 0.8},
         "lowcomplexity_max_period": 6, "agreement": {"n_perm": 499, "size_classes": 4}}


def call(units, seed=1, others_label=None):
    r = X.spacing_structure(units, random.Random(seed), QUICK)
    r["cluster_id"] = "x"
    return r


class TestU01(unittest.TestCase):
    def test_one_long_step_is_not_a_subarray_call(self):
        """the verifier's plant: ONE 150-kb step in 10-kb spacing. Position null: small P; own steps reshuffled: not small."""
        rng = random.Random(3)
        rows = []
        for k in range(12):
            sp = [10000 * math.exp(rng.uniform(-0.2, 0.2)) for _ in range(11)]
            sp[5] = 150000
            u, _, _ = C.make_locus(["A+"] * 12, spacing=sp)
            rows.append(call(u, k))
        # 30 clusters without structure beside them, so that BH has something to correct over
        for k in range(30):
            u, _, _ = FX.random_positions(12, rng)
            rows.append(call(u, 100 + k))
        X.structure_calls(rows, QUICK)
        long_ = rows[:12]
        self.assertTrue(all(r["boundary_step"] == 6 and r["boundary_is_largest_step"] for r in long_))
        self.assertGreaterEqual(sum(r["spacing_structure"] == "one long step" for r in long_), 10)
        self.assertEqual(sum(r["spacing_structure"] == "subarrays" for r in rows), 0)       # the long step alone never makes subarrays
        self.assertTrue(all(r["p_step_shuffle_null"] > 0.05 for r in long_))
        self.assertLessEqual(sum(r["spacing_structure"] != "no boundary" for r in rows[12:]), 2)

    def test_unrelated_genes_in_the_step_are_reported(self):
        sp = [8000] * 9
        sp[4] = 200000
        u, _, _ = C.make_locus(["A+"] * 10, spacing=sp, others={4: 3})
        for x in u:
            if x["unit_kind"] == "other_gene":
                x["other_family_id"] = "GFCX"
        r = call(u)
        self.assertEqual((r["boundary_step"], r["boundary_other_genes"], r["boundary_other_gene_labels"]), (5, 3, "GFCX:3"))
        self.assertEqual((r["boundary_members_left"], r["boundary_members_right"]), (5, 5))

    def test_no_median_of_two_steps(self):
        """the verifier's artefact (ssuh2-like, 6 genes; steps 0 / 10,800 / 4,131 / 0 / 14,834): with the larger step of a 2-step side
        as its summary the 4,131-bp step has a negative contrast and cannot be a boundary of note"""
        self.assertEqual(X._side([0.0, 4.0]), 4.0)
        self.assertEqual(X._side([1.0, 2.0, 9.0]), 2.0)
        u, _, _ = C.make_locus(["A+"] * 6, spacing=[0, 10800, 4131, 0, 14834])
        r = call(u)
        self.assertLess(r["boundary_contrast"], math.log10(5))

    def test_below_six_members_not_tested_and_bh(self):
        u, _, _ = C.make_locus(["A+"] * 5)
        r = call(u)
        self.assertFalse(r["structure_tested"])
        rows = X.structure_calls([r], QUICK)
        self.assertEqual((rows[0]["spacing_structure"], rows[0]["subarrays_called"]), ("not tested", ""))
        q = X.bh([0.001, 0.001, 0.04, 0.5, float("nan")])
        self.assertAlmostEqual(q[0], 0.002)
        self.assertAlmostEqual(q[2], 0.04 * 4 / 3)
        self.assertTrue(math.isnan(q[4]))

    def test_strand_runs_descriptor(self):
        u, _, _ = C.make_locus(["A-"] * 3 + ["A+"] + ["A-"] * 2)
        s = X.strand_runs(u)
        self.assertEqual((s["n_strand_runs"], s["strand_runs"], s["strand_run_boundaries_after_member"], s["longest_strand_run"]), (3, "3- 1+ 2-", "3;4", 3))
        r = X.strand_runs(reverse_units(u))
        self.assertEqual((r["n_strand_runs"], r["strand_runs"]), (3, "2+ 1- 3+"))


class TestU02(unittest.TestCase):
    def test_power_falls_with_real_noise_and_state_follows(self):
        clean = X.gradient_power(0.02, QUICK)
        noisy = X.gradient_power(0.8, QUICK)
        p = {(r["n_members"], "clean"): r["power"] for r in clean}
        p.update({(r["n_members"], "noisy"): r["power"] for r in noisy})
        self.assertGreaterEqual(p[(8, "clean")], 0.8)
        self.assertLess(p[(8, "noisy")], 0.5)
        self.assertEqual(X.min_testable_size(clean, 10.0, 0.8), 8)
        self.assertIsNone(X.min_testable_size([dict(n_members=8, gradient_fold_first_to_last_step=10.0, power=0.1)], 10.0, 0.8))


class TestU03(unittest.TestCase):
    def test_four_classes_and_headline_on_other_unit_only(self):
        u, _, _ = C.make_locus(["A+"] * 6, name="c", others={0: 1, 1: 1, 2: 1, 3: 1, 4: 1})
        labs = {"c_x1_1": "OWN", "c_x2_1": "SAMEUNIT", "c_x3_1": "BROAD", "c_x4_1": "OTHER", "c_x5_1": ""}
        for x in u:
            if x["unit_kind"] == "other_gene":
                x["other_family_id"] = labs[x["gene_id"]]
        cat = X.Catalogue({"FAM": {"U1"}, "OWN": {"U9"}, "SAMEUNIT": {"U1"}, "BROAD": {"U7"}, "OTHER": {"U2"}}, {"BROAD"}, {("H", "c_x1_1"): {"FAM", "OWN"}}, "fixture")
        f, rows = X.classify_intervening(u, "FAM", "H", cat)
        self.assertEqual([r["intervening_class"] for r in rows], ["own_label_elsewhere", "same_family_unit", "broad_label_only", "other_family_unit", "no_catalogue_label"])
        self.assertEqual((f["n_intervening_other_family_unit"], f["n_other_family_units"]), (1, 1))
        self.assertAlmostEqual(f["other_family_unit_gene_share"], 1 / 5)
        self.assertAlmostEqual(f["steps_with_other_family_unit_fraction"], 1 / 5)
        self.assertAlmostEqual(A.multi_family(u)["other_family_gene_share"], 4 / 5)          # the 0.2.0 number counted all four


class TestU04(unittest.TestCase):
    def test_jaccard_beside_containment_for_unequal_lengths(self):
        rng = random.Random(4)
        short = FX.dna(2000, rng)
        long_ = short + FX.dna(8000, rng)
        r = X.spacer_matrix_v2([dict(idx=0, name="s", seq=short), dict(idx=1, name="l", seq=long_)])[0]
        self.assertAlmostEqual(r["c20"], 1.0, places=3)                 # a short spacer inside a long one: containment 1
        self.assertAlmostEqual(r["j20"], 1981 / 9981, places=2)         # Jaccard says how little of the long one is shared
        self.assertAlmostEqual(r["shared_over_larger"], 1981 / 9981, places=2)
        self.assertEqual((r["len_i"], r["len_j"]), (2000, 10000))

    def test_low_complexity_kmers_removed(self):
        rng = random.Random(5)
        a = FX.dna(1500, rng) + "AC" * 400 + "A" * 300
        b = FX.dna(1500, rng) + "CA" * 400 + "T" * 300
        r = X.spacer_matrix_v2([dict(idx=0, name="a", seq=a), dict(idx=1, name="b", seq=b)])[0]
        self.assertGreater(r["c20"], 0.0)                               # the two share only microsatellite / homopolymer 20-mers
        self.assertEqual(r["c20_lowcomplexity_removed"], 0.0)
        allk, lc = X.canon_kmers_lc(A.encode("ACGT" * 10 + FX.dna(200, rng)), 20)
        self.assertLess(len(lc), len(allk))


class TestU05(unittest.TestCase):
    def test_self_offset_pair_is_a_tandem_unit_not_nesting(self):
        """8 members with a 4.5-kb period; ONE pair whose copies overlap with an offset of one unit (the verifier's hatching case)"""
        u, _, _ = C.make_locus(["A+"] * 8, name="sd")
        m = [x for x in u if x["is_core"]]
        unit = m[1]["start0"] - m[0]["start0"]
        pairs = [(m[0]["start0"], m[6]["end"], m[0]["start0"] + unit, m[6]["end"] + unit, "SELF1")]
        f, blocks, prow = X.sd_blocks_v2(u, pairs)
        self.assertEqual((prow[0]["pair_class"], prow[0]["offset_bp"]), ("self-offset", unit))
        self.assertEqual((f["n_self_offset_pairs"], f["n_separate_copy_pairs"], f["members_in_separate_copy_sd_blocks"]), (1, 0, 0))
        self.assertEqual(f["members_in_self_offset_alignment"], 8)
        self.assertEqual(blocks[0]["block_reading"], f"tandem unit of {unit} bp (offset)")
        self.assertIs(A.evaluate_flags(dict(f))["S6_nested"], False)

    def test_separate_copies_still_counted(self):
        u, pairs = FX.sd_fixture()
        f, blocks, prow = X.sd_blocks_v2(u, pairs)
        self.assertEqual((f["n_intra_cluster_sd_pairs"], f["n_self_offset_pairs"], f["n_blocks_ge2_members_separate_copies"], f["members_in_separate_copy_sd_blocks"]), (2, 0, 3, 6))
        self.assertIs(A.evaluate_flags(dict(f))["S6_nested"], True)


class TestU06(unittest.TestCase):
    def test_size_driven_agreement_passes_free_but_not_stratified(self):
        """a flag that only follows cluster size: pairs agree because both members are large or both small"""
        rng = np.random.default_rng(1)
        n = 120
        big = rng.random(n) < 0.5
        na = np.where(big, 40, 4) + rng.integers(0, 3, n)
        nb = np.where(big, 38, 5) + rng.integers(0, 3, n)
        x = big & (rng.random(n) < 0.9)
        y = big & (rng.random(n) < 0.9)
        st = X.size_classes(na, nb)
        r = X.stratified_agreement(x, y, st, rng, 499)
        self.assertLessEqual(r["p_free_repairing"], 0.01)
        self.assertGreater(r["p_size_stratified"], 0.05)
        # a flag kept between the two haplotypes beyond size
        z = rng.random(n) < 0.5
        r2 = X.stratified_agreement(z, z, st, rng, 499)
        self.assertEqual(r2["p_size_stratified"], 1 / 500)


class TestU09(unittest.TestCase):
    def test_single_threshold_reproduces_a_cut_made_by_one_feature(self):
        rng = np.random.default_rng(2)
        v = np.concatenate([rng.uniform(0, 0.1, 80), rng.uniform(0.2, 0.9, 20)])
        g = np.array([1] * 80 + [2] * 20)
        thr, acc, jac, n = X.single_threshold(v, g)
        self.assertEqual((acc, jac, n), (1.0, 1.0, 100))
        self.assertTrue(0.1 < thr <= 0.9)
        thr, acc, jac, n = X.single_threshold(rng.random(100), g)
        self.assertLess(jac, 0.6)


class TestFlagRules(unittest.TestCase):
    def test_renamed_and_redefined_flags(self):
        self.assertIn("X2_spacers_share_20mers", A.FLAG_NAMES)
        self.assertIn("X3_one_long_step", A.FLAG_NAMES)
        self.assertNotIn("X2_spacer_homology", A.FLAG_NAMES)
        fl = A.evaluate_flags({"subarrays_called": False, "one_long_step": True, "spacing_trend_supported_testable": "", "steps_with_other_family_unit_fraction": 0.1})
        self.assertIs(fl["P6_internally_partitioned"], False)
        self.assertIs(fl["X3_one_long_step"], True)
        self.assertIsNone(fl["S3_density_gradient"])                    # not testable at this size = not evaluable, never False
        self.assertIs(fl["X1_multi_family_composite"], False)


if __name__ == "__main__":
    unittest.main()

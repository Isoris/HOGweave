"""Unit tests of gfcarch (order F-C09). Fixture evidence only. Run from code\\:  python -B -W error -m unittest discover -s tests"""
import math
import os
import random
import sys
import unittest
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

import numpy as np                                     # noqa: E402

from gfcarch import config as CFG                      # noqa: E402
from gfcarch import controls as C                      # noqa: E402
from gfcarch import features as F                      # noqa: E402
from gfcarch import homolog as H                       # noqa: E402
from gfcarch import inputs as I                        # noqa: E402
from gfcarch import modules as M                       # noqa: E402
from gfcarch import paths as P                         # noqa: E402
from gfcarch import seqclass as S                      # noqa: E402
from gfcarch import shape as SH                        # noqa: E402
from gfcarch import w37_lib as W                       # noqa: E402

CFGD = CFG.make()


def locus(tokens, **kw):
    return C.make_locus(tokens, **kw)


class TestW37Extended(unittest.TestCase):
    def test_pilot_library_is_the_unchanged_file(self):
        orig = r"F:\data\manuscript_ready\_worklines_2026-11-26\W37_architecture_discovery\code\w37_lib.py"
        if os.path.exists(orig):
            self.assertEqual(I.md5(orig), I.md5(W.__file__))

    def test_pilot_pos_paths_still_give_the_pilot_answers(self):
        f = W.path_features(W.synthetic_path("p", W.POS_PATHS["POS-compound_ABCx4"]))
        self.assertEqual((f["best_module"], f["best_module_copies"], f["best_lag"]), ("A-B-C", 4, 3))
        f = W.path_features(W.synthetic_path("p", W.POS_PATHS["POS-homogeneous_array"]))
        self.assertEqual((f["longest_run"], f["alphabet_size"]), (12, 1))

    def test_pilot_halves_feature_is_not_reversal_invariant_and_is_kept_out(self):
        self.assertNotIn("composition_jsd_halves", F.F_NAMES)


class TestPaths(unittest.TestCase):
    def test_signed_distance_and_overlap(self):
        u, l, s = locus(["A+", "A-", "B+"], spacing=[100, 2000])
        u[1]["start0"] = u[0]["end"] - 50                   # overlap
        P.finish_path(u)
        self.assertEqual(u[1]["signed_dist_to_prev_bp"], -50)
        self.assertEqual(u[1]["gap_to_prev_bp"], 0)

    def test_reversal_keeps_relative_orientation(self):
        u, l, s = locus(["A+", "B+", "C-", "A-"])
        t = P.signed_tokens(u, l)
        r = P.signed_tokens(P.reverse_units(u), l)
        self.assertEqual(r, P.revcomp(t))
        self.assertEqual(P.canonical(t), P.canonical(r))
        self.assertEqual(P.signed_tokens(P.reverse_units(P.reverse_units(u)), l), t)

    def test_intervening_genes_and_gap_units(self):
        u, l, s = locus(["A+", "A+", "A+"], others={0: 2})
        oth, pse, gap = M.between_counts(u)
        self.assertEqual((oth, pse, gap), ([2, 0], [0, 0], [0, 0]))

    def test_cluster_reader_wide_long_and_filters(self):
        import tempfile
        from gfcarch import fixture
        d = tempfile.mkdtemp(prefix="gfcarch_t_")
        ov, long_table, b = fixture.write(d)
        a = I.read_clusters(CFG.make(ov)["cluster_table"])
        ov2 = dict(ov, cluster_table=long_table)
        c = I.read_clusters(CFG.make(ov2)["cluster_table"])
        self.assertEqual(list(a.cluster_id), list(c.cluster_id))
        self.assertEqual([sorted(x) for x in a.members], [sorted(x) for x in c.members])
        self.assertEqual(list(a.start0), list(c.start0))
        ct = dict(CFG.make(ov)["cluster_table"], row_filters={"hap": "HB"})
        self.assertEqual(set(I.read_clusters(ct).hap), {"HB"})
        ct = dict(CFG.make(ov)["cluster_table"], min_members=11)
        r = I.read_clusters(ct)
        self.assertTrue((r.n_members >= 11).all() and r.attrs["n_below_min_members"] > 0)
        bad = dict(CFG.make(ov)["cluster_table"], column_map=dict(CFG.make(ov)["cluster_table"]["column_map"], members="no_such"))
        with self.assertRaises(ValueError):
            I.read_clusters(bad)


class TestSeqClass(unittest.TestCase):
    def sim(self):
        # a~b 0.9, b~c 0.9, a~c 0.5: a chain; d alone; e without protein
        ids = ["a", "b", "c", "d", "e"]
        rows = [("a", "b", .9, 1), ("b", "c", .9, 1), ("a", "c", .5, 1), ("a", "d", .2, 1), ("b", "d", .2, 1), ("c", "d", .2, 1)]
        s = S.Similarity.from_pairs(ids, rows)
        for M_ in (s.ident, s.cov, s.sim):
            M_[4, :] = np.nan
            M_[:, 4] = np.nan
        s.no_protein = {"e"}
        return s

    def test_complete_linkage_does_not_chain(self):
        lab, rows, au = S.classes(self.sim(), 0.7, 0.5)
        self.assertNotEqual(lab["a"], lab["c"])
        self.assertEqual(au["n_classes_single_linkage"], 2)
        self.assertEqual(au["single_linkage_classes_with_failing_pair"], 1)
        self.assertEqual(au["n_classes_complete"], 3)

    def test_low_cutoff_merges_and_no_protein_is_flagged(self):
        lab, rows, au = S.classes(self.sim(), 0.5, 0.5)
        self.assertEqual(lab["a"], lab["c"])
        r = {x["gene_id"]: x for x in rows}
        self.assertTrue(r["e"]["flags"].startswith("no_protein"))
        self.assertTrue(lab["e"].startswith("u"))

    def test_coverage_cutoff_and_ambiguity_flag(self):
        s = self.sim()
        s.cov[0, 1] = s.cov[1, 0] = 0.3
        lab, rows, au = S.classes(s, 0.7, 0.5)
        self.assertNotEqual(lab["a"], lab["b"])
        lab, rows, au = S.classes(self.sim(), 0.7, 0.5)
        self.assertEqual(au["n_copies_ambiguous"], 2)       # b and the copy left out of the pair pass with each other across the class border

    def test_alignment_identity(self):
        rng = random.Random(1)
        a = "".join(rng.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(200))
        s = S.align_family({"x": a, "y": a, "z": a[:100], "w": ""}, CFGD["align"])
        self.assertAlmostEqual(s.get("x", "y", "ident"), 1.0)
        self.assertAlmostEqual(s.get("x", "z", "cov"), 0.5)
        self.assertAlmostEqual(s.get("x", "z", "sim"), 0.5)
        self.assertTrue(math.isnan(s.get("x", "w")))
        self.assertEqual(s.no_protein, {"w"})


class TestModules(unittest.TestCase):
    def an(self, tokens, seed=1, **kw):
        u, l, s = locus(tokens, **kw)
        return M.analyse(u, l, random.Random(seed), CFGD, sim=s), u, l, s

    def test_alignment_score_equals_traceback(self):
        rng = random.Random(3)
        for _ in range(40):
            x = [rng.choice("ABCD") + rng.choice("+-") for _ in range(rng.randint(2, 25))]
            c, r = M._codes(x, P.revcomp(x))
            for mode, y in (("self", c), ("inv", r)):
                self.assertAlmostEqual(M._sw_score(c, y, mode, 2, -2, -1), M._sw_trace(c, y, mode, 2, -2, -1)[0])

    def test_abc_units(self):
        r, *_ = self.an(["A+", "B+", "C+"] * 5)
        m = [x for x in r["modules"] if x["called"]]
        self.assertEqual((m[0]["kind"], m[0]["period_tokens"], m[0]["n_repeats"], m[0]["coverage"]), (M.KINDS["unit"], 3, 5, 1.0))

    def test_missing_element_still_found(self):
        t = ["A+", "B+", "C+"] * 6
        del t[7]
        r, *_ = self.an(t)
        m = [x for x in r["modules"] if x["called"]]
        self.assertTrue(m and m[0]["period_tokens"] == 3 and m[0]["lost_members"] >= 1)

    def test_inverted_block(self):
        r, *_ = self.an(["A+", "B+", "C+", "D+", "x1+", "x2+", "D-", "C-", "B-", "A-"])
        self.assertTrue(any(x["called"] and x["kind"] == M.KINDS["inv"] for x in r["modules"]))

    def test_one_class_is_not_tested_and_never_a_module(self):
        r, *_ = self.an(["A+"] * 12)
        st = r["statements"]
        self.assertFalse(st["module_tested"] or st["module_called"] or st["run_tested"])
        self.assertEqual(st["longest_run"], 12)

    def test_too_few_copies_not_tested(self):
        r, *_ = self.an(["A+", "B+", "A+", "B+"])
        self.assertIn("not tested", r["statements"]["module_reason"])
        self.assertFalse(r["statements"]["module_called"])

    def test_equal_spacing_alone_is_not_a_module(self):
        rng = random.Random(5)
        calls = reg = 0
        for k in range(12):
            t = ["A+", "B+", "C+"] * 5
            rng.shuffle(t)
            r, *_ = self.an(t, seed=k)
            calls += r["statements"]["module_called"]
            reg += r["statements"]["spacing_regular"]
            if r["statements"]["spacing_regular"] and not r["statements"]["module_called"]:
                self.assertIn("NOT a periodic module", r["statements"]["periodic_module_statement"])
        self.assertLessEqual(calls, 1)
        self.assertEqual(reg, 12)

    def test_variable_spacing_module_from_path_only(self):
        rng = random.Random(2)
        t = ["A+", "B+", "C+"] * 6
        sp = [max(200, 3000 * math.exp(rng.gauss(0, 1.2))) for _ in range(len(t) - 1)]
        r, *_ = self.an(t, spacing=sp)
        self.assertTrue(r["statements"]["module_called"])
        self.assertFalse(r["statements"]["spacing_regular"])

    def test_trim_block_does_not_bridge_mismatches(self):
        x = list("ABCABCXYZABCABC")
        same = lambda i, k: x[i] == x[k]
        pairs = [(i, i + 3) for i in range(12)]
        seg = M.trim_block(pairs, same)
        self.assertTrue(all(same(i, k) for i, k in seg) and len(seg) == 3)

    def test_deterministic(self):
        a, *_ = self.an(["A+", "B+", "C+", "A+", "C+", "B+", "A+", "B+", "C+"], seed=9)
        b, *_ = self.an(["A+", "B+", "C+", "A+", "C+", "B+", "A+", "B+", "C+"], seed=9)
        self.assertEqual(a["statements"]["module_p"], b["statements"]["module_p"])

    def test_p_never_below_floor(self):
        r, *_ = self.an(["A+", "B+", "C+"] * 8)
        self.assertGreaterEqual(r["statements"]["module_p"], 1 / (1 + CFGD["module"]["n_shuffle"]))


class TestFeatures(unittest.TestCase):
    def fp(self, tokens, **kw):
        u, l, s = locus(tokens, **kw)
        return F.fingerprint(u, {"c": l}, s, CFGD, random.Random(0)), u, l, s

    def test_values_on_a_known_locus(self):
        (v, miss), u, l, s = self.fp(["A+", "A+", "B-", "B-", "A+", "A+"], others={1: 1})
        self.assertAlmostEqual(v["cooriented_fraction"], 3 / 5)
        self.assertAlmostEqual(v["convergent_fraction"], 1 / 5)
        self.assertAlmostEqual(v["divergent_fraction"], 1 / 5)
        self.assertAlmostEqual(v["uninterrupted_step_fraction"], 4 / 5)
        self.assertAlmostEqual(v["class_richness"], 1 / 5)
        self.assertAlmostEqual(v["class_dominance"], 4 / 6)
        self.assertAlmostEqual(v["self_transition_fraction"], 3 / 5)
        self.assertAlmostEqual(v["dispersed_recurrence_fraction"], 1 / 2)
        self.assertAlmostEqual(v["intervening_unit_fraction"], 1 / 7)
        self.assertAlmostEqual(v["sim_median"], 0.3)

    def test_tiny_cluster_features_are_nan_with_a_reason_never_zero(self):
        (v, miss), *_ = self.fp(["A+", "B+", "A+"])
        for n in ("intermember_dist_qcd", "lag_match_excess", "start_step_qcd", "exact_repeat_coverage", "module_coverage", "identity_rank_distance_rho"):
            self.assertTrue(math.isnan(v[n]), n)
            self.assertIn(n, miss)
        self.assertFalse(math.isnan(v["cooriented_fraction"]))

    def test_reversal_invariance_random_loci(self):
        rng = random.Random(7)
        for k in range(25):
            n = rng.randint(3, 16)
            t = [rng.choice("ABC") + rng.choice("+-") for _ in range(n)]
            sp = [rng.randint(100, 20000) for _ in range(n - 1)]
            oth = {i: rng.choice((1, 2)) for i in range(n - 1) if rng.random() < 0.3}
            u, l, s = locus(t, spacing=sp, others=oth)
            self.assertEqual(C.reversal_invariant(u, l, s, CFGD), [], t)

    def test_no_label_feature_and_groups_complete(self):
        self.assertEqual(sorted(set(F.F_GROUP[n] for n in F.F_SHAPE)), sorted(F.GROUPS))
        for n in F.F_NAMES:
            self.assertFalse(any(k in n for k in ("family", "hap", "species", "sd_", "function")))
        self.assertNotIn("n_members", F.F_SHAPE)
        self.assertNotIn("span_bp", F.F_SHAPE)

    def test_dictionary_complete(self):
        d = F.dictionary_rows()
        self.assertEqual(len(d), len(F.F_NAMES))
        self.assertTrue(all(r["unit"] and r["denominator"] and r["missing_convention"] for r in d))


class TestShape(unittest.TestCase):
    def table(self, n=60, two=False, seed=1):
        rng = np.random.default_rng(seed)
        t = {}
        for i in range(n):
            g = int(two and i >= n // 2)
            r = {f: float(np.clip(rng.normal(0.3 + 0.5 * g, 0.05), 0, 1)) for f in F.F_SHAPE}
            r["intermember_dist_median"] = float(10 ** rng.normal(3 + g, 0.2))
            r["n_members"], r["span_bp"] = int(rng.integers(5, 40)), int(rng.integers(10000, 10 ** 6))
            t[f"c{i}"] = r
        return t

    def test_group_weights_balance_groups(self):
        d = SH.design(self.table(), [f"c{i}" for i in range(60)], CFGD)
        tot = {}
        for g, w in zip(d["groups"], d["weights"]):
            tot[g] = tot.get(g, 0) + w * w
        self.assertTrue(all(abs(v - 1) < 1e-9 for v in tot.values()))

    def test_missing_feature_dropped_by_rule_not_imputed(self):
        t = self.table()
        for i in range(10):
            t[f"c{i}"]["module_coverage"] = float("nan")
        d = SH.design(t, list(t), CFGD)
        self.assertNotIn("module_coverage", d["names"])
        self.assertEqual(len(d["ids"]), 60)
        t["c20"]["cooriented_fraction"] = float("nan")       # 1 of 60 undefined: feature kept, locus out with a reason
        d = SH.design(t, list(t), CFGD)
        self.assertIn("cooriented_fraction", d["names"])
        self.assertIn("c20", d["not_in_model"])

    def test_feature_without_robust_scale_is_a_rare_pattern_not_an_axis(self):
        t = self.table()
        for i, r in enumerate(t.values()):
            r["exact_repeat_coverage"] = 0.6 if i < 5 else 0.0       # 55 of 60 loci share one value: IQR = MAD = 0
        d = SH.design(t, list(t), CFGD)
        self.assertNotIn("exact_repeat_coverage", d["names"])
        self.assertEqual(d["rare"], ["exact_repeat_coverage"])
        d2 = SH.design(t, list(t), dict(CFGD, zero_iqr_rule="sd"))
        self.assertIn("exact_repeat_coverage", d2["names"])

    def test_redundant_feature_dropped(self):
        t = self.table()
        for r in t.values():
            r["strand_entropy"] = r["cooriented_fraction"] * 0.5
        d = SH.design(t, list(t), CFGD)
        self.assertNotIn("strand_entropy", d["names"])

    def test_two_planted_groups_found_and_continuum_reported(self):
        cfg = CFG.make({"continuum_null_draws": 199, "stability": {"n_subsample": 20, "subsample_fraction": 0.8, "n_bootstrap": 20, "size_strata": 3},
                        "hdbscan_min_cluster_size": [10]})
        t2 = self.table(two=True)
        f2 = SH.fit(t2, list(t2), {c: f"fam{i % 15}" for i, c in enumerate(t2)}, cfg, np.random.default_rng(1))
        self.assertIn(2, f2["types_supported_k"])
        self.assertEqual(len(set(f2["ward"][2][:30])), 1)
        self.assertGreater(f2["lofo"][2][0], 0.95)
        t1 = self.table(two=False)
        f1 = SH.fit(t1, list(t1), {c: f"fam{i % 15}" for i, c in enumerate(t1)}, cfg, np.random.default_rng(1))
        self.assertTrue(f1["verdict"].startswith("continuum only"), f1["verdict"])
        self.assertEqual(f1["types_supported_k"], [])
        cfg2 = CFG.make({"continuum_null_draws": 19, "stability": {"n_subsample": 5, "subsample_fraction": 0.8, "n_bootstrap": 5, "size_strata": 3}, "hdbscan_min_cluster_size": [10]})
        f3 = SH.fit(t2, list(t2), {c: c for c in t2}, cfg2, np.random.default_rng(1))
        self.assertIn("NOT RESOLVABLE", f3["verdict"])        # too few reference draws can never support groups, and the verdict says so

    def test_silhouette_equals_sklearn(self):
        from sklearn.metrics import silhouette_score
        rng = np.random.default_rng(2)
        X = rng.normal(size=(50, 4))
        lab = SH.cut(SH.ward(X), 3)
        self.assertAlmostEqual(SH.sil(X, lab), float(silhouette_score(X, lab)), places=10)


class TestHomolog(unittest.TestCase):
    def test_reversal_with_sign_inversion(self):
        A = ["A+", "B+", "C-", "A+"]
        r = H.compare_paths(A, P.revcomp(A))
        self.assertEqual((r["d_signed"], r["orientation_used"]), (0.0, "reversed"))

    def test_parts_add_up_and_are_named_right(self):
        A = ["A+", "A+", "B+", "C+"]
        r = H.compare_paths(A, ["A+", "A+", "B+"])
        self.assertAlmostEqual(r["part_copy_number"], 0.25)
        self.assertAlmostEqual(r["d_signed"], 0.25)
        r = H.compare_paths(A, ["A+", "B+", "A+", "C+"])
        self.assertEqual(r["part_copy_number"], 0)
        self.assertGreater(r["part_reordering"], 0)
        r = H.compare_paths(A, ["A+", "A-", "B+", "C+"])
        self.assertAlmostEqual(r["part_orientation"], 0.25)
        self.assertEqual(r["part_reordering"], 0)
        r = H.compare_paths(A, ["A+", "A+", "B+", "D+"])
        self.assertAlmostEqual(r["part_class_turnover"], 0.25)
        rng = random.Random(4)
        for _ in range(60):
            a = [rng.choice("ABC") + rng.choice("+-") for _ in range(rng.randint(1, 9))]
            b = [rng.choice("ABCD") + rng.choice("+-") for _ in range(rng.randint(1, 9))]
            r = H.compare_paths(a, b)
            parts = [r[k] for k in ("part_copy_number", "part_class_turnover", "part_reordering", "part_orientation")]
            self.assertTrue(all(p >= -1e-12 for p in parts), (a, b, parts))
            self.assertAlmostEqual(sum(parts), r["d_signed"])
            self.assertAlmostEqual(r["d_signed"], H.compare_paths(b, a)["d_signed"])

    def test_ambiguous_copy_correspondence_is_kept(self):
        r = H.compare_paths(["A+", "A+", "A+"], ["A+", "A+"])
        self.assertTrue(r["correspondence_state"].startswith("alternates (3"))
        self.assertEqual(H.compare_paths(["A+", "B+"], ["A+", "B+"])["correspondence_state"], "unique")
        r = H.compare_paths(["A+"] * 14, ["A+"] * 7, max_alternates=1000)
        self.assertTrue(r["correspondence_state"].startswith("unresolved"))

    def test_conservation_test_detects_alike_pairs(self):
        rng = np.random.default_rng(3)
        a = rng.normal(size=40)
        rows = H.paired_feature_conservation({"alike": list(zip(a, a + rng.normal(0, 0.05, 40))), "unrelated": list(zip(a, rng.normal(size=40)))}, rng, 199)
        r = {x["feature"]: x for x in rows}
        self.assertLessEqual(r["alike"]["p_more_alike_than_random_pairs"], 0.01)
        self.assertGreater(r["unrelated"]["p_more_alike_than_random_pairs"], 0.05)
        self.assertGreaterEqual(r["alike"]["p_more_alike_than_random_pairs"], 1 / 200)


class TestControlsQuick(unittest.TestCase):
    def test_quick_grid_pos_and_neg_cells(self):
        cfg = CFG.make({"controls": {"reps": 8, "sizes": [6], "damage_levels": [0.05], "pos_min": 0.8, "neg_max": 0.05}})
        rows = C.run(cfg, bases=("ABC x 6 (18 genes)",))
        pos = [r for r in rows if r["control_group"] == "POS-"]
        self.assertEqual({r["spec_case"] for r in pos} - {"(added) regular spacing with random order"},
                         {"exact tandem", "reversed orientation", "alternating AB", "repeated ABC units", "missing elements", "interrupted copies", "variable distances"})
        for r in pos:
            self.assertGreaterEqual(r["rate"], 0.75, r)
        for r in rows:
            if r["control_group"] == "NEG-":
                self.assertLessEqual(r["n_called"], 1, r)
        inv = [r for r in rows if r["control_group"] == "INVARIANCE"][0]
        self.assertEqual(inv["rate"], 1.0)
        self.assertTrue(any(r["control_group"] == "POS-damage" for r in rows))


if __name__ == "__main__":
    unittest.main()

"""Fixture tests of the fix round of 1 Dec 2026 (verifier findings V01-V10, V12; author decisions D2-D4). Synthetic; NOT validation on real data.
   python -B -m unittest tests.test_fixround_1201 -v"""
import os, sys, io, json, shutil, tempfile, unittest, contextlib
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE)); sys.path.insert(0, HERE)
import pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from fc10 import config as C, data as D, render as R, ms as M
import make_fixture as F
from test_round_1201 import build


def schema(a, cat):
    a["group_kind"] = ["singleton" if g == "N12.gDDD" else ("hog" if isinstance(g, str) and g else "") for g in a.group]; a["group_flags"] = ""
    a["assignment_state"] = ["assigned_root_stable_group" if s == "assigned" else "unresolved_after_analysis" for s in a.state]; a["assignment_cause"] = ["" if s == "assigned" else "unresolved_by_root" for s in a.state]
    a["reason_code"] = ""; a["discovery_source"] = "lifton"
    return a, cat


def states(p, rows, folder="RUN_OF_RECORD_synthetic"):
    d = os.path.join(p["assignment_root"], folder); os.makedirs(d, exist_ok=True)
    pd.DataFrame(rows).to_csv(os.path.join(d, "B4_copy_states_SYN.tsv"), sep="\t", index=False)


def reload(p):
    p.pop("_cache", None)
    with contextlib.redirect_stdout(io.StringIO()):
        cat = D.load_catalogue(p); asg = D.load_assignments(p); ann = D.annotate(cat, asg); oto = D.load_oto(p); leg, _ = D.group_legend(p, ann); pairs = D.locus_pairs(p, ann, oto)
        tabs = D.build_pair(p, ann, oto, pairs.iloc[0].to_dict(), leg)
    return ann.set_index("copy_id"), tabs


class T(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.root = tempfile.mkdtemp(prefix="fc10_fix_"); cls.x = build(os.path.join(cls.root, "base"), schema=True)
    @classmethod
    def tearDownClass(cls):
        plt.close("all"); shutil.rmtree(cls.root, ignore_errors=True)
    def page(self, tabs, **kw):
        rows, info = M.render_pair(tabs, dpi=60, **kw); plt.close(info["fig"]); return rows.set_index("check"), info

    def test_V01_run_of_record_is_checked_on_disk(self):
        x = build(os.path.join(self.root, "v01"), edit=schema); p = dict(x["p"]); p["assignment_run"] = "DOES_NOT_EXIST"
        self.assertTrue(any("no folder" in w for w in D.check_run_of_record(p)))
        for bad in (" RUN_OF_RECORD_synthetic", "l14_check_T1_17taxa_2026-12-01", "L14_CHECK_T1_17taxa_2026-12-01", "B4fix_SYN_S02", ""):
            p["assignment_run"] = bad; self.assertTrue(D.check_run_of_record(p), bad)
        p["assignment_run"] = "RUN_OF_RECORD_synthetic"; why = " | ".join(D.check_run_of_record(p)); self.assertIn("gfcgraph_version", why); self.assertIn("B4_copy_states_SYN.tsv is absent", why)
        folder = os.path.join(p["assignment_root"], "RUN_OF_RECORD_synthetic"); json.dump(dict(gfcgraph_version="0.6.9"), open(os.path.join(folder, "B4_run_info_SYN.json"), "w")); self.assertIn("gfcgraph_version", " ".join(D.check_run_of_record(p)))
        json.dump(dict(gfcgraph_version="0.7.0"), open(os.path.join(folder, "B4_run_info_SYN.json"), "w")); states(p, [dict(copy_id="Gar:f1", assignment_state="assigned_root_stable_group", reason_code="", discovery_source="lifton")])
        self.assertEqual(D.check_run_of_record(p), [])
        y = build(os.path.join(self.root, "v01b")); q = dict(y["p"]); q["assignment_run"] = "RUN_OF_RECORD_synthetic"; self.assertIn("has no column group_kind / assignment_state", " | ".join(D.check_run_of_record(q)))
    def test_V01_of_record_page_fails_on_a_fallback_and_never_draws_test_runs(self):
        y = build(os.path.join(self.root, "v01c"), of_record=True)                      # no schema columns: fallbacks, residual kind not recorded
        self.assertEqual(set(y["tabs"]["copies"].assignment_run) - {""}, {"RUN_OF_RECORD_synthetic"})          # the B4fix test run is not used to complete a run of record
        with self.assertRaises(R.AuditError) as e:
            M.render_pair(y["tabs"], dpi=60)
        self.assertIn("run_of_record_without_fallback", str(e.exception))
        a, info = self.page(self.x["tabs"]); self.assertEqual(a.status["stamp_present_unless_of_record"], "PASS")      # no stamp given: the default stamp is drawn
    def test_V02_one_copy_residual_group_keeps_the_residual_mark(self):
        def ed(a, cat):
            a, cat = schema(a, cat); a.loc[a.group == "N12.gDDD", ["group_kind", "assignment_state"]] = ["residual", "in_residual_group"]; return a, cat
        c = build(os.path.join(self.root, "v02"), edit=ed)["tabs"]["copies"].set_index("copy_id")
        self.assertEqual(c.assignment_status["Mac:f6"], "assigned_residual"); self.assertEqual(c.group_residual["Mac:f6"], "yes")
        self.assertEqual(self.x["tabs"]["copies"].set_index("copy_id").assignment_status["Mac:f6"], "residual_singleton")
    def test_V03_group_with_disagreeing_residual_rows_stops_the_export(self):
        def ed(a, cat):
            a, cat = schema(a, cat); a.loc[a.copy_id == "Gar:f1", ["group_kind", "assignment_state"]] = ["residual", "in_residual_group"]; return a, cat
        t = build(os.path.join(self.root, "v03"), edit=ed)["tabs"]
        with self.assertRaises(R.AuditError) as e:
            M.render_pair(t, dpi=60)
        self.assertIn("one_residual_kind_per_group", str(e.exception))
    def test_V04_excluded_from_assignment_keyed_by_its_reason(self):
        x = build(os.path.join(self.root, "v04"), edit=schema); p = x["p"]
        states(p, [dict(copy_id="Gar:f9", assignment_state="leaf_excluded_from_assignment", assignment_cause="excluded_copy", reason_code="long_spliced_alignment_rule", discovery_source="wl06_h1"),
                   dict(copy_id="Gar:f10", assignment_state="leaf_excluded_from_assignment", assignment_cause="excluded_copy", reason_code="excluded_assembly_interval", discovery_source="candidate")])
        c, tabs = reload(p)
        self.assertEqual((c.assignment_status["Gar:f9"], c.reason_code["Gar:f9"], c.assignment_state["Gar:f9"]), ("excluded_from_assignment", "la", "excluded from the assignment"))
        self.assertEqual(c.assignment_status["Gar:f10"], "excluded_interval")
        a, info = self.page(tabs, detail="diagnostic"); self.assertIn("glyph:excluded from the assignment", info["legend_keys"]); self.assertIn("code:la", info["legend_keys"])
    def test_V05_reason_text_split_outside_parentheses(self):
        self.assertEqual(D.reason_code_of("length outlier: length 1200 > 1.8 x median 544.5 (multi-domain protein; no rule supports a cut into segments)"), "lo")
        self.assertEqual(D.reason_code_of("copy in an excluded assembly interval"), "ex"); self.assertEqual(D.reason_code_of("low-complexity sequence only"), "lc")
        self.assertEqual(D.reason_code_of("membership rejected;no protein sequence (unannotated candidate)"), "mr+np"); self.assertEqual(D.reason_code_of("a text; (with; two) parts"), "ot")
    def test_V06_states_table_of_another_folder_is_read_and_named(self):
        x = build(os.path.join(self.root, "v06")); p = x["p"]; self.assertEqual(x["tabs"]["meta"]["reason_source"], "catalogue text of 29 Nov (fallback)")
        states(p, [dict(copy_id="Gar:f9", assignment_state="not_in_tree", assignment_cause="see_reason_code", reason_code="subset_below_minimum_tree_size", discovery_source="lifton_pseudogene"),
                   dict(copy_id="Gar:f10", assignment_state="analysis_not_completed", assignment_cause="", reason_code="", discovery_source="candidate")], folder="TEST_states_only")
        p["copy_states_from"] = "TEST_states_only"; c, tabs = reload(p)
        self.assertEqual(c.reason_code["Gar:f9"], "ss"); self.assertNotIn("reason_code", c.fallbacks["Gar:f9"]); self.assertIn("TEST_states_only", tabs["meta"]["reason_source"]); self.assertIn("not the run that gives the groups", tabs["meta"]["reason_source"])
    def test_V07_nested_record_not_counted_and_not_drawn_in_the_main_version(self):
        def ed(a, cat):
            a, cat = schema(a, cat); r = cat[cat.copy_id == "Gar:f1"].iloc[0].copy(); r["copy_id"] = "Gar:nest1"; r["gene_id"] = "nest1"; r["seq_id"] = "S_nest1"; r["start"] += 500; r["end"] -= 500
            r["copy_class"] = "unannotated candidate"; r["membership_state"] = "candidate"; r["tree_state"] = "not_in_tree"; r["eligible"] = False; r["reasons"] = "no protein sequence (unannotated candidate)"
            return a, pd.concat([cat, pd.DataFrame([r])], ignore_index=True)
        t = build(os.path.join(self.root, "v07"), edit=ed)["tabs"]
        a, info = self.page(t); self.assertEqual(list(a[a.status == "FAIL"].index), []); self.assertEqual(a.value["one_glyph_per_copy_drawn"], 18); self.assertEqual(info["copies_counted"], {"Gar": 11, "Mac": 7})
        self.assertEqual(a.value["nested_records"], 1); self.assertIn("Gar:nest1", a.detail["nested_records"]); self.assertIn("Gar:nest1", a.detail["not_drawn_or_dropped"]); self.assertEqual(a.value["copies_drawn_equal_catalogue_interval"], "{'Gar': 12, 'Mac': 7}")
        a, info = self.page(t, detail="diagnostic"); self.assertEqual(a.value["one_glyph_per_copy_drawn"], 19); self.assertIn("glyph:nested_record", info["legend_keys"]); self.assertEqual(info["copies_counted"], {"Gar": 11, "Mac": 7})
    def test_V08_widened_boxes_are_stated(self):
        a, info = self.page(self.x["tabs"], min_w=1.2); self.assertIn("widened", info["legend_keys"]); self.assertEqual(info["widened"][0], 18); self.assertEqual(a.value["boxes_widened_to_the_drawing_minimum"], "18 of 26")          # 18 boxes on the tracks + 8 in the inset (the inset boxes are wide enough)
        a, info = self.page(self.x["tabs"], min_w=0.05, inset=False); self.assertNotIn("widened", info["legend_keys"])
    def test_V09_code_text_collision_stops_the_export(self):
        a, info = self.page(self.x["tabs"], detail="diagnostic"); self.assertEqual((a.status["text_text_overlap"], a.status["glyph_text_overlap"]), ("PASS", "PASS"))
        orig = M.draw_mark
        def planted(P, st, x, yc, code="", size=M.MARKm, owner=""):
            bb = orig(P, st, x, yc, code, size, owner); P.t(x - 6, yc, "planted code text", fontsize=6.5, kind="code"); return bb
        M.draw_mark = planted
        try:
            with self.assertRaises(R.AuditError) as e:
                M.render_pair(self.x["tabs"], dpi=60, detail="diagnostic")
        finally:
            M.draw_mark = orig
        self.assertTrue("glyph_text_overlap" in str(e.exception) or "text_text_overlap" in str(e.exception))
    def test_V10_code_for_two_subset_trees(self):
        r = pd.Series(dict(assignment_status="unresolved", assignment_note="different groups in two subset trees: S1;S2", reason_code="")); self.assertEqual(R.mark_code(r), "st")
        r = pd.Series(dict(assignment_status="unresolved", assignment_note="", reason_code="")); self.assertEqual(R.mark_code(r), "ug")
    def test_V12_group_colours_keep_away_from_the_physical_layer(self):
        import colorsys
        for c in M.GROUP_PALETTE[:16]:
            r, g, b = [int(c[i:i + 2], 16) / 255 for i in (1, 3, 5)]; h, l, s_ = colorsys.rgb_to_hls(r, g, b)
            self.assertFalse(s_ > 0.25 and (0.44 <= h <= 0.52 or 0.68 <= h <= 0.80), c)          # no saturated teal / blue-green, no purple
        self.assertEqual(len(set(M.GROUP_PALETTE)), len(M.GROUP_PALETTE))
    def test_D2_D3_D4_main_version(self):
        a, info = self.page(self.x["tabs"]); k = info["legend_keys"]
        self.assertFalse([x for x in k if x.startswith(("og:", "disc:", "code:"))]); self.assertIn("anchor_names", k); self.assertGreaterEqual(info["anchors_named"], 2); self.assertEqual(a.value["anchor_names_written"], info["anchors_named"])
        a2, info2 = self.page(self.x["tabs"], detail="diagnostic"); self.assertTrue([x for x in info2["legend_keys"] if x.startswith("og:")]); self.assertTrue([x for x in info2["legend_keys"] if x.startswith("code:")])
        t = dict(self.x["tabs"]); c = t["copies"].copy(); c["in_named_universe"] = c.copy_id != "Gar:f2"; t["copies"] = c; t["meta"] = dict(t["meta"])
        a3, info3 = self.page(t); self.assertEqual(list(a3[a3.status == "FAIL"].index), []); self.assertEqual(a3.value["one_glyph_per_copy_drawn"], 17); self.assertIn("Gar:f2", a3.detail["not_drawn_or_dropped"]); self.assertIn("rule", info3["legend_keys"])
        self.assertEqual(a3.value["copies_drawn_equal_catalogue_interval"], "{'Gar': 11, 'Mac': 7}")
        a4, info4 = self.page(t, detail="diagnostic"); self.assertEqual(a4.value["one_glyph_per_copy_drawn"], 18)


if __name__ == "__main__":
    unittest.main(verbosity=2)

"""Fixture tests of order F-C10 (synthetic; NOT validation on real data). Run from code\\:
   python -B -m unittest discover -s tests -v"""
import os, sys, shutil, tempfile, unittest, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE)); sys.path.insert(0, HERE)
import pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from fc10 import config as C, data as D, render as R
import make_fixture as F


def build(root, **kw):
    ov = F.make(root, **kw); p = C.paths("SYN", ov)
    cat = D.load_catalogue(p); asg = D.load_assignments(p); ann = D.annotate(cat, asg); oto = D.load_oto(p); leg, legpath = D.group_legend(p, ann); pairs = D.locus_pairs(p, ann, oto)
    tabs = D.build_pair(p, ann, oto, pairs.iloc[0].to_dict(), leg)
    return dict(p=p, cat=cat, asg=asg, ann=ann, oto=oto, leg=leg, legpath=legpath, pairs=pairs, tabs=tabs)


class Base(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.t0 = time.time(); cls.root = tempfile.mkdtemp(prefix="fc10_fixture_"); cls.x = build(cls.root)
    @classmethod
    def tearDownClass(cls):
        plt.close("all"); shutil.rmtree(cls.root, ignore_errors=True)
    def draw(self, tabs=None, mode="gallery", **kw):
        rows, info = R.render(tabs or self.x["tabs"], mode=mode, outbase=os.path.join(self.root, "out", f"fig_{mode}_{self.id().split('.')[-1]}"), formats=("png", "svg"), dpi=120, **kw)
        return rows.set_index("check"), info


class TestDataLayer(Base):
    def test_status_of_every_copy_is_the_planted_one(self):
        got = self.x["ann"][self.x["ann"].plotted].set_index("copy_id").assignment_status.to_dict()
        self.assertEqual(got, F.EXPECTED_STATUS)
    def test_rejected_candidate_is_never_plotted(self):
        self.assertNotIn("Gar:rej1", set(self.x["tabs"]["copies"].copy_id)); self.assertEqual(self.x["tabs"]["meta"]["rejected_not_plotted"], {"Gar": 1, "Mac": 0})
    def test_minimum_fields_and_no_colour_in_the_biological_table(self):
        c = self.x["tabs"]["copies"]
        for k in ("species", "assembly", "haplotype", "chromosome", "start", "end", "strand", "copy_id", "broad_family_id", "physical_locus_id", "copy_status", "group_id", "taxonomic_level",
                  "group_root_node_id", "node_cut_support", "assignment_status", "locus_match_id", "synteny_evidence", "dna_anchor_evidence", "link_type", "source_version"):
            self.assertIn(k, c.columns)
        self.assertFalse([k for k in c.columns if "colour" in k or "label" in k]); self.assertIn("colour_hex", self.x["leg"].columns)
    def test_group_only_from_a_named_versioned_file(self):
        c = self.x["tabs"]["copies"]; a = c[c.group_id != ""]
        self.assertTrue(all(os.path.exists(f) for f in a.assignment_file)); self.assertTrue(all("assignment B4_copies_SYN.tsv~" in v for v in a.source_version))
        self.assertTrue((c[c.assignment_status.isin(["assignment_pending", "not_tree_eligible", "unresolved_by_root", "level_not_assessable"])].group_id == "").all())
    def test_run_of_record_before_test_runs_and_level_not_assessable(self):
        a = self.x["asg"].set_index("copy_id")
        self.assertEqual(a.assignment_run_kind["Gar:f1"], "run of record"); self.assertIn("not the run of record", a.assignment_run_kind["Gar:f11"]); self.assertEqual(a.group_id["Gar:f11"], "")
    def test_dispersed_copy_keeps_group_id(self):
        c = self.x["tabs"]["copies"].set_index("copy_id")
        self.assertEqual(c.role["Gar:d1"], "elsewhere in the genome"); self.assertEqual(c.group_id["Gar:d1"], c.group_id["Gar:f6"]); self.assertEqual(c.locus_match_id["Gar:d1"], "")
    def test_reversed_pair_found_from_neighbours(self):
        r = self.x["pairs"].iloc[0]; self.assertTrue(r.reversed); self.assertEqual((r.Gar_copies, r.Mac_copies), (11, 7)); self.assertEqual(r.Mac_chrom, F.MAC)
    def test_links_typed_and_same_group_alone_is_no_link(self):
        L = self.x["tabs"]["links"]; fam = L[(L.gar_kind == "copy") & (L.mac_kind == "copy")]
        self.assertEqual(sorted(zip(fam.gar_id, fam.mac_id, fam.link_type)), [("Gar:f4", "Mac:f3", "ambiguous_many"), ("Gar:f4", "Mac:f4", "ambiguous_many"), ("Gar:f6", "Mac:f5", "gene_based_pair")])
        self.assertEqual(int((L.link_type == "one_to_one_supported").sum()), 13); self.assertEqual(int((L.link_type == "one_to_one_not_supported").sum()), 1)
        self.assertFalse(((fam.gar_id == "Gar:f1") | (fam.mac_id == "Mac:f1")).any())           # G1 copies share a group and have no link row
    def test_legend_is_stable_between_runs(self):
        leg1 = self.x["leg"].set_index("group_id"); ann = self.x["ann"].copy()
        ann.loc[ann.copy_id == "Gar:f8", ["assignment_status", "group_id", "group_kind"]] = ["assigned", "N12.gNEW", "HOG"]
        leg2, _ = D.group_legend(self.x["p"], ann, write=False); leg2 = leg2.set_index("group_id")
        for g in leg1.index:
            self.assertEqual((leg1.short_label[g], leg1.colour_hex[g]), (leg2.short_label[g], leg2.colour_hex[g]))
        self.assertEqual(leg2.short_label["N12.gNEW"], "H5"); self.assertEqual(leg2.colour_hex.nunique(), len(leg2))
    def test_annotate_refuses_a_group_without_file(self):
        asg = self.x["asg"].copy(); asg.loc[asg.copy_id == "Gar:f1", "assignment_file"] = ""
        with self.assertRaises(ValueError):
            D.annotate(self.x["cat"], asg)


class TestRenderAndAudit(Base):
    def test_gallery_audit_passes(self):
        a, info = self.draw()
        self.assertEqual(list(a[a.status == "FAIL"].index), []); self.assertEqual(a.value["glyph_traces_to_one_copy"], 18)
        self.assertEqual(a.value["copies_per_haplotype_equal_catalogue"], "{'Gar': 11, 'Mac': 7}"); self.assertEqual(info["reversed"], ["Mac"])
        self.assertIn("runs right to left", info["note"]); self.assertTrue(os.path.getsize(info["files"][0]) > 10_000)
        self.assertEqual(info["glyph_mode"]["Gar"], "stagger"); self.assertGreaterEqual(info["glyph_tiers"]["Gar"], 2)          # crowded copies force tiers
        self.assertEqual(a.value["glyph_glyph_overlap"], 0); self.assertEqual(a.status["glyphs_at_real_positions_or_with_leaders"], "PASS")
        for k in ("glyph:unresolved_by_root", "glyph:level_not_assessable", "glyph:assignment_pending", "glyph:not_tree_eligible", "glyph:residual_singleton", "glyph:assigned", "link:ambiguous_many", "link:gene_based_pair"):
            self.assertIn(k, info["legend_kinds"])
    def test_main_facet_leaves_ambiguous_links_out(self):
        a, info = self.draw(mode="main", letter="C")
        self.assertEqual(list(a[a.status == "FAIL"].index), []); self.assertNotIn("link:ambiguous_many", info["legend_kinds"]); self.assertIn("left to the gallery / source data: 2", a.detail["every_ribbon_has_an_evidence_type_in_the_legend"])
        self.assertAlmostEqual(info["width_mm"], 90.0)
    def test_boxes_keep_coordinates_and_physical_colours(self):
        a, _ = self.draw()
        self.assertEqual(a.status["box_width_from_coordinates_only"], "PASS"); self.assertEqual(a.status["gene_boxes_keep_physical_colours"], "PASS"); self.assertEqual(a.status["strand_above_below_as_annotated"], "PASS")
    def test_caption_names_only_what_is_drawn(self):
        a, info = self.draw(); cap = R.caption(self.x["tabs"], info, "Test |")
        self.assertIn("12 of 18 copies carry a group (3 groups; 3 with copies in both haplotypes", cap); self.assertIn("drawn right to left", cap); self.assertNotIn("duplicat", cap.replace("does not show a duplication", "").replace("segmental duplications", ""))
    def test_NEG_planted_count_mismatch_fails(self):
        x = build(os.path.join(self.root, "neg_count")); cat = pd.read_csv(x["p"]["catalogue"], sep="\t")
        new = cat.iloc[[0]].copy(); new["copy_id"] = "Gar:planted"; new["start"] += 50_000; new["end"] += 50_000
        pd.concat([cat, new]).to_csv(x["p"]["catalogue"], sep="\t", index=False)                 # the catalogue now holds one more copy than the plot table
        with self.assertRaises(R.AuditError) as e:
            self.draw(tabs=x["tabs"])
        self.assertIn("copies_per_haplotype_equal_catalogue", str(e.exception))
    def test_NEG_glyph_without_assignment_fails(self):
        t = dict(self.x["tabs"]); c = t["copies"].copy(); c.loc[c.copy_id == "Gar:f2", "assignment_file"] = ""; t["copies"] = c
        with self.assertRaises(R.AuditError) as e:
            self.draw(tabs=t)
        self.assertIn("glyph_has_versioned_assignment_or_explicit_status", str(e.exception))
    def test_NEG_duplicate_group_colour_fails(self):
        t = dict(self.x["tabs"]); leg = t["legend"].copy(); leg.loc[1, "colour_hex"] = leg.loc[0, "colour_hex"]; t["legend"] = leg
        with self.assertRaises(R.AuditError) as e:
            self.draw(tabs=t)
        self.assertIn("legend_one_colour_one_label_per_group", str(e.exception))
    def test_NEG_group_count_differs_from_assignment_file(self):
        x = build(os.path.join(self.root, "neg_group")); f = [r[2] for r in D.assignment_runs(x["p"]) if r[1] == "run of record"][0]
        a = pd.read_csv(f, sep="\t", comment="#"); a.loc[a.copy_id == "Gar:f3", "group"] = "N12.gBBB"; a.to_csv(f, sep="\t", index=False)
        with self.assertRaises(R.AuditError) as e:
            self.draw(tabs=x["tabs"])
        self.assertIn("assignment", str(e.exception))


class TestCrowded(unittest.TestCase):
    def test_too_many_tiers_switch_to_leaders_without_overlap(self):
        root = tempfile.mkdtemp(prefix="fc10_crowd_")
        try:
            ov = F.make(root); p = C.paths("SYN", ov); cat = pd.read_csv(p["catalogue"], sep="\t"); extra = []
            for i in range(40):                                        # 40 more copies 1 kb apart: no room for tiers
                r = cat.iloc[0].copy(); r["copy_id"] = f"Gar:x{i}"; r["gene_id"] = f"x{i}"; r["seq_id"] = f"S_x{i}"; r["start"] = 610_000 + 1_000 * i; r["end"] = r["start"] + 800; r["tree_state"] = "not_in_tree"; r["eligible"] = False; extra.append(r)
            pd.concat([cat, pd.DataFrame(extra)]).to_csv(p["catalogue"], sep="\t", index=False)
            cat = D.load_catalogue(p); ann = D.annotate(cat, D.load_assignments(p)); oto = D.load_oto(p); leg, _ = D.group_legend(p, ann); tabs = D.build_pair(p, ann, oto, D.locus_pairs(p, ann, oto).iloc[0].to_dict(), leg)
            rows, info = R.render(tabs, mode="main", outbase=os.path.join(root, "out", "crowd"), formats=("png",), dpi=100); a = rows.set_index("check")
            self.assertEqual(info["glyph_mode"]["Gar"], "leaders"); self.assertEqual(a.value["glyph_glyph_overlap"], 0); self.assertEqual(list(a[a.status == "FAIL"].index), [])
            self.assertEqual(a.value["glyph_traces_to_one_copy"], 58)
        finally:
            plt.close("all"); shutil.rmtree(root, ignore_errors=True)


if __name__ == "__main__":
    unittest.main(verbosity=2)

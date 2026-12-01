"""Integration tests: the bridge to gfcgraph / gfcrank / fc10, the two historical regressions, the controls (small sizes) and
the reading of the two table schemas. Real project tables are read (read-only); nothing is written outside a temp folder.

    python -B -m unittest tests.test_integration -v          (about 2-4 minutes)
"""
import os, random, subprocess, sys, tempfile, unittest
sys.dont_write_bytecode = True
CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, CODE)
from hogweave import core as C, graphlayer as GL, universe as U
import regressions as R, controls as K

RUNS = os.path.join(GL.WL, "L08_copy_catalogue_hog_graph", "RESULTS", "rebuilt_trees_TRIM_CTL_2026-11-29")
CHECK = os.path.join(RUNS, "L14_CHECK_T1_17taxa_2026-12-01"); SMOKE = os.path.join(RUNS, "TEST_SMOKE_L08fix_2026-12-01")
D = GL.deps()


class Schemas(unittest.TestCase):
    def test_old_tables_use_the_documented_fallbacks(self):
        copies, info = U.load_run(CHECK, "TRIM")
        self.assertEqual(info["columns_read"], []); self.assertEqual(len(info["fallbacks"]), 5)
        self.assertTrue(any(c["hog_kind"] == "residual" for c in copies))            # residual list of the check run
        self.assertTrue(all(c["assignment_state"] for c in copies))

    @unittest.skipUnless(os.path.exists(os.path.join(SMOKE, "B4_end_to_end_TRIM.tsv")), "test folder of the L08 fix not present")
    def test_new_columns_are_read_when_present(self):
        copies, info = U.load_run(SMOKE, "TRIM")
        self.assertEqual(set(info["columns_read"]), set(U.NEW_COLUMNS)); self.assertEqual(info["fallbacks"], [])
        self.assertEqual({c["hog_kind"] for c in copies}, {"", "hog", "singleton", "residual"})
        self.assertTrue(all(c["hog_kind"] == "residual" for c in copies if c["assignment_state"] == "in_residual_group"))
        self.assertTrue(all((c["hog"] == "") == (c["residual_class"] != "") for c in copies))


class Pilot(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.copies, cls.info = U.load_run(CHECK, "TRIM"); cls.info["label"] = "CHECK"
        cls.g, cls.scheme = GL.build_graph(D, "TRIM", cls.copies, cls.info)
        cls.spec = [s for s in GL.view_specs(D, "TRIM", with_rank=False) if s["key"] == "inclusive_gap500kb_min3"][0]
        cls.vid = GL.build_view(D, cls.g, cls.spec); cls.loci = GL.broad_loci(D, cls.g, cls.vid, "TRIM")
        cls.reg, cls.pairs, cls.oto, _ = GL.l22_pairs(D, "TRIM", cls.copies)

    def test_every_eligible_copy_in_one_locus_and_gate(self):
        ms = GL.member_rows(D, self.g, self.vid, "TRIM", {c["copy_id"]: c for c in self.copies})
        want = {c["copy_id"] for c in self.copies if c["in_universe"] and not c["rejected"]}
        self.assertEqual(sorted(m["copy_id"] for m in ms), sorted(want)); D.G.gate(self.g)
        self.assertFalse([m for m in ms if m["rejected"] or m["excluded"]])

    def test_L22_regions_reproduced(self):
        n = {(a["hap"], a["chrom"], a["start"]): a["n_members"] for a in self.loci}
        self.assertEqual(n[("Gar", "C_gar_LG02", 3522805)], 58); self.assertEqual(n[("Mac", "C_mac_LG08", 40859064)], 51)
        self.assertEqual(n[("Gar", "C_gar_LG20", 398450)], 10); self.assertEqual(n[("Mac", "C_mac_LG11", 377095)], 8)
        r = self.reg; self.assertEqual(int(r[(r.hap == "Gar") & (r.chrom == "C_gar_LG02")].copies.max()), 58)

    def test_positional_edges_do_not_depend_on_groups(self):
        """shuffle the groups of the copies (NEG-): loci, evidence rows and components are unchanged"""
        w1, _, _ = GL.w32_evidence(self.loci, D.B2.FAMILIES["TRIM"]["unit_labels"]); o1, _, _ = GL.oto_evidence(D, self.loci, self.oto)
        cp = [dict(c) for c in self.copies]; hogs = [(c["hog"], c["hog_kind"]) for c in cp]; random.Random(7).shuffle(hogs)
        for c, (h, k) in zip(cp, hogs):
            c["hog"], c["hog_kind"] = (h, k) if not c["excluded"] else ("", "")
        info = dict(self.info); g2, _ = GL.build_graph(D, "TRIM", cp, info); vid2 = GL.build_view(D, g2, self.spec); loci2 = GL.broad_loci(D, g2, vid2, "TRIM")
        self.assertEqual(loci2, self.loci)
        w2, _, _ = GL.w32_evidence(loci2, D.B2.FAMILIES["TRIM"]["unit_labels"]); o2, _, _ = GL.oto_evidence(D, loci2, self.oto)
        self.assertEqual((w1, o1), (w2, o2))
        n, c1 = GL.add_correspondence(D, self.g, self.vid, w1 + o1); n, c2 = GL.add_correspondence(D, g2, vid2, w2 + o2)
        self.assertEqual(c1, c2)
        # composition edges exist as their own type and never build a component
        before = len(c1["all"]); D.G.composition_edges(self.g, self.vid, "R3:" + self.scheme)
        self.assertEqual(len(D.G.build_components(self.g, self.vid, "all")), before)
        self.assertTrue(all(e["evidence_type"] in self.g.settings["positional_evidence_types"] for e in self.g.edges_of("locus_match")))

    def test_only_cluster_loci_are_joined(self):
        w, _, _ = GL.w32_evidence(self.loci, D.B2.FAMILIES["TRIM"]["unit_labels"]); o, _, rel = GL.oto_evidence(D, self.loci, self.oto)
        kind = {a["locus"]: a["kind"] for a in self.loci}
        self.assertTrue(all(kind[r["locus_a"]] == "cluster" and kind[r["locus_b"]] == "cluster" for r in w + o))
        self.assertTrue(all("cluster" != kind[r["locus_a"]] or "cluster" != kind[r["locus_b"]] for r in rel))

    def test_rank_views_place_every_copy_once(self):
        index, info = GL.rank_index(D, "TRIM", self.g)
        for s in GL.view_specs(D, "TRIM"):
            if s["rank_gap"] is None:
                continue
            vid = GL.build_view(D, self.g, s, index); ms = GL.member_rows(D, self.g, vid, "TRIM", {c["copy_id"]: c for c in self.copies})
            self.assertEqual(len(ms), len({m["copy_id"] for m in ms})); self.assertEqual(len(ms), 572)


class Regressions(unittest.TestCase):
    def test_R1_components_equal_L20(self):
        rows, ok = R.components_regression(D); self.assertTrue(ok, [r for r in rows if r["verdict"] == "FAIL"])
        self.assertEqual({r["key"]: r["observed_L35"] for r in rows if r["regression"].startswith("R1 components")},
                         {"Gar 1 : Mac 1": 285, "Gar 1 : Mac 2": 6, "Gar 2 : Mac 1": 13, "Gar 2 : Mac 2": 5, "Gar 4 : Mac 3": 1, "Gar 5 : Mac 3": 1})

    def test_R2_TMUDR_equals_W34_ruleB(self):
        rows, ok, s = R.tmudr_regression(); self.assertTrue(ok, [r for r in rows if r["verdict"] == "FAIL"][:5]); self.assertEqual((s["units"], s["rows_differing"]), (126, 0))
        self.assertEqual(s["totals_L35_decision38b"]["Gar_U"], 0)                    # decision 38b reading: no U without callable evidence
        self.assertEqual(s["totals_L35_decision38b"]["Gar_R"], s["totals_L35"]["Gar_R"] + s["totals_L35"]["Gar_U"])


class Controls(unittest.TestCase):
    def test_POS_cells_of_both_routes(self):
        rows = K.l20_fixture_route(D, 4) + K.window_route(D, 12)
        for r in rows:
            if r["kind"] == "POS-":
                self.assertEqual(r["verdict"], "PASS", r)
        self.assertEqual([r for r in rows if r["cell"] == "NEG-composition_only_pair_joined"][0]["called"], 0)

    def test_NEG_real_pairs_shuffled_genome_wide(self):
        rows = K.real_window_shuffle(D, CHECK, B=10, families=("TRIM",))
        self.assertEqual(rows[0]["verdict"], "PASS", rows[0])


class Runner(unittest.TestCase):
    def test_of_record_is_refused_for_a_check_folder(self):
        p = subprocess.run([sys.executable, "-B", os.path.join(CODE, "run_hogweave.py"), "--run-dir", CHECK, "--of-record", "--out", tempfile.mkdtemp(), "--summary-out", tempfile.mkdtemp()],
                           capture_output=True, text=True)
        self.assertNotEqual(p.returncode, 0); self.assertIn("REFUSED", p.stderr + p.stdout)


if __name__ == "__main__":
    unittest.main()

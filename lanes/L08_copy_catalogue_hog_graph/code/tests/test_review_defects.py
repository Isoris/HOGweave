"""Defects named by the independent review of 2026-11-29 (registry ids in the test names): decided support default, excluded
copies never grouped, loss-aware root, species-tree pruning, catalogue proteins checked against the exclusion BED, source-interval
ambiguity flag, a proposal layer is never a scheme of record. Synthetic fixtures (fixtures/synth, synth_reconcile)."""
import os, shutil, sys, tempfile, unittest
sys.dont_write_bytecode = True
CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, CODE); sys.path.insert(0, os.path.join(CODE, "validation"))
import gfcgraph as G
from tests import test_reconcile as T

OUT = {"outgroup": ["Fix_out"]}


class TestSupportDefault_HOG_AUTH_I010(unittest.TestCase):
    def test_POS_the_decided_80_95_rule_is_the_default_of_assign_hogs(self):
        g = T.graph(); a = G.assign_hogs(g, "T_rec", T.ST_TXT, ["NX"], OUT); b = G.assign_hogs(T.graph(), "T_rec", T.ST_TXT, ["NX"], OUT, min_support=[80, 95])
        self.assertEqual(a["scheme"], b["scheme"]); self.assertIn("|s80+95", a["scheme"]); self.assertEqual(g.meta["hog_schemes"][a["scheme"]]["min_support"], [80, 95])
        self.assertFalse(g.ledgers.get("hog_settings"))

    def test_NEG_no_threshold_must_be_explicit_and_is_logged(self):
        g = T.graph(); free = G.assign_hogs(g, "T_rec", T.ST_TXT, ["NX"], OUT, min_support=None); dflt = G.assign_hogs(g, "T_rec", T.ST_TXT, ["NX"], OUT)
        self.assertIn("|snone", free["scheme"]); self.assertNotEqual(len(free["groups"]), len(dflt["groups"]))        # the 30 / 40 duplication is cut only without a threshold
        led = g.ledgers["hog_settings"]; self.assertEqual(len(led), 1); self.assertIn("NOT applied", led[0]["note"]); self.assertIn("assign_hogs", led[0]["function"])

    def test_default_reaches_root_sensitivity_and_configurations(self):
        g = T.graph(); d = G.root_sensitivity(g, "T_rec", T.ST_TXT, "NX", [OUT])[0]; e = G.root_sensitivity(g, "T_rec", T.ST_TXT, "NX", [OUT], min_support=[80, 95])[0]
        f = G.root_sensitivity(g, "T_rec", T.ST_TXT, "NX", [OUT], min_support=None)[0]
        self.assertEqual(d[0]["groups"], e[0]["groups"]); self.assertNotEqual(d[0]["groups"], f[0]["groups"]); self.assertEqual(len(g.ledgers["hog_settings"]), 1)
        spec = dict(topology="ML", tree_id="T_rec", species_tree=T.ST_TXT, panel="4taxa", repertoire="full", roots=[OUT])
        c1, _ = G.configurations_from_trees(g, [spec], "NX"); c2, _ = G.configurations_from_trees(g, [dict(spec, min_support=None)], "NX")
        self.assertNotEqual(len(set(c1[0]["partition"].values())), len(set(c2[0]["partition"].values()))); self.assertEqual(len(g.ledgers["hog_settings"]), 2)

    def test_a_tree_with_one_support_value_gives_no_high_confidence_duplication_under_the_default(self):
        tmp = tempfile.mkdtemp()
        try:
            import re
            txt = re.sub(r"\)(\d+)/\d+:", r")\1:", T.text("tree_unrooted.nwk"))
            with open(os.path.join(tmp, "one.nwk"), "w", encoding="utf-8") as f:
                f.write(txt)
            shutil.copy(os.path.join(T.RF, "bridge.tsv"), tmp); g = G.build_file(T.SYN)
            G.import_tree(g, dict(tree_id="T1", file="one.nwk", source_lane="FIX", support_labels=["SH-aLRT"], leaf=T.LEAF, hap_of_species={"Fix_gar": "Gar", "Fix_mac": "Mac"},
                                  bridge={"file": "bridge.tsv", "from": "leaf_id", "to": "gene"}), tmp)
            r = G.assign_hogs(g, "T1", T.ST_TXT, ["NX"], OUT)
            self.assertFalse([n for n in r["nodes"] if n["call"] == "duplication" and n["support"]])        # only a node without any support value (root / terminal branch convention) can stay a duplication
            self.assertGreater(sum(1 for n in r["nodes"] if n["call"] == "unresolved"), 0)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


class TestExcludedCopies_HOG_FC03_I071_I080(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(); shutil.copy(os.path.join(T.RF, "tree_unrooted.nwk"), cls.tmp)
        with open(os.path.join(T.RF, "bridge.tsv"), encoding="utf-8") as f:
            b = f.read().replace("G_006\tgA6", "G_006\tgA8")                     # gA8 lies in the excluded interval of the fixture
        with open(os.path.join(cls.tmp, "bridge.tsv"), "w", encoding="utf-8") as f:
            f.write(b)
        cls.g = G.build_file(T.SYN)
        G.import_tree(cls.g, dict(tree_id="T_x", file="tree_unrooted.nwk", source_lane="FIX", support_labels=["SH-aLRT", "UFBoot"], leaf=T.LEAF, hap_of_species={"Fix_gar": "Gar", "Fix_mac": "Mac"},
                                  bridge={"file": "bridge.tsv", "from": "leaf_id", "to": "gene"}), cls.tmp)
        cls.res = G.assign_hogs(cls.g, "T_x", T.ST_TXT, ["NY", "NX"], OUT)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_NEG_copy_in_an_excluded_interval_gets_no_group_and_is_not_counted(self):
        g = self.g; s = self.res["scheme"]; self.assertTrue(g.nodes["Gar:gA8"]["excluded"])
        self.assertFalse([e for e in g.edges_of("in_hog", src="Gar:gA8") if e["evkey"] == s]); self.assertFalse([e for e in g.edges_of("copy_under_dup_node", src="Gar:gA8") if e["evkey"] == s])
        row = next(r for r in self.res["table"] if r["copy_id"] == "Gar:gA8"); self.assertEqual((row["state"], row["group_NX"]), ("excluded_interval", ""))
        self.assertTrue(all("Gar:gA8" not in x["copies"] for x in self.res["groups"])); self.assertEqual(g.meta["hog_schemes"][s]["copies_on_excluded_intervals_not_assigned"], ["Gar:gA8"])
        self.assertEqual(sum(g.nodes[h]["n_leaves_on_excluded_copies"] for h in g.nodes_of("hog") if g.nodes[h].get("scheme") == s and g.nodes[h]["level"] == "NX"), 1)
        self.assertNotIn("Gar:gA8", G.scheme_partition(g, s, include_excluded=True)); G.gate(g)

    def test_NEG_gate_refuses_a_group_assignment_of_an_excluded_copy(self):
        g = self.g; s = self.res["scheme"]; h = next(h for h in g.nodes_of("hog") if g.nodes[h].get("scheme") == s and g.nodes[h]["level"] == "NX")
        g.add_edge("in_hog", "Gar:gA8", h, evkey=s, scheme=s, assignment="primary")
        try:
            with self.assertRaises(G.GateError) as cm:
                G.gate(g)
            self.assertIn("T07_no_group_for_an_excluded_copy", str(cm.exception))
        finally:
            del g.edges[("in_hog", "Gar:gA8", h, s)]; g._out = g._in = None
        G.gate(g)


class TestRootsAndPruning_HOG_AUTH_I012_I014(unittest.TestCase):
    def test_loss_aware_root_is_its_own_specification(self):
        st = G.SpeciesTree(T.ST_TXT); gt = G.gene_tree_from_newick(T.text("tree_unrooted.nwk")); a = G.roots(gt, st, "min_dup"); b = G.roots(gt, st, "min_dup_min_loss")
        self.assertTrue(b and len(b) <= len(a)); self.assertTrue(all(k.startswith("min_dup_min_loss#") for k, _ in b)); self.assertTrue({r for _, r in b} <= {r for _, r in a})
        losses = {r: G.Rooted(gt, st, r).losses for _, r in a}; self.assertEqual({losses[r] for _, r in b}, {min(losses.values())})
        rows = G.root_sensitivity(T.graph(), "T_rec", T.ST_TXT, "NX", ["min_dup_min_loss"])[0]; self.assertTrue(all(r["applied"] for r in rows))

    def test_species_tree_is_pruned_to_the_taxa_of_the_gene_tree(self):
        st, removed, gone = G.prune_species_tree(T.ST_TXT, {"Fix_gar", "Fix_mac", "Fix_out"})
        self.assertEqual((removed, gone, sorted(st.leaves)), (["Fix_sis"], ["NY"], ["Fix_gar", "Fix_mac", "Fix_out"])); self.assertIn("NX", st.mask); self.assertNotIn("NY", st.mask)
        self.assertEqual(G.prune_species_tree(T.ST_TXT, {"Fix_gar", "Fix_mac", "Fix_sis", "Fix_out"})[1:], ([], []))
        g = T.graph(); sis = [g.nodes[n]["label_as_given"] for n in g.nodes_of("tree_node") if g.nodes[n]["is_leaf"] and g.nodes[n]["species"] == "Fix_sis"]
        r = G.assign_hogs(g, "T_rec", T.ST_TXT, ["NX"], OUT, drop_leaves=sis); m = g.meta["hog_schemes"][r["scheme"]]
        self.assertEqual((m["species_removed_by_pruning"], m["species_tree_nodes_collapsed"]), (["Fix_sis"], ["NY"]))
        with self.assertRaises(ValueError):
            G.assign_hogs(g, "T_rec", T.ST_TXT, ["NY", "NX"], OUT, drop_leaves=sis)                 # NY does not exist once Fix_sis is absent
        full = G.assign_hogs(T.graph(), "T_rec", T.ST_TXT, ["NX"], OUT, drop_leaves=sis, prune=False)
        self.assertEqual(sorted(map(tuple, (x["copies"] for x in r["groups"]))), sorted(map(tuple, (x["copies"] for x in full["groups"]))))


class TestProposalLayerIsNeverAHogScheme(unittest.TestCase):
    def test_NEG_revised_grouping_layer_cannot_be_the_scheme_of_record(self):
        from gfcgraph import ognet as O
        g = T.graph(); v = O.attach_to_graph(g, "REV|FIX|v1|test", [dict(hap="Gar", id="gA1", revised_group="OG1+OG2", change="merged"), dict(hap="Gar", id="gA2", revised_group="OG1+OG2", change="merged"),
                                                                    dict(hap="Mac", id="mA1", revised_group="OG3/a1", change="split")])
        self.assertEqual(g.meta["hog_schemes"][v]["kind_of_scheme"], O.PROPOSAL_KIND); self.assertEqual(len(G.scheme_partition(g, v)), 3)
        with self.assertRaises(ValueError):
            G.set_scheme_of_record(g, v)
        ml = G.assign_hogs(g, "T_rec", T.ST_TXT, ["NX"], OUT)["scheme"]; self.assertEqual(G.set_scheme_of_record(g, ml), [ml])
        s, _ = G.compare_schemes(g, ml, v); self.assertEqual(s["shared_members"], 3)               # comparable as a layer, never of record
        self.assertNotIn(v, g.meta["r3_schemes_of_record"]); G.gate(g)
        self.assertIn("never a HOG scheme", O.__doc__); self.assertIn("not a validation", O.__doc__)


class TestCataloguePositions_HOG_FC03_I095_I087(unittest.TestCase):
    def test_bed_and_source_interval_checks(self):
        import b2_family_repertoire as B2
        bed = B2.read_bed(os.path.join(CODE, "fixtures", "family_ctl", "exclusion.bed")); self.assertEqual(len(bed), 2)
        self.assertTrue(B2.in_bed(bed, "C_mac_LG15", 26034389, 26034400)); self.assertFalse(B2.in_bed(bed, "C_mac_LG15", 26034000, 26034388))      # BED is 0-based half-open
        self.assertFalse(B2.in_bed(bed, "C_mac_LG11", 26034389, 26034400))
        self.assertTrue(B2.in_source_interval("C_gar_LG03", 9593293, 9600000)); self.assertFalse(B2.in_source_interval("C_gar_LG03", 9593294, 9600000))
        self.assertTrue(B2.in_source_interval("C_mac_LG11", 800000, 861760)); self.assertFalse(B2.in_source_interval("C_mac_LG15", 861760, 900000))

    def test_real_catalogue_panel_proteins_outside_the_candidate_tables_carry_a_position_check(self):
        import json
        ti = os.path.join(os.path.dirname(CODE), "RESULTS", "tree_inputs_TRIM_CTL_2026-11-29")
        for fam in ("TRIM", "CTL"):
            p = os.path.join(ti, f"{fam}_manifest.json")
            if not os.path.exists(p):
                self.skipTest("tree-input manifests not on disk")
            with open(p, encoding="utf-8") as f:
                m = json.load(f)
            rows = m.get("catalogue_panel_proteins_outside_the_candidate_tables")
            self.assertIsNotNone(rows, "manifest written before the position check: rerun validation/b2_family_repertoire.py")
            for r in rows:
                self.assertTrue(r["position_check"]); self.assertTrue(r["excluded"] or "outside every excluded interval" in r["position_check"])


if __name__ == "__main__":
    unittest.main()

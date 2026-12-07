"""Addendum 5, items HOG.FC03.I26 / I27 (registry HOG.FC03.I093): the B4 core on the synthetic tree with a planted history
(fixtures/synth_reconcile): root ensemble, root-stable nested groups, stored scheme of record, stability, figure data, pruned
Newick writer and the leaf relabelling of the command."""
import os, sys, unittest
sys.dont_write_bytecode = True
CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, CODE); sys.path.insert(0, os.path.join(CODE, "validation"))
import gfcgraph as G
from gfcgraph import b4
from tests import test_reconcile as T



def setUpModule():          # 0.7.6: this module tests the scheme of gfcgraph 0.7.0 - 0.7.5 (loss-aware roots), which stays selectable by name
    b4.ROOT_RULE_DEFAULT = "H19_loss_aware_2026-12-01"


def tearDownModule():
    b4.ROOT_RULE_DEFAULT = "author_2026-11-29"


class TestB4Core(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.g = T.graph()
        cls.pairs = {("Gar:gA5", "Mac:mA5"), ("Gar:gA1", "Mac:mA1")}
        def micro(members):
            ms = sorted(members); p = [(a, b) for a in ms for b in ms if a < b and a[:3] != b[:3]]; return len(p), sum(1 for x in p if x in cls.pairs)
        cls.r = b4.process_tree(cls.g, "T_rec", T.ST_TXT, ["NY", "NX"], outgroup=["Fix_out"], panels={"3taxa": ["Fix_sis"]}, pair_support=micro)

    def test_POS_planted_groups_come_back_as_root_stable_groups_under_the_decided_support_rule(self):
        got = {frozenset(s): ("hog" if len(s) > 1 else "singleton") for s in self.r["levels"]["NX"]["groups"]}
        self.assertEqual(set(got), set(T.TRUTH)); self.assertEqual(self.r["min_support"], [80, 95]); self.assertIn("|s80+95", self.r["scheme"])
        # 2026-12-01 (root set): the stored scheme uses the loss-aware roots + the outgroup root (here 1 + 1); the full root set is the sensitivity run (was: n_roots > 2)
        self.assertEqual(self.r["levels"]["NX"]["n_roots"], 2); self.assertGreater(self.r["levels"]["NX"]["full_root_set"]["n_roots"], 2); self.assertFalse(self.g.ledgers.get("hog_settings"))

    def test_scheme_is_stored_nested_and_can_be_the_scheme_of_record_without_a_chosen_root(self):
        g = self.g; s = self.r["scheme"]; m = g.meta["hog_schemes"][s]; self.assertIn("no root chosen", m["root"]); self.assertEqual(G.set_scheme_of_record(g, s), [s])
        self.assertEqual({frozenset(c for c, h in G.scheme_partition(g, s).items() if h == k) for k in set(G.scheme_partition(g, s).values())}, set(T.TRUTH))
        nx = [h for h in g.nodes_of("hog") if g.nodes[h].get("scheme") == s and g.nodes[h]["level"] == "NX"]; self.assertTrue(all(g.edges_of("hog_nested_in", src=h) for h in nx))
        v = G.build_view(g, G.view_presets(f"R3:{s}")["inclusive"]); self.assertEqual(sum(G.count_copies(g, v).values()), 11); G.gate(g)

    def test_stability_table_has_the_dimensions_and_the_microsynteny_support(self):
        st = self.r["stability"]; self.assertEqual(st["base"]["topology"], "ML"); g5 = next(x for x in st["groups"] if x["members"] == ["Gar:gA5", "Mac:mA5"])
        self.assertEqual((g5["state"], g5["microsynteny_pairs"], g5["microsynteny_supported_pairs"]), ("stable", 1, 1)); self.assertIn("panel_score", g5)
        self.assertTrue(all(c["state"] in ("assigned", "unresolved_by_root", "excluded_interval", "not_grouped_at_this_level") for c in self.r["copies"]))

    def test_NEG_copy_whose_group_changes_with_the_root_is_unresolved_not_forced(self):
        a = {"Gar:gA1": "x", "Gar:gA2": "x", "Mac:mA1": "y"}; b = {"Gar:gA1": "x", "Gar:gA2": "y", "Mac:mA1": "y"}
        core, unres = b4._core([a, b]); self.assertEqual((core, unres), ([], ["Gar:gA1", "Gar:gA2", "Mac:mA1"]))
        core, unres = b4._core([a, dict(a, **{"Mac:mA1": "z"})]); self.assertEqual(([sorted(s) for s in core], unres), ([["Gar:gA1", "Gar:gA2"], ["Mac:mA1"]], []))

    def test_NEG_level_absent_from_the_pruned_species_tree_is_said_not_guessed(self):
        g = T.graph(); sis = [g.nodes[n]["label_as_given"] for n in g.nodes_of("tree_node") if g.nodes[n]["is_leaf"] and g.nodes[n]["species"] == "Fix_sis"]
        gt = G.gene_tree_from_graph(g, "T_rec", drop_leaves=sis); txt = b4.write_newick(gt)
        import tempfile, shutil
        tmp = tempfile.mkdtemp()
        try:
            with open(os.path.join(tmp, "p.nwk"), "w", encoding="utf-8") as f:
                f.write(txt)
            shutil.copy(os.path.join(T.RF, "bridge.tsv"), tmp)
            G.import_tree(g, dict(tree_id="T_p", file="p.nwk", source_lane="FIX", support_labels=["SH-aLRT", "UFBoot"], leaf=T.LEAF, hap_of_species={"Fix_gar": "Gar", "Fix_mac": "Mac"},
                                  bridge={"file": "bridge.tsv", "from": "leaf_id", "to": "gene"}), tmp)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
        # B4 node fix 2026-11-30: the level that is absent (NY, no Fix_sis) is NOT_ASSESSABLE and the other level is still assigned
        r = b4.process_tree(g, "T_p", T.ST_TXT, ["NY", "NX"]); self.assertEqual(r["state"], "stored"); self.assertEqual(r["level_states"]["NY"]["state"], G.NOT_ASSESSABLE)
        self.assertEqual((r["levels_assigned"], r["primary_level"], sorted(r["levels"])), (["NX"], "NX", ["NX"]))
        r0 = b4.process_tree(g, "T_p", T.ST_TXT, ["NY"]); self.assertEqual(r0["scheme"], ""); self.assertIn("NY", r0["state"])          # no level left: nothing is stored
        r2 = b4.process_tree(g, "T_p", T.ST_TXT, ["NX"], outgroup=["Fix_out"]); self.assertEqual(r2["state"], "stored"); self.assertEqual(sum(len(s) for s in r2["levels"]["NX"]["groups"]) + len(r2["levels"]["NX"]["unresolved"]), 11)    # every copy is in a root-stable group or unresolved by root
        self.assertEqual(r2["species_removed_by_pruning"], ["Fix_sis"]); self.assertEqual(len(gt.leaf), 12)

    def test_figure_data_tables(self):
        lv, nd, key = b4.figure_tables(self.g, "T_rec", self.r["copies"], {"Fix_sis|S_b|OG0000001": {"tag": "sister species"}})
        self.assertEqual([x["leaf_order"] for x in lv], list(range(1, 16))); self.assertEqual({x["tag"] for x in lv}, {"Gar", "Mac", "outgroup", "sister species"})
        self.assertEqual(len({x["colour_key"] for x in lv if x["group"]}), len(key)); self.assertTrue(all(x["group_stability"] for x in lv if x["group"]))
        cls = {x["label_as_given"]: x["support_class"] for x in nd if not x["is_leaf"] and x["label_as_given"]}
        self.assertEqual((cls["30/40"], cls["95/100"]), ("uncertain", "high confidence")); self.assertEqual(sum(1 for x in nd if x["parent_index"] == ""), 1)
        self.assertEqual(max(x["n_leaves_below_as_serialised"] for x in nd), 15)

    def test_relabel_of_the_command_refuses_an_unknown_leaf(self):
        import b4_rebuilt_trees as C
        t, seen = C.relabel("((L000001:0.1,M000002:0.2)90/99:0.1,L000003:0.3);", {"L000001": "A|L000001|S", "M000002": "B|M000002|S", "L000003": "C|L000003|S"})
        self.assertEqual(t, "((A|L000001|S:0.1,B|M000002|S:0.2)90/99:0.1,C|L000003|S:0.3);"); self.assertEqual(len(seen), 3)
        with self.assertRaises(ValueError):
            C.relabel("(L000001:0.1,L999999:0.2);", {"L000001": "A|L000001|S"})


def _pruned_tree(g, tid, drop_species):
    """import the fixture tree without the leaves of `drop_species` as a new tree of the graph (the shape of a subset tree)"""
    import tempfile, shutil
    drop = [g.nodes[n]["label_as_given"] for n in g.nodes_of("tree_node") if g.nodes[n]["tree_id"] == "T_rec" and g.nodes[n]["is_leaf"] and g.nodes[n]["species"] in drop_species]
    txt = b4.write_newick(G.gene_tree_from_graph(g, "T_rec", drop_leaves=drop)); tmp = tempfile.mkdtemp()
    try:
        with open(os.path.join(tmp, "p.nwk"), "w", encoding="utf-8") as f:
            f.write(txt)
        shutil.copy(os.path.join(T.RF, "bridge.tsv"), tmp)
        G.import_tree(g, dict(tree_id=tid, file="p.nwk", source_lane="FIX", support_labels=["SH-aLRT", "UFBoot"], leaf=T.LEAF, hap_of_species={"Fix_gar": "Gar", "Fix_mac": "Mac"},
                              bridge={"file": "bridge.tsv", "from": "leaf_id", "to": "gene"}), tmp)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def _sets(groups):
    return {frozenset(s) for s in groups}


class TestB4NodeFix_2026_11_30(unittest.TestCase):
    """B4 node fix: a requested ancestral level that is not a node of the species tree pruned to the taxa of a tree (or of one
    stability configuration) is NOT_ASSESSABLE there, with the reason and the missing taxa; the other levels are assigned; no
    group is made at that level and no other node replaces it. Fixture species tree: (((Fix_gar,Fix_mac)NX,Fix_sis)NY,Fix_out)NR."""
    SP17 = os.path.join(CODE, "fixtures", "family_ctl", "trees", "species_tree_17sp_ASTRAL_collapsed.nwk")
    PROJECTED = ["Channallabes_apus", "Clarias_dussumieri", "Plotosus_lineatus", "Trichomycterus_rosablanca"]

    def test_NEG_tree_that_lacks_one_side_of_a_deeper_split_is_NOT_ASSESSABLE_there_POS_groups_at_the_Gar_Mac_level(self):
        g = T.graph(); _pruned_tree(g, "T_p", {"Fix_sis"})                       # no Fix_sis: NY (deeper split) has one side only
        r = b4.process_tree(g, "T_p", T.ST_TXT, ["NY", "NX"], outgroup=["Fix_out"]); ny = r["level_states"]["NY"]
        self.assertEqual((ny["state"], ny["node"], ny["taxa_missing"], ny["lineages_without_taxon"]), (G.NOT_ASSESSABLE, "", ["Fix_sis"], ["Fix_sis"]))
        self.assertIn("absent after pruning", ny["reason"]); self.assertIn("Fix_sis", ny["reason"]); self.assertEqual(r["level_states"]["NX"]["state"], "present")
        self.assertNotIn("NY", r["levels"]); g1 = T.graph(); _pruned_tree(g1, "T_p", {"Fix_sis"})
        alone = b4.process_tree(g1, "T_p", T.ST_TXT, ["NX"], outgroup=["Fix_out"])                                       # the Gar-Mac level asked alone: the path that already worked
        self.assertEqual((r["levels"]["NX"], r["scheme"]), (alone["levels"]["NX"], alone["scheme"])); self.assertTrue(_sets(r["levels"]["NX"]["groups"]) <= set(T.TRUTH))
        g2 = T.graph(); _pruned_tree(g2, "T_p", {"Fix_sis"}); og = b4.process_tree(g2, "T_p", T.ST_TXT, ["NY", "NX"], roots=(), outgroup=["Fix_out"])
        self.assertEqual(_sets(og["levels"]["NX"]["groups"]), set(T.TRUTH))                                              # correct (planted) groups at the Gar-Mac level under the outgroup root
        self.assertEqual({c["group_NY"] for c in r["copies"]}, {G.NOT_ASSESSABLE}); self.assertEqual(sum(1 for c in r["copies"] if c["state"] in ("assigned", "unresolved_by_root")), 11)
        hogs = [g.nodes[h] for h in g.nodes_of("hog") if g.nodes[h].get("scheme") == r["scheme"]]; self.assertEqual({h["level"] for h in hogs}, {"NX"})     # no group invented at NY
        m = g.meta["hog_schemes"][r["scheme"]]; self.assertEqual((m["levels"], m["levels_requested"], sorted(m["levels_not_assessable"])), (["NX"], ["NY", "NX"], ["NY"]))
        self.assertEqual([(x["configuration"], x["level"], x["state"]) for x in r["not_assessable"]], [("ML|all_taxa_of_the_tree|all_leaves", "NY", G.NOT_ASSESSABLE)])
        G.set_scheme_of_record(g, r["scheme"]); G.gate(g)

    def test_NEG_primary_level_absent_is_said_in_every_row_and_never_renamed(self):
        g = T.graph(); _pruned_tree(g, "T_q", {"Fix_mac"})                       # one side of the Gar-Mac split (NX) has no sequence
        r = b4.process_tree(g, "T_q", T.ST_TXT, ["NY", "NX"], outgroup=["Fix_out"])
        self.assertEqual((r["state"], r["levels_assigned"], r["primary_level"], r["primary_level_requested"]), ("stored", ["NY"], "NY", "NX"))
        self.assertEqual(({c["group_NX"] for c in r["copies"]}, {c["level"] for c in r["copies"]}), ({G.NOT_ASSESSABLE}, {"NY"})); self.assertEqual(r["level_states"]["NX"]["taxa_missing"], ["Fix_mac"])
        self.assertEqual({g.nodes[h]["level"] for h in g.nodes_of("hog") if g.nodes[h].get("scheme") == r["scheme"]}, {"NY"}); G.set_scheme_of_record(g, r["scheme"]); G.gate(g)

    def test_NEG_stability_configuration_without_one_side_of_the_split_no_longer_stops_the_run(self):
        """the shape that stopped B4 on CTL_S06, CTL_S09, TRIM_S06: the level exists in the tree as delivered, and one stability
        configuration (here a repertoire without any Fix_mac leaf) prunes the species tree so that the level is gone"""
        g = T.graph(); mac = [g.nodes[n]["label_as_given"] for n in g.nodes_of("tree_node") if g.nodes[n]["is_leaf"] and g.nodes[n]["species"] == "Fix_mac"]
        gt = G.gene_tree_from_graph(g, "T_rec", mac); st = G.prune_species_tree(T.ST_TXT, set(gt.leaf.values()))[0]
        self.assertNotIn("NX", st.mask)
        with self.assertRaises(ValueError):                                      # the low-level cut still refuses a node that does not exist
            G.Rooted(gt, st, G.roots(gt, st, "midpoint")[0][1]).hogs("NX")
        spec = dict(topology="ML", tree_id="T_rec", species_tree=T.ST_TXT, panel="all", repertoire="no_mac", drop_leaves=mac, roots=["min_dup", "midpoint"])
        cfg, sk = G.configurations_from_trees(g, [spec], "NX"); self.assertEqual(cfg, [])
        self.assertEqual([(x["state"], x["level"], x["taxa_missing"], x["repertoire"]) for x in sk], [(G.NOT_ASSESSABLE, "NX", ["Fix_mac"], "no_mac")]); self.assertIn("Fix_mac", sk[0]["reason"])
        cfg, sk = G.configurations_from_trees(g, [spec], "NY"); self.assertTrue(cfg); self.assertFalse(sk)                # the other level is still assessed in that configuration
        r = b4.process_tree(g, "T_rec", T.ST_TXT, ["NY", "NX"], outgroup=["Fix_out"], repertoires={"no_mac": mac})
        self.assertEqual(r["state"], "stored"); self.assertEqual(_sets(r["levels"]["NX"]["groups"]), set(T.TRUTH))
        self.assertEqual([(x["configuration"], x["level"], x["taxa_missing"]) for x in r["not_assessable"]], [("ML|all_taxa_of_the_tree|no_mac", "NX", ["Fix_mac"])])
        self.assertEqual(r["stability"]["slices"]["repertoire"], r["stability"]["slices"]["root"])                        # the repertoire dimension holds the base value only: said, not scored

    def test_POS_tree_where_every_level_exists_is_unchanged(self):
        g = T.graph(); r = b4.process_tree(g, "T_rec", T.ST_TXT, ["NY", "NX"], outgroup=["Fix_out"], panels={"3taxa": ["Fix_sis"]})
        self.assertEqual({k: (v["state"], v["node"]) for k, v in r["level_states"].items()}, {"NY": ("present", "NY"), "NX": ("present", "NX")})
        self.assertEqual((r["not_assessable"], r["levels_assigned"], r["primary_level"], r["primary_level_requested"]), ([], ["NY", "NX"], "NX", "NX"))
        self.assertEqual(_sets(r["levels"]["NX"]["groups"]), set(T.TRUTH)); self.assertEqual(list(r["copies"][0])[:9], ["copy_id", "leaf", "scheme", "level", "state", "group", "group_stability", "n_alternative_groups", "group_NY"])      # the columns before 2026-12-01, same names and order
        self.assertEqual(list(r["copies"][0])[9:], ["group_kind", "group_flags", "group_stability_by_scores", "assignment_state", "assignment_cause", "reason_code", "discovery_source", "root_set", "state_full_root_set", "group_full_root_set", "state_with_kind", "group_NY_kind"])    # appended 2026-12-01 (the last two in the fix round, 0.7.1)
        self.assertNotIn(G.NOT_ASSESSABLE, {c["group_NY"] for c in r["copies"]}); self.assertFalse([x for x in r["skipped"] if x.get("state") == G.NOT_ASSESSABLE])
        # every configuration equals the direct cut (reconcile.Rooted.hogs, the path before the fix) on the same pruned tree and root
        gt = G.gene_tree_from_graph(g, "T_rec"); st = G.SpeciesTree(T.ST_TXT); N = g.nodes
        copy_of = {N[e["src"]]["index"]: e["dst"] for e in g.edges_of("leaf_is_copy") if N[e["src"]]["tree_id"] == "T_rec" and e["eligible"] and not N[e["dst"]]["excluded"]}
        for lev in ("NY", "NX"):
            cfg, sk = G.configurations_from_trees(g, [dict(topology="ML", tree_id="T_rec", species_tree=T.ST_TXT, panel="all", repertoire="all", roots=["min_dup", "midpoint"])], lev)
            direct = {key: G.partition_of(G.Rooted(gt, st, rt, "species_overlap", [80, 95], 0), lev, lambda i: copy_of.get(i)) for spec in ("min_dup", "midpoint") for key, rt in G.roots(gt, st, spec)}
            self.assertEqual({c["root"]: c["partition"] for c in cfg}, direct); self.assertFalse(sk)

    def test_node_equivalence_between_the_13_and_the_17_taxon_pruned_trees(self):
        with open(self.SP17, encoding="utf-8") as f:
            st17 = G.SpeciesTree(f.read())
        st13, removed, gone = G.prune_species_tree(st17, set(st17.leaves) - set(self.PROJECTED)); self.assertEqual((len(st17.leaves), len(st13.leaves)), (17, 13))
        self.assertEqual(sorted(gone), ["N13", "N14"])                           # C. gariepinus is alone on its side once Ch. apus and C. dussumieri are out
        eq = {(r["node_17"], r["node_13"]) for r in G.node_equivalence_table(st17, st13, "17", "13")}
        self.assertTrue({("N0", "N0"), ("N12", "N12"), ("N15", "N15")} <= eq); self.assertFalse({a for a, b in eq} & {"N13", "N14"}); self.assertTrue(all(a == b for a, b in eq))
        self.assertEqual({lv: G.resolve_level(st17, lv, st13)["state"] for lv in ("N0", "N12", "N15", "N13", "N14")},
                         {"N0": "present", "N12": "present", "N15": "present", "N13": G.NOT_ASSESSABLE, "N14": G.NOT_ASSESSABLE})
        n13 = G.resolve_level(st17, "N13", st13); self.assertEqual((n13["taxa_missing"], n13["taxa_present"], n13["node"]), (["Channallabes_apus", "Clarias_dussumieri"], ["Clarias_gariepinus"], ""))
        # the same rule on a species tree with OTHER node names: the node with the same taxa below it is used and the mapping is recorded
        other = G.SpeciesTree(st13.text.replace(")N12", ")X12").replace(")N0", ")X0")); r = G.resolve_level(st17, "N12", other)
        self.assertEqual((r["state"], r["node"]), ("mapped_equivalent", "X12")); self.assertIn("N12 -> X12", r["rule"]); self.assertEqual(G.resolve_level(st17, "N0", other)["node"], "X0")
        # the taxa of the three subsets that stopped B4 (no C. fuscus): N12 is a node of the 17- and of the 13-taxon tree; without Gar and Mac leaves it is not
        s17 = ["Ameiurus_melas", "Channallabes_apus", "Clarias_dussumieri", "Clarias_gariepinus", "Clarias_macrocephalus", "Pangasianodon_hypophthalmus", "Silurus_meridionalis"]
        for keep, want in ((s17, "present"), ([x for x in s17 if x not in self.PROJECTED], "present"), ([x for x in s17 if x not in ("Clarias_gariepinus", "Clarias_macrocephalus")], G.NOT_ASSESSABLE)):
            r = G.resolve_level(st17, "N12", G.prune_species_tree(st17, keep)[0], keep); self.assertEqual(r["state"], want)
        self.assertEqual((r["taxa_missing"], r["lineages_without_taxon"]), (["Clarias_fuscus", "Clarias_gariepinus", "Clarias_macrocephalus"], ["N15"]))
        only = G.resolve_level(st17, "N12", G.prune_species_tree(st17, ["Clarias_gariepinus"])[0], ["Clarias_gariepinus"])      # one species left: the tree is returned unpruned, the level is still not assessable
        self.assertEqual(only["state"], G.NOT_ASSESSABLE)
        with self.assertRaises(ValueError):
            G.resolve_level(st17, "N99", st13)


if __name__ == "__main__":
    unittest.main()

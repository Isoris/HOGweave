"""Tests of the tree import (gfcgraph.trees) on a SYNTHETIC tree (fixtures/synth_tree) attached to the synthetic graph.
No real tree is read here. POS- = must be found / kept. NEG- = must be refused, listed or left unchanged.

    python -B -m unittest discover -s tests -v
"""
import contextlib, io, json, os, sys, tempfile, unittest
sys.dont_write_bytecode = True
CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, CODE)
import gfcgraph as G
from gfcgraph.model import read_tsv
import gfc_graph as cli

SYN = os.path.join(CODE, "fixtures", "synth", "config.json")
TF = os.path.join(CODE, "fixtures", "synth_tree")
MAP = os.path.join(TF, "mapping.json")


def with_scheme():
    g = G.build_file(SYN)
    G.add_hogs(g, "MLFIX", [dict(r, id=r["gid"]) for r in read_tsv(os.path.join(TF, "ml_groups.tsv"))], read_tsv(os.path.join(TF, "ml_group_meta.tsv")),
               {"method": "fixture tree clades"}, "fixture")
    return g


def loaded():
    g = with_scheme(); G.import_mapping(g, MAP); return g


def write(folder, name, header, rows):
    with open(os.path.join(folder, name), "w", encoding="utf-8", newline="\n") as f:
        f.write("\t".join(header) + "\n" + "".join("\t".join(str(x) for x in r) + "\n" for r in rows))


class Base(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.g = loaded(); cls.N = cls.g.nodes; cls.led = cls.g.ledgers["tree_import"]
        cls.leaf = {cls.N[n]["leaf_id"]: n for n in cls.g.nodes_of("tree_node") if cls.N[n]["is_leaf"] and cls.N[n]["leaf_id"] != "G_dup"}

    def reasons(self, item):
        return [r["reason"] for r in self.led if item in r["item"]]


class TestNewickReader(Base):
    def test_POS_tree_is_read_with_both_support_values(self):
        t = self.N["TR|T_fix"]; self.assertEqual((t["n_leaves"], t["n_internal"], t["top_node_children"]), (21, 19, 3))
        self.assertEqual(t["support_labels"], ["SH-aLRT", "UFBoot"])
        n = self.N["TN|T_fix|n33"]; self.assertEqual((n["support"], n["support_1"], n["support_2"], n["label_as_given"]), ([90.1, 99.0], 90.1, 99.0, "90.1/99"))
        self.assertEqual(self.N[self.leaf["G_001"]]["length"], 0.1); self.assertEqual(self.N[self.leaf["G_001"]]["og"], "OG0000001")

    def test_POS_node_ids_are_stable_under_re_reading(self):
        with open(os.path.join(TF, "tree.nwk"), encoding="utf-8") as f:
            text = f.read()
        a, b = G.parse_newick(text), G.parse_newick(text)
        self.assertEqual([(n.idx, n.label) for n in a], [(n.idx, n.label) for n in b])
        self.assertEqual(sorted(n for n in loaded().nodes if n.startswith("TN|")), sorted(n for n in self.N if n.startswith("TN|")))
        self.assertEqual([a[0].idx, a[1].label, a[-1].label], [0, "33/44", "Fix_out|Out_1|OG0000001"])     # top first, then the LAST child first (WL05 D2 numbering)

    def test_POS_split_ids_do_not_depend_on_the_order_of_children(self):
        g = G.build_file(SYN); G.import_tree(g, dict(tree_id="T_re", file="tree_reordered.nwk", leaf={"sep": "|", "species": 0, "id": 1, "og": 2}), TF)
        sp = lambda gr, t: sorted(gr.nodes[n]["split_id"] for n in gr.nodes_of("tree_node") if gr.nodes[n]["tree_id"] == t and gr.nodes[n]["index"] > 0)
        self.assertEqual(sp(g, "T_re"), sp(self.g, "T_fix"))
        idx = lambda gr, t: {gr.nodes[n]["label_as_given"]: gr.nodes[n]["index"] for n in gr.nodes_of("tree_node") if gr.nodes[n]["tree_id"] == t and gr.nodes[n]["label_as_given"] == "88/97"}
        self.assertNotEqual(idx(g, "T_re"), idx(self.g, "T_fix"))                              # the file order changed, so the index did

    def test_label_forms_and_NEG_broken_file(self):
        n = G.parse_newick("((A:1,'B b':2)0.98:1,C:1,(D,E)x);")
        self.assertEqual(sorted(x.label for x in n if not x.children), ["A", "B b", "C", "D", "E"])
        from gfcgraph.trees import _support
        self.assertEqual((_support("0.98"), _support("96.3/100"), _support("x"), _support("")), ([0.98], [96.3, 100.0], [], []))
        with self.assertRaises(ValueError):
            G.parse_newick("((A,B),C;")
        with self.assertRaises(ValueError):
            G.import_tree(self.g, dict(tree_id="T_fix", file="tree.nwk"), TF)                 # NEG: the same tree id twice


class TestLeafMapping(Base):
    def test_POS_every_catalogue_leaf_maps_to_one_copy_or_is_in_the_ledger(self):
        hapl = [n for n in self.g.nodes_of("tree_node") if self.N[n]["is_leaf"] and self.N[n]["hap"]]
        mapped = {n: self.g.targets(n, "leaf_is_copy") for n in hapl}
        self.assertEqual(len(hapl), 19); self.assertTrue(all(len(v) <= 1 for v in mapped.values()))
        self.assertEqual(sum(1 for v in mapped.values() if v), 15)
        listed = {r["detail"] for r in self.led} | {x for r in self.led for x in r["item"].split(";")}
        for n, v in mapped.items():
            if not v:
                self.assertTrue(n in listed or self.N[n]["label_as_given"] in listed, n)
        self.assertEqual(self.g.targets(self.leaf["G_003"], "leaf_is_copy"), ["Gar:gA3"]); self.assertEqual(self.g.targets(self.leaf["M_004"], "leaf_is_copy"), ["Mac:mA4"])

    def test_NEG_unmapped_leaves_are_listed(self):
        self.assertEqual(self.reasons("G_999"), ["unmapped: leaf id is not in the bridge table"])
        self.assertEqual(self.reasons("G_zzz"), ["unmapped: no copy for this id / interval"])

    def test_NEG_duplicated_leaf_label_is_not_mapped(self):
        self.assertEqual(self.reasons("G_dup"), ["duplicated leaf label in the tree: not mapped"] * 2)
        self.assertFalse([e for e in self.g.edges_of("leaf_is_copy") if self.N[e["src"]]["leaf_id"] == "G_dup"])

    def test_POS_leaf_in_an_excluded_interval_is_kept_and_flagged(self):
        e = self.g.edges_of("leaf_is_copy", src=self.leaf["G_008"])[0]
        self.assertEqual((e["dst"], e["eligible"], e["uncertainty"]), ("Gar:gA8", False, "copy in an excluded assembly interval"))
        self.assertEqual(self.reasons("G_008"), ["leaf maps to a copy in an excluded assembly interval: kept and flagged, not eligible"])
        self.assertNotIn("Gar:gA8", G.TreeView(self.g, "T_fix").copies); self.assertTrue(self.N["Gar:gA8"]["excluded"])

    def test_two_leaves_of_one_copy_are_kept_and_noted_and_other_species_are_not_listed(self):
        self.assertEqual(self.reasons("G_010"), ["note: 2 leaves map to the same copy (all kept)"])
        self.assertEqual(sorted(self.g.sources("Gar:gA10", "leaf_is_copy")), sorted([self.leaf["G_010"], self.leaf["G_011"]]))
        self.assertEqual(self.reasons("Out_1"), []); self.assertEqual(self.N[self.leaf["Out_1"]]["hap"], "")


class TestRooting(Base):
    def test_POS_alternative_roots_are_kept_as_attributes_and_none_is_chosen(self):
        t = self.N["TR|T_fix"]
        self.assertEqual([r["root_rule"] for r in t["alternative_roots"]], ["fewest duplications", "outgroup Fix_out"])
        self.assertEqual((t["chosen_root"], t["rooting_as_given"]), ("", "unrooted ML tree")); self.assertIn("unrooted", t["serialisation"])
        self.assertTrue(all(e["direction"] == "as serialised in the file, not a root" for e in self.g.edges_of("tree_edge")))

    def test_NEG_choosing_a_root_fails_the_gate(self):
        g = loaded(); g.nodes["TR|T_fix"]["chosen_root"] = "TN|T_fix|n18"
        self.assertIn("T04_no_root_chosen", [r["name"] for r in G.check(g) if not r["ok"]])


class TestSchemesOnTree(Base):
    def rows(self):
        return {r["group"]: r for r in self.g.ledgers["scheme_vs_tree_MLFIX__T_fix"]}

    def test_POS_copies_of_one_group_are_under_one_tree_node(self):
        r = self.rows()
        self.assertEqual((r["M.a"]["one_branch_side"], r["M.a"]["tree_node"], r["M.a"]["support"]), (True, "TN|T_fix|n32", [88.0, 97.0]))
        self.assertEqual((r["M.b"]["one_branch_side"], r["M.b"]["tree_node"]), (True, "TN|T_fix|n27"))
        e = self.g.edges_of("hog_at_tree_node", src="HG|MLFIX|M.a")[0]; T = G.TreeView(self.g, "T_fix")
        self.assertEqual(T.copies_beyond(e["away_from"], e["dst"]), {"Gar:gA1", "Gar:gA2", "Mac:mA1", "Mac:mA2"})

    def test_NEG_group_that_is_not_monophyletic_is_reported_and_not_forced(self):
        r = self.rows()["M.c"]; self.assertEqual((r["one_branch_side"], r["tree_node"], r["copies_in_tree"]), (False, "", 3))
        self.assertEqual(self.g.edges_of("hog_at_tree_node", src="HG|MLFIX|M.c"), [])
        self.assertEqual(self.reasons("MLFIX:M.c"), ["group is not one side of any branch of this tree: reported, not anchored, not changed"])
        self.assertEqual(sorted(self.g.sources("HG|MLFIX|M.c", "in_hog")), ["Gar:gA4", "Gar:gA5", "Mac:mA5"])          # membership untouched
        self.assertEqual(sorted(G.find_copies(self.g, hog=("MLFIX", "M.c"))), ["Gar:gA4", "Gar:gA5", "Mac:mA5"])

    def test_copies_outside_the_tree_and_excluded_copies_are_counted_apart(self):
        r = self.rows()
        self.assertEqual((r["M.res"]["copies"], r["M.res"]["copies_in_tree"], r["M.res"]["copies_not_in_tree"]), (2, 1, 1))
        self.assertIn("1 copies of the group are not leaves of this tree", self.g.edges_of("hog_at_tree_node", src="HG|MLFIX|M.res")[0]["uncertainty"])
        self.assertEqual(r["M.d"]["copies"], 1)                                                # gA8 is excluded: the group is tested on gA6 alone

    def test_POS_nesting_given_by_the_source_agrees_with_the_tree_NEG_or_is_reported(self):
        n = {(r["child"], r["parent"]): r["agrees"] for r in G.nesting_vs_tree(self.g, "T_fix")}
        self.assertEqual((n[("M.a", "M.ab")], n[("M.b", "M.ab")], n[("M.c", "M.x")]), (True, True, False))
        self.assertEqual(self.g.targets("HG|MLFIX|M.c", "hog_nested_in"), ["HG|MLFIX|M.x"])   # the stated nesting is kept, only reported as not agreeing

    def test_POS_nesting_between_two_imported_schemes_from_the_tree(self):
        g = loaded()
        G.add_hogs(g, "COARSE", [dict(hap=h, id=i, hog="C.1") for h, i in (("Gar", "gA1"), ("Gar", "gA2"), ("Gar", "gA3"), ("Gar", "gA7"), ("Mac", "mA1"), ("Mac", "mA2"), ("Mac", "mA3"))]
                   + [dict(hap="Gar", id="gA5", hog="C.2"), dict(hap="Mac", id="mA5", hog="C.2")])
        G.add_hogs(g, "FINE", [dict(hap="Gar", id="gA1", hog="F.1"), dict(hap="Mac", id="mA1", hog="F.1"), dict(hap="Gar", id="gA5", hog="F.2"), dict(hap="Gar", id="gA4", hog="F.2")])
        hogs0 = sorted(g.nodes_of("hog")); G.nesting_vs_tree(g, "T_fix", add_from_tree=("FINE", "COARSE"))
        self.assertEqual(g.targets("HG|FINE|F.1", "hog_nested_in"), ["HG|COARSE|C.1"])
        self.assertEqual(g.targets("HG|FINE|F.2", "hog_nested_in"), [])                        # NEG: F.2 is not one side of a branch: no nesting made
        self.assertEqual(sorted(g.nodes_of("hog")), hogs0); G.gate(g)                          # no group created


class TestDupNodeLinks(unittest.TestCase):
    def build(self, same_file=True, expect=True):
        g = loaded(); t = tempfile.mkdtemp()
        write(t, "d2.tsv", ["tree", "gene_tree_node", "category", "SH_aLRT", "Gar_genes_below", "Mac_genes_below"], [
            ("T_fix", 32, "pre_split", 88, 2, 2), ("T_fix", 27, "pre_split", 85, 2, 1), ("T_fix", "root", "pre_split", 50, 9, 5),
            ("T_fix", 999, "pre_split", 10, 1, 1), ("T_fix", 19, "Gar_lineage", 50, 9, 9), ("T_other", 5, "pre_split", 70, 1, 1)])
        G.import_dup_nodes(g, {"file": "d2.tsv", "source_lane": "FIX-D2", "basis": "reconciliation", "tree": "tree", "node": "gene_tree_node", "position": "category",
                               "position_map": {"pre_split": "before_split", "Gar_lineage": "within_Gar_lineage"}, "support": "SH_aLRT", "keep": ["Gar_genes_below", "Mac_genes_below"]}, t)
        spec = {"dup_tree": "T_fix", "tree": "T_fix", "same_file": same_file}
        if expect:
            spec["expect"] = {"Gar": "Gar_genes_below", "Mac": "Mac_genes_below"}
        return g, G.link_dup_nodes_to_tree(g, spec)

    def test_POS_duplication_nodes_reach_their_copies_through_the_tree_leaves(self):
        g, n = self.build(); self.assertEqual(n, {"linked": 2, "node_only": 1, "not_linked": 2})
        self.assertEqual(g.sources("DN|T_fix|32", "copy_under_dup_node"), ["Gar:gA1", "Gar:gA2", "Mac:mA1", "Mac:mA2"])
        self.assertEqual(g.sources("DN|T_fix|27", "copy_under_dup_node"), ["Gar:gA3", "Gar:gA7", "Mac:mA3"])
        e = g.edges_of("dup_node_at_tree_node", src="DN|T_fix|32")[0]; self.assertEqual((e["dst"], e["away_from"]), ("TN|T_fix|n32", "TN|T_fix|n26"))
        G.gate(g)

    def test_NEG_cases_are_listed_and_give_no_copy_link(self):
        g, n = self.build(); led = {r["item"]: r["reason"] for r in g.ledgers["tree_import"] if r["item"].startswith("DN|")}
        self.assertIn("no internal node with this number in the tree", led["DN|T_fix|root"]); self.assertIn("no internal node with this number", led["DN|T_fix|999"])
        self.assertEqual(led["DN|T_fix|19"], "leaf counts of the source fit no side of the node: node linked, copies not")
        self.assertEqual(g.sources("DN|T_fix|19", "copy_under_dup_node"), []); self.assertEqual(g.edges_of("dup_node_at_tree_node", src="DN|T_fix|19")[0]["away_from"], "")
        self.assertEqual(g.edges_of("dup_node_at_tree_node", src="DN|T_other|5"), [])          # a node of another tree is never looked up in this one

    def test_NEG_another_tree_is_said_and_not_linked(self):
        g, n = self.build(same_file=False); self.assertEqual(n, {"linked": 0, "node_only": 0, "not_linked": 5})
        self.assertEqual(g.edges_of("dup_node_at_tree_node"), []); self.assertEqual(g.edges_of("copy_under_dup_node"), [])
        self.assertTrue(all("another tree" in r["reason"] for r in g.ledgers["tree_import"] if r["item"].startswith("DN|")))

    def test_NEG_without_leaf_counts_the_side_is_not_guessed(self):
        g, n = self.build(expect=False); self.assertEqual((n["linked"], n["node_only"]), (0, 3)); self.assertEqual(g.edges_of("copy_under_dup_node"), [])


class TestGateAndExport(Base):
    def test_POS_gate_passes_and_import_is_deterministic(self):
        rep = G.gate(self.g); self.assertEqual(len([r for r in rep if r["name"].startswith("T0")]), 7)
        self.assertEqual(loaded().digest(), self.g.digest())

    def test_NEG_tree_of_another_catalogue_and_tampering_fail_the_gate(self):
        g = loaded(); g.nodes["Gar:gA5"]["end"] += 10
        self.assertIn("T05_tree_current", [r["name"] for r in G.check(g) if not r["ok"]])
        g = loaded(); g.add_edge("leaf_is_copy", self.leaf["G_001"], "Gar:gA2")
        self.assertIn("T02_leaf_one_copy", [r["name"] for r in G.check(g) if not r["ok"]])
        g = loaded(); g.edges[("leaf_is_copy", self.leaf["G_008"], "Gar:gA8", "")]["eligible"] = True
        self.assertIn("T03_leaf_on_excluded_copy_flagged", [r["name"] for r in G.check(g) if not r["ok"]])

    def test_tree_does_not_change_copies_views_or_counts(self):
        g0 = G.build_file(SYN); v = g0.meta["view_names"]["units"]
        self.assertEqual(G.count_copies(self.g, v), G.count_copies(g0, v)); self.assertEqual(G.copies_table(g0)[0]["copy_id"], G.copies_table(self.g)[0]["copy_id"])
        self.assertEqual(G.catalogue_digest(g0), G.catalogue_digest(self.g))

    def test_export_reload_and_cli_attach(self):
        with tempfile.TemporaryDirectory() as t, contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(cli.main(["build", "--config", SYN, "--out", t]), 0)
            self.assertEqual(cli.main(["attach", t, "--mapping", MAP]), 0)
            g2 = G.Graph.load(t); G.gate(g2)
            self.assertEqual(len(G.tree_table(g2, "T_fix")), 40); self.assertTrue(os.path.exists(os.path.join(t, "tree_T_fix.tsv")))
            self.assertTrue(os.path.exists(os.path.join(t, "ledger_tree_import.tsv")))


if __name__ == "__main__":
    unittest.main(verbosity=2)

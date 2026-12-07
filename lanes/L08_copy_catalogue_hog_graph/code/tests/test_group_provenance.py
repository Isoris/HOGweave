"""Group provenance table of the B4 assignment (gfcgraph.b4.group_provenance; requests of 2026-12-01, for the figure lane).
SYNTHETIC tree with a planted history (fixtures/synth_reconcile): one row per stored group x level, the rows must agree with
the per-copy table of process_tree, and the node, its leaf set and its two support values are recomputed here from the Newick
text alone (independent of the function). POS- = known node / support comes back. NEG- = no value is invented.

    python -B -W error -m unittest tests.test_group_provenance -v        (from the code folder)
"""
import hashlib, os, shutil, sys, tempfile, unittest
sys.dont_write_bytecode = True
CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, CODE); sys.path.insert(0, os.path.join(CODE, "validation"))
import gfcgraph as G
from gfcgraph import b4
from tests import test_reconcile as T


def clades(newick):
    """independent reading of the tree file: {frozenset(leaf labels below a node): label of that node}"""
    nodes = G.parse_newick(newick); below = {}
    for n in reversed(nodes):
        below[n.idx] = frozenset([n.label]) if not n.children else frozenset().union(*[below[c.idx] for c in n.children])
    return {below[n.idx]: (n.label, n.idx) for n in nodes}



def setUpModule():          # 0.7.6: this module tests the scheme of gfcgraph 0.7.0 - 0.7.5 (loss-aware roots), which stays selectable by name
    b4.ROOT_RULE_DEFAULT = "H19_loss_aware_2026-12-01"


def tearDownModule():
    b4.ROOT_RULE_DEFAULT = "author_2026-11-29"


class TestGroupProvenance(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.g = T.graph(); cls.r = b4.process_tree(cls.g, "T_rec", T.ST_TXT, ["NY", "NX"], outgroup=["Fix_out"], panels={"3taxa": ["Fix_sis"]})
        cls.digest = cls.g.digest(); cls.copies = [dict(c) for c in cls.r["copies"]]
        cls.rows = b4.group_provenance(cls.g, "T_rec", T.ST_TXT, cls.r, outgroup=["Fix_out"], tree_file="tree_unrooted.nwk", tree_file_md5="x", model="LG+G4", model_source="fixture")
        cls.clades = clades(T.text("tree_unrooted.nwk")); cls.leaf_of = {c["copy_id"]: c["leaf"] for c in cls.r["copies"]}

    def test_rows_agree_with_the_per_copy_table(self):
        X = self.r["primary_level"]; self.assertEqual(X, "NX")
        for L in self.r["levels_assigned"]:
            col = "group" if L == X else f"group_{L}"; per_copy = {}
            for c in self.r["copies"]:
                if c[col]:
                    per_copy.setdefault(c[col], set()).add(c["copy_id"])
            rows = {x["group"]: x for x in self.rows if x["level"] == L}
            self.assertEqual(len(rows), sum(1 for x in self.rows if x["level"] == L))                   # one row per group x level
            self.assertEqual(set(rows), set(per_copy), L)                                              # the same groups, no more, no fewer
            for gid, x in rows.items():
                self.assertEqual(set(x["copies"].split(";")), per_copy[gid]); self.assertEqual(x["n_copies"], len(per_copy[gid]))
                self.assertEqual(x["level_is_primary"], "yes" if L == X else "no")
        st = {c["group"]: c["group_stability"] for c in self.r["copies"] if c["group"]}
        self.assertTrue(all(x["group_stability"] == st[x["group"]] for x in self.rows if x["level"] == X))

    def test_columns_roots_and_source_fields(self):
        for x in self.rows:
            self.assertEqual(list(x), b4.PROVENANCE_COLUMNS); self.assertEqual(x["consistency"], "ok")
            self.assertEqual(x["n_roots_run"], self.r["levels"][x["level"]]["n_roots"]); self.assertEqual(x["n_roots_with_group"], x["n_roots_run"])
            self.assertEqual(x["stable_under_roots"], "every root of the base ensemble"); self.assertEqual(len(x["roots_with_group"].split("; ")), x["n_roots_run"])
            self.assertEqual((x["scheme"], x["substitution_model"], x["tree_file"], x["high_confidence_rule"], x["min_support_of_the_scheme"]),
                             (self.r["scheme"], "LG+G4", "tree_unrooted.nwk", "SH-aLRT >= 80 AND UFBoot >= 95", "80/95"))
            self.assertEqual(x["tree_md5_as_imported"], self.g.nodes["TR|T_rec"]["md5"]); self.assertEqual(x["catalogue_digest"], G.catalogue_digest(self.g))

    def test_POS_node_leaf_set_and_supports_equal_the_tree_file_read_independently(self):
        for x in self.rows:
            self.assertEqual(x["node_side"], "subtree below the node as serialised"); want = {self.leaf_of[c] for c in x["copies"].split(";")}
            hit = [(s, v) for s, v in self.clades.items() if hashlib.md5(";".join(sorted(s)).encode()).hexdigest() == x["node_leaf_set_md5"]]
            self.assertEqual(len(hit), 1); s, (label, idx) = hit[0]
            self.assertTrue(want <= s); self.assertEqual((x["node_n_leaves"], x["node_leaves_not_in_group"]), (len(s), len(s) - len(want)))
            self.assertEqual((x["node_label_in_tree_file"], x["node_index_in_tree_file"]), (label, idx)); self.assertEqual(x["gene_tree_node_id"], "T_rec:" + x["node_leaf_set_md5"][:12])
            a, b = (float(v) for v in label.split("/")); self.assertEqual((x["SH_aLRT"], x["UFBoot"]), (a, b))
            self.assertEqual(x["meets_high_confidence"], "yes" if a >= 80 and b >= 95 else "no")
        nx = {x["copies"]: x for x in self.rows if x["level"] == "NX"}; ny = {x["copies"]: x for x in self.rows if x["level"] == "NY"}
        # known answers of the planted tree: the group gA3 gA4 mA3 mA4 sits under the node labelled 30/40 at NX (not high confidence) and under 97/100 at NY (with its sister-species leaf)
        self.assertEqual((nx["Gar:gA3;Gar:gA4;Mac:mA3;Mac:mA4"]["node_label_in_tree_file"], nx["Gar:gA3;Gar:gA4;Mac:mA3;Mac:mA4"]["meets_high_confidence"]), ("30/40", "no"))
        self.assertEqual((ny["Gar:gA3;Gar:gA4;Mac:mA3;Mac:mA4"]["node_label_in_tree_file"], ny["Gar:gA3;Gar:gA4;Mac:mA3;Mac:mA4"]["node_leaves_not_in_group"]), ("97/100", 1))
        self.assertEqual((nx["Gar:gA5;Mac:mA5"]["node_label_in_tree_file"], nx["Gar:gA5;Mac:mA5"]["meets_high_confidence"], nx["Gar:gA5;Mac:mA5"]["cut_above_group_over_roots"]),
                         ("93/100", "yes", "duplication at e3-5 (92/100) x2"))
        self.assertTrue(all(x["node_definition"].startswith("reconciliation anchor") and x["node_is_reconciliation_anchor_in_n_roots"] == x["n_roots_run"] for x in self.rows))
        self.assertTrue(all(x["node_is_smallest_side_holding_the_copies"] == ("yes" if x["level"] == "NX" else "no") for x in self.rows))

    def test_NEG_threshold_is_applied_to_both_values_and_can_be_stated(self):
        hi = b4.group_provenance(self.g, "T_rec", T.ST_TXT, self.r, outgroup=["Fix_out"], high=(96, 100))
        got = {(x["level"], x["copies"]): x["meets_high_confidence"] for x in hi}
        self.assertEqual(got[("NY", "Gar:gA1;Gar:gA2;Mac:mA1")], "yes"); self.assertEqual(got[("NX", "Gar:gA1;Gar:gA2;Mac:mA1")], "no")       # 99/100 passes, 95/100 fails on the first value
        self.assertTrue(all(x["high_confidence_rule"] == "SH-aLRT >= 96 AND UFBoot >= 100" for x in hi))

    def test_NEG_nothing_is_stored_and_the_per_copy_table_is_unchanged(self):
        self.assertEqual(self.g.digest(), self.digest); self.assertEqual(self.copies, self.r["copies"])
        self.assertEqual(b4.group_provenance(self.g, "T_rec", T.ST_TXT, dict(scheme="")), [])                    # a tree without a stored scheme gives no row

    def test_NEG_group_of_one_leaf_and_group_of_the_whole_tree_get_no_support_value(self):
        nw = "((Fix_gar|G_001|OG0000001:0.1,Fix_mac|M_001|OG0000001:0.1)99/100:0.1,(Fix_gar|G_003|OG0000001:0.1,Fix_sis|S_a1|OG0000001:0.2)98/100:0.1,(Fix_sis|S_b|OG0000001:0.1,Fix_out|O_b|OG0000001:0.3)97/100:0.1);"
        g = T.graph(); tmp = tempfile.mkdtemp()
        try:
            with open(os.path.join(tmp, "s.nwk"), "w", encoding="utf-8") as f:
                f.write(nw)
            shutil.copy(os.path.join(T.RF, "bridge.tsv"), tmp)
            G.import_tree(g, dict(tree_id="T_s", file="s.nwk", source_lane="FIX", support_labels=["SH-aLRT", "UFBoot"], leaf=T.LEAF, hap_of_species={"Fix_gar": "Gar", "Fix_mac": "Mac"},
                                  bridge={"file": "bridge.tsv", "from": "leaf_id", "to": "gene"}), tmp)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
        r = b4.process_tree(g, "T_s", T.ST_TXT, ["NY", "NX"]); rows = b4.group_provenance(g, "T_s", T.ST_TXT, r)
        self.assertTrue(rows); self.assertTrue(all(x["consistency"] == "ok" for x in rows))
        one = [x for x in rows if x["level"] == "NX" and x["n_copies"] == 1 and x["node_n_leaves"] == 1]
        self.assertTrue(one); self.assertTrue(all((x["SH_aLRT"], x["UFBoot"], x["meets_high_confidence"]) == ("", "", "not_applicable_terminal_branch") for x in one))
        for x in rows:                                                                                  # never 'yes' without two values that pass
            if x["meets_high_confidence"] == "yes":
                self.assertTrue(x["SH_aLRT"] >= 80 and x["UFBoot"] >= 95)
            if x["node_side"] == "whole tree":
                self.assertEqual((x["SH_aLRT"], x["UFBoot"], x["meets_high_confidence"], x["node_index_in_tree_file"]), ("", "", "not_applicable_whole_tree", ""))
        per = {}
        for c in r["copies"]:
            if c["group"]:
                per.setdefault(c["group"], set()).add(c["copy_id"])
        self.assertEqual({x["group"]: set(x["copies"].split(";")) for x in rows if x["level"] == r["primary_level"]}, per)

    def test_model_is_read_only_from_the_report_of_the_same_tree_file(self):
        import b4_rebuilt_trees as C
        tmp = tempfile.mkdtemp()
        try:
            d = os.path.join(tmp, "b4_trees"); s2 = os.path.join(tmp, "stage2", "X_S01_17taxa_T1"); os.makedirs(d); os.makedirs(s2); tree = os.path.join(d, "X_S01_17taxa_T1.treefile")
            for p, txt in ((tree, "(a,b,c);\n"), (os.path.join(s2, "X_S01_17taxa_T1.treefile"), "(a,b,c);\n")):
                with open(p, "w", encoding="utf-8", newline="\n") as f:
                    f.write(txt)
            self.assertEqual(C.find_model(tree)[0], "")                                                  # NEG-: no report -> no model, and the text says what was looked for
            self.assertIn("not found", C.find_model(tree)[1])
            with open(os.path.join(s2, "X_S01_17taxa_T1.iqtree"), "w", encoding="utf-8", newline="\n") as f:
                f.write("IQ-TREE 2.4.0\n\nBest-fit model according to BIC: JTT+F+G4\n\nModel of substitution: JTT+F+G4\n")
            m, src = C.find_model(tree); self.assertEqual(m, "JTT+F+G4"); self.assertIn("ModelFinder best-fit model by BIC", src)          # POS-: report of the same tree (same md5)
            with open(os.path.join(s2, "X_S01_17taxa_T1.treefile"), "w", encoding="utf-8", newline="\n") as f:
                f.write("(a,c,b);\n")
            m, src = C.find_model(tree); self.assertEqual(m, ""); self.assertIn("another md5", src)       # NEG-: the report belongs to another tree -> not used
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    unittest.main()

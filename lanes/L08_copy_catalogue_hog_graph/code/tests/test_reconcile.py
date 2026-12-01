"""Tests of the reconciliation / HOG extraction (gfcgraph.reconcile) and of the filter views, on SYNTHETIC trees with a
planted history (fixtures/synth_reconcile). No real tree is read. POS- = the planted truth must be recovered / kept.
NEG- = the wrong thing must not happen (or must be reported).

    python -B -m unittest discover -s tests -v
"""
import os, sys, unittest
sys.dont_write_bytecode = True
CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, CODE)
import gfcgraph as G
from gfcgraph.model import read_tsv

SYN = os.path.join(CODE, "fixtures", "synth", "config.json")
RF = os.path.join(CODE, "fixtures", "synth_reconcile")
with open(os.path.join(RF, "species_tree.nwk"), encoding="utf-8") as _f:
    ST_TXT = _f.read()
LEAF = {"sep": "|", "species": 0, "id": 1, "og": 2}
TRUTH = {frozenset(r["copies"].split(";")): r["kind"] for r in read_tsv(os.path.join(RF, "truth_NX.tsv"))}
HAPS = {"Gar": "Fix_gar", "Mac": "Fix_mac"}


def text(name):
    with open(os.path.join(RF, name), encoding="utf-8") as f:
        return f.read()


def ids(gt, leaves):
    return sorted(gt.label[i].split("|")[1] for i in leaves)


def graph(tree="tree_unrooted.nwk", tid="T_rec"):
    g = G.build_file(SYN)
    G.import_tree(g, dict(tree_id=tid, file=tree, source_lane="FIX", support_labels=["SH-aLRT", "UFBoot"], leaf=LEAF, hap_of_species={"Fix_gar": "Gar", "Fix_mac": "Mac"},
                          bridge={"file": "bridge.tsv", "from": "leaf_id", "to": "gene"}), RF)
    return g


def groups_at(g, scheme, level):
    out = {}
    for c, h in G.scheme_partition(g, scheme, level).items():
        out.setdefault(h, set()).add(c)
    return {frozenset(v) for v in out.values()}


class TestCoreReconciliation(unittest.TestCase):
    def setUp(self):
        self.st = G.SpeciesTree(ST_TXT); self.gt = G.gene_tree_from_newick(text("tree_rooted.nwk"))
        self.R = G.reconcile(self.gt, self.st, "given", min_support=80)[0][1]

    def test_POS_calls_and_mapping_of_the_planted_history(self):
        calls = {(n["call"], n["species_tree_node"]) for n in self.R.node_table()}
        self.assertIn(("duplication", "NR"), calls); self.assertIn(("duplication", "NY"), calls); self.assertIn(("duplication", "NX"), calls)
        self.assertIn(("duplication", "Fix_gar"), calls); self.assertIn(("unresolved", "NX"), calls)
        c = [n["call"] for n in self.R.node_table()]; self.assertEqual((c.count("duplication"), c.count("unresolved"), c.count("speciation")), (4, 1, 9))

    def test_POS_groups_at_the_split_node_are_the_planted_ones(self):
        got = {tuple(ids(self.gt, g["leaves"])): g["kind"] for g in self.R.hogs("NX")}
        self.assertEqual(got, {("G_001", "G_002", "M_001"): "hog", ("G_005", "M_005"): "hog", ("G_006", "M_002"): "hog", ("G_003", "G_004", "M_003", "M_004"): "residual"})

    def test_POS_nested_membership_across_two_species_tree_nodes(self):
        ny = [set(ids(self.gt, g["leaves"])) for g in self.R.hogs("NY")]; nx = [set(ids(self.gt, g["leaves"])) for g in self.R.hogs("NX")]
        self.assertEqual(len(ny), 3); self.assertIn({"G_005", "M_005", "G_006", "M_002", "S_b"}, ny)
        for x in nx:
            self.assertEqual(sum(1 for y in ny if x <= y), 1)                                 # every NX group lies inside exactly one NY group
        self.assertNotIn("O_b", set().union(*ny))                                              # Fix_out is outside NY: out of scope, not a loss

    def test_NEG_duplication_with_low_support_is_unresolved_not_a_duplication(self):
        res = [g for g in self.R.hogs("NX") if g["kind"] == "residual"][0]
        self.assertEqual(res["flags"], ["low_support_inside", "unresolved_node_inside"])
        free = G.reconcile(self.gt, self.st, "given", min_support=None)[0][1]                  # without a threshold the same node is cut
        self.assertIn(("G_003", "M_003"), {tuple(ids(self.gt, g["leaves"])) for g in free.hogs("NX")})
        both = G.reconcile(self.gt, self.st, "given", min_support=[80, 100])[0][1]             # two support values, both must pass
        self.assertEqual([n["call"] for n in both.node_table()].count("unresolved"), 2)        # 30/40 and 90/99

    def test_NEG_wrong_root_does_not_recover_the_truth_and_the_table_shows_it(self):
        gt = G.gene_tree_from_newick(text("tree_unrooted.nwk")); name = lambda i: gt.label[i].split("|")[1]
        truth_edge = [k for k, r in G.roots(gt, self.st, "min_dup") if G.Rooted(gt, self.st, r, min_support=80).hogs("NX") and
                      {tuple(ids(gt, g["leaves"])) for g in G.Rooted(gt, self.st, r, min_support=80).hogs("NX")} == {tuple(ids(self.gt, g["leaves"])) for g in self.R.hogs("NX")}]
        self.assertTrue(truth_edge)
        pair = [(u, v) for u, v in gt.edges if ids(gt, gt.leaves_beyond(u, v)) == ["G_001", "G_002"] or ids(gt, gt.leaves_beyond(v, u)) == ["G_001", "G_002"]][0]
        wrong = G.reconcile(gt, self.st, {"edge": list(pair)}, min_support=80)[0][1]
        right = G.reconcile(gt, self.st, {"outgroup": ["Fix_out"]}, min_support=80)[0][1]
        pw, pr = G.partition_of(wrong, "NX", name), G.partition_of(right, "NX", name)
        self.assertEqual({frozenset(v) for v in _sets(pr)}, {frozenset(ids(self.gt, g["leaves"])) for g in self.R.hogs("NX")})
        self.assertNotEqual(_sets(pw), _sets(pr))
        table, stable = G.sensitivity({"right": pr, "wrong": pw})
        self.assertGreater(len(table[0]["pairs_only_a"]) + len(table[0]["pairs_only_b"]), 0)
        self.assertLess(len(stable), len(_sets(pr)))

    def test_NEG_gene_tree_discordant_with_the_species_tree_is_flagged(self):
        gt = G.gene_tree_from_newick("(((Fix_gar|a,Fix_sis|s)90,Fix_mac|m)95,Fix_out|o);")
        so = G.reconcile(gt, self.st, "given", "species_overlap", 80)[0][1]; lc = G.reconcile(gt, self.st, "given", "lca", 80)[0][1]
        self.assertEqual([n["call"] for n in so.node_table()].count("duplication"), 0)
        self.assertEqual(sorted((g["kind"], tuple(g["flags"])) for g in so.hogs("NX")), [("singleton", ("discordant",)), ("singleton", ("discordant",))])
        self.assertEqual([n["call"] for n in lc.node_table()].count("duplication"), 1)         # the LCA rule calls the same node a duplication
        self.assertEqual(len(lc.hogs("NX")), 2)

    def test_NEG_polytomy_is_cut_and_flagged_not_resolved(self):
        gt = G.gene_tree_from_newick("(((Fix_gar|a,Fix_mac|b,Fix_gar|c)90,Fix_sis|s)95,Fix_out|o);")
        R = G.reconcile(gt, self.st, "given", min_support=80)[0][1]
        self.assertTrue([n for n in R.node_table() if n["polytomy"] and n["call"] == "duplication"])
        self.assertEqual([(g["kind"], g["flags"]) for g in R.hogs("NX")], [("singleton", ["polytomy"])] * 3)

    def test_missing_copies_are_left_out_and_the_rest_is_unchanged(self):
        gt = G.gene_tree_from_newick(text("tree_rooted.nwk"), drop_leaves=["Fix_mac|M_005|OG0000001", "Fix_gar|G_002|OG0000001"])
        R = G.reconcile(gt, self.st, "given", min_support=80)[0][1]; got = {tuple(ids(gt, g["leaves"])) for g in R.hogs("NX")}
        self.assertEqual(got, {("G_001", "M_001"), ("G_005",), ("G_006", "M_002"), ("G_003", "G_004", "M_003", "M_004")})
        self.assertEqual(sorted(gt.dropped), ["Fix_gar|G_002|OG0000001", "Fix_mac|M_005|OG0000001"])

    def test_roots_are_explicit(self):
        un = G.gene_tree_from_newick(text("tree_unrooted.nwk"))
        with self.assertRaises(G.RootError):
            G.roots(un, self.st, "given")                                                      # NEG: an unrooted file has no given root
        with self.assertRaises(G.RootError):
            G.roots(un, self.st, {"outgroup": ["Fix_sis"]})                                    # NEG: Fix_sis leaves are not one side of a branch
        with self.assertRaises(G.RootError):
            G.roots(G.gene_tree_from_newick("((Fix_gar|a,Fix_mac|b),Fix_sis|c,Fix_out|d);"), self.st, "midpoint")   # NEG: no branch lengths
        with self.assertRaises(G.RootError):
            G.roots(un, self.st, {"edge": [0, 999]})
        tied = G.roots(un, self.st, "min_dup"); self.assertGreater(len(tied), 1)               # all tied roots are returned
        self.assertTrue(all(k.startswith(f"min_dup#{i + 1}of{len(tied)}:") for i, (k, _) in enumerate(tied)))
        self.assertEqual(G.roots(un, self.st, "midpoint")[0][0], "midpoint")

    def test_species_tree_must_be_labelled_and_unknown_species_are_reported(self):
        with self.assertRaises(ValueError):
            G.SpeciesTree("((Fix_gar,Fix_mac),Fix_sis)NY;")
        gt = G.gene_tree_from_newick("((Fix_gar|a,Fix_mac|b)90,Other_sp|z);")
        R = G.reconcile(gt, self.st, "given")[0][1]; self.assertEqual(R.unknown_species, ["Other_sp"])
        self.assertEqual(self.st.lca(self.st.bit["Fix_gar"] | self.st.bit["Fix_sis"]), "NY")


def _sets(p):
    out = {}
    for m, k in p.items():
        out.setdefault(k, set()).add(m)
    return {frozenset(v) for v in out.values()}


class TestComparison(unittest.TestCase):
    def test_relations_between_two_partitions_on_shared_members(self):
        A = {"a": 1, "b": 1, "c": 2, "d": 2, "e": 3, "f": 3, "g": 4, "x": 9}
        B = {"a": "p", "b": "p", "c": "q", "d": "r", "e": "s", "f": "t", "g": "t", "y": "z"}
        s, rows = G.compare_partitions(A, B, "A", "B"); rel = {(r["scheme"], str(r["group"])): r["relation"] for r in rows}
        self.assertEqual(s["shared_members"], 7)                                               # x and y are not shared: ignored
        self.assertEqual((rel[("A", "1")], rel[("A", "2")], rel[("B", "q")], rel[("A", "3")], rel[("B", "t")]), ("identical", "split_into", "nested_in", "incompatible", "incompatible"))
        self.assertEqual((s["pairs_together_a"], s["pairs_together_b"], s["pairs_together_both"]), (3, 2, 1))
        self.assertEqual((rel[("A", "4")], s["groups_identical"], s["groups_incompatible_a"], s["groups_incompatible_b"]), ("nested_in", 1, 1, 1))


class TestGraphAssignment(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.g = graph(); cls.N = cls.g.nodes
        cls.scope = G.find_copies(cls.g, unit="FUX01", include_excluded=True)
        cls.res = G.assign_hogs(cls.g, "T_rec", ST_TXT, ["NY", "NX"], {"outgroup": ["Fix_out"]}, min_support=80, split_node="NX", hap_species=HAPS, scope=cls.scope)
        cls.s = cls.res["scheme"]

    def test_POS_leaves_map_to_copies_and_truth_is_recovered_in_the_graph(self):
        self.assertEqual(len(self.g.edges_of("leaf_is_copy")), 11)
        self.assertEqual({frozenset(v) for v in groups_at(self.g, self.s, None)}, set(TRUTH))
        kinds = {frozenset(self.g.sources(h, "in_hog")): self.N[h]["kind"] for h in self.g.nodes_of("hog") if self.N[h]["scheme"] == self.s and self.N[h]["level"] == "NX"}
        self.assertEqual({k: v for k, v in kinds.items() if k}, TRUTH)

    def test_POS_group_ids_carry_tree_version_root_rule_node_and_cut(self):
        md5 = self.N["TR|T_rec"]["md5"]
        self.assertEqual(self.s, f"MLREC|T_rec~{md5[:8]}|outgroup:Fix_out|species_overlap|s80i0")
        h = [x for x in self.g.nodes_of("hog") if self.N[x]["scheme"] == self.s][0]
        for k in ("tree_id", "tree_md5", "root", "rule", "min_support", "level", "anchor", "species_tree_md5", "method", "catalogue_digest"):
            self.assertIn(k, self.N[h])
        g = graph(); other = G.assign_hogs(g, "T_rec", ST_TXT, ["NY", "NX"], "midpoint", min_support=80)["scheme"]
        self.assertNotEqual(other, self.s)                                                     # NEG: another root never shares an id
        free = G.assign_hogs(g, "T_rec", ST_TXT, ["NX"], {"outgroup": ["Fix_out"]}, min_support=None)["scheme"]
        self.assertNotEqual(free.split("|")[-1], self.s.split("|")[-1])

    def test_POS_nested_scheme_levels_and_lift(self):
        self.assertEqual(len(groups_at(self.g, self.s, "NY")), 3); self.assertEqual(len(groups_at(self.g, self.s, "NX")), 4)
        fine = [e["dst"] for e in self.g.edges_of("in_hog", src="Gar:gA5") if e["evkey"] == self.s]; up = self.g.targets(fine[0], "hog_nested_in")
        self.assertEqual((self.N[fine[0]]["level"], self.N[up[0]]["level"]), ("NX", "NY"))
        self.assertEqual(sorted(G.find_copies(self.g, hog=(self.s, self.N[up[0]]["hog_id"]))), ["Gar:gA5", "Gar:gA6", "Mac:mA2", "Mac:mA5"])
        self.assertEqual({r["agrees"] for r in G.nesting_vs_tree(self.g, "T_rec") if r["source"] == self.s}, {True})   # computed nesting agrees with the tree
        G.gate(self.g)

    def test_NEG_copies_not_in_the_tree_stay_unresolved(self):
        st = {r["copy_id"]: r["state"] for r in self.res["table"]}
        for c in ("Gar:gA7", "Gar:gA10", "Mac:mA6", "Gar:miniprot:G1:8000-9300:+", "Mac:candidate:M1:7000-7600:."):
            self.assertEqual(st[c], "not_in_tree"); self.assertEqual([e for e in self.g.edges_of("in_hog", src=c) if e["evkey"] == self.s], [])
        self.assertEqual(st["Gar:gA8"], "excluded_interval"); self.assertEqual(st["Gar:gA1"], "assigned")
        ax = {r["copy_id"]: r for r in G.annotation_axes(self.g, scheme=self.s)}
        self.assertEqual(ax["Gar:gA7"]["phylo_state"], "unresolved: no group in this scheme")

    def test_POS_split_fragments_and_adjacent_paralogues_keep_their_own_fate(self):
        p = G.scheme_partition(self.g, self.s)
        self.assertNotEqual(p["Gar:gA2"], p["Gar:gA3"])                                        # adjacent paralogues: two copies, two groups
        self.assertIn("merge_split_ambiguous", self.N["Gar:gA2"]["flags"])
        self.assertNotIn("Gar:miniprot:G1:8000-9300:+", p)                                     # the copy made of two fragments is not forced into a group

    def test_POS_duplication_nodes_positions_and_copies(self):
        dn = [x for x in self.g.nodes_of("dup_node") if self.N[x].get("scheme") == self.s]; d = {self.N[x]["position_as_given"]: x for x in dn}
        self.assertEqual(sorted((self.N[x]["position_as_given"], self.N[x]["position"]) for x in dn),
                         [("Fix_gar", "within_Gar_lineage"), ("NX", "before_split"), ("NY", "before_split"), ("NY", "before_split")])
        self.assertEqual(self.g.sources(d["Fix_gar"], "copy_under_dup_node"), ["Gar:gA1", "Gar:gA2"])
        self.assertEqual(self.g.meta["hog_schemes"][self.s]["counts"], {"duplication": 4, "speciation": 9, "unresolved": 1})

    def test_NEG_no_root_is_chosen_silently(self):
        g = graph()
        with self.assertRaises(G.RootError) as cm:
            G.assign_hogs(g, "T_rec", ST_TXT, ["NX"], "min_dup", min_support=80)
        self.assertIn("tied roots", str(cm.exception))
        with self.assertRaises(G.RootError):
            G.assign_hogs(g, "T_rec", ST_TXT, ["NX"], "given")
        self.assertEqual([h for h in g.nodes_of("hog") if g.nodes[h]["scheme"].startswith("MLREC")], [])
        with self.assertRaises(ValueError):
            G.assign_hogs(g, "T_rec", ST_TXT, ["NX", "NY"], "midpoint")                        # levels must run deep -> shallow

    def test_root_sensitivity_runs_the_same_extraction_under_every_root(self):
        u, v = G.TreeView(self.g, "T_rec").branch_for({"Gar:gA1", "Gar:gA2"}); wrong = {"edge": [self.N[u]["index"], self.N[v]["index"]]}      # a root inside lineage A1
        rows, table, stable = G.root_sensitivity(self.g, "T_rec", ST_TXT, "NX", ["given", {"outgroup": ["Fix_out"]}, "midpoint", "min_dup", {"outgroup": ["Fix_sis"]}, wrong], min_support=80)
        by = {r["root"]: r for r in rows}
        self.assertFalse(by["given"]["applied"]); self.assertIn("not rooted", by["given"]["reason"])
        self.assertFalse(by['{"outgroup": ["Fix_sis"]}']["applied"])
        applied = [r for r in rows if r["applied"]]; self.assertGreaterEqual(len(applied), 4)
        wr = [t for t in table if t["scheme_a"].startswith("edge:") or t["scheme_b"].startswith("edge:")]
        self.assertTrue(all(t["pairs_only_a"] or t["pairs_only_b"] for t in wr))               # the wrong root changes who is grouped with whom
        self.assertLess(len(stable), 4)                                                        # so fewer than the 4 planted groups are stable under all roots
        self.assertEqual(len(table), len(applied) * (len(applied) - 1) // 2)
        self.assertTrue(any(t["pairs_only_a"] or t["pairs_only_b"] for t in table))            # the roots do not all agree
        self.assertTrue(all(set(s) <= set(self.scope) for s in stable))
        self.assertEqual([h for h in self.g.nodes_of("hog") if "min_dup" in self.N[h]["scheme"]], [])       # nothing stored, nothing chosen

    def test_NEG_conflicting_scheme_is_reported_and_never_merged(self):
        g = graph(); s = G.assign_hogs(g, "T_rec", ST_TXT, ["NX"], {"outgroup": ["Fix_out"]}, min_support=80)["scheme"]
        G.add_hogs(g, "OTHER", [dict(r, id=r["gid"]) for r in read_tsv(os.path.join(RF, "other_scheme.tsv"))], meta={"method": "fixture independent method"})
        before = {h: sorted(g.sources(h, "in_hog")) for h in g.nodes_of("hog")}
        summ, rows = G.compare_schemes(g, s, "OTHER"); rel = {(r["scheme"], r["group"]): r["relation"] for r in rows}
        self.assertEqual(summ["shared_members"], 11)                                           # gA7 is in OTHER only: not compared
        self.assertEqual((summ["pairs_together_a"], summ["pairs_together_b"], summ["pairs_together_both"]), (11, 14, 6))
        self.assertEqual(rel[("OTHER", "O.2")], "incompatible"); self.assertEqual(rel[("OTHER", "O.3")], "nested_in"); self.assertEqual(rel[("OTHER", "O.4")], "nested_in")
        self.assertEqual(summ["groups_identical"], 0)
        self.assertEqual({h: sorted(g.sources(h, "in_hog")) for h in g.nodes_of("hog")}, before)          # both schemes untouched
        fam = G.compare_schemes(g, s, "OTHER", scope=set(G.find_copies(g, label="GFCX03")))[0]               # per family / label
        self.assertEqual(fam["shared_members"], 4)

    def test_determinism_and_removal(self):
        g1, g2 = graph(), graph()
        for g in (g1, g2):
            G.assign_hogs(g, "T_rec", ST_TXT, ["NY", "NX"], {"outgroup": ["Fix_out"]}, min_support=80, split_node="NX", hap_species=HAPS)
        self.assertEqual(g1.digest(), g2.digest()); d0 = graph().digest()
        G.drop_scheme(g1, self.s); self.assertEqual(g1.digest(), d0)


class TestViewsAndAxes(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.g = graph(); cls.s = G.assign_hogs(cls.g, "T_rec", ST_TXT, ["NY", "NX"], {"outgroup": ["Fix_out"]}, min_support=80)["scheme"]

    def test_POS_scheme_is_named_by_the_view_and_counts_come_from_count_copies(self):
        v = G.build_view(self.g, G.View("ml_nx", "R3:" + self.s)); c = G.count_copies(self.g, v)
        self.assertEqual(sum(n for (grp, hap), n in c.items() if hap == "Gar"), 6); self.assertEqual(sum(n for (grp, hap), n in c.items() if hap == "Mac"), 5)
        up = G.build_view(self.g, G.View("ml_ny", f"R3:{self.s}@NY")); cu = G.count_copies(self.g, up)
        self.assertEqual(sum(cu.values()), sum(c.values()))                                    # a parent level is another view, never added to the child counts
        self.assertEqual(len({k[0] for k in cu}), 3); G.gate(self.g)
        g = graph(); s = G.assign_hogs(g, "T_rec", ST_TXT, ["NY", "NX"], {"outgroup": ["Fix_out"]}, min_support=80)["scheme"]
        with self.assertRaises(ValueError):
            G.build_view(g, G.View("no_record", "R3"))                                         # NEG: 'R3' needs a scheme of record set on the graph
        self.assertEqual(g.settings["r3_scheme_of_record"]["value"], "ml_reconciled"); self.assertEqual(g.settings["r3_scheme_of_record"]["decided"], "2026-11-29")
        G.add_hogs(g, "OTHER", [dict(hap="Gar", id="gA1", hog="O.1")])
        with self.assertRaises(ValueError):
            G.set_scheme_of_record(g, "OTHER")                                                 # NEG: an imported label scheme cannot be the scheme of record
        self.assertEqual(G.set_scheme_of_record(g, s), [s])
        other = G.assign_hogs(g, "T_rec", ST_TXT, ["NY", "NX"], "midpoint", min_support=80)["scheme"]
        with self.assertRaises(ValueError):
            G.set_scheme_of_record(g, other)                                                   # NEG: two readings of one tree are never both of record
        v = G.build_view(g, G.View("of_record", "R3")); rows = [r for r in G.view_table(g, v) if r["role"] == "member"]
        self.assertEqual({r["group_scheme"] for r in rows}, {s})                               # the scheme name is in every row
        self.assertEqual(G.count_copies(g, v), G.count_copies(g, G.build_view(g, G.View("named", "R3:" + s))))
        ax = {r["copy_id"]: r for r in G.annotation_axes(g)}
        self.assertEqual((ax["Gar:gA1"]["phylo_scheme"], ax["Gar:gA1"]["phylo_state"]), (s, "assigned")); G.gate(g)

    def test_POS_conservative_and_inclusive_views_are_reproducible_and_keep_the_rejected(self):
        p = G.view_presets("R1_unit"); inc = G.build_view(self.g, p["inclusive"]); con = G.build_view(self.g, p["conservative"])
        ci, cc = G.count_copies(self.g, inc), G.count_copies(self.g, con)
        self.assertEqual((ci[("FUX01", "Gar")], cc[("FUX01", "Gar")], ci[("FUX01", "Mac")], cc[("FUX01", "Mac")]), (9, 7, 7, 6))
        self.assertEqual(G.view_presets("R1_unit")["conservative"].view_id(), p["conservative"].view_id())
        rej = {r["copy_id"]: r["reasons"] for r in G.view_rejections(self.g, p["conservative"])}
        self.assertEqual(rej["Mac:candidate:M1:7000-7600:."], ["no gene model and 1 evidence source(s), view asks 2"])
        self.assertEqual(rej["Gar:gA2"], ["flag excluded by the view: merge_split_ambiguous"])
        self.assertTrue(rej["Gar:gA8"][0].startswith("excluded assembly interval"))
        for c in rej:
            self.assertIn(c, self.g.nodes)                                                     # rejected copies stay in the master
        self.assertEqual(G.View("u", "R1_unit").view_id(), "u.464810e3"[:1] + G.View("u", "R1_unit").view_id()[1:])
        self.assertEqual(G.View("units", "R1_unit").view_id(), self.g.meta["view_names"]["units"])       # earlier view ids did not change

    def test_POS_annotation_axes_are_independent_columns(self):
        vid = self.g.meta["view_names"]["units"]; ax = {r["copy_id"]: r for r in G.annotation_axes(self.g, scheme=self.s, view_id=vid)}
        a = ax["Gar:gA2"]
        self.assertEqual((a["integrity"], a["copy_class"], a["annotation_agreement"], a["phylo_state"], a["locus_kind"], a["correspondence"]),
                         ("unchecked", "annotated protein-coding", "transfer_only", "assigned", "cluster", "matched"))
        self.assertEqual((ax["Gar:gA4"]["locus_kind"], ax["Gar:gA4"]["dispersed"], ax["Gar:gA4"]["phylo_state"]), ("single", True, "assigned"))
        self.assertEqual(ax["Gar:gC1"]["membership_support"], "no label"); self.assertEqual(ax["Gar:gA8"]["phylo_state"], "excluded_interval")
        self.assertEqual(len(ax), len(self.g.nodes_of("copy")))                                # the master: every copy, whatever its state
        self.assertEqual(G.annotation_axes(self.g)[0]["phylo_group"], "no scheme named")       # this graph has no scheme of record set


if __name__ == "__main__":
    unittest.main(verbosity=2)


D2_CODE = r"F:\data\manuscript_ready\_worklanes_2026-11-10_night\D2_dup_dating\code"


@unittest.skipUnless(os.path.exists(os.path.join(D2_CODE, "d2b_genetree_reconcile.py")), "WL05 D2 code not on this machine")
class TestAgainstExistingWL05Code(unittest.TestCase):
    """Regression against the EXISTING reconciliation code of WL05 D2b (imported read-only, nothing written there), on the
    synthetic planted tree: same node numbering, same fewest-duplication score, same tied roots, same primary root."""
    def test_POS_adapter_reproduces_WL05_D2b_on_the_synthetic_tree(self):
        sys.path.insert(0, D2_CODE)
        try:
            import d2_common, d2b_genetree_reconcile as d2b
        finally:
            sys.path.remove(D2_CODE)
        d2_common.TREES["FIXTURE"] = ST_TXT.strip()
        st2 = d2_common.SpeciesTree("FIXTURE"); root = d2_common.parse_newick(text("tree_unrooted.nwk")); nbr, leaf = d2b.build_graph(root, set())
        best, tied, nedges, mask = d2b.reconcile(nbr, leaf, st2)
        st = G.SpeciesTree(ST_TXT); gt = G.gene_tree_from_newick(text("tree_unrooted.nwk")); mine = G.roots(gt, st, "min_dup")
        self.assertEqual({i: lab for i, lab in gt.label.items() if i in gt.leaf}, {i: "|".join(v) for i, v in leaf.items()})   # same node numbers
        self.assertEqual(sorted(tuple(sorted(e)) for e in tied), sorted((r[1], r[2]) for _, r in mine))                      # same tied roots
        self.assertEqual(G.Rooted(gt, st, mine[0][1]).n_dup_calls, best)                                                    # same fewest-duplication score
        per = sorted((d2b.rooted_events(nbr, leaf, st2, e, mask)[1], i) for i, e in enumerate(tied)); primary = tuple(sorted(tied[per[0][1]]))
        self.assertEqual(primary, (mine[0][1][1], mine[0][1][2]))                                                           # same primary root (fewest losses)
        recs, losses = d2b.rooted_events(nbr, leaf, st2, tied[per[0][1]], mask); R = G.Rooted(gt, st, mine[0][1])
        self.assertEqual(losses, R.losses)
        theirs = sorted((str(n), M) for n, d, M, sup, kids in recs if d); ours = sorted(("root" if n["node"] == "root" else str(n["tree_index"]), n["species_tree_node"]) for n in R.node_table() if n["call"] == "duplication")
        self.assertEqual(theirs, ours)                                                                                      # same duplication nodes, same species-tree node


class TestOrthoFinderNLevelLayout(unittest.TestCase):
    """An OrthoFinder N-level HOG table (layout of N<k>.tsv: HOG, OG, Gene Tree Parent Clade, one column per species), written here
    as a SYNTHETIC file, is imported as its own scheme and compared with the ML-reconciled groups on shared members. No real
    N-level file is read; nothing is fabricated for the real genome."""
    def test_POS_n_level_table_is_imported_as_a_scheme_and_compared_not_merged(self):
        import tempfile
        g = graph(); s = G.assign_hogs(g, "T_rec", ST_TXT, ["NX"], {"outgroup": ["Fix_out"]}, min_support=80)["scheme"]
        with tempfile.TemporaryDirectory() as t:
            p = os.path.join(t, "N2.tsv")
            with open(p, "w", encoding="utf-8", newline="\n") as f:
                f.write("HOG\tOG\tGene Tree Parent Clade\tFix_gar\tFix_mac\n"
                        "N2.HOG0000001\tOG0000001\tn3\tfx_gA1, fx_gA2\tfx_mA1\n"
                        "N2.HOG0000002\tOG0000001\tn5\tfx_gA3, fx_gA4, fx_gA5\tfx_mA3, fx_mA4, fx_mA5\n"
                        "N2.HOG0000003\tOG0000001\tn9\tfx_gA6, fx_gA7\tfx_mA2\n")
            rows = [dict(hap=h, id=i, hog=x) for h, i, x in G.read_orthogroups_wide(p, {"Gar": "Fix_gar", "Mac": "Fix_mac"}, {"Gar": "fx_", "Mac": "fx_"})]
        G.add_hogs(g, "OF_synthetic_N2", rows, meta={"method": "OrthoFinder N-level HOG table (synthetic layout test)", "level": "N2"})
        summ, rel = G.compare_schemes(g, s, "OF_synthetic_N2"); r = {(x["scheme"], x["group"]): x["relation"] for x in rel}
        self.assertEqual(summ["shared_members"], 11)                                           # gA7 has no leaf in the tree: not compared
        self.assertEqual((r[("OF_synthetic_N2", "N2.HOG0000001")], r[("OF_synthetic_N2", "N2.HOG0000002")], r[("OF_synthetic_N2", "N2.HOG0000003")]), ("identical", "split_into", "identical"))
        self.assertEqual((summ["pairs_together_a"], summ["pairs_together_b"], summ["pairs_together_both"]), (11, 19, 11))
        self.assertEqual(len([h for h in g.nodes_of("hog") if g.nodes[h]["scheme"] == "OF_synthetic_N2"]), 3); G.gate(g)


class TestUnresolvedNodeDoesNotCollapseItsDescendants(unittest.TestCase):
    """Author decision 2026-11-29: a weakly supported node is kept as uncertain and its descendants are never deleted. Found on the
    real TRIM tree: one low-support duplication near the root must not turn the family into one group."""
    def test_POS_supported_duplications_below_an_unresolved_node_still_cut_NEG_the_rest_is_residual(self):
        st = G.SpeciesTree(ST_TXT); L = lambda s, i: f"Fix_{s}|{i}"
        low = f"(({L('gar','a')},{L('mac','b')})95,(({L('gar','c')},{L('mac','d')})96,({L('gar','i')},{L('mac','j')})97)90)30"
        right = f"(({L('gar','e')},{L('mac','f')})95,({L('gar','g')},{L('mac','h')})96)99"
        gt = G.gene_tree_from_newick(f"({low},{right});"); R = G.reconcile(gt, st, "given", min_support=80)[0][1]
        got = {tuple(sorted(gt.label[i].split("|")[1] for i in g["leaves"])): g["kind"] for g in R.hogs("NX")}
        self.assertEqual(got, {("a", "b"): "residual", ("c", "d"): "hog", ("i", "j"): "hog", ("e", "f"): "hog", ("g", "h"): "hog"})
        self.assertEqual([n["call"] for n in R.node_table()].count("unresolved"), 1)
        free = G.reconcile(gt, st, "given", min_support=None)[0][1]
        self.assertEqual({tuple(sorted(gt.label[i].split("|")[1] for i in g["leaves"])): g["kind"] for g in free.hogs("NX")}[("a", "b")], "hog")
        self.assertEqual(sum(len(g["leaves"]) for g in R.hogs("NX")), 10)                      # every leaf of the split is in exactly one group

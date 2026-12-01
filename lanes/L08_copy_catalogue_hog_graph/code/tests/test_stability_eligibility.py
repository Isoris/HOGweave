"""Tests of HOG stability (gfcgraph.stability) and of membership state / tree eligibility / tree-input export
(gfcgraph.eligibility) on SYNTHETIC data with planted instability. No real tree or sequence is read.
POS- = the stable thing is found stable. NEG- = the planted instability is found and nothing is picked or deleted.

    python -B -m unittest discover -s tests -v
"""
import json, os, sys, tempfile, unittest
sys.dont_write_bytecode = True
CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, CODE); sys.path.insert(0, os.path.join(CODE, "tests"))
import gfcgraph as G
from gfcgraph import eligibility as E

BASE = {"topology": "ML", "panel": "17", "repertoire": "full"}


def cfg(name, part, root="r1", topology="ML", panel="17", repertoire="full"):
    return dict(name=name, root=root, topology=topology, panel=panel, repertoire=repertoire, partition=part)


P0 = {"a": 1, "b": 1, "c": 2, "d": 2, "e": 3, "f": 3}                       # three planted groups: {a,b} {c,d} {e,f}


def by_members(res):
    return {tuple(g["members"]): g for g in res["groups"]}


class TestStabilityDimensions(unittest.TestCase):
    def test_POS_group_identical_in_every_configuration_is_stable(self):
        cs = [cfg("r1", P0), cfg("r2", P0, root="r2"), cfg("cons", P0, topology="consensus"), cfg("p13", P0, panel="13"), cfg("rep", P0, repertoire="annotated_only")]
        res = G.hog_stability(cs, BASE); g = by_members(res)
        self.assertEqual({k: (v["state"], v["overall_score"]) for k, v in g.items()}, {("a", "b"): ("stable", 1.0), ("c", "d"): ("stable", 1.0), ("e", "f"): ("stable", 1.0)})
        self.assertEqual(len(res["partitions"]), 1); self.assertEqual(res["partitions"][0]["n_configurations"], 5)
        self.assertEqual({c["primary_state"] for c in res["copies"]}, {"core_group"})

    def test_NEG_root_instability_no_tied_root_is_picked(self):
        alt = {"a": 1, "b": 1, "c": 2, "d": 9, "e": 3, "f": 3}                # under root r2, d leaves the group of c
        cs = [cfg("r1", P0), cfg("r2", alt, root="r2"), cfg("r3", P0, root="r3"), cfg("r4", alt, root="r4")]
        res = G.hog_stability(cs, BASE); g = by_members(res)
        self.assertEqual((g[("c", "d")]["root_score"], g[("c", "d")]["state"]), (0.5, "conditional"))
        self.assertEqual((g[("a", "b")]["root_score"], g[("a", "b")]["state"]), (1.0, "stable"))
        self.assertEqual((g[("c", "d")]["core_members"], g[("c", "d")]["unstable_members"]), (["c"], ["d"]))
        cp = {c["copy_id"]: c for c in res["copies"]}
        self.assertEqual((cp["c"]["primary_state"], cp["c"]["primary_group"], cp["d"]["primary_state"]), ("unresolved_by_root", "", "unresolved_by_root"))
        self.assertEqual((cp["a"]["primary_state"], cp["a"]["always_with_under_all_roots"]), ("core_group", ["b"]))
        self.assertEqual(len(res["partitions"]), 2); self.assertEqual(sorted(p["n_configurations"] for p in res["partitions"]), [2, 2])   # two plausible partitions, both kept
        am = G.alternative_memberships(res, "d"); self.assertEqual(sorted(tuple(a["members"]) for a in am), [("c", "d"), ("d",)])
        self.assertEqual(sorted(a["share"] for a in am), [0.5, 0.5])

    def test_NEG_topology_instability_is_seen_in_its_own_dimension(self):
        cons = {"a": 1, "b": 1, "c": 2, "d": 2, "e": 3, "f": 7}                # the consensus tree splits e and f
        cs = [cfg("r1", P0), cfg("r2", P0, root="r2"), cfg("cons_r1", cons, topology="consensus"), cfg("cons_r2", cons, root="r2", topology="consensus")]
        g = by_members(G.hog_stability(cs, BASE))
        self.assertEqual((g[("e", "f")]["root_score"], g[("e", "f")]["topology_score"], g[("e", "f")]["topology_by_value"], g[("e", "f")]["state"]), (1.0, 0.5, {"ML": 1.0, "consensus": 0.0}, "conditional"))
        self.assertEqual((g[("a", "b")]["topology_score"], g[("a", "b")]["state"]), (1.0, "stable"))

    def test_NEG_taxon_panel_instability(self):
        p13 = {"a": 1, "b": 5, "c": 2, "d": 2, "e": 3, "f": 3}                 # without the projected proteomes a and b fall apart
        cs = [cfg("17_r1", P0), cfg("17_r2", P0, root="r2"), cfg("13_r1", p13, panel="13"), cfg("13_r2", p13, root="r2", panel="13")]
        g = by_members(G.hog_stability(cs, BASE))
        self.assertEqual((g[("a", "b")]["panel_score"], g[("a", "b")]["panel_by_value"], g[("a", "b")]["root_score"], g[("a", "b")]["topology_score"]), (0.5, {"13": 0.0, "17": 1.0}, 1.0, 1.0))

    def test_repertoire_dimension_is_judged_on_the_shared_copies(self):
        small = {"a": 1, "b": 1, "c": 2, "e": 3, "f": 3}                       # copy d is absent from the smaller repertoire: POS- {c,d} still recovered on shared copies
        moved = {"a": 1, "b": 1, "c": 2, "e": 2, "f": 3}                       # NEG- without d, e joins c
        g1 = by_members(G.hog_stability([cfg("full", P0), cfg("small", small, repertoire="annotated_only")], BASE))
        self.assertEqual((g1[("c", "d")]["repertoire_score"], g1[("c", "d")]["state"]), (1.0, "stable"))
        g2 = by_members(G.hog_stability([cfg("full", P0), cfg("small", moved, repertoire="annotated_only")], BASE))
        self.assertEqual((g2[("c", "d")]["repertoire_score"], g2[("e", "f")]["repertoire_score"], g2[("e", "f")]["state"]), (0.5, 0.5, "conditional"))
        self.assertEqual(G.recovered(frozenset("xy"), P0), None)               # a group with no copy in a configuration is not evaluable there

    def test_cutoffs_are_named_proposals_and_the_base_must_exist(self):
        self.assertEqual(G.STABILITY_SETTINGS, {"stable_min": 0.95, "conditional_min": 0.5})
        alt = {"a": 1, "b": 1, "c": 2, "d": 9, "e": 3, "f": 3}
        cs = [cfg("r1", P0), cfg("r2", alt, root="r2"), cfg("r3", alt, root="r3"), cfg("r4", alt, root="r4")]
        self.assertEqual(by_members(G.hog_stability(cs, BASE))[("c", "d")]["state"], "unstable")                      # recovered under 1 of 4 roots
        self.assertEqual(by_members(G.hog_stability(cs, BASE, cutoffs={"conditional_min": 0.2}))[("c", "d")]["state"], "conditional")
        with self.assertRaises(ValueError):
            G.hog_stability([cfg("x", P0, topology="other")], BASE)

    def test_microsynteny_support_is_reported_and_changes_nothing(self):
        micro = lambda S: (1, 1) if set(S) == {"a", "b"} else (1, 0) if len(S) == 2 else (0, 0)
        cs = [cfg("r1", P0), cfg("r2", P0, root="r2")]; res = G.hog_stability(cs, BASE, micro=micro); g = by_members(res)
        self.assertEqual((g[("a", "b")]["microsynteny_support"], g[("c", "d")]["microsynteny_support"], g[("c", "d")]["state"]), (1.0, 0.0, "stable"))   # NEG- no support does not unmake a group
        self.assertEqual(by_members(G.hog_stability(cs, BASE))[("c", "d")]["members"], g[("c", "d")]["members"])


class TestStabilityOnTrees(unittest.TestCase):
    """the five dimensions on the synthetic planted tree attached to the synthetic graph"""
    @classmethod
    def setUpClass(cls):
        import test_reconcile as T
        cls.T = T; cls.g = T.graph(); cls.N = cls.g.nodes
        u, v = G.TreeView(cls.g, "T_rec").branch_for({"Gar:gA1", "Gar:gA2"}); cls.wrong = {"edge": [cls.N[u]["index"], cls.N[v]["index"]]}
        G.import_tree(cls.g, dict(tree_id="T_alt", file="tree_rooted.nwk", leaf=T.LEAF, hap_of_species={"Fix_gar": "Gar", "Fix_mac": "Mac"}, bridge={"file": "bridge.tsv", "from": "leaf_id", "to": "gene"}), T.RF)

    def specs(self, roots):
        st = self.T.ST_TXT; s = lambda **k: dict(dict(topology="ML", tree_id="T_rec", species_tree=st, panel="4taxa", repertoire="full", roots=roots, min_support=80), **k)
        return [s(), s(topology="alt", tree_id="T_alt"), s(panel="3taxa", drop_species=["Fix_sis"]), s(repertoire="without_gA2_mA5", drop_leaves=["Fix_gar|G_002|OG0000001", "Fix_mac|M_005|OG0000001"])]

    def test_POS_all_plausible_roots_give_the_planted_groups_and_they_are_stable(self):
        cs, skipped = G.configurations_from_trees(self.g, self.specs(["min_dup", {"outgroup": ["Fix_out"]}, "midpoint", "given"]), "NX")
        self.assertGreater(len(cs), 10); self.assertTrue(any("not rooted" in s["reason"] for s in skipped))                 # a root that cannot be applied is listed, not replaced
        res = G.hog_stability(cs, {"topology": "ML", "panel": "4taxa", "repertoire": "full"}, level="NX"); g = by_members(res)
        for members in (("Gar:gA1", "Gar:gA2", "Mac:mA1"), ("Gar:gA5", "Mac:mA5"), ("Gar:gA6", "Mac:mA2")):
            self.assertEqual((g[members]["root_score"], g[members]["topology_score"]), (1.0, 1.0), members)
        self.assertEqual(g[("Gar:gA1", "Gar:gA2", "Mac:mA1")]["repertoire_score"], 1.0)        # judged on the shared copies when gA2 is pruned
        self.assertEqual({c["primary_state"] for c in res["copies"]}, {"core_group"})

    def test_NEG_a_root_inside_a_lineage_makes_groups_conditional_and_copies_unresolved_by_root(self):
        cs, _ = G.configurations_from_trees(self.g, self.specs([{"outgroup": ["Fix_out"]}, self.wrong])[:1], "NX")
        res = G.hog_stability(cs, {"topology": "ML", "panel": "4taxa", "repertoire": "full"}, level="NX"); g = by_members(res)
        self.assertEqual(len(res["partitions"]), 2)
        self.assertEqual(g[("Gar:gA1", "Gar:gA2", "Mac:mA1")]["root_score"], 0.5)
        cp = {c["copy_id"]: c for c in res["copies"]}
        self.assertEqual(cp["Mac:mA1"]["primary_state"], "unresolved_by_root"); self.assertGreaterEqual(cp["Mac:mA1"]["n_alternative_groups"], 2)
        alt = G.alternative_partitions(res, cs); self.assertEqual(sorted(alt), ["P1", "P2"]); self.assertNotEqual(alt["P1"]["Mac:mA1"], alt["P2"]["Mac:mA1"])
        self.assertEqual([h for h in self.g.nodes_of("hog") if self.N[h]["scheme"].startswith("MLREC")], [])     # nothing stored, no root chosen

    def test_microsynteny_from_the_graph_view(self):
        f = G.microsynteny_support(self.g, self.g.meta["view_names"]["units"])
        self.assertEqual(f({"Gar:gA1", "Gar:gA2", "Mac:mA1"}), (2, 2))                           # G1 cluster and M1 cluster are matched by positional edges
        self.assertEqual(f({"Gar:gA4", "Mac:mA4"}), (1, 0)); self.assertEqual(f({"Gar:gA1", "Gar:gA2"}), (0, 0))


class TestMembershipAndEligibility(unittest.TestCase):
    def rows(self):
        full = "MKTLLVAGGSSERTYHKLMNPQRSTVWYACDEFGHIK" * 8                   # 296 aa
        r = lambda sid, **k: dict(dict(seq_id=sid, species="Fix_gar", catalogue=True, copy_id="Gar:" + sid, sequence=full, excluded=False, copy_class="annotated protein-coding", flags=[],
                                       domains=["PF1"], membership_state="supported", duplicate_of="", isoform_of="", source="fixture", location="largest cluster", orthogroup="OG1"), **k)
        return [r("ok1"), r("ok2"), r("ok3"), r("excl", excluded=True), r("dup", duplicate_of="ok1"), r("iso", isoform_of="ok1"), r("frag", sequence=full[:100]),
                r("fused", sequence=full * 2), r("stop", sequence=full[:150] + "*" + full[150:]), r("noseq", sequence="", copy_class="unannotated candidate"),
                r("lowc", sequence="Q" * 200 + full[:96]), r("nodom", domains=["PF9"]), r("noann", domains=None), r("rej", membership_state="rejected"),
                r("cand", membership_state="candidate", location="dispersed"), r("ambi", flags=["merge_split_ambiguous"]),
                r("out1", species="Fix_out", catalogue=False, copy_id="", membership_state="outgroup"), r("outshort", species="Fix_sis", catalogue=False, copy_id="", sequence=full[:60], membership_state="outgroup")]

    def test_membership_state_from_layers(self):
        self.assertEqual(E.membership_state({"label"})[0], "supported"); self.assertEqual(E.membership_state({"domain", "orthogroup_17sp"})[0], "candidate")      # NEG- the Pfam screen never sets membership
        self.assertEqual(E.membership_state({"domain"})[0], "candidate"); self.assertEqual(E.membership_state({"related_label", "orthogroup_genespace"})[0], "candidate")
        self.assertEqual(E.membership_state({"alignment_route"}, single_route_window=True), ("rejected", "single non-counted alignment-route window without a gene model"))
        self.assertEqual(E.membership_state({"alignment_route"})[0], "candidate"); self.assertEqual(E.membership_state(set())[0], "rejected")

    def test_POS_NEG_every_eligibility_rule(self):
        el, med, rules = E.tree_eligibility(self.rows(), family_domains=["PF1"]); e = {r["seq_id"]: r for r in el}
        self.assertEqual(med, 296)
        self.assertEqual(sorted(k for k, r in e.items() if r["eligible"]), ["ambi", "cand", "noann", "ok1", "ok2", "ok3", "out1"])
        why = {k: r["reasons"] for k, r in e.items() if not r["eligible"]}
        self.assertEqual(why["excl"], ["copy in an excluded assembly interval"]); self.assertEqual(why["dup"], ["duplicate record of one physical copy (kept: ok1)"])
        self.assertEqual(why["iso"], ["isoform not chosen (kept: ok1)"]); self.assertEqual(why["frag"], ["fragment: length 100 < 0.5 x median 296"])
        self.assertTrue(why["fused"][0].startswith("length outlier: length 592 > 1.8 x median 296")); self.assertIn("internal stop codon in the protein", why["stop"])
        self.assertEqual(why["noseq"], ["no protein sequence (unannotated candidate)"]); self.assertIn("low-complexity sequence only", why["lowc"])
        self.assertEqual(why["nodom"], ["no family-defining domain in the domain annotation of the copy"]); self.assertEqual(why["rej"], ["membership rejected"])
        self.assertEqual(why["outshort"], ["fragment: length 60 < 0.5 x median 296"])            # the same rules apply to outgroup-taxon sequences
        self.assertIn("spanning model is not a tree input", e["ambi"]["note"])
        self.assertEqual({r["tree_state"] for r in el if not r["eligible"]}, {"not_in_tree"}); self.assertEqual(len(el), len(self.rows()))      # nothing deleted
        strict, _, _ = E.tree_eligibility(self.rows(), ["PF1"], {"min_length_fraction_of_median": 0.9}); self.assertFalse({r["seq_id"]: r for r in strict}["frag"]["eligible"])
        self.assertTrue(all(isinstance(v, (int, float, str)) for v in E.ELIGIBILITY_RULES.values()))

    def test_export_has_opaque_stable_leaf_ids_and_a_manifest(self):
        el, med, rules = E.tree_eligibility(self.rows(), ["PF1"])
        with tempfile.TemporaryDirectory() as t:
            man = E.export_tree_inputs(el, t, "FIX", {"all": {"Fix_gar", "Fix_out", "Fix_sis"}, "no_out": {"Fix_gar"}}); E.write_manifest(man, t, rules, {"note": "fixture"})
            with open(os.path.join(t, "FIX_all.faa")) as f:
                heads = [l.strip()[1:] for l in f if l[0] == ">"]
            with open(os.path.join(t, "FIX_no_out.faa")) as f:
                heads2 = [l.strip()[1:] for l in f if l[0] == ">"]
            self.assertEqual(heads, [f"L{i:06d}" for i in range(1, 8)]); self.assertTrue(set(heads2) < set(heads)); self.assertEqual(len(heads2), 6)      # the same leaf id in both scopes
            from gfcgraph.model import read_tsv
            lm = {r["leaf_id"]: r for r in read_tsv(os.path.join(t, "FIX_leaf_map.tsv"))}
            self.assertEqual(sorted(lm), heads); self.assertTrue(all(not any(x in k for x in ("Gar", "ok", "Fix")) for k in lm))                           # ids encode nothing
            self.assertEqual(sum(1 for r in read_tsv(os.path.join(t, "FIX_eligibility.tsv"))), 18)
            with open(os.path.join(t, "FIX_manifest.json")) as f:
                m = json.load(f)
            self.assertEqual((m["scopes"]["all"]["sequences"], m["scopes"]["no_out"]["sequences"], m["not_eligible"]["rows"]), (7, 6, 11))
            self.assertEqual(m["scopes"]["all"]["by_species"], {"Fix_gar": 6, "Fix_out": 1}); self.assertEqual(m["rules"]["min_length_fraction_of_median"], 0.5)
            man2 = E.export_tree_inputs(E.tree_eligibility(list(reversed(self.rows())), ["PF1"])[0], os.path.join(t, "again"), "FIX", {"all": {"Fix_gar", "Fix_out", "Fix_sis"}})
            self.assertEqual(man2["scopes"]["all"]["md5"], man["scopes"]["all"]["md5"])              # input order does not change the export


if __name__ == "__main__":
    unittest.main(verbosity=2)

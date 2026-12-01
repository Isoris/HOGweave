"""Tests of the F-C05 correspondence controls. Fixtures only, plus one regression on the real W32 inputs (skipped when the
files are not there). Run: python -m unittest -v tests.test_fc05_controls   (from the code folder; under 5 minutes)

POS- / NEG- rule of the lane: each POS- cell alone >= 0.80, each NEG- category alone <= 0.05, called / tested.
Two NEG- categories are KNOWN to sit near or above 0.05 at the default 1-Mb tolerance (finding of the controls, see the
report); they are not asserted to pass here: the tests assert how they move with the tolerance."""
import os, sys, json, csv, tempfile, unittest, random
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, HERE)
from fc05_controls import matcher, inputs, controls as C, fixtures as FX, graphio
from fc05_controls.matcher import Params, Cluster

CFG = os.path.join(HERE, "config", "inputs_w32_2026-11-30.json")
N_GENOMES = 8


class Base(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not hasattr(Base, "G"):
            Base.G = C.make_genomes(N_GENOMES)
        cls.G = Base.G

    def cells(self, rows):
        return {r["cell"]: r for r in rows}


class TestRuleParts(unittest.TestCase):
    def test_spearman_known_values(self):
        self.assertAlmostEqual(matcher.spearman([1, 2, 3, 4], [10, 20, 30, 40]), 1.0)
        self.assertAlmostEqual(matcher.spearman([1, 2, 3, 4], [4, 3, 2, 1]), -1.0)
        self.assertAlmostEqual(matcher.spearman([1, 2, 3, 4, 5], [2, 1, 4, 3, 5]), 0.8)
        self.assertAlmostEqual(matcher.spearman([1, 2, 2, 3], [1, 2, 3, 4]), 0.9486832980505138)       # ties: average ranks
        self.assertTrue(matcher.spearman([1, 1, 1, 1], [1, 2, 3, 4]) != matcher.spearman([1, 1, 1, 1], [1, 2, 3, 4]))   # constant -> nan

    def test_verdict_rule_per_cell(self):
        p = Params()
        self.assertEqual(C.row("d", "c", "x", "POS-", 100, 80, p, "")["verdict"], "PASS")
        self.assertEqual(C.row("d", "c", "x", "POS-", 100, 79, p, "")["verdict"], "FAIL")
        self.assertEqual(C.row("d", "c", "x", "NEG-", 100, 5, p, "")["verdict"], "PASS")
        self.assertEqual(C.row("d", "c", "x", "NEG-", 100, 6, p, "")["verdict"], "FAIL")
        self.assertEqual(C.row("d", "c", "x", "POS-", 0, 0, p, "")["verdict"], "not judged")
        lo, hi = C.wilson(8, 10); self.assertTrue(0.44 < lo < 0.50 and 0.94 < hi < 0.98)

    def _hand(self, two_gar):
        pts = [("G1", x, "M1", x) for x in range(100_000, 9_000_000, 40_000)]
        B = matcher.Points(pts); P = {"Gar": B, "Mac": B.reverse()}
        og = {"Gar": {g: "og" for g in ("a1", "a2", "a3", "d1", "d2", "d3")}, "Mac": {g: "og" for g in ("b1", "b2", "b3", "c1", "c2", "c3")}}
        ev = matcher.Evidence(P, {"Gar": matcher.Points([r + (f"g{i}",) for i, r in enumerate(pts)]), "Mac": matcher.Points([(r[2], r[3], r[0], r[1], f"m{i}") for i, r in enumerate(pts)])}, og)
        cl = [Cluster("x1", "F", "Gar", "G1", 4_000_000, 4_100_000, ("a1", "a2", "a3")), Cluster("y1", "F", "Mac", "M1", 4_000_000, 4_100_000, ("b1", "b2", "b3")),
              Cluster("y2", "F", "Mac", "M1", 4_800_000, 4_900_000, ("c1", "c2", "c3"))]
        if two_gar:
            cl.append(Cluster("x2", "F", "Gar", "G1", 4_800_000, 4_900_000, ("d1", "d2", "d3")))
        return lambda p: {(e["Gar_cluster"], e["Mac_cluster"], e["class"]) for e in matcher.match(cl, ev, p)[0]}

    def test_hand_made_two_by_two_margin_and_tolerance(self):
        """two clusters of one family 0.7 Mb apart in both haplotypes: with the closest-cluster margin each pairs by position;
        without the margin all four pairs are within 1 Mb (the false one-to-many described in card M126)"""
        got = self._hand(True); C_ = "concordant counterpart"
        self.assertEqual(got(Params()), {("x1", "y1", C_), ("x2", "y2", C_)})
        self.assertEqual({c for _, _, c in got(Params(nearby=None))}, {"one-to-many"}); self.assertEqual(len(got(Params(nearby=None))), 4)
        self.assertEqual(got(Params(nearby=None, tol=250_000)), {("x1", "y1", C_), ("x2", "y2", C_)})

    def test_hand_made_one_by_two_inside_the_tolerance_is_one_to_many(self):
        """property of the rule as written: ONE Gar cluster facing two Mac clusters 0.7 Mb apart is called one-to-many at the
        1-Mb tolerance (the margin compares with the closest cluster, and the second Mac cluster has no closer Gar cluster);
        a tolerance below the distance separates them"""
        got = self._hand(False)
        self.assertEqual(got(Params()), {("x1", "y1", "one-to-many"), ("x1", "y2", "one-to-many")})
        self.assertEqual(got(Params(tol=250_000)), {("x1", "y1", "concordant counterpart")})   # projected edges sit about 0.2 Mb outside the cluster

    def test_NEG_composition_without_position_is_never_a_counterpart(self):
        """same orthogroups, no anchors anywhere: no positional class; 'unresolved: orthology only' is the only label allowed"""
        e0 = matcher.Points([])
        ev = matcher.Evidence({"Gar": e0, "Mac": e0}, {"Gar": e0, "Mac": e0}, {"Gar": {"a": "og"}, "Mac": {"b": "og"}})
        cl = [Cluster("x", "F", "Gar", "G1", 1, 1000, ("a",)), Cluster("y", "F", "Mac", "M1", 1, 1000, ("b",))]
        pairs, _ = matcher.match(cl, ev)
        self.assertEqual([(e["class"], e["positional_any"], e["consensus_position"]) for e in pairs], [("unresolved", False, False)])


class TestFixture(Base):
    def test_fixture_is_deterministic_and_plants_are_called(self):
        a, b = FX.make_genome(self.G[0].seed), self.G[0]
        self.assertEqual([(c.cluster_id, c.chrom, c.start, c.end, c.members) for c in a.clusters], [(c.cluster_id, c.chrom, c.start, c.end, c.members) for c in b.clusters])
        nfam = sum(len(g.truth) for g in self.G); inv = sum(len(g.invalid) for g in self.G)
        self.assertEqual(nfam, N_GENOMES * len(FX.SCENARIOS) * FX.FixtureSpec().per_scenario)
        self.assertLess(inv / nfam, 0.03)

    def test_POS_each_planted_class_alone(self):
        rows = self.cells(C.c016_fixture(self.G, Params()))
        for sc in ("concordant", "one_to_many", "relocated_other_chrom", "relocated_3000kb", "relocated_6000kb", "rank_swap", "adjacent_pair",
                   "internal_rearrangement", "content_swap"):
            r = rows["POS-" + sc]
            self.assertGreaterEqual(r["n"], 20, sc)
            self.assertGreaterEqual(r["rate"], 0.80, f"{sc}: {r['observed']}/{r['n']} {r['note']}")
            self.assertEqual(r["verdict"], "PASS")

    def test_POS_move_below_tolerance_is_not_judged_and_not_seen(self):
        rows = self.cells(C.c016_fixture(self.G, Params()))
        for sc in ("relocated_300kb", "relocated_750kb"):
            self.assertEqual(rows["POS-" + sc]["verdict"], "not judged"); self.assertLessEqual(rows["POS-" + sc]["rate"], 0.2)
        self.assertEqual(rows["POS-relocated_1500kb"]["verdict"], "not judged")

    def test_POS_tolerance_decides_what_a_relocation_is(self):
        tight = self.cells(C.c016_fixture(self.G, Params(tol=100_000))); wide = self.cells(C.c016_fixture(self.G, Params(tol=5_000_000)))
        self.assertGreaterEqual(tight["POS-relocated_750kb"]["rate"], 0.80); self.assertEqual(tight["POS-relocated_750kb"]["verdict"], "PASS")
        self.assertLessEqual(wide["POS-relocated_3000kb"]["rate"], 0.2); self.assertEqual(wide["POS-relocated_3000kb"]["verdict"], "not judged")
        self.assertGreaterEqual(wide["POS-relocated_other_chrom"]["rate"], 0.80)

    def test_NEG_each_category_alone(self):
        p = Params()
        rows = self.cells(C.c016_fixture(self.G, p) + C.c017_fixture(self.G, p, B=5) + C.c017_fixture_targets_shuffled(self.G, p))
        for k in ("NEG-elsewhere_other_og_any_classed_pair", "NEG-shuffled_partners_genome_wide_false_match", "NEG-point_targets_shuffled_consensus_call"):
            self.assertLessEqual(rows[k]["rate"], 0.05, f"{k}: {rows[k]['observed']}/{rows[k]['n']}")
            self.assertEqual(rows[k]["verdict"], "PASS")
        r = rows["NEG-shuffled_partners_within_chromosome_matched_vs_unshuffled"]
        self.assertLess(r["shuffle_max"], r["unshuffled"]); self.assertEqual(r["perm_P"], round(1 / 6, 5))        # floor 1 / (B + 1)

    def test_NEG_false_matches_shrink_with_the_tolerance(self):
        f = lambda t: self.cells(C.c017_fixture(self.G, Params(tol=t), B=5))["NEG-shuffled_partners_within_chromosome_false_match"]["rate"]
        a, b, c = f(100_000), f(1_000_000), f(5_000_000)
        self.assertLessEqual(a, b); self.assertLess(b, c); self.assertLessEqual(a, 0.05)

    def test_slot_model_equals_the_rule(self):
        p = Params(); G = self.G[1]; M = C.SlotModel(G.clusters, G.evidence, p)
        ref = matcher.consensus_pairs(matcher.match(G.clusters, G.evidence, p)[0])
        got = {(M.gar[i].cluster_id, M.mac[j].cluster_id) for i, j, s in M.evaluate(list(range(len(M.mac))), p)}
        self.assertEqual(got, ref); self.assertGreater(len(ref), 20)
        for seed in (1, 2, 3):                                             # a shuffle: fast model against the rule on relabelled clusters
            slot_of = M.shuffle(random.Random(seed), within_chrom=seed != 3)
            cl = [c for c in G.clusters if c.hap == "Gar"]
            for j, s in enumerate(slot_of):
                d, c = M.mac[j], M.mac[s]
                cl.append(Cluster(d.cluster_id, d.group, "Mac", c.chrom, c.start, c.end, d.members, d.n_members, False, c.slot_group, c.slot_id))
            ref = matcher.consensus_pairs(matcher.match(cl, G.evidence, p)[0])
            got = {(M.gar[i].cluster_id, M.mac[j].cluster_id) for i, j, s in M.evaluate(slot_of, p)}
            self.assertEqual(got, ref)

    def test_shuffle_keeps_clusters_per_chromosome(self):
        G = self.G[0]; cl = C.permute_identities(G.clusters, random.Random(5), within_chrom=True)
        cnt = lambda v: sorted((c.chrom, c.start, c.end) for c in v if c.hap == "Mac")
        self.assertEqual(cnt(cl), cnt(G.clusters))
        self.assertEqual(sorted(c.cluster_id for c in cl), sorted(c.cluster_id for c in G.clusters))
        self.assertNotEqual([(c.cluster_id, c.start) for c in cl if c.hap == "Mac"], [(c.cluster_id, c.start) for c in G.clusters if c.hap == "Mac"])


class TestL08Api(Base):
    def test_POS_component_shapes_and_NEG_composition_only_through_gfcgraph(self):
        rows = self.cells(C.c016_fixture_components(self.G[:3], Params()))
        for sc in ("concordant", "one_to_many", "relocated_other_chrom", "rank_swap", "internal_rearrangement", "content_swap"):
            r = rows["POS-L08_component_" + sc]; self.assertGreaterEqual(r["rate"], 0.80, sc)
        r = rows["NEG-composition_only_pair_in_one_component"]
        self.assertGreater(r["n"], 10); self.assertEqual(r["observed"], 0)

    def test_edges_are_typed_and_composition_is_separate(self):
        G = self.G[0]; pairs, _ = matcher.match(G.clusters, G.evidence)
        g, vid, lid, comps, n = graphio.to_graph(G.clusters, pairs, edges="all")
        self.assertEqual({e["evidence_type"] for e in g.edges_of("locus_match")}, {"genespace_collinearity", "whole_genome_alignment"})
        self.assertEqual({e["evidence_type"] for e in g.edges_of("locus_shared_composition")}, {"orthogroup_composition"})
        self.assertEqual(n["unresolved"], 0); self.assertGreater(len(comps), 10)


class TestInputPath(unittest.TestCase):
    def test_other_cluster_table_through_one_path(self):
        """a table with other column names (as the F-C04 lane may write) loads through aliases, and through a colmap sidecar"""
        d = tempfile.mkdtemp()
        a = os.path.join(d, "a.tsv"); b = os.path.join(d, "b.tsv")
        with open(a, "w", newline="") as f:
            f.write("# comment\n"); w = csv.writer(f, delimiter="\t")
            w.writerow(["R4_locus", "group", "hap", "chrom", "start", "end", "kind", "n_members", "copy_ids"])
            w.writerow(["L1", "FU1", "Gar", "c1", 10, 500, "cluster", 3, "g1;g2;g3"]); w.writerow(["L2", "FU1", "Mac", "d1", 20, 900, "cluster", 4, "m1,m2,m3,m4"])
            w.writerow(["L3", "FU1", "Mac", "d1", 5000, 5100, "single", 1, "m9"])
        cl, cm = inputs.load_clusters(a, kinds=["cluster"])
        self.assertEqual([(c.cluster_id, c.group, c.hap, c.start, c.end, c.n_members, c.members, c.is_largest) for c in cl],
                         [("L1", "FU1", "Gar", 10, 500, 3, ("g1", "g2", "g3"), True), ("L2", "FU1", "Mac", 20, 900, 4, ("m1", "m2", "m3", "m4"), True)])
        with open(b, "w", newline="") as f:
            w = csv.writer(f, delimiter="\t"); w.writerow(["arr", "fam_unit", "haplo", "contig", "from", "to", "genes"]); w.writerow(["A1", "FU1", "gar", "c1", 10, 500, "g1;g2;g3"])
        with self.assertRaises(ValueError):
            inputs.load_clusters(b)
        c = os.path.join(d, "c.tsv")                                       # cluster table without members + member table (L08 copy ids '<hap>:<gene>')
        with open(c, "w", newline="") as f:
            w = csv.writer(f, delimiter="	"); w.writerow(["cluster_id", "group", "hap", "chrom", "start", "end"]); w.writerow(["RK|u|FU1|Gar|c1:10-500|dr2", "FU1", "Gar", "c1", 10, 500])
        with self.assertRaises(ValueError):
            inputs.load_clusters(c)                                         # no members: an error, not an empty composition line
        with open(c + ".members.tsv", "w", newline="") as f:
            w = csv.writer(f, delimiter="	"); w.writerow(["cluster_id", "copy_id"]); w.writerow(["RK|u|FU1|Gar|c1:10-500|dr2", "Gar:g1"]); w.writerow(["RK|u|FU1|Gar|c1:10-500|dr2", "Gar:g2"])
        cl, _ = inputs.load_clusters(c); self.assertEqual((cl[0].members, cl[0].n_members), (("g1", "g2"), 2))
        json.dump({"cluster_id": "arr", "group": "fam_unit", "hap": "haplo", "chrom": "contig", "start": "from", "end": "to", "members": "genes"}, open(b + ".colmap.json", "w"))
        cl, _ = inputs.load_clusters(b)
        self.assertEqual((cl[0].cluster_id, cl[0].hap, cl[0].members), ("A1", "Gar", ("g1", "g2", "g3")))


@unittest.skipUnless(os.path.exists(CFG) and all(os.path.exists(v) for k, v in json.load(open(CFG)).items() if isinstance(v, str) and k not in ("label", "kmer_pairs_group_column")),
                     "real W32 inputs not available")
class TestRealRegression(unittest.TestCase):
    def test_defaults_reproduce_the_W32_tables_of_record(self):
        sys.path.insert(0, HERE); import run_fc05_controls as R
        clusters, ev, info = inputs.load_real(CFG); reg = R.regression(clusters, ev, json.load(open(CFG, encoding="utf-8")))
        self.assertEqual(reg["pairs_compared"], 4056); self.assertEqual(reg["total_differences"], 0, reg)
        self.assertEqual(reg["classes"], {"concordant counterpart": 278, "one-to-many": 31, "unresolved": 28,
                                          "syntenic counterpart with internal rearrangement": 14, "relocated candidate": 2})
        rs, _ = R.real_summary(clusters, ev, Params())
        self.assertEqual((rs["largest_to_largest"], rs["largest_to_largest_of"]), (120, 132))                      # W32 headline of record


if __name__ == "__main__":
    unittest.main(verbosity=2)

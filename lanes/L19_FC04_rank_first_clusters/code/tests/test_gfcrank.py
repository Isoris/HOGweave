"""Tests of gfcrank on SYNTHETIC fixtures built in this file. Nothing here is a genome result.
POS- = the planted answer must be found. NEG- = the thing must not happen. Each POS- / NEG- cell is asserted alone.

    python -B -W error -m unittest discover -s tests -v        (from the code folder)
"""
import os, random, sys, unittest
sys.dont_write_bytecode = True
CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, CODE)
import numpy as np
import gfcrank as R
from gfcrank import null as NU

L08 = os.path.join(os.path.dirname(os.path.dirname(CODE)), "L08_copy_catalogue_hog_graph", "code")


def genome(n, hap="Gar", chrom="c1", step=1000, length=400, strands=None, prefix=None):
    """n loci, rank i at start i * step (1-based ranks); ids g0001.. on c1, <chrom>_g0001.. elsewhere"""
    prefix = prefix or ("g" if chrom == "c1" else chrom + "_g")
    return [dict(hap=hap, chrom=chrom, start=i * step, end=i * step + length, strand=(strands[i - 1] if strands else "+"), gene_id=f"{prefix}{i:04d}")
            for i in range(1, n + 1)]


def mem(genes, ranks, chrom=None):
    by = {(g["chrom"], int(g["gene_id"][-4:])): g for g in genes}
    out = []
    for r in ranks:
        g = by[(chrom or genes[0]["chrom"], r)]
        out.append(dict(copy_id=g["gene_id"], hap=g["hap"], chrom=g["chrom"], start=g["start"], end=g["end"], strand=g["strand"]))
    return out


def idx(genes, **kw):
    return R.RankIndex(R.build_rank_table(genes, **kw))


def sets(res, kind="cluster"):
    return sorted(tuple(c["copy_ids"]) for c in res["clusters"] if c["kind"] == kind)


class TestRanks(unittest.TestCase):
    def test_rank_is_chromosome_wide_and_per_chromosome(self):
        g = genome(5) + genome(3, chrom="c2")
        rows = R.build_rank_table(g)
        self.assertEqual([r["rank"] for r in rows], [1, 2, 3, 4, 5, 1, 2, 3])
        I = R.RankIndex(rows)
        self.assertEqual((I.n_ranked("Gar", "c1"), I.n_ranked("Gar", "c2")), (5, 3))

    def test_ties_are_resolved_the_same_way_whatever_the_input_order(self):
        g = [dict(hap="Gar", chrom="c1", start=100, end=300, strand="+", gene_id="t1"), dict(hap="Gar", chrom="c1", start=100, end=200, strand="-", gene_id="t2"),
             dict(hap="Gar", chrom="c1", start=100, end=200, strand="-", gene_id="t0"), dict(hap="Gar", chrom="c1", start=500, end=600, strand="+", gene_id="u")]
        a = R.build_rank_table(g)
        b = R.build_rank_table(list(reversed(g)))
        self.assertEqual(a, b)
        self.assertEqual([(r["gene_id"], r["rank"], r["rank_tie"], r["tie_size"]) for r in a], [("t0", 1, True, 3), ("t2", 2, True, 3), ("t1", 3, True, 3), ("u", 4, False, 1)])

    def test_overlapping_and_nested_models_are_flagged_and_kept(self):
        g = [dict(hap="Gar", chrom="c1", start=100, end=900, strand="+", gene_id="big"), dict(hap="Gar", chrom="c1", start=200, end=300, strand="+", gene_id="in"),
             dict(hap="Gar", chrom="c1", start=850, end=1200, strand="+", gene_id="ov"), dict(hap="Gar", chrom="c1", start=2000, end=2100, strand="+", gene_id="free")]
        r = {x["gene_id"]: x for x in R.build_rank_table(g)}
        self.assertEqual([r[k]["rank"] for k in ("big", "in", "ov", "free")], [1, 2, 3, 4])
        self.assertEqual((r["in"]["nested_in"], r["in"]["overlaps_previous_ranked"]), ("big", True))
        self.assertEqual((r["ov"]["nested_in"], r["ov"]["overlaps_previous_ranked"]), ("", True))
        self.assertEqual((r["free"]["nested_in"], r["free"]["overlaps_previous_ranked"]), ("", False))

    def test_NEG_a_locus_listed_twice_is_refused(self):
        g = genome(3)
        with self.assertRaises(ValueError):
            R.build_rank_table(g + [dict(g[0])])

    def test_excluded_interval_and_qc_lane_remove_ranks_without_deleting_rows(self):
        g = genome(6)
        rows = R.build_rank_table(g, excluded_intervals=[("c1", 2900, 3100, "MASK")])
        self.assertEqual(len(rows), 6)
        self.assertEqual([r["rank"] for r in rows], [1, 2, "", 3, 4, 5])
        self.assertTrue(rows[2]["excluded"] and rows[2]["exclusion_names"] == ["MASK"] and not rows[2]["ranked"])
        qc = R.build_rank_table(g, lane="qc", keep=lambda x: "TE-like domain" if x["gene_id"] == "g0002" else "")
        self.assertEqual([r["rank"] for r in qc], [1, "", 2, 3, 4, 5])
        self.assertEqual(qc[1]["not_ranked_reason"], "TE-like domain")
        self.assertEqual({r["lane"] for r in qc}, {"qc"})

    def test_annotation_version_and_strand_and_flags_are_carried(self):
        g = genome(2, strands="+-")
        g[0]["flags"] = ["lifton_extra_copy"]
        rows = R.build_rank_table(g, annotation_version="LiftOn v1.0")
        self.assertEqual([(r["strand"], r["annotation_version"], r["flags"]) for r in rows], [("+", "LiftOn v1.0", ["lifton_extra_copy"]), ("-", "LiftOn v1.0", [])])


class TestDeltaR(unittest.TestCase):
    def test_delta_r_counts_every_locus_not_family_only_rank(self):
        g = genome(12)
        pm = R.position_members(mem(g, [2, 3, 5, 9]), idx(g))
        gaps = R.consecutive_gaps(pm)
        self.assertEqual([x["delta_r"] for x in gaps], [1, 2, 4])
        self.assertEqual([x["intervening_ranked"] for x in gaps], [0, 1, 3])
        self.assertEqual([x["bp_gap"] for x in gaps], [599, 1599, 3599])

    def test_signed_bp_gap_is_negative_for_overlapping_loci(self):
        g = [dict(hap="Gar", chrom="c1", start=100, end=500, strand="+", gene_id="a"), dict(hap="Gar", chrom="c1", start=400, end=800, strand="+", gene_id="b")]
        m = [dict(copy_id=x["gene_id"], **{k: x[k] for k in ("hap", "chrom", "start", "end", "strand")}) for x in g]
        gp = R.consecutive_gaps(R.position_members(m, idx(g)))
        self.assertEqual((gp[0]["delta_r"], gp[0]["bp_gap"], gp[0]["span_bp"]), (1, -101, 701))

    def test_NEG_members_on_two_chromosomes_are_never_linked(self):
        g = genome(4) + genome(4, chrom="c2")
        m = mem(g, [3, 4], "c1") + mem(g, [1, 2], "c2")
        res = R.call_clusters(m, idx(g), 50, 2)
        self.assertEqual(sets(res), [("c2_g0001", "c2_g0002"), ("g0003", "g0004")])
        self.assertEqual(len({c["chrom"] for c in res["clusters"]}), 2)
        self.assertEqual(len(res["gaps"]), 2)

    def test_NEG_two_haplotypes_in_one_call_are_refused(self):
        g = genome(3) + genome(3, hap="Mac", chrom="m1")
        with self.assertRaises(ValueError):
            R.position_members(mem(g, [1], "c1") + mem(g, [2], "m1"), idx(g))


class TestChaining(unittest.TestCase):
    def setUp(self):
        self.g = genome(40)
        self.I = idx(self.g)

    def test_POS_evenly_spaced_copies_chain_at_one_spacer_only(self):
        m = mem(self.g, [1, 3, 5, 7, 9])
        self.assertEqual(sets(R.call_clusters(m, self.I, 1, 2)), [])                                  # NEG cell: strict adjacency links nothing
        r = R.call_clusters(m, self.I, 2, 2)
        self.assertEqual(sets(r), [("g0001", "g0003", "g0005", "g0007", "g0009")])                 # POS cell
        c = [x for x in r["clusters"] if x["kind"] == "cluster"][0]
        self.assertEqual((c["n_intervening_ranked"], c["rank_span"], c["concentration"], c["max_internal_delta_r"]), (4, 9, round(5 / 9, 4), 2))
        self.assertEqual((c["n_strict_arrays"], c["n_onespacer_arrays"], c["largest_onespacer_array"]), (0, 1, 5))
        self.assertNotIn("joins_separate_onespacer_arrays", c["review_flags"])

    def test_two_arrays_joined_by_a_wide_gap_are_flagged_not_silently_merged(self):
        m = mem(self.g, [1, 2, 3, 8, 9, 10])                 # two strict arrays, delta_r 5 between them
        r4 = R.call_clusters(m, self.I, 4, 3)
        self.assertEqual(sets(r4), [("g0001", "g0002", "g0003"), ("g0008", "g0009", "g0010")])     # NEG cell: delta_r 4 must not merge
        r5 = R.call_clusters(m, self.I, 5, 3)
        c = [x for x in r5["clusters"] if x["kind"] == "cluster"]
        self.assertEqual(len(c), 1)                                                                  # POS cell: delta_r 5 chains them
        self.assertIn("joins_separate_onespacer_arrays", c[0]["review_flags"])
        self.assertEqual((c[0]["n_strict_arrays"], c[0]["largest_strict_array"], c[0]["members_in_strict_arrays"], c[0]["max_internal_delta_r"]), (2, 3, 6, 5))
        self.assertEqual(c[0]["internal_delta_r"], [1, 1, 5, 1, 1])

    def test_partition_is_independent_of_the_minimum_size_and_complete(self):
        m = mem(self.g, [1, 2, 5, 6, 7, 20, 30, 31, 32, 33, 34])
        parts = {}
        for k in (2, 3, 5):
            r = R.call_clusters(m, self.I, 1, k)
            parts[k] = sorted(tuple(c["copy_ids"]) for c in r["clusters"])
            self.assertEqual(sorted(x for c in r["clusters"] for x in c["copy_ids"]), sorted(x["copy_id"] for x in m))
            self.assertEqual(len(r["members"]), len(m))
        self.assertEqual(parts[2], parts[3])
        self.assertEqual(parts[3], parts[5])
        kinds = lambda k: sorted((c["n_members"], c["kind"]) for c in R.call_clusters(m, self.I, 1, k)["clusters"])
        self.assertEqual(kinds(2), [(1, "single"), (2, "cluster"), (3, "cluster"), (5, "cluster")])
        self.assertEqual(kinds(3), [(1, "single"), (2, "below_minimum"), (3, "cluster"), (5, "cluster")])
        self.assertEqual(kinds(5), [(1, "single"), (2, "below_minimum"), (3, "below_minimum"), (5, "cluster")])

    def test_a_pair_is_in_the_catalogue_but_not_eligible_for_recurrence(self):
        r = R.call_clusters(mem(self.g, [4, 5, 10, 11, 12]), self.I, 1, 2)
        e = {c["n_members"]: c["eligible_recurrence"] for c in r["clusters"]}
        self.assertEqual(e, {2: False, 3: True})

    def test_cluster_ids_come_from_coordinates_and_the_rule(self):
        r = R.call_clusters(mem(self.g, [4, 5]), self.I, 1, 2, universe="label", group="F1")
        self.assertEqual(r["clusters"][0]["cluster_id"], "RK|label|F1|Gar|c1:4000-5400|dr1")


class TestArraysNested(unittest.TestCase):
    def test_strict_and_one_spacer_arrays_are_nested_descriptors_on_the_member_table(self):
        g = genome(30)
        m = mem(g, [1, 2, 4, 5, 6, 12, 20])
        r = R.call_clusters(m, idx(g), 6, 2, universe="u", group="F")
        rows = {x["copy_id"]: x for x in r["members"]}
        self.assertEqual(len({rows[k]["cluster_id"] for k in ("g0001", "g0002", "g0004", "g0005", "g0006", "g0012")}), 1)
        self.assertEqual(rows["g0001"]["strict_array_id"], rows["g0002"]["strict_array_id"])
        self.assertNotEqual(rows["g0002"]["strict_array_id"], rows["g0004"]["strict_array_id"])
        self.assertEqual((rows["g0001"]["strict_array_size"], rows["g0004"]["strict_array_size"]), (2, 3))
        self.assertEqual(len({rows[k]["onespacer_array_id"] for k in ("g0001", "g0002", "g0004", "g0005", "g0006")}), 1)
        self.assertEqual(rows["g0005"]["onespacer_array_size"], 5)
        self.assertEqual((rows["g0012"]["strict_array_id"], rows["g0012"]["onespacer_array_id"]), ("", ""))     # in the cluster, in no array
        self.assertTrue(rows["g0020"]["dispersed"] and rows["g0020"]["cluster_kind"] == "single")
        self.assertEqual((rows["g0004"]["delta_r_previous"], rows["g0004"]["delta_r_next"]), (2, 1))


class TestBpGaps(unittest.TestCase):
    def test_rank_adjacent_copies_far_apart_in_bp_stay_one_cluster_and_are_flagged(self):
        g = genome(6)
        for x in g[3:]:
            x["start"] += 5_000_000
            x["end"] += 5_000_000                                  # a 5-Mb gene desert between rank 3 and rank 4
        out = lambda hap, dr, bp: bp > 100_000
        r = R.call_clusters(mem(g, [2, 3, 4, 5]), idx(g), 1, 2, bp_outlier=out)
        c = r["clusters"][0]
        self.assertEqual((c["n_members"], c["bp_gap_max"]), (4, 5_000_599))                          # rank-first: one cluster, the bp gap is a descriptor
        self.assertIn("bp_gap_outlier", c["review_flags"])
        r2 = R.call_clusters(mem(g, [1, 2, 3]), idx(g), 1, 2, bp_outlier=out)                         # NEG cell: compact array is not flagged
        self.assertNotIn("bp_gap_outlier", r2["clusters"][0]["review_flags"])
        legacy = R.legacy_gap_clusters(mem(g, [2, 3, 4, 5]), 500_000, 2)
        self.assertEqual(sorted(len(x["copy_ids"]) for x in legacy), [2, 2])                         # the legacy bp rule splits it

    def test_legacy_rules_M047_and_M048(self):
        g = genome(20, step=100_000, length=1000)
        I = idx(g)
        m = mem(g, [1, 2, 3, 4, 6, 7, 8, 9, 15])
        m047 = R.legacy_gap_clusters(m, 500_000, 3)
        self.assertEqual([(x["n_members"], x["kind"]) for x in m047], [(8, "cluster"), (1, "single")])
        m048 = R.legacy_gap_clusters(m, 250_000, 4, max_intervening=0, index=I)
        self.assertEqual([(x["n_members"], x["kind"]) for x in m048], [(4, "cluster"), (4, "cluster"), (1, "single")])
        with self.assertRaises(ValueError):
            R.legacy_gap_clusters(m, 250_000, 4, max_intervening=0)


class TestOrientation(unittest.TestCase):
    def test_orientation_is_described_and_never_a_membership_criterion(self):
        ranks = [3, 4, 5, 6, 7]
        g1 = genome(10)
        g2 = genome(10, strands="++-+-+-+++")
        r1 = R.call_clusters(mem(g1, ranks), idx(g1), 1, 2)
        r2 = R.call_clusters(mem(g2, ranks), idx(g2), 1, 2)
        self.assertEqual(sets(r1), sets(r2))
        c1, c2 = r1["clusters"][0], r2["clusters"][0]
        self.assertEqual((c1["strand_pattern"], c1["strand_major_fraction"], c1["n_strand_switches"]), ("+++++", 1.0, 0))
        self.assertEqual((c2["strand_pattern"], c2["strand_major_fraction"], c2["n_strand_switches"]), ("-+-+-", 0.6, 4))
        self.assertEqual([x["same_strand"] for x in r2["gaps"]], [False] * 4)


class TestRankTies(unittest.TestCase):
    def test_tied_members_give_one_deterministic_call_and_a_boundary_flag(self):
        g = genome(8)
        g.append(dict(hap="Gar", chrom="c1", start=3000, end=3200, strand="-", gene_id="tie9999"))      # same start as g0003, shorter: ranked before it
        fam = mem(g, [2, 3]) + [dict(copy_id="tie9999", hap="Gar", chrom="c1", start=3000, end=3200, strand="-")]
        a = R.call_clusters(fam, idx(g), 1, 2)
        b = R.call_clusters(list(reversed(fam)), idx(list(reversed(g))), 1, 2)
        self.assertEqual(a["clusters"], b["clusters"])
        c = a["clusters"][0]
        self.assertEqual(c["copy_ids"], ["g0002", "tie9999", "g0003"])
        self.assertEqual(c["n_rank_tie_members"], 2)
        self.assertIn("right_edge_member_rank_tie", c["boundary_flags"])
        self.assertNotIn("left_edge_member_rank_tie", c["boundary_flags"])


class TestNestedLabels(unittest.TestCase):
    def test_nested_and_alias_labels_are_called_apart_and_related_by_membership(self):
        g = genome(30)
        I = idx(g)
        broad = mem(g, [5, 6, 7, 8, 9, 10])          # label A
        nested = mem(g, [6, 7, 8])                   # label B, a subset of A
        alias = mem(g, [5, 6, 7, 8, 9, 10])          # label C, same members as A
        cl = {}
        for name, m in (("A", broad), ("B", nested), ("C", alias)):
            r = R.call_clusters(m, I, 1, 3, universe="label", group=name)
            cl[name] = [dict(id=c["cluster_id"], copy_ids=c["copy_ids"], start=c["start"], end=c["end"], group=name) for c in r["clusters"] if c["kind"] == "cluster"]
        self.assertEqual([len(cl[k]) for k in "ABC"], [1, 1, 1])
        self.assertEqual(len({cl[k][0]["id"] for k in "ABC"}), 3)                               # three ids: the group is in the id, nothing is merged
        rows, s = R.crosswalk(cl["B"], cl["A"], "b", "a")
        self.assertEqual((rows[0]["class_b"], rows[0]["class_a"], rows[0]["jaccard"]), ("inside_larger_other", "other_is_subset", 0.5))
        rows, s = R.crosswalk(cl["C"], cl["A"], "c", "a")
        self.assertEqual((rows[0]["class_c"], rows[0]["jaccard"], rows[0]["start_move_bp"], rows[0]["end_move_bp"]), ("identical", 1.0, 0, 0))

    def test_a_copy_of_two_groups_is_placed_once_in_each_group(self):
        g = genome(12)
        I = idx(g)
        a = R.call_clusters(mem(g, [2, 3, 4]), I, 1, 2, group="A")
        b = R.call_clusters(mem(g, [4, 5]), I, 1, 2, group="B")
        self.assertEqual([x["copy_id"] for x in a["members"]].count("g0004") + [x["copy_id"] for x in b["members"]].count("g0004"), 2)
        with self.assertRaises(ValueError):                                                       # NEG: the same copy twice in ONE group
            R.call_clusters(mem(g, [2, 2]), I, 1, 2)


class TestUncertainBoundaries(unittest.TestCase):
    def setUp(self):
        self.g = genome(30)
        self.I = idx(self.g)

    def one(self, ranks, d, **kw):
        r = R.call_clusters(mem(self.g, ranks), self.I, d, 2, **kw)
        return [c for c in r["clusters"] if c["kind"] == "cluster"]

    def test_next_member_one_rank_beyond_the_rule_is_flagged_on_that_side_only(self):
        c = self.one([10, 11, 12, 14, 20], 1)[0]
        self.assertEqual((c["left_next_delta_r"], c["right_next_delta_r"]), ("", 2))
        self.assertIn("right_next_member_one_rank_beyond_the_rule", c["boundary_flags"])
        self.assertNotIn("left_next_member_one_rank_beyond_the_rule", c["boundary_flags"])
        c = self.one([10, 11, 12, 15], 1)[0]                                                      # NEG cell: next member three ranks away
        self.assertEqual(c["right_next_delta_r"], 3)
        self.assertEqual([f for f in c["boundary_flags"] if "beyond" in f], [])

    def test_chromosome_edges(self):
        c = self.one([1, 2], 1)[0]
        self.assertIn("left_edge_at_first_ranked_locus_of_chromosome", c["boundary_flags"])
        c = self.one([29, 30], 1)[0]
        self.assertIn("right_edge_at_last_ranked_locus_of_chromosome", c["boundary_flags"])
        c = self.one([14, 15], 1)[0]
        self.assertEqual([f for f in c["boundary_flags"] if "chromosome" in f], [])

    def test_excluded_interval_inside_the_span_and_before_the_next_member(self):
        ex = [("c1", 12500, 12600, "MASK_A")]
        c = self.one([11, 12, 13, 14], 1, excluded_intervals=ex)[0]
        self.assertIn("excluded_interval_inside_span", c["review_flags"])
        c = self.one([9, 10, 11, 12, 16], 1, excluded_intervals=[("c1", 14500, 14600, "MASK_B")])[0]
        self.assertIn("right_excluded_interval_before_next_member", c["boundary_flags"])
        self.assertNotIn("excluded_interval_inside_span", c["review_flags"])
        c = self.one([9, 10, 11, 12, 16], 1, excluded_intervals=[("c1", 25000, 25100, "MASK_FAR")])[0]     # NEG cell
        self.assertEqual(c["boundary_flags"], [])
        self.assertEqual(c["review_flags"], [])


class TestBetweenRanks(unittest.TestCase):
    """non-model / recovered copies: explicit positional handling, no silent rank insertion (file 13, section 3)"""

    def setUp(self):
        self.g = genome(20)
        self.I = idx(self.g)
        self.cand = lambda cid, start: dict(copy_id=cid, hap="Gar", chrom="c1", start=start, end=start + 100, strand="+")

    def test_a_copy_without_a_rank_sits_between_ranks_and_shifts_nothing(self):
        m = mem(self.g, [5, 8]) + [self.cand("cand1", 6500)]              # between rank 6 and rank 7
        r = R.call_clusters(m, self.I, 3, 2)
        rows = {x["copy_id"]: x for x in r["members"]}
        self.assertEqual((rows["cand1"]["rank"], rows["cand1"]["pos"]), ("", 6.5))
        self.assertTrue(rows["cand1"]["rank_basis"].startswith("between_ranks: not a locus of the rank universe"))
        self.assertEqual((rows["g0005"]["rank"], rows["g0008"]["rank"]), (5, 8))                     # ranks of the models unchanged
        self.assertEqual([x["delta_r"] for x in r["gaps"]], [2, 2])                                 # g6 between 5 and cand; g7 between cand and 8
        self.assertEqual([x["both_ranked"] for x in r["gaps"]], [False, False])
        c = r["clusters"][0]
        self.assertEqual((c["n_members"], c["n_intervening_ranked"], c["rank_span"], c["n_between_ranks_members"]), (3, 2, 4, 1))
        self.assertIn("has_between_ranks_member", c["review_flags"])

    def test_two_copies_between_the_same_ranks_are_adjacent(self):
        m = [self.cand("c1a", 6300), self.cand("c1b", 6600)] + mem(self.g, [7])
        r = R.call_clusters(m, self.I, 1, 2)
        self.assertEqual([x["delta_r"] for x in r["gaps"]], [1, 1])
        self.assertIn("left_edge_member_between_ranks", r["clusters"][0]["boundary_flags"])

    def test_a_locus_dropped_from_the_qc_lane_is_a_member_not_an_intervening_gene(self):
        qc = idx(self.g, lane="qc", keep=lambda x: "TE-like domain" if x["gene_id"] in ("g0006", "g0011") else "")
        m = mem(self.g, [5, 6, 7])
        full = R.call_clusters(m, self.I, 1, 2)
        filt = R.call_clusters(m, qc, 1, 2)
        self.assertEqual(sets(full), sets(filt))
        self.assertEqual([x["rank"] for x in filt["members"]], [5, "", 6])
        self.assertTrue(filt["members"][1]["rank_basis"].endswith("TE-like domain"))
        m2 = mem(self.g, [10, 12])                                                                  # the unrelated locus 11 is not ranked in the QC lane
        self.assertEqual(R.call_clusters(m2, self.I, 1, 2)["gaps"][0]["delta_r"], 2)
        self.assertEqual(R.call_clusters(m2, qc, 1, 2)["gaps"][0]["delta_r"], 1)


class TestCompare(unittest.TestCase):
    def test_crosswalk_classes_and_boundary_movement(self):
        a = [dict(id="L1", copy_ids=["a", "b", "c"], start=100, end=900, pos_first=1, pos_last=3), dict(id="L2", copy_ids=["d", "e", "f", "g"], start=2000, end=5000, pos_first=10, pos_last=20),
             dict(id="L3", copy_ids=["x", "y", "z"], start=1, end=2), dict(id="L4", copy_ids=["p", "q", "r"], start=1, end=2)]
        b = [dict(id="N1", copy_ids=["a", "b", "c"], start=100, end=900, pos_first=1, pos_last=3), dict(id="N2", copy_ids=["d", "e"], start=2000, end=3000, pos_first=10, pos_last=11),
             dict(id="N3", copy_ids=["f", "g"], start=4000, end=5000, pos_first=19, pos_last=20), dict(id="N4", copy_ids=["p", "q", "r", "s"], start=1, end=9), dict(id="N5", copy_ids=["m", "n"], start=1, end=2)]
        rows, s = R.crosswalk(a, b, "legacy", "new")
        cl = {(r["id_legacy"], r["id_new"]): r for r in rows}
        self.assertEqual(cl[("L1", "N1")]["class_legacy"], "identical")
        self.assertEqual((cl[("L2", "N2")]["class_legacy"], cl[("L2", "N2")]["class_new"], cl[("L2", "N2")]["n_hits_legacy"]), ("split_over_2", "inside_larger_other", 2))
        self.assertEqual((cl[("L2", "N3")]["start_move_bp"], cl[("L2", "N3")]["first_pos_move_ranks"]), (2000, 9))
        self.assertEqual(cl[("L3", "")]["class_legacy"], "no_cluster_in_other")
        self.assertEqual((cl[("L4", "N4")]["class_legacy"], cl[("L4", "N4")]["copy_count_change"]), ("inside_larger_other", 1))
        self.assertEqual(cl[("", "N5")]["class_new"], "no_cluster_in_other")
        self.assertEqual(s["classes_legacy"], {"identical": 1, "inside_larger_other": 1, "no_cluster_in_other": 1, "split": 1})
        self.assertEqual((s["legacy_recovered_J05"], s["n_legacy"], s["n_new"]), (3, 4, 5))

    def test_pos_recovery_states_one_cell_at_a_time(self):
        P = ["a", "b", "c", "d"]
        f = lambda *cs: R.pos_recovery(P, [dict(id=f"c{i}", copy_ids=list(c)) for i, c in enumerate(cs)])
        self.assertEqual(f("abcd")["state"], "recovered_exact")
        self.assertEqual((f("abcdxy")["state"], f("abcdxy")["extra_members_in_best"]), ("recovered_whole_with_extra_members", 2))
        self.assertEqual((f("ab", "cd")["state"], f("ab", "cd")["recovered_whole"]), ("split_over_2", False))
        self.assertEqual((f("abc")["state"], f("abc")["positives_in_clusters"]), ("partly_recovered", 3))
        self.assertEqual(f("xyz")["state"], "not_recovered")


class TestVectorised(unittest.TestCase):
    def test_vectorised_counts_equal_the_reference_caller(self):
        rnd = random.Random(7)
        g = genome(300) + genome(200, chrom="c2")
        I = idx(g)
        fams = {}
        for f in range(25):
            ch = rnd.choice(["c1", "c2"])
            n = 300 if ch == "c1" else 200
            base = rnd.randint(1, n - 30)
            fams[f"F{f}"] = mem(g, sorted(rnd.sample(range(base, base + 30), rnd.randint(1, 12))), ch)
            if f % 5 == 0:                                                     # between-ranks copies too
                fams[f"F{f}"].append(dict(copy_id=f"cand{f}", hap="Gar", chrom=ch, start=(base + 3) * 1000 + 500, end=(base + 3) * 1000 + 600, strand="+"))
        rows = []
        for f, m in fams.items():
            for p in R.position_members(m, I):
                rows.append(dict(group=f, chrom=p["chrom"], left=p["left"], ranked=p["rank"] is not None))
        E = NU.encode(rows)
        grid = [1, 2, 3, 5, 10, 21, 50]
        got, dr = NU.sweep_counts(E, grid, [2, 3, 5])
        for d in grid:
            sizes = [c["n_members"] for f, m in fams.items() for c in R.call_clusters(m, I, d, 2)["clusters"]]
            for k in (2, 3, 5):
                self.assertEqual(got[(d, k)], (sum(1 for s in sizes if s >= k), sum(s for s in sizes if s >= k)), (d, k))
        ref = sorted(x["delta_r"] for f, m in fams.items() for x in R.call_clusters(m, I, 1, 2)["gaps"])
        self.assertEqual(sorted(dr.tolist()), ref)
        self.assertEqual(NU.delta_r_hist(np.array([1, 1, 2, 5, 9]), 4).tolist(), [2, 1, 0, 0, 2])


class TestPlantedControls(unittest.TestCase):
    """POS- planted arrays in a random background, NEG- random-label shuffle; every cell judged alone"""

    @classmethod
    def setUpClass(cls):
        cls.g = genome(2000)
        cls.I = idx(cls.g)
        cls.planted = {"POS-strict_8": list(range(100, 108)), "POS-onespacer_6": list(range(300, 312, 2)), "POS-spaced5_5": list(range(600, 625, 5))}

    def test_POS_each_planted_array_is_recovered_at_its_own_spacing_and_not_below(self):
        need = {"POS-strict_8": 1, "POS-onespacer_6": 2, "POS-spaced5_5": 5}
        for name, ranks in self.planted.items():
            m = mem(self.g, ranks)
            ids = [x["copy_id"] for x in m]
            for d in (1, 2, 4, 5, 21):
                r = R.call_clusters(m, self.I, d, 3, group=name)
                rec = R.pos_recovery(ids, [dict(id=c["cluster_id"], copy_ids=c["copy_ids"]) for c in r["clusters"] if c["kind"] == "cluster"])
                with self.subTest(cell=name, delta_r=d):
                    self.assertEqual(rec["state"], "recovered_exact" if d >= need[name] else "not_recovered")

    def test_NEG_shuffled_labels_give_few_runs_and_the_null_is_reproducible(self):
        rnd = random.Random(11)
        rows, gene = [], []
        for f in range(40):                                         # 40 planted strict arrays of 6 = 240 members
            base = 20 + f * 45
            for r in range(base, base + 6):
                rows.append(dict(group=f"F{f}", chrom="c1", left=r - 1, ranked=True))
                gene.append(r - 1)
        E = NU.encode(rows)
        obs, _ = NU.sweep_counts(E, [1, 2, 21], [2, 3, 5])
        self.assertEqual(obs[(1, 5)], (40, 240))
        chrom_of_gene = np.zeros(2000, dtype=np.int64)
        n1, m1, H1 = NU.null_sweep(E, np.array(gene), chrom_of_gene, [1, 2, 21], [2, 3, 5], 50, 123, dr_max_hist=21)
        n2, m2, H2 = NU.null_sweep(E, np.array(gene), chrom_of_gene, [1, 2, 21], [2, 3, 5], 50, 123, dr_max_hist=21)
        for k in n1:
            self.assertTrue((n1[k] == n2[k]).all())
        self.assertTrue((H1 == H2).all())
        for cell in ((1, 3), (1, 5), (2, 3), (2, 5), (21, 5)):     # NEG cells, each alone: no replicate reaches a tenth of the planted count
            with self.subTest(cell=cell):
                self.assertLess(n1[cell].max(), 4)
        self.assertEqual(int(H1.sum(axis=1)[0]), 40 * 5)             # 5 consecutive pairs per group, every replicate
        with self.assertRaises(ValueError):
            E2 = NU.encode(rows + [dict(group="F0", chrom="c1", left=3, ranked=False)])
            NU.null_sweep(E2, np.array(gene + [0]), chrom_of_gene, [1], [2], 2, 1)


@unittest.skipUnless(os.path.isdir(os.path.join(L08, "gfcgraph")), "L08 gfcgraph not found")
class TestPlugIntoGfcgraph(unittest.TestCase):
    """the F-C03 plug (HOG.FC04.I045): build_view(View(..., locus_source='caller'), locus_caller=f) on the L08 synthetic fixture"""

    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, L08)
        import gfcgraph as G
        cls.G = G
        cls.g = G.build_file(os.path.join(L08, "fixtures", "synth", "config.json"))

    def test_rank_caller_passes_the_partition_check_and_the_gate(self):
        G, g = self.G, self.g
        f, rank_rows = R.rank_view_caller(g, 2, 2)
        vid = G.build_view(g, G.View("rank_dr2", "R1_unit", locus_source="caller"), locus_caller=f)
        G.gate(g)
        loci = G.loci_table(g, vid)
        self.assertTrue(loci)
        tab = G.view_table(g, vid, roles=("member",))
        self.assertEqual(len(tab), len({(r["copy_id"], r["group"]) for r in tab}))                 # each (copy, group) once
        L = [g.nodes[x] for x in G.view_loci(g, vid)]
        self.assertTrue(all(a["attrs"]["rule"] == "rank_first" and a["attrs"]["delta_r_max"] == 2 for a in L))
        self.assertEqual(sum(a["n_members"] for a in L), len(tab))
        ranked = [r for r in rank_rows if r["ranked"]]
        self.assertTrue(all(g.nodes[r["gene_id"]]["copy_class"] == "annotated protein-coding" and not g.nodes[r["gene_id"]]["excluded"] for r in ranked))
        self.assertLess(len(ranked), len(rank_rows))                                               # the fixture holds copies without a rank
        G.drop_view(g, vid)

    def test_same_members_as_the_baseline_view_and_a_wide_rule_never_splits_more(self):
        G, g = self.G, self.g
        base = G.build_view(g, G.View("base", "R1_unit"))
        members = sorted((r["copy_id"], r["group"]) for r in G.view_table(g, base, roles=("member",)))
        n = {}
        for d in (1, 2, 50):
            f, _ = R.rank_view_caller(g, d, 2)
            vid = G.build_view(g, G.View(f"rank_dr{d}", "R1_unit", locus_source="caller"), locus_caller=f)
            self.assertEqual(sorted((r["copy_id"], r["group"]) for r in G.view_table(g, vid, roles=("member",))), members)
            n[d] = len(G.view_loci(g, vid))
            G.drop_view(g, vid)
        self.assertGreaterEqual(n[1], n[2])
        self.assertGreaterEqual(n[2], n[50])
        G.drop_view(g, base)


if __name__ == "__main__":
    unittest.main()

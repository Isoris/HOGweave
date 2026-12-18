"""Tests of the WL12 lane-code ports of WL142 MS25 (second agent): family rank-clusters (L19), ...

Planted data with answers written by hand; no project data.
    python -B -X utf8 -m unittest tests.test_ports_wl12 -v          (from the repository root; seconds)
"""
import os
import sys
import tempfile
import unittest

sys.dont_write_bytecode = True
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
sys.path.insert(0, os.path.join(REPO, "tests"))
from test_ports import write, run, table, NOGUARD  # noqa: E402
from hogweave_modules import rankclusters as RC  # noqa: E402

# rank universe of Gar, contig c1: g1..g8 every 200 bp
GENES_BED = "".join("c1\t%d\t%d\tg%d\t0\t+\n" % (i * 200, i * 200 + 100, i + 1) for i in range(8))
# U1: a=g1, b=g2, c=g4, x = no locus of the universe (between g5 and g6), d=g8
RCAT = ("# coordinates: 0-based half-open\ncopy_id\thaplotype\trecord_id\tunit_ids\tcontig\tstart0\tend\tstrand\tsource\n"
        "Gar:a\tGar\tg1\tU1\tc1\t0\t100\t+\tlifton\nGar:b\tGar\tg2\tU1\tc1\t200\t300\t+\tlifton\nGar:c\tGar\tg4\tU1\tc1\t600\t700\t-\tbraker\n"
        "Gar:x\tGar\tx1\tU1\tc1\t950\t990\t+\trecovered\nGar:d\tGar\tg8\tU1\tc1\t1400\t1500\t+\tlifton\n")


class RankClusters(unittest.TestCase):
    def setUp(self):
        self.td = tempfile.TemporaryDirectory()
        d = self.td.name
        self.d = d
        self.genes = write(os.path.join(d, "gar_genes.bed"), GENES_BED)
        self.cat = write(os.path.join(d, "catalogue.tsv"), RCAT)
        self.known = write(os.path.join(d, "known.tsv"), "positive_id\tcopy_id\nP1\tGar:a\nP1\tGar:b\nP1\tGar:c\n")
        self.other = write(os.path.join(d, "other.tsv"), "cluster_id\tmembers\nO1\tGar:a;Gar:b;Gar:c;Gar:x\n")

    def tearDown(self):
        self.td.cleanup()

    def _run(self, out, extra=()):
        return run(["family", "rank-clusters", "--catalogue", self.cat, "--genes", "Gar=" + self.genes, "--delta-r", "1,2,3", "--min-size", "2,3",
                    "--null-replicates", "5", "--known-arrays", self.known, "--compare", self.other, "--out", out] + NOGUARD + list(extra))

    def test_runs_arrays_between_ranks(self):
        out = os.path.join(self.d, "o")
        rc, log = self._run(out)
        self.assertEqual(rc, 0, log)
        cl, _, _, com = table(os.path.join(out, "rank_clusters.tsv"))
        runs = {d: sorted(c["members"] for c in cl if c["delta_r_max"] == str(d)) for d in (1, 2, 3)}
        self.assertEqual(runs[1], sorted(["Gar:a;Gar:b", "Gar:c", "Gar:x", "Gar:d"]))
        self.assertEqual(runs[2], sorted(["Gar:a;Gar:b;Gar:c;Gar:x", "Gar:d"]))
        self.assertEqual(runs[3], ["Gar:a;Gar:b;Gar:c;Gar:x;Gar:d"])
        big = [c for c in cl if c["delta_r_max"] == "2" and c["n_members"] == "4"][0]
        self.assertEqual((big["n_between_ranks_members"], big["n_strict_arrays"], big["largest_onespacer_array"], big["strand_pattern"]), ("1", "1", "4", "++-+"))
        self.assertIn("has_between_ranks_member", big["review_flags"])
        mem, _, _, _ = table(os.path.join(out, "rank_members.tsv"))
        x = [m for m in mem if m["copy_id"] == "Gar:x" and m["delta_r_max"] == "1"][0]
        self.assertEqual((x["rank"], x["pos"]), ("", "5.5"))
        self.assertTrue(x["rank_basis"].startswith("between_ranks"))
        gaps, _, _, _ = table(os.path.join(out, "rank_gaps.tsv"))
        self.assertEqual([g["delta_r"] for g in gaps], ["1", "2", "2", "3"])
        self.assertEqual([g["bp_gap"] for g in gaps], ["100", "300", "250", "410"])
        joined = " ".join(com)
        for s in ("one haplotype", "sampling not declared", "confounders not declared", "no setting chosen", "1 between ranks", "seed"):
            self.assertIn(s, joined)

    def test_sweep_pos_crosswalk(self):
        out = os.path.join(self.d, "o")
        self.assertEqual(self._run(out)[0], 0)
        sw, _, _, _ = table(os.path.join(out, "rank_sweep.tsv"))
        got = {(r["delta_r_max"], r["min_size"]): (r["runs_all_members"], r["runs_ranked_only"]) for r in sw}
        # ranked-only members a(1) b(2) c(4) d(8): dr 1, 2, 4
        self.assertEqual(got[("1", "2")], ("1", "1"))
        self.assertEqual(got[("2", "3")], ("1", "1"))
        self.assertEqual(got[("3", "3")], ("1", "1"))
        self.assertEqual(got[("3", "2")], ("1", "1"))
        pos, _, _, _ = table(os.path.join(out, "rank_pos_recovery.tsv"))
        st = {(r["delta_r_max"], r["min_size"]): r["state"] for r in pos}
        self.assertEqual(st[("1", "2")], "partly_recovered")
        self.assertEqual(st[("1", "3")], "not_recovered")
        self.assertEqual(st[("2", "3")], "recovered_whole_with_extra_members")
        xw, _, _, _ = table(os.path.join(out, "rank_crosswalk.tsv"))
        c2 = [r for r in xw if r["delta_r_max"] == "2" and r["min_size"] == "3"]
        self.assertEqual([(r["class_rank"], r["class_other"]) for r in c2], [("identical", "identical")])
        c1 = [r for r in xw if r["delta_r_max"] == "1" and r["min_size"] == "2"]
        self.assertEqual([(r["class_rank"], r["class_other"]) for r in c1], [("inside_larger_other", "other_is_subset")])
        self.assertTrue(os.path.isfile(os.path.join(out, "rank_stratified.tsv")))

    def test_null_reproducible(self):
        o1, o2 = os.path.join(self.d, "o1"), os.path.join(self.d, "o2")
        self.assertEqual(self._run(o1)[0], 0)
        self.assertEqual(self._run(o2)[0], 0)
        a = [r["null_runs_95range"] for r in table(os.path.join(o1, "rank_sweep.tsv"))[0]]
        b = [r["null_runs_95range"] for r in table(os.path.join(o2, "rank_sweep.tsv"))[0]]
        self.assertEqual(a, b)

    def test_refusals(self):
        bad = write(os.path.join(self.d, "dup.bed"), GENES_BED + "c1\t0\t100\tg1\t0\t+\n")
        rc, log = run(["family", "rank-clusters", "--catalogue", self.cat, "--genes", "Gar=" + bad, "--out", os.path.join(self.d, "x")] + NOGUARD)
        self.assertEqual(rc, 3)
        self.assertIn("listed twice", log)
        rc, log = run(["family", "rank-clusters", "--catalogue", self.cat, "--genes", "Gar=" + self.genes, "--delta-r", "0", "--out", os.path.join(self.d, "y")] + NOGUARD)
        self.assertEqual(rc, 3)

    def test_excluded_locus_not_ranked(self):
        ex = write(os.path.join(self.d, "ex.bed"), "c1\t400\t500\n")   # g3
        rows = RC.build_rank_table(RC.read_universe(self.genes, "Gar"), excluded=[("c1", 400, 500, "m")])
        self.assertEqual([r["rank"] for r in rows], [1, 2, "", 3, 4, 5, 6, 7])
        out = os.path.join(self.d, "o")
        self.assertEqual(self._run(out, ["--exclude-intervals", ex])[0], 0)
        gaps, _, _, _ = table(os.path.join(out, "rank_gaps.tsv"))
        self.assertEqual(gaps[1]["delta_r"], "1")                         # b-c now adjacent in rank space


# two genomes Ga / Mb; contig ca of Ga is collinear with cb of Mb (anchors every 100 kb); cb2 of Mb maps to an unrelated contig cz
ANCH = "src_hap\tsrc_contig\tsrc_pos\ttgt_contig\ttgt_pos\tgene_id\n" + "".join("Ga\tca\t%d\tcb\t%d\tn%d\n" % (p, p, p) for p in range(0, 10_000_000, 100_000)) \
    + "".join("Mb\tcb2\t%d\tcz\t%d\tm%d\n" % (p, p, p) for p in range(0, 10_000_000, 100_000))
CCL = ("# coordinates: 0-based half-open\ncluster_id\tunit_id\thaplotype\tcontig\tstart0\tend\tmembers\n"
       "A1\tU1\tGa\tca\t3000000\t3050000\tGa:u1a;Ga:u1b\nB1\tU1\tMb\tcb\t3000000\t3050000\tMb:u1a;Mb:u1b\n"
       "A2\tU2\tGa\tca\t6000000\t6050000\tGa:u2a;Ga:u2b\nB2\tU2\tMb\tcb2\t5000000\t5050000\tMb:u2a;Mb:u2b\n"
       "A3\tU3\tGa\tca\t8000000\t8050000\tGa:u3a\nB3\tU3\tMb\tcb\t8000000\t8050000\tMb:u3a\n")
OGT = "copy_id\torthogroup\n" + "".join("%s\t%s\n" % kv for kv in [("Ga:u1a", "OG1"), ("Ga:u1b", "OG1"), ("Mb:u1a", "OG1"), ("Mb:u1b", "OG1"), ("Ga:u2a", "OG2"),
                                                                     ("Ga:u2b", "OG2"), ("Mb:u2a", "OG2"), ("Mb:u2b", "OG2"), ("Ga:u3a", "OG3a"), ("Mb:u3a", "OG3b")])


class Correspondence(unittest.TestCase):
    def setUp(self):
        self.td = tempfile.TemporaryDirectory()
        d = self.d = self.td.name
        self.anch = write(os.path.join(d, "anch.tsv"), ANCH)
        self.cl = write(os.path.join(d, "clusters.tsv"), CCL)
        self.og = write(os.path.join(d, "og.tsv"), OGT)

    def tearDown(self):
        self.td.cleanup()

    def _run(self, out, extra=()):
        return run(["family", "correspondence", "--clusters", self.cl, "--haplotypes", "Ga,Mb", "--anchors-b", self.anch, "--anchors-b-symmetric",
                    "--anchors-c1", self.anch, "--orthogroups", self.og, "--out", out] + NOGUARD + list(extra))

    def test_classes(self):
        out = os.path.join(self.d, "o")
        rc, log = self._run(out, ["--shuffles", "0"])
        self.assertEqual(rc, 0, log)
        pr, _, _, com = table(os.path.join(out, "correspondence_pairs.tsv"))
        cls = {(r["cluster_A"], r["cluster_B"]): r["class"] for r in pr}
        self.assertEqual(cls[("A1", "B1")], "concordant counterpart")
        self.assertEqual(cls[("A2", "B2")], "relocated candidate")
        self.assertEqual(cls[("A3", "B3")], "unresolved")
        u3 = [r for r in pr if r["cluster_A"] == "A3"][0]
        self.assertIn("members share < 0.5 orthogroups", u3["base_class"])
        self.assertEqual(u3["dependency_B_C1"], "unknown")
        joined = " ".join(com)
        for s in ("two haplotypes of one individual", "B and C1 = unknown", "no setting is chosen", "C017: not run"):
            self.assertIn(s, joined)
        cc, _, _, _ = table(os.path.join(out, "correspondence_clusters.tsv"))
        self.assertEqual({r["cluster_id"]: r["outcome"] for r in cc}["A2"], "relocated candidate")

    def test_grid_side_by_side(self):
        out = os.path.join(self.d, "o")
        self.assertEqual(self._run(out, ["--shuffles", "0", "--tol", "1000000,2000000", "--a-cut", "0.5,1.1"])[0], 0)
        st, _, _, _ = table(os.path.join(out, "correspondence_settings.tsv"))
        self.assertEqual(len(st), 4)
        nocomp = [r for r in st if "a_cut 1.1" in r["setting"]]
        self.assertTrue(all(r["concordant counterpart"] == "0" for r in nocomp))      # composition cut above 1: no consensus pair

    def test_controls(self):
        out = os.path.join(self.d, "o")
        rc, log = self._run(out, ["--shuffles", "5", "--plants", "--reloc-distances", "100000,2000000"])
        self.assertEqual(rc, 0, log)
        ct, _, _, _ = table(os.path.join(out, "correspondence_controls.tsv"))
        v = {r["cell"]: r for r in ct}
        self.assertEqual(v["NEG-shuffled_partners_within_contig_false_match"]["verdict"], "PASS")
        self.assertEqual((v["POS-relocated_other_contig"]["n"], v["POS-relocated_other_contig"]["observed"]), ("1", "1"))
        self.assertEqual(v["POS-relocated_2000kb"]["verdict"], "PASS")
        self.assertEqual(v["POS-relocated_100kb"]["verdict"], "not judged")
        self.assertEqual(v["POS-swap_identities_positions_followed"]["verdict"], "not judged")     # one concordant pair per unit: no exchange

    def test_refusals(self):
        rc, _ = run(["family", "correspondence", "--clusters", self.cl, "--haplotypes", "Ga", "--anchors-b", self.anch, "--out", os.path.join(self.d, "x")] + NOGUARD)
        self.assertEqual(rc, 3)
        rc, _ = run(["family", "correspondence", "--clusters", self.cl, "--haplotypes", "Ga,Mb", "--anchors-b", self.anch, "--dependency-b-c1", "maybe",
                     "--out", os.path.join(self.d, "y")] + NOGUARD)
        self.assertEqual(rc, 3)


def _cat_rows(rows):
    return "# coordinates: 0-based half-open\ncopy_id\thaplotype\trecord_id\tunit_ids\tcontig\tstart0\tend\tstrand\n" + "".join(
        "%s:%s\t%s\t%s\t%s\t%s\t%d\t%d\t+\n" % (h, r, h, r, u, c, s, s + 1000) for h, r, u, c, s in rows)


LPCAT = _cat_rows([("Ga", "a1", "U1", "ca", 1_000_000), ("Ga", "a2", "U1", "ca", 1_050_000), ("Ga", "a3", "U1", "ca", 1_100_000),
                   ("Mb", "b1", "U1", "cb", 5_000_000), ("Mb", "b2", "U1", "cb", 5_050_000),
                   ("Ga", "c1", "U2", "ca", 8_000_000), ("Ga", "c2", "U2", "ca", 8_010_000), ("Ga", "c3", "U2", "ca", 8_020_000),
                   ("Ga", "d1", "U3", "ca", 3_000_000), ("Ga", "d2", "U3", "ca", 3_010_000), ("Ga", "d3", "U3", "ca", 3_020_000)])
LPPAIRS = "# coordinates: 0-based half-open\n" + "\t".join(["a_copy", "b_copy", "a_contig", "a_start0", "a_end", "b_contig", "b_start0", "b_end", "supported"]) + "\n" + "".join(
    "Ga:n%d\tMb:n%d\tca\t%d\t%d\tcb\t%d\t%d\tyes\n" % (i, i, a, a + 1000, b, b + 1000) for i, (a, b) in enumerate(
        [(500_000, 4_500_000), (700_000, 4_700_000), (900_000, 4_900_000), (1_300_000, 5_300_000), (1_500_000, 5_500_000),
         (2_800_000, 7_200_000), (2_900_000, 7_100_000), (3_200_000, 6_800_000)]))


class LocusPairs(unittest.TestCase):
    def test_windows_by_hand(self):
        with tempfile.TemporaryDirectory() as d:
            cat = write(os.path.join(d, "cat.tsv"), LPCAT)
            pr = write(os.path.join(d, "pairs.tsv"), LPPAIRS)
            out = os.path.join(d, "o")
            rc, log = run(["family", "locus-pairs", "--catalogue", cat, "--haplotypes", "Ga,Mb", "--pairs", pr, "--out", out] + NOGUARD)
            self.assertEqual(rc, 0, log)
            rows, _, _, com = table(os.path.join(out, "locus_pairs.tsv"))
            by = {r["unit_id"]: r for r in rows}
            u1 = by["U1"]
            self.assertEqual((u1["Ga_contig"], u1["Ga_start0"], u1["Ga_end"]), ("ca", "850000", "1251000"))
            self.assertEqual((u1["Mb_contig"], u1["Mb_start0"], u1["Mb_end"]), ("cb", "4550000", "5451000"))
            self.assertEqual((u1["reversed"], u1["n_neighbour_pairs"], u1["Mb_copies"], u1["state"]), ("no", "3", "2", "corresponding locus found from one-to-one neighbours"))
            self.assertEqual(by["U2"]["state"], "no corresponding locus found from one-to-one neighbours")
            self.assertEqual(by["U2"]["Mb_copies"], "not assessed: no window")
            self.assertEqual(by["U3"]["reversed"], "yes")
            un, _, _, _ = table(os.path.join(out, "locus_pairs_units.tsv"))
            self.assertEqual({r["unit_id"]: r["copies_in_regions_below_minimum"] for r in un}["U1"], "2")
            self.assertIn("never from the unit's own copies", " ".join(com))


if __name__ == "__main__":
    unittest.main()

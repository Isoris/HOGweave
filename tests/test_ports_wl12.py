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


if __name__ == "__main__":
    unittest.main()

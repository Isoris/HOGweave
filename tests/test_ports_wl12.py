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


def planted_cafe(d):
    """one CAFE5 run folder, model Base; branch AB = node <5>, CD = node <6>; F2 not significant family-wide"""
    write(os.path.join(d, "Base_results.txt"), "Model Base Final Likelihood (-lnL): 100.5\nLambda: 0.002\n")
    write(os.path.join(d, "Base_family_results.txt"), "#FamilyID\tpvalue\tSignificant at 0.05\nF1\t0.01\ty\nF2\t0.5\tn\nF3\t0.001\ty\n")
    write(os.path.join(d, "Base_asr.tre"), "#nexus\nBEGIN TREES;\n  TREE F1 = ((A<1>_3:1,B<2>_4:1)<5>_3:1,(C<3>_1:1,D<4>_1:1)<6>_1:1)<7>_2;\nEND;\n")
    cols = "A<1>\tB<2>\tC<3>\tD<4>\t<5>\t<6>\t<7>"
    write(os.path.join(d, "Base_branch_probabilities.tab"), "#FamilyID\t%s\nF1\t1\t1\t1\t1\t0.001\t0.5\t1\nF3\t1\t1\t1\t1\t0.04\t0.9\t1\n" % cols)
    write(os.path.join(d, "Base_change.tab"), "FamilyID\t%s\nF1\t0\t0\t0\t0\t+2\t0\t0\nF2\t0\t0\t0\t0\t+1\t0\t0\nF3\t0\t0\t0\t0\t-1\t0\t0\n" % cols)
    write(os.path.join(d, "Base_count.tab"), "FamilyID\t%s\nF1\t3\t3\t1\t1\t3\t1\t1\nF2\t1\t1\t1\t1\t1\t1\t0\nF3\t0\t0\t1\t1\t0\t1\t1\n" % cols)
    return d


PAF = "##PAF\t%s\t%d\t%d\t%d\t+\t%s\t100000\t%d\t%d\t0\t0\t60\tAS:i:%d\tfs:i:%d\tst:i:0\n%s\tminiprot\tmRNA\t%d\t%d\t0\t+\t.\tID=x;Identity=%.4f\n"


class Comparative(unittest.TestCase):
    def test_cafe_branches(self):
        with tempfile.TemporaryDirectory() as d:
            run_dir = planted_cafe(os.path.join(d, "r1"))
            br = write(os.path.join(d, "br.tsv"), "branch\ttip\trole\nAB\tA\tfocal\nAB\tB\tfocal\nCD\tC\tNEG\nCD\tD\tNEG\n")
            out = os.path.join(d, "o")
            rc, log = run(["comparative", "cafe-branches", "--run", "r1=" + run_dir, "--run", "r2=" + run_dir, "--branches", br, "--rule-runs", "r1,r2",
                           "--rule-branch", "AB", "--out", out] + NOGUARD)
            self.assertEqual(rc, 0, log)
            fb, _, _, com = table(os.path.join(out, "cafe_family_branches.tsv"))
            q = {(r["run"], r["branch"], r["family_id"]): r for r in fb}
            # BH over every family of the run: p_eff F1 0.001, F2 1 (family P 0.5), F3 0.04 -> q 0.003, 1, 0.06
            self.assertAlmostEqual(float(q[("r1", "AB", "F1")]["branch_q"]), 0.003)
            self.assertAlmostEqual(float(q[("r1", "AB", "F3")]["branch_q"]), 0.06)
            self.assertEqual(q[("r1", "AB", "F2")]["branch_q"], "1")
            self.assertEqual(q[("r1", "AB", "F1")]["cafe_node"], "<5>")
            self.assertEqual(q[("r1", "CD", "F1")]["branch_role"], "NEG")
            sm, _, _, _ = table(os.path.join(out, "cafe_branch_summary.tsv"))
            s = {(r["run"], r["branch"]): r for r in sm}
            self.assertEqual((s[("r1", "AB")]["expansions_q"], s[("r1", "AB")]["contractions_q"], s[("r1", "AB")]["contractions_rawP"]), ("1", "0", "1"))
            ru, _, _, _ = table(os.path.join(out, "cafe_rule.tsv"))
            rr = {r["family_id"]: r for r in ru}
            self.assertEqual((rr["F1"]["supported_expansion"], rr["F3"]["supported_contraction"]), ("yes", "no"))
            self.assertIn("over EVERY family of the run", " ".join(com))

    def test_miniprot_loci(self):
        with tempfile.TemporaryDirectory() as d:
            gff = write(os.path.join(d, "g.gff"),
                        PAF % ("q1", 100, 0, 100, "t1", 100, 1100, 500, 0, "t1", 101, 1100, 0.99)
                        + PAF % ("q2", 100, 0, 90, "t1", 150, 1000, 300, 0, "t1", 151, 1000, 0.80)
                        + PAF % ("q2", 100, 0, 85, "t1", 5000, 5900, 280, 1, "t1", 5001, 5900, 0.78)
                        + PAF % ("q2", 100, 0, 30, "t2", 0, 300, 50, 0, "t2", 1, 300, 0.80))
            qt = write(os.path.join(d, "q.tsv"), "query\torthogroup\tquery_species\tprotein_id\trole\nq1\tOG1\tSx\tp1\tmember\nq2\tOG1\tSy\tp2\tmember\n")
            out = os.path.join(d, "o")
            rc, log = run(["comparative", "miniprot-loci", "--gff", "Gx=" + gff, "--queries", qt, "--genome-species", "Gx=Sx", "--out", out] + NOGUARD)
            self.assertEqual(rc, 0, log)
            c, _, _, _ = table(os.path.join(out, "miniprot_counts.tsv"))
            r = c[0]
            self.assertEqual((r["loci"], r["loci_intact"], r["annotated_loci_found"], r["new_loci"], r["new_loci_intact"], r["annotated_members"]), ("2", "1", "1", "1", "0", "1"))
            self.assertTrue(r["new_loci_overlapping_other_annotated_gene"].startswith("not assessed"))
            lo, _, _, _ = table(os.path.join(out, "miniprot_loci.tsv"))
            self.assertEqual([(x["target"], x["start0"], x["end"], x["annotated"]) for x in lo], [("t1", "100", "1100", "yes"), ("t1", "5000", "5900", "no")])


SIGNCOPIES = "# coordinates: 0-based half-open\ngroup\thaplotype\tcontig\tstart0\tend\tstep\n" + "".join("%s\t%s\t%s\t%d\t%d\t%s\n" % (g, h, c, s, s + 1000, st) for g, h, c, s, st in [
    ("G1", "A", "c1", 0, "a"), ("G1", "A", "c1", 100_000, "a"), ("G1", "A", "c1", 200_000, "a"), ("G1", "B", "b1", 0, "a"),
    ("G2", "A", "c1", 300_000, "a"), ("G2", "A", "c1", 400_000, "a"), ("G2", "B", "b1", 900_000, "a"),
    ("G3", "A", "c2", 0, "a"), ("G3", "B", "b2", 0, "a"), ("G3", "B", "b2", 100_000, "a"),
    ("G4", "A", "c3", 0, "a"), ("G4", "B", "b3", 0, "a"), ("G5", "A", "c4", 0, "a"),
    ("G4", "B", "b3", 50_000, "b")])


class SignTest(unittest.TestCase):
    def test_binomial_known_answers(self):
        from hogweave_modules import signtest as ST
        # the three printed sign tests that the lane reproduced (111 vs 65 P = 0.00065; 138 vs 107 P = 0.055; 150 vs 175 P = 0.18)
        self.assertAlmostEqual(ST.binom_p(111, 176), 0.00065, delta=0.00001)
        self.assertAlmostEqual(ST.binom_p(138, 245), 0.055, delta=0.001)
        self.assertAlmostEqual(ST.binom_p(150, 325), 0.18, delta=0.005)

    def test_planted_loci_flip_loco(self):
        with tempfile.TemporaryDirectory() as d:
            cp = write(os.path.join(d, "c.tsv"), SIGNCOPIES)
            out = os.path.join(d, "o")
            rc, log = run(["family", "sign-test", "--copies", cp, "--haplotypes", "A,B", "--group-col", "group", "--step-col", "step", "--step-order", "a,b",
                           "--cumulative", "--out", out] + NOGUARD)
            self.assertEqual(rc, 0, log)
            rows, _, _, com = table(os.path.join(out, "sign_tests.tsv"))
            a = rows[0]
            self.assertEqual((a["shared_groups"], a["groups_only_in_one_genome"], a["equal_groups"], a["groups_A_more"], a["groups_B_more"]), ("4", "1", "1", "2", "1"))
            self.assertEqual((a["joined_loci"], a["loci_A_more"], a["loci_B_more"], a["P_groups"], a["P_loci"]), ("2", "1", "1", "1", "1"))
            self.assertEqual((a["P_flip_loci"], a["flip_method"]), ("1", "exact"))
            self.assertEqual((a["LOCO_groups_P_min"], a["LOCO_groups_P_min_contig"], a["LOCO_groups_P_max_contig"]), ("0.5", "c2", "c1"))
            b = rows[1]                                           # step b adds one B copy of G4: G4 becomes B more
            self.assertEqual((b["equal_groups"], b["groups_B_more"]), ("0", "2"))
            self.assertIn("dependent, not independent", " ".join(com))


ARCHCAT = _cat_rows([("Ga", "a", "U1", "c1", 0), ("Ga", "b", "U1", "c1", 2000), ("Ga", "c", "U1", "c1", 4000),
                     ("Mb", "a", "U1", "d1", 0), ("Mb", "b", "U1", "d1", 2000), ("Mb", "c", "U1", "d1", 4000)]).replace("c1\t4000\t5000\t+", "c1\t4000\t5000\t-").replace("d1\t4000\t5000\t+", "d1\t4000\t5000\t-")


class Arch(unittest.TestCase):
    def test_classes_chaining(self):
        from hogweave_modules import archcompare as AX
        I = {("a", "b"): 0.95, ("b", "c"): 0.95, ("a", "c"): 0.6}
        I.update({(y, x): v for (x, y), v in list(I.items())})
        C = {k: 1.0 for k in I}
        lab, rows, aud = AX.classes(["a", "b", "c", "d"], I, C, {"a", "b", "c"}, 0.9, 0.5)
        self.assertEqual((lab["a"], lab["b"], lab["c"], lab["d"]), ("A", "A", "B", "uA"))
        self.assertEqual((aud["n_classes_complete"], aud["n_classes_single_linkage"], aud["single_linkage_classes_with_failing_pair"]), (2, 1, 1))
        lab, _, _ = AX.classes(["a", "b", "c"], I, C, {"a", "b", "c"}, 0.5, 0.5)
        self.assertEqual(len(set(lab.values())), 1)

    def test_compare_paths_by_hand(self):
        from hogweave_modules import archcompare as AX
        r = AX.compare_paths(["A+", "A+", "B-"], ["B+", "A-", "A-"])
        self.assertEqual((r["orientation_used"], r["d_signed"], r["correspondence_state"]), ("reversed", 0.0, "unique"))
        r = AX.compare_paths(["A+", "B+"], ["A+", "B+", "B+"])
        self.assertAlmostEqual(r["d_signed"], 1 / 3)
        self.assertAlmostEqual(r["part_copy_number"], 1 / 3)
        self.assertAlmostEqual(r["part_class_turnover"] + r["part_reordering"] + r["part_orientation"], 0.0)
        self.assertEqual(r["correspondence_state"], "alternates (2 co-optimal alignments)")
        r = AX.compare_paths(["A+", "B+"], ["A+", "B-"])
        self.assertAlmostEqual(r["part_orientation"], 0.5)

    def test_cli_chain(self):
        with tempfile.TemporaryDirectory() as d:
            cat = write(os.path.join(d, "cat.tsv"), ARCHCAT)
            A, B = ["Ga:a", "Ga:b", "Mb:a", "Mb:b"], ["Ga:c", "Mb:c"]
            sim = "copy_a\tcopy_b\tidentity\tcoverage\n" + "".join("%s\t%s\t1\t1\n" % (x, x) for x in A + B)
            sim += "".join("%s\t%s\t0.95\t1\n" % (x, y) for grp in (A, B) for i, x in enumerate(grp) for y in grp[i + 1:])
            sim += "".join("%s\t%s\t0.3\t1\n" % (x, y) for x in A for y in B)
            sp = write(os.path.join(d, "sim.tsv"), sim)
            o1 = os.path.join(d, "ac")
            rc, log = run(["family", "arch-classes", "--catalogue", cat, "--similarity", sp, "--identity", "0.9", "--out", o1] + NOGUARD)
            self.assertEqual(rc, 0, log)
            cl = write(os.path.join(d, "cl.tsv"), "cluster_id\tunit_id\tmembers\nCA\tU1\tGa:a;Ga:b;Ga:c\nCB\tU1\tMb:a;Mb:b;Mb:c\n")
            pr = write(os.path.join(d, "pairs.tsv"), "cluster_A\tcluster_B\tclass\nCA\tCB\tconcordant counterpart\n")
            o2 = os.path.join(d, "ax")
            rc, log = run(["family", "arch-compare", "--clusters", cl, "--catalogue", cat, "--classes", os.path.join(o1, "arch_classes.tsv"), "--identity", "0.9",
                           "--pairs", pr, "--pair-filter", "class=concordant counterpart", "--out", o2] + NOGUARD)
            self.assertEqual(rc, 0, log)
            rows, _, _, _ = table(os.path.join(o2, "arch_compare.tsv"))
            self.assertEqual((rows[0]["path_A"], rows[0]["path_B"], rows[0]["d_signed"], rows[0]["orientation_used"]), ("A+ A+ B-", "A+ A+ B-", "0", "as given"))


TW_TREES = ("tree_id\tnewick\nt1\t((a1:1,a2:1,b1:1):1,(c1:1,d1:1):1);\nt2\t((a1:1,c1:1):1,(b1:1,d1:1):1,a2:1);\nt3\t(a1,a2,b1,c1,d1);\n"
            "t4\t((a1:1,b1:1)0.5:1,(c1:1,d1:1)0.5:1,a2:1);\n")
TW_TIPS = "tip\tgroup\na1\tA\na2\tA\nb1\tB\nc1\tC\nd1\tD\n"
CM_LEAVES = "leaf_id\tspecies\tcopy_id\nL1\tS1\tS1:a\nL2\tS2\tS2:a\nL3\tS1\tS1:b\nL4\tS2\tS2:b\nL5\tS3\tS3:x\n"
CM_ML = "((L1:1,L2:1):1,(L3:1,L4:1):1,L5:3);"
CM_DISC = "((L1:1,L3:1):1,(L2:1,L4:1):1,L5:3);"


class SubsetTrees(unittest.TestCase):
    def test_weights_by_hand(self):
        from hogweave_modules import subsettrees as ST
        g = {"A": ["a1", "a2"], "B": ["b1"], "C": ["c1"], "D": ["d1"]}
        AB, AC = frozenset([frozenset("AB")]), frozenset([frozenset("AC")])
        self.assertEqual(ST.weights("((a1,a2,b1),(c1,d1));", g)["weights"][AB], 1.0)
        self.assertEqual(ST.weights("((a1,c1),(b1,d1),a2);", g)["weights"][AC], 1.0)
        self.assertEqual(ST.weights("(a1,a2,b1,c1,d1);", g)["unresolved"], 1.0)
        w = ST.weights("((a1,b1)0.5,(c1,d1)0.5,a2);", g, 0.9)
        self.assertEqual((w["unresolved"], w["weights"][AB]), (1.0, 0.0))
        self.assertEqual(ST.weights("((a1,b1),c1);", g)["state"], "group missing")
        self.assertEqual(len(ST.all_topologies(list("ABCDE"))), 15)

    def test_topo_cli(self):
        with tempfile.TemporaryDirectory() as d:
            tr = write(os.path.join(d, "t.tsv"), TW_TREES)
            tp = write(os.path.join(d, "tips.tsv"), TW_TIPS)
            ps = write(os.path.join(d, "pos.tsv"), "# coordinates: 0-based half-open\ntree_id\tcontig\tstart0\tend\nt1\tc1\t0\t10\nt4\tc1\t20\t30\nt2\tc1\t500\t510\nt3\tc2\t0\t10\n")
            bd = write(os.path.join(d, "r.bed"), "c1\t0\t100\n")
            o = os.path.join(d, "tw")
            rc, log = run(["comparative", "topo-weights", "--trees", tr, "--tip-groups", tp, "--groups", "A,B,C,D", "--min-support", "none,0.9", "--reference", "A,B",
                           "--positions", ps, "--regions", bd, "--permutations", "99", "--bootstrap", "50", "--neg-control", "--out", o] + NOGUARD)
            self.assertEqual(rc, 0, log)
            rows, _, _, _ = table(os.path.join(o, "topo_weights_summary.tsv"))
            r = [x for x in rows if x["min_support"] == "none" and x["region_class"] == "all" and x["topology"] == "(A,B)"][0]
            self.assertEqual((r["weight_sum"], r["share_of_resolved"], r["unresolved_weight_sum"]), ("2", "0.6667", "1"))
            io_, _, _, _ = table(os.path.join(o, "topo_weights_inside_outside.tsv"))
            self.assertEqual((io_[0]["trees_inside"], io_[0]["difference"]), ("2", "1"))
            self.assertEqual((io_[0]["steps"], io_[0]["P_two_sided"]), ("4", "0.5"))        # weights 1 1 0 0 along the genome: steps 0 and 2 of 4 are as far from 0
            self.assertTrue(os.path.exists(os.path.join(o, "topo_weights_controls.tsv")))

    def test_shift_test(self):
        import random
        from hogweave_modules import subsettrees as ST
        rng = random.Random(4)
        for _ in range(200):                                                    # equal to all shifts written out
            n = rng.randint(2, 40)
            y, m = [round(rng.random(), 1) for _ in range(n)], [rng.random() < .4 for _ in range(n)]
            r = ST.shift_test(y, m)
            if not 0 < sum(m) < n:
                self.assertIsNone(r)
                continue
            f = lambda z: sum(v for v, k in zip(z, m) if k) / sum(m) - sum(v for v, k in zip(z, m) if not k) / (n - sum(m))  # noqa: E731
            self.assertAlmostEqual(r["P"], sum(abs(f(y[k:] + y[:k])) >= abs(f(y)) - 1e-9 for k in range(n)) / n)
        few = 0                                                                 # NEG: stretches of 10 like trees, nothing planted
        for _ in range(400):
            y = [v for _ in range(24) for v in [float(rng.random() < .4)] * 10]
            k = rng.randint(0, 200)
            few += ST.shift_test(y, [k <= i < k + 40 for i in range(240)])["P"] <= .05
        self.assertLess(few, 34)                                                # 5 % of 400 = 20, + 3 SD
        self.assertLess(ST.shift_test([1.] * 40 + [float(i % 3 == 0) for i in range(200)], [i < 40 for i in range(240)])["P"], .05)      # POS

    def test_comembership_cli(self):
        with tempfile.TemporaryDirectory() as d:
            lm = write(os.path.join(d, "leaves.tsv"), CM_LEAVES)
            st = write(os.path.join(d, "sp.nwk"), "((S1,S2)N1,S3)N0;\n")
            ml = write(os.path.join(d, "ml.nwk"), CM_ML + "\n")
            rp = write(os.path.join(d, "reps.nwk"), "\n".join([CM_ML, CM_ML, CM_DISC]) + "\n")
            o = os.path.join(d, "cm")
            rc, log = run(["family", "comembership", "--ml-tree", ml, "--replicates", rp, "--leaf-map", lm, "--species-tree", st, "--levels", "N1",
                           "--focus-species", "S1,S2", "--controls", "--pos-repeats", "3", "--neg-trees", "3", "--out", o] + NOGUARD)
            self.assertEqual(rc, 0, log)
            pr, _, _, _ = table(os.path.join(o, "comembership_pairs.tsv"))
            sh = {(r["copy_a"], r["copy_b"]): r["share_same_group"] for r in pr}
            self.assertEqual(sh[("S1:a", "S2:a")], "0.6667")
            self.assertNotIn(("S1:a", "S1:b"), sh)
            pc, _, _, _ = table(os.path.join(o, "comembership_per_copy.tsv"))
            c = [r for r in pc if r["copy_id"] == "S1:a"][0]
            self.assertEqual((c["ml_group_focus_members"], c["share_same_group_as_ML"], c["share_unresolved_by_root"]), ("S1:a;S2:a", "0.6667", "0.3333"))
            ct, _, _, _ = table(os.path.join(o, "comembership_controls.tsv"))
            self.assertTrue(ct[0]["judged"].startswith("PASS"), ct)



def _paf(q, qlen, qs, qe, t, ts, te, ident, fs=0, st=0, AS=100):
    return ("##PAF\t%s\t%d\t%d\t%d\t+\t%s\t100000\t%d\t%d\t0\t0\t0\tAS:i:%d\tfs:i:%d\tst:i:%d\n"
            "%s\tminiprot\tmRNA\t%d\t%d\t%d\t+\t.\tID=x;Rank=1;Identity=%.4f;Target=%s 1 %d\n" % (q, qlen, qs, qe, t, ts, te, AS, fs, st, t, ts + 1, te, AS, ident, q, qlen))


SUB_GFF = (_paf("qA1", 100, 0, 100, "t1", 1000, 2000, 1.0, AS=500) + _paf("qB1", 100, 5, 95, "t1", 1000, 2000, 0.8) + _paf("qA2", 100, 0, 100, "t1", 3000, 4000, 0.99, AS=500)
           + _paf("qC1", 100, 5, 95, "t1", 1000, 4000, 0.7, AS=50) + _paf("qB1", 100, 0, 95, "t1", 6000, 7000, 0.8, fs=1) + _paf("qC1", 100, 5, 95, "t1", 6000, 7000, 0.75, st=1)
           + _paf("qB1", 100, 0, 60, "t1", 9000, 9500, 0.8) + _paf("P1", 100, 0, 100, "t2", 100, 200, 1.0))
SUB_Q = ("query\torthogroup\tquery_species\tprotein_id\trole\nqA1\tOG1\tSpA\tA1\tmember\nqA2\tOG1\tSpA\tA2\tmember\nqB1\tOG1\tSpB\tB1\tmember\n"
         "qC1\tOG1\tSpC\tC1\tmember\nP1\tOGP\tSpB\tP1\tposctl\nN1\tOGN\tSpB\tN1\tnegctl\n")
ANC_GFF = "".join("t1\tminiprot\tmRNA\t%d\t%d\t90\t+\t.\tID=%s;Rank=1;Identity=0.9;Target=%s 1 50\n" % (s + 1, s + 100, q, q)
                  for q, s in (("a1", 1000), ("a2", 2000), ("b1", 6000), ("b2", 6900)))


class SubLoci(unittest.TestCase):
    def test_subloci_classes_records_anchors(self):
        with tempfile.TemporaryDirectory() as d:
            g = write(os.path.join(d, "g1.gff"), SUB_GFF)
            q = write(os.path.join(d, "q.tsv"), SUB_Q)
            o = os.path.join(d, "sub")
            rc, log = run(["comparative", "miniprot-subloci", "--gff", "G1=" + g, "--queries", q, "--genome-species", "G1=SpA", "--out", o] + NOGUARD)
            self.assertEqual(rc, 0, log)
            rows, _, _, _ = table(os.path.join(o, "miniprot_reconciled_counts.tsv"))
            r = rows[0]
            self.assertEqual((r["merged_loci"], r["subloci"], r["matched_records"], r["verdict"]), ("3", "4", "2", "annotation undercount"))
            self.assertEqual((r["class_intact"], r["class_pseudogenic"], r["class_partial"], r["class_unresolved"]), ("2", "1", "1", "0"))
            sl, _, _, _ = table(os.path.join(o, "miniprot_subloci.tsv"))
            first = [x for x in sl if x["start0"] == "1000"][0]
            self.assertEqual((first["end"], first["annotated_record"], first["spanning_hits_attached"]), ("2000", "A1", "1"))
            ct, _, _, _ = table(os.path.join(o, "miniprot_controls.tsv"))
            c = {x["role"]: x for x in ct}
            self.assertEqual((c["posctl"]["exactly_one_locus"], c["posctl"]["intact_proteins"], c["negctl"]["with_locus"]), ("1", "1", "0"))
            ag = write(os.path.join(d, "anc.gff"), ANC_GFF)
            at = write(os.path.join(d, "anc.tsv"), "query\tlocus_class\na1\td1\na2\td1\nb1\td2\nb2\td2\n")
            o2 = os.path.join(d, "anc")
            rc, log = run(["comparative", "anchor-loci", "--loci", os.path.join(o, "miniprot_subloci.tsv"), "--anchors", at, "--anchor-gff", "G1=" + ag,
                           "--window", "2500", "--out", o2] + NOGUARD)
            self.assertEqual(rc, 0, log)
            al, _, _, _ = table(os.path.join(o2, "anchor_locus_classes.tsv"))
            self.assertEqual([x["locus_class"] for x in sorted(al, key=lambda x: int(x["start0"]))], ["d1", "d1", "d2", "unassigned"])



class DupModes(unittest.TestCase):
    def test_one_pair_per_mode(self):
        with tempfile.TemporaryDirectory() as d:
            gl = "# coordinates: 0-based half-open\ngene_id\tcontig\tstart0\tend\tintrons\tcds_len\n"
            for c in ("c1", "c2"):
                for i in range(12):
                    gl += "%s_g%d\t%s\t%d\t%d\t3\t900\n" % (c, i, c, i * 1000, i * 1000 + 500)
            gl += "c3_g0\tc3\t0\t500\t0\t900\nc3_g1\tc3\t1000\t1500\t3\t900\n"
            g = write(os.path.join(d, "genes.tsv"), gl)
            pr = "gene_a\tgene_b\tweight\tdS\n" + "".join("c1_g%d\tc2_g%d\t100\t2.0\n" % (i, i) for i in range(6))
            pr += "c1_g8\tc1_g9\t90\t0.05\nc1_g8\tc1_g11\t80\t0.3\nc1_g7\tc3_g0\t70\t0.4\nc1_g10\tc3_g1\t60\t\n"
            p = write(os.path.join(d, "pairs.tsv"), pr)
            og = write(os.path.join(d, "og_genes.tsv"), "# coordinates: 0-based half-open\ngene_id\tcontig\tstart0\tend\n" + "".join("o_g%d\to1\t%d\t%d\n" % (i, i * 1000, i * 1000 + 500) for i in range(8)))
            op = write(os.path.join(d, "og_pairs.tsv"), "gene_a\tgene_b\n" + "".join("c1_g%d\to_g%d\n" % (i, i) for i in range(8)))
            o = os.path.join(d, "dm")
            rc, log = run(["family", "dup-modes", "--genes", g, "--pairs", p, "--outgroup", "O=" + op, "--outgroup-genes", "O=" + og, "--split-ds", "0.13",
                           "--null-reps", "2", "--sweep", "prox=1;min_anchors=8", "--out", o] + NOGUARD)
            self.assertEqual(rc, 0, log)
            gr, _, _, _ = table(os.path.join(o, "dup_mode_genes.tsv"))
            m = {r["gene_id"]: (r["mode"], r["sub_mode"], r["is_transposed_copy"]) for r in gr}
            self.assertEqual(m["c1_g0"], ("collinear", "old collinear", "no"))
            self.assertEqual((m["c1_g8"][0], m["c1_g9"][0], m["c1_g11"][0]), ("tandem", "tandem", "proximal"))
            self.assertEqual(m["c3_g0"], ("transposed", "retro (intronless copy)", "yes"))
            self.assertEqual((m["c1_g7"][0], m["c1_g10"][0], m["c3_g1"][0], m["c1_g6"][0]), ("transposed", "dispersed", "dispersed", "single-copy (no paralog pair)"))
            sw, _, _, _ = table(os.path.join(o, "dup_mode_sweep.tsv"))
            s = {r["setting"]: r for r in sw}
            self.assertEqual((s["DEFAULT"]["genes_collinear"], s["prox=1"]["genes_proximal"], s["min_anchors=8"]["genes_collinear"]), ("12", "0", "0"))
            pr2, _, _, _ = table(os.path.join(o, "dup_mode_pairs.tsv"))
            t = [r for r in pr2 if r["mode"] == "tandem"][0]
            self.assertEqual(t["age"], "younger than reference")
            self.assertTrue(os.path.exists(os.path.join(o, "dup_mode_null.tsv")))



class LocusOutcomes(unittest.TestCase):
    def test_rule_by_hand(self):
        from hogweave_modules import locusoutcomes as LO
        eq = LO.eqf("tol", 0.2)
        self.assertEqual(LO.outcome(3, 3, 1, 1, eq, "G", "M"), ("SIMILAR", ""))
        self.assertEqual(LO.outcome(4, 1, 1, 1, eq, "G", "M"), ("G_LINEAGE_GAIN", "EXPANDED"))
        self.assertEqual(LO.outcome(2, 0, 2, 2, eq, "G", "M"), ("M_LINEAGE_LOSS", "LOST"))
        self.assertEqual(LO.outcome(5, 1, 5, 1, eq, "G", "M"), ("BETWEEN_CLADES_UNPOLARISED", ""))
        self.assertEqual(LO.outcome(4, 1, None, 1, eq, "G", "M"), ("UNRESOLVED", ""))
        self.assertEqual(LO.outcome(5, 2, 0, 9, eq, "G", "M"), ("UNRESOLVED", ""))
        with tempfile.TemporaryDirectory() as d:
            c = write(os.path.join(d, "c.tsv"), "locus_id\tgenome\tcopies\nL1\tG\t11\nL1\tM\t10\nL1\tA\t10\nL1\tF\t10\nL2\tG\t3\nL2\tM\t1\nL2\tA\tnot placed\nL2\tF\t1\n")
            o = os.path.join(d, "lo")
            rc, log = run(["comparative", "locus-outcomes", "--counts", c, "--focal", "G,M", "--sister", "G=A", "--sister", "M=F", "--out", o] + NOGUARD)
            self.assertEqual(rc, 0, log)
            rows, _, _, _ = table(os.path.join(o, "locus_outcomes.tsv"))
            r = {x["locus_id"]: x for x in rows}
            self.assertEqual((r["L1"]["outcome"], r["L1"]["outcome_exact"], r["L1"]["stable_over_tolerances"]), ("SIMILAR", "G_LINEAGE_GAIN", "no"))
            self.assertEqual((r["L2"]["outcome"], r["L2"]["copies_A"]), ("UNRESOLVED", "not placed"))



class EqualAnchorHits(unittest.TestCase):
    def test_line_order_never_picks_the_hit(self):
        """two Rank=1 hits of one query with the same score: higher identity, then the first place"""
        import tempfile
        from hogweave_modules import subloci as SL
        L = ["c%d\tminiprot\tmRNA\t%d\t%d\t50\t+\t.\tID=m%d;Rank=1;Identity=%s;Target=q1 1 100\n" % x for x in ((2, 11, 90, 1, "0.90"), (1, 501, 590, 2, "0.90"), (1, 101, 190, 3, "0.90"), (3, 1, 90, 4, "0.80"))]
        got = set()
        with tempfile.TemporaryDirectory() as d:
            for k in range(4):
                p = os.path.join(d, "a%d.gff" % k)
                with open(p, "w", encoding="utf-8") as f:
                    f.write("".join(L[k:] + L[:k]))
                got.add(SL.best_anchor_hits(p, 0.5)["q1"])
        self.assertEqual(got, {(50.0, "c1", 100, 190, 0.9)})


class EqualRows(unittest.TestCase):
    def test_points_and_loci(self):
        """POS: one source position with two targets, and two queries with one score: the order of the lines decides nothing"""
        from hogweave_modules import correspondence as CO
        rows = [("c1", 100, "t2", 900), ("c1", 100, "t1", 500), ("c1", 50, "t1", 450)]
        self.assertEqual(CO.Points(rows).by, CO.Points(rows[::-1]).by)
        hit = [PAF % ("q%d" % k, 100, 0, 100, "t1", 100, 1100, 500, 0, "t1", 101, 1100, 0.99) for k in (2, 1)]
        got = []
        for lines in (hit, hit[::-1]):
            with tempfile.TemporaryDirectory() as d:
                qt = write(os.path.join(d, "q.tsv"), "query\torthogroup\tquery_species\tprotein_id\trole\nq1\tOG1\tSy\tp1\tmember\nq2\tOG1\tSy\tp2\tmember\n")
                rc, log = run(["comparative", "miniprot-loci", "--gff", "Gx=" + write(os.path.join(d, "g.gff"), "".join(lines)), "--queries", qt, "--genome-species", "Gx=Sy", "--out", os.path.join(d, "o")] + NOGUARD)
                self.assertEqual(rc, 0, log)
                got.append([x["best_query"] for x in table(os.path.join(d, "o", "miniprot_loci.tsv"))[0]])
        self.assertEqual(got, [["q1"], ["q1"]])


if __name__ == "__main__":
    unittest.main()

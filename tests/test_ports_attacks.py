"""Planted wrong inputs of the WL142 MS25 ports (from the independent check of 18 Dec 2026): each must be refused by name or read 'not assessed',
never give a number, a class or a silent rc 0. Planted data only; no project data.
    python -B -X utf8 -m unittest tests.test_ports_attacks -v          (from the repository root; seconds)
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
import test_ports_wl12 as W  # noqa: E402
from hogweave_modules import portcommon as PC  # noqa: E402


class Base(unittest.TestCase):
    def setUp(self):
        self.td = tempfile.TemporaryDirectory()
        self.d = self.td.name
        self.n = 0

    def tearDown(self):
        self.td.cleanup()

    def w(self, text, ext=".tsv"):
        self.n += 1
        return write(os.path.join(self.d, "f%03d%s" % (self.n, ext)), text)

    def go(self, argv):
        self.n += 1
        self.o = os.path.join(self.d, "o%03d" % self.n)
        return run(argv + ["--out", self.o] + NOGUARD)

    def ok(self, argv):
        rc, log = self.go(argv)
        self.assertEqual(rc, 0, log)
        return log

    def refused(self, argv, *names):
        rc, log = self.go(argv)
        self.assertEqual(rc, 3, log)
        for x in names:
            self.assertIn(x, log)

    def t(self, name):
        return table(os.path.join(self.o, name))[0]

    def head(self, name):
        return " ".join(table(os.path.join(self.o, name))[3])


class Rules(unittest.TestCase):
    def test_shared_rules(self):
        for s in ("", "-", "not assessed", "unresolved: two roots", "Unassigned", "ungrouped", "NA", "nan", None):
            self.assertTrue(PC.no_group(s), s)
        for s in ("OG1", "U1", "HOG:N1.5", "nano", "Notch"):
            self.assertFalse(PC.no_group(s), s)
        self.assertIsNone(PC.number("nan", "x"))
        self.assertIsNone(PC.number("", "x"))
        self.assertEqual(PC.number("3.0", "x", 0, None, True), 3)
        for bad in (("95", 0, 1, False), ("-1", 0, None, True), ("2.5", 0, None, True), ("abc", None, None, False)):
            self.assertRaises(PC.PortError, PC.number, bad[0], "x", *bad[1:])
        self.assertRaises(PC.PortError, PC.parse_hap_paths, ["A=x", "A=y"], "--genes")
        self.assertRaises(PC.PortError, PC.parse_pairs, ["A=x", "A=y"], "--sister")


class Family(Base):
    def test_rank_clusters(self):
        g, cat = self.w(W.GENES_BED, ".bed"), self.w(W.RCAT)
        a = ["family", "rank-clusters", "--catalogue", cat, "--genes", "Gar=" + g, "--delta-r", "2", "--min-size", "2", "--null-replicates", "0"]
        self.refused(["family", "rank-clusters", "--catalogue", self.w(W.RCAT + "Gar:a2\tGar\tg1\tU1\tc1\t0\t100\t+\tlifton\n"), "--genes", "Gar=" + g], "record_id", "g1")
        z = self.w(W.RCAT + "Gar:z\tGar\tz9\tU1\tcZ\t0\t100\t+\tlifton\nGar:y\tGar\ty9\tnot assessed\tc1\t300\t310\t+\tlifton\n")
        self.refused(["family", "rank-clusters", "--catalogue", z, "--genes", "Gar=" + g], "unknown contig", "cZ", "Gar:z")
        self.ok(["family", "rank-clusters", "--catalogue", z, "--genes", "Gar=" + g, "--null-replicates", "0", "--skip-contigs-without-genes"])
        self.assertEqual({r["unit_id"] for r in self.t("rank_clusters.tsv")}, {"U1"})
        self.assertEqual(sorted(r["key"] for r in self.t("rank_dropped_rows.tsv")), ["Gar:y", "Gar:z"])
        self.ok(a + ["--known-arrays", self.w("positive_id\tcopy_id\nP1\tGar:a\nP1\tGar:ZZZ\n")])
        p = self.t("rank_pos_recovery.tsv")[0]
        self.assertTrue(p["state"].startswith("not assessed"))
        self.assertEqual((p["copies_not_called"], p["positives_in_clusters"]), ("Gar:ZZZ", ""))

    def test_correspondence(self):
        an, cl, og = self.w(W.ANCH), self.w(W.CCL), self.w(W.OGT)

        def a(cl=cl, an=an, og=og):
            return ["family", "correspondence", "--clusters", cl, "--haplotypes", "Ga,Mb", "--anchors-b", an, "--anchors-b-symmetric", "--anchors-c1", an, "--shuffles", "0"] + (
                ["--orthogroups", og] if og else [])
        self.ok(a(og=""))
        pr = {r["cluster_A"]: r for r in self.t("correspondence_pairs.tsv")}
        self.assertTrue(pr["A1"]["A_support"].startswith("not assessed"))
        self.assertIn("orthology not assessed", pr["A1"]["base_class"])
        self.assertNotIn("<", pr["A1"]["base_class"])
        self.assertTrue(pr["A1"]["C2_support"].startswith("not assessed"))
        self.ok(a(og=self.w("copy_id\torthogroup\nGa:u1a\tOG1\nMb:u1a\tOG1\nMb:u1b\tunassigned\nGa:u3a\tOG3\n")))
        pr = {r["cluster_A"]: r for r in self.t("correspondence_pairs.tsv")}
        self.assertEqual((pr["A1"]["A_members_A_without_orthogroup"], pr["A1"]["A_members_B_without_orthogroup"], pr["A1"]["A_support"]), ("1", "1", "yes"))
        self.assertTrue(pr["A3"]["A_support"].startswith("not assessed"))        # one side without any orthogroup: not "below the cut"
        self.refused(a(an=self.w(W.ANCH.split("\n")[0] + "\n")), "anchor table has no row")
        self.refused(a(an=self.w(W.ANCH + "Gx\tca\t5\tcb\t5\tn\n")), "unknown haplotype", "Gx")
        self.refused(a(og=self.w(W.OGT + "Ga:u1a\tOG9\n")), "listed twice", "Ga:u1a")
        self.refused(a(cl=self.w(W.CCL + "A9\tU1\tGa\tca\t9000000\t9050000\tGa:u1a\n")), "listed twice", "U1 / Ga:u1a")

    def test_sign_test(self):
        def a(text, haps="A,B", extra=()):
            return ["family", "sign-test", "--copies", self.w(text), "--haplotypes", haps, "--group-col", "group"] + list(extra)
        row = "%s\t%s\tc9\t%d\t%d\ta\n"
        self.ok(a(W.SIGNCOPIES))
        ref = self.t("sign_tests.tsv")[0]
        self.ok(a(W.SIGNCOPIES + "".join(row % (g, h, i * 100, i * 100 + 50) for i, (g, h) in enumerate([("-", "A"), ("-", "A"), ("-", "B"), ("ungrouped", "A"), ("ungrouped", "A"), ("ungrouped", "B"), ("nan", "A")]))))
        self.assertEqual(self.t("sign_tests.tsv")[0], ref)
        self.assertEqual(len(self.t("sign_test_dropped_rows.tsv")), 7)
        self.assertIn("rows left out of the inputs: 7", self.head("sign_tests.tsv"))
        self.refused(a(W.SIGNCOPIES + W.SIGNCOPIES.split("\n")[2] + "\n"), "copy listed twice", "G1")
        self.refused(a(W.SIGNCOPIES, "A,Bx"), "unknown haplotype", "Bx")
        self.refused(a("\n".join(W.SIGNCOPIES.split("\n")[:2]) + "\n"), "has no row")
        self.refused(a(W.SIGNCOPIES, extra=["--draws", "0"]), "--draws")

    def _sim(self, pairs, self_rows=("Ga:a", "Ga:b", "Ga:c", "Mb:a", "Mb:b", "Mb:c")):
        return self.w("copy_a\tcopy_b\tidentity\tcoverage\n" + "".join("%s\t%s\t1\t1\n" % (x, x) for x in self_rows) + "".join("%s\t%s\t%s\t1\n" % p for p in pairs))

    def test_arch_classes(self):
        cat = self.w(W.ARCHCAT)

        def a(sim, *extra):
            return ["family", "arch-classes", "--catalogue", cat, "--similarity", sim, "--identity", "0.9"] + list(extra)
        sim = self._sim([("Ga:a", "Ga:b", "0.95"), ("Mb:a", "Mb:b", "nan")])
        self.ok(a(sim))
        r = {x["copy_id"]: x for x in self.t("arch_classes.tsv")}
        self.assertEqual((r["Ga:a"]["class_label"], r["Ga:b"]["class_label"], r["Ga:a"]["pairs_not_compared"]), ("A", "A", "4"))
        for c in ("Ga:c", "Mb:a", "Mb:b"):
            self.assertTrue(r[c]["class_label"].startswith("not assessed"), r[c])
        au = self.t("arch_classes_audit.tsv")[0]
        self.assertEqual((au["n_classes_complete"], au["n_copies_not_compared"]), ("1", "4"))
        self.ok(a(sim, "--absent-pairs", "no-hit"))                      # declared all-against-all search: the lane's reading
        au = self.t("arch_classes_audit.tsv")[0]
        self.assertEqual((au["n_classes_complete"], au["n_copies_not_compared"]), ("3", "2"))     # Mb:a / Mb:b: a blank row stays not assessed
        self.ok(a(self._sim([("Ga:a", "Ga:b", "0.95")], ())))
        self.assertTrue({x["copy_id"]: x for x in self.t("arch_classes.tsv")}["Ga:c"]["class_label"].startswith("not assessed"))
        self.refused(a(self._sim([("Ga:a", "Ga:b", "95")])), "percent", "Ga:a / Ga:b")
        self.refused(a(self._sim([], ())), "has no row")
        self.refused(a(self._sim([("Ga:a", "Ga:b", "0.95"), ("Ga:a", "Ga:b", "0.5")])), "listed twice")

    def test_arch_compare(self):
        cat = self.w(W.ARCHCAT)
        hd = "unit_id\tcopy_id\tclass_label\tidentity_cutoff\tcoverage_cutoff\tflags\n"
        cls = hd + "".join("U1\t%s:%s\t%s\t0.9\t0.5\t\n" % (h, c, l) for h in ("Ga", "Mb") for c, l in (("a", "A"), ("b", "A"), ("c", "B")))
        cl = "cluster_id\tunit_id\tmembers\nCA\tU1\tGa:a;Ga:b;Ga:c\nCB\tU1\tMb:a;Mb:b;Mb:c\nCE\tU1\t\n"
        pr = "cluster_A\tcluster_B\nCA\tCB\nCA\tCE\n"

        def a(cat=cat, cls=cls, cl=cl, pr=pr):
            return ["family", "arch-compare", "--clusters", self.w(cl), "--catalogue", cat, "--classes", self.w(cls), "--identity", "0.9", "--pairs", self.w(pr)]
        self.ok(a())
        r = self.t("arch_compare.tsv")
        self.assertEqual((r[0]["d_signed"], r[0]["retained_same_strand_share"]), ("0", "1"))
        self.assertTrue(r[1]["correspondence_state"].startswith("not assessed"))
        self.assertEqual((r[1]["d_signed"], r[1]["part_class_turnover"]), ("", ""))           # an empty cluster is no turnover
        self.ok(a(cls=cls.replace("U1\tMb:c\tB\t0.9\t0.5\t\n", "U1\tMb:c\tuA\t0.9\t0.5\tno_protein:own_class\n")))
        r = self.t("arch_compare.tsv")[0]
        self.assertIn("no protein", r["correspondence_state"])
        self.assertEqual(r["d_signed"], "")
        self.ok(a(cat=self.w(W.ARCHCAT.replace("2000\t3000\t+", "2000\t3000\t."))))
        r = self.t("arch_compare.tsv")[0]
        for k in ("retained_same_strand_share", "part_orientation", "d_signed", "orientation_used"):
            self.assertTrue(r[k].startswith("not assessed"), (k, r[k]))
        self.assertEqual((r["d_unsigned"], r["retained_copies"]), ("0", "3"))
        self.refused(a(cls=cls + "U1\tGa:a\tC\t0.9\t0.5\t\n"), "two class rows", "Ga:a")
        self.refused(a(cl=cl + "CA\tU1\tGa:a\n"), "listed twice", "CA")
        self.refused(a(pr="cluster_A\tcluster_B\n"), "has no row")

    def test_dup_modes(self):
        gl = "# coordinates: 0-based half-open\ngene_id\tcontig\tstart0\tend\n" + "".join(
            "%s_g%d\t%s\t%d\t%d\n" % (c, i, c, i * 1000, i * 1000 + 500) for c in ("c1", "c2", "c3") for i in range(12))
        g = self.w(gl)

        def a(pairs, *extra):
            return ["family", "dup-modes", "--genes", g, "--pairs", self.w(pairs), "--null-reps", "0", "--sweep", ""] + list(extra)
        block = "gene_a\tgene_b\tdS\n" + "".join("c1_g%d\tc2_g%d\t\n" % (i, i) for i in range(6))
        far = "c1_g10\tc3_g3\t0.1\n"
        self.ok(a(block + far + "c1_g9\tnoSuchGene\t0.1\n"))
        m = {r["gene_id"]: r for r in self.t("dup_mode_genes.tsv")}
        self.assertEqual((m["c1_g0"]["mode"], m["c1_g0"]["sub_mode"]), ("collinear", "collinear, age not assessed (dS of 0 of 6 anchors)"))
        self.assertTrue(m["c1_g10"]["mode"].startswith("not assessed: dispersed or transposed"))
        self.assertEqual((m["c1_g9"]["mode"], m["c1_g9"]["pairs_lost_unknown_partner"]), ("not assessed: partner not in the gene table", "1"))
        self.assertTrue(m["c3_g9"]["mode"].startswith("single-copy"))
        self.assertEqual([r["key"] for r in self.t("dup_mode_dropped_rows.tsv")], ["c1_g9 / noSuchGene"])
        self.ok(a(block, "--blank-ds", "saturated", "--split-ds", "0.1"))
        self.assertEqual({r["sub_mode"] for r in self.t("dup_mode_pairs.tsv")}, {"old collinear"})
        self.ok(a(block.replace("\tdS", "").replace("\t\n", "\n"), "--split-ds", "0.1"))
        self.assertEqual({r["age"] for r in self.t("dup_mode_pairs.tsv")}, {"not assessed (no dS)"})
        self.refused(a(block + far + "c3_g3\tc1_g10\t2.0\n"), "listed twice", "c1_g10 / c3_g3")
        self.refused(a("gene_a\tgene_b\n"), "has no row")

    def test_comembership(self):
        st, ml = self.w("((S1,S2)N1,S3)N0;\n", ".nwk"), W.CM_ML

        def a(reps, lm=W.CM_LEAVES, ml=ml, *extra):
            return ["family", "comembership", "--ml-tree", self.w(ml + "\n", ".nwk"), "--replicates", self.w("\n".join(reps) + "\n", ".nwk"), "--leaf-map", self.w(lm),
                    "--species-tree", st, "--levels", "N1"] + (list(extra) or ["--focus-species", "S1,S2"])
        lack = "((L3:1,L4:1):1,L2:1,L5:3);"
        self.ok(a([ml, ml, W.CM_DISC, lack]))
        pr = {(r["copy_a"], r["copy_b"]): r for r in self.t("comembership_pairs.tsv")}
        self.assertEqual((pr[("S1:a", "S2:a")]["share_same_group"], pr[("S1:a", "S2:a")]["trees"]), ("0.6667", "3"))       # not 2 of 4
        self.assertEqual(self.t("comembership_info.tsv")[0]["replicate_trees_lacking_a_leaf"], "1")
        self.ok(a([lack]))
        pr = {(r["copy_a"], r["copy_b"]): r for r in self.t("comembership_pairs.tsv")}
        self.assertTrue(pr[("S1:a", "S2:a")]["share_same_group"].startswith("not assessed"))
        self.assertTrue({r["copy_id"]: r for r in self.t("comembership_per_copy.tsv")}["S1:a"]["share_same_group_as_ML"].startswith("not assessed"))
        self.refused(a([ml], ml="((L1:1,L1:1):1,(L3:1,L4:1):1,L5:3);"), "leaf listed twice", "L1")
        self.refused(a([ml], lm=W.CM_LEAVES.replace("S1:b", "S1:a")), "copy id", "S1:a")
        self.refused(a([ml], W.CM_LEAVES, ml, "--focus-species", "S1,S9"), "unknown focus species", "S9")
        self.refused(a([""]), "has no row")


class Comparative(Base):
    def test_topo_weights(self):
        def a(trees=W.TW_TREES, tips=W.TW_TIPS, *extra):
            return ["comparative", "topo-weights", "--trees", self.w(trees), "--tip-groups", self.w(tips), "--groups", "A,B,C,D", "--bootstrap", "10"] + list(extra)
        self.refused(a(tips=W.TW_TIPS + "a1\tB\n"), "listed twice", "a1")
        self.refused(a(tips="tip\tgroup\ttree_id\n" + W.TW_TIPS.split("\n", 1)[1].replace("\n", "\t\n") + "a1\tB\tt1\n"), "two groups", "a1")
        self.refused(a("tree_id\tnewick\nt1\t((a1,b1)50,(c1,d1)60,a2);\n", W.TW_TIPS, "--min-support", "0.9"), "two scales")
        self.refused(a("tree_id\tnewick\nt1\t((a1,a1),(c1,d1),b1);\n"), "leaf listed twice", "a1")
        self.ok(a("tree_id\tnewick\nt1\t((a1:1,b1:1):0,(c1:1,d1:1):1,a2:1);\n", W.TW_TIPS, "--min-support", "none,0.9"))
        r = {x["min_support"]: x for x in self.t("topo_weights_per_tree.tsv")}
        self.assertEqual((r["none"]["state"], r["none"]["zero_length_internal_branches"]), ("ok", "1"))
        self.assertTrue(r["0.9"]["state"].startswith("not assessed"))

    def test_cafe_branches(self):
        run_dir = W.planted_cafe(os.path.join(self.d, "r1"))

        def a(folder=run_dir, br="branch\ttip\nAB\tA\nAB\tB\n", *extra):
            return ["comparative", "cafe-branches", "--run", "r1=" + folder, "--branches", self.w(br)] + list(extra)

        def edit(name, old, new):
            self.n += 1
            d = W.planted_cafe(os.path.join(self.d, "e%03d" % self.n))
            p = os.path.join(d, name)
            with open(p, encoding="utf-8") as fh:
                t = fh.read()
            self.assertIn(old, t)
            write(p, t.replace(old, new))
            return d
        rule = ["--rule-runs", "r1", "--rule-branch", "AB"]
        f7 = edit("Base_family_results.txt", "F1\t0.01\ty", "F1\t0.07\tn")
        self.ok(a(f7, "branch\ttip\nAB\tA\nAB\tB\n", "--alpha", "0.10"))
        self.assertEqual({r["family_id"]: r["branch_q"] for r in self.t("cafe_family_branches.tsv")}["F1"], "1")
        self.ok(a(f7, "branch\ttip\nAB\tA\nAB\tB\n", "--alpha", "0.10", "--family-p-cut", "0.10"))
        self.assertEqual({r["family_id"]: r["branch_q"] for r in self.t("cafe_family_branches.tsv")}["F1"], "0.003")
        self.ok(a(edit("Base_family_results.txt", "F1\t0.01\ty", "F1\t\ty"), "branch\ttip\nAB\tA\nAB\tB\n", *rule))
        r = {r["family_id"]: r for r in self.t("cafe_family_branches.tsv")}["F1"]
        self.assertEqual((r["branch_q"], r["q_state"]), ("", "not assessed: family P not read"))
        self.assertTrue({r["family_id"]: r for r in self.t("cafe_rule.tsv")}["F1"]["supported_expansion"].startswith("not assessed"))
        self.ok(a(edit("Base_change.tab", "F1\t0\t0\t0\t0\t+2", "F1\t0\t0\t0\t0\t")))
        self.assertEqual(self.t("cafe_branch_summary.tsv")[0]["significant_change_not_read_q"], "1")
        self.ok(a(run_dir, "branch\ttip\nAonly\tA\n"))
        self.assertEqual({r["cafe_node"] for r in self.t("cafe_family_branches.tsv")}, {"A<1>"})
        self.refused(a(edit("Base_family_results.txt", "F3\t0.001\ty\n", "F3\t0.001\ty\nF1\t0.5\tn\n")), "family listed twice", "F1")
        self.refused(a(run_dir, "branch\ttip\nAB\tA\nAB\tZZ\n"), "unknown tip", "ZZ")

    def test_miniprot(self):
        g, e = self.w(W.SUB_GFF, ".gff"), self.w("##gff-version 3\n", ".gff")
        for cmd, tab, key in (("miniprot-loci", "miniprot_counts.tsv", "loci"), ("miniprot-subloci", "miniprot_reconciled_counts.tsv", "subloci")):
            def a(q=W.SUB_Q, *extra):
                return ["comparative", cmd, "--gff", "G1=" + g, "--queries", self.w(q)] + list(extra)
            self.refused(a(W.SUB_Q, "--genome-species", "G1=SpX"), "unknown species", "SpX")
            self.refused(a(W.SUB_Q, "--genome-species", "G9=SpA"), "unknown genome", "G9")
            self.refused(a(W.SUB_Q + "qA1\tOG7\tSpA\tA1\tmember\n"), "query listed twice", "qA1")
            less = "".join(l for l in W.SUB_Q.splitlines(True) if not l.startswith("qB1"))
            self.refused(a(less), "unknown query", "qB1")
            self.ok(a(less, "--allow-undeclared-queries"))
            self.assertIn("not in the query table: G1 3", self.head(tab))
            self.ok(a(W.SUB_Q + "qZ\tOGZ\tSpB\tZ1\tmember\n", "--gff", "G2=" + e, "--genome-species", "G1=SpA"))
            r = {(x["genome"], x["orthogroup"]): x for x in self.t(tab)}
            self.assertEqual(len(r), 4)
            self.assertTrue(r[("G2", "OG1")][key].startswith("not assessed"))
            self.assertEqual((r[("G1", "OGZ")][key], r[("G1", "OGZ")]["search_state"]), ("0", "searched: no hit of this orthogroup"))
            self.refused(["comparative", cmd, "--gff", "G1=" + g, "--queries", self.w(W.SUB_Q.split("\n")[0] + "\n")], "has no row")

    def test_anchor_loci(self):
        loci = self.w("# coordinates: 0-based half-open\ngenome\ttarget\tstart0\tend\nG1\tt1\t1000\t2000\nG1\tt1\t90000\t91000\n")
        an = "query\tlocus_class\na1\td1\na2\td1\nb1\td2\nb2\td2\n"

        def a(an=an, gff=W.ANC_GFF, loci=loci):
            return ["comparative", "anchor-loci", "--loci", loci, "--anchors", self.w(an), "--anchor-gff", "G1=" + self.w(gff, ".gff"), "--window", "2500"]
        self.ok(a())
        self.assertEqual([r["locus_class"] for r in self.t("anchor_locus_classes.tsv")], ["d1", "unassigned"])
        self.ok(a(gff="##gff-version 3\n"))
        self.assertTrue(all(r["locus_class"].startswith("not assessed") for r in self.t("anchor_locus_classes.tsv")))
        self.refused(a(an=an + "a1\td2\n"), "listed twice", "a1")
        self.refused(a(an="query\tlocus_class\n"), "has no row")
        self.refused(a(an=an.replace("b2\td2\n", "")), "unknown query", "b2")

    def test_locus_outcomes(self):
        hd = "locus_id\tgenome\tcopies\n"

        def a(text):
            return ["comparative", "locus-outcomes", "--counts", self.w(text), "--focal", "G,M", "--sister", "G=A", "--sister", "M=F"]

        def rows(loc, *v):
            return "".join("%s\t%s\t%s\n" % (loc, g, x) for g, x in zip("GMAF", v) if x is not None)
        self.ok(a(hd + rows("L1", 4, "3.0", 1, 1) + rows("L2", 1, 0, 1, 1) + rows("L3", "", 2, 2, 2) + rows("L4", 2, 2, "not placed", None)))
        r = {x["locus_id"]: x for x in self.t("locus_outcomes.tsv")}
        self.assertEqual(r["L1"]["copies_M"], "3")
        self.assertEqual((r["L2"]["outcome"], r["L2"]["presence_absence"], r["L2"]["single_copy_presence_absence"]), ("SIMILAR", "only G", "yes"))
        self.assertEqual((r["L3"]["copies_G"], r["L3"]["outcome"], r["L3"]["presence_absence"]), ("not assessed: blank", "UNRESOLVED", "not assessed"))
        self.assertEqual((r["L4"]["copies_A"], r["L4"]["copies_F"]), ("not placed", "not assessed: no row"))
        self.refused(a(hd + rows("L1", -1, 1, 1, 1)), "L1", "-1")
        self.refused(a(hd + rows("L1", 1, 1, 1, "many")), "many")
        self.refused(a(hd + rows("L1", 1, 1, 1, None)), "unknown genome", "F")


class Recheck(Base):
    """the breaking inputs of the second independent check (18 Dec 2026), one test per defect"""
    SELF = ("Ga:a", "Ga:b", "Ga:c", "Mb:a", "Mb:b", "Mb:c")

    def classes(self, pairs, *extra, selfs=SELF):
        sim = self.w("copy_a\tcopy_b\tidentity\tcoverage\n" + "".join("%s\t%s\t1\t1\n" % (x, x) for x in selfs) + "".join("%s\t%s\t%s\t1\n" % p for p in pairs))
        self.ok(["family", "arch-classes", "--catalogue", self.w(W.ARCHCAT), "--similarity", sim, "--identity", "0.9"] + list(extra))
        return os.path.join(self.o, "arch_classes.tsv"), {r["copy_id"]: r for r in self.t("arch_classes.tsv")}

    def compare(self, cls):
        self.ok(["family", "arch-compare", "--clusters", self.w("cluster_id\tunit_id\tmembers\nCA\tU1\tGa:a;Ga:b\nCB\tU1\tMb:a;Mb:b\n"), "--catalogue", self.w(W.ARCHCAT),
                 "--classes", cls, "--identity", "0.9", "--pairs", self.w("cluster_A\tcluster_B\nCA\tCB\n")])
        return self.t("arch_compare.tsv")[0]

    def test_1_groups_never_compared_with_each_other(self):
        two = [("Ga:a", "Ga:b", "0.95"), ("Mb:a", "Mb:b", "0.95")]
        cls, r = self.classes(two)
        self.assertEqual((r["Ga:a"]["classes_not_told_apart"], r["Mb:a"]["classes_not_told_apart"]), ("B", "A"))
        self.assertEqual(self.t("arch_classes_audit.tsv")[0]["n_class_pairs_not_told_apart"], "1")
        x = self.compare(cls)
        self.assertTrue(x["correspondence_state"].startswith("not assessed: classes A / B"), x)
        self.assertEqual((x["d_signed"], x["part_class_turnover"], x["n_cooptimal_alignments"]), ("", "", ""))
        cls, r = self.classes(two + [("Ga:a", "Mb:a", "0.2")])                         # one compared pair that fails tells them apart
        self.assertEqual(r["Ga:a"]["classes_not_told_apart"], "")
        self.assertEqual(self.compare(cls)["d_signed"], "1")
        cls, r = self.classes(two, "--absent-pairs", "no-hit")                         # declared all against all
        self.assertEqual(self.compare(cls)["d_signed"], "1")
        cls, r = self.classes(two + [("Ga:a", "Mb:a", "0.95")])                        # the compared pair passes: still not told apart
        self.assertTrue(self.compare(cls)["correspondence_state"].startswith("not assessed: classes"))
        old = self.w("unit_id\tcopy_id\tclass_label\tidentity_cutoff\tcoverage_cutoff\tflags\n" + "".join("U1\t%s\t%s\t0.9\t0.5\tpairs_not_compared\n" % (c, l) for c, l in (
            ("Ga:a", "A"), ("Ga:b", "A"), ("Mb:a", "B"), ("Mb:b", "B"))))               # a class table of the earlier version
        self.assertIn("rerun arch-classes", self.compare(old)["correspondence_state"])

    def test_2_blank_identity_is_not_a_declared_no_hit(self):
        _, r = self.classes([("Ga:a", "Ga:b", "")], "--absent-pairs", "no-hit", selfs=("Ga:a", "Ga:b"))
        for c in ("Ga:a", "Ga:b"):
            self.assertTrue(r[c]["class_label"].startswith("not assessed"), r[c])
            self.assertEqual(r[c]["pairs_not_compared"], "1")
        _, r = self.classes([], "--absent-pairs", "no-hit", selfs=("Ga:a", "Ga:b"))
        self.assertEqual((r["Ga:a"]["class_label"], r["Ga:a"]["pairs_not_compared"]), ("A", "0"))

    def test_5_options_named_in_the_header(self):
        cat = self.w(W.RCAT + "Gar:y\tGar\ty\tU1\tcZ\t0\t100\t+\tx\nGar:z\tGar\tz\tU1\tcZ\t500\t600\t+\tx\n")
        self.ok(["family", "rank-clusters", "--catalogue", cat, "--genes", "Gar=" + self.w(W.GENES_BED, ".bed"), "--null-replicates", "0", "--skip-contigs-without-genes"])
        self.assertIn("--skip-contigs-without-genes was given: 2 copies left out", self.head("rank_clusters.tsv"))
        loci = self.w("# coordinates: 0-based half-open\ngenome\ttarget\tstart0\tend\nG1\tt1\t1000\t2000\n")
        self.ok(["comparative", "anchor-loci", "--loci", loci, "--anchors", self.w("query\tlocus_class\nb1\td2\nb2\td2\n"), "--anchor-gff", "G1=" + self.w(W.ANC_GFF, ".gff"),
                 "--window", "2500", "--allow-undeclared-queries"])
        self.assertIn("--allow-undeclared-queries was given", self.head("anchor_locus_classes.tsv"))

    def test_6_state_texts_are_no_ids(self):
        self.assertTrue(PC.no_group("not_assessed") and PC.no_group("Not_Assessed: x"))
        for t in ("not assessed", "not_assessed", "NA"):
            self.refused(["family", "rank-clusters", "--catalogue", self.w(W.RCAT.replace("Gar:a\t", t + "\t")), "--genes", "Gar=" + self.w(W.GENES_BED, ".bed")], "copy id", t)
            g = self.w("# coordinates: 0-based half-open\ngene_id\tcontig\tstart0\tend\n%s\tc1\t0\t10\ng2\tc1\t20\t30\n" % t)
            self.refused(["family", "dup-modes", "--genes", g, "--pairs", self.w("gene_a\tgene_b\n%s\tg2\n" % t)], "gene_id", t)

    def test_7_infinite_copies(self):
        for v in ("inf", "-inf", "1e999"):
            self.refused(["comparative", "locus-outcomes", "--counts", self.w("locus_id\tgenome\tcopies\n" + "".join("L7\t%s\t%s\n" % (g, x) for g, x in zip("GMAF", (v, 4, 4, 4)))),
                          "--focal", "G,M", "--sister", "G=A", "--sister", "M=F"], "locus L7 in G", v)

    def test_8_9_dup_modes_ds(self):
        g = self.w("# coordinates: 0-based half-open\ngene_id\tcontig\tstart0\tend\n" + "".join("%s_g%d\t%s\t%d\t%d\n" % (c, i, c, i * 1000, i * 1000 + 500) for c in ("c1", "c2") for i in range(12)))

        def a(pairs, *extra):
            return ["family", "dup-modes", "--genes", g, "--pairs", self.w(pairs), "--null-reps", "0", "--sweep", ""] + list(extra)
        self.refused(a("gene_a\tgene_b\tweight\n" + "".join("c1_g%d\tc2_g%d\t100\n" % (i, i) for i in range(6)), "--blank-ds", "saturated"), "no column dS")
        self.ok(a("gene_a\tgene_b\tdS\n" + "".join("c1_g%d\tc2_g%d\t%s\n" % (i, i, d) for i, d in enumerate(["0.01", "0.01", "0.01", "saturated", "", ""])) + "c1_g8\tc1_g9\t0.1\n"))
        r = {x["gene_id"]: x for x in self.t("dup_mode_genes.tsv")}
        k = ("block", "block_anchors", "block_dS_values", "block_dS_saturated")
        self.assertEqual(tuple(r["c1_g0"][x] for x in k), ("0", "6", "3", "1"))
        self.assertEqual(tuple(r["c1_g8"][x] for x in k), ("", "", "", ""))

    def test_9_sign_test_places_with_two_ids(self):
        hd = "# coordinates: 0-based half-open\ncopy_id\tgroup\thaplotype\tcontig\tstart0\tend\n"
        self.ok(["family", "sign-test", "--haplotypes", "A,B", "--group-col", "group", "--copies", self.w(hd + "x1\tG1\tA\tc1\t0\t10\nx2\tG1\tA\tc1\t0\t10\nx3\tG1\tB\tb1\t0\t10\n")])
        h = self.head("sign_tests.tsv")
        self.assertIn("every id is counted as a copy): 1 (A:c1:0-10 x1+x2)", h)

    def test_9_miniprot_records_not_assessed(self):
        g, q = self.w(W.SUB_GFF, ".gff"), self.w(W.SUB_Q)
        a = ["comparative", "miniprot-subloci", "--gff", "G1=" + g, "--queries", q]
        for extra in ([], ["--genome-species", "G1=SpA", "--annotated-records", self.w("genome\torthogroup\tprotein_id\nG9\tOG1\tA1\n")]):
            self.ok(a + extra)
            r = self.t("miniprot_reconciled_counts.tsv")[0]
            for k in ("annotated_records", "matched_records", "records_not_recovered", "duplicate_record_candidates", "subloci_without_record"):
                self.assertTrue(r[k].startswith("not assessed"), (k, r[k]))
            self.assertEqual((r["subloci"], r["reconciled_primary"]), ("4", "4"))
        self.ok(["comparative", "miniprot-loci", "--gff", "G1=" + g, "--queries", q])
        r = self.t("miniprot_counts.tsv")[0]
        for k in ("annotated_loci_matched", "loci_without_own_protein_ge", "new_loci_intact"):
            self.assertTrue(r[k].startswith("not assessed"), (k, r[k]))


class TreeFolder(Base):
    """family trees --tree-folder: groups by hand. Species tree ((S1,S2)N1,S3)N0. Tree t1: two supported pairs under a supported duplication, so every
    fewest-duplication root gives {S1:a,S2:a} and {S1:b,S2:b} at N1; tree t2: the same shape with low support -> residual."""
    LEAVES = ("tree_id\tleaf_id\tspecies\tcopy_id\nt1\ta1\tS1\tS1:a\nt1\ta2\tS2\tS2:a\nt1\tb1\tS1\tS1:b\nt1\tb2\tS2\tS2:b\nt1\tx\tS3\t\n"
              "t2\tc1\tS1\tS1:c\nt2\tc2\tS2\tS2:c\nt2\td1\tS1\tS1:d\nt2\td2\tS2\tS2:d\nt2\ty\tS3\t\n")

    def setUp(self):
        super().setUp()
        self.folder = os.path.join(self.d, "trees")
        write(os.path.join(self.folder, "t1.treefile"), "((a1:1,a2:1)99/100:1,(b1:1,b2:1)99/100:1,x:3);\n")
        write(os.path.join(self.folder, "t2", "t2.treefile"), "((c1:1,c2:1)10/50:1,(d1:1,d2:1)10/50:1,y:3);\n")
        ids = [s + ":" + c for c in "abcd" for s in ("S1", "S2")] + ["S1:e"]
        self.cat = self.w("# coordinates: 0-based half-open\ncopy_id\thaplotype\tunit_ids\tcontig\tstart0\tend\tstrand\n"
                          + "".join("%s\t%s\tU1\tc1\t%d\t%d\t+\n" % (x, x[:2], i * 100, i * 100 + 50) for i, x in enumerate(ids)))
        self.st = self.w("((S1,S2)N1,S3)N0;\n", ".nwk")
        self.scratch = os.path.join(self.d, "scratch")

    def a(self, leaves=None, scratch=True, *extra):
        return ["family", "trees", "--catalogue", self.cat, "--tree-folder", self.folder, "--leaf-map", self.w(leaves or self.LEAVES), "--species-tree", self.st,
                "--levels", "N1,N0"] + (["--scratch", self.scratch] if scratch else []) + list(extra)

    def test_groups_by_hand_and_rerun(self):
        log = self.ok(self.a())
        self.assertIn("0 taken from the scratch", log)
        r = {x["copy_id"]: x for x in self.t("tree_groups.tsv")}
        self.assertEqual(len(r), 9)
        self.assertEqual(r["S1:a"]["tree_group"], r["S2:a"]["tree_group"])
        self.assertNotEqual(r["S1:a"]["tree_group"], r["S1:b"]["tree_group"])
        self.assertEqual((r["S1:a"]["group_kind"], r["S1:a"]["assignment_state"]), ("hog", "assigned_root_stable_group"))
        self.assertNotEqual(r["S1:c"]["group_kind"], "hog")                # low support never gives a clean group
        self.assertTrue(r["S1:e"]["state"].startswith("not assessed"))
        self.assertIn("2 taken from the scratch", self.ok(self.a()))
        self.assertEqual({x["copy_id"]: x for x in self.t("tree_groups.tsv")}, r)
        self.assertIn("0 taken from the scratch", self.ok(self.a(None, True, "--support", "5,40")))      # other settings: computed again
        self.assertEqual({x["copy_id"]: x for x in self.t("tree_groups.tsv")}["S1:c"]["group_kind"], "hog")

    def test_refusals(self):
        self.refused(self.a(None, False), "--scratch is required")
        self.refused(self.a(self.LEAVES.replace("S2:b", "S2:zz")), "unknown copy", "S2:zz")
        self.refused(self.a(self.LEAVES.replace("t1\tb2\tS2\tS2:b\n", "")), "unknown leaf", "b2")
        self.refused(self.a(self.LEAVES.replace("S2:b", "S2:a")), "listed twice", "S2:a")
        self.refused(self.a(self.LEAVES.replace("t2", "t9")), "unknown tree", "t9")
        self.refused(self.a(None, True, "--support", "0.8,0.95"), "two scales")

    def member(self, **of):
        """the leaf map with a member_id column; of: copy id (':' written as '_') -> member id"""
        hd, *rows = self.LEAVES.rstrip("\n").split("\n")
        return "\n".join([hd + "\tmember_id"] + [r + "\t" + of.get(r.split("\t")[3].replace(":", "_"), "") for r in rows]) + "\n"

    def test_3_ids_used_for_the_groups_are_unique(self):
        self.refused(self.a(self.member(S1_a="S1:b", S2_a="S2:b")), "listed twice", "S1:b", "S2:b")        # member_id of one copy = fallback copy_id of another
        self.ok(self.a(self.member(S1_a="m1", S2_a="m2")))
        r = {x["copy_id"]: x["tree_group"] for x in self.t("tree_groups.tsv")}
        self.assertNotEqual(r["S1:a"], r["S1:b"])
        self.refused(self.a(self.member(S1_a="not assessed")), "member_id", "not assessed")

    def test_4_two_trees_in_one_file(self):
        p = os.path.join(self.folder, "t1.treefile")
        with open(p, encoding="utf-8") as fh:
            one = fh.read()
        for text in (one + one, one.strip().rstrip(";") + "\n" + one):
            write(p, text)
            self.refused(self.a(), "t1.treefile", "2 Newick trees")
        write(p, one)
        self.ok(self.a())


class TreeFigure(Base):
    """family tree-figure: events by hand. Species tree ((S1,S2)N1,S3)N0. POS tree: one duplication at the root of two clades that each hold S1, S2 and S3, and a
    later duplication inside S1 of the first clade; every other node is a speciation. It has one fewest-duplication root."""
    POS = "((((a1:1,a3:1)99/100:1,a2:1)99/100:1,x1:2)99/100:1,((b1:1,b2:1)10/50:1,x2:2)99/100:1);\n"
    SP = dict(a1="S1", a3="S1", a2="S2", b1="S1", b2="S2", x1="S3", x2="S3")

    def a(self, tree, sp, *extra, figure=False, lead=""):
        """leaf map, catalogue and groups (from `family trees`) of a planted tree -> arguments of tree-figure"""
        folder = os.path.join(self.d, "tf%d" % self.n)
        tree_file = write(os.path.join(folder, "t.treefile"), tree)
        lm = self.w("tree_id\ttip_id\tspecies\tcopy_id\told\n" + "".join("t\t%s\t%s\t%s\t%s\n" % (x, s, "" if s == "S3" else s + ":" + x, "L" if x in ("a1", "b2") else "M") for x, s in sp.items()))
        cat = self.w("# coordinates: 0-based half-open\ncopy_id\thaplotype\tunit_ids\tcontig\tstart0\tend\tstrand\n"
                     + "".join("%s:%s\t%s\tU1\tc1\t%d\t%d\t+\n" % (s, x, s, i * 100, i * 100 + 50) for i, (x, s) in enumerate(sp.items()) if s != "S3"))
        st = self.w("((S1,S2)N1,S3)N0;\n", ".nwk")
        self.ok(["family", "trees", "--catalogue", cat, "--tree-folder", folder, "--leaf-map", lm, "--species-tree", st, "--levels", "N1", "--scratch", os.path.join(self.d, "s%d" % self.n)])
        return ["family", "tree-figure", "--tree", tree_file, "--leaf-map", lm, "--species-tree", st, "--tree-groups", os.path.join(self.o, "tree_group_levels.tsv"), "--level", "N1"] + (
            [] if figure else ["--no-figure"]) + list(extra)

    def nodes(self):
        """{tips below in the full tree are not in the table: (species sides, leaves below): row}"""
        return [r for r in self.t("tree_figure_nodes.tsv")]

    def test_pos_known_events(self):
        self.ok(self.a(self.POS, self.SP))
        n = self.nodes()
        self.assertEqual(sorted((r["event"], r["leaves_below"], r["shared_species"]) for r in n),
                         [("duplication", "2", "S1"), ("duplication", "7", "S1,S2,S3"), ("speciation", "2", ""), ("speciation", "3", ""), ("speciation", "3", ""), ("speciation", "4", "")])
        drawn = [r for r in n if r["drawn"] == "yes"]
        self.assertEqual(len(drawn), 4)                                  # the two nodes above x1 and x2 hold one drawn side only
        self.assertEqual(sorted(r["drawn_class"].split(",")[0] for r in drawn), ["later duplication", "older duplication", "speciation", "speciation"])
        self.assertEqual({r["events_differ"] for r in drawn}, {"no"})
        low = [r for r in n if r["support_meets_cutoffs"] == "no"]
        self.assertEqual([(r["support"], r["event"]) for r in low], [("10/50", "speciation")])
        self.assertEqual([b["copies_per_species"] for b in self.t("tree_figure_blocks.tsv")], ["2 S1, 1 S2", "1 S1, 1 S2"])
        with open(os.path.join(self.o, "tree_figure_caption.txt"), encoding="utf-8") as fh:
            self.assertIn("gene conversion", fh.read())

    def test_neg_single_copy_tree(self):
        self.ok(self.a("((a1:1,a2:1)99/100:1,x1:2);\n", {k: self.SP[k] for k in ("a1", "a2", "x1")}))
        self.assertEqual({r["event"] for r in self.nodes()}, {"speciation"})
        self.assertIn("events that differ between full and drawn tree: 0", self.ok(self.a("((a1:1,a2:1)99/100:1,x1:2);\n", {k: self.SP[k] for k in ("a1", "a2", "x1")})))

    def test_tied_roots_change_the_event(self):
        # S1, S1, S2 around one node: one duplication under each of the three roots, but the inner node is the duplication under one root only
        sp = dict(a1="S1", a3="S1", a2="S2")
        self.ok(self.a("(a1:1,a3:1,a2:1);\n", sp, "--support", "none"))
        n = self.nodes()
        self.assertEqual({r["event"] for r in n}, {"not assessed"})
        self.assertEqual(sorted((r["roots_duplication"], r["roots_speciation"]) for r in n), [("1", "2"), ("2", "1")])
        self.ok(self.a("(a1:1,a3:1,a2:1);\n", sp, "--support", "none", "--root", "outgroup:S2"))           # a declared root settles it
        self.assertEqual(sorted(r["event"] for r in self.nodes()), ["duplication", "speciation"])

    def test_selection_changes_the_event(self):
        log = self.ok(self.a(self.POS, self.SP, "--select", "old=L"))                         # a1 (S1) and b2 (S2): paralogs that look like a speciation
        self.assertIn("events that differ between full and drawn tree: 1", log)
        r = [r for r in self.nodes() if r["drawn"] == "yes"]
        self.assertEqual([(x["event"], x["event_on_drawn_copies"], x["events_differ"]) for x in r], [("duplication", "speciation", "yes")])
        self.assertIn("1 of 1 drawn nodes differ: ", self.head("tree_figure_nodes.tsv"))

    def test_refusals(self):
        self.refused(self.a(self.POS, self.SP, "--copies", "S1:a1,S1:zz"), "unknown copy", "S1:zz")
        self.refused(self.a(self.POS, self.SP, "--copies", "S1:a1"), "at least two")
        self.refused(self.a(self.POS, self.SP, "--select", "nocol=L"), "--select")
        arg = self.a(self.POS, self.SP)
        arg[arg.index("--level") + 1] = "N9"
        self.refused(arg, "unknown level", "N9")
        other = self.a("(a1:1,a3:1,a2:1);\n", dict(a1="S1", a3="S1", a2="S2"), "--support", "none")
        other[other.index("--tree-groups") + 1] = arg[arg.index("--tree-groups") + 1]
        self.refused(other, "tied roots")

    def test_figure_files(self):
        try:
            import matplotlib                                            # noqa: F401
        except ImportError:
            self.skipTest("matplotlib is optional")
        self.ok(self.a(self.POS, self.SP, "--before-label", "one label", "--show-copy-ids", figure=True))
        with open(os.path.join(self.o, "tree_figure.png"), "rb") as fh:
            self.assertEqual(fh.read(4), b"\x89PNG")
        with open(os.path.join(self.o, "tree_figure.pdf"), "rb") as fh:
            self.assertEqual(fh.read(4), b"%PDF")
        self.assertEqual({r["symbol_drawn"] for r in self.nodes() if r["drawn"] == "yes"}, {"yes"})


if __name__ == "__main__":
    unittest.main()

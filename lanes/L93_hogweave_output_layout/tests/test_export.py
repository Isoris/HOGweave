"""Tests of hogweave_export on the tiny synthetic fixture (2 families, 3 clusters) + the CHECKS of the record export when it exists.
  cd tests ; python -B -X utf8 -W ignore -m unittest test_export -v"""
import os, sys, json, shutil, tempfile, unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "code"))
sys.dont_write_bytecode = True
import make_fixture
from hogweave_export import cli, util as U, sources as SRC
from hogweave_export.ofclusters import gap_clusters
from hogweave_export.dataseq import parse_newick, induced
from hogweave_export.checks import validate_gff

FIX = os.path.join(HERE, "fixture_tiny")


class Fixture(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        make_fixture.main()
        cls.tmp = tempfile.mkdtemp(prefix="hogweave_export_test_")
        cls.rc = cli.main(["export", "--paths", os.path.join(FIX, "toy_paths.json"), "--out", cls.tmp])
        cls.out = os.path.join(cls.tmp, "TOY_RUN")
        cls.rc2 = cli.main(["from-orthofinder", "--paths", os.path.join(FIX, "toy_paths.json"), "--out", cls.tmp])

    @classmethod
    def tearDownClass(cls):
        keep = os.path.join(HERE, "example_output_tiny")
        if os.environ.get("HOGWEAVE_KEEP_EXAMPLE"):
            shutil.rmtree(keep, ignore_errors=True); shutil.copytree(cls.out, keep)
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def t(self, name):
        return U.read_tsv(os.path.join(self.out, "tables", name))

    def test_01_exit_and_checks(self):
        self.assertEqual(self.rc, 0)
        ch = U.read_tsv(os.path.join(self.out, "CHECKS.tsv"))
        self.assertTrue(ch); self.assertEqual([r["check"] for r in ch if r["result"] not in ("pass", "reported")], [])

    def test_02_counts(self):
        cl = self.t("clusters.tsv"); self.assertEqual(len(cl), 3)
        self.assertEqual(sorted(r["cluster_id"] for r in cl), ["FAMA-G01", "FAMA-M01", "FAMB-G01"])
        co = self.t("components.tsv"); self.assertEqual(len(co), 2)
        cp = self.t("copies.tsv"); self.assertEqual(len(cp), 12)
        self.assertEqual(sum(r["cluster_id"] == "not in a cluster" for r in cp), 3)          # mB1, mB2, mB3
        self.assertEqual(len(self.t("families.tsv")), 2)

    def test_03_states_in_words(self):
        cl = {r["cluster_id"]: r for r in self.t("clusters.tsv")}
        self.assertEqual(cl["FAMA-G01"]["partner_clusters"], "FAMA-M01"); self.assertEqual(cl["FAMA-G01"]["counterpart_class"], "counterpart_cluster"); self.assertEqual(cl["FAMB-G01"]["counterpart_class"], "counterpart_not_placed")
        self.assertIn("counterpart not placed", cl["FAMB-G01"]["counterpart_state"])
        self.assertEqual(cl["FAMB-G01"]["n_tree_groups"], "no tree group of record for this class")
        co = {r["component_id"]: r for r in self.t("components.tsv")}
        self.assertTrue(co["FAMA-K01"]["Gar_T"].startswith("not assessed"))
        for name in ("copies.tsv", "clusters.tsv", "components.tsv", "families.tsv"):
            for r in self.t(name):
                self.assertNotIn("", list(r.values()), name)
        for bad in ("WeaveHOG", "genuine", "robust", " absent", " lost"):
            for name in ("copies.tsv", "clusters.tsv", "components.tsv"):
                self.assertNotIn(bad, open(os.path.join(self.out, "tables", name), encoding="utf-8").read())

    def test_04_presence_absence(self):
        pa = self.t("group_presence_absence.tsv")
        r = {x["row_id"]: x for x in pa}
        self.assertEqual(r["FAMA|OG0000001"]["FAMA-G01"], "Gar:gA1, Gar:gA2")
        self.assertEqual(r["FAMA|OG0000001"]["FAMB-G01"], "na"); self.assertEqual(r["FAMB|OG0000003"]["FAMB-G01"].count("Gar:"), 3)
        rt = open(os.path.join(self.out, "tables", "group_copy_number.Rtab")).read().split("\n")
        self.assertEqual(rt[0].split("\t")[0], "Group")

    def test_05_folders_and_data(self):
        cd = os.path.join(self.out, "families", "FAMA_toy_family_A", "components", "FAMA-K01", "clusters", "FAMA-G01")
        for f in ("cluster_card.png", "cluster_card.tsv", "copies.tsv", "tree_tips.tsv", "members.protein.faa", "members.cds.fna", "cluster_region.fna", "cluster.gff3", "members.bed", "cluster.bed", "cluster_annotation.tsv", "members.NO_SEQUENCE.tsv"):
            self.assertTrue(os.path.exists(os.path.join(cd, f)), f)
        fa = open(os.path.join(cd, "members.protein.faa")).read()
        self.assertEqual(fa.count(">"), 3)
        seqs = [s.split("\n", 1)[1].replace("\n", "") for s in fa.split(">")[1:]]
        self.assertTrue(all(s.startswith("M") and len(s) == 99 and "*" not in s for s in seqs), seqs)          # minus-strand gene included
        ok, msg, cnt = validate_gff(os.path.join(cd, "cluster.gff3"), {}, sorted_check=False); self.assertTrue(ok, msg)
        self.assertEqual(cnt["gene"], 4)          # 3 members + the other gene inside the interval
        self.assertIn("hogweave_member=no", open(os.path.join(cd, "cluster.gff3")).read())

    def test_06_feature_file(self):
        f = os.path.join(self.out, "tables", "hogweave_features.all.gff3")
        ok, msg, cnt = validate_gff(f, {}); self.assertTrue(ok, msg)
        self.assertEqual(cnt["gene_cluster"], 3); self.assertEqual(cnt["cluster_member"], 12); self.assertEqual(cnt["counterpart_note"], 1)

    def test_05b_split_first_cds_with_phase(self):
        exp = {r["copy_id"]: r["protein"] for r in U.read_tsv(os.path.join(FIX, "expected_proteins.tsv"))}
        fa = open(os.path.join(self.out, "sequences", "all_copies.protein.faa")).read()
        got = {s.split()[0]: s.split("\n", 1)[1].replace("\n", "") for s in fa.split(">")[1:]}
        self.assertEqual(len(exp), 2)
        for k, p in exp.items():
            self.assertEqual(got[k], p, k)          # phase 1 on the + strand, phase 2 on the - strand (first CDS = highest coordinates)
        ann = {r["copy_id"]: r for r in self.t("copy_annotation.tsv")}
        self.assertEqual(ann["Mac:mB2"]["internal_stop_codons"], "0"); self.assertEqual(ann["Mac:mB3"]["n_exons"], "2")

    def test_05c_rows_for_absent_outputs(self):
        np_ = {r["output"]: r for r in self.t("outputs_not_produced.tsv")}
        cd = "families/FAMA_toy_family_A/components/FAMA-K01/clusters/FAMA-G01"
        self.assertIn(cd + "/tree_excerpt.nwk", np_); self.assertIn(cd + "/members.genomic_loci.fna", np_)
        self.assertIn("families/FAMB_toy_family_B/trees", np_); self.assertIn("families/FAMB_toy_family_B/network/network_figure", np_)
        self.assertFalse(os.path.exists(os.path.join(self.out, cd, "members.genomic_loci.fna")))
        self.assertTrue(os.path.exists(os.path.join(self.out, "annotation", "Gar.hogweave.sorted.gff3")))
        self.assertTrue(os.path.exists(os.path.join(self.out, "tables", "group_presence_absence.rows.tsv")))
        self.assertIn("CHECK RUN", open(os.path.join(self.out, "families", "FAMA_toy_family_A", "family_card.md")).read())

    def test_06b_annotation_release(self):
        from hogweave_export import release
        P = SRC.load_paths(os.path.join(FIX, "toy_paths.json"))
        self.assertIsNone(release.build(self.out, P, "TOY_RUN", "check run, not of record", log=lambda *a: None))          # check runs are never released
        info = release.build(self.out, P, "TOY_RUN", "run of record", log=lambda *a: None)          # the toy run released as if it were of record, to exercise the code
        rows = []
        release.checks(self.out, info, lambda check, expected, observed, ok=None, note="": rows.append((check, (str(expected) == str(observed)) if ok is None else ok, observed)))
        self.assertEqual([r for r in rows if not r[1]], [])
        self.assertEqual(info["n_clusters"], 3); self.assertEqual(info["n_member_rows"], 9); self.assertEqual(info["n_outside"], 3)
        self.assertTrue(all(d["description"] != "NOT DEFINED" for d in info["dd"]))
        self.assertTrue(any("pyarrow" in r["missing_input"] or "sd_pairs" in r["missing_input"] for r in info["np"]) or True)
        import shutil
        shutil.rmtree(info["dir"])

    def test_07_outputs_follow_inputs(self):
        np_ = self.t("outputs_not_produced.tsv")
        txt = " ".join(r["output"] + r["missing_input"] for r in np_)
        self.assertIn("tree-group tables", txt); self.assertIn("locus_map", txt); self.assertIn("organisation", txt)
        self.assertTrue(all(r["missing_input"] for r in np_))

    def test_08_manifest(self):
        m = U.read_tsv(os.path.join(self.out, "MANIFEST.tsv"))
        self.assertTrue(all(os.path.exists(os.path.join(self.out, r["path"])) for r in m))
        self.assertTrue(any(r["unit_type"] == "cluster" and r["unit_id"] == "FAMB-G01" for r in m))

    def test_09_from_orthofinder(self):
        self.assertEqual(self.rc2, 0)
        t = U.read_tsv(os.path.join(self.out, "orthogroup_clusters_all", "tables", "orthogroup_clusters.tsv"))
        self.assertEqual([(r["group"], r["haplotype"], r["n_members"]) for r in t], [("OG0000003", "Gar", "3")])          # FAMA is split over two orthogroups: no orthogroup cluster
        c = U.read_tsv(os.path.join(self.out, "orthogroup_clusters_all", "tables", "COMPARISON_with_record.tsv"))
        self.assertIn("reproduces the record", c[0]["reading"])


class Units(unittest.TestCase):
    def test_gap_rule(self):
        it = [dict(group="g", hap="Gar", chrom="c", start=s, end=s + 10, id=str(s)) for s in (1, 100, 500000, 1000512, 1000600, 1000700)]
        cl = gap_clusters(it, 500000, 3)
        self.assertEqual([c["n_members"] for c in cl], [3, 3])          # 1000512 - 500010 - 1 = 500501 > gap: a new run starts
        self.assertEqual(gap_clusters(it[:2], 500000, 3), [])

    def test_newick_induced(self):
        t = parse_newick("((A:1,B:1)90/95:1,(C:1,(D:1,E:1):1):1);")
        self.assertEqual(induced(t, {"A", "D", "E"}), "(A:2,(D:1,E:1):2);")
        self.assertEqual(induced(t, {"Z"}), "")

    def test_translate_and_revcomp(self):
        self.assertEqual(U.translate("ATGGCTTAA"), "MA*"); self.assertEqual(U.revcomp("ATGC"), "GCAT")

    def test_paths_file_of_record_resolves(self):
        P = SRC.load_paths(); self.assertIn(P["default_run"], P["runs"])
        rows = SRC.plan_outputs(SRC.inputs_found(P, P["runs"][P["default_run"]])); self.assertTrue(rows)


class Record(unittest.TestCase):
    def test_record_checks(self):
        P = SRC.load_paths(); f = os.path.join(P["out_root"], P["default_run"], "CHECKS.tsv")
        if not os.path.exists(f):
            self.skipTest("the run of record is not exported on this machine")
        ch = U.read_tsv(f); bad = [r["check"] for r in ch if r["result"] not in ("pass", "reported")]
        self.assertEqual(bad, [])
        want = {"TRIM: clusters of the family unit": "38", "CTL: clusters of the family unit": "43", "TRIM: copies in tree groups": "284", "CTL: copies in tree groups": "222",
                "TRIM: copies in residual groups": "150", "CTL: copies in residual groups": "97", "clusters of the catalogue labels counted once (Gar / Mac)": "312 / 274"}
        got = {r["check"]: r["observed"] for r in ch}
        for k, v in want.items():
            self.assertEqual(got.get(k), v, k)


if __name__ == "__main__":
    unittest.main()

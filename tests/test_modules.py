"""Tests of hogweave_modules (planted data with answers written by hand; no project data except the two classes named REAL,
which are skipped when the tables of the author's disks are not found).

    python -B -X utf8 -m unittest tests.test_modules -v          (from the repository root; every test under 5 min)
"""
import contextlib
import io
import json
import os
import sys
import tempfile
import unittest

sys.dont_write_bytecode = True
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
from hogweave_modules import contract as K, plugin as P, transcripts as TX, rootrule as RR, exports as EX, sets as ST  # noqa: E402
from hogweave_modules import complexlocus as CL, igh as IGH, maturity as MT, cli as CLI, reissue as RI  # noqa: E402

IGH_CONFIG = os.path.join(REPO, "config", "igh_fclahyb.json")


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    return path


class Contract(unittest.TestCase):
    def test_ids_and_states(self):
        self.assertEqual(K.fid("copy", "Gar:LOC1"), "copy:Gar:LOC1")
        self.assertEqual(K.parse_fid("segment:Gar:Gar_IGH_02|V|C_gar_LG16:10-20"), ("segment", "Gar:Gar_IGH_02|V|C_gar_LG16:10-20"))
        with self.assertRaises(ValueError):
            K.fid("copy", "a b")
        with self.assertRaises(KeyError):
            K.fid("segment_group", "x")
        self.assertTrue(K.is_state("not assessed: x") and K.is_state("no group") and K.is_state("") and not K.is_state("N12.g1"))
        self.assertEqual(K.from_1based_closed(101, 200), (100, 200))
        self.assertEqual(K.variant_id("c", 5, "A", "<DEL>"), "variant:c:5:A:DEL")

    def test_a_missing_value_is_never_a_number(self):
        r = K.value_row("IND001", "copy:Gar:g", 0.2, "kmer_dosage", state="LOW_SIGNAL", missing_reason="few words")
        self.assertEqual((r["value"], r["raw_value"]), ("", 0.2))
        with self.assertRaises(ValueError):
            K.value_row("IND001", "copy:Gar:g", "", "kmer_dosage", state="NOT_FOUND")          # no reason
        with self.assertRaises(ValueError):
            K.value_row("IND001", "copy:Gar:g", "", "kmer_dosage")                             # VALUE without a value

    def test_table_form_round_trip(self):
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "t.tsv")
            K.write_tsv(p, [dict(a=1, b={"k": 1})], ["a", "b"], K.provenance("s"), ["c1"])
            rows, cols, prov, com = K.read_tsv(p, with_meta=True)
            self.assertEqual((rows[0]["a"], cols, prov["contract"], com), ("1", ["a", "b"], "weave-contract 0.1.0", ["# coordinates: 0-based half-open", "# c1"]))

    def test_same_names_as_the_shared_contract_when_it_is_on_disk(self):
        root = os.environ.get("WEAVESUITE", os.path.join(os.path.dirname(REPO), "WeaveSuite"))
        if not os.path.exists(os.path.join(root, "weavesuite", "contract.py")):
            self.skipTest("WeaveSuite contract not found")
        sys.path.insert(0, root)
        from weavesuite import contract as W
        for lev, pre, _rank in K.LEVEL_TABLE:
            self.assertEqual(W.PREFIX[lev], pre)
        self.assertEqual((K.FEATURE_COLS, K.LINK_COLS, K.XWALK_COLS, K.VALUE_COLS), (W.FEATURE_COLS, W.LINK_COLS, W.XWALK_COLS, W.VALUE_COLS))
        self.assertEqual((K.STATES, sorted(K.VALUE_TYPES)), (W.STATES, sorted(W.VALUE_TYPES)))
        self.assertEqual("weave-contract " + W.CONTRACT_VERSION, K.provenance("s")["contract"])


class Plugin(unittest.TestCase):
    def test_builtin_modules_load_and_offer_the_interface(self):
        reg = P.registry()
        for n in P.BUILTIN:
            d = P.describe(n, reg)
            self.assertEqual((d["state"], d["missing_required"], d["missing_requested"]), ("loaded", "", ""), n)

    def test_external_module_registers_from_a_file_and_a_broken_one_is_listed(self):
        with tempfile.TemporaryDirectory() as d:
            write(os.path.join(d, "ext", "othermod", "__init__.py"), 'NAME = "hogweave.other"\nVERSION = "0.0.1"\n')
            write(os.path.join(d, "ext", "othermod", "cli.py"),
                  'def add_subparser(sub):\n    p = sub.add_parser("other")\n    p.set_defaults(func=lambda a: 7)\n    return p\n')
            f = write(os.path.join(d, "modules.json"), json.dumps({"other": {"path": "ext", "entry": "othermod.cli"}, "broken": {"path": "ext", "entry": "nothere.cli"}}))
            reg = P.registry(f)
            a = P.describe("other", reg)
            self.assertEqual((a["state"], a["NAME"], a["VERSION"]), ("loaded", "hogweave.other", "0.0.1"))
            self.assertIn("CONTRACT", a["missing_requested"])
            self.assertTrue(P.describe("broken", reg)["state"].startswith("not loaded"))
            old = os.environ.get("HOGWEAVE_MODULES")
            os.environ["HOGWEAVE_MODULES"] = f
            try:
                self.assertEqual(CLI.main(["other"]), 7)                  # the command of the external module runs through the top-level parser
                with contextlib.redirect_stdout(io.StringIO()):
                    self.assertEqual(CLI.main(["broken"]), 3)             # and the broken one does not hide it
            finally:
                if old is None:
                    del os.environ["HOGWEAVE_MODULES"]
                else:
                    os.environ["HOGWEAVE_MODULES"] = old

    def test_check_kinds(self):
        with self.assertRaises(ValueError):
            P.check_row("x", "validation", 1, 1)
        s = P.summarise_checks([P.check_row("a", "by construction", 1, 1), P.check_row("b", "external known answer", 1, 2)])
        self.assertEqual([(r["n"], r["n_FAIL"]) for r in s], [(1, 0), (0, 0), (0, 0), (1, 1)])

    def test_selftests_of_every_module_pass(self):
        with contextlib.redirect_stdout(io.StringIO()) as out:
            rc = CLI.main(["selftest"])
        self.assertEqual(rc, 0, out.getvalue())
        self.assertNotIn("FAIL\t", out.getvalue())


GFF = """##gff-version 3
c1\t.\tgene\t101\t1000\t.\t+\t.\tID=g1
c1\t.\tmRNA\t101\t1000\t.\t+\t.\tID=t2;Parent=g1
c1\t.\texon\t101\t400\t.\t+\t.\tParent=t2
c1\t.\texon\t401\t500\t.\t+\t.\tParent=t2
c1\t.\tCDS\t201\t500\t.\t+\t.\tParent=t2
c1\t.\tmRNA\t101\t1000\t.\t+\t.\tID=t1;Parent=g1
c1\t.\texon\t101\t500\t.\t+\t.\tParent=t1
c1\t.\texon\t901\t1000\t.\t+\t.\tParent=t1
c1\t.\tCDS\t201\t500\t.\t+\t.\tParent=t1
c1\t.\tgene\t2001\t2600\t.\t-\t.\tID=g2
c1\t.\tmRNA\t2001\t2600\t.\t-\t.\tID=u1;Parent=g2
c1\t.\texon\t2001\t2090\t.\t-\t.\tParent=u1
c1\t.\texon\t2501\t2600\t.\t-\t.\tParent=u1
c1\t.\tCDS\t2001\t2090\t.\t-\t.\tParent=u1
c1\t.\tCDS\t2501\t2590\t.\t-\t.\tParent=u1
c1\t.\tgene\t3001\t3100\t.\t+\t.\tID=g3
c1\t.\tgene\t4001\t4100\t.\t+\t.\tID=g4
c1\t.\tlnc_RNA\t4001\t4100\t.\t+\t.\tID=n1;Parent=g4
c1\t.\texon\t4001\t4100\t.\t+\t.\tParent=n1
"""


class Transcripts(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.TemporaryDirectory()
        self.genes = TX.read_gff3(write(os.path.join(self.d.name, "a.gff3"), GFF))

    def tearDown(self):
        self.d.cleanup()

    def test_rule_steps(self):
        self.assertEqual(TX.choose_transcript([("b", 900, 1500), ("a", 600, 3000)]), "b")
        self.assertEqual(TX.choose_transcript([("b", 900, 1500), ("a", 900, 1400), ("c", 900, 1500)]), "b")
        self.assertEqual(TX.choose_transcript([("t2", 0, 137), ("t1", 0, 137)]), "t1")

    def test_exon_sum_decides_a_cds_tie_and_touching_exons_are_one(self):
        m = TX.model_of_gene("g1", self.genes["g1"])                      # t1 and t2: CDS 300 bp each; exons t1 = 500 bp, t2 = 400 bp (two touching lines = one exon)
        self.assertEqual((m["model_transcript"], m["decided_by"], m["cds_bp"], m["exon_bp"], m["n_exons"]), ("t1", "longest exon sum", 300, 500, 2))
        self.assertEqual(m["other_rule_transcript"], "t1")                # raw CDS tie -> lowest id: the same here
        x = {r["transcript_id"]: r for r in TX.tables(self.genes, "Gar")[1]}
        self.assertEqual(x["t2"]["n_exons"], 1)

    def test_fallbacks_and_noncoding(self):
        self.assertEqual(TX.model_of_gene("g3", self.genes["g3"])["model_transcript"], "g3:span")
        m = TX.model_of_gene("g4", self.genes["g4"])
        self.assertEqual((m["model_transcript"], m["cds_bp"], m["other_rule_transcript"]), ("n1", 0, ""))

    def test_one_copy_once_transcripts_kept(self):
        mrows, xrows = TX.tables(self.genes, "Gar")
        self.assertEqual(len(mrows), 4)                                    # four genes = four copies
        self.assertEqual(sum(r["copy_id"] == "Gar:g1" for r in xrows), 2)  # both transcripts of g1 stay in the crosswalk
        self.assertEqual([r["is_model_transcript"] for r in xrows if r["copy_id"] == "Gar:g1"], ["yes", "no"])

    def test_command_writes_tables_with_maturity(self):
        out = os.path.join(self.d.name, "o")
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(CLI.main(["transcripts", "model", "--gff", os.path.join(self.d.name, "a.gff3"), "--out", out, "--haplotype", "Gar"]), 0)
        rows, _c, prov, com = K.read_tsv(os.path.join(out, "model_transcripts.tsv"), with_meta=True)
        self.assertEqual(prov["maturity"], "TESTED")
        self.assertEqual(com[0], "# coordinates: 0-based half-open")
        self.assertTrue(com[1].startswith("# maturity: [TESTED]"))
        self.assertEqual({r["file"] for r in K.read_tsv(os.path.join(out, "EXPORT_MANIFEST.tsv"))}, {"model_transcripts.tsv", "copy_transcript_crosswalk.tsv"})


class RootRule(unittest.TestCase):
    def test_readings(self):
        f = RR.reading
        self.assertEqual(f("assigned_root_stable_group", "assigned", "N12.g1", "hog")[:3], ("root_stable_group", "N12.g1", "member_of_tree_group"))
        self.assertEqual(f("in_residual_group", "assigned", "N12.g2", "residual")[:3], ("residual_group", "N12.g2", "member_of_residual_group"))
        r = f("assigned_root_stable_group", "unresolved_by_root", "N12.g1", "hog")
        self.assertEqual(r[:3], ("unresolved_root_dependent", "", ""))
        self.assertIn("loss-aware roots only", r[3])
        self.assertEqual(f("in_residual_group", "unresolved_by_root", "N12.g2", "residual")[0], "unresolved_root_dependent")
        self.assertEqual(f("not_in_tree", "", "")[0], "not_assessed")
        self.assertEqual(f("unresolved_after_analysis", "unresolved_by_root", "N0.g9", "residual")[0], "unresolved")
        self.assertEqual(f("assigned_root_stable_group", "", "N12.g1", "hog", has_full_set_column=False)[0], "root_set_not_recorded")

    def test_a_table_of_the_author_rule_is_read_as_stored(self):
        sch = "MLREC|F_S01~abc|every_fewest_duplication_root|species_overlap|s80+95|residual_core_roots_all_configs|gfcgraph_0.7.7"
        self.assertEqual(RR.scheme_rule(sch.replace("_root|", "_root+outgroup|")), "author + outgroup root in the primary set (gfcgraph 0.7.6)")
        rows = [dict(copy_id="a", group_scheme=sch, assignment_state="assigned_root_stable_group", state_full_root_set="unresolved_by_root", group="N12.g1", group_kind="hog"),
                dict(copy_id="b", group_scheme=sch, assignment_state="unresolved_after_analysis", assignment_cause="unresolved_by_root", state_full_root_set="unresolved_by_root", group=""),
                dict(copy_id="c", group_scheme=sch.replace("fewest_duplication", "loss_aware"), assignment_state="assigned_root_stable_group", state_full_root_set="unresolved_by_root", group="N12.g2")]
        r = RR.apply(rows)
        self.assertEqual((r["a"]["stored_scheme_rule"], r["a"]["reading"], r["a"]["tree_group"]), ("author", "root_stable_group", "N12.g1"))   # midpoint disagrees: a sensitivity note only
        self.assertIn("differs under the sensitivity roots", r["a"]["reason"])
        self.assertEqual((r["b"]["reading"], r["b"]["tree_group"]), ("unresolved_root_dependent", ""))
        self.assertEqual((r["c"]["stored_scheme_rule"], r["c"]["reading"]), ("loss_aware", "unresolved_root_dependent"))                       # the older scheme: not released

    def test_tally_adds_up(self):
        rows = [dict(copy_id="a", assignment_state="assigned_root_stable_group", state_full_root_set="assigned", group="g"),
                dict(copy_id="b", assignment_state="assigned_root_stable_group", state_full_root_set="unresolved_by_root", group="g"),
                dict(copy_id="c", assignment_state="not_in_tree", state_full_root_set="", group="")]
        t = RR.tally(RR.apply(rows))
        self.assertEqual((sum(t.values()), t["root_stable_group"], t["unresolved_root_dependent"], t["not_assessed"]), (3, 1, 1, 1))


def planted_levels():
    base = dict(family="F", chrom="S_gar_1", strand="+", locus="LC|v|F|Gar|S_gar_1:101-900", locus_kind="cluster", locus_component="CM|v|all|c1", locus_n_members="3",
                tree_group_level="N12", component="K4.c0001", community="K4.m001", subset="F_S01")
    rows = [dict(base, copy_id="Gar:g1", hap="Gar", start="101", end="700", gene_id="g1", OG="OG1", HOG17r="OG1.N2.d001", HOG7="N2.HOG1", tree_group="N12.gaaa", tree_group_kind="hog"),
            dict(base, copy_id="Gar:g2", hap="Gar", start="2001", end="2600", strand="-", gene_id="g2", OG="OG1", HOG17r="OG1.N2.root", HOG7="not assessed: x",
                 tree_group="N12.gbbb [residual group: may hold more than one ancestral gene]", tree_group_kind="residual"),
            dict(base, copy_id="Mac:g1", hap="Mac", chrom="S_mac_1", start="11", end="90", gene_id="g1", OG="OG1", HOG17r="OG1.N2.d001", HOG7="N2.HOG1", tree_group="N12.gaaa",
                 tree_group_kind="hog", locus="LC|v|F|Mac|S_mac_1:11-90", locus_kind="single", locus_component="no component"),
            dict(base, copy_id="Gar:cand:S_gar_1:801-900:+", hap="Gar", start="801", end="900", gene_id="", OG="not assessed: copy without a protein in the OrthoFinder input",
                 HOG17r="not assessed: copy without a protein in the OrthoFinder input", HOG7="not assessed: x", tree_group="not assessed: not a tree input", tree_group_kind="no group")]
    b4 = [dict(copy_id="Gar:g1", assignment_state="assigned_root_stable_group", state_full_root_set="unresolved_by_root", group="N12.gaaa", group_kind="hog", microsynteny_vs_group="agrees"),
          dict(copy_id="Mac:g1", assignment_state="assigned_root_stable_group", state_full_root_set="assigned", group="N12.gaaa", group_kind="hog"),
          dict(copy_id="Gar:g2", assignment_state="in_residual_group", state_full_root_set="assigned", group="N12.gbbb", group_kind="residual"),
          dict(copy_id="Gar:cand:S_gar_1:801-900:+", assignment_state="not_in_tree", state_full_root_set="", group="", group_kind="")]
    dom = {"Gar:g1": [dict(database="Pfam", accession="PF00001", name="dom A", aa_start=1, aa_end=50)],
           "Gar:g2": [dict(database="Pfam", accession="PF00002", name="dom B", aa_start=1, aa_end=40), dict(database="Pfam", accession="PF00003", name="too long", aa_start=1, aa_end=400)]}
    return rows, b4, dom


class Exports(unittest.TestCase):
    def setUp(self):
        self.rows, self.b4, self.dom = planted_levels()
        self.res = EX.build(self.rows, self.b4, self.dom, scanned={"Gar:g1", "Gar:g2", "Mac:g1"})
        self.ann = {a["copy_id"]: a for a in self.res["annotation"]}
        self.feat = {f["feature_id"]: f for f in self.res["features"]}

    def test_levels_become_features_and_links(self):
        self.assertEqual(self.feat["copy:Gar:g1"]["start0"], 100)
        self.assertEqual((self.feat["cluster:LC|v|F|Gar|S_gar_1:101-900"]["start0"], self.feat["cluster:LC|v|F|Gar|S_gar_1:101-900"]["end"]), (100, 2600))    # span of the member copies, not the numbers in the id
        rel = {(l["child_id"], l["relation"], l["parent_id"]) for l in self.res["links"]}
        for x in [("copy:Gar:g1", "copy_of_gene", "gene:g1"), ("copy:Mac:g1", "copy_of_gene", "gene:g1"), ("copy:Gar:g1", "member_of_OG", "orthogroup:OG1"),
                  ("copy:Gar:g1", "member_of_HOG", "hog:OG1.N2.d001"), ("hog:OG1.N2.d001", "HOG_of_OG", "orthogroup:OG1"), ("copy:Gar:g1", "located_in_cluster", "cluster:LC|v|F|Gar|S_gar_1:101-900"),
                  ("cluster:LC|v|F|Gar|S_gar_1:101-900", "cluster_of_component", "component:CM|v|all|c1"), ("copy:Gar:g2", "member_of_residual_group", "tree_group:N12.gbbb"),
                  ("copy:Mac:g1", "member_of_tree_group", "tree_group:N12.gaaa"), ("domain:Gar:g1|Pfam|PF00001|1-50", "domain_of_copy", "copy:Gar:g1")]:
            self.assertIn(x, rel)
        self.assertTrue(all(c["result"] == "pass" for c in self.res["checks"]))

    def test_unresolved_over_loss_minimised_groups(self):
        a = self.ann["Gar:g1"]                                            # group under the loss-aware roots only
        self.assertEqual((a["tree_group"], a["tree_group_reading"], a["tree_group_of_the_stored_scheme"], a["microsynteny_vs_group"]), ("none: unresolved_root_dependent", "unresolved_root_dependent", "N12.gaaa", "agrees"))
        self.assertFalse(any(l["child_id"] == "copy:Gar:g1" and l["relation"].startswith("member_of_tree") for l in self.res["links"]))
        self.assertEqual(self.ann["Gar:g1"]["cluster"], "cluster:LC|v|F|Gar|S_gar_1:101-900")      # its locus evidence stays

    def test_states_are_never_groups(self):
        a = self.ann["Gar:cand:S_gar_1:801-900:+"]
        self.assertTrue(a["orthogroup"].startswith("not assessed") and a["hog"].startswith("not assessed") and a["gene"].startswith("not assessed"))
        self.assertEqual(sum(f["level"] == "orthogroup" for f in self.res["features"]), 1)
        self.assertEqual(self.ann["Mac:g1"]["cluster_state"], "single locus (not a cluster)")
        self.assertEqual(a["domain_state"], "not assessed: copy not in the domain table")
        self.assertEqual(self.ann["Mac:g1"]["domain_state"], "no domain row of the chosen databases (protein in the domain table)")

    def test_without_the_b4_table_the_reading_is_flagged(self):
        res = EX.build(self.rows)
        a = {x["copy_id"]: x for x in res["annotation"]}
        self.assertEqual((a["Gar:g1"]["tree_group_reading"], a["Gar:g2"]["tree_group_relation"]), ("root_set_not_recorded", "member_of_residual_group"))

    def test_hog_sources_are_not_merged(self):
        res = EX.build(self.rows, self.b4, hog_source="HOG7")
        a = {x["copy_id"]: x for x in res["annotation"]}
        self.assertEqual((a["Gar:g1"]["hog"], a["Gar:g1"]["hog_node"], a["Gar:g1"]["hog_other_source"]), ("hog:N2.HOG1", "N2", "HOG17r=OG1.N2.d001"))
        self.assertFalse(any(l["relation"] == "HOG_of_OG" for l in res["links"]))               # a 7-species HOG is not nested in a 17-species orthogroup

    def test_write_and_manifest(self):
        with tempfile.TemporaryDirectory() as d:
            n = EX.write(self.res, d)
            m = K.read_tsv(os.path.join(d, "EXPORT_MANIFEST.tsv"))
            self.assertEqual({r["maturity"] for r in m}, {"[TESTED]"})
            self.assertIn("sets/hog.tsv", {r["file"] for r in m})
            rows, cols, prov, com = K.read_tsv(os.path.join(d, "feature_annotation.tsv"), with_meta=True)
            self.assertEqual(cols[:8], P.ANNOT_BASE_COLS)
            self.assertEqual((len(rows), n["feature_annotation"], prov["maturity"]), (4, 4, "TESTED"))
            self.assertTrue(any("tree_group_* columns: [EXPERIMENTAL]" in c for c in com))

    def test_up_and_down(self):
        self.assertEqual(EX.members("orthogroup:OG1", self.res["links"], "copy"), ["copy:Gar:g1", "copy:Gar:g2", "copy:Mac:g1"])
        self.assertEqual(EX.members("component:CM|v|all|c1", self.res["links"], "copy"), ["copy:Gar:cand:S_gar_1:801-900:+", "copy:Gar:g1", "copy:Gar:g2"])
        up = EX.ancestors("domain:Gar:g1|Pfam|PF00001|1-50", EX.parents_map(self.res["links"]))
        self.assertEqual((up["copy:Gar:g1"], up["gene:g1"], up["orthogroup:OG1"]), (1, 2, 2))            # domain -> copy -> gene / orthogroup

    def test_aggregate_never_turns_missing_into_zero(self):
        v = [K.value_row("IND001", "copy:Gar:g1", 1.0, "kmer_dosage", estimator="e"), K.value_row("IND001", "copy:Mac:g1", 0.5, "kmer_dosage", estimator="e"),
             K.value_row("IND002", "copy:Gar:g1", 1.0, "kmer_dosage", estimator="e"),
             K.value_row("IND002", "copy:Mac:g1", "", "kmer_dosage", state="NOT_FOUND", missing_reason="no word counted", raw_value=0, estimator="e"),
             K.value_row("IND003", "copy:Gar:g1", 2.0, "kmer_dosage", estimator="e")]
        ag = {(r["fish_id"], r["feature_id"]): r for r in EX.aggregate(v, self.res["links"], ("gene",))}
        self.assertEqual((ag[("IND001", "gene:g1")]["state"], ag[("IND001", "gene:g1")]["value"]), ("VALUE", 1.5))
        b = ag[("IND002", "gene:g1")]
        self.assertEqual((b["state"], b["value"], b["raw_value"]), ("NOT_ASSESSED", "", 1.0))
        self.assertIn("NOT_FOUND 1", b["missing_reason"])
        self.assertIn("no row 1", ag[("IND003", "gene:g1")]["missing_reason"])                    # a member without a row is not a zero either
        self.assertEqual(EX.aggregate(v, self.res["links"], ("gene",), stat="mean")[0]["value"], 0.75)


class ReissueIds(unittest.TestCase):
    ROWS = [dict(copy_id="Gar:LOC1", chromosome="c1", start="10", end="90"),                                   # a gene id: not a candidate id
            dict(copy_id="Gar:wl06_h1:c1:100-200:+", chromosome="c1", start="100", end="200"),                 # agrees with its row
            dict(copy_id="Gar:wl06_h1:c1:300-400:+", chromosome="c1", start="300", end="480"),                 # merged with a later record
            dict(copy_id="Mac:braker3:c2:501-600:-", chromosome="c2", start="501", end="601"),                 # 1 bp
            dict(copy_id="Mac:wl06_h1:c2:700-800:+", chromosome="c2", start="650", end="900"),                 # new id would collide with the next row
            dict(copy_id="Mac:wl06_h1:c2:650-900:+", chromosome="c2", start="650", end="900")]

    def test_plan(self):
        pl, n = RI.plan(self.ROWS)
        self.assertEqual((n["candidate_ids"], n["differing"], n["to_reissue"], n["candidate_ids_with_a_strand"]), (5, 3, 2, 5))
        self.assertEqual(RI.plan([dict(copy_id="Gar:lifton_pseudogene:c1:5-9:.", chromosome="c1", start="5", end="12")])[1]["differing_with_a_strand"], 0)   # a record without a strand is a candidate id too
        by = {p["old_copy_id"]: p for p in pl}
        a = by["Gar:wl06_h1:c1:300-400:+"]
        self.assertEqual((a["new_copy_id"], a["difference_class"], a["end_difference"]), ("Gar:wl06_h1:c1:300-480:+", "row interval contains the id interval", -80))
        self.assertEqual(by["Mac:braker3:c2:501-600:-"]["difference_class"], "one end differs by 1 bp")
        self.assertTrue(by["Mac:wl06_h1:c2:700-800:+"]["state"].startswith("not reissued"))                    # never two copies under one id
        self.assertNotIn("Gar:LOC1", by)
        al = RI.alias_rows(pl, "copies.tsv")
        self.assertEqual({(x["feature_id"], x["native_id"]) for x in al}, {("copy:Gar:wl06_h1:c1:300-480:+", "Gar:wl06_h1:c1:300-400:+"), ("copy:Mac:braker3:c2:501-601:-", "Mac:braker3:c2:501-600:-")})

    def test_export_uses_the_new_id_and_keeps_the_old_one_as_an_alias(self):
        rows, b4, dom = planted_levels()
        rows[3] = dict(rows[3], copy_id="Gar:cand:S_gar_1:801-880:+")                                          # the row says 801-900
        b4[3] = dict(b4[3], copy_id="Gar:cand:S_gar_1:801-880:+")
        pl, _ = RI.plan(rows, contig_col="chrom")
        res = EX.build(rows, b4, dom, id_map=RI.mapping(pl))
        ids = {f["feature_id"] for f in res["features"] if f["level"] == "copy"}
        self.assertIn("copy:Gar:cand:S_gar_1:801-900:+", ids)
        self.assertNotIn("copy:Gar:cand:S_gar_1:801-880:+", ids)
        x = [r for r in res["crosswalk"] if r["feature_id"] == "copy:Gar:cand:S_gar_1:801-900:+"][0]
        self.assertEqual(x["native_id"], "Gar:cand:S_gar_1:801-880:+")
        self.assertTrue(x["note"].startswith("alias"))
        self.assertEqual(next(a for a in res["annotation"] if a["feature_id"] == "copy:Gar:cand:S_gar_1:801-900:+")["copy_id"], "Gar:cand:S_gar_1:801-880:+")   # joins to the stored tables
        self.assertTrue(all(c["result"] == "pass" for c in res["checks"]))

    def test_command_writes_plan_aliases_and_checks(self):
        with tempfile.TemporaryDirectory() as d:
            cols = ["copy_id", "chromosome", "start", "end"]
            TAB, NL = chr(9), chr(10)
            p = write(os.path.join(d, "copies.tsv"), TAB.join(cols) + NL + "".join(TAB.join(r[c] for c in cols) + NL for r in self.ROWS))
            with contextlib.redirect_stdout(io.StringIO()):
                rc = CLI.main(["export", "reissue-ids", "--copies", p, "--out", os.path.join(d, "o"), "--expect-candidates", "5", "--expect-differing", "3"])
                bad = CLI.main(["export", "reissue-ids", "--copies", p, "--out", os.path.join(d, "o2"), "--expect-differing", "4"])
            self.assertEqual((rc, bad), (0, 1))                                                                # NEG-: a recorded count that is not met fails the command
            self.assertEqual(len(K.read_tsv(os.path.join(d, "o", "crosswalk_aliases.tsv"))), 2)
            self.assertEqual({r["maturity"] for r in K.read_tsv(os.path.join(d, "o", "EXPORT_MANIFEST.tsv"))}, {"[TESTED]"})


class SetsAndDomains(unittest.TestCase):
    def test_aa_to_blocks_on_both_strands(self):
        self.assertEqual(ST.aa_to_blocks([(200, 500)], "+", 1, 50), [(200, 350)])
        self.assertEqual(ST.aa_to_blocks([(100, 190), (400, 490)], "+", 21, 40), [(160, 190), (400, 430)])          # crosses the intron
        self.assertEqual(ST.aa_to_blocks([(2000, 2090), (2500, 2590)], "-", 1, 40), [(2060, 2090), (2500, 2590)])   # minus strand: starts at the high end
        self.assertIsNone(ST.aa_to_blocks([(200, 500)], "+", 1, 101))

    def test_variants_reach_domain_copy_gene_and_groups(self):
        rows, b4, dom = planted_levels()
        res = EX.build(rows, b4, dom)
        with tempfile.TemporaryDirectory() as d:
            genes = {"Gar": TX.read_gff3(write(os.path.join(d, "a.gff3"), GFF.replace("c1\t", "S_gar_1\t")))}
            ok, bad = ST.map_domains(res["features"], genes)
            self.assertEqual((ok, bad), (2, 1))                           # the 400-residue domain does not fit the CDS: kept, with its reason
            f = {x["feature_id"]: x for x in res["features"]}
            self.assertEqual((f["domain:Gar:g1|Pfam|PF00001|1-50"]["start0"], f["domain:Gar:g1|Pfam|PF00001|1-50"]["end"]), (200, 350))
            self.assertEqual(f["domain:Gar:g2|Pfam|PF00002|1-40"]["attributes"]["blocks"], [[2060, 2090], [2500, 2590]])
            self.assertIn("not mapped", f["domain:Gar:g2|Pfam|PF00003|1-400"]["coordinate_note"])
            v = write(os.path.join(d, "v.tsv"), "contig\tpos\tref\talt\nS_gar_1\t250\tA\tG\nS_gar_1\t600\tC\tT\nS_gar_1\t2300\tG\tA\nS_gar_1\t5000\tG\tA\nS_gar_1\t2085\tGAAAAAAAAA\tG\n")
            vs = ST.read_variants(v)
            got = ST.assign(vs, res["features"], res["links"])
            by = {}
            for r in got:
                by.setdefault(r["variant_id"], set()).add(r["feature_id"])
            self.assertEqual(by["variant:S_gar_1:250:A:G"], {"domain:Gar:g1|Pfam|PF00001|1-50", "copy:Gar:g1", "gene:g1", "orthogroup:OG1", "hog:OG1.N2.d001", "family:F",
                                                         "cluster:LC|v|F|Gar|S_gar_1:101-900", "component:CM|v|all|c1"})      # no tree group: Gar:g1 is root-dependent
            self.assertNotIn("domain:Gar:g1|Pfam|PF00001|1-50", by["variant:S_gar_1:600:C:T"])                              # in the copy, outside the domain
            self.assertIn("copy:Gar:g2", by["variant:S_gar_1:2300:G:A"])                                                # in the intron: the copy, not the domain blocks
            self.assertNotIn("domain:Gar:g2|Pfam|PF00002|1-40", by["variant:S_gar_1:2300:G:A"])
            self.assertIn("tree_group:N12.gbbb", by["variant:S_gar_1:2300:G:A"])
            self.assertNotIn("variant:S_gar_1:5000:G:A", by)                                                             # in no feature: in no set
            self.assertIn("domain:Gar:g2|Pfam|PF00002|1-40", by["variant:S_gar_1:2085:GAAAAAAAAA:G"])                       # a deletion that starts 5 bp before the block end
            out = os.path.join(d, "sets")
            ST.write_sets(got, out)
            sl = open(os.path.join(out, "regenie", "copy.setlist")).read().splitlines()
            self.assertIn("copy_Gar_g1\tS_gar_1\t250\tS_gar_1:250:A:G,S_gar_1:600:C:T", sl)
            self.assertIn("S_gar_1:250:A:G\tdomain_Gar_g1_Pfam_PF00001_1-50\tdomain", open(os.path.join(out, "regenie", "annotations.tsv")).read().splitlines())
            self.assertIn("M_domain\tdomain", open(os.path.join(out, "regenie", "masks.txt")).read().splitlines())
            self.assertTrue(open(os.path.join(out, "plink", "gene.set")).read().startswith("gene_g1\nS_gar_1:250:A:G\nS_gar_1:600:C:T\nEND\n"))
            self.assertIn("gene_g1 var S_gar_1:250:A:G S_gar_1:600:C:T", open(os.path.join(out, "saige", "gene.group")).read().splitlines())
            self.assertEqual({r["maturity"] for r in K.read_tsv(os.path.join(out, "EXPORT_MANIFEST.tsv"))}, {"[EXPERIMENTAL]"})

    def test_vcf_reader(self):
        with tempfile.TemporaryDirectory() as d:
            p = write(os.path.join(d, "x.vcf"), "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nc\t10\t.\tA\tG,T\t.\t.\t.\nc\t20\tDEL1\tN\t<DEL>\t.\t.\tSVTYPE=DEL;END=120\n")
            v = ST.read_variants(p)
            self.assertEqual([x["variant_id"] for x in v], ["variant:c:10:A:G", "variant:c:10:A:T", "variant:c:20:N:DEL"])
            self.assertEqual((v[2]["start0"], v[2]["end"]), (19, 120))


def planted_igh(d):
    """two haplotypes; A: V x4 (+), C (Cmu, +) 3' of them; B: the mirror image. One V of A is a P; one V-like candidate is not counted.
    Proteins: A v1 = B v4 ... so the order of the pairs is reversed on the contig and the same in the 5'->3' direction."""
    hdr = "hap\tchrom\tstart\tend\tstrand\tcls\tbest_ref\tfunctionality\tsegment\tlocus\trss\tprotein\n"
    P4 = ["MKT" + c * 70 for c in "ACDE"]
    a = "".join("A\tS_a_1\t%d\t%d\t+\tIGH\tIGH|V|IGHV1-%d_01|Danio_rerio|V-REGION|1\t%s\tTrue\tA_IGH_01\tcanonical\t%s\n" % (1000 * i + 1, 1000 * i + 300, i, "P" if i == 2 else "F", P4[i - 1]) for i in range(1, 5))
    a += "A\tS_a_1\t900001\t900300\t+\tIGH\tx|y|z|w\tORF\tFalse\t\tabsent\tMKT\n"
    a += "A\tS_a_2\t1\t300\t+\tTRB\tTRB|V|TRBV1_01|Danio_rerio|V-REGION|1\tF\tTrue\tA_TRB_02\tcanonical\tMKT\n"
    b = "".join("B\tS_b_1\t%d\t%d\t-\tIGH\tIGH|V|IGHV1-%d_01|Danio_rerio|V-REGION|1\tF\tTrue\tB_IGH_01\tcanonical\t%s\n" % (1000 * i + 1, 1000 * i + 300, i, P4[4 - i]) for i in range(1, 5))
    chdr = "hap\tchrom\tstart\tend\tstrand\tcls\tgene\tbest_ref\tbest_pid\tbits\tn_hits\n"
    ca = "A\tS_a_1\t6001\t7000\t+\tIGH\tIGHM\tr\t50\t100\t5\n"
    cb = "B\tS_b_1\t101\t900\t-\tIGH\tIGHM\tr\t50\t100\t5\n"
    j = "hap\tregion\tchrom\tpos\tstrand\tlength\tbest_IMGT_IGHJ\nA\tCmu\tS_a_1\t5501\t+\t40\tIGHJ1*01|Danio\nB\tCmu\tS_b_1\t960\t-\t40\tIGHJ1*01|Danio\n"
    dels = "id\ts\te\tsize\tn00\tn01\tn11\tD01\tD11\tnV\tV\tdepth_supported\nDEL1\t1900\t2400\t500\t2\t1\t0\t0.5\tNone\t1\t2001:P\tTrue\nDEL2\t3950\t4100\t150\t3\t0\t0\tNone\tNone\t1\t4001:F\tFalse\nDEL3\t8000\t8100\t100\t3\t0\t0\tNone\tNone\t0\t\tFalse\n"
    gt = "CHROM\tPOS\tEND\tID\tSVLEN\tIND001\tIND002\tIND003\nS_a_1\t1900\t2400\tDEL1\t.\t0/0\t0/1\t./.\nS_a_1\t3950\t4100\tDEL2\t.\t0/0\t0/1\t0/0\nS_a_1\t8000\t8100\tDEL3\t.\t0/0\t0/0\t0/0\n"
    f = {n: write(os.path.join(d, n), t) for n, t in (("A_V.tsv", hdr + a), ("B_V.tsv", hdr + b), ("A_C.tsv", chdr + ca), ("B_C.tsv", chdr + cb), ("J.tsv", j), ("DEL.tsv", dels), ("GT.tsv", gt))}
    exp = {"label": "planted", "checks": [{"key": "A IGH locus V", "expected": 4, "source": "planted"}, {"key": "A IGH locus F/ORF/P", "expected": "3/0/1", "source": "planted"},
                                           {"key": "A V-like candidates not counted", "expected": 1, "source": "planted"},
                                           {"key": "arrangement A_IGH_01 vs B_IGH_01", "expected": "mirror image (reverse order, opposite strands)", "source": "planted"},
                                           {"key": "deletions V segments overlapped", "expected": 1, "source": "planted"}]}
    write(os.path.join(d, "exp.json"), json.dumps(exp))
    cfg = {"class": "IGH", "haplotypes": {"A": {"v_calls": f["A_V.tsv"], "c_calls": f["A_C.tsv"]}, "B": {"v_calls": f["B_V.tsv"], "c_calls": f["B_C.tsv"]}}, "j_calls": f["J.tsv"],
           "locus_pairs": [["A_IGH_01", "B_IGH_01"]], "c_roles": {"A": [{"role": "Cmu", "start": 6001, "end": 7000}], "B": [{"role": "Cmu", "start": 101, "end": 900}]},
           "deletions": {"calls": f["DEL.tsv"], "gt_matrix": f["GT.tsv"], "frame_haplotype": "A"}, "min_anchors": 3, "n_label_permutations": 20, "n_order_permutations": 50, "expected": "exp.json"}
    return write(os.path.join(d, "cfg.json"), json.dumps(cfg))


class ComplexLocusAndIgH(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.TemporaryDirectory()
        self.b = IGH.Build(IGH.load_config(planted_igh(self.d.name)), log=lambda *a: None).run()
        self.seg = {s["segment_id"]: s for s in self.b.class_segments}

    def tearDown(self):
        self.d.cleanup()

    def test_segments_loci_and_states(self):
        self.assertEqual(len(self.seg), 12)                               # 4 V + C + J per haplotype; the TRB segment is not a segment of the class
        self.assertIn("segment:A:A_IGH_01|V|S_a_1:1000-1300", self.seg)             # 1-based 1001-1300 -> 0-based half-open
        n = self.b.summary_numbers()
        self.assertEqual((n["A IGH locus V"], n["A IGH locus F/ORF/P"], n["A IGH locus J"], n["A IGH locus C regions"], n["A V-like candidates not counted"]), (4, "3/0/1", 1, 1, 1))
        self.assertTrue(n["A IGH D segments"].startswith("not assessed"))
        L = self.b.loci["A_IGH_01"]
        self.assertEqual((L["start0"], L["end"], L["extended_end"]), (1000, 4300, 7000))       # the locus span is the V span; C and J are attached
        self.assertTrue(all(s["orthogroup"].startswith("not assessed") for s in self.seg.values()))
        self.assertEqual(self.seg["segment:A:A_IGH_01|C|S_a_1:6000-7000"]["role"], "Cmu")

    def test_mirror_arrangement_and_order(self):
        n = self.b.summary_numbers()
        self.assertEqual(n["arrangement A_IGH_01 vs B_IGH_01"], "mirror image (reverse order, opposite strands)")
        self.assertEqual(CL.signature(self.b.blocks["A_IGH_01"], True), "Vx4 | J[J of Cmu]+x1 | C[Cmu]+x1")
        self.assertEqual(self.seg["segment:B:B_IGH_01|V|S_b_1:4000-4300"]["rank_5to3"], 1)                # minus-strand locus: the segment with the highest coordinate is first in the 5'->3' direction
        self.assertEqual(self.seg["segment:B:B_IGH_01|V|S_b_1:4000-4300"]["rank_on_contig"], 6)

    def test_pairs(self):
        if "parasail" not in self.b.pair_method:
            self.skipTest("parasail not installed")
        ps = self.b.pairs["IGH|A_IGH_01+B_IGH_01"]
        self.assertEqual(len(ps), 4)
        self.assertEqual({(p["a"]["start0"], p["b"]["start0"]) for p in ps}, {(1000, 4000), (2000, 3000), (3000, 2000), (4000, 1000)})
        s = self.b.pair_summary["IGH|A_IGH_01+B_IGH_01"]
        self.assertEqual((s["collinear_chain"], round(s["spearman_rho"], 3)), (4, 1.0))        # same order in the 5'->3' direction of both loci
        self.assertEqual(self.seg["segment:A:A_IGH_01|V|S_a_1:1000-1300"]["partner"], "segment:B:B_IGH_01|V|S_b_1:4000-4300")
        self.assertEqual(self.seg["segment:A:A_IGH_01|C|S_a_1:6000-7000"]["pair_state"], "not assessed: no pairing step for C segments")

    def test_per_fish_values_and_measurability(self):
        v = {(r["fish_id"], r["feature_id"]): r for r in self.b.values}
        sid = "segment:A:A_IGH_01|V|S_a_1:2000-2300"
        self.assertEqual([(v[(f, sid)]["state"], v[(f, sid)]["value"]) for f in ("IND001", "IND002", "IND003")], [("VALUE", 0), ("VALUE", 1), ("NOT_CALLED", "")])
        low = v[("IND002", "segment:A:A_IGH_01|V|S_a_1:4000-4300")]
        self.assertEqual((low["state"], low["value"]), ("LOW_SIGNAL", ""))                      # call without depth support: no number
        self.assertEqual(v[("IND002", "variant:S_a_1:3950:N:DEL")]["raw_value"], 1)
        m = {r["segment_id"]: r for r in self.b.measurability}
        self.assertEqual((m[sid]["state"], m["segment:A:A_IGH_01|V|S_a_1:1000-1300"]["state"], m["segment:B:B_IGH_01|V|S_b_1:1000-1300"]["state"]), ("VALUE", "NOT_ASSESSED", "NOT_TESTABLE"))
        self.assertTrue(all(r["value"] == "" for r in self.b.values if r["state"] != "VALUE"))

    def test_checks_controls_and_files(self):
        self.assertEqual([c["check"] for c in self.b.checks if c["result"] != "pass"], [])
        self.assertEqual({c["check_kind"] for c in self.b.checks}, set(P.CHECK_KINDS))
        out = os.path.join(self.d.name, "out")
        n = self.b.write(out)
        m = {r["file"]: r["maturity"] for r in K.read_tsv(os.path.join(out, "EXPORT_MANIFEST.tsv"))}
        self.assertEqual((m["segments.tsv"], m["arrangement.tsv"], m["values.tsv"]), ("[TESTED]", "[EXPERIMENTAL]", "[EXPERIMENTAL]"))
        rows, cols, prov, com = K.read_tsv(os.path.join(out, "feature_annotation.tsv"), with_meta=True)
        self.assertEqual((cols[:8], len(rows)), (P.ANNOT_BASE_COLS, 12))
        cnt = K.read_tsv(os.path.join(out, "counts.tsv"))
        self.assertTrue(any(r["segment_type"] == "D" and r["n"] == "" and r["state"].startswith("not assessed") for r in cnt))       # D is a state, never 0
        links = K.read_tsv(os.path.join(out, "links.tsv"))
        self.assertIn(("cluster:A_IGH_01", "component:IGH|A_IGH_01+B_IGH_01"), {(l["child_id"], l["parent_id"]) for l in links})
        self.assertEqual(EX.members("family:IGH", links, "segment").__len__(), 12)
        self.assertIn(("variant:S_a_1:1900:N:DEL", "segment:A:A_IGH_01|V|S_a_1:2000-2300"), {(l["child_id"], l["parent_id"]) for l in links})

    def test_neg_controls_fail_when_there_is_no_structure(self):
        # NEG- of the NEG-: pairs in random order must NOT pass the order control
        import random
        rng = random.Random(1)
        ys = list(range(40))
        rng.shuffle(ys)
        r = CL.neg_order_permutation(list(zip(range(40), ys)), 200, 1)
        self.assertNotEqual(r["n_permuted_ge_observed"], "0; 0")
        ordered = CL.neg_order_permutation([(i, i) for i in range(40)], 200, 1)
        self.assertEqual(ordered["n_permuted_ge_observed"], "0; 0")


class Maturity(unittest.TestCase):
    def test_exactly_one_label_per_row(self):
        rows = MT.table()
        self.assertTrue(all(r["maturity"] in ("[TESTED]", "[EXPERIMENTAL]", "[METHOD NOT YET CORRECT]") and r["reason"] for r in rows))
        keys = [(r["module"], r["step"]) for r in rows]
        self.assertEqual(len(keys), len(set(keys)))
        with self.assertRaises(ValueError):
            MT.tag("VALIDATED")

    def test_caution_is_printed_for_method_not_yet_correct(self):
        err = io.StringIO()
        with contextlib.redirect_stderr(err), contextlib.redirect_stdout(io.StringIO()):
            MT.announce("igh", "D segments")
            MT.announce("igh", "build: segments")
        self.assertEqual(err.getvalue().count("CAUTION [METHOD NOT YET CORRECT]"), 1)

    def test_not_correct_file_carries_the_caution_line(self):
        with tempfile.TemporaryDirectory() as d:
            W = MT.Writer(d, MT.lookup("igh", "D segments"))
            with contextlib.redirect_stderr(io.StringIO()) as err:
                W(os.path.join(d, "x.tsv"), [dict(a=1)], ["a"])
                W.finish()
            _r, _c, prov, com = K.read_tsv(os.path.join(d, "x.tsv"), with_meta=True)
            self.assertTrue(com[1].startswith("# CAUTION [METHOD NOT YET CORRECT]"))
            self.assertEqual(prov["maturity"], "METHOD_NOT_YET_CORRECT")
            self.assertIn("CAUTION", err.getvalue())


@unittest.skipUnless(os.path.exists(IGH_CONFIG) and all(os.path.exists(h["v_calls"]) for h in json.load(open(IGH_CONFIG, encoding="utf-8"))["haplotypes"].values()),
                     "germline scan tables of the author's disks not found")
class IgHRegressionREAL(unittest.TestCase):
    """POS-: the IgH numbers of manuscript MS1 recomputed from the scan tables (config/igh_ms1_expected.json); NEG-: permutations"""
    @classmethod
    def setUpClass(cls):
        K.memory_gate(1200, log=lambda *a: None)
        cls.b = IGH.Build(IGH.load_config(IGH_CONFIG), log=lambda *a: None).run()

    def test_pos_every_expected_number_is_reproduced(self):
        ext = [c for c in self.b.checks if c["check_kind"] == "external known answer"]
        self.assertGreaterEqual(len(ext), 28)
        self.assertEqual([(c["check"], c["expected"], c["observed"]) for c in ext if c["result"] != "pass"], [])

    def test_bookkeeping_checks(self):
        self.assertEqual([c["check"] for c in self.b.checks if c["result"] != "pass"], [])

    def test_neg_controls(self):
        self.assertGreaterEqual(len(self.b.controls), 3)
        self.assertEqual([c["control"] for c in self.b.controls if c["result"] != "pass"], [])

    def test_neg_wrong_class_does_not_reproduce(self):
        # NEG-: the same rule on another receptor class must not give the IgH numbers
        cfg = dict(IGH.load_config(IGH_CONFIG), **{"class": "TRB", "locus_pairs": [], "deletions": None, "j_calls": None})
        b = IGH.Build(cfg, log=lambda *a: None).run(controls=False)
        ext = [c for c in b.checks if c["check_kind"] == "external known answer" and "IGH locus V" in c["check"]]
        self.assertTrue(ext and all(c["result"] == "FAIL" for c in ext))


if __name__ == "__main__":
    unittest.main()

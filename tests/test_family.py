"""Tests of the family run (hogweave_modules/family.py) and of the guard route of the launcher (guardroute.py); lane WL142, MS15 / MS07.

Planted data with answers written by hand. Two classes read project tables (REAL_*) and are skipped when those tables are absent.
    python -B -X utf8 -m unittest tests.test_family -v          (from the repository root; under 1 min)
"""
import contextlib
import csv
import io
import json
import os
import sys
import tempfile
import unittest

sys.dont_write_bytecode = True
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
from hogweave_modules import family as F, contract as K, cli as CLI, guardroute as GR, plugin as P  # noqa: E402

NOGUARD = ["--guard-config", "none"]


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    return path


def run(argv):
    buf, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(err):
        rc = CLI.main(argv)
    return rc, buf.getvalue() + err.getvalue()


GFF = """##gff-version 3
c1\tLiftOn\tgene\t101\t200\t.\t+\t.\tID=gene-A;Name=A
c1\tLiftOn\tmRNA\t101\t200\t.\t+\t.\tID=rna-A1;Parent=gene-A
c1\tLiftOn\texon\t101\t150\t.\t+\t.\tParent=rna-A1
c1\tLiftOn\tCDS\t111\t150\t.\t+\t0\tParent=rna-A1
c1\tLiftOn\texon\t171\t200\t.\t+\t.\tParent=rna-A1
c1\tLiftOn\tpseudogene\t1001\t1100\t.\t-\t.\tID=gene-B;Name=B
c1\tLiftOn\tgene\t5001\t5100\t.\t+\t.\tID=gene-NOTWANTED
"""


class Units(unittest.TestCase):
    def test_label_and_text_refused(self):
        rows = [dict(unit_id="U1", copy_id="Gar:A", membership_basis="orthogroup:OG1"),
                dict(unit_id="U1", copy_id="Gar:B", membership_basis="legacy_label:GFC001"),
                dict(unit_id="U1", copy_id="Gar:C", membership_basis="orthogroup:trace amine receptor"),
                dict(unit_id="trim16 like", copy_id="Gar:D", membership_basis="orthogroup:OG1"),
                dict(unit_id="U1", copy_id="LOC1", membership_basis="orthogroup:OG1"),
                dict(unit_id="U1", copy_id="Gar:A", membership_basis="orthogroup:OG1"),
                dict(unit_id="U1", copy_id="Gar:E", membership_basis="description:TRIM")]
        ok, bad, seeded = F.check_units(rows)
        self.assertEqual([r["copy_id"] for r in ok], ["Gar:A"])
        self.assertEqual([b[0] for b in bad], [2, 3, 4, 5, 6, 7])
        self.assertFalse(seeded)
        ok, bad, seeded = F.check_units(rows[:2], allow_label_seeded=True)
        self.assertEqual((len(ok), len(bad), seeded), (2, 0, True))

    def test_table_without_columns_refused(self):
        with tempfile.TemporaryDirectory() as d:
            p = write(os.path.join(d, "u.tsv"), "unit_id\tcopy_id\nU1\tGar:A\n")
            rc, out = run(["family", "units", "--units", p, "--out", os.path.join(d, "o")] + NOGUARD)
            self.assertEqual(rc, F.EXIT_REFUSED)
            self.assertIn("membership_basis", out)


class Coordinates(unittest.TestCase):
    def test_table_without_base_refused(self):
        with tempfile.TemporaryDirectory() as d:
            p = write(os.path.join(d, "cat.tsv"), "copy_id\tunit_ids\tcontig\tstart0\tend\nGar:A\tU1\tc1\t0\t10\n")
            with self.assertRaises(F.FamilyError):
                F.read_catalogue(p)
            q = write(os.path.join(d, "cat1.tsv"), "# coordinates: 1-based closed\ncopy_id\tunit_ids\tcontig\tstart\tend\nGar:A\tU1\tc1\t1\t10\n")
            rows, _ = F.read_catalogue(q)
            self.assertEqual((rows[0]["start0"], rows[0]["end"]), (0, 10))

    def test_b4_base_must_be_stated(self):
        with self.assertRaises(F.FamilyError):
            F.read_b4(".", "TRIM", "")


class Catalogue(unittest.TestCase):
    def test_round0_model_sources_only(self):
        with tempfile.TemporaryDirectory() as d:
            g = write(os.path.join(d, "g.gff3"), GFF)
            u = write(os.path.join(d, "u.tsv"), "unit_id\tcopy_id\tmembership_basis\nU1\tGar:A\torthogroup:OG1\nU1\tGar:B\torthogroup:OG1\nU1\tGar:Z\torthogroup:OG1\n")
            o = os.path.join(d, "o")
            rc, out = run(["family", "catalogue", "--units", u, "--model", "lifton=Gar=" + g, "--out", o] + NOGUARD)
            self.assertEqual(rc, 0, out)
            rows, cols, prov, com = K.read_tsv(os.path.join(o, "catalogue.tsv"), with_meta=True)
            by = {r["copy_id"]: r for r in rows}
            self.assertEqual(sorted(by), ["Gar:A", "Gar:B"])
            self.assertEqual((by["Gar:A"]["start0"], by["Gar:A"]["end"], by["Gar:A"]["model_transcript"], by["Gar:A"]["cds_bp"]), ("100", "200", "rna-A1", "40"))
            self.assertEqual(by["Gar:B"]["source_feature_type"], "pseudogene")
            self.assertEqual([r["copy_id"] for r in K.read_tsv(os.path.join(o, "not_in_model_source.tsv"))], ["Gar:Z"])
            self.assertTrue(any(c.startswith("# guard: RAW / UNBOUND") for c in com))
            self.assertTrue(os.path.isfile(os.path.join(o, "GUARD_MANIFEST_catalogue.json")))
            rec = write(os.path.join(d, "rec.tsv"), "# coordinates: 0-based half-open\ncopy_id\tunit_id\tcontig\tstart0\tend\tstrand\tquery_set_id\nGar:x1\tU1\tc1\t3000\t3100\t+\tQ1\n")
            rc, out = run(["family", "catalogue", "--units", u, "--model", "lifton=Gar=" + g, "--recovered", rec, "--out", o] + NOGUARD)
            self.assertEqual(rc, F.EXIT_REFUSED, "round 0 must refuse recovered intervals")
            rc, out = run(["family", "catalogue", "--units", u, "--round", "1", "--previous", os.path.join(o, "catalogue.tsv"), "--recovered", rec, "--out", os.path.join(d, "r1")] + NOGUARD)
            self.assertEqual(rc, 0, out)
            r1 = {r["copy_id"]: r for r in K.read_tsv(os.path.join(d, "r1", "catalogue.tsv"))}
            self.assertEqual(sorted(r1), ["Gar:A", "Gar:B", "Gar:x1"])
            self.assertEqual(r1["Gar:x1"]["layer"], "recovered round 1 (query set Q1)")

    def test_label_seeded_marked(self):
        with tempfile.TemporaryDirectory() as d:
            g = write(os.path.join(d, "g.gff3"), GFF)
            u = write(os.path.join(d, "u.tsv"), "unit_id\tcopy_id\tmembership_basis\nGFC001\tGar:A\tlegacy_label:GFC001\n")
            rc, _ = run(["family", "catalogue", "--units", u, "--model", "lifton=Gar=" + g, "--out", os.path.join(d, "o")] + NOGUARD)
            self.assertEqual(rc, F.EXIT_REFUSED)
            rc, _ = run(["family", "catalogue", "--units", u, "--allow-label-seeded", "--model", "lifton=Gar=" + g, "--out", os.path.join(d, "o")] + NOGUARD)
            self.assertEqual(rc, 0)
            _, _, prov, com = K.read_tsv(os.path.join(d, "o", "catalogue.tsv"), with_meta=True)
            self.assertTrue(prov["label_seeded"])
            self.assertTrue(any("label-seeded" in c for c in com))


def cat_rows(spec):
    return [dict(copy_id="%s:%s" % (h, i), haplotype=h, unit_ids=u, contig=c, start0=s, end=e, count_eligible="yes") for i, h, u, c, s, e in spec]


class Clusters(unittest.TestCase):
    def test_gap_rule_of_record(self):
        # gap = start0 - running max end; exactly 500 000 joins, 500 001 splits; the running end is the maximum, not the last end
        cat = cat_rows([("a", "G", "U", "c", 0, 1000), ("b", "G", "U", "c", 100, 200), ("c", "G", "U", "c", 501_000, 501_100),
                        ("d", "G", "U", "c", 1_001_100, 1_001_200), ("e", "G", "U", "c", 2_000_000, 2_000_010), ("f", "G", "U", "d", 2_000_020, 2_000_030)])
        cl, mem, outside = F.call_clusters(cat, 500_000, 3)
        self.assertEqual([c["members"] for c in cl], ["G:a;G:b;G:c;G:d"])
        self.assertEqual(sorted((o["copy_id"], o["state"]) for o in outside), [("G:e", "single"), ("G:f", "single")])
        cl, _, outside = F.call_clusters(cat, 499_999, 3)
        self.assertEqual([c["members"] for c in cl], [])
        self.assertTrue({("G:a", "below minimum"), ("G:c", "single")} <= {(o["copy_id"], o["state"]) for o in outside})

    def test_per_unit_ids_and_loci(self):
        cat = cat_rows([("a", "G", "U1;U2", "c", 0, 10), ("b", "G", "U1;U2", "c", 20, 30), ("c", "G", "U1", "c", 40, 50), ("x", "G", "U2", "c", 45, 60),
                        ("p", "M", "U1", "c", 0, 10), ("q", "M", "U1", "c", 20, 30), ("r", "M", "U1", "c", 40, 50),
                        ("s", "M", "U1", "c", 900_000, 900_010), ("t", "M", "U1", "c", 900_020, 900_030), ("u", "M", "U1", "c", 900_040, 900_050),
                        ("v", "M", "U1", "c", 900_060, 900_070)])
        cl, mem, _ = F.call_clusters(cat, 500_000, 3)
        self.assertEqual(sorted((c["cluster_id"], c["n_members"]) for c in cl), [("U1_G_C01", 3), ("U1_M_C01", 4), ("U1_M_C02", 3), ("U2_G_C01", 3)])
        loci, n = F.merge_loci(cl, 0)
        self.assertEqual(sorted((l["haplotype"], l["n_clusters"]) for l in loci), [("G", 2), ("M", 1), ("M", 1)])
        loci, n = F.merge_loci(cl, 1_000_000, "largest")
        self.assertEqual((len(loci), n), (2, 3))
        loci, n = F.merge_loci(cl, 0, units_on_every_haplotype=True)
        self.assertEqual(n, 3)

    def test_mask_excludes(self):
        cat = cat_rows([("a", "G", "U", "c", 0, 10), ("b", "G", "U", "c", 20, 30), ("c", "G", "U", "c", 40, 50)])
        cl, _, outside = F.call_clusters(cat, 500_000, 3, mask={"c": [("c", 25, 26)]})
        self.assertEqual(cl, [])
        self.assertIn(("G:b", "excluded: overlaps an excluded interval"), {(o["copy_id"], o["state"]) for o in outside})

    def test_components_refuse_circular(self):
        cat = cat_rows([("a", "G", "U", "c", 0, 10), ("b", "G", "U", "c", 20, 30), ("c", "G", "U", "c", 40, 50),
                        ("a", "M", "U", "c", 0, 10), ("b", "M", "U", "c", 20, 30), ("c", "M", "U", "c", 40, 50)])
        cl, mem, _ = F.call_clusters(cat, 500_000, 3)
        with tempfile.TemporaryDirectory() as d:
            p = write(os.path.join(d, "a.tsv"), "copy_a\tcopy_b\tevidence\tdependency_class\nG:a\tM:a\tLiftOn transfer\tcircular\n")
            comp, unused = F.components(cl, mem, p)
            self.assertEqual((len(comp), unused), (2, 1))
            write(p, "copy_a\tcopy_b\tevidence\tdependency_class\nG:a\tM:a\treciprocal own-protein search\tindependent\n")
            comp, unused = F.components(cl, mem, p)
            self.assertEqual([(c["cluster_ids"], c["state"]) for c in comp], [("U_G_C01;U_M_C01", "matched across haplotypes")])

    def test_compare(self):
        cl = [dict(cluster_id="U_G_C01", unit_id="U", haplotype="G", start0=0, end=50)]
        mem = [dict(cluster_id="U_G_C01", copy_id=x) for x in ("G:a", "G:b", "G:c")]
        rec = {("U", "G"): [(frozenset(["G:a", "G:b", "G:c"]), 0, 50, "R1"), (frozenset(["G:x", "G:y", "G:z"]), 70, 90, "R2")]}
        rows, s = F.compare(cl, mem, rec)
        self.assertEqual((s["equal"], s["only in the record"], s["only in the new call"]), (1, 1, 0))


class VerifyFixes(unittest.TestCase):
    """the planted inputs of the independent verify of 18 Dec (WL142_TOOLS_ATTACKS_2026-12-18.tsv, planted_hw), copied here as text"""
    HEAD = "# coordinates: 0-based half-open\ncopy_id\thaplotype\trecord_id\tunit_ids\tcontig\tstart0\tend\tstrand\tcount_eligible\n"

    def test_same_copy_id_twice_refused(self):
        # planted_hw/cat_same_copy_twice.tsv: Gar:a twice made a cluster of 3 from 2 copies
        with tempfile.TemporaryDirectory() as d:
            p = write(os.path.join(d, "cat.tsv"), self.HEAD + "Gar:a\tGar\ta\tU1\tLG1\t0\t1000\t+\tyes\nGar:a\tGar\ta\tU1\tLG1\t0\t1000\t+\tyes\n"
                                                              "Gar:d\tGar\td\tU1\tLG1\t9000\t10000\t+\tyes\n")
            with self.assertRaises(F.FamilyError) as e:
                F.read_catalogue(p)
            self.assertIn("Gar:a", str(e.exception))
            rc, out = run(["family", "clusters", "--catalogue", p, "--out", os.path.join(d, "o")] + NOGUARD)
            self.assertEqual(rc, F.EXIT_REFUSED, out)
            self.assertIn("Gar:a", out)
            self.assertFalse(os.path.isfile(os.path.join(d, "o", "clusters.tsv")))

    def test_empty_key_list_is_raw_everywhere(self):
        # planted_hw/cat_empty.tsv + fake_guard.json: a config naming a folder with weavesuite/bridge.py but no guard; nothing is asked
        with tempfile.TemporaryDirectory() as d:
            suite = os.path.join(d, "fake_suite", "weavesuite")
            write(os.path.join(suite, "__init__.py"), "")
            write(os.path.join(suite, "bridge.py"), "# no guard\n")
            g = write(os.path.join(d, "fake_guard.json"), json.dumps(dict(weavesuite=os.path.join(d, "fake_suite"))))
            p = write(os.path.join(d, "cat_empty.tsv"), self.HEAD)
            o = os.path.join(d, "o")
            rc, out = run(["family", "clusters", "--catalogue", p, "--out", o, "--guard-config", g])
            self.assertEqual(rc, 0, out)
            m = json.load(open(os.path.join(o, "GUARD_MANIFEST_clusters.json"), encoding="utf-8"))
            self.assertEqual(m["mark"], "RAW / UNBOUND")
            for f in ("clusters.tsv", "cluster_members.tsv", "copies_outside_clusters.tsv", "loci.tsv", "MANIFEST_clusters.tsv"):
                _, _, prov, com = K.read_tsv(os.path.join(o, f), with_meta=True)
                self.assertEqual(prov["guard"], "RAW / UNBOUND", f)
                self.assertFalse(any("IDENTITY BOUND" in c for c in com), f)
            got = {x["file"]: x["md5"] for x in m["outputs"]}
            for f, h in got.items():
                self.assertEqual(h, F.md5(os.path.join(o, f)), "guard manifest md5 of %s is not the file written" % f)

    def test_page_mark_empty_key_list(self):
        from hogweave_modules import weaveguard as WG
        pg = WG.Page(".", "none")
        pg.why = ""                     # even with a guard that answered, no object asked = nothing bound
        self.assertEqual(pg.mark, "RAW / UNBOUND")

    def test_identical_coordinates_count_once(self):
        # hw01 two_copies_same_coordinates: two ids at one interval + one more copy = 2 distinct positions
        cat = cat_rows([("a", "G", "U", "c", 0, 1000), ("b", "G", "U", "c", 0, 1000), ("d", "G", "U", "c", 9000, 10000)])
        cl, _, outside = F.call_clusters(cat, 500_000, 3)
        self.assertEqual(cl, [])
        self.assertTrue(all(o["state"].startswith("below minimum (distinct intervals 2 of 3 ids)") for o in outside))
        cl, _, _ = F.call_clusters(cat, 500_000, 3, min_counts="ids")
        self.assertEqual([(c["n_members"], c["n_distinct_intervals"], c["identical_interval_members"]) for c in cl], [(3, 2, "G:a+G:b")])
        cat.append(dict(cat[2], copy_id="G:e", start0=20000, end=21000))
        cl, _, _ = F.call_clusters(cat, 500_000, 3)
        self.assertEqual([(c["n_members"], c["n_distinct_intervals"], c["identical_interval_members"]) for c in cl], [(4, 3, "G:a+G:b")])
        with tempfile.TemporaryDirectory() as d:
            p = write(os.path.join(d, "cat.tsv"), self.HEAD + "".join("%s\tG\t%s\tU\tc\t%d\t%d\t+\tyes\n" % (r["copy_id"], r["copy_id"][2:], r["start0"], r["end"]) for r in cat[:3]))
            rc, out = run(["family", "clusters", "--catalogue", p, "--min-counts", "ids", "--out", os.path.join(d, "o")] + NOGUARD)
            self.assertEqual(rc, 0, out)
            rows, _, prov, _ = K.read_tsv(os.path.join(d, "o", "clusters.tsv"), with_meta=True)
            self.assertEqual((len(rows), prov["parameters"]["min_counts"]), (1, "ids"))


class RunAndExport(unittest.TestCase):
    def planted_b4(self, d):
        """the planted B4 run folder of the repository (tests/fixtures/b4_planted; MANUAL section 3.3 gives its format)"""
        return os.path.join(REPO, "tests", "fixtures", "b4_planted")

    def test_run_from_stored_folder(self):
        with tempfile.TemporaryDirectory() as d:
            b4 = self.planted_b4(d)
            cfg = write(os.path.join(d, "run.json"), json.dumps(dict(guard_config="none", import_b4=dict(b4_dir=b4, family="FAM", b4_coordinates="1-based closed"),
                                                                     trees=dict(b4_dir=b4, family="FAM", b4_coordinates="1-based closed"))))
            o = os.path.join(d, "out")
            rc, out = run(["family", "run", "--config", cfg, "--out", o])
            self.assertEqual(rc, 0, out)
            self.assertEqual([r["step"] for r in K.read_tsv(os.path.join(o, "RUN_RECORD.tsv"))], ["import-b4", "levels", "clusters", "trees", "export"])
            cat = {r["copy_id"]: r for r in K.read_tsv(os.path.join(o, "catalogue.tsv"))}
            self.assertEqual(sorted(cat), ["Gar:A", "Gar:B", "Gar:wl06:c1:41-50:+", "Mac:E"])          # rejected and excluded copies are not unit members
            self.assertEqual((cat["Mac:E"]["start0"], cat["Mac:E"]["end"]), ("100", "200"))
            self.assertEqual((cat["Gar:A"]["start0"], cat["Gar:A"]["end"]), ("0", "10"))
            self.assertEqual([c["members"] for c in K.read_tsv(os.path.join(o, "clusters.tsv"))], ["Gar:A;Gar:B;Gar:wl06:c1:41-50:+"])
            tg = {r["copy_id"]: r for r in K.read_tsv(os.path.join(o, "tree_groups.tsv"))}
            self.assertEqual(tg["Gar:A"]["tree_group"], "N12.g1")
            self.assertEqual(tg["Gar:wl06:c1:41-50:+"]["state"], "not in a tree group: not_in_tree {no_protein}")
            lv = {r["copy_id"]: r for r in K.read_tsv(os.path.join(o, "levels.tsv"))}
            self.assertEqual((lv["Gar:A"]["hog"], lv["Gar:B"]["hog"][:10], lv["Gar:A"]["network"][:12]), ("N2.H1", "not found:", "not assessed"))
            links = K.read_tsv(os.path.join(o, "export", "links.tsv"))
            self.assertIn(("copy:Gar:A", "member_of_tree_group", "tree_group:N12.g1"), {(l["child_id"], l["relation"], l["parent_id"]) for l in links})
            self.assertIn(("copy:Gar:B", "located_in_cluster", "cluster:FAM_Gar_C01"), {(l["child_id"], l["relation"], l["parent_id"]) for l in links})
            self.assertIn(("copy:Mac:E", "member_of_residual_group", "tree_group:N12.g2"), {(l["child_id"], l["relation"], l["parent_id"]) for l in links})
            for step in ("import-b4", "levels", "clusters", "trees"):
                self.assertTrue(os.path.isfile(os.path.join(o, "GUARD_MANIFEST_%s.json" % step)), step)
            self.assertTrue(os.path.isfile(os.path.join(o, "export", "GUARD_MANIFEST_export.json")))
            self.assertIn("components.tsv", open(os.path.join(o, "outputs_not_produced.tsv"), encoding="utf-8").read())


class GuardRoute(unittest.TestCase):
    """every command of the launcher passes the guard (mutation check: remove the call in cli.main and this fails)"""

    def test_transcripts_model_gets_a_manifest(self):
        with tempfile.TemporaryDirectory() as d:
            g = write(os.path.join(d, "g.gff3"), GFF)
            o = os.path.join(d, "o")
            rc, out = run(["--guard-config", "none", "transcripts", "model", "--gff", g, "--haplotype", "Gar", "--out", o])
            self.assertEqual(rc, 0, out)
            p = os.path.join(o, "GUARD_MANIFEST_transcripts_model.json")
            self.assertTrue(os.path.isfile(p), "the postflight guard did not run")
            m = json.load(open(p, encoding="utf-8"))
            self.assertEqual((m["mark"], m["publication"], m["objects"]), ("RAW / UNBOUND", "blocked", 3))

    def test_every_command_is_routed(self):
        ap = CLI.build_parser()
        leaves = []

        def walk(p, path):
            subs = [a for a in p._actions if a.__class__.__name__ == "_SubParsersAction"]
            if not subs:
                leaves.append((path, p))
                return
            for s in subs:
                for name, q in s.choices.items():
                    walk(q, path + [name])
        walk(ap, [])
        self.assertGreater(len(leaves), 20)
        for path, p in leaves:
            d = p._defaults
            guarded = d.get("guarded_by_step") or path[0] in GR.EXEMPT or "_".join(path).replace("-", "_") in GR.EXEMPT_COMMANDS or any(a.dest == "out" for a in p._actions)
            self.assertTrue(guarded, "command %s has no guard route (no --out, not self-guarded, not exempt)" % " ".join(path))

    def test_main_calls_the_route(self):
        import inspect
        self.assertIn("GR.run(", inspect.getsource(CLI.main))


W33 = "F:/data/manuscript_ready/_worklines_2026-11-26/W33_family_graph_resolutions/work/membership_genome.tsv"
L21 = "F:/data/_WL_GFC_SD_closure_2026-11-29/L21_FC09_cluster_architecture/RESULTS/inputs_derived/clusters_bp_gap_500kb_v1.0.2_2026-12-01.tsv"
MASK = "D:/fClaHyb_v1.0.2_2026-11-29/MASK_INTERVALS_v1.0.2.bed"


@unittest.skipUnless(all(os.path.isfile(p) for p in (W33, L21, MASK)), "tables of record not on this machine")
class REAL_ClusterParity(unittest.TestCase):
    """MS07: the cluster call reproduces the 652 label clusters of the table of record (W33 membership, v1.0.2 mask) member by member"""

    def test_parity(self):
        csv.field_size_limit(10 ** 9)
        rows = list(csv.DictReader([l for l in open(W33, encoding="utf-8") if not l.startswith("#")], delimiter="\t"))
        cat = {}
        for r in rows:
            c = "%s:%s" % (r["hap"], r["gid"])
            x = cat.setdefault(c, dict(copy_id=c, haplotype=r["hap"], contig=r["chrom"], start0=int(r["start"]) - 1, end=int(r["end"]), units=set(), count_eligible="yes"))
            x["units"].add(r["gfc_id"])
        for x in cat.values():
            x["unit_ids"] = ";".join(sorted(x["units"]))
        cl, mem, _ = F.call_clusters(list(cat.values()), 500_000, 3, F.read_bed(MASK))
        rec = F.record_sets(L21, "1-based closed", "gfc_id", "hap", "gids", prefix_hap=True)
        _, s = F.compare(cl, mem, rec)
        self.assertEqual((s["equal"], s["new clusters"], s["record clusters"]), (652, 652, 652))
        loci, n = F.merge_loci(cl, 0)
        self.assertEqual(len(loci), 489)


if __name__ == "__main__":
    unittest.main()

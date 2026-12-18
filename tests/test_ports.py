"""Tests of the commands ported from lane code in WL142 MS25 (subfamilies, repertoire, dup-ages, imbalance) and of portcommon.

Planted data with answers written by hand; no project data.
    python -B -X utf8 -m unittest tests.test_ports -v          (from the repository root; under 1 min)
"""
import contextlib
import io
import os
import sys
import tempfile
import unittest

sys.dont_write_bytecode = True
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
from hogweave_modules import cli as CLI, contract as K, portcommon as PC, subfamily as SF, newick as NW  # noqa: E402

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


def table(path):
    return K.read_tsv(path, with_meta=True)


UNITS = "unit_id\tcopy_id\tmembership_basis\n" + "".join("U1\t%s\torthogroup:OG%d\n" % (c, i % 2) for i, c in enumerate(["Gar:a", "Gar:b", "Mac:a", "Mac:b", "Mac:c"]))
CAT = ("# coordinates: 0-based half-open\ncopy_id\thaplotype\trecord_id\tunit_ids\tcontig\tstart0\tend\tstrand\tlayer\tsource\n"
       "Gar:a\tGar\ta\tU1\tc1\t0\t100\t+\tmodel\tlifton\nGar:b\tGar\tb\tU1\tc1\t200\t300\t+\tmodel\tlifton\n"
       "Mac:a\tMac\ta\tU1\tc2\t0\t100\t+\tmodel\tbraker\nMac:b\tMac\tb\tU1\tc2\t300\t400\t+\tmodel\tlifton\nMac:c\tMac\tc\tU1\tc2\t500\t600\t-\tmodel\tbraker\n")
FASTA = ">c1\n" + "GC" * 50 + "AT" * 50 + "NNNN" + "A" * 196 + "\n>c2\n" + "A" * 1000 + "\n"


class Portcommon(unittest.TestCase):
    def test_scope_default_two_haplotypes(self):
        self.assertIn("two haplotypes of one individual", PC.scope_line({"Gar", "Mac"}))
        self.assertIn("declared", PC.scope_line({"Gar", "Mac"}, "cohort of 30 fish"))

    def test_one_scheme_refuses_mixed(self):
        with self.assertRaises(PC.PortError):
            PC.one_scheme([dict(s="0.7.5"), dict(s="0.7.7")], "s")
        self.assertEqual(PC.one_scheme([dict(s="0.7.7"), dict(s="0.7.7")], "s"), "0.7.7")

    def test_locus_confounders_planted(self):
        with tempfile.TemporaryDirectory() as d:
            fa = write(os.path.join(d, "g.fa"), FASTA)
            ctx = PC.LocusContext(genomes={"Gar": fa}, window=10)
            v = ctx.of("Gar", "c1", 0, 100, "lifton")
            self.assertEqual(v["gc_fraction"], 1.0)                  # 50 x GC
            self.assertEqual(v["dist_contig_end_bp"], 0)
            self.assertEqual(ctx.of("Gar", "c1", 100, 200)["gc_fraction"], 0.0)
            self.assertEqual(ctx.of("Gar", "c1", 100, 200)["gap_bases_window"], 4)   # NNNN within 10 bp after the end
            self.assertTrue(str(ctx.of("Mac", "c2", 0, 10)["gc_fraction"]).startswith("not assessed"))
            self.assertTrue(str(v["repeat_share"]).startswith("not assessed"))

    def test_raw_and_stratified_keeps_raw_and_unresolved(self):
        rows = [dict(h="A", o="x", s="1"), dict(h="A", o="", s="1"), dict(h="B", o="x", s="2")]
        out = PC.raw_and_stratified(rows, "h", "o", ["s"])
        raw = [r for r in out if r["confounder"] == "(raw)"]
        self.assertEqual({(r["group"], r["n"], r["n_unresolved_in_group"]) for r in raw}, {("A", 1, 1), ("B", 1, 0)})
        self.assertTrue(any(r["confounder"] == "s" for r in out))


TREE = "((Gar__a:1,(R1:1,R2:1)0.95:1)0.9:1,(Mac__a:1,R3:1)0.99:1,((Gar__b:1,Mac__b:1)0.5:1,R4:1)0.6:1,(O1:1,O2:1)1:1);"
LEAVES = "leaf\tobject_id\nGar__a\tGar:a\nGar__b\tGar:b\nMac__a\tMac:a\nMac__b\tMac:b\nR1\tR1\nR2\tR2\nR3\tR3\nR4\tR4\nO1\tO1\nO2\tO2\n"
REFS = "reference_id\treference_class\nR1\tX\nR2\tX\nR3\tY\nR4\tY\nO1\tOUT\nO2\tOUT\n"


class Subfamilies(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        self.u = write(os.path.join(self.d, "u.tsv"), UNITS)
        self.c = write(os.path.join(self.d, "catalogue.tsv"), CAT)

    def test_reference_rule_planted(self):
        calls, rooting = SF.reference_calls(TREE, {l.split("\t")[0]: l.split("\t")[1] for l in LEAVES.strip().splitlines()[1:]},
                                            {"R1": "X", "R2": "X", "R3": "Y", "R4": "Y", "O1": "OUT", "O2": "OUT"}, "OUT", max_clade_fraction=0.9)
        self.assertEqual(calls["Gar:a"]["call"], "X")
        self.assertEqual(calls["Mac:a"]["call"], "Y")
        self.assertTrue(calls["Gar:b"]["state"].startswith("unresolved (support"))       # clade with R4 has support 0.6
        self.assertIn("rooted on the edge above the OUT clade", rooting)

    def test_deep_node_rule(self):
        calls, _ = SF.reference_calls(TREE, {l.split("\t")[0]: l.split("\t")[1] for l in LEAVES.strip().splitlines()[1:]},
                                      {"R1": "X", "R2": "X", "R3": "Y", "R4": "Y", "O1": "OUT", "O2": "OUT"}, "OUT", max_clade_fraction=0.2)
        self.assertTrue(calls["Gar:a"]["state"].startswith("unresolved (deep node"))      # clade of 3 of 10 leaves > 0.2

    def test_command_reference_with_architecture(self):
        t = write(os.path.join(self.d, "t.nwk"), TREE)
        lm = write(os.path.join(self.d, "lm.tsv"), LEAVES)
        rf = write(os.path.join(self.d, "rf.tsv"), REFS)
        ar = write(os.path.join(self.d, "ar.tsv"), "copy_id\ttokens\nGar:a\tPF00001;PF00002\nMac:a\tPF00009\n")
        rq = write(os.path.join(self.d, "rq.tsv"), "subfamily\trequires_any\nX\tPF00002\nY\tPF00003\n")
        fa = write(os.path.join(self.d, "g.fa"), FASTA)
        out = os.path.join(self.d, "o")
        rc, txt = run(["family", "subfamilies", "--units", self.u, "--catalogue", self.c, "--reference-tree", t, "--leaf-map", lm, "--references", rf,
                       "--outgroup-class", "OUT", "--max-clade-fraction", "0.9", "--architecture", ar, "--class-requires", rq,
                       "--genome", "Gar=" + fa, "--out", out] + NOGUARD)
        self.assertEqual(rc, 0, txt)
        rows, cols, prov, com = table(os.path.join(out, "subfamily_per_copy.tsv"))
        d = {r["copy_id"]: r for r in rows}
        self.assertEqual(d["Gar:a"]["architecture_check"], "architecture consistent")
        self.assertEqual(d["Gar:a"]["evidence_tier"], "tree + architecture")
        self.assertTrue(d["Mac:a"]["architecture_check"].startswith("architecture differs"))
        self.assertEqual(d["Mac:a"]["evidence_tier"], "tree only")
        self.assertTrue(d["Mac:c"]["subfamily_state"].startswith("not assessed"))
        self.assertEqual(d["Gar:a"]["gc_fraction"], "1")
        self.assertEqual(d["Mac:a"]["annotation_source"], "braker")
        self.assertTrue(any("two haplotypes of one individual" in c for c in com))
        self.assertTrue(any("confounders not declared" in c for c in com))
        self.assertTrue(any("sampling not declared" in c for c in com))
        tab = table(os.path.join(out, "subfamily_table.tsv"))[0]
        mac = [r for r in tab if r["haplotype"] == "Mac"]
        self.assertTrue(all(r["n_unresolved_or_not_assessed_in_unit_haplotype"] == "2" for r in mac))   # Mac:b unresolved, Mac:c not in the tree
        self.assertTrue(os.path.isfile(os.path.join(out, "GUARD_MANIFEST_subfamilies.json")))

    def test_two_sources_refused(self):
        tg = write(os.path.join(self.d, "tg.tsv"), "copy_id\ttree_group\tgroup_kind\tstate\nGar:a\tg1\ttree group\tx\n")
        dc = write(os.path.join(self.d, "dc.tsv"), "copy_id\tsub\nGar:a\tS1\n")
        rc, txt = run(["family", "subfamilies", "--units", self.u, "--tree-groups", tg, "--declared", dc, "--declared-col", "sub", "--out", os.path.join(self.d, "o")] + NOGUARD)
        self.assertEqual(rc, 3)
        self.assertIn("exactly ONE", txt)

    def test_mixed_tree_schemes_refused(self):
        a = write(os.path.join(self.d, "a.tsv"), "copy_id\ttree_group\tgroup_kind\tstate\tscheme\nGar:a\tg1\ttree group\tx\tS1\nGar:b\tg2\ttree group\tx\tS2\n")
        rc, txt = run(["family", "subfamilies", "--units", self.u, "--tree-groups", a, "--scheme-col", "scheme", "--out", os.path.join(self.d, "o")] + NOGUARD)
        self.assertEqual(rc, 3)
        self.assertIn("mixed schemes are refused", txt)

    def test_tree_groups_residual_unresolved_and_cuts_across(self):
        a = write(os.path.join(self.d, "a.tsv"), "copy_id\ttree_group\tgroup_kind\tstate\nGar:a\tg1\ttree group\tx\nGar:b\tg1\ttree group\tx\nMac:a\tg1\ttree group\tx\nMac:b\tg2\tresidual\tx\n")
        lv = write(os.path.join(self.d, "lv.tsv"), "copy_id\tunit_ids\torthogroup\thog\tnetwork\nGar:a\tU1\tOG0\tH0\t\nGar:b\tU1\tOG1\tH1\t\nMac:a\tU1\tOG0\tH0\t\n")
        out = os.path.join(self.d, "o")
        rc, txt = run(["family", "subfamilies", "--units", self.u, "--tree-groups", a, "--levels", lv, "--out", out] + NOGUARD)
        self.assertEqual(rc, 0, txt)
        rows = {r["copy_id"]: r for r in table(os.path.join(out, "subfamily_per_copy.tsv"))[0]}
        self.assertTrue(rows["Mac:b"]["subfamily_state"].startswith("unresolved: residual"))
        lvl = table(os.path.join(out, "subfamily_by_level.tsv"))[0]
        og = [r for r in lvl if r["level"] == "orthogroup" and r["subfamily"] == "g1"]
        self.assertEqual({r["n_groups_of_level_in_subfamily"] for r in og}, {"2"})
        self.assertTrue(all("spans 2 orthogroup groups" in r["cuts_across"] for r in og))


class Repertoire(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        self.u = write(os.path.join(self.d, "u.tsv"), UNITS)
        self.c = write(os.path.join(self.d, "catalogue.tsv"), CAT)

    def test_tiers_planted(self):
        from hogweave_modules import repertoire as R
        self.assertEqual(R.tier_of(dict(group_kind="tree group"), None)[0], "T1")
        self.assertEqual(R.tier_of(dict(group_kind="residual group (may hold more)"), None)[0], "T2")
        self.assertEqual(R.tier_of(dict(group_kind="single copy at this level"), None)[0], "T3")
        self.assertEqual(R.tier_of(dict(group_kind="none"), dict(placed_margin="True", above_floor="yes"))[0], "T4")
        self.assertEqual(R.tier_of(None, dict(placed_margin="False", above_floor="yes"))[0], "T5")
        self.assertEqual(R.tier_of(None, dict(placed_margin="no", above_floor="no", placement_state="not placeable"))[1], R.TIERS["T6"] + ": not placeable")
        self.assertEqual(R.tier_of(dict(group_kind="none", assignment_state="unresolved by root"), None)[0], "T7")
        self.assertEqual(R.tier_of(dict(group_kind="none", assignment_state="not a tree input"), None)[0], "T8")

    def test_command_sets_interval_join_and_nesting(self):
        tg = write(os.path.join(self.d, "tg.tsv"), "copy_id\ttree_group\tgroup_kind\tassignment_state\nGar:a\tg1\ttree group\tin\nMac:a\tg1\tresidual\tin\n")
        loc = write(os.path.join(self.d, "loc.tsv"), "copy_id\tlocus\tdrawn\nGar:a\tL\tTrue\nGar:b\tL\tFalse\nGar:z\tL\tTrue\nMac:a\tOTHER\tTrue\n")
        pan = write(os.path.join(self.d, "pan.tsv"), "# coordinates: 1-based closed\nhaplotype\tcontig\tstart\tend\nGar\tc1\t1\t100\nGar\tc1\t5\t9\n")
        prot = write(os.path.join(self.d, "p.faa"), ">Gar:a\nMK\n")
        out = os.path.join(self.d, "o")
        rc, txt = run(["family", "repertoire", "--units", self.u, "--catalogue", self.c, "--tree-groups", tg, "--set", "locus=" + loc, "--set-filter", "locus=locus=L",
                       "--set-col", "locus=drawn", "--set", "panel=" + pan, "--set-join", "panel=interval", "--protein-ids", prot, "--out", out] + NOGUARD)
        self.assertEqual(rc, 0, txt)
        rows = {r["copy_id"]: r for r in table(os.path.join(out, "repertoire_crosswalk.tsv"))[0]}
        self.assertEqual(list(rows)[:3], ["Gar:a", "Gar:b", "Gar:z"])          # rows of the first set first
        self.assertEqual(rows["Gar:a"]["in_set:panel"], "yes")                 # 1-100 1-based = 0-100 half-open
        self.assertEqual(rows["Gar:z"]["in_unit"], "no")
        self.assertIn("not in the catalogue", rows["Gar:z"]["reason_absent_from_set"])
        self.assertEqual(rows["Gar:a"]["placement_tier"], "T1")
        self.assertEqual(rows["Mac:a"]["placement_tier"], "T2")
        self.assertEqual(rows["Gar:a"]["has_protein_record"], "yes")
        self.assertEqual(rows["Gar:b"]["set:locus:drawn"], "False")
        cnt = {(r["haplotype"], r["count"]): r for r in table(os.path.join(out, "repertoire_counts.tsv"))[0]}
        self.assertEqual(cnt[("Gar", "unit copies in a tree group, residual group or single-copy group (T1-T3)")]["n"], "1")
        self.assertEqual(cnt[("Gar", "unit copies in a tree group, residual group or single-copy group (T1-T3)")]["n_not_resolved_beside"], "1")
        self.assertEqual(cnt[("all", "set panel keys without a matching copy")]["n"], "1")
        nest = {(r["set_a"], r["set_b"]): r for r in table(os.path.join(out, "repertoire_nesting.tsv"))[0]}
        self.assertEqual(nest[("unit", "panel")]["relation"], "panel inside unit")
        self.assertEqual(nest[("unit", "locus")]["n_only_b"], "1")

    def test_interval_set_without_base_refused(self):
        pan = write(os.path.join(self.d, "pan.tsv"), "haplotype\tcontig\tstart\tend\nGar\tc1\t1\t100\n")
        rc, txt = run(["family", "repertoire", "--units", self.u, "--catalogue", self.c, "--set", "panel=" + pan, "--set-join", "panel=interval",
                       "--out", os.path.join(self.d, "o")] + NOGUARD)
        self.assertEqual(rc, 3)
        self.assertIn("coordinate base", txt)


if __name__ == "__main__":
    unittest.main()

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


SP_TREE = "(((Asp,Bsp)N2,Csp)N1,Dsp)N0;\n"
DUP_TREES = {
    # S1: duplication before the split N2 (both genomes on both sides), supported -> BRACKETED, after N1 / before N2
    "S1": "((((a1:0.1,b1:0.1)100/100:0.1,(a2:0.1,b2:0.1)100/100:0.1)100/100:0.1,c1:0.3):0.1,d1:0.5);",
    # S2: duplication in the Gar lineage after the split -> ONE_SIDED_TIP, after N2 / present
    "S2": "((((a3:0.1,a4:0.1)100/100:0.1,b3:0.2)100/100:0.1,c2:0.3):0.1,d2:0.5);",
    # S3: the same shape as S1 with a weak duplication branch -> UNRESOLVED_SUPPORT
    "S3": "((((a5:0.1,b5:0.1)100/100:0.1,(a6:0.1,b6:0.1)100/100:0.1)50/50:0.1,c3:0.3):0.1,d3:0.5);",
    # S4: no Mac leaf: the split N2 is not sampled -> age class NOT_ASSESSABLE
    "S4": "(((a7:0.1,a8:0.1)100/100:0.1,c4:0.3):0.1,d4:0.5);",
}
DUP_SPECIES = dict(a="Asp", b="Bsp", c="Csp", d="Dsp")
DUP_HAP = dict(a="Gar", b="Mac")


class DupAges(unittest.TestCase):
    """family dup-ages (port of L28): brackets, one-sided brackets, support, split not sampled, calibration, root sets, refusals"""

    def inputs(self, d):
        lm = ["subset_id\tleaf_id\tspecies\tcopy_id"]
        units = ["unit_id\tcopy_id\tmembership_basis"]
        cat = ["# coordinates: 0-based half-open", "copy_id\thaplotype\trecord_id\tunit_ids\tcontig\tstart0\tend\tstrand\tsource"]
        for sid, t in DUP_TREES.items():
            write(os.path.join(d, "trees", "%s_x.treefile" % sid), t + "\n")
            import re
            for leaf in re.findall(r"[(,]([a-d][0-9]+)", t):
                h = DUP_HAP.get(leaf[0], "")
                cid = "%s:%s" % (h, leaf) if h else ""
                lm.append("%s\t%s\t%s\t%s" % (sid, leaf, DUP_SPECIES[leaf[0]], cid))
                if h:
                    units.append("U1\t%s\torthogroup:OG1" % cid)
                    k = int(leaf[1:])
                    cat.append("%s\t%s\t%s\tU1\t%s\t%d\t%d\t+\tsrc_%s" % (cid, h, leaf, "LG%d" % (1 if k in (3, 4) else k + 10), 1000 * k, 1000 * k + 500, h))
        p = dict(lm=write(os.path.join(d, "leaves.tsv"), "\n".join(lm) + "\n"), units=write(os.path.join(d, "units.tsv"), "\n".join(units) + "\n"),
                 cat=write(os.path.join(d, "cat.tsv"), "\n".join(cat) + "\n"), sp=write(os.path.join(d, "sp.nwk"), SP_TREE),
                 cal=write(os.path.join(d, "cal.tsv"), "node\tage_ma\tsource\nN1\t50\tplanted\nN2\t10\tplanted\n"))
        return p

    def argv(self, p, d, out, *extra):
        return (["family", "dup-ages", "--units", p["units"], "--catalogue", p["cat"], "--species-tree", p["sp"], "--split-node", "N2",
                 "--genome-species", "Gar=Asp", "--genome-species", "Mac=Bsp", "--leaf-map", p["lm"], "--trees-dir", os.path.join(d, "trees"),
                 "--permutations", "19", "--neg-datasets", "2", "--neg-permutations", "9", "--out", os.path.join(d, out)] + list(extra) + NOGUARD)

    def test_planted_brackets(self):
        with tempfile.TemporaryDirectory() as d:
            p = self.inputs(d)
            rc, out = run(self.argv(p, d, "o", "--roots", "outgroup:Dsp", "--root-sets", "loss_aware", "--calibration", p["cal"]))
            self.assertEqual(rc, 0, out)
            rows, cols, prov, com = table(os.path.join(d, "o", "dup_nodes.tsv"))
            by = {(r["subset_id"], r["copies"]): r for r in rows if int(r["n_leaves"]) == len(r["copies"].split(";"))}   # clade of exactly these copies
            s1 = by[("S1", "Gar:a1;Gar:a2;Mac:b1;Mac:b2")]
            self.assertEqual((s1["state"], s1["M"], s1["older_bound"], s1["younger_bound"]), ("BRACKETED", "N2", "N1", "N2"))
            self.assertEqual(s1["age_class"], "before the split N2 (Gar | Mac)")
            self.assertEqual(s1["candidate_date_bracket"], "candidate: between 10 and 50 Ma (after N1, before N2)")
            s2 = by[("S2", "Gar:a3;Gar:a4")]
            self.assertEqual((s2["state"], s2["older_bound"], s2["younger_bound"], s2["age_class"]),
                             ("ONE_SIDED_TIP", "N2", "(present: tip species)", "after the split, Gar lineage"))
            self.assertEqual(s2["local_amplification"], "yes")
            self.assertEqual(s2["concerted_evolution_note"], PC.CONCERTED_NOTE)
            self.assertEqual(by[("S3", "Gar:a5;Gar:a6;Mac:b5;Mac:b6")]["state"], "UNRESOLVED_SUPPORT")
            self.assertEqual(by[("S3", "Gar:a5;Gar:a6;Mac:b5;Mac:b6")]["candidate_date_bracket"], "no date: node not stable")
            s4 = by[("S4", "Gar:a7;Gar:a8")]
            self.assertTrue(s4["age_class"].startswith("NOT_ASSESSABLE (the split N2 is not sampled"), s4["age_class"])
            self.assertEqual((s4["state"], s4["older_bound"]), ("ONE_SIDED_TIP", "N1"))      # Bsp pruned: N2 collapses, parent of Asp = N1
            self.assertTrue(any(c.lstrip("# ").startswith("CANDIDATE ages") for c in com))
            self.assertTrue(any("concerted evolution" in c for c in com))
            tr = {r["subset_id"]: r for r in table(os.path.join(d, "o", "dup_trees_read.tsv"))[0]}
            self.assertEqual(tr["S4"]["split_state"], "NOT_ASSESSABLE")
            self.assertEqual(tr["S4"]["species_removed_by_pruning"], "Bsp")
            for f in ("dup_locus_ages.tsv", "dup_profiles.tsv", "dup_tests.tsv", "dup_nodes_stratified.tsv", "dup_confounder_association.tsv", "MANIFEST_dup-ages.tsv"):
                self.assertTrue(os.path.isfile(os.path.join(d, "o", f)), f)

    def test_no_calibration_no_date(self):
        with tempfile.TemporaryDirectory() as d:
            p = self.inputs(d)
            rc, out = run(self.argv(p, d, "o", "--roots", "outgroup:Dsp", "--root-sets", "loss_aware"))
            self.assertEqual(rc, 0, out)
            rows = table(os.path.join(d, "o", "dup_nodes.tsv"))[0]
            self.assertEqual({r["candidate_date_bracket"] for r in rows}, {"no calibration declared"})

    def test_root_sets_side_by_side(self):
        # S1 under the min_dup ensemble: fewest-duplication roots include a root inside the duplicated clade, so the clade is not stable there
        with tempfile.TemporaryDirectory() as d:
            p = self.inputs(d)
            rc, out = run(self.argv(p, d, "o", "--roots", "min_dup,outgroup:Dsp", "--root-sets", "min_dup,loss_aware,full"))
            self.assertEqual(rc, 0, out)
            rows = table(os.path.join(d, "o", "dup_nodes.tsv"))[0]
            s1 = {r["root_set"]: r["state"] for r in rows if r["subset_id"] == "S1" and r["copies"] == "Gar:a1;Gar:a2;Mac:b1;Mac:b2" and r["n_leaves"] == "4"}
            self.assertEqual(sorted(s1), ["full", "loss_aware", "min_dup"])
            self.assertEqual(s1["loss_aware"], "BRACKETED")
            self.assertEqual(s1["min_dup"], s1["full"])
            self.assertTrue(s1["full"].startswith("UNRESOLVED_ROOT"), s1)

    def test_refusals(self):
        with tempfile.TemporaryDirectory() as d:
            p = self.inputs(d)
            rc, out = run(self.argv(p, d, "o1", "--root-sets", "min_dup,bogus"))
            self.assertEqual(rc, 3, out)
            rc, out = run([x if x != "N2" else "N9" for x in self.argv(p, d, "o2")])
            self.assertEqual(rc, 3, out)
            self.assertIn("N9", out)
            rc, out = run([x if x != "N2" else "N0" for x in self.argv(p, d, "o3")])
            self.assertEqual(rc, 3, out)
            write(p["lm"], "subset_id\tleaf_id\tspecies\n")
            rc, out = run(self.argv(p, d, "o4"))
            self.assertEqual(rc, 3, out)

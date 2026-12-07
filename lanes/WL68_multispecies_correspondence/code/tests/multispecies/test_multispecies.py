"""Tests of the multispecies module on the planted fixture. Run from the folder that holds `multispecies/`:

    python -B -W error -m unittest discover -s tests/multispecies -v
"""
import io
import os
import shutil
import sys
import tempfile
import unittest
from contextlib import redirect_stdout

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
for p in (ROOT, HERE):
    if p not in sys.path:
        sys.path.insert(0, p)

import fixture as F                                         # noqa: E402
from multispecies import engine as E, controls as K, exports as X, genespace as GS, util as U   # noqa: E402
from multispecies.tree import SpeciesTree                   # noqa: E402
from multispecies.query import Correspondence, parse_region  # noqa: E402
from multispecies.cli import main                           # noqa: E402


def quiet(*a):
    pass


def text(path):
    with open(path, encoding="utf-8") as fh:
        return fh.read()


class Base(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.d = tempfile.mkdtemp(prefix="ms_fixture_")
        cls.cfg = F.make(cls.d)
        cls.b = E.Build(cls.cfg, quiet).run()
        cls.out = cls.cfg["out_dir"]
        cls.counts = cls.b.write(cls.out)
        cls.db = os.path.join(cls.out, "correspondence.sqlite")
        cls.rows = {r["copy_id"]: r for r in U.read_tsv(os.path.join(cls.out, "copy_correspondence.tsv"))}
        cls.n_configured = len(cls.rows)
        cls.rows.update({r["copy_id"]: r for r in U.read_tsv(os.path.join(cls.out, "copy_correspondence_other_genomes.tsv"))})

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.d, ignore_errors=True)


class TestTree(unittest.TestCase):
    def test_mrca_and_paths(self):
        t = SpeciesTree(F.TREE)
        self.assertEqual(t.mrca(["A", "B"]), "N1")
        self.assertEqual(t.mrca(["A", "C"]), "N2")
        self.assertEqual(t.mrca(["A", "O"]), "N0")
        self.assertEqual(t.path("A"), ["N0", "N1", "N2"])
        self.assertEqual(t.species["N1"], frozenset("ABC"))
        self.assertEqual(t.depth_order()[0], "N0")

    def test_real_tree_shape(self):
        t = SpeciesTree("(P:1,(T:1,(((Sa:1,Sm:1)N5:1,(((Ca:1,Cg:1)N13:1,Cd:1)N9:1,(Cf:1,Cm:1)N10:1)N6:1)N3:1,X:1)N2:1)N1:1)N0;")
        self.assertEqual(t.mrca(["Cg", "Cm"]), "N6")
        self.assertEqual(t.path("Cm"), ["N0", "N1", "N2", "N3", "N6", "N10"])

    def test_unlabelled_node_refused(self):
        with self.assertRaises(ValueError):
            SpeciesTree("(A:1,(B:1,C:1):1)N0;")


class TestStates(Base):
    def test_planted_states(self):
        for cid, st in F.EXPECTED.items():
            self.assertIn(cid, self.rows, cid)
            self.assertEqual(self.rows[cid]["state"], st, "%s: %s" % (cid, self.rows[cid]["reason"]))

    def test_same_and_different_slots(self):
        for x, y in F.SAME_SLOT:
            self.assertEqual(self.rows[x]["slot_id"], self.rows[y]["slot_id"], (x, y))
            self.assertNotEqual(self.rows[x]["slot_id"], "none")
        for x, y in F.DIFFERENT_SLOT:
            self.assertNotEqual(self.rows[x]["slot_id"], self.rows[y]["slot_id"], (x, y))

    def test_reasons_say_not_found_never_absent(self):
        for r in self.rows.values():
            self.assertTrue(r["reason"])
            for word in ("absent", "lost", "loss", "gain", "missing in"):
                self.assertNotIn(word, r["reason"].lower(), r["copy_id"])
        self.assertIn("no copy of B found in the slot", self.rows["A:a4"]["reason"])
        self.assertIn("2 copies of A share the slot", self.rows["A:a2"]["reason"])
        self.assertIn("two reference frames", self.rows["A:a10"]["reason"])
        self.assertIn("rejected", self.rows["B:b8"]["reason"])

    def test_hog_columns(self):
        self.assertEqual(self.rows["A:a1"]["hog_focus"], "N1.HOG0000001")
        self.assertEqual(self.rows["A:a1"]["hog_path"], "N0.HOG0000001|N1.HOG0000001|N2.HOG0000001")
        self.assertEqual(self.rows["A:a5"]["hog_path"], "N0.HOG0000004|N1.HOG0000004|N2.none")
        self.assertEqual(self.rows["A:a1"]["hog_focus_n_species"], "3")
        self.assertTrue(self.rows["O:O_o1"]["hog_focus"].startswith("not applicable: species outside the clade of N1"))
        self.assertTrue(self.rows["C:C_c99"]["hog_focus"].startswith("none: not found in a HOG at N1"))
        self.assertEqual(self.rows["C:C_c1"]["annotation_is_projection"], "yes")
        self.assertIn("projection", self.rows["C:C_c1"]["reason"])

    def test_coordinates_zero_based_half_open(self):
        r = self.rows["A:a1"]
        self.assertEqual((r["contig"], r["start0"], r["end"]), ("chrA", "100", "200"))      # GFF3 101..200
        c = self.rows["A:cand1:chrA:2001-2100:+"]
        self.assertEqual((c["start0"], c["end"], c["state"]), ("2000", "2100", "NOT_TESTABLE"))

    def test_catalogue_join(self):
        self.assertEqual(self.rows["A:a2"]["family_labels"], "FAM1")
        self.assertEqual(self.rows["A:a2"]["cluster_ids"], "FAM1-G01")
        self.assertEqual(self.rows["A:a1"]["family_labels"], "not in the catalogue")

    def test_slot_and_hog_tables(self):
        slots = {r["slot_id"]: r for r in U.read_tsv(os.path.join(self.out, "slots.tsv"))}
        s = slots["N1.HOG0000002|A.pg2"]
        self.assertEqual((s["n_copies"], s["occupancy"], s["members"]), ("3", "A 2; B 1", "A:a2; A:a3; B:b2"))
        self.assertEqual(slots["N1.HOG0000001|A.pg1"]["pangene_members_by_genome"], "gsA 1; gsB 1; gsX 1")
        hogs = {r["hog_focus"]: r for r in U.read_tsv(os.path.join(self.out, "hog_focus.tsv"))}
        self.assertEqual(hogs["N1.HOG0000001"]["outgroup_counts_by_node"], "N0.HOG0000001: O 1")
        self.assertEqual(hogs["N1.HOG0000002"]["outgroup_counts_by_node"], "N0.HOG0000002: O 2")
        self.assertIn("no copy of a species outside the clade found", hogs["N1.HOG0000004"]["outgroup_counts_by_node"])
        self.assertEqual(hogs["N1.HOG0000004"]["n_slots"], "2")

    def test_invariants(self):
        for name, ok, detail in K.invariants(self.b):
            self.assertTrue(ok, "%s: %s" % (name, detail))

    def test_counts(self):
        self.assertEqual(sum(self.counts["states"].values()), len(self.rows))
        self.assertEqual(self.counts["copies"], self.n_configured)
        self.assertEqual(self.counts["copies"] + self.counts["copies_other_genomes"], len(self.rows))
        self.assertEqual({r["genome"] for r in U.read_tsv(os.path.join(self.out, "copy_correspondence.tsv"))}, {"A", "B"})
        q = Correspondence(self.db)
        self.assertEqual(sum(q.state_counts().values()), len(self.rows))               # the database holds both tables
        q.close()
        self.assertEqual(self.counts["genespace_ids_rejected"], 1)


class TestCrosswalk(unittest.TestCase):
    GENES = {"g1": ("c", 100, 200, "+"), "g2": ("c", 300, 400, "+"), "g3": ("c", 500, 600, "+")}

    def test_accept_reject(self):
        acc, rej = GS.crosswalk([("p_g1", "c", 100, 200), ("p_g2", "c", 305, 400), ("p_g3", "c", 900, 990), ("p_g9", "c", 1, 2), ("q_g1", "c", 100, 200),
                                 ("p_g2", "c", 305, 400)], "p_", self.GENES)
        self.assertEqual(acc, {"p_g1": ("g1", "exact"), "p_g2": ("g2", "overlap")})
        why = dict(rej)
        self.assertIn("coordinates differ", why["p_g3"])
        self.assertIn("no gene g9", why["p_g9"])
        self.assertIn("prefix", why["q_g1"])

    def test_character_normalisation(self):
        genes = {"si:ch73-1.2": ("c", 100, 200, "+"), "il17a/f1": ("c", 300, 400, "+"), "a:b": ("c", 500, 600, "+"), "a/b": ("c", 700, 800, "+"),
                 "x_y": ("c", 900, 950, "+"), "x:y": ("c", 960, 990, "+"), "plain": ("c", 1000, 1100, "+")}
        acc, rej = GS.crosswalk([("p_si_ch73-1.2", "c", 100, 200), ("p_il17a_f1", "c", 300, 399), ("p_a_b", "c", 500, 600), ("p_x_y", "c", 900, 950),
                                 ("p_plain", "c", 1000, 1100), ("p_si_ch73_1_2", "c", 100, 200)], "p_", genes)
        self.assertEqual(acc, {"p_si_ch73-1.2": ("si:ch73-1.2", "normalised id, exact"), "p_il17a_f1": ("il17a/f1", "normalised id, overlap"),
                               "p_plain": ("plain", "exact")})
        why = dict(rej)
        self.assertIn("ambiguous: 2 annotation ids give the normalised id a_b", why["p_a_b"])       # two genes, one normalised id: refused
        self.assertIn("ambiguous: the id x_y is an annotation id and also the normalised form", why["p_x_y"])
        self.assertIn("also after character normalisation", why["p_si_ch73_1_2"])                    # '-' and '.' are kept by the rule
        acc, rej = GS.crosswalk([("p_si_ch73-1.2", "c", 5000, 5100)], "p_", genes)                   # a normalised id still needs its coordinates
        self.assertFalse(acc)

    def test_contig_and_shift_control(self):
        acc, rej = GS.crosswalk([("p_g1", "d", 100, 200)], "p_", self.GENES)
        self.assertFalse(acc)
        shifted = {k: (v[0], v[1] + 1000000, v[2] + 1000000, v[3]) for k, v in self.GENES.items()}
        acc, rej = GS.crosswalk([("p_g1", "c", 100, 200), ("p_g2", "c", 300, 400)], "p_", shifted)
        self.assertEqual((len(acc), len(rej)), (0, 2))                      # NEG-: nothing accepted

    def test_number_cells(self):
        self.assertEqual(GS.num("3e+05"), 300000)
        self.assertEqual(GS.num("17"), 17)
        with self.assertRaises(ValueError):
            GS.num("1.5")


class TestFocusNode(Base):
    def test_wrong_expected_node_stops(self):
        cfg = dict(self.cfg, expected_focus_node="N2")
        with self.assertRaises(ValueError) as cm:
            E.Build(cfg, quiet).run()
        self.assertIn("{definition}", str(cm.exception))

    def test_missing_input_named(self):
        cfg = dict(self.cfg, id_map=os.path.join(self.d, "nope.tsv"))
        with self.assertRaises(FileNotFoundError) as cm:
            E.Build(cfg, quiet).run()
        self.assertIn("{missing runtime dependency}", str(cm.exception))


class TestQuery(Base):
    def test_by_gene_and_ids(self):
        q = Correspondence(self.db)
        self.assertEqual([r["copy_id"] for r in q.by_gene("a1")], ["A:a1"])
        self.assertEqual([r["copy_id"] for r in q.by_gene("A:a1")], ["A:a1"])
        self.assertEqual([r["copy_id"] for r in q.by_gene("gsA_a1")], ["A:a1"])
        self.assertEqual([r["copy_id"] for r in q.by_gene("A_a1")], ["A:a1"])
        self.assertEqual(q.by_gene("zzz"), [])
        q.close()

    def test_by_interval(self):
        q = Correspondence(self.db)
        self.assertEqual([r["copy_id"] for r in q.by_interval("chrA", 0, 100)], [])                 # half-open: a1 starts at 100
        self.assertEqual([r["copy_id"] for r in q.by_interval("chrA", 0, 101)], ["A:a1"])
        self.assertEqual([r["copy_id"] for r in q.by_interval("chrA", 199, 300)], ["A:a1"])
        self.assertEqual([r["copy_id"] for r in q.by_interval("chrA", 200, 300)], [])
        self.assertEqual([r["copy_id"] for r in q.by_interval("chrA", 250, 560)], ["A:a2", "A:a3"])
        self.assertEqual([r["copy_id"] for r in q.by_interval("chrA", 350, 560, contained=True)], ["A:a3"])
        self.assertEqual([r["copy_id"] for r in q.by_interval("chrA", 250, 560, genome="B")], [])
        with self.assertRaises(ValueError):
            q.by_interval("chrA", 5, 5)
        q.close()

    def test_partners(self):
        q = Correspondence(self.db)
        p = q.partners("A:a1")
        self.assertEqual([(rel, r["copy_id"]) for rel, r in p],
                         [("self", "A:a1"), ("same_slot", "B:b1"), ("same_hog_focus", "C:C_c1"), ("same_pangene", "gsgsX:gsX_x1")])
        p5 = [(rel, r["copy_id"]) for rel, r in q.partners("A:a5")]
        self.assertEqual(p5, [("self", "A:a5"), ("same_hog_focus", "B:b5")])                          # one HOG, another syntenic position
        self.assertEqual(q.partners("nope"), [])
        q.close()

    def test_region_text(self):
        self.assertEqual(parse_region("C_gar_LG01:4,787,405-4,967,032"), ("C_gar_LG01", 4787405, 4967032))
        self.assertEqual(parse_region("C_fuscus|1:5-9"), ("C_fuscus|1", 5, 9))
        with self.assertRaises(ValueError):
            parse_region("chr1")


class TestExports(Base):
    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.ex = os.path.join(cls.d, "export")
        cls.n = X.export(cls.db, cls.ex, ["A", "B"], log=quiet)

    def test_contract_columns(self):
        try:
            sys.path.insert(0, r"F:\data\WeaveSuite")
            from weavesuite import contract as C
        except Exception:
            self.skipTest("the WeaveSuite contract cannot be imported here")
        self.assertEqual(X.FEATURE_COLS, C.FEATURE_COLS)
        self.assertEqual(X.LINK_COLS, C.LINK_COLS)
        self.assertEqual(X.XWALK_COLS, C.XWALK_COLS)
        for lv in ("copy", "gene", "hog", "copy_slot", "variant"):
            self.assertEqual(X.PREFIX[lv], C.PREFIX[lv])
        self.assertEqual(X.CONTRACT, "weave-contract " + C.CONTRACT_VERSION)
        try:
            from weavesuite.adapters import multispecies as A
        except Exception:
            A = None
        if A is not None:                                    # the adapter of WeaveSuite reads copy_correspondence.tsv itself
            from multispecies.engine import COPY_COLS
            for col in A.NEEDED:
                self.assertIn(col, COPY_COLS)
            for r in self.rows.values():
                for col, lv in (("hog_focus", "hog"), ("slot_id", "copy_slot")):
                    if not A.is_words(r[col]):
                        C.fid(lv, r[col])
        for r in U.read_tsv(os.path.join(self.ex, "copy_slots_interface.tsv")):
            for col in ("hog_id", "copy_slot_id"):
                if r[col] not in C.NO_GROUP_WORDS:
                    C.fid("hog" if col == "hog_id" else "copy_slot", r[col])
        for r in U.read_tsv(os.path.join(self.ex, "features.tsv")):
            self.assertEqual(C.level_of(r["feature_id"]), r["level"])
            if r["level"] == "copy":
                C.parse_copy(r["feature_id"])
                C.check_interval(r["start0"], r["end"])

    def test_links(self):
        links = {(r["child_id"], r["relation"], r["parent_id"]) for r in U.read_tsv(os.path.join(self.ex, "links.tsv"))}
        self.assertIn(("copy:A:a1", "copy_in_hog", "hog:N1.HOG0000001"), links)
        self.assertIn(("copy:A:a1", "copy_in_slot", "copy_slot:N1.HOG0000001|A.pg1"), links)
        self.assertIn(("copy_slot:N1.HOG0000001|A.pg1", "slot_of_hog", "hog:N1.HOG0000001"), links)
        self.assertIn(("copy:A:a1", "copy_of_gene", "gene:a1"), links)
        children = {c for c, rel, p in links if rel == "copy_in_slot"}
        for cid in ("copy:A:a7", "copy:A:a8", "copy:B:b8", "copy:B:b9", "copy:A:a6"):                # no slot: no link, never a placeholder set
            self.assertNotIn(cid, children)
        feats = {r["feature_id"] for r in U.read_tsv(os.path.join(self.ex, "features.tsv"))}
        for c, rel, p in links:
            self.assertIn(c, feats); self.assertIn(p, feats)

    def test_interface_table(self):
        it = {r["copy_id"]: r for r in U.read_tsv(os.path.join(self.ex, "copy_slots_interface.tsv"))}
        self.assertEqual((it["A:a1"]["hog_id"], it["A:a1"]["copy_slot_id"]), ("N1.HOG0000001", "N1.HOG0000001|A.pg1"))
        self.assertEqual((it["A:a8"]["hog_id"], it["A:a8"]["copy_slot_id"], it["A:a8"]["slot_state"]), ("none", "none", "NOT_TESTABLE"))
        self.assertEqual((it["A:a7"]["hog_id"], it["A:a7"]["slot_state"]), ("none", "NOT_FOUND"))
        self.assertEqual((it["A:a1"]["assembly_id"], it["A:a1"]["phase_status"], it["A:a1"]["haplotype_id"]), ("asmAB v1", "phased haplotype", "A"))

    def test_feature_annotation(self):
        an = {r["feature_id"]: r for r in U.read_tsv(os.path.join(self.ex, "feature_annotation.tsv"))}
        self.assertEqual(an["copy:A:a1"]["hog"], "N1.HOG0000001")
        self.assertEqual(an["copy:A:a1"]["copy_slot"], "N1.HOG0000001|A.pg1")
        self.assertEqual(an["copy:A:a8"]["slot_state"], "NOT_TESTABLE")
        self.assertEqual(an["copy:A:a8"]["copy_slot"], "none")
        self.assertEqual(an["copy:A:a2"]["family"], "FAM1")

    def test_set_files(self):
        bed = [l.split("\t") for l in text(os.path.join(self.ex, "sets", "hog.intervals.bed")).splitlines()]
        self.assertIn(["chrA", "300", "400", "hog:N1.HOG0000002", "copy:A:a2"], bed)
        rng = text(os.path.join(self.ex, "sets", "hog.plink_make_set.txt")).splitlines()
        self.assertIn("chrA\t301\t400\thog:N1.HOG0000002", rng)                                      # 1-based closed for PLINK
        mem = list(U.read_tsv(os.path.join(self.ex, "sets", "copy_slot.members.tsv")))
        self.assertEqual(sorted(r["copy"] for r in mem if r["set_id"] == "copy_slot:N1.HOG0000002|A.pg2"), ["copy:A:a2", "copy:A:a3", "copy:B:b2"])

    def test_family_filter(self):
        ex2 = os.path.join(self.d, "export_fam")
        X.export(self.db, ex2, ["A", "B"], ["FAM1"], log=quiet)
        ids = sorted(r["feature_id"] for r in U.read_tsv(os.path.join(ex2, "feature_annotation.tsv")))
        self.assertEqual(ids, ["copy:A:a2", "copy:A:a3", "copy:A:cand1:chrA:2001-2100:+", "copy:B:b2"])

    def test_annotate_variants(self):
        vd = os.path.join(self.d, "variants_out")
        res = X.annotate_variants(self.db, os.path.join(self.d, "variants.tsv"), vd, ["A"], log=quiet)
        self.assertEqual(res["variants_read"], 7)
        self.assertEqual(res["variants_in_a_copy"], 5)                 # v1, v2 (POS 200 = last base of a1), v4, v5, v6; v3 (POS 201) and v7 are outside
        long = list(U.read_tsv(os.path.join(vd, "variant_to_feature.tsv")))
        got = {(r["variant_native_id"], r["feature_id"]) for r in long}
        self.assertIn(("v1", "copy:A:a1"), got); self.assertIn(("v2", "hog:N1.HOG0000001"), got); self.assertIn(("v4", "copy_slot:N1.HOG0000002|A.pg2"), got)
        self.assertNotIn("v3", {r["variant_native_id"] for r in long})
        self.assertEqual({f for v, f in got if v == "v6"}, {"copy:A:a8"})                           # a copy without a HOG reaches the copy level only
        self.assertEqual(long[0]["variant_id"], "variant:chrA:101:A:G")
        sl = text(os.path.join(vd, "hog.regenie.set-list.txt")).splitlines()
        self.assertIn("hog:N1.HOG0000002\tchrA\t320\tv4,v5", sl)
        an = text(os.path.join(vd, "hog.regenie.anno-file.txt")).splitlines()
        self.assertIn("v4\thog:N1.HOG0000002\tin_hog", an)
        sg = text(os.path.join(vd, "hog.saige.group.txt")).splitlines()
        self.assertIn("hog:N1.HOG0000002 var v4 v5", sg); self.assertIn("hog:N1.HOG0000002 anno in_hog in_hog", sg)
        st = text(os.path.join(vd, "copy_slot.gcta_plink.set"))
        self.assertIn("copy_slot:N1.HOG0000002|A.pg2\nv4\nv5\nEND\n", st)


class TestMaturity(Base):
    def test_one_label_per_item(self):
        from multispecies import maturity as M
        for item, (kind, lab, basis) in M.TABLE.items():
            self.assertIn(lab, M.LABELS, item)
            self.assertIn(kind, ("step", "export", "feature"))
            self.assertTrue(basis)
        for step in ("build", "query", "export", "annotate-variants"):
            self.assertEqual(M.TABLE[step][0], "step")

    def test_header_and_provenance_carry_the_label(self):
        import json
        with open(os.path.join(self.out, "copy_correspondence.tsv"), encoding="utf-8") as fh:
            lines = [fh.readline() for _ in range(6)]
        self.assertTrue(lines[0].startswith("#weave-provenance: "))
        self.assertEqual(json.loads(lines[0][len("#weave-provenance: "):])["maturity"], "[TESTED]")
        self.assertTrue(any(l.startswith("# maturity: [TESTED] copy_correspondence.tsv") for l in lines))

    def test_manifest_has_a_label_for_every_export(self):
        from multispecies import maturity as M
        ex = os.path.join(self.d, "export_m")
        X.export(self.db, ex, ["A", "B"], log=quiet)
        man = {r["file"]: r["maturity"] for r in U.read_tsv(os.path.join(ex, "MANIFEST.tsv"))}
        self.assertEqual(man["features.tsv"], "[TESTED]")
        self.assertEqual(man["sets/hog.plink_make_set.txt"], "[EXPERIMENTAL]")
        self.assertEqual(man["sets/copy_slot.members.tsv"], "[TESTED]")
        for f, lab in man.items():
            if f not in ("MATURITY.tsv", "sets/README_sets.txt"):
                self.assertIn(lab, M.LABELS, f)
        vd = os.path.join(self.d, "variants_m")
        X.annotate_variants(self.db, os.path.join(self.d, "variants.tsv"), vd, ["A"], log=quiet)
        man = {r["file"]: r["maturity"] for r in U.read_tsv(os.path.join(vd, "MANIFEST.tsv"))}
        self.assertEqual(man["hog.regenie.set-list.txt"], "[EXPERIMENTAL]")
        self.assertEqual(man["copy.saige.group.txt"], "[EXPERIMENTAL]")
        self.assertEqual(man["variant_to_feature.tsv"], "[TESTED]")

    def test_warning_for_method_not_yet_correct(self):
        from multispecies import maturity as M
        M.TABLE["_probe"] = ("step", M.NOT_CORRECT, "planted for the test")
        try:
            err = io.StringIO()
            old, sys.stderr = sys.stderr, err
            try:
                M.announce("_probe", quiet)
            finally:
                sys.stderr = old
            self.assertIn("WARNING [METHOD NOT YET CORRECT]", err.getvalue())
        finally:
            del M.TABLE["_probe"]


class TestControls(Base):
    def test_pos_neg(self):
        rows, pairs = K.run_controls(self.b, "A", "B", seed=1)
        self.assertEqual(sorted(pairs), [("A:a1", "B:b1"), ("A:a11", "B:b11")])         # root HOGs with one protein of each of the 4 species
        pos = rows[0]
        self.assertEqual((pos["kind"], pos["n_units"], pos["n_same_slot"]), ("POS-", 2, 2))
        neg = [r for r in rows if r["control"].startswith("NEG-syntenic position taken 1 ")][0]
        self.assertEqual(neg["n_same_slot"], 0)

    def test_crosswalk_shift(self):
        for r in K.crosswalk_shift_control(self.b):
            self.assertEqual(r["n_same_slot"], 0)
            self.assertGreater(r["n_units"], 0)

    def test_locus_tables(self):
        lr = {(r["locus"], r["genome"]): r for r in K.locus_rows(self.b, self.cfg["validation_loci"])}
        a = lr[("FAM1", "A")]
        self.assertEqual((a["n_copies"], a["n_AMBIGUOUS"], a["n_NOT_TESTABLE"], a["n_slots"]), (3, 2, 1, 1))
        b = lr[("FAM1", "B")]
        self.assertEqual((b["n_copies"], b["n_ASSIGNED"]), (1, 1))
        w = lr[("window", "A")]
        self.assertEqual((w["n_copies"], w["n_slots_one_copy_in_each_genome"], w["n_partners_in_expected_interval"], w["partner_contigs"]), (1, 1, 1, "chrB 1"))
        sp = {(r["locus"], r["species"]): r for r in K.locus_species_rows(self.b, self.cfg["validation_loci"])}
        self.assertEqual(sp[("FAM1", "A")]["n_copies_in_these_hogs"], 2)
        self.assertIn("not found", sp[("FAM1", "C")]["note"])
        self.assertIn("not assessable", sp[("FAM1", "C")]["note"])


class TestCli(Base):
    def test_build_query_export(self):
        out = os.path.join(self.d, "cli_out")
        buf = io.StringIO()
        with redirect_stdout(buf):
            rc = main(["build", "--config", os.path.join(self.d, "config.json"), "--out", out, "--controls", "--validate", "--min-free-gb", "0"])
        self.assertEqual(rc, 0, buf.getvalue())
        for f in ("copy_correspondence.tsv", "slots.tsv", "hog_focus.tsv", "correspondence.sqlite", "run_info.json", "CHECKS.tsv",
                  os.path.join("validation", "CONTROLS.tsv"), os.path.join("validation", "LOCI.tsv")):
            self.assertTrue(os.path.exists(os.path.join(out, f)), f)
        buf = io.StringIO()
        with redirect_stdout(buf):
            main(["query", "--db", os.path.join(out, "correspondence.sqlite"), "--gene", "a1", "--partners"])
        lines = buf.getvalue().splitlines()
        self.assertEqual(lines[0].split("\t")[:2], ["relation", "copy_id"])
        self.assertEqual([l.split("\t")[:2] for l in lines[1:]], [["query", "A:a1"], ["same_slot", "B:b1"], ["same_hog_focus", "C:C_c1"], ["same_pangene", "gsgsX:gsX_x1"]])
        buf = io.StringIO()
        with redirect_stdout(buf):
            main(["query", "--db", os.path.join(out, "correspondence.sqlite"), "--region", "chrA:250-560", "--gene", "zzz"])
        txt = buf.getvalue()
        self.assertIn("A:a2", txt); self.assertIn("A:a3", txt); self.assertIn("NOT_FOUND", txt)
        bed = os.path.join(self.d, "q.bed")
        with open(bed, "w") as fh:
            fh.write("chrA\t0\t250\tpairEnd1\nchrA\t50000\t50010\tpairEnd2\n")
        buf = io.StringIO()
        with redirect_stdout(buf):
            main(["query", "--db", os.path.join(out, "correspondence.sqlite"), "--bed", bed, "--partners"])
        txt = buf.getvalue().splitlines()
        self.assertTrue(any(l.startswith("pairEnd1\tsame_slot\tB:b1") for l in txt), txt)
        self.assertTrue(any(l.startswith("pairEnd2\tquery\tnone") for l in txt), txt)
        with redirect_stdout(io.StringIO()):
            self.assertEqual(main(["export", "--db", os.path.join(out, "correspondence.sqlite"), "--out", os.path.join(self.d, "cli_export"), "--genomes", "A,B"]), 0)
            self.assertEqual(main(["annotate-variants", "--db", os.path.join(out, "correspondence.sqlite"), "--variants", os.path.join(self.d, "variants.tsv"),
                                   "--out", os.path.join(self.d, "cli_var"), "--genomes", "A"]), 0)

    def test_subparser_hook(self):
        import argparse
        from multispecies.cli import add_subparser
        top = argparse.ArgumentParser(prog="hogweave")
        sub = top.add_subparsers(dest="command")
        add_subparser(sub)
        a = top.parse_args(["multispecies", "query", "--db", "x", "--gene", "g"])
        self.assertEqual((a.command, a.ms_command, a.gene), ("multispecies", "query", ["g"]))


if __name__ == "__main__":
    unittest.main()

"""Tests of the plotting modules (locusmap, alluvial, arraypath, plot); planted data, answers written by hand.

    python -B -X utf8 -m unittest tests.test_plot -v          (from the repository root; under 1 min)
The render tests need matplotlib and are skipped without it."""
import importlib.util
import json
import os
import sys
import tempfile
import unittest

sys.dont_write_bytecode = True
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
from hogweave_modules import locusmap as LM, alluvial as AL, arraypath as AP, plot as PL, plugin as P  # noqa: E402

HAS_MPL = importlib.util.find_spec("matplotlib") is not None
BASE = dict(link_id="L1", link_type="one_to_one", evidence_kind="protein_one_to_one_synteny", evidence="single-copy orthologue pair, synteny window supported",
            evidence_source="planted_run1", source_row="2",
            a_haplotype="Gar", a_contig="c1", a_start0="100", a_end="200", b_haplotype="Mac", b_contig="c2", b_start0="300", b_end="400")
V2_SOURCE = "OTO_pairs.tsv.gz"          # the source named by the crafted rows of verify/v2.py (not a registered run)
# verify/v2.py (fix round 2, 11 Dec 2026): name joins disguised in words the old blocklist did not hold
V2_BYPASS_TEXTS = ["joined on Entrez Gene record", "RefSeq XP_ number match", "matched on HGNC", "joined on gene key", "joined on xref", "NCBI GeneID equal",
                   "same gene", "annotation tag equal", "joined on transcript", "joined on gene_row", "identical lifted gene", "joined on Dbxref",
                   "matched via ortholog annotation", "title match", "joined on geneName"]
# verify/v2.py: evidence texts the old blocklist refused although they describe sequence or synteny evidence
V2_FALSE_REFUSALS = [dict(evidence="genomic alignment at 99.7% identity"), dict(evidence="same locus in both haplotypes"),
                     dict(evidence="segment alignment, minimap2 asm5"),
                     dict(evidence_kind="gene_tree_group", evidence="same gene tree group (HOG N0.HOG0001234)", evidence_source="planted_all_kinds"),
                     dict(evidence_kind="gene_tree_group", evidence="same group of a reconciled gene tree", evidence_source="planted_all_kinds"),
                     dict(evidence_kind="gene_tree_group", evidence="HOG N0.HOG0001234", evidence_source="planted_all_kinds"),
                     dict(evidence="pair id 5 of the matcher run"), dict(evidence_source="gene_ids_free/OTO.tsv"),
                     dict(evidence_source="run_2026-11-29 (named run)"), dict(evidence="microsynteny; 3 of 5 neighbours same orientation"),
                     dict(link_id="A_LOC128518008_LOC128512106"), dict(evidence="k-mer anchors, unique 31-mers"),
                     dict(evidence="product of the AnchorWave alignment"),
                     dict(evidence="GENESPACE pan-gene row 1234 (synteny)", evidence_kind="genespace_synteny", evidence_source="planted_all_kinds"),
                     dict(category="flank_within"), dict(evidence="segment alignment, identity sweep; flanks do not align"),
                     dict(evidence="LASTZ chain, id 98%")]


class TestLinkGuard(unittest.TestCase):
    """provenance allow-list of locusmap.check_links (fix round 2): a link is drawn only when it is a row of a registered run"""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        d = cls.tmp.name
        reg, _ = PL.planted_evidence(d)
        rows = LM.read_table(reg)
        os.makedirs(os.path.join(d, "gene_ids_free"))
        import shutil
        shutil.copy(os.path.join(d, "planted_pairs.tsv"), os.path.join(d, "gene_ids_free", "OTO.tsv"))
        with open(os.path.join(d, "edges.tsv"), "w", encoding="utf-8", newline="\n") as fh:
            fh.write("a0\t1000\na1\t2000\nb0\t5000\nb1\t6000\n")
        md = LM._md5(os.path.join(d, "planted_pairs.tsv"))
        rows += [dict(rows[0], run_id="planted_all_kinds", evidence_kinds=",".join(LM.LINK_EVIDENCE_KINDS)),
                 dict(rows[0], run_id="run_2026-11-29 (named run)"),
                 dict(rows[0], run_id="free_path_run", path="gene_ids_free/OTO.tsv", md5=md),
                 dict(run_id="edges_run", path="edges.tsv", md5=LM._md5(os.path.join(d, "edges.tsv")), evidence_kinds="segment_alignment", layout="keyvalue",
                      a_haplotype="=Gar", b_haplotype="=Mac", a_contig="=c1", a_start="a0", a_end="a1", b_contig="=c3", b_start="b0", b_end="b1", start_base=0)]
        cls.reg_path = os.path.join(d, "evidence_registry.tsv")
        LM.write_table(cls.reg_path, rows, LM.REGISTRY_COLS)
        cls.R = LM.load_registry(cls.reg_path)

    @classmethod
    def tearDownClass(cls):
        LM._SOURCE_CACHE.clear()
        cls.tmp.cleanup()

    def ok(self, row, warnings=None):
        return LM.check_links([row], registry=self.R, warnings=warnings)

    def refused(self, row, msg=None):
        with self.assertRaises(LM.LinkEvidenceError, msg=msg or str(row)):
            self.ok(row)

    def test_pos_traceable_link_passes(self):
        self.assertEqual(len(self.ok(dict(BASE))), 1)

    def test_pos_link_in_reverse_orientation_passes(self):
        self.ok(dict(BASE, a_haplotype="Mac", a_contig="c2", a_start0="300", a_end="400", b_haplotype="Gar", b_contig="c1", b_start0="100", b_end="200"))

    def test_pos_source_given_as_registered_path(self):
        self.ok(dict(BASE, evidence_source="planted_pairs.tsv"))

    def test_pos_keyvalue_source_needs_no_row(self):
        self.ok(dict(BASE, evidence_kind="segment_alignment", evidence_source="edges_run", source_row="", a_start0="1000", a_end="2000",
                     b_contig="c3", b_start0="5000", b_end="6000"))

    def test_neg_no_registry(self):
        with self.assertRaises(LM.LinkEvidenceError):
            LM.check_links([dict(BASE)])

    def test_neg_unknown_or_empty_kind(self):
        for k in ("gene_name", "same_identifier", ""):
            self.refused(dict(BASE, evidence_kind=k))

    def test_neg_kind_not_declared_by_the_run(self):
        self.refused(dict(BASE, evidence_kind="gene_tree_group"))          # planted_run1 declares protein pairs only

    def test_neg_unregistered_sources(self):
        for src in ("x", "manual", "", V2_SOURCE, "gene name table", "planted_pairs_copy.tsv"):
            self.refused(dict(BASE, evidence_source=src))

    def test_neg_wrong_md5_in_the_row(self):
        self.refused(dict(BASE, evidence_md5="0" * 32))

    def test_neg_source_row_missing_or_out_of_range(self):
        for sr in ("", "0", "4", "two"):
            self.refused(dict(BASE, source_row=sr))

    def test_neg_ends_not_equal_to_the_source_row(self):
        self.refused(dict(BASE, b_start0="301"))
        self.refused(dict(BASE, b_contig="c9"))
        self.refused(dict(BASE, source_row="1"))                           # row 1 holds another pair

    def test_neg_changed_source_file_is_refused_at_load(self):
        with tempfile.TemporaryDirectory() as d:
            reg, _ = PL.planted_evidence(d)
            with open(os.path.join(d, "planted_pairs.tsv"), "a", encoding="utf-8") as fh:
                fh.write("3\tc1\t1\t2\tc2\t1\t2\n")
            with self.assertRaises(LM.LinkEvidenceError):
                LM.load_registry(reg)

    def test_neg_registry_kind_outside_the_accepted_kinds(self):
        with tempfile.TemporaryDirectory() as d:
            reg, _ = PL.planted_evidence(d)
            rows = LM.read_table(reg)
            LM.write_table(reg, [dict(rows[0], evidence_kinds="gene_name")], LM.REGISTRY_COLS)
            with self.assertRaises(LM.LinkEvidenceError):
                LM.load_registry(reg)

    def test_neg_v2_bypass_texts_with_the_v2_source(self):
        """verify/v2.py: each crafted text, as written there (source OTO_pairs.tsv.gz, not a registered run), is refused"""
        for t in V2_BYPASS_TEXTS:
            self.refused(dict(BASE, evidence=t, evidence_source=V2_SOURCE), t)

    def test_neg_v2_bypass_texts_on_a_pair_not_in_the_source(self):
        """a name-joined pair is not a row of the registered run, so whatever its text says it is refused"""
        for t in V2_BYPASS_TEXTS:
            self.refused(dict(BASE, evidence=t, b_start0="5000", b_end="5100"), t)

    def test_neg_v2_headerless_column(self):
        import csv as _csv
        import io
        row = dict(BASE)
        txt = "\t".join(row) + "\n" + "\t".join(row.values()) + "\tjoined by gene name\n"
        rows = list(_csv.DictReader(io.StringIO(txt), delimiter="\t"))
        with self.assertRaises(LM.LinkEvidenceError):
            LM.check_links(rows, registry=self.R)

    def test_neg_no_evidence_source_column(self):
        row = dict(BASE)
        del row["evidence_source"]
        with self.assertRaises(LM.LinkEvidenceError):
            LM.check_links([row], registry=self.R)

    def test_pos_v2_false_refusals_pass(self):
        """verify/v2.py: texts of sequence / synteny evidence (and neutral ids) pass when the link is traceable"""
        for kw in V2_FALSE_REFUSALS:
            with self.subTest(kw=kw):
                self.ok(dict(BASE, **kw))

    def test_pos_kind_descriptions_pass_as_evidence(self):
        for k, desc in LM.LINK_EVIDENCE_KINDS.items():
            self.ok(dict(BASE, evidence_kind=k, evidence=desc, evidence_source="planted_all_kinds"))

    def test_v1_and_v2_name_words_give_warnings_only(self):
        w = []
        for t in ("joined by gene name", "same gene", "matched by locus tag", "NCBI GeneID equal", "same symbol"):
            self.ok(dict(BASE, evidence=t), w)
        self.assertEqual(len(w), 5)
        self.assertTrue(all(r["check"] == "link text warning" for r in w))
        w2 = []
        self.ok(dict(BASE, evidence="LASTZ chain, id 98%"), w2)
        self.assertEqual(w2, [])

    # ---- verify/v3.py (fix round 3)
    def _reg(self, d, src_text, **row):
        src = os.path.join(d, row.pop("file", "src.tsv"))
        with open(src, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(src_text)
        base = dict(run_id="R", path=os.path.basename(src), md5=LM._md5(src), evidence_kinds="protein_one_to_one,sequence_alignment,segment_alignment",
                    layout="rows", a_haplotype="=Gar", a_contig="ca", a_start="sa", a_end="ea", b_haplotype="=Mac", b_contig="cb", b_start="sb",
                    b_end="eb", start_base=0)
        base.update(row)
        reg = os.path.join(d, "reg_%s.tsv" % base["run_id"])
        LM.write_table(reg, [base], LM.REGISTRY_COLS)
        return reg

    def test_neg_v3_haplotypes_swapped(self):
        self.refused(dict(BASE, a_haplotype="Mac", b_haplotype="Gar"))

    def test_neg_v3_shared_contig_orientation_swap(self):
        with tempfile.TemporaryDirectory() as d:
            reg = self._reg(d, "ca\tsa\tea\tcb\tsb\teb\nLG01\t100\t200\tLG01\t500\t600\n")
            L2 = dict(BASE, evidence_kind="sequence_alignment", evidence_source="R", source_row="1", a_haplotype="Gar", a_contig="LG01", a_start0="500",
                      a_end="600", b_haplotype="Mac", b_contig="LG01", b_start0="100", b_end="200")
            with self.assertRaises(LM.LinkEvidenceError):
                LM.check_links([L2], registry=reg)
            LM.check_links([dict(L2, a_start0="100", a_end="200", b_start0="500", b_end="600")], registry=reg)       # the source orientation passes
            LM._SOURCE_CACHE.clear()

    def test_neg_v3_haplotype_column_of_the_source(self):
        with tempfile.TemporaryDirectory() as d:
            reg = self._reg(d, "ha\tca\tsa\tea\thb\tcb\tsb\teb\nMac\tc1\t100\t200\tGar\tc2\t300\t400\n", a_haplotype="ha", b_haplotype="hb")
            with self.assertRaises(LM.LinkEvidenceError):
                LM.check_links([dict(BASE, evidence_source="R", source_row="1", evidence_kind="protein_one_to_one")], registry=reg)
            LM._SOURCE_CACHE.clear()

    def test_neg_v3_literal_coordinates_in_the_registry(self):
        with tempfile.TemporaryDirectory() as d:
            reg = self._reg(d, "anything\tat_all\n", layout="keyvalue", a_contig="=c1", a_start="=100", a_end="=200", b_contig="=c2", b_start="=300", b_end="=400")
            with self.assertRaises(LM.LinkEvidenceError):
                LM.load_registry(reg)
            reg = self._reg(d, "ca\tsa\tea\tcb\tsb\teb\nc1\t100\t200\tc2\t300\t400\n", file="r4.tsv", run_id="R4", a_start="=100")
            with self.assertRaises(LM.LinkEvidenceError):
                LM.load_registry(reg)

    def test_v3_name_join_source_gives_warnings(self):
        with tempfile.TemporaryDirectory() as d:
            reg = self._reg(d, "gar_id\tmac_id\tgene_name\tca\tsa\tea\tcb\tsb\teb\nLOC1\tLOC1\ttp53\tc1\t100\t200\tc2\t300\t400\n")
            w = []
            LM.check_links([dict(BASE, evidence_source="R", source_row="1", evidence_kind="protein_one_to_one")], registry=reg, warnings=w)
            src = [r["detail"] for r in w if r["check"] == "source warning"]
            self.assertTrue(any("gene_name" in t for t in src), src)
            self.assertTrue(any("LOC-like" in t for t in src), src)
            self.assertTrue(any("gar_id and mac_id are equal" in t for t in src), src)
            LM._SOURCE_CACHE.clear()

    def test_v3_planted_source_gives_no_source_warning(self):
        w = []
        self.ok(dict(BASE), w)
        self.assertEqual([r for r in w if r["check"] == "source warning"], [])

    def test_neg_v3_off_by_one_start(self):
        self.refused(dict(BASE, a_start0="101"))

    def test_selftest_rows_all_pass(self):
        rows = PL.selftest()
        self.assertTrue(rows)
        self.assertTrue(all(r["result"] == "pass" for r in rows), rows)


class TestGeometry(unittest.TestCase):
    def test_forward_and_reversed(self):
        f = LM.TrackGeom(dict(track_id="t", haplotype="Gar", contig="c", start0=1000, end=2000), 0.0, 100.0, 0.0)
        r = LM.TrackGeom(dict(track_id="t", haplotype="Gar", contig="c", start0=1000, end=2000, reversed="yes"), 0.0, 100.0, 0.0)
        self.assertAlmostEqual(f.x(1250), 25.0)
        self.assertAlmostEqual(r.x(1250), 75.0)
        self.assertAlmostEqual(f.bp_per_mm, 10.0)

    def test_holds_and_inside(self):
        g = LM.TrackGeom(dict(track_id="t", haplotype="Gar", contig="c", start0=1000, end=2000), 0.0, 100.0, 0.0)
        self.assertTrue(g.holds("Gar", "c", 1900, 2100))
        self.assertFalse(g.inside("Gar", "c", 1900, 2100))
        self.assertFalse(g.holds("Mac", "c", 1200, 1300))
        self.assertFalse(g.holds("Gar", "c", 2000, 2100))      # half-open: end is outside


class TestAlluvial(unittest.TestCase):
    MEM = [dict(haplotype="Gar", rank="1", group="g1"), dict(haplotype="Gar", rank="2", group="g1"), dict(haplotype="Gar", rank="3", group="g2"),
           dict(haplotype="Gar", rank="4", group="g3"), dict(haplotype="Gar", rank="5", group=""),
           dict(haplotype="Mac", rank="1", group="g1"), dict(haplotype="Mac", rank="2", group="g2"), dict(haplotype="Mac", rank="3", group="g2"),
           dict(haplotype="Mac", rank="4", group="g4"), dict(haplotype="Mac", rank="5", group="not in a tree")]

    def test_counts(self):
        n, state = AL.counts(self.MEM)
        self.assertEqual((n["equal"], n["gar"], n["mac"], n["one"], n["notree"], n["groups"]), (0, 1, 1, 2, 2, 4))
        self.assertEqual(state["g1"], ("gar", 2, 1))
        self.assertEqual(state["g2"], ("mac", 1, 2))

    def test_spearman_ties_average(self):
        # scipy.stats.spearmanr([1, 2, 2, 3], [1, 3, 2, 4]) = 0.9486832980505138
        self.assertAlmostEqual(AL._spearman([1, 2, 2, 3], [1, 3, 2, 4]), 0.9486832980505138, places=9)
        self.assertAlmostEqual(AL._spearman([1, 2, 3, 4], [4, 3, 2, 1]), -1.0)

    def test_house_colours(self):
        from hogweave_modules import figstyle as S
        self.assertEqual(AL.STATE_COLOUR["gar"], S.GAR)
        self.assertEqual(AL.STATE_COLOUR["mac"], S.MAC)
        self.assertEqual(S.GAR, "#2f7fc1")


class TestArrayPath(unittest.TestCase):
    def test_tokens(self):
        self.assertEqual(AP.tokens("AAB|C"), ["A", "A", "B", "|", "C"])
        self.assertEqual(AP.tokens("A1.A12.B3"), ["A1", "A12", "B3"])


class TestPlugin(unittest.TestCase):
    def test_registered(self):
        self.assertIn("plot", P.BUILTIN)
        self.assertEqual(P.BUILTIN["plot"], "hogweave_modules.plot")


@unittest.skipUnless(HAS_MPL, "matplotlib not installed")
class TestRender(unittest.TestCase):
    def test_locusmap_planted_page(self):
        with tempfile.TemporaryDirectory() as d:
            LM.write_table(os.path.join(d, "genes.tsv"), [
                dict(track_id="g", haplotype="Gar", contig="c1", start0=100, end=200, strand="+", gene_class="a"),
                dict(track_id="m", haplotype="Mac", contig="c2", start0=300, end=400, strand="-", gene_class="a")],
                ["track_id", "haplotype", "contig", "start0", "end", "strand", "gene_class"])
            PL.planted_evidence(d)
            LM.write_table(os.path.join(d, "links.tsv"), [BASE], list(BASE))
            spec = dict(width_mm=120.0, height_mm=40.0, dpi=100, tables=dict(genes="genes.tsv", links="links.tsv"), evidence_registry="evidence_registry.tsv",
                        gene_classes=dict(a=dict(colour="#2a9d8f", key="planted gene")),
                        link_styles=dict(one_to_one=dict(colour="#d6dade", key="one-to-one protein pair")),
                        panels=[dict(letter="A", title="planted", left=1.0, top=4.0, width=110.0,
                                     tracks=[dict(track_id="g", haplotype="Gar", contig="c1", start0=0, end=1000, label="Gar"),
                                             dict(track_id="m", haplotype="Mac", contig="c2", start0=0, end=1000, label="Mac")])])
            sp = os.path.join(d, "spec.json")
            with open(sp, "w", encoding="utf-8") as fh:
                json.dump(spec, fh)
            res = LM.render_page(LM.load_spec(sp), os.path.join(d, "page"), base_dir=d, dpi=100, formats=("png",))
            self.assertTrue(os.path.isfile(os.path.join(d, "page.png")))
            with open(os.path.join(d, "page_AUDIT.tsv"), encoding="utf-8") as fh:
                audit = fh.read()
            self.assertIn("links drawn", audit)

    def test_locusmap_lists_every_undrawn_link_and_filters_by_panel(self):
        with tempfile.TemporaryDirectory() as d:
            LM.write_table(os.path.join(d, "genes.tsv"), [], ["track_id", "haplotype", "contig", "start0", "end", "strand", "gene_class"])
            off = dict(BASE, link_id="OFF", source_row="3", b_start0="5000", b_end="5100", panel="A")   # Mac end outside the 0-1000 window
            other = dict(BASE, link_id="OTHER", panel="B")                                       # belongs to panel B only
            on = dict(BASE, link_id="ON", panel="A")
            LM.write_table(os.path.join(d, "links.tsv"), [on, off, other], list(off))
            PL.planted_evidence(d)
            spec = dict(width_mm=120.0, height_mm=40.0, tables=dict(genes="genes.tsv", links="links.tsv"), evidence_registry="evidence_registry.tsv",
                        panels=[dict(letter="A", title="planted", left=1.0, top=4.0, width=110.0,
                                     tracks=[dict(track_id="g", haplotype="Gar", contig="c1", start0=0, end=1000),
                                             dict(track_id="m", haplotype="Mac", contig="c2", start0=0, end=1000)])])
            LM.render_page(spec, os.path.join(d, "page"), base_dir=d, dpi=100, formats=("png",))
            rows = LM.read_table(os.path.join(d, "page_AUDIT.tsv"))
            nd = [r for r in rows if r["check"] == "link not drawn"]
            self.assertEqual([r["item"] for r in nd], ["OFF"])
            self.assertIn("end b outside", nd[0]["detail"])
            shown = LM.read_table(os.path.join(d, "page_VALUES_SHOWN.tsv"))
            self.assertEqual([r["id"] for r in shown if r["kind"] == "link"], ["ON"])

    def test_arraypath_not_defined_and_audit(self):
        with tempfile.TemporaryDirectory() as d:
            loci = [dict(locus_id="L1", label="planted", section="s", n_Gar=3, n_Mac=3, n_shared_classes=1, n_Gar_only_classes=0, n_Mac_only_classes=0,
                         path_distance="0.5", path_distance_excess="0.1", n_Gar_used=0, n_Mac_used=3)]
            paths = [dict(locus_id="L1", haplotype="Gar", path="|||"), dict(locus_id="L1", haplotype="Mac", path="AAA")]
            copies = [dict(locus_id="L1", haplotype="Mac", K2P="0.01")]
            AP.render_page(loci, paths, copies, [dict(column="K2P", title="K2P", lim=0.2, ticks=[0, 0.1, 0.2])], os.path.join(d, "ap"), dpi=100, formats=("png",))
            a = LM.read_table(os.path.join(d, "ap_AUDIT.tsv"))
            self.assertTrue(any(r["panel"] == "B" and "no usable element in Gar" in r["value"] for r in a))
            self.assertTrue(any("violin not drawn" in r["item"] for r in a))

    def test_locusmap_refuses_unregistered_links_at_render(self):
        with tempfile.TemporaryDirectory() as d:
            PL.planted_evidence(d)
            LM.write_table(os.path.join(d, "genes.tsv"), [], ["track_id", "haplotype", "contig", "start0", "end", "strand", "gene_class"])
            for bad, reg in ((dict(BASE, evidence_source=V2_SOURCE), "evidence_registry.tsv"), (dict(BASE), None)):
                LM.write_table(os.path.join(d, "links.tsv"), [bad], list(bad))
                spec = dict(width_mm=120.0, height_mm=40.0, tables=dict(genes="genes.tsv", links="links.tsv"),
                            panels=[dict(letter="A", title="planted", left=1.0, top=4.0, width=110.0,
                                         tracks=[dict(track_id="g", haplotype="Gar", contig="c1", start0=0, end=1000),
                                                 dict(track_id="m", haplotype="Mac", contig="c2", start0=0, end=1000)])])
                if reg:
                    spec["evidence_registry"] = reg
                with self.assertRaises(LM.LinkEvidenceError):
                    LM.render_page(spec, os.path.join(d, "page"), base_dir=d, dpi=100, formats=("png",))


if __name__ == "__main__":
    unittest.main()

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
            evidence_source="planted_pairs_run1.tsv",
            a_haplotype="Gar", a_contig="c1", a_start0="100", a_end="200", b_haplotype="Mac", b_contig="c2", b_start0="300", b_end="400")


class TestLinkGuard(unittest.TestCase):
    def test_pos_evidence_link_passes(self):
        self.assertEqual(len(LM.check_links([dict(BASE)])), 1)

    def test_neg_name_based_links_are_refused(self):
        for bad in (dict(BASE, link_type="same_identifier"), dict(BASE, evidence="same LiftOn id"), dict(BASE, evidence_kind="gene_name"),
                    dict(BASE, category="same symbol"), dict(BASE, evidence="matched by name"), dict(BASE, evidence="LOC gene ids equal"),
                    dict(BASE, evidence_kind="")):
            with self.assertRaises(LM.LinkEvidenceError, msg=str(bad)):
                LM.check_links([bad])

    def test_neg_verify_bypasses_are_refused(self):
        """each bypass found by the verify round of 11 Dec 2026 (verify/v1.py)"""
        bypasses = [("evidence", "joined on gene_id"), ("evidence", "matched by locus tag"), ("evidence", "same NCBI GeneID"), ("evidence", "same GeneID"),
                    ("evidence", "matched by accession"), ("evidence", "LOC100 to LOC100"), ("evidence", "joined on gid"),
                    ("evidence", "same base id after suffix strip"), ("evidence", "matched on product description"),
                    ("evidence", "lifton copy of the same reference gene"), ("link_type", "same_gene"), ("evidence", "joined on gene ID"),
                    ("notes", "joined by gene name"), ("category", "same symbol"), ("evidence_source", "gene name table"), ("evidence_source", "")]
        for f, v in bypasses:
            with self.assertRaises(LM.LinkEvidenceError, msg="%s=%r" % (f, v)):
                LM.check_links([dict(BASE, **{f: v})])

    def test_pos_locus_word_is_not_a_loc_id(self):
        LM.check_links([dict(BASE, notes="locus 3, segment alignment")])

    def test_every_accepted_kind_passes(self):
        for k in LM.LINK_EVIDENCE_KINDS:
            LM.check_links([dict(BASE, evidence_kind=k)])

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
            LM.write_table(os.path.join(d, "links.tsv"), [BASE], list(BASE))
            spec = dict(width_mm=120.0, height_mm=40.0, dpi=100, tables=dict(genes="genes.tsv", links="links.tsv"),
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
            off = dict(BASE, link_id="OFF", b_start0="5000", b_end="5100", panel="A")          # Mac end outside the 0-1000 window
            other = dict(BASE, link_id="OTHER", panel="B")                                       # belongs to panel B only
            on = dict(BASE, link_id="ON", panel="A")
            LM.write_table(os.path.join(d, "links.tsv"), [on, off, other], list(off))
            spec = dict(width_mm=120.0, height_mm=40.0, tables=dict(genes="genes.tsv", links="links.tsv"),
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

    def test_locusmap_refuses_identifier_links_at_render(self):
        with tempfile.TemporaryDirectory() as d:
            bad = dict(BASE, evidence="same LiftOn id")
            LM.write_table(os.path.join(d, "links.tsv"), [bad], list(bad))
            LM.write_table(os.path.join(d, "genes.tsv"), [], ["track_id", "haplotype", "contig", "start0", "end", "strand", "gene_class"])
            spec = dict(width_mm=120.0, height_mm=40.0, tables=dict(genes="genes.tsv", links="links.tsv"),
                        panels=[dict(letter="A", title="planted", left=1.0, top=4.0, width=110.0,
                                     tracks=[dict(track_id="g", haplotype="Gar", contig="c1", start0=0, end=1000),
                                             dict(track_id="m", haplotype="Mac", contig="c2", start0=0, end=1000)])])
            with self.assertRaises(LM.LinkEvidenceError):
                LM.render_page(spec, os.path.join(d, "page"), base_dir=d, dpi=100, formats=("png",))


if __name__ == "__main__":
    unittest.main()

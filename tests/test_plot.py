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

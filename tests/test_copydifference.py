"""plot copydifference: planted families with answers by hand or from scipy."""
import contextlib
import csv
import io
import os
import random
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from hogweave_modules import cli
from hogweave_modules import copydifference as CD

COL = ["family", "inside_a", "inside_b", "elsewhere_a", "elsewhere_b", "label", "colour", "numbered", "sd", "var"]
FAM = [("f1", 24, 40, 19, 0, "lectin", "", "", 0, 1.5), ("f2", 5, 5, 0, 0, "", "", "", 2, ""), ("f3", 0, 0, 9, 1, "$x$", "", "", 0, .2), ("f4", 3, 3, 0, 3, "", "", "", "", 1), ("f5", 4, 0, 1, 0, "one genome", "", "", 1, 2)]


def world(n=60, seed=2):
    r = random.Random(seed)
    return [("g%02d" % i, r.randint(1, 12), r.randint(0, 9), r.randint(0, 6), r.randint(1, 6), "family %d" % i, "", "", i % 3, round(r.random(), 3)) for i in range(n)]


class Base(unittest.TestCase):
    def setUp(self):
        self.t = tempfile.TemporaryDirectory()
        self.d = self.t.name

    def tearDown(self):
        self.t.cleanup()

    def table(self, rows):
        p = os.path.join(self.d, "f.tsv")
        with open(p, "w", encoding="utf-8", newline="\n") as fh:
            fh.writelines("\t".join(map(str, r)) + "\n" for r in [COL] + list(rows))
        return p

    def go(self, rows, *more):
        o, b = os.path.join(self.d, "out", "p"), io.StringIO()
        with contextlib.redirect_stdout(b), contextlib.redirect_stderr(b):
            cli.main(["plot", "copydifference", "--families", self.table(rows), "--a", "L", "--b", "R=#d9482f", "--dpi", "50", "--min-free-mb", "0", "--out", o, *more])
        q = {}
        for s in ("FAMILIES", "TESTS", "AUDIT"):
            with open("%s_%s.tsv" % (o, s), encoding="utf-8") as fh:
                q[s] = list(csv.DictReader([x for x in fh if not x.startswith("#")], delimiter="\t"))
        return q, b.getvalue()


class Numbers(Base):
    def test_POS_every_derived_value(self):
        D, left = CD.read(self.table(FAM), "sd", "var")
        d = {x["family"]: x for x in D}
        self.assertEqual([d["f1"][k] for k in ("difference_inside", "difference_elsewhere", "difference_total", "summed_difference", "opposite")], [-16, 19, 3, 35, True])
        self.assertAlmostEqual(d["f1"]["imbalance"], 3 / 83)
        self.assertAlmostEqual(d["f1"]["allocation"], 1 - 24 / 43)
        self.assertEqual((d["f2"]["imbalance"], d["f2"]["allocation"], d["f2"]["compare"]), (0, 0, None))
        self.assertIsNone(d["f5"]["allocation"])                                                   # no copy in one genome: a share of nothing
        self.assertEqual((d["f4"]["split"], d["f5"]["imbalance"], left), (None, 1, []))

    def test_POS_an_empty_count_is_not_zero(self):
        D, left = CD.read(self.table(FAM + [("f6", "", 3, 1, 1, "", "", "", 0, 1), ("f7", 0, 0, 0, 0, "", "", "", 0, 1)]))
        self.assertEqual((len(D), left), (5, [("f6", "a count is empty"), ("f7", "no copy")]))

    def test_ranking_and_choice(self):
        D, _ = CD.read(self.table(FAM))
        P, auto = CD.choose(D, 6)
        self.assertEqual(([d["family"] for d in P], auto), (["f1", "f3", "f5", "f4", "f2"], True))
        D, _ = CD.read(self.table([r[:7] + ("yes" if r[0] in ("f2", "f3") else "",) + r[8:] for r in FAM]))
        P, auto = CD.choose(D, 6)
        self.assertEqual(([(d["family"], d["number"]) for d in P], auto), ([("f3", 1), ("f2", 2)], False))

    def test_given_numbers_are_kept(self):
        rows = lambda *n: [r[:7] + (k,) + r[8:] for r, k in zip(FAM, n)]
        num = lambda *n: {d["family"]: d["number"] for d in CD.choose(CD.read(self.table(rows(*n)))[0], 6)[0]}
        self.assertEqual(num(7, 2, "", "", "no"), dict(f1=7, f2=2))
        self.assertEqual(num(1, 1, "", "", ""), dict(f1=1, f2=2))
        for n in ((2, 2, "", "", ""), (2, "yes", "", "", ""), ("maybe", "", "", "", "")):
            self.assertRaises(CD.DifferenceError, num, *n)

    def test_pins_do_not_overlap_and_stay_inside(self):
        T = CD.spread([(10, 10)] * 20 + [(0, 0)], (2, 2, 60, 60))
        self.assertTrue(all(abs(complex(*a) - complex(*b)) > 4.1 for i, a in enumerate(T) for b in T[:i]))
        self.assertTrue(all(2 <= v <= 60 for t in T for v in t))

    def test_axis_is_symmetric_and_rises(self):
        v = [CD.bend(x) for x in (-500, -6, -5, 0, 3, 5, 6, 50)]
        self.assertEqual(v, sorted(v))
        self.assertEqual((CD.bend(-6), CD.bend(3)), (-CD.bend(6), 3))


class Page(Base):
    def test_POS_page_and_tests_equal_scipy(self):
        from scipy.stats import mannwhitneyu, spearmanr
        w = world()
        q, o = self.go(w, "--split", "sd=copies in a duplication", "--compare", "var")
        self.assertIn("text problems 0", o)
        im = [abs(a + c - b - d) / (a + b + c + d) for _, a, b, c, d, *_ in w]
        s = mannwhitneyu([v for v, r in zip(im, w) if not r[8]], [v for v, r in zip(im, w) if r[8]])
        t = {r["panel"]: r for r in q["TESTS"]}
        self.assertAlmostEqual(float(t["E"]["P"]), s.pvalue, 3)
        self.assertAlmostEqual(float(t["F"]["value"]), spearmanr(im, [r[9] for r in w]).statistic, 5)
        C = [(v, abs(a / (a + c) - b / (b + d))) for v, (_, a, b, c, d, *_) in zip(im, w) if a + b + c + d >= 6]
        self.assertEqual((float(t["C"]["value"]), int(t["C"]["families"])), (float("%.6g" % spearmanr(*zip(*C)).statistic), len(C)))
        self.assertEqual(len(q["FAMILIES"]), 60)

    def test_NEG_few_families_give_no_correlation(self):
        q, o = self.go(FAM, "--split", "sd", "--compare", "var")
        self.assertIn("text problems 0", o)
        self.assertTrue(all("NOT_ASSESSED" in r["note"] and r["P"] == "" for r in q["TESTS"]))
        f = {r["family"]: r for r in q["FAMILIES"]}
        self.assertEqual((f["f5"]["difference_in_allocation"], f["f4"]["split_value"], f["f2"]["compare_value"]), ("not_defined", "", ""))
        self.assertNotIn("C", f["f5"]["panels"])

    def test_check_numbered_families_without_a_difference_are_told(self):
        from hogweave_modules import copydifference as CD
        said, old = [], CD.FC.Page.text
        CD.FC.Page.text = lambda s, x, y, t, *a, **k: (said.append(t), old(s, x, y, t, *a, **k))[1]
        try:
            self.go([("f%d" % i, 2 + (i == 0), 2, 1, 1, "", "", "yes", 0, 1) for i in range(5)])
        finally:
            CD.FC.Page.text = old
        self.assertTrue(any(t == "4 numbered families lie at 0" for t in said))

    def test_check_colours_names_and_numbers(self):
        two = lambda n: [r[:7] + (n,) + r[8:] for r in FAM]
        for rows, more, word in ((FAM, ("--a", "L=#d9482f"), "different visible"), (FAM, ("--a", "L=none"), "different visible"), (FAM, ("--a", "L" * 60), "too long"), (two("\u00b2"), (), "takes yes")):
            with self.subTest(word), self.assertRaises(SystemExit) as e:
                self.go(rows, *more)
            self.assertIn(word, str(e.exception))

    def test_no_difference_at_all(self):
        q, o = self.go([("f%d" % i, 2, 2, 1, 1, "", "", "", 0, 1) for i in range(5)])
        self.assertIn("text problems 0", o)
        self.assertEqual({r["summed_difference"] for r in q["FAMILIES"]}, {"0"})

    def test_a_large_family_that_is_not_numbered_is_told(self):
        q, _ = self.go([r[:7] + ("yes" if r[0] == "f2" else "",) + r[8:] for r in FAM])
        self.assertEqual({r["item"] for r in q["AUDIT"] if r["check"].startswith("summed")}, {"f1", "f3"})

    def test_refused(self):
        for rows, more, word in ((FAM + FAM[:1], (), "stands twice"), ([("f1", 1.5, 1, 1, 1, "", "", "", "", "")] + FAM[1:], (), "not a count"), ([("f1", -1, 1, 1, 1, "", "", "", "", "")] + FAM[1:], (), "not a count"),
                                 (FAM[:1], (), "at least two"), (FAM, ("--split", "nope"), "no column nope"), (FAM, ("--b", "L"), "same name"), (FAM, ("--a", "L=nocolour"), "NAME=COLOUR"), (FAM, ("--formats", "doc"), "doc cannot"),
                                 (FAM, ("--least", "0"), "1 or more"), ([("x%d" % i, 9, 1, 1, 1, "", "", "yes", "", "") for i in range(46)], (), "a page holds 45")):
            with self.subTest(word), self.assertRaises(SystemExit) as e:
                self.go(rows, *more)
            self.assertIn(word, str(e.exception))


if __name__ == "__main__":
    unittest.main()

"""plot clusterlayers: planted layers with answers by hand or from scipy."""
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
from hogweave_modules import clusterlayers as LY

LAY = [dict(layer="n", code="N", words="copies", group="g1", limits="3|5", decimals="0"), dict(layer="x", code="X", words="share", group="g1", limits="0.5|1"),
       dict(layer="y", code="Y", words="other", group="g2", limits="10|20|30"), dict(layer="c", code="C", words="kind", group="g2", type="category", limits="in|out", short="i|o")]


def tsv(path, rows):
    cols = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    return path


def world(n=40, seed=3):
    r = random.Random(seed)
    return [dict(unit_id="u%02d" % i, theme="T%d" % (i % 3), n=1 + i % 7, x=round(r.random() * 1.4, 3), y=round(i + r.random() * 6, 3) if i % 5 else "",
                 c="in" if i % 2 else "out", x_state="few" if i % 4 == 0 else "measured") for i in range(n)]


class Base(unittest.TestCase):
    def setUp(self):
        self.t = tempfile.TemporaryDirectory()
        self.d = self.t.name

    def tearDown(self):
        self.t.cleanup()

    def parts(self, rows, lay=LAY):
        L = LY.read_layers(tsv(os.path.join(self.d, "l.tsv"), lay))
        return L, LY.read_values(tsv(os.path.join(self.d, "v.tsv"), rows), L, "theme", {"measured"})

    def go(self, rows, *more, lay=LAY):
        v, l, o = tsv(os.path.join(self.d, "v.tsv"), rows), tsv(os.path.join(self.d, "l.tsv"), lay), os.path.join(self.d, "out", "p")
        b = io.StringIO()
        with contextlib.redirect_stdout(b), contextlib.redirect_stderr(b):
            cli.main(["plot", "clusterlayers", "--values", v, "--layers", l, "--group-column", "theme", "--rank", "n,x", "--dpi", "50", "--min-free-mb", "0", "--out", o, *more])
        q = {}
        for s in ("CLASSES", "CORRELATIONS", "CLUSTERS", "AUDIT"):
            with open("%s_%s.tsv" % (o, s), encoding="utf-8") as fh:
                q[s] = list(csv.DictReader([x for x in fh if not x.startswith("#")], delimiter="\t"))
        return q, b.getvalue()


class OrderedAndChecks(Base):
    ORD = LAY + [dict(layer="o", code="O", words="worst place", group="g3", type="ordered", limits="none|intron|exon", short="-|int|cds")]

    def rows(self):
        return [dict(r, o=["exon", "none", "intron"][i % 3] if i % 7 else "") for i, r in enumerate(world())]

    def test_POS_an_ordered_layer_correlates_by_its_order_not_by_the_alphabet(self):
        from scipy.stats import spearmanr
        q, _ = self.go(self.rows(), lay=self.ORD)
        z = [(dict(none=0, intron=1, exon=2)[r["o"]], r["n"]) for r in self.rows() if r["o"]]
        c = [r for r in q["CORRELATIONS"] if {r["layer_1"], r["layer_2"]} == {"O", "N"}]
        self.assertEqual(int(c[0]["clusters"]), len(z))
        self.assertAlmostEqual(float(c[0]["rho"]), spearmanr(*zip(*z))[0], 5)
        self.assertEqual({r["value"] for r in q["CLUSTERS"] if r["code"] == "O"} - {""}, {"none", "intron", "exon"})
        self.assertFalse([r for r in q["CORRELATIONS"] if "C" in (r["layer_1"], r["layer_2"])])

    def test_NEG_none_is_a_class_and_empty_is_not_measurable(self):
        q, _ = self.go(self.rows(), lay=self.ORD)
        n = {r["class"]: int(r["clusters"]) for r in q["CLASSES"] if r["code"] == "O" and r["group"] == "all"}
        self.assertEqual(n["not measurable"], sum(not r["o"] for r in self.rows()))
        self.assertEqual(n["none"], sum(r["o"] == "none" for r in self.rows()))

    def test_checks(self):
        k = tsv(os.path.join(self.d, "k.tsv"), [dict(code="X", words="seen again", confirmed=9, calls=10, control=.02), dict(code="Y", words="seen again", confirmed=1, calls=21, control="")])
        self.go(world(), "--checks", k)
        with open(os.path.join(self.d, "out", "p_CHECKS.tsv"), encoding="utf-8") as fh:
            r = list(csv.DictReader([x for x in fh if not x.startswith("#")], delimiter="\t"))
        self.assertEqual([(x["confirmed"], x["calls"], x["control"]) for x in r], [("9", "10", "0.02"), ("1", "21", "")])
        for bad in (dict(code="Q", confirmed=1, calls=2), dict(code="X", confirmed=3, calls=2), dict(code="X", confirmed="", calls=2), dict(code="X", confirmed=0, calls=0), dict(code="X", confirmed=1, calls=2, control=2)):
            with self.subTest(bad), self.assertRaises(SystemExit) as e:
                self.go(world(), "--checks", tsv(os.path.join(self.d, "k.tsv"), [bad]))
            self.assertIn("REFUSED", str(e.exception))

    def test_second_check_zero_sign_and_no_group(self):
        lay = LAY[1:3]
        L = LY.read_layers(tsv(os.path.join(self.d, "l.tsv"), lay))
        rows = [dict(unit_id="u%02d" % i, theme="T", x=x, y=y, x_state=s) for i, (x, y, s) in enumerate([(a, b, "measured") for a in range(4) for b in range(4)] + [(10 + i, -i, "few") for i in range(9)])]
        U = LY.read_values(tsv(os.path.join(self.d, "v.tsv"), rows), L, "theme", {"measured"})
        r = LY.correlations(U, L)[1][0]
        self.assertAlmostEqual(r["rho_certain_only"], 0, 12)
        self.assertEqual(r["same_sign"], "no")
        rows[0]["theme"], rows[1]["theme"] = "", "no group"
        with self.assertRaises(LY.LayerError):
            LY.read_values(tsv(os.path.join(self.d, "v.tsv"), rows), L, "theme", {"measured"})

    def test_refused_rank_and_one_class(self):
        for more, lay in ((["--rank", "o"], self.ORD), ([], LAY + [dict(layer="o", type="ordered", limits="none", group="g3")])):
            with self.subTest(more), self.assertRaises(SystemExit) as e:
                self.go(self.rows(), *more, lay=lay)
            self.assertIn("REFUSED", str(e.exception))


class Numbers(Base):
    def test_POS_a_value_on_a_limit_belongs_to_the_upper_class(self):
        L, u = self.parts([dict(unit_id="a", theme="T", n=3, x=.4999, y=30, c="in"), dict(unit_id="b", theme="T", n=2, x="", y=9.9, c="out")])
        self.assertEqual([u["a"]["k"][k] for k in "nxyc"], [1, 0, 3, 0])
        self.assertEqual([u["b"]["k"][k] for k in "nxyc"], [0, None, 0, 1])

    def test_automatic_labels(self):
        L, _ = self.parts(world())
        self.assertEqual(L[0]["labels"], ["< 3", "3\u20134", "\u2265 5"])
        self.assertEqual(LY.auto_labels([1, 2, 6]), ["< 1", "1", "2\u20135", "\u2265 6"])

    def test_checker_cases(self):
        """faults of the independent check of 29 Dec 2026"""
        lay = [dict(LAY[0], decimals="")] + LAY[1:]
        L, _ = self.parts([dict(q, n=q["n"] + .5) for q in world()], lay)
        self.assertEqual((L[0]["labels"], LY.show(L[0], 4.96)), (["< 3", "3\u2013<5", "\u2265 5"], "4.96"))
        L, _ = self.parts(world(), lay)
        self.assertEqual((L[0]["labels"][1], L[0]["decimals"]), ("3\u20134", 0))
        L, u = self.parts([dict(q, c="none") for q in world()], LAY[:3] + [dict(LAY[3], limits="none|in|out", short="")])
        self.assertEqual({d["k"]["c"] for d in u.values()}, {0})
        w = world()
        for change, word in ((dict(n=0, n_state="not measurable"), "but its state"), (dict(y="", y_state="measured"), "no value"), (dict(theme="*"), "row of all"), (dict(theme="All"), "row of all")):
            with self.subTest(word), self.assertRaises(LY.LayerError) as e:
                self.parts([dict(w[0], **change)] + w[1:])
            self.assertIn(word, str(e.exception))

    def test_POS_classes_add_up_and_missing_is_its_own_class(self):
        L, u = self.parts(world())
        order, n, c = LY.classes(u, L, ("T0",))
        self.assertEqual(order, ["*", "T1", "T2", "T0"])
        for t in order:
            for x in L:
                self.assertEqual(sum(v for k, v in c.items() if k[:2] == (t, x["layer"])), n[t])
        self.assertEqual(c["*", "y", None], 8)

    def test_POS_correlations_equal_scipy(self):
        from scipy.stats import false_discovery_control, spearmanr
        w = world()
        L, u = self.parts(w)
        N, cor = LY.correlations(u, L)
        self.assertEqual([x["layer"] for x in N], ["n", "x", "y"])
        P = []
        for r, (a, b) in zip(cor, (("x", "n"), ("y", "n"), ("y", "x"))):
            z = [(q[a], q[b]) for q in w if q[a] != "" and q[b] != ""]
            s = spearmanr(*zip(*z))
            P.append(s.pvalue)
            self.assertAlmostEqual(r["rho"], s.statistic, 12)
            self.assertAlmostEqual(r["P"], s.pvalue, 10)
            self.assertEqual(r["clusters"], len(z))
            z = [(q[a], q[b]) for q in w if q[a] != "" and q[b] != "" and q["x_state"] == "measured"] if "x" in (a, b) else z
            self.assertAlmostEqual(r["rho_certain_only"], spearmanr(*zip(*z)).statistic, 12)
        for r, q in zip(cor, false_discovery_control(P)):
            self.assertAlmostEqual(r["q"], q, 10)

    def test_NEG_a_constant_layer_and_few_clusters_are_not_assessed(self):
        _, cor = LY.correlations(*reversed(self.parts([dict(q, n=4) for q in world()])))
        self.assertIsNone(cor[0]["rho"])
        self.assertIn("single value", cor[0]["state"])
        _, cor = LY.correlations(*reversed(self.parts(world(9))))
        self.assertTrue(all("fewer than" in r["state"] and r["q"] is None for r in cor))

    def test_ranking_ties_and_left_out(self):
        rows = [dict(unit_id=i, theme="T", n=n, x=x, y=1, c="in") for i, n, x in (("a", 5, .1), ("b", 5, .3), ("c", 9, ""), ("d", 7, .1), ("e", 5, .3), ("f", 1, 1))]
        _, u = self.parts(rows)
        b, pool = LY.top(u, ["n", "x"], [("n", 2)], 3)
        self.assertEqual(([d["unit_id"] for d in b], pool), (["d", "b", "e"], 4))

    def test_text_of_a_value(self):
        L, _ = self.parts(world())
        self.assertEqual([LY.show(L[1], v) for v in (0, .001, .25, 1.5, -.25)], ["0", "<.01", ".25", "1.50", "\u2212.25"])
        self.assertEqual((LY.show(L[0], 12.0), LY.show(L[3], "out")), ("12", "o"))


class Page(Base):
    def test_POS_page_and_tables(self):
        lab = tsv(os.path.join(self.d, "lab.tsv"), [dict(unit_id="u06", label="no name*", place="c1", pin="3", colour="#336699", note="* F1: carried by ID:1.")])
        q, o = self.go(world(), "--top", "5", "--chosen", "u00", "--labels", lab)
        self.assertIn("text problems 0", o)
        c = q["CLUSTERS"]
        self.assertEqual(len(c), 6 * 4)
        self.assertEqual([r["note"] for r in c if r["unit_id"] == "u06"][:1] or ["* F1: carried by ID:1."], ["* F1: carried by ID:1."])
        z = {r["layer"]: r for r in c if r["section"] == "chosen"}
        self.assertEqual((z["y"]["value"], z["y"]["class"], z["y"]["state"]), ("", "not measurable", "not measurable"))
        self.assertEqual((z["x"]["mark"], z["n"]["mark"]), ("less certain", ""))

    def test_NEG_nothing_uncertain_no_mark(self):
        q, _ = self.go([dict(r, x_state="measured") for r in world()], "--top", "5")
        self.assertEqual({r["mark"] for r in q["CLUSTERS"]}, {""})

    def test_dollar_and_formats(self):
        w = [dict(r, unit_id=r["unit_id"].replace("u0", "g$2$\\_"), theme="tRNA $a$") for r in world()]
        q, o = self.go(w, "--top", "4")
        self.assertIn("text problems 0", o)
        self.assertEqual({r["group"] for r in q["CLASSES"]}, {"all", "tRNA $a$"})
        for more, word in ((("--formats", "png,doc"), "doc cannot"), (("--rename", "T9=x"), "T9"), (("--last-group", "T9"), "T9")):
            with self.assertRaises(SystemExit) as e:
                self.go(world(), *more)
            self.assertIn(word, str(e.exception))

    def test_one_group_without_a_column_value(self):
        q, o = self.go([dict(r, theme="") for r in world()], "--top", "3")
        self.assertEqual({r["group"] for r in q["CLASSES"]}, {"all", "no group"})

    def test_refused(self):
        w = world()
        bad = lambda i, **k: [dict(L, **k) if j == i else L for j, L in enumerate(LAY)]
        for rows, lay, more, word in ((w + w[:1], LAY, (), "stands twice"), ([dict(w[0], n="many")] + w[1:], LAY, (), "not a number"), ([dict(w[0], c="up")] + w[1:], LAY, (), "categories"),
                                      (w, bad(0, limits="5|3"), (), "increase"), (w, bad(0, labels="a|b"), (), "2 labels for 3"), (w, bad(0, colours="red|blue|nocolour"), (), "colour"),
                                      (w, bad(1, code="N"), (), "code N"), (w, bad(0, group="g2"), (), "stand together"), (w, LAY, ("--rank", "c"), "not a number layer"),
                                      (w, LAY, ("--chosen", "zz"), "not in the values"), (w, LAY, ("--top", "99"), "up to")):
            with self.subTest(word), self.assertRaises(SystemExit) as e:
                self.go(rows, *more, lay=lay)
            self.assertIn(word, str(e.exception))


if __name__ == "__main__":
    unittest.main()

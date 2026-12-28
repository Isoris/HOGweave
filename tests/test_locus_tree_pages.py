"""plot locuspage and plot treeprofile: planted inputs with known answers (POS) and what must be refused (NEG)."""
import argparse
import json
import os
import random
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from hogweave_modules import locuspage as LP  # noqa: E402
from hogweave_modules import treeprofile as TP  # noqa: E402


class Base(unittest.TestCase):
    def setUp(self):
        self.t = tempfile.TemporaryDirectory()
        self.d = self.t.name

    def tearDown(self):
        self.t.cleanup()

    def put(self, name, rows):
        with open(os.path.join(self.d, name), "w", encoding="utf-8", newline="\n") as fh:
            fh.write(rows if isinstance(rows, str) else "".join("\t".join(map(str, r)) + "\n" for r in rows))

    def args(self, spec):
        self.put("s.json", json.dumps(spec))
        return argparse.Namespace(spec=os.path.join(self.d, "s.json"), out=os.path.join(self.d, "o", "p"), dpi=50, formats="png")

    def refuse(self, word, f):
        with self.subTest(word), self.assertRaises((LP.LocusError, TP.ProfileError)) as e:
            f()
        self.assertIn(word, str(e.exception))


CH = ("copy_id", "track", "start0", "end", "strand", "class", "group", "dom")
COP = [CH, ("a1", "A", 1000, 2000, "+", "g", "G1", "yes"), ("a2", "A", 3000, 3400, "-", "g", "G1", ""), ("a3", "A", 5000, 9000, "+", "o", "G2", "yes"), ("a4", "A", 9000, 9900, "", "g", "", "yes"),
       ("b1", "B", 20500, 21000, "+", "g", "G2", "yes"), ("b2", "B", 25000, 26000, "-", "g", "G1", "yes"), ("b3", "B", 27000, 27010, "+", "o", "G3", "")]
LIN = [("copy_a", "copy_b", "style"), ("b2", "a1", "s"), ("a1", "b2", "s"), ("a1", "a2", "w"), ("a3", "b1", "w"), ("a3", "zz", "s")]


class Locus(Base):
    def go(self, cop=COP, lin=LIN, files=(), **k):
        self.put("c.tsv", cop)
        self.put("l.tsv", lin)
        for n, r in files:
            self.put(n, r)
        s = dict(tracks=[dict(key="A", text="first", contig="C_a_LG1", start0=0, end=10000, colour="#2f7fc1"), dict(key="B", text="second", contig="C_b_LG2", start0=20000, end=30000, colour="#d9482f")], copies="c.tsv", links="l.tsv",
                 classes=dict(g=dict(text="gene"), o=dict(text="open", fill="open")), strips=[dict(column="dom", text="domain", values=[dict(key="yes", text="found", colour="#333388")])], link_styles=[dict(key="s", text="strong"), dict(key="w", text="weak", dashed="yes")])
        return LP.run(self.args(dict(s, **k)))

    def test_POS_groups_links_and_order(self):
        files, d, C, L, audit = self.go()
        self.assertFalse([a for a in audit if a["check"].startswith(("overlap", "outside"))])
        by = {r["copy_id"]: r for r in C}
        self.assertEqual([by[c]["label"] for c in ("a1", "a3", "b1", "b3", "a4")], ["H1", "H2", "H2", "", ""])          # order of the first track; one-sided and missing groups get no label
        self.assertEqual([(q["copy_a"], q["copy_b"], q["where"], q["label"]) for q in L], [("a1", "b2", "between", "H1"), ("a1", "a2", "within", "H1"), ("a3", "b1", "between", "H2")])      # twice the same pair = one link
        self.assertEqual((by["a1"]["links_between"], by["a1"]["links_within"], by["b3"]["links_between"]), (1, 1, 0))
        self.assertTrue(any("not on the page" in a["check"] and a["value"] == 1 for a in audit))
        x = [float(by[c]["x_column_mm"]) for c in ("a1", "a2", "a3", "a4")]
        self.assertEqual(x, sorted(x))
        with open(files[1], encoding="utf-8") as fh:
            self.assertFalse([l for l in fh if not l.startswith("#") and "#" in l])                                        # no colour is cut by a reader of comments

    def test_POS_reversed_track(self):
        t = [dict(key="A", text="first", contig="x", start0=0, end=10000, colour="blue", reversed="yes"), dict(key="B", text="second", contig="y", start0=20000, end=30000, colour="red")]
        _, d, C, L, _ = self.go(tracks=t)
        by = {r["copy_id"]: r for r in C}
        self.assertGreater(float(by["a1"]["x_gene_mm"]), float(by["a3"]["x_gene_mm"]))
        self.assertEqual(by["a3"]["label"], "H1")                                                                          # labels follow the drawn order
        self.assertAlmostEqual(d["T"][0]["X"](0) + d["T"][0]["X"](10000), d["T"][1]["X"](20000) + d["T"][1]["X"](30000), 6)

    def test_POS_crowded_columns_never_hide_a_copy(self):
        cop = [CH] + [("a%d" % i, "A", 5000 + 2 * i, 5001 + 2 * i, "+", "g", "G%d" % (i % 30), "yes") for i in range(120)] + [("b%d" % i, "B", 20100 + 50 * i, 20120 + 50 * i, "-", "g", "G%d" % (i % 30), "") for i in range(60)]
        _, d, C, L, audit = self.go(cop=cop, lin=LIN[:1], width_mm=250)
        x = sorted(float(r["x_column_mm"]) for r in C if r["track"] == "A")
        self.assertGreater(min(b - a for a, b in zip(x, x[1:])), .5)
        self.assertFalse([a for a in audit if a["check"].startswith(("overlap", "outside"))])

    def test_POS_blocks(self):
        p = [(i * 10, 100 + i * 10) for i in range(4)] + [(1000, 500), (1010, 490), (1020, 480), (5000, 480)]
        self.assertEqual([len(b) for b in LP.bands(p, 50)], [4, 3, 1])
        self.assertEqual([len(b) for b in LP.bands([(0, 0), (10, 10), (20, 5)], 50)], [2, 1])                              # a change of direction ends a block
        gene = [("track", "start0", "end", "strand", "class"), ("A", 100, 300, "+", "n"), ("A", 50000, 50100, "+", "n")]
        pair = [("start0_a", "end_a", "start0_b", "end_b"), (100, 300, 20100, 20300), (400, 500, 20400, 20500)]
        _, d, *_, audit = self.go(files=[("g.tsv", gene), ("p.tsv", pair), ("o.tsv", [("track", "start0", "end"), ("A", 1000, 9900)])], genes="g.tsv", gene_classes=dict(n=dict(text="neighbour", colour="#8e6bbf")), pairs="p.tsv", outlines="o.tsv", marks="o.tsv")
        self.assertEqual([len(b) for b in d["blocks"]], [2])
        self.assertTrue(any("genes outside" in a["check"] for a in audit))

    def test_POS_spread(self):
        y = LP.spread([1, 1, 1, 9], [2, 2, 2], 0, 20)
        self.assertEqual([round(v, 6) for v in y], [0, 2, 4, 9])
        self.assertTrue(all(b - a >= 2 - 1e-9 for a, b in zip(y, y[1:])))

    def test_NEG_refused(self):
        bad = lambda i, **k: [CH] + [tuple(k.get(h, v) if n == i else v for h, v in zip(CH, r)) for n, r in enumerate(COP[1:])]
        for word, k in (("stands twice", dict(cop=COP + [COP[1]])), ("outside the window", dict(cop=bad(0, start0=50000, end=60000))), ("before end", dict(cop=bad(0, end=1000))), ("no position", dict(cop=bad(0, start0="1.5"))), ("unknown track", dict(cop=bad(0, track="Z"))),
                        ("not in the spec", dict(cop=bad(0, dom="maybe"))), ("class", dict(cop=bad(0, **{"class": "x"}))), ("strand", dict(cop=bad(0, strand="x"))), ("not in link_styles", dict(lin=LIN + [("a1", "b1", "q")])), ("linked to itself", dict(lin=LIN + [("a1", "a1", "s")])),
                        ("two tracks", dict(tracks=[])), ("up to 5", dict(strips=[dict(column="dom", text="x", values=[])] * 6)), ("is not there", dict(genes="no.tsv")), ("too many", dict(cop=[CH] + [("a%d" % i, "A", i, i + 1, "+", "g", "", "") for i in range(500)], lin=LIN[:1])),
                        ("form told", dict(strips=[dict(text="x")])), ("no colour", dict(tracks=[dict(key="A", text="f", contig="x", start0=0, end=10000, colour="nocolour"), dict(key="B", text="s", contig="y", start0=20000, end=30000, colour="red")]))):
            self.refuse(word, lambda: self.go(**k))


NH = ("node", "parent", "length", "tip", "event", "support_ok")
NOD = [NH, ("r", "", "", "", "duplication", "no"), ("n", "r", .1, "", "speciation", "yes"), ("x1", "n", .2, "t1", "", ""), ("x2", "n", .3, "t2", "", ""), ("x3", "r", .5, "t3", "", "")]
TIP = [("tip", "group", "label", "copy_id", "no_variants"), ("t1", "g", "1", "c1", ""), ("t2", "g", "2", "c2", ""), ("t3", "h", "3", "c3", "other species")]
ALN = ">t1\nACDEFG\n>t2\nACDEF-\n>t3\nAWWEFX\n"
PRO = ">t1\nMMACDEKFG*\n>t2\nACDEF\n>t3\nAWWEF\n"
VAR = [("tip", "position", "ref_aa", "score"), ("t1", 3, "A", -8), ("t1", 7, "K", -9), ("t1", 8, "F", -7), ("t1", 4, "C", -1), ("t1", 5, "C", -9), ("t1", 99, "C", -9), ("tz", 1, "C", -9)]
DOM = [("tip", "start", "end", "name"), ("t1", 3, 5, "one"), ("t2", 1, 3, "one"), ("t1", 1, 9, "other")]


class Tree(Base):
    def go(self, nod=NOD, tip=TIP, aln=ALN, pro=PRO, var=VAR, **k):
        for n, r in (("n.tsv", nod), ("t.tsv", tip), ("a.fa", aln), ("p.fa", pro), ("v.tsv", var), ("d.tsv", DOM)):
            self.put(n, r)
        s = dict(nodes="n.tsv", tips="t.tsv", alignment="a.fa", proteins="p.fa", variants="v.tsv", variant_limit=-7, domains="d.tsv", domain_colours=dict(one="#5b8fc7"), window=2, groups=[dict(key="g", text="G", colour="#2f7fc1"), dict(key="h", text="H", colour="#d9482f", italic="yes")])
        return TP.run(self.args({a: b for a, b in dict(s, **k).items() if b is not None}))

    def test_POS_by_hand(self):
        files, d, tips, audit = self.go()
        self.assertFalse([a for a in audit if a["check"].startswith(("overlap", "outside"))])
        t = {r["tip"]: r for r in tips}
        self.assertEqual([r["tip"] for r in tips], ["t1", "t2", "t3"])
        self.assertEqual([t[k]["share_different_from_consensus"] for k in ("t1", "t2", "t3")], ["0", "0", "0.4"])            # consensus ACDEFG; X is unknown, no difference
        self.assertEqual([t["t1"][k] for k in ("variants", "variants_at_or_below_limit", "variants_placed", "variants_not_placed")], [6, 5, 3, 3])
        self.assertEqual([t["t2"]["variants"], t["t3"]["variants"]], [0, ""])                                                 # measured and none is 0; not measured is empty
        v = {(x["position"], x["ref_aa"]): (x["column"], x["state"]) for x in d["vs"]}
        self.assertEqual([v[3, "A"], v[8, "F"], v[4, "C"]], [(0, "placed"), (4, "placed"), (1, "placed")])
        self.assertEqual([v[7, "K"][1], v[5, "C"][1], v[99, "C"][1]], ["column not in the alignment", "other residue in the protein", "beyond the protein"])
        self.assertEqual(d["arch"], [("one", "#5b8fc7", 0.0, 3.0, 2)])
        self.assertEqual(d["share"].shape, (3, 3))
        self.assertTrue(TP.np.isnan(d["share"][2, 2]) == False)                                                               # 1 of 2 residues is half of the window: measured
        self.assertAlmostEqual(d["N"]["x2"]["dist"], .4)

    def test_POS_embedding(self):
        self.assertEqual(TP.embed("ACD", "ACCACD"), [3, 4, 5])                                                                # neighbours stay together
        self.assertIsNone(TP.embed("AXD", "ACCACD"))
        rng = random.Random(5)
        for _ in range(200):
            f = "".join(rng.choice("ACD") for _ in range(rng.randint(1, 9)))
            ix = sorted(rng.sample(range(len(f)), rng.randint(1, len(f))))
            p = "".join(f[i] for i in ix)
            got = TP.embed(p, f)
            runs = lambda q: sum(b == a + 1 for a, b in zip(q, q[1:]))
            import itertools
            best = max(runs(q) for q in itertools.combinations(range(len(f)), len(p)) if "".join(f[i] for i in q) == p)
            self.assertEqual("".join(f[i] for i in got), p)
            self.assertEqual((sorted(set(got)), runs(got)), (got, best))

    def test_POS_without_variants_and_many_leaves(self):
        _, d, tips, _ = self.go(variants=None, domains=None, proteins=None)
        self.assertEqual((tips[0]["variants"], tips[0]["no_variants"]), ("", "no variant table"))
        n = 150
        nod = [NH, ("r", "", 0, "", "", "")] + [("x%d" % i, "r", .1 + i / 100, "t%d" % i, "", "") for i in range(n)]
        _, d, tips, audit = self.go(nod=nod, tip=[TIP[0]] + [("t%d" % i, "g", "123", "", "") for i in range(n)], aln="".join(">t%d\nACDE\n" % i for i in range(n)), variants=None, domains=None, proteins=None)
        self.assertEqual(len(tips), n)
        self.assertTrue(any("labels of the leaves" in a["check"] for a in audit))
        self.assertFalse([a for a in audit if a["check"].startswith(("overlap", "outside"))])

    def test_NEG_refused(self):
        for word, k in (("exactly one", dict(nod=NOD + [("q", "", 0, "t9", "", "")])), ("not in the table", dict(nod=NOD + [("q", "zz", 0, "t9", "", "")])), ("do not hang", dict(nod=NOD + [("q", "w", 0, "", "", ""), ("w", "q", 0, "", "", "")])), ("two leaves", dict(nod=NOD + [("q", "r", 0, "t1", "", "")])),
                        ("has no tip", dict(nod=NOD + [("q", "r", 0, "", "", "")])), ("cannot be used", dict(nod=NOD[:-1] + [("x3", "r", -1, "t3", "", "")])), ("is missing", dict(tip=TIP[:-1])), ("one length", dict(aln=ALN.replace("ACDEF-", "ACDEF"))),
                        ("alignment: leaf t3", dict(aln=ALN[:ALN.index(">t3")])), ("full proteins", dict(proteins=None)), ("says there are none", dict(var=VAR + [("t3", 1, "A", -9)])), ("no number", dict(var=VAR + [("t1", 1, "A", "")])), ("window", dict(window=0)), ("no colour", dict(domain_colours=dict(one="nix"))),
                        ("longer than 3", dict(tip=[TIP[0], ("t1", "g", "long", "", "")] + TIP[2:])), ("form told", dict(groups=["g"]))):
            self.refuse(word, lambda: self.go(**k))


if __name__ == "__main__":
    unittest.main()

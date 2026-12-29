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


class LocusBase(Base):
    def go(self, cop=COP, lin=LIN, files=(), **k):
        self.put("c.tsv", cop)
        self.put("l.tsv", lin)
        for n, r in files:
            self.put(n, r)
        s = dict(tracks=[dict(key="A", text="first", contig="C_a_LG1", start0=0, end=10000, colour="#2f7fc1"), dict(key="B", text="second", contig="C_b_LG2", start0=20000, end=30000, colour="#d9482f")], copies="c.tsv", links="l.tsv",
                 classes=dict(g=dict(text="gene"), o=dict(text="open", fill="open")), strips=[dict(column="dom", text="domain", values=[dict(key="yes", text="found", colour="#333388")])], link_styles=[dict(key="s", text="strong"), dict(key="w", text="weak", dashed="yes")])
        return LP.run(self.args(dict(s, **k)))


class Locus(LocusBase):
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


class LocusChecks(LocusBase):
    """faults found by the independent check of 29 Dec 2026"""
    P = ("start0_a", "end_a", "start0_b", "end_b")

    def key(self, **k):
        said, old = [], LP.FC.Page.text
        LP.FC.Page.text = lambda s, x, y, t, *a, **q: (said.append(t), old(s, x, y, t, *a, **q))[1]
        try:
            r = self.go(**k)
        finally:
            LP.FC.Page.text = old
        return said, r

    def test_turned_block(self):
        same, turn = [(1000, 1100, 21000, 21100), (2000, 2100, 22000, 22100)], [(1000, 1100, 22000, 22100), (2000, 2100, 21000, 21100)]
        t = [dict(key="A", text="first", contig="x", start0=0, end=10000, colour="blue"), dict(key="B", text="second", contig="y", start0=20000, end=30000, colour="red", reversed="yes")]
        for rows, k, want in ((same, {}, False), (turn, {}, True), (same, dict(tracks=t), True), (turn, dict(tracks=t), False)):         # as drawn
            said, _ = self.key(files=[("p.tsv", [self.P] + rows)], pairs="p.tsv", **k)
            self.assertEqual((any("turned order" in s for s in said), any("same order" in s for s in said)), (want, not want))

    def test_strand_not_given_is_in_the_key(self):
        said, _ = self.key()
        self.assertTrue(any("both sides: strand not given" in s for s in said))
        said, _ = self.key(cop=[r[:4] + ("+",) + r[5:] if i == 4 else r for i, r in enumerate(COP)])
        self.assertFalse(any("both sides" in s for s in said))

    def test_what_lies_outside_is_told(self):
        iv = [("track", "start0", "end"), ("A", 50000, 50100), ("A", 10, 200)]
        *_, audit = self.go(files=[("p.tsv", [self.P, (50000, 50100, 21000, 21100)]), ("o.tsv", iv)], pairs="p.tsv", marks="o.tsv", outlines="o.tsv")
        self.assertEqual({a["check"]: a["value"] for a in audit if "outside the window" in a["check"]}, {"neighbour pairs outside the window": 1, "marks outside the window": 1, "outlines outside the window": 1})

    def test_link_inside_one_genome_between_two_groups(self):
        *_, L, _ = self.go(lin=[LIN[0], ("a1", "a3", "w")])
        self.assertEqual((L[0]["group"], L[0]["where"]), ("", "within"))
        said, _ = self.key(lin=[LIN[0], ("a1", "a3", "w")])
        self.assertTrue(any(s == "weak" for s in said) and not any("dashed as between" in s for s in said))

    def test_refused_after_the_check(self):
        two = [dict(key="yes", text="found", colour="#333388"), dict(key="no", text="not found", colour="#333388")]
        t = [dict(key="A", text="first", contig="x", start0=0, end=10000, colour="blue"), dict(key="B", text="second", contig="y", start0=20000, end=30000, colour="blue")]
        for word, k in (("before end", dict(files=[("p.tsv", [self.P, (45000, 44000, 21000, 21100)])], pairs="p.tsv")), ("two styles", dict(lin=LIN + [("a1", "b2", "w")])), ("stands twice", dict(files=[("g.tsv", [("group", "label"), ("G1", "x"), ("G1", "y")])], groups="g.tsv")),
                        ("width_mm", dict(width_mm="wide")), ("width of link style", dict(link_styles=[dict(key="s", text="s", width="thick"), dict(key="w", text="w")])), ("look the same", dict(strips=[dict(column="dom", text="domain", values=two)])), ("same colour", dict(tracks=t)), ("no colour", dict(tracks=[dict(t[0], colour="none"), t[1]]))):
            self.refuse(word, lambda k=k: self.go(**k))

    def test_second_check_key_of_a_reversed_track(self):
        t = [dict(key="A", text="first", contig="x", start0=0, end=10000, colour="blue", reversed="yes"), dict(key="B", text="second", contig="y", start0=20000, end=30000, colour="red")]
        self.assertTrue(any("first, reversed, the other way round" in s for s in self.key(tracks=t)[0]))
        self.assertFalse(any("other way round" in s for s in self.key()[0]))

    def test_second_check_pairs_at_one_place_have_no_order(self):
        rows = [self.P, (1000, 1100, 21000, 21100), (2000, 2100, 21000, 21100)]
        for rev in ("", "yes"):
            t = [dict(key="A", text="first", contig="x", start0=0, end=10000, colour="blue"), dict(key="B", text="second", contig="y", start0=20000, end=30000, colour="red", reversed=rev)]
            said, r = self.key(files=[("p.tsv", rows)], pairs="p.tsv", tracks=t)
            self.assertFalse(any("turned order" in s or "same order" in s for s in said))
            self.assertTrue(any("they have no order" in a["check"] and a["value"] == 2 for a in r[-1]))

    def test_second_check_brackets_that_look_alike_are_named_together(self):
        st = [dict(key="s", text="strong"), dict(key="w", text="weak", dashed="yes"), dict(key="o", text="old call", dashed="yes")]
        said, _ = self.key(lin=[LIN[0], ("a3", "b1", "w"), ("a1", "a2", "w"), ("a1", "a3", "o")], link_styles=st)
        self.assertTrue(any(s == "inside one genome: weak or old call" for s in said) and not any("dashed as between" in s for s in said))
        said, _ = self.key(lin=[LIN[0], ("a3", "b1", "w"), ("a1", "a2", "w")], link_styles=st)
        self.assertTrue(any("dashed as between" in s for s in said))

    def test_second_check_equal_signs_and_other_contig(self):
        gene = [("track", "start0", "end", "strand", "class", "contig"), ("A", 100, 300, "+", "p", "C_a_LG1"), ("A", 400, 600, "+", "q", "C_a_LG1")]
        self.refuse("look the same", lambda: self.go(classes=dict(g=dict(text="gene"), o=dict(text="open"))))
        self.refuse("look the same", lambda: self.go(files=[("n.tsv", gene)], genes="n.tsv", gene_classes=dict(p=dict(text="one"), q=dict(text="two"))))
        self.refuse("the track shows", lambda: self.go(files=[("n.tsv", gene[:2] + [gene[2][:5] + ("C_x",)])], genes="n.tsv", gene_classes=dict(p=dict(text="one"), q=dict(text="two", colour="red"))))

    def test_position_text(self):
        self.assertEqual([LP.position(1234567, s) for s in (5000000, 3000, 500)], ["1.23 Mb", "1,234.6 kb", "1,234,567 bp"])


class TreeBase(Base):
    def go(self, nod=NOD, tip=TIP, aln=ALN, pro=PRO, var=VAR, **k):
        for n, r in (("n.tsv", nod), ("t.tsv", tip), ("a.fa", aln), ("p.fa", pro), ("v.tsv", var), ("d.tsv", DOM)):
            self.put(n, r)
        s = dict(nodes="n.tsv", tips="t.tsv", alignment="a.fa", proteins="p.fa", variants="v.tsv", variant_limit=-7, domains="d.tsv", domain_colours=dict(one="#5b8fc7"), window=2, groups=[dict(key="g", text="G", colour="#2f7fc1"), dict(key="h", text="H", colour="#d9482f", italic="yes")])
        return TP.run(self.args({a: b for a, b in dict(s, **k).items() if b is not None}))


class Tree(TreeBase):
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


class TreeChecks(TreeBase):
    """faults found by the independent check of 29 Dec 2026"""
    def small(self, seqs, dom=None, var=None, pro=None, **k):
        n = len(seqs)
        nod = [NH, ("r", "", "", "", "", "")] + [("x%d" % i, "r", .1, "t%d" % i, "", "") for i in range(n)]
        fa = lambda q: "".join(">t%d\n%s\n" % (i, s) for i, s in enumerate(q))
        if dom:
            self.put("dd.tsv", [("tip", "start", "end", "name")] + dom)
        return self.go(nod=nod, tip=[TIP[0]] + [("t%d" % i, "g", "", "", "") for i in range(n)], aln=fa(seqs), pro=fa(pro or [s.replace("-", "") for s in seqs]), var=[VAR[0]] + (var or []), domains="dd.tsv" if dom else None, **k)

    def test_a_domain_that_occurs_twice_has_two_boxes(self):
        _, d, _, audit = self.small(["ACDEFGHIKL"] * 4, dom=[("t%d" % i, a, b, "one") for i in range(4) for a, b in ((1, 3), (8, 10))] + [("t0", 5, 6, "other")])
        self.assertEqual([(a[2:]) for a in d["arch"]], [(0.0, 3.0, 4), (7.0, 10.0, 4)])
        self.assertTrue(any("not in domain_colours" in a["check"] and a["item"] == "other" for a in audit))

    def test_second_check_overlapping_occurrences(self):
        seq, w = ["ACDEFGHIKL"] * 4, lambda d: [a[2:] for a in d["arch"]]
        _, d, *_ = self.small(seq, dom=[("t0", 1, 6, "one"), ("t0", 4, 9, "one"), ("t1", 1, 6, "one"), ("t1", 4, 9, "one"), ("t2", 4, 9, "one"), ("t3", 4, 9, "one")])
        self.assertEqual(w(d), [(0.0, 6.0, 2), (3.0, 9.0, 4)])
        _, d, _, audit = self.small(seq, dom=[("t0", 1, 4, "one"), ("t0", 6, 9, "one")] + [("t%d" % i, 1, 9, "one") for i in (1, 2, 3)])             # one domain found in two pieces
        self.assertEqual([a[4] for a in d["arch"]], [4])
        self.assertTrue(any("a piece inside a box" in a["check"] and a["value"] == 1 for a in audit))
        self.refuse("stands twice", lambda: self.small(seq, dom=[("t0", 1, 6, "one"), ("t0", 1, 6, "one")]))
        self.refuse("domains: 1.5", lambda: self.small(seq, dom=[("t0", 1.5, 6, "one")]))

    def test_second_check_lost_domains_are_told(self):
        _, d, _, audit = self.small(["ACDEFGHIKL", "ACDEFGHIKL", "ACDEFGH---"], pro=["ACDEFGHIKL", "WWWW", "ACDEFGHIKL"], dom=[("t0", 1, 5, "one"), ("t0", 20, 25, "one"), ("t1", 1, 3, "one"), ("t2", 8, 10, "one"), ("zz", 1, 5, "one")])
        self.assertEqual({a["check"][8:]: a["value"] for a in audit if a["check"].startswith("domain: ")},
                         {"beyond the protein": 1, "alignment and protein differ": 1, "no residue of it is in the alignment": 1, "the protein is not in the tree": 1})

    def test_second_check_doubt_of_a_residue_without_a_column(self):
        _, d, _, audit = self.small(["AGA", "A--"], pro=["AGA", "AGA"], var=[("t1", 1, "A", -9), ("t1", 3, "A", -9), ("t1", 2, "G", -9)])
        self.assertEqual([(v["position"], v["state"], v["other_column_possible"]) for v in d["vs"]], [(1, "placed", "yes"), (3, "column not in the alignment", "yes"), (2, "column not in the alignment", "no")])

    def test_ties_and_unknown_residues(self):
        _, d, tips, audit = self.small(["ACDEF", "ACDKL"])
        self.assertEqual((d["ties"], [a["value"] for a in audit if a["check"].startswith("columns with a tie")]), (2, [2]))
        _, d, tips, _ = self.small(["?C", "?C", "AC"])
        self.assertEqual((d["ties"], [t["share_different_from_consensus"] for t in tips]), (0, ["0", "0", "0"]))                 # ? is unknown, never the consensus

    def test_place_with_a_second_choice_and_stop_sign(self):
        _, d, _, audit = self.small(["MKLAAV*", "MKL-AV*"], pro=["MKLAAV*", "MKLAAV*"], var=[("t1", 5, "A", -9), ("t1", 1, "M", -9), ("t0", 5, "A", -9)])
        self.assertEqual([(v["tip"], v["position"], v["state"], v["other_column_possible"]) for v in d["vs"]], [("t1", 5, "placed", "yes"), ("t1", 1, "placed", "no"), ("t0", 5, "placed", "no")])
        self.assertEqual([a["value"] for a in audit if "another column" in a["check"]], [1])

    def test_refused_after_the_check(self):
        g = [dict(key="g", text="G", colour="#2f7fc1"), dict(key="h", text="H", colour="#2f7fc1")]
        for word, k in (("no number", dict(nod=NOD[:-1] + [("x3", "r", "", "t3", "", "")])), ("stands twice", dict(tip=TIP + [TIP[1]])), ("same colour", dict(groups=g))):
            self.refuse(word, lambda k=k: self.go(**k))
        names = ["n%02d" % i for i in range(16)]
        self.refuse("too many", lambda: self.small(["ACDEFGHIKL"] * 2, dom=[("t0", 1, 5, n) for n in names], domain_colours={n: "#5b8fc7" for n in names}))

    def test_long_words_stay_on_the_page(self):
        *_, audit = self.go(groups=[dict(key="g", text="a long group name " * 12, colour="#2f7fc1"), dict(key="h", text="H", colour="#d9482f")])
        self.assertTrue(any(a["check"] == "text shortened" and a["item"] == "key" for a in audit))


if __name__ == "__main__":
    unittest.main()

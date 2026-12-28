"""Planted tests of the family cards: familycard, cardlibrary, cardpatterns, cardrecords. Positive and negative cases, answers by hand."""
import contextlib
import io
import json
import os
import random
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from hogweave_modules import cardpatterns as CP
from hogweave_modules import cardrecords as CR
from hogweave_modules import familycard as FC

COLS = ["copy_id", "family", "haplotype", "contig", "start0", "end", "strand", "group", "cluster", "description", "reading", "dosage_median", "n_low", "n_samples"]


def rows(hap, groups, strands=None, fam="F1", low=None, contig="chr1", cluster=True):
    out = []
    for i, g in enumerate(groups):
        n = low[i] if low else None
        out.append(dict(copy_id="%s:%s_g%d" % (hap, fam, i), family=fam, haplotype=hap, contig=contig, start0=1000 + 10000 * i, end=4000 + 10000 * i, strand=strands[i] if strands else "+", group=g, cluster="%s|%s" % (fam, hap) if cluster else "", description="x-like",
                        reading="readable" if n is not None else "not_assessed", dosage_median=1 if n is not None else "", n_low=n if n is not None else "", n_samples=20 if n is not None else ""))
    return out


def tsv(path, rs, cols):
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rs:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    return path


def dataset(**kw):
    d = dict(dataset="planted", assemblies=[dict(key=h, organism="Species " + h, accession="GCA_00000000%d.1" % i) for i, h in enumerate("AB")], copy_ids=dict(source="planted", revision="1"), family_ids=dict(source="planted", revision="1"), group_ids=dict(source="planted", revision="1"), cluster_rule="planted", group_rule="planted",
             membership_evidence=dict(family=["sequence_similarity"], group=["lineage_group"]), link_grades=dict(A=dict(state="supported", meaning="yes"), D=dict(state="contradicted", meaning="no")))
    d.update(kw)
    return d


class Base(unittest.TestCase):
    def setUp(self):
        self._t = tempfile.TemporaryDirectory()
        self.d = self._t.name
        self.addCleanup(self._t.cleanup)

    def p(self, n):
        return os.path.join(self.d, n)

    def copies(self, rs, name="copies.tsv"):
        return FC.read_copies(tsv(self.p(name), rs, COLS))


class Reading(Base):
    def test_refusals(self):
        good = rows("A", ["g1", "g2"])
        for k, v in (("strand", "?"), ("start0", 9999999), ("reading", "absent"), ("reading", "readable")):
            bad = [dict(r) for r in good]
            bad[0][k] = v
            with self.assertRaises(FC.CardError, msg="%s=%s" % (k, v)):
                self.copies(bad)
        with self.assertRaises(FC.CardError):
            self.copies(good + good[:1])

    def test_links_only_between_haplotypes_and_inside_families(self):
        c = self.copies(rows("A", ["g1", "g2"]) + rows("B", ["g1"]) + rows("B", ["g1"], fam="F2"))
        L = [("A:F1_g0", "B:F1_g0"), ("A:F1_g0", "A:F1_g1"), ("A:F1_g0", "B:F2_g0"), ("A:F1_g0", "B:nobody")]
        used, left = FC.read_links(tsv(self.p("l.tsv"), [dict(copy_a=a, copy_b=b, support="supported") for a, b in L], ["copy_a", "copy_b", "support"]), c)
        self.assertEqual((len(used), sum(left.values())), (1, 3))


class Heading(Base):
    def test_title_is_drawn_and_the_family_id_stays(self):
        try:
            import matplotlib  # noqa: F401
        except ImportError:
            self.skipTest("matplotlib is not installed")
        c = self.copies(rows("A", ["g1", "g2"]) + rows("B", ["g1"]))
        for title, want in (("Trypsin", {"Trypsin", "F1"}), ("", {"F1"})):
            cards = FC.build_cards(c, [], ["A", "B"], None, [dict(family="F1", title=title, explanation="x", mark="mobile element")])
            pg, _ = FC.draw_page(cards, ["A", "B"], dict(A="#2f7fc1", B="#d9482f"), {}, {})[0]
            seen = {t.get_text() for t in pg.texts}
            self.assertTrue(want <= seen, seen)
            self.assertEqual("Trypsin" in seen, bool(title))
            self.assertIn("mobile element", seen)
            FC.plt_close(pg)


class DenseLabels(Base):
    def test_low_numbers_are_never_upright_and_all_are_printed(self):
        try:
            import matplotlib  # noqa: F401
        except ImportError:
            self.skipTest("matplotlib is not installed")
        n = 40
        c = self.copies(rows("A", ["g%d" % i for i in range(n)], low=[10 + i % 9 for i in range(n)]))
        pg, d = FC.draw_page(FC.build_cards(c, [], ["A"]), ["A"], dict(A="#2f7fc1"), {}, {}, 85.0)[0]
        self.assertEqual({t.get_rotation() for t in pg.texts}, {0.0})
        self.assertEqual([x for x in d.audit if x["check"] == "label not printed"], [])
        self.assertEqual(sum(t.get_text().isdigit() for t in pg.texts), n + 1)                 # and the number of copies in the heading
        self.assertEqual(pg.check(), [])
        FC.plt_close(pg)


class Patterns(Base):
    def one(self, rs, pattern):
        import numpy as np
        return next(r for r in CP.per_cluster(self.copies(rs), 3, np.random.default_rng(1), 4000) if r["pattern"] == pattern)

    def test_planted_blocks_and_alternation(self):
        r = self.one(rows("A", ["a"] * 6 + ["b"] * 6), "group_neighbours")
        self.assertEqual((r["observed"], r["direction"], r["state"]), (10, "more", "TESTED"))
        self.assertLess(r["P"], 0.02)
        r = self.one(rows("A", ["a", "b"] * 6), "group_neighbours")
        self.assertEqual((r["observed"], r["direction"]), (0, "fewer"))
        self.assertLess(r["P"], 0.02)

    def test_strand_runs(self):
        r = self.one(rows("A", [""] * 12, "+" * 6 + "-" * 6), "strand_neighbours")
        self.assertLess(r["P"], 0.02)
        self.assertEqual(self.one(rows("A", [""] * 12, "+" * 12), "strand_neighbours")["state"], "ONE_LABEL")

    def test_small_cluster_is_not_assessable_never_negative(self):
        r = self.one(rows("A", ["a", "a", "b", "b"]), "group_neighbours")
        self.assertEqual((r["state"], r["P"]), ("NOT_ASSESSABLE", None))
        self.assertTrue(r["reason"])

    def test_unread_copies_are_left_out_of_the_low_test(self):
        low = [9] * 4 + [0] * 8 + [None] * 4
        r = self.one(rows("A", [""] * 16, low=low), "low_neighbours")
        self.assertEqual((r["copies_used"], r["observed"]), (12, 3))
        self.assertLess(r["P"], 0.05)
        self.assertEqual(self.one(rows("A", [""] * 8), "low_neighbours")["reason"], "no readable copy")

    def test_shuffled_labels_stay_quiet(self):
        import numpy as np
        R, rs = random.Random(3), []
        for k in range(120):
            g = ["a"] * 6 + ["b"] * 6
            R.shuffle(g)
            rs += rows("A", g, fam="F%d" % k)
        C = [r for r in CP.per_cluster(self.copies(rs), 3, np.random.default_rng(1), 2000) if r["pattern"] == "group_neighbours"]
        self.assertEqual(len(C), 120)
        self.assertLessEqual(sum(r["P"] <= 0.05 for r in C), 12)                     # expected at most 6
        self.assertEqual(sum(r["q"] <= 0.05 for r in C), 0)

    def pair(self, order):
        import numpy as np
        n = len(order)
        c = self.copies(rows("A", [""] * n) + rows("B", [""] * n))
        L = [dict(copy_a="A:F1_g%d" % i, copy_b="B:F1_g%d" % j, support="supported") for i, j in enumerate(order)]
        return CP.per_pair(c, L, np.random.default_rng(1), 4000)[0]

    def test_order(self):
        self.assertEqual((self.pair(range(6))["tau"], round(self.pair(range(6))["P"], 6)), (1.0, round(2 / 720, 6)))
        self.assertEqual(self.pair(range(9, -1, -1))["tau"], -1.0)
        self.assertLess(self.pair(range(9, -1, -1))["P"], 0.01)
        self.assertGreater(self.pair([3, 0, 5, 1, 4, 2, 7, 6][:6])["P"], 0.05)
        self.assertEqual(self.pair(range(4))["state"], "NOT_ASSESSABLE")

    def test_across_finds_a_planted_property_and_only_that_one(self):
        import numpy as np
        R, rs, L = random.Random(5), [], []
        for k in range(60):
            f = "F%d" % k
            low = [5, 5, 0, 0, 0, 0]
            link = {2, 3, 4, 5}                                                      # low copies have no link
            o = list(range(6))
            R.shuffle(o)
            a = rows("A", [""] * 6, fam=f, low=[low[i] for i in o])
            b = rows("B", [""] * 6, fam=f)
            rs += a + b
            L += [dict(copy_a="A:%s_g%d" % (f, j), copy_b="B:%s_g%d" % (f, j), support="supported") for j, i in enumerate(o) if i in link]
        G = {r["question"]: r for r in CP.across(self.copies(rs), L, 3, np.random.default_rng(1), 5000)}
        hit = [q for q, r in G.items() if r["q"] is not None and r["q"] <= 0.05]
        self.assertEqual(len(hit), 1)
        self.assertIn("has no link", hit[0])
        self.assertEqual((G[hit[0]]["low_with"], G[hit[0]]["low_without"]), (120, 0))

    def test_bh(self):
        self.assertEqual([None if q is None else round(q, 4) for q in CP.bh([0.01, None, 0.04, 0.03])], [0.03, None, 0.04, 0.04])


class Records(Base):
    def make(self, **kw):
        c = self.copies(rows("A", ["g1", "", "g2"], low=[0, None, 4]) + rows("B", ["g1", "g2"]) + rows("A", ["g9"], fam="F2", cluster=False) + rows("A", ["g8"] * 3, fam="F3"))
        L = [dict(copy_a="A:F1_g0", copy_b="B:F1_g0", support="supported", grade="A", share="0.9"), dict(copy_a="A:F1_g2", copy_b="B:F1_g1", support="contradicted", grade="D", share="")]
        with open(self.p("d.json"), "w", encoding="utf-8") as fh:
            json.dump(dataset(**kw), fh)
        n = CR.run(c, L, {"A:F1_g0": [(300, "PF1", 10, 50, "x")]}, self.p("d.json"), self.p("out"))
        with open(self.p("out/CARDS.jsonl"), encoding="utf-8") as fh:
            cards = {json.loads(l)["family_id"]: json.loads(l) for l in fh}
        with open(self.p("out/HEADER.json"), encoding="utf-8") as fh:
            return n, cards, json.load(fh)

    def test_states(self):
        n, k, h = self.make()
        f = k["F1"]
        self.assertEqual(f["copies_without_link"], [dict(copy_id="A:F1_g1", state="no_detected_match", searched_cluster_ids=["F1|B"])])
        self.assertEqual([x["state"] for x in f["links"]], ["supported", "contradicted"])
        self.assertEqual([x["support"] for x in f["links"]], [{"share": 0.9}, {}])
        self.assertEqual({x["state"] for x in k["F2"]["copies_without_link"] + k["F3"]["copies_without_link"]}, {"not_assessed"})
        self.assertEqual((n["families"], n["copies"], n["links"]), (3, 9, 2))
        self.assertEqual(h["cards_md5"], CR.md5(self.p("out/CARDS.jsonl")))

    def test_missing_dosage_is_null_never_zero(self):
        _, k, _ = self.make()
        d = {x["copy_id"]: x for x in k["F1"]["copies"]}
        self.assertEqual(d["A:F1_g1"]["dosage"], dict(reading="not_assessed", median=None, n_samples_read=None, n_low=None))
        self.assertEqual(d["A:F1_g2"]["dosage"]["n_low"], 4)
        self.assertEqual(d["A:F1_g0"]["dosage"]["n_low"], 0)
        self.assertIsNone(d["A:F1_g1"]["domains"])
        self.assertIn("not evidence", d["A:F1_g1"]["domains_reason"])

    def test_dataset_refusals(self):
        a = dataset()["assemblies"]
        for kw in (dict(assemblies=a[:1]), dict(assemblies=[dict(a[0], accession="GCA_1"), a[1]]), dict(assemblies=[dict(a[0], organism=""), a[1]]), dict(copy_ids=dict(source="x")), dict(family_ids={}), dict(group_ids=dict(source="x")), dict(membership_evidence=dict(family=["name"], group=["tree"])),
                   dict(link_grades=dict(A=dict(state="supported", meaning="yes"))), dict(link_grades=dict(A=dict(state="good", meaning="yes"))), dict(note="C:/private/folder")):
            with self.assertRaises(FC.CardError, msg=str(kw)):
                self.make(**kw)


class IndependentCheck(Base):
    """faults found by the independent check of 28 Dec 2026, one test each"""

    def links(self, L):
        return [dict(copy_a=a, copy_b=b, support=s, grade="") for a, b, s in L]

    def test_contradicted_links_match_nothing(self):
        cs = self.copies(rows("A", ["a", "b"]) + rows("B", ["a", "b"]))
        for s, m in (("contradicted", False), ("unsupported", True), ("supported", True)):
            p = FC.panels(list(cs.values()), self.links([("A:F1_g0", "B:F1_g0", s)]), ["A", "B"])
            self.assertEqual((len(p), p[0]["matched"], len(p[0]["links"])), (1, m, 1), s)

    def test_contradicted_links_do_not_choose_the_partner(self):
        b2 = [dict(r, copy_id=r["copy_id"] + "x", cluster="F1|B2", contig="chr2") for r in rows("B", ["a", "b"])]
        cs = self.copies(rows("A", ["a", "b", "c"]) + rows("B", ["a", "b"]) + b2)
        L = self.links([("A:F1_g0", "B:F1_g0", "contradicted"), ("A:F1_g1", "B:F1_g1", "contradicted"), ("A:F1_g2", "B:F1_g0x", "unsupported")])
        self.assertEqual(FC.panels(list(cs.values()), L, ["A", "B"])[0]["clusters"], {"A": "F1|A", "B": "F1|B2"})

    def test_every_link_is_in_the_table_drawn_or_not(self):
        b2 = [dict(r, copy_id=r["copy_id"] + "x", cluster="F1|B2", contig="chr2") for r in rows("B", ["a", "b"])]
        far = [dict(r, copy_id=r["copy_id"] + "y", contig="chr3") for r in rows("B", ["a", "b"], cluster=False)]
        cs = self.copies(rows("A", ["a", "b", "c"]) + rows("B", ["a", "b"]) + b2 + far)
        L = self.links([("A:F1_g0", "B:F1_g0", "supported"), ("A:F1_g1", "B:F1_g1", "contradicted"), ("A:F1_g2", "B:F1_g0x", "unsupported"), ("A:F1_g2", "B:F1_g1y", "supported")])
        res = FC.finish(FC.draw_page(FC.build_cards(cs, L, ["A", "B"]), ["A", "B"], dict(A="#2f7fc1", B="#d9482f"), {}, {}), self.p("k"), 60, ("png",))
        self.assertEqual(sorted((r["copy_b"], r["line"]) for r in res["links"]), [("B:F1_g0", "solid"), ("B:F1_g0x", "not drawn"), ("B:F1_g1", "dotted"), ("B:F1_g1y", "not drawn")])
        self.assertEqual([(r["value"], r["item"]) for r in res["audit"] if r["check"] == "links not drawn"], [(2, "1 supported, 1 unsupported")])
        self.assertEqual({r["copy_id"]: r["links_drawn"] for r in res["copies"]}["A:F1_g2"], "")

    def test_one_sided_test_uses_only_its_own_tail(self):
        import numpy as np
        r = [x for x in CP.per_cluster(self.copies(rows("A", [""] * 6, low=[5, 0, 5, 0, 5, 5])), 3, np.random.default_rng(1), 4000) if x["pattern"] == "low_neighbours"][0]
        self.assertEqual(r["state"], "NOT_ASSESSABLE")                               # 4 of 6 low: all four together has P 0.2, only the other tail is rare
        r = [x for x in CP.per_cluster(self.copies(rows("A", [""] * 12, low=[5, 0] * 6)), 3, np.random.default_rng(1), 4000) if x["pattern"] == "low_neighbours"][0]
        self.assertEqual(r["state"], "TESTED")
        self.assertGreater(r["P"], 0.95)

    def test_runs_of_low_copies_are_not_independent_observations(self):
        import numpy as np
        rng, hit, n = np.random.default_rng(2), 0, 60
        for k in range(n):
            rs = []
            for f in range(12):                                                       # low copies and copies without a group both stand in one run, at unrelated places
                low, g = np.zeros(12, int), np.array(["g%d_%d" % (f, i // 2) for i in range(12)], object)
                low[(np.arange(5) + rng.integers(12)) % 12] = 9
                g[(np.arange(5) + rng.integers(12)) % 12] = ""
                rs += rows("A", list(g), fam="F%d" % f, low=list(low))
            cs = {r["copy_id"]: dict(r) for r in rs}
            hit += [r for r in CP.across(cs, [], 3, rng, 2000) if "no ancestral group" in r["question"]][0]["P"] <= 0.05
        self.assertLessEqual(hit, 8)                                                  # expected 3; permuted as single copies about 20

    def test_contradicted_links_are_no_partner_in_the_patterns(self):
        cs = self.copies(rows("A", [""] * 6) + rows("B", [""] * 6))
        L = [dict(copy_a="A:F1_g%d" % i, copy_b="B:F1_g%d" % i, support="contradicted") for i in range(6)]
        self.assertEqual(CP.run(cs, L, self.p("o"), [], draws=200)["P"], [])

    def test_strict_tables(self):
        c = self.copies([dict(r, copy_id="#1" if i == 0 else r["copy_id"]) for i, r in enumerate(rows("A", ["a", "b"]))])
        self.assertIn("#1", c)
        for k, v in (("start0", "3000.9"), ("end", "x"), ("n_low", 2.7), ("n_samples", 20.5)):
            with self.assertRaises(FC.CardError, msg=k):
                self.copies([dict(rows("A", ["a"], low=[1])[0], **{k: v})])
        with self.assertRaises(FC.CardError):
            FC.read_domains(tsv(self.p("d.tsv"), [dict(copy_id="#1", protein_length="long", accession="P", start=1, end=2)], ["copy_id", "protein_length", "accession", "start", "end"]), c)

    def test_text_that_looks_like_a_number(self):
        self.assertEqual([CR.number(x) for x in ("7", "-3", "0.5", ".5", "1e-3", "1.0", "007", "inf", "1e999", "NA", "", None, "e5", "x")], [7, -3, 0.5, 0.5, 0.001, 1.0, "007", "inf", "1e999", None, None, None, "e5", "x"])

    def test_grade_and_support_must_agree(self):
        l = dict(copy_a="a", copy_b="b", support="unsupported", grade="D")
        with self.assertRaises(FC.CardError):
            CR.link_state(l, dict(D=dict(state="contradicted", meaning="no")))
        self.assertEqual(CR.link_state(dict(l, support="contradicted", grade=""), {}), "contradicted")


class Commands(Base):
    def test_library_patterns_records_end_to_end(self):
        from hogweave_modules import plot
        import argparse
        import importlib.util
        if importlib.util.find_spec("matplotlib") is None:
            self.skipTest("matplotlib is not installed")
        ap = argparse.ArgumentParser()
        plot.add_subparser(ap.add_subparsers())
        c = tsv(self.p("c.tsv"), rows("A", ["a"] * 6 + ["b"] * 6, low=[0] * 12) + rows("B", ["a", "b"]) + rows("A", ["z"] * 2, fam="F2"), COLS)
        l = tsv(self.p("l.tsv"), [dict(copy_a="A:F1_g0", copy_b="B:F1_g0", support="supported", grade="A")], ["copy_a", "copy_b", "support", "grade"])
        with open(self.p("d.json"), "w", encoding="utf-8") as fh:
            json.dump(dataset(), fh)
        lib = ["plot", "cardlibrary", "--copies", c, "--links", l, "--out", self.p("lib"), "--dpi", "60", "--formats", "png", "--min-free-mb", "0"]
        with contextlib.redirect_stdout(io.StringIO()):
            for argv in (lib + ["--part", "1/2"], lib + ["--part", "2/2"], lib + ["--index-only"], ["plot", "cardpatterns", "--copies", c, "--links", l, "--out", self.p("pat"), "--draws", "500"],
                         ["plot", "cardrecords", "--copies", c, "--links", l, "--dataset", self.p("d.json"), "--patterns", self.p("pat"), "--cards-dir", self.p("lib/cards"), "--out", self.p("lib")]):
                a = ap.parse_args(argv)
                self.assertEqual(a.func(a), 0)
        _, r = FC._rows(self.p("lib/CARDS_COPIES.tsv"))
        self.assertEqual(len({x["copy_id"] for x in r}), 16)
        self.assertEqual(len(r), 16)
        with open(self.p("lib/CARDS.jsonl"), encoding="utf-8") as fh:
            k = [json.loads(x) for x in fh]
        self.assertEqual([x["picture"] for x in k], ["cards/F1.png", "cards/F2.png"])
        t = [x for x in k[0]["patterns"] if x["state"] == "tested"]
        self.assertEqual([(x["pattern"], x["draws"], x["n"]) for x in t], [("group_neighbours", 500, 12)])
        self.assertTrue(all("P" not in x and x["reason"] for x in k[1]["patterns"] if x["state"] == "not_assessable"))


if __name__ == "__main__":
    unittest.main()

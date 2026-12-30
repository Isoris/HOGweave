"""Too few random draws: every command warns in its log and in the header of its table, is silent with enough draws, and no number changes.

    python -B -X utf8 -m unittest tests.test_drawcheck_commands          (from the repository root)
"""
import collections
import itertools
import os
import sys
import tempfile
import unittest
from unittest import mock

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)
from hogweave_modules import cardpatterns as CP, portcommon as PC, signtest as ST  # noqa: E402
import test_ports as TP  # noqa: E402
import test_ports_wl12 as TW  # noqa: E402
from test_cards import COLS, FC, rows as card_rows, tsv  # noqa: E402

W = "WARNING: "


def parts(path):
    with open(path, encoding="utf-8") as fh:
        t = fh.read().splitlines()
    return "\n".join(x for x in t if x.startswith("#")), [x for x in t if not x.startswith("#")]


class Notes(unittest.TestCase):
    def notes(self, *a, **k):
        got = []
        t = PC.draw_notes(*a, out=got.append, **k)
        self.assertEqual(t, got)
        return t

    def test_draws_arrangements_and_limits(self):
        self.assertEqual(self.notes("x", 99, 5), [])
        self.assertEqual(len(self.notes("x", 99, 5, strict=True)), 1)                       # P = 0.01 = 0.05 / 5 does not pass where the tool asks q < 0.05
        self.assertEqual(self.notes("x", 100, 5, strict=True), [])
        self.assertEqual(self.notes("x", 9, 0), [])                                          # no test
        self.assertEqual(self.notes("x", 9, 5, alpha=1), [])
        t = self.notes("x", 9999, 10, arrangements=[20, 10 ** 400, 0, 5000])
        self.assertTrue(len(t) == 1 and "1 of 10 tests with few possible arrangements" in t[0] and "More draws do not help" in t[0], t)
        self.assertEqual(len(self.notes("x", 9, 10, arrangements=[20])), 2)                  # two reasons, two warnings

    def test_label_orders_equal_a_plain_count(self):
        for lab in ("aabbc", "aaab", "abcd"):
            self.assertEqual(CP.label_orders(lab), len(set(itertools.permutations(lab))))
        self.assertEqual(CP.label_orders(["low", "x1", "low", "x3", "x4"], {"x1", "x3", "x4"}), 10)

    def test_signs_of_the_flip(self):
        """2^(n - 1): the smallest exact P of n loci with one sign"""
        for n in (2, 5, 8):
            p, k, how = ST.flip_p({i: 1 for i in range(n)}, {i: i for i in range(n)}, None, 20, 0)
            self.assertEqual((p, k, how), (1 / 2 ** (n - 1), n, "exact"))


class Commands(unittest.TestCase):
    def setUp(self):
        t = tempfile.TemporaryDirectory()
        self.addCleanup(t.cleanup)
        self.d = t.name

    def p(self, n):
        return os.path.join(self.d, n)

    def both(self, argv, table, texts, n=None):
        """argv: function of the output folder; the warnings stand in the log and in the table; without them every number is the same"""
        rc, log = TP.run(argv(self.p("few")))
        self.assertEqual(rc, 0, log)
        head, body = parts(os.path.join(self.p("few"), table))
        for t in texts:
            self.assertIn(t, log)
            self.assertIn(t, head)
        self.assertEqual((log.count(W), head.count(W)), (n or len(texts),) * 2, log)
        with mock.patch.object(PC, "draw_notes", lambda *a, **k: []):
            rc, log = TP.run(argv(self.p("quiet")))
        self.assertEqual((rc, log.count(W)), (0, 0))
        self.assertEqual(parts(os.path.join(self.p("quiet"), table)), ("\n".join(x for x in head.splitlines() if W not in x), body))
        return TP.table(os.path.join(self.p("few"), table))[0]

    def silent(self, argv, table):
        rc, log = TP.run(argv(self.p("enough")))
        self.assertEqual((rc, W in log), (0, False), log)
        self.assertNotIn(W, parts(os.path.join(self.p("enough"), table))[0])

    def test_sign_test(self):
        rows = [(g, h, "%s%d" % (h, i % 13), 10 ** 7 * i + 1000 * k) for i in range(30) for g in ["G%d" % i] for h, m in (("A", 2 if i % 3 else 1), ("B", 1 if i % 3 else 2)) for k in range(m)]
        c = TP.write(self.p("c.tsv"), "# coordinates: 0-based half-open\ncopy_id\tgroup\thaplotype\tcontig\tstart0\tend\n" +
                     "".join("%s_%s_%d\t%s\t%s\t%s\t%d\t%d\n" % (g, h, s, g, h, c, s, s + 100) for g, h, c, s in rows))
        argv = lambda draws: lambda out: ["family", "sign-test", "--copies", c, "--haplotypes", "A,B", "--group-col", "group", "--draws", str(draws), "--out", out] + TP.NOGUARD
        r = self.both(argv(18), "sign_tests.tsv", ["sign-test, flip P: WARNING: too few random draws (18)"])[0]
        self.assertEqual((r["flip_nonzero_loci"], r["P_flip_loci"], r["P_flip_blocks"]), EXPECTED["sign"])
        self.silent(argv(19), "sign_tests.tsv")

    def test_dup_ages(self):
        T = TP.DupAges("test_planted_brackets")
        i = T.inputs(self.d)
        argv = lambda n, neg: lambda out: T.argv(i, self.d, out, "--permutations", str(n), "--neg-permutations", str(neg), "--roots", "outgroup:Dsp", "--root-sets", "loss_aware")
        rows = self.both(argv(19, 19), "dup_tests.tsv", ["dup-ages tests: WARNING: too few random draws (19)", "dup-ages NEG label-shuffled data sets: WARNING: too few random draws (19)"],
                         EXPECTED["dup_n"])                                                  # and the few nodes of the planted trees
        self.assertEqual([r["P_perm"] for r in rows], EXPECTED["dup"])

    def test_topo_weights(self):
        t = TP.write(self.p("t.tsv"), TW.TW_TREES)
        g = TP.write(self.p("tips.tsv"), TW.TW_TIPS)
        q = TP.write(self.p("pos.tsv"), "# coordinates: 0-based half-open\ntree_id\tcontig\tstart0\tend\nt1\tc1\t0\t10\nt4\tc1\t20\t30\nt2\tc1\t500\t510\nt3\tc2\t0\t10\n")
        b = TP.write(self.p("r.bed"), "c1\t0\t100\n")
        argv = lambda out: ["comparative", "topo-weights", "--trees", t, "--tip-groups", g, "--groups", "A,B,C,D", "--min-support", "none", "--reference", "A,B", "--positions", q,
                            "--regions", b, "--permutations", "99", "--bootstrap", "10", "--out", out] + TP.NOGUARD
        r = self.both(argv, "topo_weights_inside_outside.tsv", ["1 of 1 tests with few possible arrangements: WARNING: the groups allow only 4 different arrangements"])
        self.assertEqual(r[0]["P_if_trees_were_independent"], EXPECTED["topo"])

    def test_correspondence(self):
        c, a, o = TP.write(self.p("cl.tsv"), TW.CCL), self.p("an.tsv"), TP.write(self.p("og.tsv"), TW.OGT)
        S = TW.Correspondence("test_classes")
        S.setUp()
        self.addCleanup(S.tearDown)
        argv = lambda n: lambda out: ["family", "correspondence", "--clusters", c, "--haplotypes", "Ga,Mb", "--anchors-b", S.anch, "--anchors-b-symmetric", "--anchors-c1", S.anch,
                                      "--orthogroups", o, "--shuffles", str(n), "--tol", "1000000,2000000", "--out", out] + TP.NOGUARD
        self.both(argv(5), "correspondence_controls.tsv", ["correspondence C017, permutation P: WARNING: too few random draws (5)"])      # once for two settings
        self.silent(argv(20), "correspondence_controls.tsv")

    def test_cardpatterns(self):
        rs = []
        for i in range(4):                                                                   # four clusters: groups in blocks, low copies side by side
            for r in card_rows("A", ["g1"] * 6 + ["g2"] * 6, low=[5] * 4 + [0] * 8, fam="F%d" % i):
                rs.append(r)
        cs, name = FC.read_copies(tsv(self.p("c.tsv"), rs, COLS)), "PATTERNS_CLUSTERS.tsv"
        got = []
        real = PC.draw_notes
        with mock.patch.object(CP, "draw_notes", lambda *a, **k: real(*a, out=got.append, **k)):
            r = CP.run(cs, [], self.p("o"), [], draws=99)
            head, body = parts(os.path.join(self.p("o"), name))
            self.assertEqual(got, [x for x in got if x in head])
            self.assertTrue(any("cardpatterns, group_neighbours: WARNING: too few random draws (99)" in x for x in got), got)
            few = len(got)
            CP.run(cs, [], self.p("e"), [], draws=1000)
            self.assertEqual((len(got), W in parts(os.path.join(self.p("e"), name))[0]), (few, False), got[few:])
        with mock.patch.object(CP, "draw_notes", lambda *a, **k: []):
            CP.run(cs, [], self.p("q"), [], draws=99)
        self.assertEqual(parts(os.path.join(self.p("q"), name))[1], body)
        self.assertEqual(collections.Counter(x["pattern"] for x in r["C"] if x["state"] == "TESTED")["group_neighbours"], 4)
        self.assertEqual([round(x["P"], 4) for x in r["C"] if x["state"] == "TESTED"], EXPECTED["cards"])


EXPECTED = dict(sign=("30", "0.157895", "0.015625"), dup_n=4, dup=["", "1", "", "", "1"] * 2, topo="0.28", cards=[0.02, 0.04, 0.04, 0.02, 0.02, 0.02, 0.03])                                # numbers of the code before the warning

if __name__ == "__main__":
    unittest.main()

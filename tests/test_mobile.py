"""Planted tests of `family mobile-state`: every state, the element rule, and what must NOT count as evidence."""
import argparse
import contextlib
import importlib.util
import io
import os
import random
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from hogweave_modules import cli as CLI
from hogweave_modules import familycard as FC
from hogweave_modules import mobile as M

EN, RT, IN = "PF03372", "PF00078", "PF00665"


class Element(unittest.TestCase):
    def e(self, *h, length=900, gap=1500):
        return M.element(sorted([(M.PART[a], a, s, t) for a, s, t in h], key=lambda x: x[2]), length, gap)

    def test_line_with_the_gene_as_its_endonuclease(self):
        self.assertEqual(self.e((EN, 30, 700), (RT, 1190, 1900)), ("LINE", 30, 1900))

    def test_gene_between_the_enzymes(self):
        self.assertEqual(self.e((EN, -800, -100), (RT, 1000, 1700)), ("LINE", -800, 1700))
        self.assertEqual(self.e((RT, -900, -200), ("PF00075", 100, 400), (IN, 600, 1300))[0], "LTR, Gypsy order")

    def test_no_evidence(self):
        self.assertIsNone(self.e((RT, 1190, 1900)))                       # one enzyme near the gene
        self.assertIsNone(self.e((RT, 1000, 1700), (EN, 1800, 2400)))     # wrong order, and the gene lies outside
        self.assertIsNone(self.e((EN, 1000, 1700), (RT, 1800, 2400)))     # a complete element beside the gene
        self.assertIsNone(self.e((EN, 30, 700), (RT, 2300, 3000)))        # gap of 1,600
        self.assertIsNone(self.e((RT, 0, 400), (RT, 500, 900)))           # one part twice

    def test_repeated_hits_of_one_part_do_not_break_the_chain(self):
        self.assertEqual(self.e((EN, 0, 300), (EN, 350, 700), (RT, 900, 1300), (RT, 1350, 1800)), ("LINE", 0, 1800))


class Parts(unittest.TestCase):
    def test_places(self):
        c = [dict(copy_id=str(i), family="F", haplotype="A", contig="c", start0=s, end=s + 10) for i, s in enumerate((0, 500, 5000, 5600))]
        self.assertEqual(list(M.places(c, 1000).values()), [1, 1, 2, 2])

    def test_repeat_cover_longest_owns_the_base_and_unnamed_stays_apart(self):
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "r.gff3")
            with open(p, "w") as fh:
                for s, e, k in ((1, 60, "LINE/L2"), (41, 60, "Unknown"), (61, 80, "Unknown"), (1, 200, "x")):
                    fh.write("c\te\t%s\t%d\t%d\t.\t+\t.\tID=1;classification=%s\n" % ("repeat_region" if k == "x" else "repeat", s, e, k))
            self.assertEqual(M.repeat_cover(p, [("g", "c", 0, 100)]), {"g": (0.6, 0.2, "LINE")})
            with self.assertRaises(M.PC.PortError):
                M.repeat_cover(p, [("g", "other", 0, 100)])


class Command(unittest.TestCase):
    """families: mob = integrase domain; line = inside a LINE at 4 places; array = the same but one tandem array; host; hostrep = host domain under
    repeats; prob = repeats, searched, no domain; none; few = not searched"""

    def setUp(self):
        t = tempfile.TemporaryDirectory()
        self.addCleanup(t.cleanup)
        self.d, C, D, S, R, E = t.name, [], [], [], [], []
        for k, f in enumerate(("mob", "line", "array", "host", "hostrep", "prob", "none", "few")):
            for i in range(4):
                c, s = "%s_%d" % (f, i), 10_000 + 2_000_000 * k * 5 + i * (5_000 if f == "array" else 2_000_000)
                C.append(dict(copy_id=c, family=f, haplotype="A", contig="c1", start0=s, end=s + 900, strand="+"))
                if f != "few":
                    S.append(dict(copy_id=c))
                if f == "mob":
                    D.append(dict(copy_id=c, accession=IN))
                if f in ("host", "hostrep"):
                    D.append(dict(copy_id=c, accession="PF00001"))
                if f == "line":
                    D.append(dict(copy_id=c, accession=EN))                # neutral: genes have it too
                if f in ("hostrep", "prob", "few"):
                    R.append("c1\te\tr\t%d\t%d\t.\t+\t.\tID=1;classification=DNA/DTA\n" % (s + 1, s + 900))
                if f in ("line", "array"):
                    E += [dict(copy_id=c, accession=EN, start=0, end=700), dict(copy_id=c, accession=RT, start=1100, end=1800)]
                if f == "host":
                    E.append(dict(copy_id=c, accession=RT, start=1100, end=1800))
        self.t("c", C, ["copy_id", "family", "haplotype", "contig", "start0", "end", "strand"])
        self.t("d", D, ["copy_id", "accession"])
        self.t("s", S, ["copy_id"])
        self.t("e", E, ["copy_id", "accession", "start", "end"])
        with open(self.p("r"), "w") as fh:
            fh.writelines(R)

    def p(self, n):
        return os.path.join(self.d, n)

    def t(self, n, rows, cols):
        FC.write(self.p(n), rows, cols)

    def run_(self, *more):
        b = io.StringIO()
        with contextlib.redirect_stdout(b), contextlib.redirect_stderr(b):
            rc = CLI.main(["family", "mobile-state", "--copies", self.p("c"), "--domains", self.p("d"), "--guard-config", "none", "--out", self.p("o"), *more])
        self.said = b.getvalue()
        return rc

    def fam(self):
        return {r["family"]: r for r in FC._rows(self.p("o/MOBILE_FAMILIES.tsv"))[1]}

    def test_every_state(self):
        self.assertEqual(self.run_("--searched", self.p("s"), "--repeats", "A=" + self.p("r"), "--enzymes", self.p("e")), 0, self.said if hasattr(self, "said") else "")
        F = self.fam()
        self.assertEqual({k: r["state"] for k, r in F.items()}, dict(mob="mobile", line="mobile", array="not_indicated", host="host", hostrep="host", prob="probable", none="not_indicated", few="not_assessable"))
        self.assertEqual((F["line"]["places_inside_element"], F["array"]["places"], F["array"]["places_inside_element"]), ("4", "1", "1"))
        self.assertIn("library", F["hostrep"]["warning"])
        self.assertIn("1 of 1 places", F["array"]["warning"])
        c = {r["family"]: r for r in FC._rows(self.p("o/MOBILE_CONTROLS.tsv"))[1]}
        self.assertEqual((c["line"]["share_inside_element"], c["line"]["control_share_inside_element"], c["line"]["control_share_enzyme_on_strand"]), ("1", "0", "0.5"))

    def test_missing_tables_are_not_assessed(self):
        self.assertEqual(self.run_(), 0)
        F = self.fam()
        self.assertEqual(F["prob"]["state"], "not_assessable")                 # without --searched nobody knows that it was searched
        self.assertEqual({(r["repeat_share_median"], r["places_inside_element"]) for r in F.values()}, {("not assessed", "not assessed")})

    def test_refusals(self):
        for bad in (["--repeats", "B=" + self.p("r")], ["--hmm", "x"], ["--enzymes", self.p("d")], ["--repeat-share", "80"]):
            self.assertNotEqual(self.run_(*bad), 0, bad)

    @unittest.skipUnless(importlib.util.find_spec("pyhmmer"), "pyhmmer is not installed")
    def test_scan_places_a_planted_enzyme_on_either_strand(self):
        import pyhmmer
        r = random.Random(1)
        aa = "".join(r.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(150))
        back = {v: k.decode() for k, v in M.CODON.items()}
        cod = "".join(back[x] for x in aa)
        dna = lambda n: "".join(r.choice("ACGT") for _ in range(n))
        left, gene, mid, right = dna(3000), dna(900), dna(301), dna(3000)
        s = left + gene + mid + cod + right
        rc = s.encode().translate(M.RC)[::-1].decode()
        ab = pyhmmer.easel.Alphabet.amino()
        hmm, _, _ = pyhmmer.plan7.Builder(ab).build(pyhmmer.easel.TextSequence(name=b"RVT", sequence=aa).digitize(ab), pyhmmer.plan7.Background(ab))
        hmm.accession = b"PF00078.1"
        with open(self.p("m.hmm"), "wb") as fh:
            hmm.write(fh)
        with open(self.p("g.fa"), "w", newline="\n") as fh:
            fh.write(">f\n%s\n>r\n%s\n" % (s, rc))
        with open(self.p("g.fa.fai"), "w") as fh:
            fh.write("f\t%d\t3\t%d\t%d\nr\t%d\t%d\t%d\t%d\n" % (len(s), len(s), len(s) + 1, len(s), len(s) + 7, len(s), len(s) + 1))
        cs = [dict(copy_id="f", haplotype="A", contig="f", start0=3000, end=3900, strand="+"), dict(copy_id="r", haplotype="A", contig="r", start0=len(s) - 3900, end=len(s) - 3000, strand="-"), dict(copy_id="w", haplotype="A", contig="f", start0=3000, end=3900, strand="-")]
        h = M.scan(cs, dict(A=self.p("g.fa")), [self.p("m.hmm")], 6000, 1e-3, 1)
        self.assertEqual(h["f"], h["r"])
        self.assertNotIn("w", h)
        (_p, _a, x, y), = h["f"]
        self.assertTrue(abs(x - 1201) <= 15 and abs(y - 1651) <= 15, (x, y))


if __name__ == "__main__":
    unittest.main()

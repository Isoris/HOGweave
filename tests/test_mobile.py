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
        self.assertIn("no enzyme of a mobile element and no host domain in any copy", F["prob"]["basis"])        # neutral domains may be there: never "no domain"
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
        h, models = M.scan(cs, dict(A=self.p("g.fa")), [self.p("m.hmm")], 6000, 1e-3, 1)
        self.assertEqual(models, [RT])
        with self.assertRaises(M.PC.PortError):
            M.scan([dict(cs[0], end=len(s) + 5)], dict(A=self.p("g.fa")), [self.p("m.hmm")], 6000, 1e-3, 1)
        self.assertEqual(h["f"], h["r"])
        self.assertNotIn("w", h)
        (_p, _a, x, y), = h["f"]
        self.assertTrue(abs(x - 1201) <= 15 and abs(y - 1651) <= 15, (x, y))


class IndependentCheck(Command):
    """faults found by the independent check of 29 Dec 2026, each planted again"""

    def plant(self, fams, searched=True, enz=None, step=2_000_000, haps="A"):
        """fams {family: [accessions of copy 1, of copy 2, ...]}; enz {family: [enzyme rows or () per copy]}"""
        C, D, E = [], [], []
        for k, (f, cs) in enumerate(fams.items()):
            for i, acc in enumerate(cs):
                c, s0 = "%s_%d" % (f, i), 10_000 + 100_000_000 * k + i * (step if isinstance(step, int) else step[f])
                C.append(dict(copy_id=c, family=f, haplotype=haps[i % len(haps)], contig="c1", start0=s0, end=s0 + 900, strand="+"))
                D += [dict(copy_id=c, accession=x, database="Pfam") for x in acc]
                for x, y, z in (enz or {}).get(f, [()] * len(cs))[i]:
                    E.append(dict(copy_id=c, accession=x, start=y, end=z))
        self.t("c", C, ["copy_id", "family", "haplotype", "contig", "start0", "end", "strand"])
        self.t("d", D, ["copy_id", "accession", "database"])
        self.t("s", [dict(copy_id=c["copy_id"]) for c in C], ["copy_id"])
        self.t("e", E, ["copy_id", "accession", "start", "end"])

    def states(self, *more):
        self.assertEqual(self.run_("--searched", self.p("s"), *more), 0, self.said if hasattr(self, "said") else "")
        return {k: r["state"] for k, r in self.fam().items()}

    def test_genes_that_share_a_domain_with_elements(self):
        self.plant(dict(rnaseh1=[["PF00075", "PF01693"]] * 4, pif1=[["PF21530", "PF05970"]] * 4, thap=[["PF05485"]] * 4, ldoc1=[["PF16297"]] * 4, tert=[["PF00078", "PF12009"]] * 4, cenpb=[["PF03184", "PF04218"]] * 4,
                        rag1=[["PF12940"]] * 4, gypsy=[["PF00078", "PF17917", "PF00665", "PF00098", "PF00385"]] * 4, line=[["cd01650", "SSF56672"]] * 4, ltr=[["cd01647", "cd09274"]] * 4, one_fused=[["PF00078"]] * 3 + [["PF00078", "PF00001"]]))
        self.assertEqual(self.states(), dict(rnaseh1="host", pif1="host", thap="not_indicated", ldoc1="not_indicated", tert="conflict", cenpb="conflict", rag1="host", gypsy="mobile", line="mobile", ltr="mobile", one_fused="mobile"))

    def test_rows_that_are_no_domain_and_spelling(self):
        self.plant(dict(coil=[["Coil"]] * 4, dash=[["-"]] * 4, panther=[["PTHR19303"]] * 4, lower=[["pf00078"]] * 4, space=[["PF00078.30"]] * 4, lipo=[["PS51257"]] * 4, gene=[["PF00001"]] * 4))
        with open(self.p("d")) as fh:
            x = fh.read().replace("PF00078.30", " PF00078.30")
        with open(self.p("d"), "w") as fh:
            fh.write(x)
        self.assertEqual(self.states(), dict(coil="not_indicated", dash="not_indicated", panther="not_indicated", lower="mobile", space="mobile", lipo="not_indicated", gene="host"))
        with open(self.p("o/MOBILE_FAMILIES.tsv")) as fh:
            self.assertIn("not used: 12", fh.read())

    def test_one_copy_with_an_enzyme_is_said(self):
        self.plant(dict(one=[["PF00665"], [], [], []], single=[["PF00665"]]))
        self.assertEqual(self.states(), dict(one="not_indicated", single="not_indicated"))
        F = self.fam()
        self.assertIn("in 1 of 4 copies", F["one"]["basis"])
        self.assertIn("in 1 of 1 copies", F["single"]["basis"])

    def test_inputs_that_do_not_fit_are_refused(self):
        self.plant(dict(te=[["PF00665"]] * 4))
        for bad in ("pfam", "Pfam,CDD"):
            self.assertNotEqual(self.run_("--databases", bad), 0)
        self.assertEqual(self.states("--databases", " Pfam , "), dict(te="mobile"))
        self.t("x", [dict(copy_id="other", accession="PF00001", database="Pfam")], ["copy_id", "accession", "database"])
        self.assertNotEqual(self.run_("--searched", self.p("x")), 0)
        self.assertNotEqual(self.run_("--domains", self.p("x"), "--searched", self.p("s")), 0)
        self.t("x", [], ["copy_id", "accession", "database"])
        self.assertNotEqual(self.run_("--domains", self.p("x"), "--searched", self.p("s")), 0)
        self.t("e", [dict(copy_id="te_0", accession=EN, start=700, end=0)], ["copy_id", "accession", "start", "end"])
        self.assertNotEqual(self.run_("--enzymes", self.p("e")), 0)

    def test_signatures_with_a_version_and_with_own_names(self):
        self.plant(dict(te=[["PF00665.30"]] * 4, own=[["myTE"]] * 4, gene=[["myGene"]] * 4))
        self.t("g", [dict(accession="PF00665.30", kind="mobile", name="integrase"), dict(accession="myTE", kind="mobile", name="te"), dict(accession="myGene", kind="host", name="g")], ["accession", "kind", "name"])
        self.assertEqual(self.states("--signatures", self.p("g")), dict(te="mobile", own="mobile", gene="host"))

    def test_gene_between_two_elements(self):
        self.assertIsNone(Element.e(self, (EN, -2500, -1800), (RT, -1500, -800), (RT, 700, 1400), length=600))

    def test_label_when_two_types_fit(self):
        self.assertEqual(Element.e(self, (RT, -900, -100), ("PF00075", 100, 700))[0], "LINE or LTR")
        self.assertEqual(Element.e(self, ("PF03732", -900, -100), ("PF00077", 100, 700))[0], "LTR")

    LINE = ((EN, 0, 700), (RT, 1100, 1800))

    def test_places_need_half_of_their_copies_and_haplotypes_are_no_replicates(self):
        n = 30
        self.plant(dict(arrays=[[]] * n, twohap=[[]] * 4, host=[["PF00001"]] * 40), enz=dict(arrays=[self.LINE if i % 10 == 0 else () for i in range(n)], twohap=[self.LINE] * 4), step=dict(arrays=1_000, twohap=2_000_000, host=2_000_000))
        with open(self.p("c")) as fh:
            L = fh.read().split("\n")
        for k, x in enumerate(L):                                         # three arrays of ten, 3 Mb apart; twohap: two loci in each of two haplotypes
            f = x.split("\t")
            if f[0].startswith("arrays_"):
                i = int(f[0].split("_")[1])
                f[4], f[5] = str(10_000 + i // 10 * 3_000_000 + i % 10 * 2_000), str(10_900 + i // 10 * 3_000_000 + i % 10 * 2_000)
            if f[0].startswith("twohap_") and int(f[0][-1]) > 1:
                f[2] = "B"
            L[k] = "\t".join(f)
        with open(self.p("c"), "w") as fh:
            fh.write("\n".join(L))
        self.assertEqual(self.states("--enzymes", self.p("e")), dict(arrays="not_indicated", twohap="not_indicated", host="host"))
        self.assertEqual((self.fam()["arrays"]["places"], self.fam()["arrays"]["places_inside_element"]), ("3", "0"))

    def test_controls_can_stop_the_element_rule(self):
        for inside, want in ((0, "mobile"), (30, "not_indicated")):
            self.plant(dict(te=[[]] * 4, host=[["PF00001"]] * 40), enz=dict(te=[self.LINE] * 4, host=[self.LINE] * inside + [()] * (40 - inside)))
            self.assertEqual(self.states("--enzymes", self.p("e"))["te"], want)
        self.assertIn("control genes", self.fam()["te"]["warning"])
        self.plant(dict(te=[[]] * 4, host=[["PF00001"]] * 5), enz=dict(te=[self.LINE] * 4))
        self.assertEqual(self.states("--enzymes", self.p("e"))["te"], "mobile")
        self.assertIn("only 5 control genes", self.fam()["te"]["warning"])
        self.plant(dict(te=[[]] * 4, big=[["PF00001"]] * 50, host=[["PF00001"]] * 40), enz=dict(te=[self.LINE] * 4, big=[self.LINE] + [()] * 49))
        self.states("--enzymes", self.p("e"), "--controls", "10")         # a host family larger than 4 x --controls still gets controls
        self.assertEqual({r["family"]: r["control_copies"] for r in FC._rows(self.p("o/MOBILE_CONTROLS.tsv"))[1]}["big"], "10")

    def test_control_table_of_an_earlier_run_is_replaced(self):
        self.plant(dict(te=[["PF00665"]] * 4, host=[["PF00001"]] * 40), enz=dict(te=[self.LINE] * 4))
        self.states("--enzymes", self.p("e"))
        self.assertEqual(len(FC._rows(self.p("o/MOBILE_CONTROLS.tsv"))[1]), 1)
        self.states()
        self.assertEqual(len(FC._rows(self.p("o/MOBILE_CONTROLS.tsv"))[1]), 0)

    def test_repeats_missing_is_not_zero(self):
        self.assertEqual([M.repeat_class(x) for x in ("non_LTR_retrotransposon", "Mutator_TIR_transposon", "LTR/Gypsy", "LINE/L2", "Unknown")], ["other retroelement", "DNA/TIR", "LTR/Gypsy", "LINE", ""])
        with open(self.p("g"), "w") as fh:
            fh.write("c\te\trepeat\t1\t50\t.\t+\t.\tID=1;classification=LINE/L2\n")
        self.assertEqual(M.repeat_cover(self.p("g"), [("a", "c", 0, 100), ("b", "c2", 0, 100)]), {"a": (0.5, 0.0, "LINE")})
        with open(self.p("g"), "w") as fh:
            fh.write("c\te\trepeat_region\t1\t50\t.\t+\t.\tID=1;classification=LINE/L2\n")
        with self.assertRaises(M.PC.PortError):
            M.repeat_cover(self.p("g"), [("a", "c", 0, 100)])


if __name__ == "__main__":
    unittest.main()

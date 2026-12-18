"""Tests of `hogweave export source-records`. Planted records with answers written by hand; gfcgraph builds the copies.
  python -B -X utf8 -W ignore -m unittest tests.test_srcrecords -v"""
import contextlib
import importlib
import io
import os
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.dont_write_bytecode = True
from hogweave_modules import contract as K, srcrecords as SR, cli as CLI  # noqa: E402

sys.path.insert(0, SR.engine_dir())
import gfcgraph as G  # noqa: E402
from gfcgraph.evidence import EvidenceRecord as ER  # noqa: E402
GB = importlib.import_module("gfcgraph.build")
COLS = ["copy_id", "gene_id", "haplotype", "chromosome", "start", "end", "strand", "family_unit", "has_gene_model", "source_table"]


def model(src, rid, gene, hap, s, e, strand, blocks):
    return ER(src, rid, hap, "c1", s, e, strand, "gene_model" if src == "lifton" else "de_novo_model", parent=gene, blocks=blocks)


def planted():
    """1-based closed, as gfcgraph wants it.
    Gar A   gene model 1001-2000; nothing else                                      -> equal
    Gar B   gene model 11001-12000; braker3 b1 joins one block of A and B, 1001-12000 -> B gets the low end of b1
    Gar P   pseudogene record 21001-21500 + window 21101-21900                      -> envelope, no gene model
    Mac A   same gene id as Gar A, other haplotype and interval                     -> never mixed with Gar A"""
    recs = [model("lifton", "tA", "A", "Gar", 1001, 2000, "+", [(1001, 1100), (1901, 2000)]),
            model("lifton", "tB", "B", "Gar", 11001, 12000, "+", [(11001, 11200), (11801, 12000)]),
            model("braker3", "b1.t1", "b1", "Gar", 1001, 12000, "+", [(1001, 1100), (11001, 11200), (11801, 12000)]),
            ER("lifton_pseudogene", "P", "Gar", "c1", 21001, 21500, ".", "pseudogene_record"),
            ER("wl06_h1", "w1", "Gar", "c1", 21101, 21900, "-", "candidate"),
            model("lifton", "tA", "A", "Mac", 5001, 5600, "-", [(5001, 5600)])]
    g = G.Graph(G.make_settings({"id_anchor_order": ["lifton", "lifton_pseudogene", "braker3", "wl06_h1", "candidate"], "merge_min_reciprocal_overlap": 0.5}), dict(name="planted", status="PROVISIONAL"))
    G.build_copies(g, recs, [])
    blocks = {(r.hap, r.source, r.source_id): [K.from_1based_closed(*b) for b in r.blocks] for r in recs}
    return {r["copy_id"]: r for r in GB.copies_table(g)}, SR.records_of_graph(g, GB.evidence_table(g), blocks)


def table(copies, unit="TOY"):
    return [dict(copy_id=c, gene_id=r["gene_ids"][0] if r["gene_ids"] else "no gene model", haplotype=r["hap"], chromosome=r["chrom"], start=str(r["start"]), end=str(r["end"]), strand=r["strand"],
                 family_unit=unit, has_gene_model="yes" if "lifton" in r["sources"] else "no", source_table="B4_end_to_end_" + unit) for c, r in copies.items()]


def write(path, rows):
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("# coordinates 1-based, closed\n" + "\t".join(COLS) + "\n" + "".join("\t".join(r[c] for c in COLS) + "\n" for r in rows))
    return path


class Planted(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.copies, cls.recs = planted()
        cls.rows = table(cls.copies)
        cls.T = SR.build_tables(cls.rows, {"TOY": (cls.copies, cls.recs)})
        cls.by = {r["copy_id"]: r for r in cls.T["intervals"]}

    def test_the_copy_table_shows_the_envelope_only(self):
        self.assertEqual((self.copies["Gar:B"]["start"], self.copies["Gar:B"]["end"]), (1001, 12000))          # the engine behaviour this module makes visible

    def test_interval_of_the_gene_model_and_who_set_the_end(self):
        b = self.by["Gar:B"]
        self.assertEqual((b["start0"], b["end"], b["gene_model_start0"], b["gene_model_end"]), (1000, 12000, 11000, 12000))
        self.assertEqual((b["extension_low_bp"], b["extension_high_bp"], b["interval_basis"]), (10000, 0, SR.BASIS_WIDER))
        self.assertEqual((b["low_end_set_by"], b["high_end_set_by"]), ("braker3 b1", "braker3 b1; lifton B"))
        a = self.by["Gar:A"]
        self.assertEqual((a["interval_basis"], a["extension_low_bp"], a["extension_high_bp"], a["low_end_set_by"]), (SR.BASIS_EQUAL, 0, 0, "lifton A"))

    def test_records_keep_their_own_coordinates(self):
        got = {(r["copy_id"], r["source"], r["source_record_id"]): r for r in self.T["records"] if r["role"] == "core"}
        self.assertEqual(len(got), 6)
        w = got[("Gar:B", "lifton", "tB")]
        self.assertEqual((w["start0"], w["end"], w["coding_bp"], w["sets_copy_start"], w["sets_copy_end"]), (11000, 12000, 400, "no", "yes"))
        self.assertEqual((got[("Gar:B", "braker3", "b1.t1")]["start0"], got[("Gar:B", "braker3", "b1.t1")]["sets_copy_start"]), (1000, "yes"))

    def test_copy_without_a_gene_model_has_words_not_zero(self):
        p = next(r for r in self.T["intervals"] if r["start0"] == 21000)
        self.assertEqual((p["end"], p["interval_basis"], p["gene_model_start0"], p["extension_low_bp"]), (21900, SR.BASIS_MANY, SR.NO_MODEL, SR.NO_MODEL))
        self.assertEqual((p["low_end_set_by"], p["high_end_set_by"]), ("lifton_pseudogene P", "wl06_h1 w1"))
        self.assertTrue(p["overlaps_only_through_extension"].startswith("not assessed"))

    def test_overlap_that_exists_only_through_the_extension(self):
        self.assertEqual(self.T["counts"]["extension_pairs"], 1)
        self.assertEqual((self.by["Gar:A"]["overlaps_only_through_extension"], self.by["Gar:B"]["overlaps_only_through_extension"]), ("Gar:B", "Gar:A"))
        self.assertEqual(self.by["Mac:A"]["overlaps_only_through_extension"], "none")

    def test_model_that_joins_two_genes_is_listed_for_review(self):
        self.assertEqual(len(self.T["joins"]), 1)
        j = self.T["joins"][0]
        self.assertEqual((j["source_gene_id"], j["copies"], j["coding_overlap_bp"], j["share_of_copy_coding"], j["assigned_to_copy"]), ("b1", "Gar:A; Gar:B", "100; 400", "0.500; 1.000", "Gar:B"))
        self.assertEqual(j["state"], SR.REVIEW)
        self.assertEqual(self.by["Gar:A"]["models_joining_this_copy"], "braker3 b1")

    def test_other_strand_does_not_join(self):
        c, r = planted()
        for recs in r.values():
            for x in recs:
                if x["source"] == "braker3":
                    x["strand"] = "-"
        self.assertEqual(SR.joining_models(r, SR.coding_loci(r, None, c)), [])

    def test_the_two_haplotypes_are_never_mixed(self):
        m = self.by["Mac:A"]
        self.assertEqual((m["gene_model_start0"], m["gene_model_end"], m["interval_basis"]), (5000, 5600, SR.BASIS_EQUAL))
        self.assertEqual([r["haplotype"] for r in self.T["records"] if r["copy_id"] == "Mac:A"], ["Mac"])

    def test_checks_pass(self):
        self.assertEqual([c["check"] for c in self.T["checks"] if c["result"] != "pass"], [])


class Refusals(unittest.TestCase):
    def setUp(self):
        self.copies, self.recs = planted()

    def run_with(self, **change):
        rows = table(self.copies)
        next(r for r in rows if r["copy_id"] == "Gar:B").update(change)
        return SR.build_tables(rows, {"TOY": (self.copies, self.recs)})

    def test_a_row_the_rebuild_does_not_return_gets_no_records(self):
        for change in (dict(start="1002"), dict(end="12001"), dict(strand="-"), dict(chromosome="c2"), dict(copy_id="Gar:Z")):
            T = self.run_with(**change)
            cid = change.get("copy_id", "Gar:B")
            r = next(x for x in T["intervals"] if x["copy_id"] == cid)
            self.assertEqual(r["source_records_state"], SR.REBUILD_DIFFERS, change)
            self.assertNotIn(cid, {x["copy_id"] for x in T["records"]})
            self.assertEqual([c["result"] for c in T["checks"]].count("FAIL"), 1, change)

    def test_rows_outside_the_units_are_stated_and_use_the_annotation(self):
        rows = [dict(zip(COLS, ["Gar:g9", "g9", "Gar", "c1", "101", "200", "+", "none", "yes", "catalogue membership"])), dict(zip(COLS, ["Mac:g9", "g9", "Mac", "c1", "101", "200", "+", "none", "yes", "catalogue membership"]))]
        T = SR.build_tables(rows, {}, {("Gar", "g9"): [("c1", 120, 200, "+")]})
        g, m = T["intervals"]
        self.assertEqual((g["source_records_state"], g["gene_model_start0"], g["extension_low_bp"], g["gene_model_from"]), (SR.NOT_KEPT, 120, 20, "annotation GFF3"))
        self.assertTrue(m["gene_model_start0"].startswith("not assessed"))                                     # the Gar line never serves the Mac copy
        self.assertTrue(SR.build_tables(rows, {})["intervals"][0]["gene_model_start0"].startswith("not assessed"))

    def test_gene_placed_at_two_spots_is_called_a_part_and_a_wrong_interval_still_fails(self):
        recs = [model("lifton", "t1", "S", "Mac", 101, 200, "-", [(101, 200)]), model("lifton", "t2", "S", "Mac", 901, 1000, "-", [(901, 1000)])]
        g = G.Graph(G.make_settings({"id_anchor_order": ["lifton"], "merge_min_reciprocal_overlap": 0.5}), dict(name="two", status="PROVISIONAL"))
        G.build_copies(g, recs, [])
        copies = {r["copy_id"]: r for r in GB.copies_table(g)}
        self.assertEqual(len(copies), 2)                                                                       # one copy per place
        built = {"TOY": (copies, SR.records_of_graph(g, GB.evidence_table(g)))}
        rows = [r for r in table(copies) if r["start"] == "101"]                                               # the copy table holds one of the two
        T = SR.build_tables(rows, built, {("Mac", "S"): [("c1", 100, 1000, "-")]})
        r = T["intervals"][0]
        self.assertTrue(r["gene_model_scope"].startswith("part of the gene")); self.assertIn("(not in the copy table)", r["gene_model_scope"])
        self.assertEqual((r["gene_model_start0"], r["gene_model_end"], T["checks"][-1]["result"]), (100, 200, "pass"))
        self.assertIn("a part of the gene only: 1", T["checks"][-1]["detail"])
        self.assertEqual(SR.build_tables(rows, built, {("Mac", "S"): [("c1", 100, 1001, "-")]})["checks"][-1]["result"], "FAIL")

    def test_double_copy_id_is_refused(self):
        rows = table(self.copies)
        with self.assertRaises(SystemExit):
            SR.build_tables(rows + rows[:1], {"TOY": (self.copies, self.recs)})

    def test_gene_model_outside_the_copy_is_not_called_an_envelope(self):
        row = SR.describe(dict(zip(COLS, ["Gar:g9", "g9", "Gar", "c1", "101", "200", "+", "none", "yes", "catalogue membership"])), SR.NOT_KEPT, {("Gar", "g9"): [("c1", 90, 150, "+")]})
        self.assertEqual((row["interval_basis"], row["extension_low_bp"], row["extension_high_bp"]), (SR.BASIS_OTHER, -10, 50))

    def test_annotation_reader(self):
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "a.gff3")
            with open(p, "w", encoding="utf-8") as fh:
                fh.write("##gff-version 3\nc1\tx\tgene\t11\t20\t.\t+\t.\tID=gene-g1;Name=other\nc1\tx\tmRNA\t11\t20\t.\t+\t.\tID=rna-1;Parent=gene-g1\nc1\tx\tgene\t31\t40\t.\t-\t.\tName=noid\n")
            self.assertEqual(SR.annotation_genes({"Gar": p}), {("Gar", "g1"): [("c1", 10, 20, "+")]})


def rec(cid, src, rid, gene, s, e, strand="+", blocks=(), role="core", kind=None, hap="Gar", contig="c1"):
    """a source record as records_of_graph writes it (0-based half-open)"""
    return dict(copy_id=cid, haplotype=hap, source=src, kind=kind or ("gene_model" if src == "lifton" else "de_novo_model"), source_record_id=rid, source_gene_id=gene, contig=contig,
                start0=s, end=e, strand=strand, blocks=list(blocks), coding_bp=sum(y - x for x, y in blocks) or "none: no coding blocks in the record", role=role)


def row(cid, s0, e, strand="+", hap="Gar", contig="c1", unit="TOY", model="yes"):
    return dict(copy_id=cid, gene_id=cid.split(":")[1], haplotype=hap, chromosome=contig, start=str(s0 + 1), end=str(e), strand=strand, family_unit=unit, has_gene_model=model,
                source_table="B4_end_to_end_" + unit)


def built(rows, recs, **more):
    return {"TOY": ({r["copy_id"]: dict(hap=r["haplotype"], chrom=r["chromosome"], start=r["start"], end=r["end"], strand=r["strand"], copy_class="x", excluded="no", **more) for r in rows}, recs)}


def result(T, text):
    return next(c for c in T["checks"] if text in c["check"])


class Edges(unittest.TestCase):
    """fix round of 17 Dec 2026: one test per change the independent check could make without a test failing"""
    def test_interval_arithmetic(self):
        self.assertEqual(SR.merge([(5, 9), (0, 5)]), [(0, 9)])
        self.assertEqual(SR.overlap_bp([(0, 5), (8, 12)], [(3, 5), (6, 10)]), 4)
        self.assertEqual([SR.strands_ok(*x) for x in (("+", "."), (".", "-"), ("+", "+"), ("+", "-"))], [True, True, True, False])

    def test_wider_at_one_end_only_is_still_an_envelope(self):
        r = SR.describe(row("Gar:A", 100, 300), [rec("Gar:A", "lifton", "t", "A", 100, 200), rec("Gar:A", "braker3", "b.t1", "b", 100, 300)])
        self.assertEqual((r["interval_basis"], r["extension_low_bp"], r["extension_high_bp"]), (SR.BASIS_WIDER, 0, 100))

    def test_annotation_line_on_another_contig_is_not_used(self):
        r = SR.describe(dict(row("Gar:A", 100, 300), source_table="catalogue membership"), SR.NOT_KEPT, {("Gar", "A"): [("c2", 100, 300, "+")]})
        self.assertTrue(str(r["gene_model_start0"]).startswith("not assessed: the gene line is on another contig"))

    def test_touching_is_not_overlapping(self):
        def pairs(a, b):
            mk = lambda n, iv, gm: dict(copy_id=n, haplotype="Gar", contig="c1", start0=iv[0], end=iv[1], gene_model_start0=gm[0], gene_model_end=gm[1])
            return SR.mark_extension_overlaps([mk("a", *a), mk("b", *b)])
        self.assertEqual(pairs(((0, 10), (0, 5)), ((10, 20), (15, 20))), [])                   # the copies touch: no shared bp
        self.assertEqual(pairs(((0, 12), (0, 10)), ((8, 20), (10, 20))), [("a", "b")])         # the copies overlap, the gene models only touch

    def test_joining_needs_two_loci_and_finds_a_long_gene_that_starts_far_before(self):
        loci = {("Gar", "c1"): [(0, 5000, "Gar:L", [(0, 10), (4000, 5000)], "+"), (6000, 6100, "Gar:S", [(6000, 6100)], "+")]}
        one = {"Gar:L": [rec("Gar:L", "braker3", "b1", "b", 4000, 4500, blocks=[(4000, 4500)])]}
        two = {"Gar:L": [rec("Gar:L", "braker3", "b1", "b", 4900, 6100, blocks=[(4900, 5000), (6000, 6100)])]}
        self.assertEqual(SR.joining_models(one, loci), [])
        self.assertEqual([j["copies"] for j in SR.joining_models(two, loci)], ["Gar:L; Gar:S"])

    def test_linked_record_never_sets_an_end_and_never_enters_the_envelope(self):
        rows = [row("Gar:A", 100, 200)]
        T = SR.build_tables(rows, built(rows, {"Gar:A": [rec("Gar:A", "lifton", "t", "A", 100, 200), rec("Gar:A", "braker3", "b", "b", 100, 900, role="linked")]}))
        self.assertEqual([(r["role"], r["sets_copy_start"]) for r in T["records"]], [("core", "yes"), ("linked", "no")])
        self.assertEqual(result(T, "outer envelope")["result"], "pass")

    def test_envelope_check_fails_when_the_records_do_not_span_the_copy(self):
        rows = [row("Gar:A", 100, 250)]
        self.assertEqual(result(SR.build_tables(rows, built(rows, {"Gar:A": [rec("Gar:A", "lifton", "t", "A", 100, 200)]})), "outer envelope")["result"], "FAIL")

    def test_two_gene_models_in_one_copy_are_stated_and_mixed_strands_are_not_chosen(self):
        r = SR.describe(row("Gar:A", 100, 300), [rec("Gar:A", "lifton", "t", "A", 100, 200), rec("Gar:A", "lifton", "u", "B", 200, 300)])
        self.assertIn("holds 2 gene models (A, B)", r["gene_model_start0"])
        r = SR.describe(row("Gar:A", 100, 300), [rec("Gar:A", "lifton", "t", "A", 100, 200), rec("Gar:A", "lifton", "u", "A", 200, 300, "-")])
        self.assertEqual(r["gene_model_strand"], ".")

    def test_gene_on_two_contigs_is_not_equal_to_one_gene_line(self):
        rows = [row("Gar:A", 100, 200), row("Gar:A2", 100, 200, contig="c2")]
        recs = {"Gar:A": [rec("Gar:A", "lifton", "t", "A", 100, 200)], "Gar:A2": [rec("Gar:A2", "lifton", "u", "A", 100, 200, contig="c2")]}
        self.assertEqual(result(SR.build_tables(rows, built(rows, recs), {("Gar", "A"): [("c1", 100, 200, "+")]}), "equal the gene line")["result"], "FAIL")

    def test_nothing_attached_or_wrong_columns_never_pass(self):
        rows = [dict(row("Gar:A", 100, 200), source_table="catalogue membership")]
        c = result(SR.build_tables(rows, built(rows, {})), "units given that have rows")
        self.assertEqual((c["result"], c["detail"]), ("FAIL", "TOY"))
        for bad in ([], [{k: v for k, v in rows[0].items() if k != "source_table"}]):
            with self.assertRaises(SystemExit):
                SR.build_tables(bad, built(rows, {}))

    def test_copy_with_linked_records_only_is_not_attached(self):
        rows = [row("Gar:A", 100, 200)]
        T = SR.build_tables(rows, built(rows, {"Gar:A": [rec("Gar:A", "braker3", "b", "b", 100, 200, role="linked")]}))
        self.assertEqual((T["intervals"][0]["source_records_state"], T["counts"]["attached"], result(T, "same contig")["result"]), (SR.NO_CORE, 0, "FAIL"))

    def test_coding_bp_and_strand_checks(self):
        rows = [row("Gar:A", 100, 200, "-")]
        T = SR.build_tables(rows, built(rows, {"Gar:A": [dict(rec("Gar:A", "lifton", "t", "A", 100, 200, "+", [(100, 160)]), coding_bp=61)]}))
        self.assertEqual((result(T, "coding bp")["observed"], result(T, "other strand")["detail"]), (1, "Gar:A"))

    def test_joining_sees_left_out_copies_and_genes_without_a_row(self):
        rows = [row("Gar:A", 100, 200)]
        all_rows = rows + [row("Gar:B", 300, 400)]
        recs = {"Gar:A": [rec("Gar:A", "lifton", "t", "A", 100, 200, blocks=[(100, 200)]),
                          rec("Gar:A", "braker3", "b1", "b", 100, 600, role="linked", blocks=[(150, 200), (300, 310), (500, 600)])],
                "Gar:B": [rec("Gar:B", "lifton", "u", "B", 300, 400, blocks=[(300, 400)])]}
        cod = {("Gar", "C"): [("c1", "+", [(550, 700)])], ("Gar", "A"): [("c1", "+", [(0, 900)])], ("Mac", "D"): [("c1", "+", [(0, 900)])]}
        T = SR.build_tables(rows, built(all_rows, recs, n_candidate_records=0), None, cod)
        j = T["joins"][0]
        self.assertEqual((len(T["joins"]), j["copies"], j["coding_overlap_bp"], j["n_copies"], j["n_in_copy_table"]),
                         (1, "Gar:A; Gar:B (not in the copy table); Gar:C (not in the copy table)", "50; 10; 50", 3, 1))
        x = T["extra"][0]
        self.assertEqual((x["copy_id"], x["n_core_records"], x["core_records"], x["gene_ids"], x["coding_bp"], x["n_candidate_records"]), ("Gar:B", 1, "lifton u", "B", 100, 0))
        self.assertIn(SR.NO_CANDIDATE, x["reason"])

    def test_annotation_coding_joins_cds_to_the_gene_and_reads_a_byte_order_mark(self):
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "a.gff3")
            with open(p, "w", encoding="utf-8-sig") as fh:
                fh.write("c1\tx\tgene\t11\t90\t.\t+\t.\tID=gene-g1\nc1\tx\tmRNA\t11\t90\t.\t+\t.\tID=rna-1;Parent=gene-g1\nc1\tx\tCDS\t11\t20\t.\t+\t0\tID=cds-1;Parent=rna-1\n"
                         "c1\tx\tCDS\t21\t30\t.\t+\t0\tID=cds-1;Parent=rna-1\nc1\tx\tCDS\t51\t60\t.\t+\t0\tID=cds-9;Parent=rna-9\n")
            self.assertEqual(SR.annotation_coding({"Gar": p}), {("Gar", "g1"): [("c1", "+", [(10, 30)])]})
            self.assertEqual(SR.annotation_genes({"Gar": p}), {("Gar", "g1"): [("c1", 10, 90, "+")]})


class Command(unittest.TestCase):
    """the family input folder that is in the repository (NLR), through the command line"""
    @classmethod
    def setUpClass(cls):
        cls.fix = os.path.join(SR.engine_dir(), "fixtures", "family_nlr")
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            cls.copies, cls.recs, _, _ = SR.rebuild("NLR", cls.fix)

    def call(self, d, rows, *more):
        p = write(os.path.join(d, "copies.tsv"), rows)
        before = open(p, "rb").read()
        with contextlib.redirect_stdout(io.StringIO()) as out, contextlib.redirect_stderr(io.StringIO()):
            rc = CLI.main(["export", "source-records", "--copies", p, "--family-inputs", "NLR=" + self.fix, "--out", os.path.join(d, "o"), "--min-free-mb", "0"] + list(more))
        self.assertEqual(open(p, "rb").read(), before)
        return rc, out.getvalue(), os.path.join(d, "o")

    def test_tables_are_written_and_the_copy_table_is_not_touched(self):
        rows = table(self.copies, "NLR")
        with tempfile.TemporaryDirectory() as d:
            rc, _, o = self.call(d, rows)
            self.assertEqual(rc, 0)
            iv, rec = K.read_tsv(os.path.join(o, "copy_intervals.tsv")), K.read_tsv(os.path.join(o, "copy_source_records.tsv"))
            self.assertEqual(len(iv), len(rows))
            self.assertEqual(len(rec), sum(len(v) for v in self.recs.values()))
            self.assertTrue(all(v != "" for r in iv + rec for v in r.values()))
            self.assertTrue(all(len(r["source_file_md5"]) == 32 for r in rec))
            self.assertEqual(sorted(os.listdir(o)), ["CHECKS.tsv", "EXPORT_MANIFEST.tsv", "GUARD_MANIFEST_export_source_records.json", "copy_intervals.tsv", "copy_source_records.tsv", "models_joining_copies.tsv", "rebuilt_not_in_copies.tsv"])          # the guard manifest of the launcher route (WL142)

    def test_a_moved_copy_fails_the_command_and_a_left_out_copy_is_listed(self):
        rows = table(self.copies, "NLR")
        left = rows.pop()["copy_id"]
        rows[0] = dict(rows[0], start=str(int(rows[0]["start"]) + 1))
        with tempfile.TemporaryDirectory() as d:
            rc, _, o = self.call(d, rows)
            self.assertEqual(rc, 1)
            self.assertEqual([r["copy_id"] for r in K.read_tsv(os.path.join(o, "rebuilt_not_in_copies.tsv"))], [left])

    def test_nothing_is_overwritten(self):
        rows = table(self.copies, "NLR")
        for name in SR.OUTPUTS:
            with tempfile.TemporaryDirectory() as d:
                os.makedirs(os.path.join(d, "o"))
                f = os.path.join(d, "o", name)
                with open(f, "w", encoding="utf-8") as fh:
                    fh.write("kept")
                with self.assertRaises(SystemExit) as e:
                    self.call(d, rows)
                self.assertIn(name, str(e.exception))
                with open(f, encoding="utf-8") as fh:
                    self.assertEqual(fh.read(), "kept")

    def test_a_copy_table_changed_during_the_run_fails(self):
        rows, keep = table(self.copies, "NLR"), SR.build_tables
        with tempfile.TemporaryDirectory() as d:
            p = write(os.path.join(d, "copies.tsv"), rows)

            def touch(*a):
                with open(p, "a", encoding="utf-8") as fh:
                    fh.write("\n")
                return keep(*a)
            SR.build_tables = touch
            try:
                with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                    rc = CLI.main(["export", "source-records", "--copies", p, "--family-inputs", "NLR=" + self.fix, "--out", os.path.join(d, "o"), "--min-free-mb", "0"])
            finally:
                SR.build_tables = keep
            self.assertEqual(rc, 1)

    def test_one_folder_for_two_units_and_a_unit_without_rows(self):
        rows = table(self.copies, "NLR")
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaises(SystemExit):
                self.call(d, rows, "--family-inputs", "TRIM=" + self.fix)
            rc, _, o = self.call(d, table(self.copies, "OTHER"))
            self.assertEqual(rc, 1)
            prov = K.read_tsv(os.path.join(o, "copy_intervals.tsv"), with_meta=True)[2]
            self.assertTrue(prov["parameters"]["engine"].endswith("L08_copy_catalogue_hog_graph/code"))

    def test_dry_run_and_bad_arguments(self):
        rows = table(self.copies, "NLR")
        with tempfile.TemporaryDirectory() as d:
            rc, txt, o = self.call(d, rows, "--dry-run")
            self.assertEqual((rc, os.path.exists(o)), (0, False)); self.assertIn("plan:", txt)
            p = os.path.join(d, "copies.tsv")
            for bad in (["--family-inputs", "NLR=" + self.fix, "--out", d], ["--out", os.path.join(d, "o")], ["--family-inputs", "NLR=" + os.path.join(d, "nothing"), "--out", os.path.join(d, "o")],
                        ["--family-inputs", "NLR=" + self.fix, "--annotation", "Xyz=" + p, "--out", os.path.join(d, "o")]):
                with self.assertRaises(SystemExit), contextlib.redirect_stdout(io.StringIO()):
                    CLI.main(["export", "source-records", "--copies", p] + bad)


if __name__ == "__main__":
    unittest.main()

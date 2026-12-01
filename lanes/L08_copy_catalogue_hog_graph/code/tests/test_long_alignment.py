"""Long spliced alignment rule (rule f of gfcgraph/copies.py; item HOG.FC03.I065; requests of 2026-12-01).
Author value: settings.long_spliced_alignment_max_span_bp = 30000. SYNTHETIC records; the first fixture copies the geometry of
the known case (Gar C_gar_LG03:1,614,003-1,694,824, hatching enzyme) but it is not genome data.
POS- = the long alignment must be excluded and must flag nothing. NEG- = the record must not be touched.

    python -B -W error -m unittest tests.test_long_alignment -v        (from the code folder)
"""
import os, sys, unittest
sys.dont_write_bytecode = True
CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, CODE)
import gfcgraph as G
from gfcgraph.evidence import EvidenceRecord as ER
from gfcgraph import copies as C

CHR = "C_gar_LG03"; FLAG = "long_spliced_alignment"; OLD = "spanned_by_long_alignment"
CHIM = "Gar:miniprot:C_gar_LG03:1614003-1694824:+"; PSEUDO = "Gar:lifton_pseudogene:C_gar_LG03:1688018-1689225:+"


def build(records, **settings):
    g = G.Graph(G.make_settings(settings)); G.build_copies(g, records, []); return g


def model(src, gid, s, e, cds=None, kind=None, chrom=CHR):
    return ER(src, gid + ".t1", "Gar", chrom, s, e, "+", kind or {"lifton": "gene_model", "braker3": "de_novo_model", "lifton_pseudogene": "pseudogene_record"}[src], parent=gid, blocks=cds or [(s, e)])


def aln(sid, s, e, blocks=None, target="hce", ts=1, te=270, chrom=CHR):
    return ER("miniprot", sid, "Gar", chrom, s, e, "+", "protein_alignment", target=target, tstart=ts, tend=te, blocks=blocks or [(s, e)])


def hatching():
    """two members + one 375-bp fragment under one 80,822-bp alignment (coordinates of the known case)"""
    return [model("lifton", "LOC128518828", 1693615, 1694856),                                    # member (gene model)
            model("lifton_pseudogene", "LOC128518801", 1688018, 1689225),                         # pseudogene record with a full reading frame
            aln("MP_801", 1688018, 1689225, target="hce2"),                                       # its own alignment (second evidence source)
            ER("candidate", "frag375", "Gar", CHR, 1614003, 1614377, "+", "candidate"),           # the 375-bp fragment
            aln("MP_chimera", 1614003, 1694824, blocks=[(1614003, 1614377), (1688018, 1689225), (1693615, 1694824)])]


def one_copy_plus_intergenic():
    return [model("lifton", "geneA", 5000001, 5002000, chrom="G9"), aln("MP_long50", 4990001, 5040000, blocks=[(4990001, 4990600), (5000001, 5000600), (5012001, 5012600), (5025001, 5025600), (5039401, 5040000)], chrom="G9")]


def gene_25kb():
    return [model("lifton", "longgene", 100001, 125000, cds=[(100001, 100600), (124401, 125000)], chrom="G8"),
            aln("MP_25kb", 100001, 125000, blocks=[(100001, 100600), (124401, 125000)], chrom="G8")]


def model_40kb():
    """a BRAKER3 model of 40 kb over two LiftOn genes (possible fusion) and a 40-kb LiftOn gene elsewhere"""
    return [model("lifton", "p1", 200001, 202000, chrom="G7"), model("lifton", "p2", 238001, 240000, chrom="G7"),
            model("braker3", "fused40", 200001, 240000, cds=[(200001, 202000), (238001, 240000)], chrom="G7"),
            model("lifton", "big40", 300001, 340000, cds=[(300001, 300900), (339101, 340000)], chrom="G7")]


def conservative(g, c):
    return G.rejection_reasons(g, G.view_presets("R1_label")["conservative"], c)


class TestLongSplicedAlignment(unittest.TestCase):
    def test_setting_is_named_and_carries_its_source(self):
        self.assertEqual(G.DEFAULTS["long_spliced_alignment_max_span_bp"], 30000)
        r = G.DEFAULTS["long_spliced_alignment_rule"]; self.assertEqual((r["by"], r["value_bp"]), ("author", 30000)); self.assertIn("HOG.FC03.I065", r["source"])

    def test_POS_80kb_alignment_over_two_members_and_a_fragment_is_excluded_and_flags_nothing(self):
        g = build(hatching()); N = g.nodes; a = N[CHIM]
        self.assertEqual((a["excluded"], a["flags"], a["end"] - a["start"] + 1), (True, [FLAG], 80822))
        self.assertEqual(a["exclusion_names"], ["rule:long_spliced_alignment (span 80822 bp > 30000)"])
        for c in ("Gar:LOC128518828", PSEUDO, "Gar:candidate:C_gar_LG03:1614003-1614377:+"):
            self.assertIn(c, N); self.assertNotIn(OLD, N[c]["flags"]); self.assertNotIn("overlaps_other_copy", N[c]["flags"]); self.assertFalse(N[c]["excluded"])
        self.assertEqual(conservative(g, "Gar:LOC128518828"), []); self.assertEqual(conservative(g, PSEUDO), [])       # the members stay in the conservative view
        self.assertTrue(conservative(g, CHIM)[0].startswith("excluded")); self.assertNotIn(CHIM, G.chrom_ranks(g))                # the long row is in no view and has no rank
        # kept, never silently removed: its evidence record is core evidence of its own row, and both ledgers name it with the reason
        self.assertEqual(g.targets("EV|Gar|miniprot|MP_chimera", "evidence_of"), [CHIM]); self.assertEqual(g.edges_of("alt_model_of", src="EV|Gar|miniprot|MP_chimera"), [])
        led = [r for r in g.ledgers["exclusion"] if r["copy_id"] == CHIM]; self.assertEqual(len(led), 1); self.assertEqual(led[0]["interval"], "rule:long_spliced_alignment")
        self.assertIn("span 80822 bp > 30000", led[0]["action"]); self.assertIn("copies under it (3)", led[0]["action"]); self.assertIn(PSEUDO, led[0]["action"])
        self.assertEqual([r["decision"] for r in g.ledgers["merge"] if r["copy_ids"] == CHIM], ["core_of_excluded_long_spliced_alignment"])
        self.assertIn(CHIM, [r["copy_id"] for r in G.copies_table(g)]); G.gate(g)

    def test_POS_the_defect_before_the_rule_is_reproduced_with_the_rule_off(self):
        g = build(hatching(), long_spliced_alignment_max_span_bp=None); N = g.nodes
        self.assertNotIn(CHIM, N)                                                             # dropped only because it covers two copies
        for c in ("Gar:LOC128518828", PSEUDO):
            self.assertIn(OLD, N[c]["flags"]); self.assertTrue(any("flag excluded by the view" in w for w in conservative(g, c)))      # the real copies fell out of the conservative view
        G.gate(g)

    def test_POS_long_alignment_over_one_copy_plus_intergenic_sequence_is_excluded(self):
        cid = "Gar:miniprot:G9:4990001-5040000:+"
        g = build(one_copy_plus_intergenic()); N = g.nodes
        self.assertEqual((N[cid]["excluded"], N[cid]["flags"]), (True, [FLAG])); self.assertIn("span 50000 bp > 30000", N[cid]["exclusion_names"][0])
        self.assertEqual((N["Gar:geneA"]["flags"], N["Gar:geneA"]["excluded"], N["Gar:geneA"]["sources"]), ([], False, ["lifton"])); G.gate(g)
        g0 = build(one_copy_plus_intergenic(), long_spliced_alignment_max_span_bp=0); a = g0.nodes[cid]             # rule off: it survived as a copy
        self.assertEqual((a["excluded"], a["flags"]), (False, ["overlaps_other_copy"])); self.assertEqual(conservative(g0, "Gar:geneA"), [])

    def test_NEG_25kb_spliced_alignment_of_one_long_gene_is_kept_without_a_flag(self):
        g = build(gene_25kb()); a = g.nodes["Gar:longgene"]
        self.assertEqual(g.nodes_of("copy"), ["Gar:longgene"]); self.assertEqual((a["sources"], a["flags"], a["excluded"]), (["lifton", "miniprot"], [], False))
        self.assertEqual(g.digest(), build(gene_25kb(), long_spliced_alignment_max_span_bp=None).digest())
        # the comparison is strict: a span equal to the setting is kept, one base more is excluded
        self.assertFalse(build([aln("eq", 1, 30000, chrom="G6")]).nodes["Gar:miniprot:G6:1-30000:+"]["excluded"])
        self.assertTrue(build([aln("gt", 1, 30001, chrom="G6")]).nodes["Gar:miniprot:G6:1-30001:+"]["excluded"])

    def test_NEG_gene_model_of_40kb_is_not_touched_and_the_model_rule_is_unchanged(self):
        g = build(model_40kb()); N = g.nodes
        self.assertEqual(g.nodes_of("copy"), ["Gar:big40", "Gar:p1", "Gar:p2"]); self.assertFalse(any(N[c]["excluded"] or FLAG in N[c]["flags"] for c in g.nodes_of("copy")))
        for c in ("Gar:p1", "Gar:p2"):
            self.assertEqual((N[c]["flags"], N[c]["merge_alt_ids"]), (["merge_split_ambiguous"], ["braker3|fused40"]))
        self.assertEqual(g.digest(), build(model_40kb(), long_spliced_alignment_max_span_bp=None).digest()); self.assertEqual(g.ledgers.get("exclusion", []), [])
        for src, kind in (("lifton", "gene_model"), ("braker3", "de_novo_model"), ("lifton_pseudogene", "pseudogene_record")):
            self.assertFalse(C.is_long_spliced_alignment(model(src, "x", 1, 40000), g.settings), kind)
        self.assertTrue(C.is_long_spliced_alignment(aln("x", 1, 40000), g.settings)); self.assertTrue(C.is_long_spliced_alignment(ER("candidate", "c", "Gar", CHR, 1, 40000, ".", "candidate"), g.settings))

    def test_setting_sweep_20_30_50_kb_counts_the_excluded_rows(self):
        recs = lambda: hatching() + one_copy_plus_intergenic() + gene_25kb() + model_40kb(); got = {}
        for kb in (20, 30, 50):
            g = build(recs(), long_spliced_alignment_max_span_bp=kb * 1000); G.gate(g)
            got[kb] = sorted(g.nodes[c]["end"] - g.nodes[c]["start"] + 1 for c in g.nodes_of("copy") if FLAG in g.nodes[c]["flags"])
            self.assertEqual(len(g.nodes_of("evidence")), len(recs()))                         # no evidence record is lost at any setting
        # spans on the fixture: 80,822 / 50,000 / 25,000 bp alignments; 40-kb models never count
        self.assertEqual(got, {20: [25000, 50000, 80822], 30: [50000, 80822], 50: [80822]})
        print(f"\n  setting sweep (synthetic fixture): rows excluded as long_spliced_alignment at 20 / 30 / 50 kb = {len(got[20])} / {len(got[30])} / {len(got[50])}")

    def test_rebuild_with_the_records_reversed_gives_the_same_graph(self):
        recs = hatching() + one_copy_plus_intergenic() + gene_25kb() + model_40kb()
        self.assertEqual(build(recs).digest(), build(list(reversed(recs))).digest())

    def test_NEG_synthetic_package_fixture_holds_no_long_alignment_so_it_is_unchanged(self):
        syn = os.path.join(CODE, "fixtures", "synth", "config.json"); g = G.build_file(syn)
        self.assertFalse(any(FLAG in g.nodes[c]["flags"] for c in g.nodes_of("copy")))


if __name__ == "__main__":
    unittest.main()

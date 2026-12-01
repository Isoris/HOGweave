"""Tests of gfcgraph on SYNTHETIC fixtures (fixtures/synth) and on a tiny frozen cut of real annotation files
(fixtures/real_layout, loader layout only). Nothing here is a genome result.
POS- = the known answer must be found / kept / merged. NEG- = the thing must not happen.

    python -B -m unittest discover -s tests -v        (from the code folder)
"""
import contextlib, copy, io, json, os, sys, tempfile, unittest
sys.dont_write_bytecode = True
CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, CODE)
import gfcgraph as G
from gfcgraph.evidence import EvidenceRecord as ER
import gfc_graph as cli

SYN = os.path.join(CODE, "fixtures", "synth", "config.json")
REAL = os.path.join(CODE, "fixtures", "real_layout", "config.json")


def load_cfg():
    with open(SYN, encoding="utf-8") as f:
        return json.load(f)


def fresh():
    return G.build_file(SYN)


def small(records, bed=None, **settings):
    g = G.Graph(G.make_settings(settings)); G.build_copies(g, records, bed or []); return g


def model(src, gid, s, e, strand="+", cds=None, hap="Gar", chrom="G1", kind=None, tid=None):
    return ER(src, tid or gid + ".t1", hap, chrom, s, e, strand, kind or ("gene_model" if src == "lifton" else "de_novo_model"), parent=gid, blocks=cds or [(s, e)])


class Base(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.g = fresh(); cls.N = cls.g.nodes; cls.units = cls.g.meta["view_names"]["units"]

    def copies(self, **kw):
        return G.find_copies(self.g, include_excluded=True, **kw)

    def rows(self, view, **kw):
        return [r for r in G.view_table(self.g, self.g.meta["view_names"][view]) if all(r[k] == v for k, v in kw.items())]


class TestCopyMerge(Base):
    def test_fixture_copy_universe(self):
        self.assertEqual(len(self.copies(hap="Gar")), 17); self.assertEqual(len(self.copies(hap="Mac")), 7)

    def test_POS_isoforms_and_sources_are_one_copy(self):
        ev = self.g.sources("Gar:gA1", "evidence_of")
        self.assertEqual(sorted(self.N[e]["source"] for e in ev), ["braker3", "braker3", "lifton", "lifton", "miniprot"])
        self.assertEqual(self.N["Gar:gA1"]["agreement_class"], "concordant")
        self.assertEqual([c for c in self.copies(hap="Gar") if self.N[c]["chrom"] == "G1" and self.N[c]["start"] < 2100], ["Gar:gA1"])

    def test_NEG_adjacent_paralogues_with_fused_model_stay_two_copies(self):
        for c in ("Gar:gA2", "Gar:gA3"):
            self.assertIn(c, self.N); self.assertIn("merge_split_ambiguous", self.N[c]["flags"])
            self.assertEqual(self.N[c]["merge_alt_ids"], ["braker3|g2"])
        fused = "EV|Gar|braker3|g2.t1"
        self.assertEqual(sorted(self.g.targets(fused, "alt_model_of")), ["Gar:gA2", "Gar:gA3"])
        self.assertEqual(self.g.targets(fused, "evidence_of"), [])
        self.assertFalse(any(self.N[c]["anchor_source"] == "braker3" and self.N[c]["chrom"] == "G1" for c in self.copies(hap="Gar")))

    def test_NEG_fused_model_at_exactly_half_overlap(self):
        g = small([model("lifton", "p1", 1000, 2000), model("lifton", "p2", 3000, 4000),
                   model("braker3", "f1", 1000, 4000, cds=[(1000, 2000), (3000, 4000)])])
        self.assertEqual(g.nodes_of("copy"), ["Gar:p1", "Gar:p2"])
        self.assertEqual(sorted(g.targets("EV|Gar|braker3|f1.t1", "alt_model_of")), ["Gar:p1", "Gar:p2"])
        G.gate(g)

    def test_NEG_full_alignments_of_one_protein_are_not_chained(self):
        self.assertEqual(self.g.targets("EV|Gar|miniprot|MP000002", "evidence_of"), ["Gar:gA2"])
        self.assertEqual(self.g.targets("EV|Gar|miniprot|MP000003", "evidence_of"), ["Gar:gA3"])

    def test_POS_split_fragments_are_one_unannotated_copy(self):
        c = "Gar:miniprot:G1:8000-9300:+"; a = self.N[c]
        self.assertEqual(sorted(self.N[e]["source_id"] for e in self.g.sources(c, "evidence_of")), ["G1:8000-9300|GFCX01", "MP000004", "MP000005"])
        self.assertEqual((a["copy_class"], a["integrity"]), ("unannotated candidate", "partial")); self.assertIn("chained_fragments", a["flags"])
        self.assertEqual(self.g.resolve("Gar", "unannot:G1:8000-9300"), c)          # prior id kept as alias

    def test_NEG_fragments_on_minus_strand_in_wrong_protein_order_not_chained(self):
        a = ER("miniprot", "a", "Gar", "G1", 100, 400, "-", "protein_alignment", target="p", tstart=1, tend=100)
        b = ER("miniprot", "b", "Gar", "G1", 900, 1200, "-", "protein_alignment", target="p", tstart=101, tend=200)
        self.assertEqual(len(small([a, b]).nodes_of("copy")), 2)                     # on '-' the left fragment must be the later protein part
        a.tstart, a.tend, b.tstart, b.tend = 101, 200, 1, 100
        self.assertEqual(len(small([a, b]).nodes_of("copy")), 1)

    def test_POS_partial_alignment_inside_a_gene_is_linked_not_a_copy(self):
        e = self.g.edges_of("alt_model_of", src="EV|Gar|miniprot|MP000006")
        self.assertEqual([(x["dst"], x["role"]) for x in e], [("Gar:gA5", "contained_fragment")])
        self.assertEqual(self.N["Gar:gA5"]["linked_sources"], ["miniprot"])

    def test_NEG_antisense_overlap_not_merged(self):
        self.assertIn("antisense_overlap", self.N["Gar:gA4"]["flags"]); self.assertIn("antisense_overlap", self.N["Gar:gX1"]["flags"])

    def test_POS_single_source_copies_are_retained(self):
        self.assertEqual(self.N["Gar:braker3:G2:300000-301000:+"]["copy_class"], "de novo model only")
        self.assertEqual(self.N["Mac:candidate:M1:7000-7600:."]["copy_class"], "unannotated candidate")

    def test_NEG_candidate_row_on_an_annotated_gene_makes_no_second_copy(self):
        self.assertEqual(self.N["Mac:mA1"]["sources"], ["candidate", "lifton"]); self.assertEqual(self.N["Mac:mA1"]["prior_ids"], ["Mac:mA1"])
        self.assertEqual([c for c in self.copies(hap="Mac") if self.N[c]["chrom"] == "M1" and self.N[c]["end"] <= 2000], ["Mac:mA1"])

    def test_NEG_gene_in_an_intron_is_not_swallowed(self):
        big = model("lifton", "big", 1000, 9100, cds=[(1000, 1100), (9000, 9100)])
        inner = model("braker3", "in1", 5000, 5300)
        cand = ER("candidate", "c1", "Gar", "G1", 6000, 6300, ".", "candidate")
        g = small([big, inner, cand])
        self.assertEqual(len(g.nodes_of("copy")), 3)
        self.assertIn("overlaps_other_copy", g.nodes["Gar:big"]["flags"])

    def test_NEG_two_genes_of_one_source_never_one_copy(self):
        g = small([model("lifton", "x1", 1000, 2000), model("lifton", "x2", 1100, 2000), model("braker3", "b", 1000, 2000)])
        self.assertEqual(len(g.nodes_of("copy")), 2)
        self.assertTrue(all("merge_split_ambiguous" in g.nodes[c]["flags"] for c in g.nodes_of("copy")))
        G.gate(g)

    def test_NEG_long_alignment_over_two_genes_merges_nothing(self):
        chim = ER("miniprot", "MPchim", "Gar", "G1", 900, 4100, "+", "protein_alignment", target="p", tstart=1, tend=300)
        g = small([model("lifton", "q1", 1000, 2000), model("lifton", "q2", 3000, 4000), chim])
        self.assertEqual(g.nodes_of("copy"), ["Gar:q1", "Gar:q2"])
        self.assertEqual(sorted((e["dst"], e["role"]) for e in g.edges_of("alt_model_of", src="EV|Gar|miniprot|MPchim")),
                         [("Gar:q1", "spanning_alignment"), ("Gar:q2", "spanning_alignment")])
        self.assertEqual(g.nodes["Gar:q1"]["flags"], ["spanned_by_long_alignment"]); self.assertEqual(g.nodes["Gar:q1"]["merge_alt_ids"], [])
        G.gate(g)

    def test_no_evidence_record_is_lost(self):
        ev = self.g.nodes_of("evidence")
        self.assertEqual(len(ev), 16 + 6 + 4 + 6 + 3)          # Gar LiftOn mRNAs 16, Mac 6, BRAKER3 4, miniprot 6, candidate rows 3
        for e in ev:
            self.assertTrue(self.g.targets(e, "evidence_of") or self.g.targets(e, "alt_model_of"))


class TestExclusion(Base):
    def test_POS_copies_in_the_bed_interval_are_flagged_and_listed(self):
        self.assertEqual(sorted(c for c in self.g.nodes_of("copy") if self.N[c]["excluded"]), ["Gar:gA8", "Gar:gA9"])
        led = {r["copy_id"]: r for r in self.g.ledgers["exclusion"]}
        self.assertEqual(sorted(led), ["Gar:gA8", "Gar:gA9"]); self.assertEqual(led["Gar:gA8"]["overlap_frac"], 1.0)
        self.assertEqual(led["Gar:gA9"]["overlap_bp"], 501); self.assertEqual(led["Gar:gA9"]["interval"], "FIX_G2_duplicate_interval")

    def test_POS_excluded_copies_stay_in_the_master_with_their_evidence(self):
        self.assertIn("LB|GFCX01", self.g.targets("Gar:gA8", "member_of_label")); self.assertIn("HG|DBN8|OG0000001.1", self.g.targets("Gar:gA8", "in_hog"))

    def test_POS_excluded_copies_are_in_no_view(self):
        for name, vid in self.g.meta["view_names"].items():
            self.assertFalse({"Gar:gA8", "Gar:gA9"} & {r["copy_id"] for r in G.view_table(self.g, vid)}, name)
        self.assertNotIn("Gar:gA8", G.chrom_ranks(self.g))

    def test_NEG_copy_just_outside_is_not_excluded(self):
        self.assertFalse(self.N["Gar:gA10"]["excluded"]); self.assertTrue(self.rows("units", copy_id="Gar:gA10"))

    def test_NEG_without_bed_nothing_is_excluded(self):
        cfg = load_cfg(); cfg.pop("exclusion_bed"); g = G.build(cfg, os.path.dirname(SYN))
        self.assertFalse(any(g.nodes[c]["excluded"] for c in g.nodes_of("copy")))
        self.assertEqual(G.count_copies(g, g.meta["view_names"]["units"])[("FUX01", "Gar")], 11)
        self.assertIn("NO exclusion BED", g.meta["exclusion_bed"]["note"])

    def test_bed_is_half_open_zero_based(self):
        bed = [("G1", 1001, 2000, "iv")]                       # = BED line G1 1000 2000
        g = small([model("lifton", "a", 500, 1000), model("lifton", "b", 2000, 2500), model("lifton", "c", 2001, 2600)], bed)
        self.assertEqual([g.nodes[c]["excluded"] for c in ("Gar:a", "Gar:b", "Gar:c")], [False, True, False])
        with tempfile.TemporaryDirectory() as t:
            p = os.path.join(t, "x.bed")
            with open(p, "w") as f:
                f.write("# c\nG1\t1000\t2000\tiv\n")
            self.assertEqual(G.load_bed(p), bed)


class TestFamilyLayers(Base):
    def test_POS_alias_and_nested_labels_count_once_per_unit(self):
        self.assertEqual(G.count_copies(self.g, self.units), {("FUX01", "Gar"): 9, ("FUX01", "Mac"): 7, ("FUX04", "Gar"): 3})
        lab = G.count_copies(self.g, self.g.meta["view_names"]["labels"])
        self.assertEqual((lab[("GFCX01", "Gar")], lab[("GFCX02", "Gar")], lab[("GFCX03", "Gar")]), (9, 8, 2))
        rel = {(e["src"], e["dst"]): e["relation"] for e in self.g.edges_of("label_relation")}
        self.assertEqual(rel, {("LB|GFCX02", "LB|GFCX01"): "A", ("LB|GFCX03", "LB|GFCX01"): "B"})
        self.assertEqual(len(self.rows("units", copy_id="Gar:gA1", role="member")), 1)       # three labels, one unit row

    def test_NEG_unknown_member_id_goes_to_the_ledger(self):
        self.assertTrue(any(r["layer"] == "membership" and r["row"]["gid"] == "gZZ" for r in self.g.ledgers["unresolved_inputs"]))

    def test_POS_ambiguous_orthogroup_mapping_is_kept(self):
        self.assertIn("og_ambiguous:of17", self.N["Gar:gA7"]["flags"])
        g = fresh(); v = G.build_view(g, G.View("og_of17", "R2:of17"))
        r = [x for x in G.view_table(g, v) if x["copy_id"] == "Gar:gA7" and x["role"] == "member"]
        self.assertEqual(sorted(x["group"] for x in r), ["OG0000001", "OG0000009"]); self.assertTrue(all("multi_group" in x["view_flags"] for x in r))
        v2 = G.build_view(g, G.View("og_of17_u", "R2:of17", multi_group_policy="unresolved"))
        r = [x for x in G.view_table(g, v2) if x["copy_id"] == "Gar:gA7" and x["role"] == "member"]
        self.assertEqual([(x["group"], x["group_kind"]) for x in r], [("OG0000001+OG0000009", "ambiguous")])
        G.gate(g)

    def test_POS_orthogroup_runs_reconciled_by_membership_NEG_not_by_id(self):
        cw = {(r["run"], r["orthogroup"]): r for r in self.g.ledgers["og_crosswalk_of17__gs"]}
        self.assertEqual(cw[("of17", "OG0000002")]["best_partner"], "OG0000001")             # beta: run gs calls it OG0000001
        self.assertEqual(cw[("gs", "OG0000001")]["partners"], "OG0000002:3")
        self.assertFalse(any(r["same_id_is_best_partner"] for r in cw.values()))
        self.assertEqual(cw[("of17", "OG0000001")]["partners"], "OG0000006:8;OG0000005:6")
        self.assertEqual(cw[("of17", "OG0000001")]["copies_compared"], 14)                    # 16 alpha copies with both runs, 2 excluded
        self.assertEqual(cw[("of17", "OG0000001")]["component_shape"], "many-to-many (k:m)")
        self.assertNotIn(("OG|of17|OG0000001", "OG|gs|OG0000001"), {(e["src"], e["dst"]) for e in self.g.edges_of("og_shares_members")})

    def test_POS_imported_hog_ids_nesting_residual_singleton(self):
        self.assertEqual(sorted(self.N[h]["hog_id"] for h in self.g.nodes_of("hog")),
                         ["OG0000001.1", "OG0000001.2", "OG0000001.N5.0", "OG0000001.res", "OG0000001.s1"])   # nothing inferred, nothing renamed
        self.assertEqual(G.copy_record(self.g, "Gar:gA1")["hogs"][0]["lineage"], ["OG0000001.1", "OG0000001.N5.0"])
        self.assertEqual(self.N["HG|DBN8|OG0000001.res"]["kind"], "residual_clade"); self.assertEqual(self.N["HG|DBN8|OG0000001.s1"]["kind"], "singleton")
        self.assertEqual(self.N["HG|DBN8|OG0000001.1"]["ancestral_node"], "N8"); self.assertEqual(self.N["HG|DBN8|OG0000001.1"]["root"], "fixture rooting")
        n5 = G.find_copies(self.g, hog=("DBN8", "OG0000001.N5.0"))
        self.assertIn("Gar:gA1", n5); self.assertIn("Gar:gA3", n5); self.assertNotIn("Gar:gA4", n5); self.assertNotIn("Mac:mA4", n5)

    def test_POS_alternative_and_unresolved_hog_assignments_kept(self):
        r = self.rows("hog_dbn8", copy_id="Gar:gA6", role="member")
        self.assertEqual([(x["group"], x["alt_groups"]) for x in r], [("OG0000001.1", ["OG0000001.2"])])
        r = self.rows("hog_dbn8", copy_id="Gar:gA10", role="member")
        self.assertEqual(sorted(x["group"] for x in r), ["OG0000001.1", "OG0000001.2"]); self.assertIn("hog_no_primary:DBN8", self.N["Gar:gA10"]["flags"])
        un = [x for x in self.rows("hog_dbn8", role="member") if x["group_kind"] == "unassigned"]
        self.assertEqual(sorted(x["copy_id"] for x in un), ["Gar:miniprot:G1:8000-9300:+", "Mac:candidate:M1:7000-7600:."])
        self.assertEqual(len({x["group_node"] for x in un}), 2)                               # NEG: unassigned copies are never pooled into one group

    def test_POS_count_at_a_declared_ancestral_level(self):
        r = self.rows("hog_n5", copy_id="Gar:gA10", role="member")
        self.assertEqual([x["group"] for x in r], ["OG0000001.N5.0"])                         # both candidates share the N5 ancestor: one row
        self.assertIn("no_ancestor_at_level", self.rows("hog_n5", copy_id="Gar:gA4", role="member")[0]["view_flags"])

    def test_pair_scores_are_separate_typed_edges(self):
        e = self.g.edges_of("seq_similarity", src="Gar:gA1")
        self.assertEqual(sorted((x["metric"], x["value"]) for x in e), [("containment_a_in_b", 0.9), ("set_jaccard", 0.82)])
        self.assertTrue(any(r["layer"] == "seq_similarity" for r in self.g.ledgers["unresolved_inputs"]))
        with self.assertRaises(ValueError):
            G.add_copy_pair_edges(self.g, "in_hog", [], "x")


class TestLociAndCorrespondence(Base):
    def loci(self):
        return {r["R4_locus"].split("|", 2)[2]: r for r in G.loci_table(self.g, self.units)}

    def test_loci_of_the_unit_view(self):
        got = {k: (r["kind"], r["n_members"], r["n_context"]) for k, r in self.loci().items()}
        self.assertEqual(got, {"FUX01|Gar|G1:1000-9300": ("cluster", 4, 4), "FUX01|Gar|G2:50000-51000": ("single", 1, 0),
                               "FUX01|Gar|G2:900000-905000": ("cluster", 3, 0), "FUX01|Gar|G2:2100600-2101600": ("single", 1, 0),
                               "FUX01|Mac|M1:1000-7600": ("cluster", 4, 0), "FUX01|Mac|M2:100000-101000": ("single", 1, 0),
                               "FUX01|Mac|M2:900000-903000": ("below_minimum", 2, 0), "FUX04|Gar|G1:2300-6400": ("cluster", 3, 2)})

    def test_POS_context_genes_recorded_NEG_never_counted(self):
        ctx = sorted(r["copy_id"] for r in self.rows("units", role="context", group="FUX01"))
        self.assertEqual(ctx, ["Gar:gB1", "Gar:gB2", "Gar:gB3", "Gar:gC1"])
        self.assertEqual(self.rows("units", copy_id="Gar:gC1", role="member"), [])
        self.assertEqual(sorted(r["copy_id"] for r in self.rows("units", role="context", group="FUX04")), ["Gar:gA2", "Gar:gA3"])

    def test_POS_dispersed_member_is_kept_with_its_own_locus(self):
        r = self.rows("units", copy_id="Gar:gA4")[0]
        self.assertEqual((r["R4_locus_kind"], r["dispersed"], r["R5_state"]), ("single", True, "unresolved"))

    def test_POS_two_families_share_one_physical_locus(self):
        L = self.loci()
        self.assertEqual(L["FUX01|Gar|G1:1000-9300"]["R4_physical_locus"], L["FUX04|Gar|G1:2300-6400"]["R4_physical_locus"])
        self.assertEqual(len(self.g.nodes_of("physical_locus")) > 0 and len({r["R4_physical_locus"] for r in L.values()}), 7)

    def test_POS_distinct_loci_with_the_same_HOG_stay_distinct(self):
        L = self.loci(); a, b = L["FUX01|Gar|G1:1000-9300"], L["FUX01|Gar|G2:900000-905000"]
        hog = lambda l: {h for c in self.g.sources(l["R4_locus"], "in_locus", role="member") for h in self.g.targets(c, "in_hog")}
        self.assertIn("HG|DBN8|OG0000001.1", hog(a) & hog(b))
        self.assertNotEqual(a["R4_locus"], b["R4_locus"]); self.assertNotEqual(a["R5_component"], b["R5_component"])

    def test_NEG_shared_HOG_alone_never_matches_loci(self):
        L = self.loci(); gar2, mac1 = L["FUX01|Gar|G2:900000-905000"]["R4_locus"], L["FUX01|Mac|M1:1000-7600"]["R4_locus"]
        comp = [e for e in self.g.edges_of("locus_shared_composition", src=gar2, dst=mac1)]
        self.assertEqual(sorted(e["evidence_type"] for e in comp), ["hog_composition", "hog_composition"])   # imported row + computed edge
        self.assertEqual(self.g.edges_of("locus_match", src=gar2, dst=mac1), [])
        self.assertNotEqual(L["FUX01|Gar|G2:900000-905000"]["R5_component"], L["FUX01|Mac|M1:1000-7600"]["R5_component"])
        g = fresh(); vid = g.meta["view_names"]["units"]
        g.remove_nodes(g.nodes_of("component"))
        for k in [k for k in g.edges if k[0] == "locus_match"]:
            del g.edges[k]
        g._out = g._in = None
        self.assertEqual(G.build_components(g, vid), [])                                      # composition edges only -> no component at all

    def test_POS_independent_evidence_types_are_separate_edges(self):
        L = self.loci(); a, b = sorted((L["FUX01|Gar|G1:1000-9300"]["R4_locus"], L["FUX01|Mac|M1:1000-7600"]["R4_locus"]))
        self.assertEqual(sorted(e["evidence_type"] for e in self.g.edges_of("locus_match", src=a, dst=b)), ["dna_anchor", "genespace_collinearity"])

    def test_POS_one_to_many_component_and_evidence_subsets(self):
        cm = {(self.N[c]["component_set"], self.N[c]["shape"], self.N[c]["n_loci"]) for c in self.g.nodes_of("component")}
        self.assertEqual(cm, {("all", "1:1", 2), ("all", "n:1", 3), ("dna_only", "1:1", 2)})
        self.assertEqual(len([c for c in self.g.nodes_of("component") if self.N[c]["component_set"] == "dna_only"]), 2)

    def test_NEG_unregistered_evidence_type_is_refused_and_unplaced_rows_are_listed(self):
        with self.assertRaises(ValueError):
            G.add_locus_matches(self.g, self.units, [dict(evidence_type="same_hog", locus_a="x", locus_b="y")])
        self.assertTrue(any(r["layer"] == "locus_match" for r in self.g.ledgers["unresolved_inputs"]))

    def test_POS_callable_absence_differs_from_unresolved(self):
        g = fresh(); vid = g.meta["view_names"]["units"]; beta = [l for l in G.view_loci(g, vid) if "|FUX04|" in l][0]
        self.assertEqual(G.r5_state(g, beta)[0], "unresolved")
        G.add_locus_absence(g, beta, "Mac", "fixture: callable interval searched", "POS- control")
        self.assertEqual(G.r5_state(g, beta)[0], "counterpart_absent_callable")
        self.assertEqual({r["R5_state"] for r in G.view_table(g, vid) if r["group"] == "FUX04" and r["role"] == "member"}, {"counterpart_absent_callable"})

    def test_blocks_are_linked_not_counted(self):
        self.assertEqual(sorted(self.g.sources("BL|BLK1", "copy_overlaps_block")), ["Gar:gA2", "Gar:gA3", "Gar:gB2", "Gar:gB3"])
        unit_loci = {l for l in self.g.targets("BL|BLK1", "block_in_locus") if self.N[l]["view"] == self.units}
        self.assertEqual({l.split("|", 2)[2] for l in unit_loci}, {"FUX01|Gar|G1:1000-9300", "FUX04|Gar|G1:2300-6400"})
        self.assertEqual(G.count_copies(self.g, self.units)[("FUX01", "Gar")], 9)             # R7 blocks never change a copy count

    def test_imported_clusters_keep_their_ids_and_leftovers_are_single(self):
        rows = {r["R4_locus"]: r for r in G.loci_table(self.g, self.g.meta["view_names"]["alpha_imported"]) if r["group"] == "GFCX01"}
        self.assertEqual(sorted(r["source_cluster_id"] for r in rows.values() if r["kind"] == "cluster"), ["GFCX01_Gar_C01", "GFCX01_Gar_C02", "GFCX01_Mac_C01"])
        cand = [r for r in self.rows("alpha_imported", copy_id="Mac:candidate:M1:7000-7600:.") if r["group"] == "GFCX01"][0]
        self.assertEqual(cand["R4_locus_kind"], "single")

    def test_NEG_cluster_tables_are_joined_by_coordinates_not_by_id(self):
        a = [dict(id="X_C01", hap="Gar", chrom="G1", start=100, end=900), dict(id="X_C02", hap="Gar", chrom="G2", start=100, end=900)]
        b = [dict(id="X_C01", hap="Gar", chrom="G2", start=150, end=800), dict(id="X_C02", hap="Gar", chrom="G1", start=100, end=900)]
        cw = {(r["id_a"], r["id_b"]) for r in G.crosswalk_clusters(a, b)}
        self.assertEqual(cw, {("X_C01", "X_C02"), ("X_C02", "X_C01")})

    def test_locus_caller_plug_and_partition_check(self):
        g = fresh()
        each = lambda members, group, hap: [dict(copy_ids=[m["copy_id"]], kind="single") for m in members]
        vid = G.build_view(g, G.View("each", "R1_unit", locus_source="caller"), locus_caller=each)
        self.assertTrue(all(r["n_members"] == 1 for r in G.loci_table(g, vid))); G.gate(g)
        with self.assertRaises(ValueError):                                                   # NEG: a caller that drops a member
            G.build_view(g, G.View("bad", "R1_unit", locus_source="caller"), locus_caller=lambda m, gr, h: [dict(copy_ids=[m[0]["copy_id"]], kind="x")])

    def test_chromosome_wide_rank_includes_non_family_copies(self):
        r = G.ranked_copies(self.g, "Gar", "G1")
        self.assertEqual([x["copy_id"] for x in r][:4], ["Gar:gA1", "Gar:gB1", "Gar:gA2", "Gar:gB2"]); self.assertEqual([x["rank"] for x in r], list(range(1, 9)))
        g = small([model("lifton", "t1", 100, 300), model("lifton", "t2", 100, 200, strand="-")])
        self.assertEqual(G.chrom_ranks(g), {"Gar:t2": (1, True), "Gar:t1": (2, True)})


class TestGate(Base):
    def test_POS_gate_passes_on_the_fixture(self):
        rep = G.gate(self.g); self.assertEqual(len(rep), 24 + 9 + 7); self.assertTrue(all(r["ok"] for r in rep))

    def _fails(self, g, name):
        bad = [r["name"] for r in G.check(g) if not r["ok"]]
        self.assertIn(name, bad)
        with self.assertRaises(G.GateError):
            G.gate(g)

    def test_NEG_orphan_edge(self):
        g = fresh(); g.add_edge("member_of_label", "Gar:gA1", "LB|missing"); self._fails(g, "I02_no_orphan_edge")

    def test_NEG_excluded_copy_in_a_view(self):
        g = fresh(); l = G.view_loci(g, g.meta["view_names"]["units"])[0]
        g.add_edge("in_locus", "Gar:gA8", l, evkey="member", role="member"); self._fails(g, "I13_excluded_in_no_view")

    def test_NEG_copy_in_two_loci_of_one_group(self):
        g = fresh(); ls = [l for l in G.view_loci(g, g.meta["view_names"]["units"]) if "|FUX01|Gar|" in l]
        g.add_edge("in_locus", "Gar:gA4", [l for l in ls if "G1:" in l][0], evkey="member", role="member"); self._fails(g, "I14_one_locus_per_copy_group_view")

    def test_NEG_exclusion_flag_removed(self):
        g = fresh(); g.nodes["Gar:gA8"]["excluded"] = False; self._fails(g, "I11_exclusion_flag")

    def test_NEG_component_without_positional_edge(self):
        g = fresh(); vid = g.meta["view_names"]["units"]; ls = G.view_loci(g, vid)
        a = [l for l in ls if "G2:50000" in l][0]; b = [l for l in ls if "M2:100000" in l][0]
        g.add_node("CM|fake", "component", view=vid, component_set="all")
        g.add_edge("locus_in_component", a, "CM|fake", evkey="all"); g.add_edge("locus_in_component", b, "CM|fake", evkey="all")
        self._fails(g, "I20_component_from_positional_edges")

    def test_NEG_hog_nesting_cycle(self):
        g = fresh(); g.add_edge("hog_nested_in", "HG|DBN8|OG0000001.N5.0", "HG|DBN8|OG0000001.1"); self._fails(g, "I22_hog_nesting_acyclic")

    def test_NEG_two_genes_forced_into_one_copy(self):
        g = fresh(); g.add_edge("evidence_of", "EV|Gar|lifton|gA3.t1", "Gar:gA2"); self._fails(g, "I08_paralogues_not_merged")

    def test_POS_ids_stable_across_rebuilds(self):
        d = G.rebuild_gate(lambda rev: G.build_file(SYN, rev)); self.assertEqual(d, self.g.digest())
        self.assertEqual(sorted(fresh().nodes), sorted(self.g.nodes))

    def test_NEG_rebuild_gate_detects_a_changed_input(self):
        def build(rev):
            cfg = load_cfg()
            if rev:
                cfg.pop("exclusion_bed")
            return G.build(cfg, os.path.dirname(SYN))
        with self.assertRaises(G.GateError):
            G.rebuild_gate(build)

    def test_export_reload_and_byte_identical_reexport(self):
        with tempfile.TemporaryDirectory() as t:
            a, b = os.path.join(t, "a"), os.path.join(t, "b")
            G.export(self.g, a); G.export(fresh(), b)
            for f in sorted(os.listdir(a)):
                if f != "manifest.json":
                    with open(os.path.join(a, f), "rb") as x, open(os.path.join(b, f), "rb") as y:
                        self.assertEqual(x.read(), y.read(), f)
            g2 = G.Graph.load(a); self.assertEqual(g2.digest(), self.g.digest()); G.gate(g2)
            self.assertEqual(G.view_table(g2, self.units), G.view_table(self.g, self.units))
            with open(os.path.join(a, "copies.tsv")) as f:
                self.assertIn("status FIXTURE", f.readline())
            with open(os.path.join(a, "nodes.tsv"), encoding="utf-8") as f:
                s = f.read().replace("unannotated candidate", "x", 1)
            with open(os.path.join(a, "nodes.tsv"), "w", encoding="utf-8", newline="\n") as f:
                f.write(s)
            with self.assertRaises(ValueError):                                               # NEG: an edited export is refused
                G.Graph.load(a)

    def test_NEG_frozen_status_needs_a_freeze_id(self):
        cfg = load_cfg(); cfg["status"] = "FROZEN"
        with self.assertRaises(ValueError):
            G.build(cfg, os.path.dirname(SYN))


class TestRealLayoutCut(unittest.TestCase):
    """Loader regression on a frozen cut of the real files (C_mac_LG01 < 130 kb). Layout test, not a result."""
    @classmethod
    def setUpClass(cls):
        cls.g = G.build_file(REAL)

    def test_loaders_read_the_real_layouts(self):
        g = self.g; N = g.nodes
        self.assertEqual(g.nodes_of("copy"), ["Gar:braker3:C_gar_LG01:58657-59031:-", "Mac:LOC128515561", "Mac:LOC128515661", "Mac:LOC128516074_1",
                                              "Mac:braker3:C_mac_LG01:8167-18081:-", "Mac:usf2"])
        self.assertEqual(sum(1 for e in g.sources("Mac:LOC128515661", "evidence_of") if N[e]["source"] == "lifton"), 7)     # 7 LiftOn isoforms, one copy
        self.assertEqual([N[c]["agreement_class"] for c in g.nodes_of("copy")].count("concordant"), 4)
        self.assertEqual(N["EV|Mac|miniprot|MP044505"]["target"], "XM_053490372.1"); self.assertEqual(N["EV|Mac|miniprot|MP044505"]["src_attrs"]["target_len"], 350)
        self.assertEqual(g.targets("Mac:LOC128515561", "member_of_label"), ["LB|GFC046"])
        rec = G.copy_record(g, "Mac:LOC128515661"); self.assertEqual(rec["orthogroups"], {"genespace": ["OG0001023"], "of17": ["OG0001178"]})
        self.assertEqual(sum(1 for r in g.ledgers["unresolved_inputs"] if r["layer"] == "hog"), 2)                           # real HOG rows of genes outside the cut
        G.gate(g); G.rebuild_gate(lambda rev: G.build_file(REAL, rev))


class TestCLI(unittest.TestCase):
    def test_no_argument_runs_the_self_test(self):
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            rc = cli.main([])
        self.assertEqual(rc, 0, buf.getvalue()); self.assertIn("SELF-TEST PASSED", buf.getvalue())

    def test_build_check_query(self):
        with tempfile.TemporaryDirectory() as t, contextlib.redirect_stdout(io.StringIO()) as buf:
            self.assertEqual(cli.main(["build", "--config", SYN, "--out", t]), 0)
            self.assertEqual(cli.main(["check", t]), 0)
            self.assertEqual(cli.main(["query", t, "--gene", "Gar:gA2"]), 0)
            self.assertEqual(cli.main(["query", t, "--counts", "units"]), 0)
        self.assertIn('"merge_split_ambiguous"', buf.getvalue()); self.assertIn("FUX01\tGar\t9", buf.getvalue())


if __name__ == "__main__":
    unittest.main(verbosity=2)

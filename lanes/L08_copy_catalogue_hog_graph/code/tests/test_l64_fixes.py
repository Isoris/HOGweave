"""Lane L64 (gfcgraph 0.7.4): three bounded fixes found by the runs of 2026-12-01 (lanes L59, L60). SYNTHETIC inputs only.

  TestPlaceholder13      FIX 1: the 13-taxon cell 'same as 17taxa' of a subset table (families.file_13taxa) and the L14 stage-2 script
                         on a PLANTED subset table (placeholder at priority 1 and 2; 'fewer than ...' at priority 1): plan --dry-run
                         exits 0 and writes nothing; stage-b4 / validate give the 13-taxon label the result of the 17-taxon job
  TestCanonicalAnchor    FIX 2: switch settings['canonical_model_anchor'] of copies.py (rule g). OFF = the copy builder of before
                         (POS- the planted LiftOn genes lose their row, as reported); ON: a LiftOn gene model is always a row of
                         its own and its anchor; NEG- the long spliced alignment (chimera of lane L23) is excluded as before
  TestExclusionReason    FIX 3: an excluded row names what excluded it (masked interval / rule long_spliced_alignment); rows without
                         the catalogue names keep the wording of the TRIM / CTL record
  TestSmall              NOTE line with the values in use; cut_domains without inputs; fc10 comparison file name

    python -B -W error -m unittest tests.test_l64_fixes -v          (from the code folder)
"""
import contextlib, hashlib, importlib.util, io, json, os, subprocess, sys, tempfile, unittest
sys.dont_write_bytecode = True
CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); WL = os.path.dirname(os.path.dirname(CODE))
sys.path.insert(0, CODE); sys.path.insert(0, os.path.join(CODE, "validation"))
import gfcgraph as G
from gfcgraph.evidence import EvidenceRecord as ER
from gfcgraph import copies as C, families as F, eligibility as E, b4 as P4, settings as ST

L14 = os.path.join(WL, "L14_tree_rebuild_TRIM_CTL", "code", "l14_20_stage2.py")
CHR = "C_gar_LG02"


def build(records, bed=(), **settings):
    g = G.Graph(G.make_settings(settings)); G.build_copies(g, records, list(bed)); return g


def model(src, gid, s, e, cds=None, strand="+", chrom=CHR, hap="Gar"):
    kind = {"lifton": "gene_model", "braker3": "de_novo_model", "lifton_pseudogene": "pseudogene_record"}[src]
    return ER(src, gid + ".t1", hap, chrom, s, e, strand, kind, parent=gid, blocks=[(s, e)] if cds is None else cds)


def window(sid, s, e, strand="+", src="wl06_h1", chrom=CHR):
    return ER(src, sid, "Gar", chrom, s, e, strand, "candidate")


def aln(sid, s, e, blocks=None, chrom=CHR):
    return ER("miniprot", sid, "Gar", chrom, s, e, "+", "protein_alignment", target="hce", tstart=1, tend=270, blocks=blocks or [(s, e)])


def long_gene_two_braker():
    """the L60 case (geometry of Gar LOC128513454, 56,282 bp): one long LiftOn gene, two short BRAKER3 models on its exons"""
    return [model("lifton", "LOCLONG", 100001, 156282, cds=[(100001, 100900), (120001, 120900), (155383, 156282)]),
            model("braker3", "g1", 100001, 100900), model("braker3", "g2", 155383, 156282)]


def gene_with_intron_windows():
    """the L59 case (A18 NLR genes): a LiftOn gene with short alignment windows inside its introns (they touch no coding block)"""
    return [model("lifton", "LOCNLR", 200001, 209874, cds=[(200001, 200100), (209001, 209874)]),
            window("H1|a", 200900, 200935), window("H1|b", 201700, 201714), window("H1|c", 201715, 201735), window("H1|d", 201739, 201753)]


def gene_in_a_chain():
    """the L59 case of LOC128534118: a short LiftOn gene (no CDS block) chained through overlapping candidate windows into one long
    component that covers two other LiftOn genes"""
    chain = [window(f"W38|w{i}", 399500 - 1400 * i, 402499 - 1400 * i, strand=".", src="candidate") for i in range(8)]       # 3-kb windows, each overlapping the next by 1.6 kb
    return [ER("lifton", "LOCSHORT.t1", "Gar", CHR, 400000, 402000, "-", "gene_model", parent="LOCSHORT"),
            model("lifton", "LOCOTHER", 392000, 392700, strand="-"), model("lifton", "LOCOTHER2", 396000, 396700, strand="-"), window("H1|x", 395000, 395100, strand="-")] + chain


def chimera():
    """lane L23 chimera (geometry of C_gar_LG03:1,614,003-1,694,824): a LiftOn gene and a pseudogene record under one 80-kb spliced alignment"""
    return [model("lifton", "LOC128518828", 1693615, 1694856, chrom="C_gar_LG03"), model("lifton_pseudogene", "LOC128518801", 1688018, 1689225, chrom="C_gar_LG03"),
            ER("candidate", "frag375", "Gar", "C_gar_LG03", 1614003, 1614377, "+", "candidate"),
            aln("MP_chimera", 1614003, 1694824, blocks=[(1614003, 1614377), (1688018, 1689225), (1693615, 1694824)], chrom="C_gar_LG03")]


def copies(g):
    return {c: g.nodes[c] for c in g.nodes_of("copy")}


def every_record_is_evidence(tc, g, records):
    """nothing is deleted: every record is core evidence of one copy or linked evidence of at least one"""
    for r in records:
        ev = f"EV|{r.hap}|{r.source}|{r.source_id}"
        tc.assertIn(ev, g.nodes, ev); tc.assertTrue(g.targets(ev, "evidence_of") or g.edges_of("alt_model_of", src=ev), ev)


class TestCanonicalAnchor(unittest.TestCase):
    def test_switch_is_optional_and_off_by_default(self):
        self.assertNotIn("canonical_model_anchor", G.DEFAULTS); self.assertNotIn("canonical_model_anchor", G.make_settings())       # the settings block of a build that does not name it is the one of before
        self.assertIs(G.make_settings({"canonical_model_anchor": True})["canonical_model_anchor"], True)
        with self.assertRaises(TypeError):
            G.make_settings({"canonical_model_anchor": "on"})
        with self.assertRaises(KeyError):
            G.make_settings({"canonical_model_anker": True})
        self.assertEqual(ST.OPTIONAL, {"canonical_model_anchor": False})

    def test_OFF_reproduces_the_reported_behaviour_long_gene_becomes_alternative_model_of_two_short_models(self):
        recs = long_gene_two_braker(); g = build(recs); N = copies(g)
        self.assertNotIn("Gar:LOCLONG", N)                                                    # the defect of lane L60 (check C4c), kept under OFF for the record
        self.assertEqual(sorted(N), ["Gar:braker3:C_gar_LG02:100001-100900:+", "Gar:braker3:C_gar_LG02:155383-156282:+"])
        self.assertEqual({e["role"] for e in g.edges_of("alt_model_of", src="EV|Gar|lifton|LOCLONG.t1")}, {"alternative_model"})
        self.assertTrue(all("merge_split_ambiguous" in a["flags"] for a in N.values())); self.assertNotIn("canonical_model_anchor", g.meta)
        g2 = build(recs, canonical_model_anchor=False); self.assertEqual(g2.digest(), g.digest())      # an explicit False is the same build

    def test_ON_long_gene_keeps_its_row_is_the_anchor_and_the_short_models_are_its_alternative_models(self):
        recs = long_gene_two_braker(); g = build(recs, canonical_model_anchor=True); N = copies(g)
        self.assertEqual(sorted(N), ["Gar:LOCLONG"]); a = N["Gar:LOCLONG"]
        self.assertEqual((a["anchor_source"], a["start"], a["end"], a["copy_class"], a["gene_ids"], a["excluded"]), ("lifton", 100001, 156282, "annotated protein-coding", ["LOCLONG"], False))
        self.assertIn("canonical_model_kept", a["flags"]); self.assertIn("long_model_over_30kb", a["flags"]); self.assertNotIn("merge_split_ambiguous", a["flags"])
        self.assertEqual(a["merge_alt_ids"], ["braker3|g1", "braker3|g2"]); self.assertEqual(a["linked_sources"], ["braker3"]); self.assertEqual(a["agreement_class"], "transfer_only")
        for b in ("g1", "g2"):
            e = g.edges_of("alt_model_of", src=f"EV|Gar|braker3|{b}.t1"); self.assertEqual([(x["dst"], x["role"]) for x in e], [("Gar:LOCLONG", "alternative_model")])
        every_record_is_evidence(self, g, recs); self.assertEqual(g.resolve("Gar", "LOCLONG"), "Gar:LOCLONG")
        self.assertEqual(g.meta["canonical_model_anchor"]["canonical_gene_models_released_and_kept"], ["lifton|LOCLONG"]); self.assertEqual(G.gate(g) and None, None)
        row = [r for r in g.ledgers["merge"] if r["source_locus"] == "lifton|LOCLONG"][0]; self.assertEqual(row["decision"], "core"); self.assertIn("canonical_model_kept", row["flags"])

    def test_ON_long_flag_only_above_the_long_alignment_limit(self):
        recs = [model("lifton", "LOC25", 100001, 125000, cds=[(100001, 100900), (124101, 125000)]), model("braker3", "g1", 100001, 100900), model("braker3", "g2", 124101, 125000)]
        a = copies(build(recs, canonical_model_anchor=True))["Gar:LOC25"]; self.assertIn("canonical_model_kept", a["flags"]); self.assertFalse([x for x in a["flags"] if x.startswith("long_model_over")])
        self.assertEqual(C.long_model_flag(30000), "long_model_over_30kb"); self.assertEqual(C.long_model_flag(25500), "long_model_over_25500bp")
        b = copies(build(long_gene_two_braker(), canonical_model_anchor=True, long_spliced_alignment_max_span_bp=None))["Gar:LOCLONG"]       # rule f off: no limit, no long flag
        self.assertFalse([x for x in b["flags"] if x.startswith("long_model_over")])

    def test_ON_gene_with_windows_in_its_introns_keeps_its_row_and_the_windows_stay_rows(self):
        recs = gene_with_intron_windows(); off = copies(build(recs)); self.assertNotIn("Gar:LOCNLR", off); self.assertEqual(len(off), 4)        # POS- of the defect (lane L59: "not placed")
        g = build(recs, canonical_model_anchor=True); N = copies(g); self.assertIn("Gar:LOCNLR", N); self.assertEqual(len(N), 5)
        a = N["Gar:LOCNLR"]; self.assertEqual((a["start"], a["end"], a["sources"]), (200001, 209874, ["lifton"])); self.assertIn("canonical_model_kept", a["flags"])
        for c, x in N.items():
            self.assertNotIn("merge_split_ambiguous", x["flags"]); self.assertIn("overlaps_other_copy", x["flags"])
        every_record_is_evidence(self, g, recs)

    def test_ON_window_on_a_coding_block_becomes_contained_fragment_of_the_kept_gene(self):
        recs = gene_with_intron_windows() + [window("H1|exon", 209100, 209300)]; g = build(recs, canonical_model_anchor=True); N = copies(g)
        self.assertIn("Gar:LOCNLR", N); self.assertNotIn("Gar:wl06_h1:C_gar_LG02:209100-209300:+", N)
        self.assertEqual([(e["dst"], e["role"]) for e in g.edges_of("alt_model_of", src="EV|Gar|wl06_h1|H1|exon")], [("Gar:LOCNLR", "contained_fragment")]); every_record_is_evidence(self, g, recs)

    def test_ON_gene_chained_into_a_long_component_is_released_with_its_own_span(self):
        recs = gene_in_a_chain(); off = build(recs); self.assertNotIn("Gar:LOCSHORT", copies(off)); self.assertIsNone(off.resolve("Gar", "LOCSHORT"))
        g = build(recs, canonical_model_anchor=True); N = copies(g); a = N["Gar:LOCSHORT"]
        self.assertEqual((a["start"], a["end"], a["anchor_source"]), (400000, 402000, "lifton"))                 # 0.7.5 (fix round F1): the span of the gene model itself (0.7.4: 399,500-402,499 with the window that reaches beyond it), not the 13-kb chain
        self.assertEqual(a["sources"], ["lifton"]); self.assertIn("Gar:LOCOTHER", N); self.assertIn("Gar:LOCOTHER2", N); self.assertEqual((N["Gar:LOCOTHER"]["start"], N["Gar:LOCOTHER"]["end"]), (392000, 392700))
        self.assertLessEqual(max(x["end"] - x["start"] + 1 for x in N.values()), 30000); every_record_is_evidence(self, g, recs)
        self.assertGreaterEqual(g.meta["canonical_model_anchor"]["rounds"], 2)

    def test_ON_annotated_gene_nested_in_a_kept_gene_keeps_its_own_row(self):
        recs = long_gene_two_braker() + [model("lifton", "LOCNEST", 130001, 131000), model("lifton_pseudogene", "LOCPS", 140001, 141000)]
        N = copies(build(recs, canonical_model_anchor=True)); self.assertEqual(sorted(N), ["Gar:LOCLONG", "Gar:LOCNEST", "Gar:lifton_pseudogene:C_gar_LG02:140001-141000:+"])

    def test_NEG_chimera_of_lane_L23_is_excluded_under_both_settings_and_does_not_come_back(self):
        recs = chimera(); CH = "Gar:miniprot:C_gar_LG03:1614003-1694824:+"; out = {}
        for on in (False, True):
            g = build(recs, **({"canonical_model_anchor": True} if on else {})); N = copies(g); a = N[CH]; out[on] = {c: dict(x) for c, x in N.items()}
            self.assertEqual((a["excluded"], a["flags"]), (True, ["long_spliced_alignment"])); self.assertEqual(a["exclusion_names"], ["rule:long_spliced_alignment (span 80822 bp > 30000)"])
            self.assertFalse(N["Gar:LOC128518828"]["excluded"]); self.assertEqual(N["Gar:LOC128518828"]["anchor_source"], "lifton")
            self.assertTrue(G.rejection_reasons(g, G.view_presets("R1_label")["conservative"], CH)[0].startswith("excluded")); self.assertNotIn(CH, G.chrom_ranks(g))
        self.assertEqual(out[False], out[True])                                                 # no gene model is dissolved here: the switch changes no row

    def test_NEG_switch_changes_nothing_where_no_canonical_model_is_dissolved(self):
        recs = [model("lifton", "p1", 200001, 202000, chrom="G7"), model("lifton", "p2", 238001, 240000, chrom="G7"),
                model("braker3", "fused40", 200001, 240000, cds=[(200001, 202000), (238001, 240000)], chrom="G7"), model("lifton", "big40", 300001, 340000, cds=[(300001, 300900), (339101, 340000)], chrom="G7")]
        a, b = build(recs), build(recs, canonical_model_anchor=True); self.assertEqual(a.digest(), b.digest())          # a BRAKER3 model over two LiftOn genes is still their alternative model
        self.assertEqual(b.meta["canonical_model_anchor"]["canonical_gene_models_released_and_kept"], [])
        self.assertFalse([x for x in copies(b)["Gar:big40"]["flags"] if x.startswith(("long_model", "canonical"))])      # a long gene that was never dissolved gets no flag

    def test_family_default_off_for_a_family_of_record_on_for_another_family(self):
        self.assertEqual([F.canonical_anchor_of(F.get(k))[0] for k in ("TRIM", "CTL", "NLR")], [False, False, True])
        self.assertEqual(F.canonical_anchor_of(F.get("TRIM"), "on")[0], True); self.assertEqual(F.canonical_anchor_of(F.get("NLR"), "off")[0], False)
        with self.assertRaises(F.FamilyDefinitionError):
            F.canonical_anchor_of(F.get("NLR"), "maybe")
        with open(F.get("TRIM")["definition_file"], encoding="utf-8") as fh:
            d = json.load(fh)
        d["pipeline_settings"] = {"canonical_model_anchor": True}; F.validate(d)                     # 0.7.5 (fix round F2): the setting is explicit and independent of the status; a definition of record may carry it
        self.assertEqual(F.canonical_anchor_of(dict(d, unit_labels=[]))[0], True)
        for k in ("TRIM", "CTL"):
            r = [x for x in F.resolve_switches(F.get(k))["report"] if x["switch"] == "copy_builder:canonical_model_anchor"][0]; self.assertEqual((r["value"], r["is_default"]), ("off", True))
        r = [x for x in F.resolve_switches(F.get("TRIM"), canonical_anchor="on")["report"] if x["switch"] == "copy_builder:canonical_model_anchor"][0]
        self.assertEqual((r["value"], r["is_default"]), ("on", False)); self.assertIn("NOT the setting of the definition file", r["status"])


class TestExclusionReason(unittest.TestCase):
    def test_one_row_of_each_kind(self):
        bed = [(CHR, 500000, 600000, "LG15_duplicate_masked")]
        recs = [model("lifton", "INMASK", 510001, 512000), model("lifton", "OUTSIDE", 700001, 702000), aln("MP_long", 800001, 849447)]
        g = build(recs, bed); N = copies(g); LONG = "Gar:miniprot:C_gar_LG02:800001-849447:+"
        self.assertEqual(N["Gar:INMASK"]["exclusion_names"], ["LG15_duplicate_masked"]); self.assertEqual(N[LONG]["exclusion_names"], ["rule:long_spliced_alignment (span 49447 bp > 30000)"])
        rows = [dict(seq_id=c, copy_id=c, species="Clarias_gariepinus", catalogue=True, sequence="", excluded=a["excluded"], exclusion_names=list(a["exclusion_names"]), copy_class=a["copy_class"], flags=a["flags"],
                     domains=None, membership_state="candidate", duplicate_of="", isoform_of="") for c, a in sorted(N.items())]
        el, med, rules = E.tree_eligibility(rows); why = {r["copy_id"]: r["reasons"] for r in el}
        self.assertEqual(why["Gar:INMASK"][0], "copy in an excluded assembly interval")                                   # a row really in a masked interval keeps the interval reason
        self.assertEqual(why[LONG][0], "excluded by rule long_spliced_alignment (span 49447 bp > 30000): a long spliced alignment is not a copy (gfcgraph.copies rule f)")
        self.assertNotIn("copy in an excluded assembly interval", why[LONG]); self.assertFalse([w for w in why["Gar:OUTSIDE"] if "excluded" in w])
        self.assertEqual(P4.reason_codes(why[LONG][:1]), ["long_spliced_alignment_rule"]); self.assertEqual(P4.reason_codes(why["Gar:INMASK"][:1]), ["excluded_assembly_interval"])
        self.assertIn("long_spliced_alignment_rule", P4.REASON_VOCABULARY); self.assertEqual(P4.exclusion_reason(N[LONG]["exclusion_names"])[0], ["long_spliced_alignment_rule"])

    def test_both_an_interval_and_the_rule(self):
        self.assertEqual(E.exclusion_reasons(dict(exclusion_names=["maskA", "rule:long_spliced_alignment (span 40000 bp > 30000)"])),
                         ["copy in an excluded assembly interval", "excluded by rule long_spliced_alignment (span 40000 bp > 30000): a long spliced alignment is not a copy (gfcgraph.copies rule f)"])
        self.assertEqual(E.exclusion_reasons(dict(exclusion_names=[])), ["copy in an excluded assembly interval"])       # excluded for a position not named (panel protein without coordinates)

    def test_rows_without_the_catalogue_names_keep_the_wording_of_the_record(self):
        self.assertEqual(E.exclusion_reasons(dict(excluded=True)), ["copy in an excluded assembly interval"])
        rows = [dict(seq_id="x", copy_id="x", species="s", catalogue=True, sequence="", excluded=True, copy_class="unannotated candidate", flags=["long_spliced_alignment"], domains=None, membership_state="rejected", duplicate_of="", isoform_of="")]
        self.assertEqual(E.tree_eligibility(rows)[0][0]["reasons"], ["copy in an excluded assembly interval", "membership rejected", "no protein sequence (unannotated candidate)"])     # = the cell stored in B4_copy_states of the record


def _w(path, text):
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(text)


def _rb(path):
    with open(path, "rb") as f:
        return f.read()


def _fasta(path, ids):
    _w(path, "".join(f">{i}\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVV\n" for i in ids))
    return hashlib.md5(_rb(path)).hexdigest()


def plant_subsets(root, fam="NLR"):
    """a planted subset folder: S01 own 13-taxon file; S02 placeholder at priority 1; S03 placeholder at priority 2; S04 'fewer than' at priority 1"""
    sub = os.path.join(root, "subsets"); os.makedirs(sub); md5 = {}; ids = [f"L{i:06d}" for i in range(1, 9)]
    for name, n in ((f"{fam}_S01_T1_17taxa.faa", 8), (f"{fam}_S01_T1_13taxa.faa", 6), (f"{fam}_S02_T1_17taxa.faa", 5), (f"{fam}_S03_T1_17taxa.faa", 5), (f"{fam}_S04_T1_17taxa.faa", 5)):
        md5[name] = _fasta(os.path.join(sub, name), ids[:n])
    rows = [(f"{fam}_S01", "tree_input", "1 (planted)", f"{fam}_S01_T1_17taxa.faa", f"{fam}_S01_T1_13taxa.faa"), (f"{fam}_S02", "tree_input", "1 (planted)", f"{fam}_S02_T1_17taxa.faa", F.SAME_AS_17),
            (f"{fam}_S03", "tree_input", "2 (planted)", f"{fam}_S03_T1_17taxa.faa", F.SAME_AS_17), (f"{fam}_S04", "tree_input", "1 (planted)", f"{fam}_S04_T1_17taxa.faa", F.FEWER_13)]
    with open(os.path.join(sub, f"{fam}_subsets.tsv"), "w", encoding="utf-8", newline="\n") as f:
        f.write("# planted subset table (test)\nsubset_id\ttree_state\tpriority\tfile_17taxa\tfile_13taxa\tsize_check\tmedian_length_reference\n")
        for r in rows:
            f.write("\t".join(r) + "\twithin (planted)\t70\n")
    with open(os.path.join(sub, f"{fam}_subsets_manifest.json"), "w", encoding="utf-8") as f:
        json.dump({"files_md5": md5}, f)
    return sub, ids          # (the files are closed: the suite runs with -W error)


def listing(root):
    return sorted((os.path.relpath(os.path.join(d, x), root), os.path.getsize(os.path.join(d, x)), os.path.getmtime(os.path.join(d, x))) for d, _, fs in os.walk(root) for x in fs)


def stage2(root, *args):
    env = dict(os.environ, GFC_L14_STAGE2_TEST_ROOT=root)
    return subprocess.run([sys.executable, "-B", "-X", "utf8", L14, *args], capture_output=True, text=True, encoding="utf-8", env=env)


class TestPlaceholder13(unittest.TestCase):
    def test_reader_of_the_13_taxon_cell(self):
        self.assertEqual(F.file_13taxa(dict(subset_id="S", file_17taxa="S_T1_17taxa.faa", file_13taxa="S_T1_13taxa.faa")), ("own", "S_T1_13taxa.faa", ""))
        self.assertEqual(F.file_13taxa(dict(subset_id="S", file_17taxa="S_T1_17taxa.faa", file_13taxa="same as 17taxa")), ("same_as_17", "S_T1_17taxa.faa", "identical input to 17 taxa: not run twice, result reused"))
        k, f, note = F.file_13taxa(dict(subset_id="S", file_17taxa="S_T1_17taxa.faa", file_13taxa="fewer than the minimum number of leaves")); self.assertEqual((k, f), ("none", "")); self.assertIn("fewer than", note)
        self.assertEqual(F.file_13taxa(dict(subset_id="S", file_17taxa="a.faa", file_13taxa=""))[0], "none")
        for bad in (dict(subset_id="S", file_17taxa="", file_13taxa="same as 17taxa"), dict(subset_id="S", file_17taxa="a.faa", file_13taxa="same as seventeen")):
            with self.assertRaises(F.FamilyDefinitionError):
                F.file_13taxa(bad)
        import inspect
        from gfcgraph import subsets as U
        self.assertIn('"same as 17taxa"', inspect.getsource(U.export_subsets))            # the text b5 writes is the text the reader knows
        self.assertIn('"fewer than the minimum number of leaves"', inspect.getsource(U.export_subsets))

    def test_plan_dry_run_on_a_planted_table_with_the_placeholder_at_priority_1_and_2_writes_nothing(self):
        with tempfile.TemporaryDirectory() as root:
            plant_subsets(root); before = listing(root); r = stage2(root, "plan", "--dry-run", "--family", "NLR"); lines = {l.split("\t")[0]: l.split("\t") for l in r.stdout.splitlines() if l.startswith("NLR_S")}
            self.assertEqual(r.returncode, 0, r.stderr[-600:]); self.assertNotIn("not in manifest", r.stdout + r.stderr); self.assertEqual(listing(root), before)       # nothing written, nothing touched
            self.assertEqual(sorted(lines), ["NLR_S01_13taxa_T1", "NLR_S01_17taxa_T1", "NLR_S02_13taxa_T1", "NLR_S02_17taxa_T1", "NLR_S04_13taxa_T1", "NLR_S04_17taxa_T1"])     # S03 is priority 2: not planned, and its placeholder is never looked up
            p = lines["NLR_S02_13taxa_T1"]; self.assertEqual(p[5], "5"); self.assertIn("no job of its own: identical input to 17 taxa: not run twice, result reused (= NLR_S02_17taxa_T1)", p[-1])
            self.assertIn("to run", lines["NLR_S02_17taxa_T1"][-1]); self.assertIn("to run", lines["NLR_S01_13taxa_T1"][-1]); self.assertEqual(lines["NLR_S01_13taxa_T1"][5], "6")
            self.assertIn("skip: 13-taxon set: fewer than the minimum number of leaves", lines["NLR_S04_13taxa_T1"][-1])
            self.assertIn("local 4, Galaxy 0, held 0", r.stdout); self.assertIn("1 (NLR_S02_13taxa_T1)", r.stdout); self.assertIn("DRY RUN, nothing computed or written", r.stdout)

    def test_test_root_is_refused_without_a_family(self):
        with tempfile.TemporaryDirectory() as root:
            r = stage2(root, "plan", "--dry-run"); self.assertNotEqual(r.returncode, 0); self.assertIn("never used for the default families", r.stderr + r.stdout); self.assertEqual(listing(root), [])

    def test_unknown_text_in_the_13_taxon_cell_stops_with_a_message(self):
        with tempfile.TemporaryDirectory() as root:
            sub, ids = plant_subsets(root); p = os.path.join(sub, "NLR_subsets.tsv"); s = _rb(p).decode("utf-8").replace(F.FEWER_13, "see the 17-taxon file")
            _w(p, s); r = stage2(root, "plan", "--dry-run", "--family", "NLR")
            self.assertEqual(r.returncode, 1); self.assertIn("neither a FASTA name nor a known placeholder", r.stderr); self.assertNotIn("Traceback", r.stderr)

    def test_stage_b4_and_validate_give_the_13_taxon_label_the_result_of_the_17_taxon_job(self):
        with tempfile.TemporaryDirectory() as root:
            sub, ids = plant_subsets(root); tag = F.get("NLR")["outputs"]["state_tag"]; res = os.path.join(root, "RESULTS"); os.makedirs(res)
            job = "NLR_S02_17taxa_T1"; wd = os.path.join(root, "stage2", job); os.makedirs(wd); P = os.path.join(wd, job); faa = os.path.join(sub, "NLR_S02_T1_17taxa.faa")
            nwk = f"(({ids[0]}:0.1,{ids[1]}:0.1)85/97:0.1,({ids[2]}:0.1,{ids[3]}:0.1)90/99:0.1,{ids[4]}:0.1);\n"
            for ext in (".treefile", ".contree"):
                _w(P + ext, nwk)
            _w(P + ".iqtree","IQ-TREE planted\nInput data: 5 sequences with 70 amino-acid sites\nBest-fit model according to BIC: LG+G4\nLog-likelihood of the tree: -100.0\nTotal wall-clock time used: 1.0 sec\n")
            state = {"jobs": {job: dict(job=job, fam="NLR", sid="NLR_S02", scope="17", tier="T1", faa="NLR_S02_T1_17taxa.faa", faa_path=faa, guide="sl", where="local", n_seq=5, proj_local_min=0.1),
                              "NLR_S02_13taxa_T1": dict(job="NLR_S02_13taxa_T1", fam="NLR", sid="NLR_S02", scope="13", tier="T1", faa="NLR_S02_T1_17taxa.faa", faa_path=faa, guide="sl", skip=F.REUSE_NOTE, reuse_of=job)}}
            _w(os.path.join(res, f"STAGE2_STATE_{tag}.json"), json.dumps(state))
            r = stage2(root, "stage-b4", "--family", "NLR"); self.assertEqual(r.returncode, 0, r.stderr[-800:])
            a = os.path.join(root, "b4_trees", "NLR_S02_17taxa_T1.treefile"); b = os.path.join(root, "b4_trees_13taxa", "NLR_S02_13taxa_T1.treefile")
            self.assertTrue(os.path.isfile(a) and os.path.isfile(b)); self.assertEqual(_rb(a), _rb(b)); self.assertTrue(os.path.isfile(b[:-9] + ".contree"))
            rows = list(F._rows(os.path.join(res, f"STAGE2_TREES_{tag}.tsv"))); by = {x["job"]: x for x in rows}; t13 = by["NLR_S02_13taxa_T1"]; t17 = by[job]
            self.assertEqual((t17["state"], t17["n_leaves"], t17["model"]), ("finished", "5", "LG+G4")); self.assertEqual((t13["taxa"], t13["n_leaves"], t13["model"], t13["reuse_of"]), ("13", "5", "LG+G4", job))
            self.assertEqual(t13["state"], f"finished (result of {job} reused: identical input to 17 taxa: not run twice, result reused)"); self.assertEqual(t13["skip"], F.REUSE_NOTE)

    def test_blocks_tool_reads_the_17_taxon_alignment_for_a_placeholder_subset(self):
        import inspect, family_def as FD
        src = inspect.getsource(FD.cmd_blocks); self.assertIn('F.file_13taxa(r)[0] == "same_as_17"', src); self.assertIn("_17taxa_T1", src)


class TestSmall(unittest.TestCase):
    def test_NOTE_line_shows_the_values_in_use(self):
        n = F.get("NLR"); self.assertIn("DEFAULTS of its definition file", F.proposal_line(n))
        sw = F.resolve_switches(n, "NACHT_FISNA_only", 600, "in", "off")
        with contextlib.redirect_stderr(io.StringIO()) as err:
            line = F.note_in_use(n, sw, "test step A"); F.note_in_use(n, sw, "test step A")
        self.assertEqual(err.getvalue().count("values IN USE for family NLR"), 1)                  # once per step and value set
        for word in ("domain_classes = NACHT_FISNA_only = NACHT, FISNA (NOT the default L47_proposal)", "max_sequences = 600 (NOT the default 450)", "flagged_class:immune_catalogue_only = in (NOT the default out)",
                     "copy_builder:canonical_model_anchor = off (NOT the default on)", "4 value(s) differ from the defaults", "PROPOSAL family"):
            self.assertIn(word, line)
        with contextlib.redirect_stderr(io.StringIO()) as err:
            d = F.note_in_use(n, F.resolve_switches(n), "test step B")
        self.assertIn("All values are the defaults of the definition", d); self.assertIn("copy_builder:canonical_model_anchor = on", d)
        with contextlib.redirect_stderr(io.StringIO()) as err:
            self.assertIsNone(F.note_in_use(F.get("TRIM"), F.resolve_switches(F.get("TRIM")), "test step C"))      # a family of record run with its defaults: no line
        self.assertEqual(err.getvalue(), "")

    def test_cut_domains_without_inputs_stops_with_a_message(self):
        spec = importlib.util.spec_from_file_location("cut_domains_l64", os.path.join(CODE, "validation", "cut_domains.py")); CD = importlib.util.module_from_spec(spec); spec.loader.exec_module(CD)
        with tempfile.TemporaryDirectory() as d:
            m = CD.missing_inputs(["NLR"], ["family_nlr"], fix_root=d); self.assertTrue(m.startswith("STOPPED: cut_domains needs the frozen cut of the family first")); self.assertIn("NLR:", m); self.assertIn("Nothing was read or written", m)
            os.makedirs(os.path.join(d, "family_nlr")); _w(os.path.join(d, "family_nlr", "protein_ids.cut.tsv"), "hap\n")
            m = CD.missing_inputs(["NLR"], ["family_nlr"], fix_root=d, raw=[os.path.join(d, "absent.tsv")]); self.assertIn("cannot find its raw input table", m)
            self.assertIsNone(CD.missing_inputs(["NLR"], ["family_nlr"], fix_root=d, raw=[]))
        import inspect
        self.assertLess(inspect.getsource(CD.main).index("missing_inputs("), inspect.getsource(CD.main).index('rows(os.path.join(FIX, fam, "protein_ids.cut.tsv"))'))

    def test_fc10_comparison_file_carries_the_family_unless_it_is_the_default_pair(self):
        p = os.path.join(WL, "L22_FC10_microsynteny_hog_glyphs", "code")
        if p not in sys.path:
            sys.path.insert(0, p)
        spec = importlib.util.spec_from_file_location("fc10_microsynteny_l64", os.path.join(p, "fc10_microsynteny.py")); M = importlib.util.module_from_spec(spec); spec.loader.exec_module(M)
        self.assertEqual(M.comparison_families(None), ("TRIM", "CTL")); self.assertEqual(M.comparison_families("NLR"), ("NLR",))
        self.assertEqual(M.comparison_file_name(("TRIM", "CTL"), "2026-12-01"), "CANDIDATE_COMPARISON_main_facet_2026-12-01.tsv")               # default name unchanged
        self.assertEqual(M.comparison_file_name(("NLR",), "2026-12-01"), "CANDIDATE_COMPARISON_main_facet_NLR_2026-12-01.tsv")
        self.assertEqual(M.comparison_file_name(("TRIM",), "2026-12-01"), "CANDIDATE_COMPARISON_main_facet_TRIM_2026-12-01.tsv")


if __name__ == "__main__":
    unittest.main()

"""Lane L64, the fix round after the independent verifier (gfcgraph 0.7.5). SYNTHETIC inputs only.

  TestKeptCopySpan         F1: a kept copy has the span of the gene model; a de novo model reaching beyond it is linked evidence, never
                           core (planted geometry of Gar LOC128534118: 1,722-bp LiftOn gene + 263-kb BRAKER3 model over two other
                           LiftOn genes; and a model that only reaches beyond the gene); the long flag is on the copy row span;
                           the flag does not touch the tree input unless the rule exclude_flag_prefixes is given
  TestExplicitSettings     F2: pipeline settings come from the definition file, never from `status`; a promoted family keeps them;
                           a comparison run cannot write into the folder of the family; runcheck compares the settings of two runs
  TestNegPool              H39: pool rules, the draw, the floor over seeds = the floor of ognet.null_floors for each draw
  TestReferenceMedian      F4: reference median without models under 100 residues, as an optional rule
  TestStage2FollowUps      F5: empty 13-taxon cell -> explicit skipped label; stage-b4 marker; blocks table column; plan drops leftover keys

    python -B -W error -m unittest tests.test_l64_fixround -v          (from the code folder)
"""
import contextlib, copy, io, json, os, random, subprocess, sys, tempfile, unittest
sys.dont_write_bytecode = True
CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); WL = os.path.dirname(os.path.dirname(CODE))
sys.path.insert(0, CODE); sys.path.insert(0, os.path.join(CODE, "validation"))
import gfcgraph as G
from gfcgraph.evidence import EvidenceRecord as ER
from gfcgraph import families as F, eligibility as E, negpool as NP, ognet as O, runcheck as RC, blocks as BL
try:                                             # `unittest discover -s tests` imports the test modules as top-level modules
    from test_l64_fixes import build, model, window, copies, every_record_is_evidence, plant_subsets, stage2, listing, _w, _rb
except ImportError:                              # `-m unittest tests.test_l64_fixround`
    from tests.test_l64_fixes import build, model, window, copies, every_record_is_evidence, plant_subsets, stage2, listing, _w, _rb

CHR = "C_gar_LG12"


def fused_model_over_three_genes():
    """geometry of the verifier's case: LiftOn LOC128534118 (1,722 bp) merged with BRAKER3 g11214 (263,285 bp, most of its CDS in
    that gene), which also covers LiftOn LOC128534119 and LOC128533822"""
    return [model("lifton", "LOC128534118", 7837658, 7839379, cds=[(7837700, 7839300)], strand="-", chrom=CHR),
            model("lifton", "LOC128534119", 7594416, 7615819, cds=[(7600000, 7600600)], strand="-", chrom=CHR),
            model("lifton", "LOC128533822", 7700000, 7702000, cds=[(7700000, 7700400)], strand="-", chrom=CHR),
            model("braker3", "g11214", 7589211, 7852495, cds=[(7589211, 7589400), (7600000, 7600300), (7700000, 7700250), (7837700, 7839300), (7852300, 7852495)], strand="-", chrom=CHR)]


def model_reaching_beyond():
    """a LiftOn gene with two windows in its intron (they make rule d dissolve the merged copy) and a BRAKER3 model that has the
    gene's CDS plus one exon 2 kb beyond the gene end; it spans no other copy"""
    return [model("lifton", "LOCG", 500001, 505793, cds=[(500001, 500600), (505194, 505793)], chrom=CHR),
            model("braker3", "gB", 500001, 508000, cds=[(500001, 500600), (505194, 505793), (507801, 508000)], chrom=CHR),
            window("H1|i1", 502000, 502050, chrom=CHR), window("H1|i2", 503000, 503050, chrom=CHR)]


class TestKeptCopySpan(unittest.TestCase):
    def test_OFF_the_gene_has_no_row(self):
        g = build(fused_model_over_three_genes()); self.assertNotIn("Gar:LOC128534118", copies(g))                    # the defect of 0.7.3, kept under OFF
        self.assertNotIn("Gar:LOCG", copies(build(model_reaching_beyond())))

    def test_ON_kept_copy_has_the_span_of_the_gene_model_and_the_fused_model_is_alternative_model_of_all_three(self):
        recs = fused_model_over_three_genes(); g = build(recs, canonical_model_anchor=True); N = copies(g); a = N["Gar:LOC128534118"]
        self.assertEqual((a["start"], a["end"], a["end"] - a["start"] + 1), (7837658, 7839379, 1722))                # 0.7.4 gave 7,589,211-7,852,495 = 263,285 bp
        self.assertEqual((a["sources"], a["anchor_source"], a["agreement_class"]), (["lifton"], "lifton", "transfer_only"))     # the BRAKER3 model is not core evidence
        self.assertIn("canonical_model_kept", a["flags"]); self.assertFalse([x for x in a["flags"] if x.startswith("long_model_over")])
        self.assertEqual(sorted(N), ["Gar:LOC128533822", "Gar:LOC128534118", "Gar:LOC128534119"])
        self.assertEqual((N["Gar:LOC128534119"]["start"], N["Gar:LOC128534119"]["end"]), (7594416, 7615819)); self.assertEqual((N["Gar:LOC128533822"]["start"], N["Gar:LOC128533822"]["end"]), (7700000, 7702000))
        e = g.edges_of("alt_model_of", src="EV|Gar|braker3|g11214.t1")
        self.assertEqual(sorted((x["dst"], x["role"]) for x in e), [("Gar:LOC128533822", "alternative_model"), ("Gar:LOC128534118", "alternative_model"), ("Gar:LOC128534119", "alternative_model")])
        self.assertEqual(g.targets("EV|Gar|braker3|g11214.t1", "evidence_of"), [])                                       # never core
        for c in N:
            self.assertEqual(N[c]["merge_alt_ids"], ["braker3|g11214"]); self.assertLessEqual(N[c]["end"] - N[c]["start"] + 1, 30000)
        every_record_is_evidence(self, g, recs); G.gate(g)

    def test_ON_a_model_that_only_reaches_beyond_the_gene_is_linked_to_the_kept_copy(self):
        recs = model_reaching_beyond(); g = build(recs, canonical_model_anchor=True); N = copies(g); a = N["Gar:LOCG"]
        self.assertEqual((a["start"], a["end"]), (500001, 505793)); self.assertEqual(a["end"] - a["start"] + 1, 5793)     # not 8,000 bp
        self.assertEqual((a["sources"], a["linked_sources"], a["merge_alt_ids"]), (["lifton"], ["braker3"], ["braker3|gB"]))
        self.assertEqual([(x["dst"], x["role"]) for x in g.edges_of("alt_model_of", src="EV|Gar|braker3|gB.t1")], [("Gar:LOCG", "alternative_model")])
        self.assertEqual(len(N), 3); every_record_is_evidence(self, g, recs)                                              # the gene and the two intron windows

    def test_ON_a_model_inside_the_span_of_the_gene_stays_core(self):
        recs = [model("lifton", "LOCG", 500001, 505793, cds=[(500001, 500600), (505194, 505793)], chrom=CHR), model("braker3", "gIn", 500001, 505793, cds=[(500001, 500600), (505194, 505793)], chrom=CHR),
                window("H1|i1", 502000, 502050, chrom=CHR), window("H1|i2", 503000, 503050, chrom=CHR)]
        a = copies(build(recs, canonical_model_anchor=True))["Gar:LOCG"]; self.assertEqual((a["sources"], a["agreement_class"]), (["braker3", "lifton"], "concordant"))

    def test_long_flag_is_on_the_copy_row_span_and_does_not_touch_the_tree_input_unless_the_rule_is_given(self):
        recs = [model("lifton", "LOCLONG", 100001, 156282, cds=[(100001, 100900), (120001, 120900), (155383, 156282)], chrom=CHR), model("braker3", "g1", 100001, 100900, chrom=CHR), model("braker3", "g2", 155383, 156282, chrom=CHR)]
        a = copies(build(recs, canonical_model_anchor=True))["Gar:LOCLONG"]; self.assertEqual(a["end"] - a["start"] + 1, 56282); self.assertIn("long_model_over_30kb", a["flags"])
        row = lambda cid, flags, n: dict(seq_id=cid, copy_id=cid, species="Clarias_gariepinus", catalogue=True, sequence="M" + "ACDEFGHIKLMNPQRSTVWY" * n, excluded=False, copy_class="annotated protein-coding", flags=flags,
                                         domains=None, membership_state="supported", duplicate_of="", isoform_of="")
        rows = [row("Gar:LOCLONG", a["flags"], 20), row("Gar:x1", [], 20), row("Gar:x2", [], 21)]
        el, med, R = E.tree_eligibility(rows); self.assertTrue(all(r["eligible"] for r in el)); self.assertNotIn("exclude_flag_prefixes", R)           # default: the flagged row stays a tree input
        el, med, R = E.tree_eligibility(rows, rules={"exclude_flag_prefixes": ["long_model_over_"]}); by = {r["copy_id"]: r for r in el}
        self.assertFalse(by["Gar:LOCLONG"]["eligible"]); self.assertEqual(by["Gar:LOCLONG"]["reasons"], ["flag excluded from the tree input by setting (long_model_over_30kb)"]); self.assertTrue(by["Gar:x1"]["eligible"])


def nlr_definition(**over):
    with open(F.get("NLR")["definition_file"], encoding="utf-8") as fh:
        d = json.load(fh)
    d.update(over); return d


class TestExplicitSettings(unittest.TestCase):
    def test_defaults_are_the_settings_of_0_7_3_and_do_not_read_the_status(self):
        for k in ("TRIM", "CTL"):
            v, src = F.pipeline_settings(F.get(k)); self.assertEqual(v, F.PIPELINE_DEFAULTS); self.assertEqual(F.pipeline_differs(v), {}); self.assertNotIn("pipeline_settings", F.get(k))
        self.assertEqual(F.PIPELINE_DEFAULTS, {"canonical_model_anchor": False, "exclusion_reason_rule": "single_text", "neg_pool_rule": "all_non_nodes", "neg_floor": "seed_draw", "neg_floor_seeds": 200,
                                               "length_reference_min_aa": 0, "long_model_tree_input": "keep"})
        v, src = F.pipeline_settings(F.get("NLR"))
        self.assertEqual(v, {"canonical_model_anchor": True, "exclusion_reason_rule": "named_per_rule", "neg_pool_rule": "pfam_annotated_no_shared_domain", "neg_floor": "median_over_seeds", "neg_floor_seeds": 200,
                             "length_reference_min_aa": 100, "long_model_tree_input": "keep"})
        self.assertTrue(all(s == "definition file (pipeline_settings)" for s in src.values()))
        planted = {"id": "PLT", "status": "PROPOSAL"}; self.assertEqual(F.pipeline_settings(planted)[0], F.PIPELINE_DEFAULTS)       # 0.7.4 switched the rule on for any family that was not of record
        self.assertEqual(F.pipeline_settings({"id": "PLT", "status": "of_record", "pipeline_settings": {"canonical_model_anchor": True}})[0]["canonical_model_anchor"], True)

    def test_a_family_promoted_to_of_record_keeps_its_settings(self):
        d = nlr_definition(status="of_record"); d["subset_rules"]["haplotype_partner"]["enabled"] = False            # (a family of record cannot carry the PROPOSAL haplotype rule: unrelated to this fix)
        F.validate(d); self.assertEqual(F.pipeline_settings(d)[0], F.pipeline_settings(F.get("NLR"))[0]); self.assertEqual(F.canonical_anchor_of(dict(d, unit_labels=[]))[0], True)
        old = nlr_definition(); old.pop("pipeline_settings"); old["copy_builder"] = {"canonical_model_anchor": True}
        with self.assertRaises(F.FamilyDefinitionError) as c:
            F.validate(old)
        self.assertIn("replaced by pipeline_settings", str(c.exception))
        for bad in ({"canonical_model_anker": True}, {"neg_pool_rule": "anything"}, {"neg_floor_seeds": 0}, {"length_reference_min_aa": "many"}, {"canonical_model_anchor": "maybe"}):
            with self.assertRaises(F.FamilyDefinitionError):
                F.validate(nlr_definition(pipeline_settings=bad))

    def test_overrides_of_a_call_and_the_comparison_run_refusal(self):
        ov = F.pipeline_overrides(["neg_pool_rule=all_non_nodes", "neg_floor=seed_draw", "length_reference_min_aa=0"], "off")
        self.assertEqual(ov, {"neg_pool_rule": "all_non_nodes", "neg_floor": "seed_draw", "length_reference_min_aa": 0, "canonical_model_anchor": False})
        v, src = F.pipeline_settings(F.get("NLR"), ov); self.assertEqual(v["canonical_model_anchor"], False); self.assertEqual(src["neg_floor"], "given to the call"); self.assertEqual(v["exclusion_reason_rule"], "named_per_rule")
        with self.assertRaises(F.FamilyDefinitionError):
            F.pipeline_overrides(["neg_floor"])
        with tempfile.TemporaryDirectory() as t:
            fam_dir = os.path.join(t, "family"); other = os.path.join(t, "other")
            with contextlib.redirect_stderr(io.StringIO()) as err, self.assertRaises(SystemExit) as c:
                F.refuse_comparison_run_into_family_folder(F.get("TRIM"), F.pipeline_settings(F.get("TRIM"), {"canonical_model_anchor": "on"})[0], fam_dir, fam_dir, "test step")
            self.assertEqual(c.exception.code, 2); self.assertIn("comparison run", err.getvalue()); self.assertIn("canonical_model_anchor = True, definition False", err.getvalue())
            self.assertEqual(F.refuse_comparison_run_into_family_folder(F.get("TRIM"), F.pipeline_settings(F.get("TRIM"), {"canonical_model_anchor": "on"})[0], other, fam_dir, "test step"), {"canonical_model_anchor": (True, False)})
            self.assertEqual(F.refuse_comparison_run_into_family_folder(F.get("NLR"), F.pipeline_settings(F.get("NLR"))[0], fam_dir, fam_dir, "test step"), {})       # the settings of the definition: the family folder is its place
            with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):                                # NLR with the rule OFF is the comparison run now
                F.refuse_comparison_run_into_family_folder(F.get("NLR"), F.pipeline_settings(F.get("NLR"), {"canonical_model_anchor": "off"})[0], fam_dir, fam_dir, "test step")

    def test_switch_report_has_one_row_per_setting(self):
        r = {x["switch"]: x for x in F.resolve_switches(F.get("NLR"))["report"]}
        for k in ("copy_builder:canonical_model_anchor", "pipeline:exclusion_reason_rule", "pipeline:neg_pool_rule", "pipeline:neg_floor", "pipeline:neg_floor_seeds", "pipeline:length_reference_min_aa", "pipeline:long_model_tree_input"):
            self.assertIn(k, r); self.assertTrue(r[k]["is_default"])
        self.assertEqual((r["pipeline:neg_pool_rule"]["value"], r["pipeline:neg_floor"]["value"], r["pipeline:length_reference_min_aa"]["value"]), ("pfam_annotated_no_shared_domain", "median_over_seeds", 100))
        sw = F.resolve_switches(F.get("NLR"), pipeline={"neg_pool_rule": "all_non_nodes"}); x = [y for y in sw["report"] if y["switch"] == "pipeline:neg_pool_rule"][0]
        self.assertEqual((x["value"], x["is_default"]), ("all_non_nodes", False)); self.assertIn("NOT the setting of the definition file", x["status"]); self.assertEqual(sw["pipeline"]["neg_pool_rule"], "all_non_nodes")

    def folder(self, root, name, fams):
        d = os.path.join(root, name); os.makedirs(d)
        for fam, ps in fams.items():
            _w(os.path.join(d, f"B4_copies_{fam}.tsv"), "copy_id\tgroup_kind\tassignment_state\nGar:x\thog\tassigned_root_stable_group\n")
            info = dict(gfcgraph_version="0.7.5", root_set="every_loss_aware_root", residual_scope="core_roots_all_configs")
            if ps is not None:
                info["pipeline_settings"] = ps
            _w(os.path.join(d, f"B4_run_info_{fam}.json"), json.dumps(info))
        return d

    def test_runcheck_two_runs_with_different_settings_are_never_compatible(self):
        on = dict(F.PIPELINE_DEFAULTS, canonical_model_anchor=True)
        with tempfile.TemporaryDirectory() as t:
            rec = self.folder(t, "REC", {"TRIM": None, "CTL": None}); off = self.folder(t, "OFF", {"TRIM": dict(F.PIPELINE_DEFAULTS)}); swon = self.folder(t, "ON", {"TRIM": on}); swon2 = self.folder(t, "ON2", {"CTL": on})
            mixed = self.folder(t, "MIXED", {"TRIM": None, "CTL": on})
            self.assertEqual(sorted(G.assert_run_compatible(rec, same_as=[off])), ["CTL", "TRIM"])            # an absent key = the settings of 0.7.3
            self.assertEqual(list(G.assert_run_compatible(swon, same_as=[swon2])), ["TRIM"])                   # the same settings, both on
            for a, b in ((rec, swon), (swon, rec), (off, swon2)):
                for eq in (False, True):
                    with self.assertRaises(G.RunIncompatible) as c:
                        G.assert_run_compatible(a, same_as=[b], accept_equivalent=eq)
                    self.assertIn("pipeline_state differs", str(c.exception)); self.assertIn("canonical_model_anchor=True", str(c.exception))
            with self.assertRaises(G.RunIncompatible):
                G.assert_run_compatible(mixed)
            self.assertIn("canonical_model_anchor=False", G.assert_run_compatible(rec)["TRIM"]["pipeline_state"])
        self.assertEqual({k: v for k, v in F.PIPELINE_DEFAULTS.items() if k != "neg_floor_seeds"}, RC.LEGACY_PIPELINE_SETTINGS)       # one definition of 'the settings of 0.7.3' in both modules
        self.assertEqual(RC.EQUIVALENT, (("0.7.1", "0.7.2", "0.7.3", "0.7.4", "0.7.5"),))

    def test_b4_takes_the_settings_and_writes_them_into_its_run_info(self):
        import inspect, b4_rebuilt_trees as B4R, b2_family_repertoire as B2
        s = inspect.getsource(B4R.run_family); self.assertIn("pipeline=pipeline", s); self.assertIn('info["pipeline_settings"] = dict(PS)', s); self.assertIn("pipeline_differs(PS)", s)
        self.assertIn("pipeline", inspect.signature(B2.run_family).parameters); self.assertIn("pipeline", inspect.signature(B2.build_family).parameters)
        self.assertNotIn('"status"] != "of_record" or CANON', inspect.getsource(B2.run_family).split("NAMED =")[1].split("\n")[0])         # the wording rule no longer reads the status


def _proteins(n, seed, lo=120, hi=260):
    rng = random.Random(seed); aa = "ACDEFGHIKLMNPQRSTVWY"
    return {f"P{seed}_{i:03d}": "".join(rng.choice(aa) for _ in range(rng.randint(lo, hi))) for i in range(n)}


class TestNegPool(unittest.TestCase):
    def test_pool_rules(self):
        cand = {"a": "M" * 150, "b": "M" * 150, "c": "M" * 150, "d": "M" * 150, "node": "M" * 150, "short": "M" * 99, "long": "M" * 1501}
        pf = {"a": {"PF00001"}, "b": {"PF00096", "PF00002"}, "c": set(), "node": {"PF00096"}}                # d: no row at all
        pool, info = NP.neg_pool(cand, {"node"}, "all_non_nodes"); self.assertEqual(pool, ["a", "b", "c", "d"]); self.assertEqual(info["pool_proteins"], 4)
        pool, info = NP.neg_pool(cand, {"node"}, "pfam_annotated_no_shared_domain", pf, {"PF00096", "PF05729"})
        self.assertEqual(pool, ["a"])                                                                         # b shares the zinc-finger accession with a node; c and d carry no Pfam hit
        self.assertEqual((info["pool_proteins"], info["left_out_no_pfam_hit"], info["left_out_shares_a_pfam_accession_with_a_node"], info["non_node_proteins_in_the_length_window"]), (1, 2, 1, 4))
        with self.assertRaises(ValueError):
            NP.neg_pool(cand, {"node"}, "pfam_annotated_no_shared_domain")
        with self.assertRaises(ValueError):
            NP.neg_pool(cand, {"node"}, "any")

    def test_the_draw_is_the_seeded_draw_of_b5(self):
        pool = [f"x{i:03d}" for i in range(50)]; self.assertEqual(NP.draw(list(reversed(pool)), 10, 20261129), random.Random(20261129).sample(pool, 10)); self.assertEqual(NP.draw(pool, 60, 1), pool)

    def test_floor_over_seeds_equals_the_floor_of_the_network_code_for_each_draw_and_the_median_is_used(self):
        import b2_family_repertoire as B2
        if B2.L07 not in sys.path:
            sys.path.insert(0, B2.L07)
        import aamultik
        real = _proteins(14, 1); pool = _proteins(40, 2); rng = random.Random(5); k0 = sorted(real)[0]
        pool["P2_000"] = real[k0][:100] + pool["P2_000"][:60]                                        # one pool protein related to a real one: the draw that holds it has a higher floor
        has = lambda s: "P2_000" in NP.draw(pool, 8, s)                                              # five draws without the related protein, two with it: the median is a draw without it
        seeds = [s for s in range(1, 300) if not has(s)][:5] + [s for s in range(1, 300) if has(s)][:2]; self.assertEqual(len(seeds), 7); fl = NP.floors_over_seeds(real, pool, seeds, n_neg=8, quantile=0.99, aamultik=aamultik)
        self.assertEqual(sorted(fl), sorted(aamultik.SETTINGS["ks"]))
        for i, s in enumerate(seeds):
            neg = {"NEG|" + x: pool[x] for x in NP.draw(pool, 8, s)}; sim = O.kmer_similarity(real, neg, aamultik=aamultik); ref = O.null_floors(sim)
            for k in fl:
                self.assertAlmostEqual(fl[k][i], ref[k], places=6, msg=f"seed {s} k {k}")
        pk = O.OGNET_SETTINGS["primary_k"]; d = NP.summarize(fl[pk]); self.assertEqual(d["n"], 7); self.assertLessEqual(d["min"], d["median"]); self.assertLessEqual(d["median"], d["max"])
        self.assertGreater(d["max"], d["median"])                                                     # the related pool protein is in some draws only: one draw is not the floor
        import inspect
        self.assertIn("floor=None", str(inspect.signature(O.build_network))); src = inspect.getsource(O.build_network)
        self.assertIn("N.floor_of_the_draw = null_floors(sim, S)", src); self.assertIn("if floor else dict(N.floor_of_the_draw)", src)


class TestReferenceMedian(unittest.TestCase):
    def rows(self, lengths):
        return [dict(seq_id=f"s{i}", copy_id=f"Gar:c{i}", species="Clarias_gariepinus", catalogue=True, sequence=("ACDEFGHIKL" * 200)[:n], excluded=False, copy_class="annotated protein-coding", flags=[],
                     domains=None, membership_state="supported", duplicate_of="", isoform_of="") for i, n in enumerate(lengths)]

    def test_reference_without_short_models_is_an_optional_rule(self):
        base = [800, 820, 860, 900, 950, 1500]; short = [15, 30, 71]
        self.assertEqual(E.reference_median(self.rows(base)), (880.0, 6, 0)); self.assertEqual(E.reference_median(self.rows(base + short)), (820, 9, 0))          # the reference moves when short models enter
        self.assertEqual(E.reference_median(self.rows(base + short), 100), (880.0, 6, 3))                                                                           # and does not with the rule
        el0, med0, R0 = E.tree_eligibility(self.rows(base + short)); self.assertEqual(med0, 820); self.assertNotIn("reference_min_length_aa", R0)
        el1, med1, R1 = E.tree_eligibility(self.rows(base + short), rules={"reference_min_length_aa": 100}); self.assertEqual((med1, R1["reference_min_length_aa"]), (880.0, 100))
        out0 = {r["seq_id"] for r in el0 if any(w.startswith("length outlier") for w in r["reasons"])}; out1 = {r["seq_id"] for r in el1 if any(w.startswith("length outlier") for w in r["reasons"])}
        self.assertEqual((out0, out1), ({"s5"}, set()))                                                 # 1,500 > 1.8 x 820 = 1,476 but < 1.8 x 880 = 1,584: without the rule the 1,500-residue model is an outlier only because fragments entered
        self.assertEqual(E.reference_median([], 100), (None, 0, 0))


class TestStage2FollowUps(unittest.TestCase):
    def test_empty_13_taxon_cell_gives_an_explicit_skipped_label(self):
        with tempfile.TemporaryDirectory() as root:
            sub, ids = plant_subsets(root); p = os.path.join(sub, "NLR_subsets.tsv"); _w(p, _rb(p).decode("utf-8").replace(F.FEWER_13, "")); before = listing(root)
            r = stage2(root, "plan", "--dry-run", "--family", "NLR"); lines = {l.split("\t")[0]: l.split("\t") for l in r.stdout.splitlines() if l.startswith("NLR_S")}
            self.assertEqual(r.returncode, 0, r.stderr[-600:]); self.assertIn("NLR_S04_13taxa_T1", lines); self.assertIn("skip: no 13-taxon file named: no 13-taxon tree", lines["NLR_S04_13taxa_T1"][-1]); self.assertEqual(listing(root), before)

    def plant_state(self, root, sub, jobs):
        tag = F.get("NLR")["outputs"]["state_tag"]; res = os.path.join(root, "RESULTS"); os.makedirs(res, exist_ok=True); _w(os.path.join(res, f"STAGE2_STATE_{tag}.json"), json.dumps({"jobs": jobs})); return res, tag

    def test_stage_b4_writes_a_marker_beside_a_reused_tree(self):
        with tempfile.TemporaryDirectory() as root:
            sub, ids = plant_subsets(root); job = "NLR_S02_17taxa_T1"; wd = os.path.join(root, "stage2", job); os.makedirs(wd); P = os.path.join(wd, job); faa = os.path.join(sub, "NLR_S02_T1_17taxa.faa")
            nwk = f"(({ids[0]}:0.1,{ids[1]}:0.1)85/97:0.1,({ids[2]}:0.1,{ids[3]}:0.1)90/99:0.1,{ids[4]}:0.1);\n"
            for ext in (".treefile", ".contree"):
                _w(P + ext, nwk)
            _w(P + ".iqtree", "IQ-TREE planted\nInput data: 5 sequences with 70 amino-acid sites\nBest-fit model according to BIC: LG+G4\nLog-likelihood of the tree: -100.0\nTotal wall-clock time used: 1.0 sec\n")
            self.plant_state(root, sub, {job: dict(job=job, fam="NLR", sid="NLR_S02", scope="17", tier="T1", faa="NLR_S02_T1_17taxa.faa", faa_path=faa, guide="sl", where="local", n_seq=5, proj_local_min=0.1),
                                         "NLR_S02_13taxa_T1": dict(job="NLR_S02_13taxa_T1", fam="NLR", sid="NLR_S02", scope="13", tier="T1", faa="NLR_S02_T1_17taxa.faa", faa_path=faa, guide="sl", skip=F.REUSE_NOTE, reuse_of=job)})
            r = stage2(root, "stage-b4", "--family", "NLR"); self.assertEqual(r.returncode, 0, r.stderr[-800:])
            mk = os.path.join(root, "b4_trees_13taxa", "NLR_S02_13taxa_T1.REUSED_17taxon_tree.json"); self.assertTrue(os.path.isfile(mk)); d = json.loads(_rb(mk).decode("utf-8"))
            self.assertEqual((d["label"], d["reuse_of"], d["note"]), ("NLR_S02_13taxa_T1", job, F.REUSE_NOTE)); self.assertEqual(sorted(d["files_md5"]), ["NLR_S02_13taxa_T1.contree", "NLR_S02_13taxa_T1.treefile"])
            self.assertFalse([x for x in os.listdir(os.path.join(root, "b4_trees")) if x.endswith(".json")])               # no marker in the 17-taxon folder

    def test_blocks_table_carries_reuse_of_only_when_a_label_reuses_an_alignment(self):
        with tempfile.TemporaryDirectory() as t:
            aln = os.path.join(t, "a.trim.faa"); _w(aln, ">L000001\nMKTAYIAKQR\n>L000002\nMKTAY-----\n"); lm = [dict(subset_id="S1", leaf_id="L000001", seq_id="p1", copy_id="Gar:x", species="sp", tier="A")]
            p, n, miss = BL.family_table("FAM", [("S1_17taxa_T1", "S1", aln), ("S1_13taxa_T1", "S1", aln, "S1_17taxa_T1")], lm, os.path.join(t, "with.tsv")); rows = list(F._rows(p))
            self.assertEqual(n, 4); self.assertEqual(sorted({(r["job"], r["reuse_of"]) for r in rows}), [("S1_13taxa_T1", "S1_17taxa_T1"), ("S1_17taxa_T1", "")])
            p2, n2, miss2 = BL.family_table("FAM", [("S1_17taxa_T1", "S1", aln)], lm, os.path.join(t, "without.tsv")); self.assertNotIn("reuse_of", list(F._rows(p2))[0])      # the table of a family without such a label keeps its columns

    def test_plan_drops_leftover_skip_and_reuse_keys_and_names_jobs_that_are_no_longer_wanted(self):
        with tempfile.TemporaryDirectory() as root:
            sub, ids = plant_subsets(root); faa = lambda n: os.path.join(sub, n)
            jobs = {"NLR_S01_13taxa_T1": dict(job="NLR_S01_13taxa_T1", fam="NLR", sid="NLR_S01", scope="13", tier="T1", faa="NLR_S01_T1_17taxa.faa", faa_path=faa("NLR_S01_T1_17taxa.faa"), guide="sl", skip=F.REUSE_NOTE, reuse_of="NLR_S01_17taxa_T1"),
                    "NLR_S99_17taxa_T1": dict(job="NLR_S99_17taxa_T1", fam="NLR", sid="NLR_S99", scope="17", tier="T1", faa="gone.faa", faa_path=faa("gone.faa"), guide="sl", where="local", n_seq=9, proj_local_min=1.0)}
            res, tag = self.plant_state(root, sub, jobs)
            for j in ("NLR_S01_17taxa_T1", "NLR_S01_13taxa_T1", "NLR_S02_17taxa_T1", "NLR_S04_17taxa_T1"):             # prepared jobs: plan reads the stored preparation and starts no alignment
                d = os.path.join(root, "stage2", j); os.makedirs(d); _w(os.path.join(d, j + ".prepare.json"), json.dumps(dict(n_input=6, cols_kept=70, aln_columns=70, n_would_drop_build2_rule=0)))
            r = stage2(root, "plan", "--family", "NLR", "--overwrite"); self.assertEqual(r.returncode, 0, (r.stdout + r.stderr)[-900:])
            st = json.loads(_rb(os.path.join(res, f"STAGE2_STATE_{tag}.json")).decode("utf-8"))["jobs"]; J = st["NLR_S01_13taxa_T1"]
            self.assertNotIn("skip", J); self.assertNotIn("reuse_of", J); self.assertEqual((J["faa"], J["where"]), ("NLR_S01_T1_13taxa.faa", "local"))        # it has an input of its own now and is a job again
            self.assertEqual(st["NLR_S02_13taxa_T1"]["reuse_of"], "NLR_S02_17taxa_T1"); self.assertIn("leftover key(s) of an earlier plan removed: skip, reuse_of", r.stdout)
            self.assertIn("WARNING: 1 job(s) of the state file are not jobs of the current subset table", r.stdout); self.assertIn("NLR_S99_17taxa_T1", st)
            plan = list(F._rows(os.path.join(res, f"STAGE2_PLAN_{tag}.tsv"))); self.assertEqual({x["job"]: x["skip"] for x in plan}["NLR_S01_13taxa_T1"], "")


if __name__ == "__main__":
    unittest.main()

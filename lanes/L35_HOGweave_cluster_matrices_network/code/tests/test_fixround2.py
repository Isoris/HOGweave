"""Fixture tests of fix round 2 (2026-12-01, after the second verifier): one test class per fix, W06 / W08 / W10 / W12 / W14 /
W07 + W03 + W11 / provisional-reads-as-supported (W05, W13). Synthetic inputs and temporary folders only, except the checks
marked REAL (read-only on project tables; one copies six small tables of a test run into a temporary folder).

    python -B -m unittest tests.test_fixround2 -v
"""
import json, os, shutil, sys, tempfile, unittest
sys.dont_write_bytecode = True
CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, CODE)
from hogweave import VERSION, core as C, gfc09 as G9, graphlayer as GL, selfcheck as SC, universe as U
from tests.test_core import m
from tests.test_fixround import run_folder, NEW
import run_hogweave as RH, run_gfc09 as RG

RUNS = U.B4_ROOT
D = GL.deps()
RECORD = os.path.join(RUNS, "L14_RECORD_T1_17taxa_gfc071_2026-12-01"); SMOKE = os.path.join(RUNS, "TEST_SMOKE_L08fixround_2026-12-01")


class W06_NetworkEdgeClass(unittest.TestCase):
    def test_three_classes_and_counts(self):
        self.assertEqual(C.shared_edge_class(["hog", "singleton"]), ("shared group", 0, 2, 0))
        self.assertEqual(C.shared_edge_class(["residual", "residual"]), ("shared residual group only", 2, 0, 0))
        self.assertEqual(C.shared_edge_class(["hog", "residual"]), ("mixed", 1, 1, 0))
        self.assertEqual(C.shared_edge_class(["", "unknown"]), ("shared group of unknown kind only", 0, 0, 2))      # an empty kind is unknown, never 'shared group'
        self.assertEqual(C.shared_edge_class([])[0], "")

    def test_planted_edges_named_and_marked(self):
        ms, want = SC.network_plant(); gk = C.locus_group_kinds(ms, "HOG")
        for (a, b), (cls, n, nres, nnot) in want.items():
            e = C.shared_edge(gk.get(a, {}), gk.get(b, {}))
            self.assertEqual((e["edge_class"], e["n_shared"], e["n_shared_residual"], e["n_shared_not_residual"]), (cls, n, nres, nnot), (a, b))
            self.assertEqual(e["n_shared"], e["n_shared_residual"] + e["n_shared_not_residual"] + e["n_shared_unknown_kind"])
        e = C.shared_edge(gk["B"], gk["B'"])
        self.assertEqual(e["shared_groups"], ["R1 (residual)"]); self.assertEqual(e["shared_residual_groups"], ["R1"])      # the shared group is NAMED with its kind
        self.assertIn("NOT one shared ancestral gene", e["state"]); self.assertNotEqual(e["edge_class"], "shared group")     # a residual-only edge never reads as one shared ancestral gene
        self.assertNotIn("residual", C.shared_edge(gk["A"], gk["A'"])["state"].replace("no shared group is residual", ""))
        self.assertTrue(SC.check_network()["ok"])


class W08_RecordGate(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(); self.never = D.FC.NEVER_OF_RECORD

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def info(self, d, **kw):
        json.dump(dict({"gfcgraph_version": "0.7.1", "seconds": 1.5}, **kw), open(os.path.join(d, "B4_run_info_TRIM.json"), "w"))

    def test_recorded_run_name_must_equal_the_folder(self):
        d = run_folder(self.tmp, "B4_RUN_x", NEW); self.info(d, run_name="B4_RUN_x", intended_label="RECORD")
        self.assertEqual(U.record_gate(d, ["TRIM"], self.never), [])
        self.info(d, run_name="TEST_SMOKE_something")
        self.assertTrue(any("renamed or copied folder" in w for w in U.record_gate(d, ["TRIM"], self.never)))
        self.info(d, run_name="B4_RUN_x", intended_label="TEST")
        self.assertTrue(any("intended label 'TEST'" in w for w in U.record_gate(d, ["TRIM"], self.never)))

    def test_renamed_copy_of_a_test_folder_is_refused_and_a_separate_run_passes(self):
        t = run_folder(self.tmp, "TEST_SMOKE_new_schema", NEW, version="0.7.1"); self.info(t, seconds=347.9)
        c = os.path.join(self.tmp, "L14_RUN_copied_from_TEST_SMOKE"); shutil.copytree(t, c)                       # the verifier's case: new schema, new version, harmless name
        why = U.record_gate(c, ["TRIM"], self.never)
        self.assertEqual(len(why), 1); self.assertIn("byte-identical", why[0]); self.assertIn("TEST_SMOKE_new_schema", why[0])
        r = run_folder(self.tmp, "L14_RUN_separate", NEW, version="0.7.1"); self.info(r, seconds=328.5)             # same tables, its own run info: a separate run
        self.assertEqual(U.record_gate(r, ["TRIM"], self.never), [])

    def test_missing_field_is_stated_not_guessed(self):
        d = run_folder(self.tmp, "B4_RUN_y", NEW, version="0.7.1"); idn = U.run_identity(d, "TRIM")
        self.assertEqual((idn["recorded_run_name"], idn["recorded_label"], idn["gfcgraph_version"], idn["folder_name"]), ("", "", "0.7.1", "B4_RUN_y"))
        self.assertEqual(len(idn["table_md5"]), 32); self.assertIn("{missing provenance field}", U.PROVENANCE_GAP)
        h = RH.header(dict(label="RECORD", family="TRIM", run_dir=d, table_md5="x", made="t", level="N12", fallbacks=[], columns_read=[], identity=idn))
        self.assertEqual(sum("{missing provenance field}" in x for x in h), 1)                                      # every RECORD header states the gap
        self.assertFalse(any("provenance" in x for x in RH.header(dict(label="CHECK", family="TRIM", run_dir=d, table_md5="x", made="t", level="N12", fallbacks=["f"], identity=idn))))

    @unittest.skipUnless(os.path.isdir(RECORD) and os.path.isdir(SMOKE), "run-of-record or test folder of the tree lane not present")
    def test_REAL_record_passes_and_a_renamed_copy_of_the_test_run_is_refused(self):
        self.assertEqual(U.record_gate(RECORD, ["TRIM", "CTL"], self.never), [])
        c = os.path.join(self.tmp, "L14_RUN_copied_from_TEST_SMOKE_fixround"); os.makedirs(c)
        for fam in ("TRIM", "CTL"):
            for f in (f"B4_end_to_end_{fam}.tsv", f"B4_copy_states_{fam}.tsv", f"B4_run_info_{fam}.json"):
                shutil.copy2(os.path.join(SMOKE, f), os.path.join(c, f))
        why = U.record_gate(c, ["TRIM", "CTL"], self.never)
        self.assertEqual(len(why), 2); self.assertTrue(all("byte-identical" in w and "TEST_SMOKE_L08fixround_2026-12-01" in w for w in why), why)
        # the tables of the record and of that test run are byte-identical: the table md5 alone cannot tell them apart (the remaining gap)
        self.assertEqual(U.run_identity(c, "TRIM")["table_md5"], U.run_identity(RECORD, "TRIM")["table_md5"])
        self.assertNotEqual(U.run_identity(c, "TRIM")["run_info_md5"], U.run_identity(RECORD, "TRIM")["run_info_md5"])


class W10_CheckKinds(unittest.TestCase):
    def test_four_kinds_and_planted_checks_pass(self):
        self.assertEqual(RH.CHECK_KINDS, ("by construction", "two counts of the same data", "partition invariant", "external known answer"))
        pc = SC.planted_checks(); self.assertEqual(len(pc), 4); self.assertTrue(all(c["ok"] for c in pc), [c for c in pc if not c["ok"]])
        self.assertEqual([c["check"].split(":")[0] for c in pc], ["PLANTED T = M + U + D + R", "PLANTED GFC-09", "PLANTED species-only classes", "PLANTED network"])

    def test_planted_checks_can_fail(self):
        """a known-answer check is worth something only if a wrong rule fails it: three wrong rules are put in, one at a time"""
        old = C.candidates
        try:
            C.candidates = lambda pool, ogs, level, with_tree_type=True: {t: set() for t in C.CAND_TYPES}             # wrong rule 1: nothing is ever a candidate
            self.assertFalse(SC.check_species_only()["ok"])
        finally:
            C.candidates = old
        oldb = G9.bucket
        try:
            G9.bucket = lambda x: "M" if x["locus_kind"] == "cluster" else "D"                                         # wrong rule 2: every cluster copy counted as matched
            self.assertFalse(SC.check_gfc09()["ok"])
        finally:
            G9.bucket = oldb
        olde = C.shared_edge_class
        try:
            C.shared_edge_class = lambda kinds: ("shared group" if kinds else "", 0, len(kinds), 0)                    # wrong rule 3: residual kinds ignored (the state before this fix)
            self.assertFalse(SC.check_network()["ok"])
        finally:
            C.shared_edge_class = olde
        self.assertTrue(all(c["ok"] for c in SC.planted_checks()))


class W12_Headers(unittest.TestCase):
    def test_overlap_and_largest_cluster_only_records(self):
        mk = lambda unit, hap, gene, state, kind="cluster", comp="CM": dict(copy_id=f"{unit}|{hap}|{gene}", gene=gene, unit=unit, hap=hap, state=state, annotated=state in RG.R.ANNOT_STATES,
                                                                            locus_kind=kind, r5_state="matched" if comp else "unresolved", component=comp)
        ms = [mk("U1", "Gar", "g1", "intact"), mk("U2", "Gar", "g1", "intact", kind="single", comp=""), mk("U1", "Gar", "g2", "intact"), mk("U1", "Mac", "g3", "intact"),
              mk("U1", "Gar", "p1", "pseudogene_record"), mk("U1", "Gar", "p2", "pseudogene_record", comp=""), mk("U1", "Mac", "c1", "unannot_candidate")]
        ov, rows, rec = RG.overlap_and_records(ms); q = {r["quantity"]: (r["Gar"], r["Mac"]) for r in rows}
        self.assertEqual((ov["Gar"]["rows"], ov["Gar"]["distinct"], ov["Gar"]["multi"]), (3, 2, 1)); self.assertEqual((ov["Mac"]["rows"], ov["Mac"]["distinct"], ov["Mac"]["multi"]), (1, 1, 0))
        self.assertEqual(ov["per_unit"][("U1", "Gar")], 1); self.assertEqual(ov["per_unit"][("U2", "Gar")], 1)
        self.assertEqual(q["T: gene x family-unit rows (sum of the unit rows of the R1 table)"], (3, 1)); self.assertEqual(q["T: distinct annotated genes"], (2, 1))
        self.assertEqual(q["distinct annotated genes with more than one category across units"], (1, 0))                 # g1 is M in U1 and D in U2
        self.assertEqual((rec["Gar"]["pseudogene_record"]["M"], rec["Gar"]["pseudogene_record"]["R"], rec["Gar"]["pseudogene_record"]["D"]), (1, 1, 0))
        self.assertEqual(q["records outside T, state unannot_candidate: category M"], (0, 1))

    def test_REAL_legacy_distinct_genes_and_overlap(self):
        ov, rows, rec = RG.overlap_and_records(RG.legacy_members({}))
        self.assertEqual({h: (ov[h]["rows"], ov[h]["distinct"], ov[h]["multi"]) for h in C.HAPS}, {"Gar": (3856, 3448, 394), "Mac": (3662, 3284, 369)})
        self.assertEqual({h: {s: (rec[h][s]["M"], rec[h][s]["R"], rec[h][s]["D"]) for s in rec[h]} for h in C.HAPS},
                         {"Gar": {"pseudogene_record": (120, 7, 0), "unannot_candidate": (116, 13, 0)}, "Mac": {"pseudogene_record": (85, 31, 0), "unannot_candidate": (277, 97, 0)}})

    def test_one_sign_convention_and_both_column_sets(self):
        h = RH.header(dict(label="CHECK", family="TRIM", run_dir="x", table_md5="x", made="t", level="N12", fallbacks=["f"]))
        self.assertEqual(sum(x.startswith("sign convention of this lane: Gar minus Mac") for x in h), 1); self.assertFalse(any(x.startswith("delta = Mac minus Gar") for x in h))
        ms = [m("Gar", "A", "H1", comp="CM") for _ in range(5)] + [m("Mac", "A'", "H1", comp="CM") for _ in range(2)]
        a = C.tmudr(ms, "HOG")[0]
        self.assertEqual((a["dT"], a["dT_Gar_minus_Mac"], a["dM"], a["dM_Gar_minus_Mac"], a["dO_Gar_minus_Mac"]), (-3, 3, -3, 3, 0)); self.assertIn("Mac minus Gar", a["sign_of_dT_dM_dU_dD_dR_dO"])
        r = C.repertoire(ms, "HOG")[0]; self.assertEqual((r["delta_Mac_minus_Gar"], r["delta_Gar_minus_Mac"]), (-3, 3))
        g = G9.decompose([dict(x, st="intact") for x in ms], lambda x: [("F", "family")], lambda x: x["st"], lambda s: True, ("intact",), "u", "R1", "F")[0]
        self.assertEqual(g["dT"], 3); self.assertTrue(g["delta_convention"].startswith("Gar minus Mac")); self.assertTrue(G9.DELTA.startswith("Gar minus Mac"))


class W14_OccupancyStatement(unittest.TestCase):
    def test_statement_carries_called_tested_P_and_resolution(self):
        ms = [m("Gar", f"L{i}", f"H{i}", subset_id="S1") for i in range(4) for _ in range(3)] + [m("Mac", "M1", "H0", subset_id="S1"), m("Mac", "M1", "H0", subset_id="S1")]
        a = C.occupancy_shuffle_null(ms, draws=199, seed=5)[0]
        self.assertEqual((a["observed_called"], a["observed_tested"], a["P_resolution"]), (0, 5, 0.005)); self.assertLessEqual(a["P_low"], C.OCC_ALPHA)
        self.assertIn("fewer rows than the label shuffle", a["reading_PROPOSAL"])
        for x in ("0 of 5 tested", "permutation P_low", "resolution 1 / 200 = 0.005", "199 draws"):
            self.assertIn(x, a["statement"])

    def test_reading_when_the_shuffle_gives_the_same(self):
        ms = [m("Gar", "L1", f"H{i}", subset_id="S1") for i in range(4) for _ in range(2)]                             # one cluster locus only: a shuffle can never spread a group
        a = C.occupancy_shuffle_null(ms, draws=50, seed=1)[0]
        self.assertEqual((a["observed_called"], a["null_median_called"], a["P_low"]), (0, 0, 1.0)); self.assertIn("does not differ from the label shuffle", a["reading_PROPOSAL"])
        self.assertIn("does not differ", C.occupancy_reading(0, 15, 0.2139, 200)); self.assertIn("fewer rows", C.occupancy_reading(0, 12, 0.005, 200))      # the two record cases (CTL, TRIM)
        self.assertIn("not testable", C.occupancy_reading(0, 0, 1.0, 200))


class W07_W03_W11_Latent(unittest.TestCase):
    def test_P6_grouped_copy_with_an_empty_kind_is_a_candidate(self):
        ms, want = SC.species_only_plants()["P6 same-orthogroup copy in a group with an EMPTY kind"]
        self.assertEqual([x["hog_kind"] for x in ms if x["hog"] == "X1"], [""])
        r = {x["group"]: x for x in C.repertoire(ms, "HOG")}["H1"]
        self.assertEqual((r["species_only_class"], r["species_only_class_counterpart_loci"], r["cand_residual_or_unknown_kind_group_same_OG_at_counterpart_loci"]), ("observed_only_with_unresolved_candidate",) * 2 + (1,))
        sp = {x["group"]: x for x in C.shared_private(ms, "HOG")}["H1"]; self.assertEqual(sp["observed_only_class"], "observed_only_with_unresolved_candidate")
        self.assertTrue(SC.check_species_only()["ok"])

    def test_empty_kind_is_set_apart_in_the_occupancy_shuffle(self):
        ms = [m("Gar", "L1", "X1", hog_kind=""), m("Gar", "L2", "X1", hog_kind="")]; ms[0]["hog_kind"] = ms[1]["hog_kind"] = ""
        self.assertEqual(C.occupancy_shuffle_null(ms, draws=5)[0]["observed_tested"], 0)                              # a group without a recorded kind is not counted as a tree group

    def test_copy_class_outside_the_declared_states_raises(self):
        a = m("Gar", "A", "H1", comp="CM") | dict(st="intact"); b = m("Gar", "A", "H1", comp="CM") | dict(st="a_new_copy_class")
        with self.assertRaisesRegex(ValueError, "not one of the declared states"):
            G9.decompose([a, b], lambda x: [("F", "family")], lambda x: x["st"], lambda s: True, ("intact", "disrupted"), "u", "R1", "F")
        self.assertEqual(G9.decompose([a], lambda x: [("F", "family")], lambda x: x["st"], lambda s: True, ("intact", "disrupted"), "u", "R1", "F")[0]["Gar_T"], 1)


class Provisional_ReadsAsSupported(unittest.TestCase):
    def test_only_candidates_lack_an_orthogroup_and_the_narrow_class(self):
        P = SC.species_only_plants()
        r4 = {x["group"]: x for x in C.repertoire(P["P4 copy without an orthogroup"][0], "HOG")}["H1"]
        self.assertEqual((r4["species_only_class_counterpart_loci"], r4["only_candidates_lack_an_orthogroup_counterpart_loci"], r4["species_only_class_same_OG_candidates_only_counterpart_loci"]),
                         ("observed_only_with_unresolved_candidate", True, "observed_only_no_candidate"))
        r2 = {x["group"]: x for x in C.repertoire(P["P2 same-orthogroup copy in a residual group"][0], "HOG")}["H1"]
        self.assertEqual((r2["only_candidates_lack_an_orthogroup_counterpart_loci"], r2["species_only_class_same_OG_candidates_only_counterpart_loci"]), (False, "observed_only_with_unresolved_candidate"))

    def test_tally_under_two_candidate_definitions(self):
        ms = ([m("Gar", "A", "H1", comp="CM"), m("Mac", "A'", "", comp="CM", og="")] +                                # H1: only candidate = a copy without an orthogroup
              [m("Gar", "B", "H2", comp="CN", og="OG2"), m("Mac", "B'", "R9", comp="CN", og="OG2", hog_kind="residual")] +   # H2: a same-orthogroup residual copy
              [m("Gar", "z", "H3", kind="single", og="OG3")])                                                         # H3: no counterpart locus
        t = [r for r in C.species_only_tally(C.repertoire(ms, "HOG")) if r["group_class"].startswith("groups (") and r["observed_only_in"] == "Gar"]
        cp = [r for r in t if r["candidate_scope"] == "counterpart_loci"][0]
        self.assertEqual((cp["n_species_only_groups"], cp["all_candidate_types_with_unresolved_candidate"], cp["all_candidate_types_no_candidate"], cp["all_candidate_types_unknown"]), (3, 2, 0, 1))
        self.assertEqual((cp["n_groups_whose_only_candidates_lack_an_orthogroup"], cp["same_OG_candidates_only_with_unresolved_candidate"], cp["same_OG_candidates_only_no_candidate"], cp["same_OG_candidates_only_unknown"]), (1, 1, 1, 1))
        self.assertEqual({r["candidate_scope"] for r in t}, {"other_haplotype", "counterpart_loci"})

    def test_M_and_flags_with_and_without_the_neighbour_window(self):
        """a cluster matched through the window alone: M under 'all', R under W32 only; the flags are recomputed, not copied"""
        base = [dict(m("Gar", "A", "H1", comp="CM"), st="intact") for _ in range(6)] + [dict(m("Mac", "A'", "H1", comp="CM"), st="intact") for _ in range(2)] + [dict(m("Mac", "d", "H1", kind="single"), st="intact")]
        w32 = [dict(x, r5_state="unresolved", component="") for x in base]                                             # without the window nothing is matched
        f = lambda rows: G9.add_flags(G9.decompose(rows, lambda x: [("F", "family")], lambda x: x["st"], lambda s: True, ("intact",), "u", "R1", "F"))[0]
        a, b = f(base), f(w32)
        self.assertEqual((a["Gar_M"], a["Mac_M"], a["Gar_R"], b["Gar_M"], b["Mac_M"], b["Gar_R"], b["Mac_R"]), (6, 2, 0, 0, 0, 6, 2))
        self.assertEqual(a["pattern_flags_PROPOSAL"], "difference_predominantly_within_matched_clusters"); self.assertEqual(b["pattern_flags_PROPOSAL"], "difference_predominantly_outside_matched_clusters")

    def test_version(self):
        self.assertTrue(VERSION.startswith("hogweave 0.1.1"))


if __name__ == "__main__":
    unittest.main()

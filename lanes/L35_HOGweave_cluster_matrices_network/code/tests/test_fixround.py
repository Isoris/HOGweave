"""Fixture tests of the fix round of 2026-12-01: one test (or more) per verifier finding F1-F8 and per GFC-09 addition.
Synthetic inputs and temporary folders only, except three read-only checks on project tables (marked REAL).

    python -B -m unittest tests.test_fixround -v
"""
import json, os, shutil, subprocess, sys, tempfile, unittest
sys.dont_write_bytecode = True
CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, CODE)
from hogweave import core as C, gfc09 as G9, graphlayer as GL, universe as U
from tests.test_core import m, illustration
import controls as K, regressions as R

RUNS = os.path.join(GL.WL, "L08_copy_catalogue_hog_graph", "RESULTS", "rebuilt_trees_TRIM_CTL_2026-11-29")
D = GL.deps()
NEW = "copy_id hap chrom start end strand copy_class membership_state excluded_interval tree_state group_state group original_orthogroup group_kind group_flags assignment_state assignment_cause reason_code discovery_source".split()
OLD = NEW[:13]


def run_folder(root, name, cols, version="0.7.0", states=True, fam="TRIM"):
    d = os.path.join(root, name); os.makedirs(d)
    row = dict(copy_id="Gar:a", hap="Gar", chrom="c1", start="1", end="9", strand="+", copy_class="annotated protein-coding", membership_state="supported", excluded_interval="False",
               tree_state="leaf of a subset tree", group_state="assigned", group="N12.g1", original_orthogroup="OG1", group_kind="singleton", group_flags="", assignment_state="assigned_root_stable_group",
               assignment_cause="", reason_code="", discovery_source="lifton")
    with open(os.path.join(d, f"B4_end_to_end_{fam}.tsv"), "w", encoding="utf-8") as f:
        f.write("\t".join(cols) + "\n" + "\t".join(row[c] for c in cols) + "\n")
    if states:
        shutil.copy(os.path.join(d, f"B4_end_to_end_{fam}.tsv"), os.path.join(d, f"B4_copy_states_{fam}.tsv"))
    if version is not None:
        json.dump({"gfcgraph_version": version} if version else {}, open(os.path.join(d, f"B4_run_info_{fam}.json"), "w"))
    return d


class F2_RecordGate(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(); self.never = D.FC.NEVER_OF_RECORD

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_a_complete_new_schema_folder_passes(self):
        self.assertEqual(U.record_gate(run_folder(self.tmp, "B4_RUN_OF_RECORD_x", NEW), ["TRIM"], self.never), [])

    def test_case_insensitive_name(self):
        for name in ("l14_check_t1_17taxa", "L14_CHECK_T1", "test_smoke", "b4FIX_x"):
            why = U.record_gate(run_folder(self.tmp, name, NEW), ["TRIM"], self.never)
            self.assertTrue(any("starts with" in w for w in why), (name, why))

    def test_renamed_copy_of_an_old_schema_folder(self):
        why = U.record_gate(run_folder(self.tmp, "B4_looks_final", OLD, version="", states=False), ["TRIM"], self.never)
        self.assertTrue(any("columns absent" in w for w in why)); self.assertTrue(any("gfcgraph_version" in w for w in why)); self.assertTrue(any("B4_copy_states" in w for w in why))

    def test_old_gfcgraph_version_and_missing_run_info(self):
        self.assertTrue(any("gfcgraph_version" in w for w in U.record_gate(run_folder(self.tmp, "B4_a", NEW, version="0.6.0"), ["TRIM"], self.never)))
        self.assertTrue(any("gfcgraph_version" in w for w in U.record_gate(run_folder(self.tmp, "B4_b", NEW, version=None), ["TRIM"], self.never)))
        self.assertEqual(U.record_gate(run_folder(self.tmp, "B4_c", NEW, version="0.7.1"), ["TRIM"], self.never), [])

    def test_missing_table_and_family(self):
        why = U.record_gate(run_folder(self.tmp, "B4_d", NEW), ["TRIM", "CTL"], self.never); self.assertTrue(any("CTL: B4_end_to_end_CTL.tsv not found" in w for w in why))

    def test_runner_makes_no_folder_for_a_missing_run_or_a_refused_run(self):
        out, summ = os.path.join(self.tmp, "out"), os.path.join(self.tmp, "summ")
        for run in (os.path.join(self.tmp, "B4_RECORD_does_not_exist"), os.path.join(RUNS, "l14_check_t1_17taxa_2026-12-01")):       # second = REAL check folder written in lower case
            p = subprocess.run([sys.executable, "-B", os.path.join(CODE, "run_hogweave.py"), "--run-dir", run, "--of-record", "--out", out, "--summary-out", summ], capture_output=True, text=True)
            self.assertNotEqual(p.returncode, 0); self.assertRegex(p.stderr + p.stdout, "REFUSED|STOPPED")
            self.assertFalse(os.path.exists(out)); self.assertFalse(os.path.exists(summ))
        p = subprocess.run([sys.executable, "-B", os.path.join(CODE, "run_hogweave.py"), "--run-dir", os.path.join(self.tmp, "nothing_here"), "--out", out, "--summary-out", summ], capture_output=True, text=True)
        self.assertNotEqual(p.returncode, 0); self.assertFalse(os.path.exists(out))                                               # also without --of-record: no folder, no label


class F4_ResidualList(unittest.TestCase):
    rows = [dict(copy_id=f"c{i}", group=g) for i, g in enumerate(["g1", "g1", "g1", "g2", "g2", "g3", ""])]

    def lst(self, ids, size, subset="S1"):
        return [dict(copy_id=c, subset_id=subset, residual_group_size=str(size)) for c in ids]

    def test_list_fits_when_member_sets_match(self):
        f = U.residual_list_fit(self.rows, self.lst(["c0", "c1", "c2"], 3)); self.assertTrue(f["fits"]); self.assertEqual(f["groups"], {"g1"})

    def test_one_listed_copy_without_group_is_tolerated(self):                     # e.g. a copy on an excluded interval: listed size 4, 3 in the table + 1 listed without a group
        f = U.residual_list_fit(self.rows, self.lst(["c0", "c1", "c2", "c6"], 4)); self.assertTrue(f["fits"], f["reason"])

    def test_list_does_not_fit_partial_group_or_wrong_size(self):
        self.assertFalse(U.residual_list_fit(self.rows, self.lst(["c0", "c1"], 2))["fits"])              # group g1 has a member that is not listed
        self.assertFalse(U.residual_list_fit(self.rows, self.lst(["c3", "c4"], 9))["fits"])              # sizes disagree
        self.assertFalse(U.residual_list_fit(self.rows, self.lst(["zz"], 1))["fits"])                    # no listed copy has a group here
        self.assertFalse(U.residual_list_fit(self.rows, [])["fits"])

    def test_REAL_T2_run_gets_kind_unknown_and_T1_keeps_the_list(self):
        c2, i2 = U.load_run(os.path.join(RUNS, "L14_CHECK_T2_2026-12-01"), "TRIM")
        self.assertEqual({c["hog_kind"] for c in c2 if c["hog"]}, {"unknown"}); self.assertTrue(any("GROUP KIND UNKNOWN" in f for f in i2["fallbacks"]))
        self.assertNotIn("hog", {c["hog_kind"] for c in c2})
        c1, i1 = U.load_run(os.path.join(RUNS, "L14_CHECK_T1_17taxa_2026-12-01"), "TRIM")
        self.assertEqual(sum(1 for c in c1 if c["hog_kind"] == "residual"), 140); self.assertTrue(i1["residual_list_fit"]["fits"])

    def test_unknown_kind_is_a_class_of_its_own(self):
        ms = [m("Gar", "A", "X1", hog_kind="unknown", comp="CM"), m("Mac", "A'", "X1", hog_kind="unknown", comp="CM"), m("Gar", "A", "H1", comp="CM"), m("Mac", "A'", "H1", comp="CM")]
        t = C.group_tally(C.repertoire(ms, "HOG"), ms, "HOG")
        self.assertEqual({r["group_class"]: r["n_groups"] for r in t if r["category"] == "shared: equal copy number"},
                         {"groups (hog / singleton / orthogroup)": 1, "groups of unknown kind (group kind not recorded for this run)": 1})
        self.assertEqual([r["may_contain_more_than_one_ancestral_gene"] for r in C.composition_long(ms, "HOG") if r["group"] == "X1"], ["unknown", "unknown"])
        self.assertEqual(C.group_keys(dict(hog="Z", hog_kind=""), "HOG"), [("Z", "unknown")])            # a group without a recorded kind is never 'hog'


class F1_SpeciesOnly(unittest.TestCase):
    def case(self):
        """the author's case: H3 only in Mac (3), H4 only in Gar (2), residual H2 3 / 2 of the same orthogroup at the counterpart, plus copies without a group"""
        return ([m("Gar", "A", "H4", comp="CM") for _ in range(2)] + [m("Mac", "A'", "H3", comp="CM") for _ in range(3)] +
                [m("Gar", "A", "H2", comp="CM", hog_kind="residual") for _ in range(3)] + [m("Mac", "A'", "H2", comp="CM", hog_kind="residual") for _ in range(2)] +
                [m("Gar", "A", "", comp="CM", og="", residual="unassigned_OG"), m("Gar", "A", "", comp="CM", og="OG9", residual="pending"), m("Mac", "A'", "", comp="CM", og="OG1", residual="tree_ineligible")])

    def test_author_case_reads_with_unresolved_candidate(self):
        rp = {r["group"]: r for r in C.repertoire(self.case(), "HOG")}
        h3, h4 = rp["H3"], rp["H4"]
        self.assertEqual((h3["repertoire_class"], h3["species_only_class"], h3["species_only_class_counterpart_loci"]), ("observed_only_Mac", "observed_only_with_unresolved_candidate", "observed_only_with_unresolved_candidate"))
        self.assertEqual((h3["cand_residual_or_unknown_kind_group_same_OG_at_counterpart_loci"], h3["cand_no_OG_at_counterpart_loci"], h3["cand_pending_or_not_in_tree_other_OG_at_counterpart_loci"],
                          h3["cand_ungrouped_same_OG_at_counterpart_loci"]), (3, 1, 1, 0))                 # H3 looks at Gar: 3 residual H2, 1 without orthogroup, 1 pending of another orthogroup
        self.assertEqual((h4["cand_residual_or_unknown_kind_group_same_OG_at_counterpart_loci"], h4["cand_ungrouped_same_OG_at_counterpart_loci"], h4["cand_no_OG_at_counterpart_loci"]), (2, 1, 0))
        self.assertEqual(h4["state_other_hap_rule_before_fix"], "unknown"); self.assertEqual(h3["state_other_hap_rule_before_fix"], "observed_only")      # the old rule missed the residual copies for H3
        sp = {r["group"]: r for r in C.shared_private(self.case(), "HOG")}
        self.assertEqual((sp["H3"]["observed_only_class"], sp["H3"]["n_candidates_at_counterpart_loci"]), ("observed_only_with_unresolved_candidate", 5))

    def test_no_candidate_and_unknown(self):
        ms = [m("Gar", "A", "H1", comp="CM"), m("Gar", "A", "H1", comp="CM"), m("Mac", "A'", "H9", comp="CM", og="OG2"), m("Gar", "Z", "H7", og="OG3"), m("Gar", "Z", "H7", og="OG3"), m("Gar", "Z", "H7", og="OG3")]
        rp = {r["group"]: r for r in C.repertoire(ms, "HOG")}
        self.assertEqual((rp["H1"]["species_only_class"], rp["H1"]["n_candidates_at_counterpart_loci"], rp["H1"]["n_candidates_elsewhere_in_other_hap"]), ("observed_only_no_candidate", 0, 0))
        self.assertEqual(rp["H7"]["species_only_class"], "unknown")                                  # its only locus has no matched counterpart: nothing to inspect
        self.assertEqual({r["group"]: r["observed_only_class"] for r in C.shared_private(ms, "HOG")}["H7"], "unknown")

    def test_candidate_elsewhere_counts_at_haplotype_scope_only(self):
        ms = [m("Gar", "A", "H1", comp="CM"), m("Gar", "A", "H1", comp="CM"), m("Mac", "A'", "H9", comp="CM", og="OG2"), m("Mac", "far", "", og="OG1", residual="pending", kind="single")]
        r = {x["group"]: x for x in C.repertoire(ms, "HOG")}["H1"]
        self.assertEqual((r["species_only_class"], r["species_only_class_counterpart_loci"], r["cand_ungrouped_same_OG_elsewhere"]), ("observed_only_with_unresolved_candidate", "observed_only_no_candidate", 1))

    def test_tally_three_classes_two_scopes_and_blank_n_groups(self):
        ms = self.case(); rp = C.repertoire(ms, "HOG")
        for scope in ("other_haplotype", "counterpart_loci"):
            t = C.group_tally(rp, ms, "HOG", scope); self.assertEqual({r["candidate_scope"] for r in t}, {scope})
            g = {r["category"]: r["n_groups"] for r in t if r["group_class"].startswith("groups (")}
            self.assertEqual((g["species-only: observed only in Gar: observed_only_with_unresolved_candidate"], g["species-only: observed only in Gar: observed_only_no_candidate"], g["species-only: observed only in Mac: unknown"]), (1, 0, 0))
            self.assertTrue(all(r["n_groups"] == "" for r in t if r["group_class"] == "copies without a group"))      # F7: not applicable is blank, never 0


class F3_WidenedWindow(unittest.TestCase):
    def test_sparse_lead_gives_a_relation_not_a_match(self):
        import pandas as pd, random
        rnd = random.Random(3); rows = K._genome(rnd, n_chrom=2); pos = 12_000_000
        sparse = [r for r in rows if not (r["gar_chrom"] == "G1" and pos - 305_000 < r["gar_start"] < pos + 600_000)]
        A = K._locus("LC|v|F|Gar|A", "Gar", "G1", pos); Bp = K._locus("LC|v|F|Mac|Bp", "Mac", "M1", pos + 850_000)
        ev, wins, rel = GL.oto_evidence(D, [A, Bp], pd.DataFrame(sparse)); w = [x for x in wins if x["lead_hap"] == "Gar"][0]
        self.assertTrue(w["widened"]); self.assertLess(w["n_inner_pairs"], 3); self.assertIn("window_widened: unresolved", w["state"])
        self.assertFalse([e for e in ev if "lead_Gar" in e["metric"]])                # no edge led by the sparse locus
        wr = [r for r in rel if r.get("kind") == GL.WIDENED]
        if wr:                                                                        # the widened window reached B': kept as a relation; an edge only with W32 agreement
            self.assertEqual(GL.confirm_widened([], wr), [])
            self.assertEqual(len(GL.confirm_widened([dict(locus_a=A["locus"], locus_b=Bp["locus"])], wr)), 1)
        ev2, wins2, _ = GL.oto_evidence(D, [A, K._locus("LC|v|F|Mac|Ap", "Mac", "M1", pos)], pd.DataFrame(rows))
        self.assertFalse([x for x in wins2 if x["lead_hap"] == "Gar"][0]["widened"]); self.assertTrue(ev2)      # dense neighbourhood: unchanged behaviour

    def test_verifier_planted_adjacent_cells(self):
        rows = K.adjacent_route(D, 8, gaps=(550_000, 1_500_000))
        for r in rows:
            self.assertIn(r["verdict"], ("PASS", "NOT JUDGED"), r)
        self.assertEqual({r["called"] for r in rows if r["kind"] == "NEG-"}, {0})
        self.assertTrue(all(r["verdict"] == "NOT JUDGED" for r in rows if "two_separate" in r["cell"] and "|sparse|" in r["cell"]))


class F5_Occupancy(unittest.TestCase):
    def test_testable_denominator(self):
        ms = ([m("Gar", "L1", "H1"), m("Gar", "L2", "H1")] + [m("Gar", "L1", "H2"), m("Gar", "L1", "H2")] + [m("Gar", "L1", "H3")] + [m("Gar", "L1", "R1", hog_kind="residual"), m("Gar", "L2", "R1", hog_kind="residual")])
        s = {(r["group_class"][:8], r["measure"][:37]): r for r in C.occupancy_summary(C.occupancy(ms, "HOG")) if r["hap"] == "Gar"}
        a = s[("groups (", "groups_in_more_than_one_cluster_locus")]; self.assertEqual((a["called"], a["tested"], a["n_groups"]), (1, 2, 3))      # H3 has one copy: not testable
        b = s[("residual", "groups_in_more_than_one_cluster_locus")]; self.assertEqual((b["called"], b["tested"]), (1, 1))                     # residual groups apart

    def test_shuffle_null_within_subset_and_haplotype(self):
        ms = [m("Gar", f"L{i}", f"H{i}", subset_id="S1") for i in range(4) for _ in range(3)] + [m("Mac", "M1", "H0", subset_id="S1"), m("Mac", "M1", "H0", subset_id="S1")]
        a = C.occupancy_shuffle_null(ms, draws=50, seed=5)[0]; b = C.occupancy_shuffle_null(ms, draws=50, seed=5)[0]
        self.assertEqual(a, b); self.assertEqual((a["observed_called"], a["observed_tested"]), (0, 5)); self.assertGreater(a["null_median_called"], 0)
        self.assertGreaterEqual(a["P_low"], round(1 / 51, 4)); self.assertEqual(a["n_strata"], 2); self.assertIn("NEG-", a["control"])


class F6_F7_Conventions(unittest.TestCase):
    def test_V2a_columns_beside_the_default(self):
        ms = [m("Gar", "A", "H1", cluster_relation_to_below_minimum_locus=True) for _ in range(4)] + [m("Gar", "B", "H2") for _ in range(3)] + [m("Mac", "d", "H1", kind="below_minimum") for _ in range(2)]
        a = C.tmudr(ms, "HOG")[0]
        self.assertEqual((a["Gar_M"], a["Gar_R"], a["Gar_M_convention_V2a_PROPOSAL"], a["Gar_R_convention_V2a_PROPOSAL"], a["Gar_R_copies_whose_only_relation_goes_to_a_below_minimum_locus"]), (0, 7, 4, 3, 4))
        self.assertEqual(a["check_T"], "ok")


class F8_CoordinateRoute(unittest.TestCase):
    def test_w32_pairs_resolved_by_coordinate_overlap(self):
        loci = [dict(locus="G1", hap="Gar", chrom="g1", start=1000, end=5000, kind="cluster", n_members=5), dict(locus="G2", hap="Gar", chrom="g1", start=900_000, end=950_000, kind="below_minimum", n_members=2),
                dict(locus="M1", hap="Mac", chrom="m1", start=2000, end=6000, kind="cluster", n_members=4), dict(locus="M2", hap="Mac", chrom="m1", start=6500, end=9000, kind="cluster", n_members=3),
                dict(locus="M3", hap="Mac", chrom="m2", start=1, end=500, kind="cluster", n_members=3)]
        cols = ["pair_id", "gfc_id", "Gar_locus", "Mac_locus", "B_support", "C1_support", "C2_support", "flank_rho", "class"]
        rows = [["P1", "FAM", "g1:1500-4000", "m1:2500-7000", "True", "True", "False", "-0.9", "one-to-many"],       # overlaps G1 and both M1, M2 -> 2 loci pairs x 2 lines
                ["P2", "FAM", "g1:900000-950000", "m2:1-500", "True", "False", "False", "0.8", "concordant"],          # Gar side below the minimum -> relation, no edge
                ["P3", "OTHER", "g1:1000-5000", "m2:1-500", "True", "True", "True", "1", "concordant"],                # another label: not used
                ["P4", "FAM", "g1:7000000-7100000", "m2:1-500", "True", "True", "True", "", "unresolved"]]             # no locus on the Gar side
        tmp = tempfile.mkdtemp(); p = os.path.join(tmp, "pairs.tsv")
        with open(p, "w", encoding="utf-8") as f:
            f.write("# fixture\n" + "\t".join(cols) + "\n" + "\n".join("\t".join(r) for r in rows) + "\n")
        ev, rel, log = GL.w32_evidence(loci, {"FAM"}, p); shutil.rmtree(tmp)
        self.assertEqual(sorted((e["locus_a"], e["locus_b"], e["evidence_type"]) for e in ev),
                         [("G1", "M1", "genespace_collinearity"), ("G1", "M1", "whole_genome_alignment"), ("G1", "M2", "genespace_collinearity"), ("G1", "M2", "whole_genome_alignment")])
        self.assertTrue(all("reversed" in e["units"] and e["uncertainty"] for e in ev))
        self.assertEqual([(r["locus_a"], r["locus_b"]) for r in rel], [("G2", "M3")])
        self.assertEqual((log["pairs_of_the_labels"], log["pairs_with_a_cluster_locus_on_both_sides"], log["pairs_without"], log["pairs_hitting_several_loci"]), (3, 1, 2, 1))
        g = K._components(D, [dict(a, label="FAM") for a in loci], ev)
        st, cm = D.G.r5_state(g, "G1"); self.assertEqual((st, g.nodes[cm]["multiplicity"]), ("matched", "Gar 1 : Mac 2")); self.assertEqual(D.G.r5_state(g, "M3")[0], "unresolved")


class GFC09(unittest.TestCase):
    ST = ("intact", "disrupted", "pseudogene_record")

    def fixture(self):
        f = lambda hap, locus, state, **kw: m(hap, locus, "H1", state=kw.pop("r5", None), **kw) | dict(st=state)
        return ([f("Gar", "A", "intact", comp="CM") for _ in range(5)] + [f("Gar", "A", "disrupted", comp="CM")] + [f("Gar", "A", "pseudogene_record", comp="CM")] +
                [f("Mac", "A1", "intact", comp="CM") for _ in range(2)] + [f("Mac", "A2", "intact", comp="CM")] +
                [f("Gar", "d1", "intact", kind="single")] + [f("Mac", "R1", "intact") for _ in range(3)] + [f("Mac", "d2", "disrupted", kind="below_minimum"), f("Mac", "d2", "intact", kind="below_minimum")])

    def rows(self):
        return G9.add_flags(G9.decompose(self.fixture(), lambda x: [("FAM", "family")], lambda x: x["st"], lambda s: s != "pseudogene_record", self.ST, "fixture", "R1", "FAM"))

    def test_decomposition_known_answer(self):
        r = self.rows()[0]
        self.assertEqual([r[k] for k in ("Gar_T", "Gar_M", "Gar_U", "Gar_D", "Gar_R", "Gar_O", "Mac_T", "Mac_M", "Mac_U", "Mac_D", "Mac_R", "Mac_O")], [7, 6, 0, 1, 0, 1, 8, 3, 0, 2, 3, 5])
        self.assertEqual((r["dT"], r["dM"], r["dU"], r["dD"], r["dR"], r["dO"]), (-1, 3, 0, -1, -3, -4))             # Gar minus Mac; opposing differences inside and outside
        self.assertEqual((r["Gar_f_matched"], r["Mac_f_matched"], r["Gar_f_clustered"], r["Mac_f_clustered"]), (round(6 / 7, 4), 0.375, round(6 / 7, 4), 0.75))
        self.assertEqual((r["Gar_M_intact"], r["Gar_M_disrupted"], r["Gar_M_pseudogene_record"], r["Gar_records_not_in_T"], r["Mac_D_disrupted"]), (5, 1, 1, 1, 1))      # states apart; the record is outside T
        self.assertEqual(r["check_sums"], "ok"); self.assertIn("Gar minus Mac", r["delta_convention"]); self.assertIn("decision 38b", r["U_note"])

    def test_flags_and_their_numbers(self):
        r = self.rows()[0]
        self.assertEqual(r["pattern_flags_PROPOSAL"], "opposing_differences_inside_and_outside;similar_totals_different_spatial_distribution")
        self.assertIn("dM=3", r["flag_numbers"]); self.assertIn("min_abs=3", r["flag_parameters_PROPOSAL"])
        mk = lambda dM, dO, T=20: dict(Gar_T=T + dM + dO, Mac_T=T, dT=dM + dO, dM=dM, dO=dO, d_f_matched=0.0)
        self.assertEqual(G9.flags_of(mk(6, 1)), ["difference_predominantly_within_matched_clusters"]); self.assertEqual(G9.flags_of(mk(1, 6)), ["difference_predominantly_outside_matched_clusters"])
        self.assertEqual(G9.flags_of(mk(1, 1)), []); self.assertEqual(G9.flags_of(mk(0, 0)), [])
        sw = G9.flag_sweep([mk(6, 1), mk(1, 6), mk(2, 0)]); self.assertEqual(len(sw), 27); self.assertEqual(sum(r["default_setting"] for r in sw), 1)

    def test_one_to_many_component_counted_once_and_types(self):
        ct = G9.component_types(self.fixture(), "fixture", "FAM"); self.assertEqual([(r["component_type"], r["n_components"], r["copies_Gar"], r["copies_Mac"]) for r in ct], [("one-to-many", 1, 7, 3)])

    def test_resolution_table_and_NA_not_zero(self):
        counts, sc = G9.resolution_tables(self.fixture(), "fixture", "FAM")
        q = {(r["resolution"][:2], r["quantity"]): (r["Gar"], r["Mac"]) for r in counts}
        self.assertEqual(q[("R1", "copies")], (8, 8)); self.assertEqual(q[("R4", "cluster loci")], (1, 3)); self.assertEqual(q[("R5", "matched components")], (1, 1)); self.assertEqual(q[("R5", "copies in matched components (M)")], (7, 3))
        un = [r for r in sc if r["resolution"].startswith("R4")][0]; self.assertEqual((un["n_Gar"], un["n_Mac"]), ("NA", 3))
        self.assertEqual(len([r for r in sc if r["resolution"].startswith("R5")]), 1)

    def test_copy_in_two_categories_of_one_unit_is_refused(self):
        a = m("Gar", "A", "H1", comp="CM") | dict(st="intact"); b = dict(a, locus="z", locus_kind="single", component="")
        with self.assertRaises(ValueError):
            G9.decompose([a, b], lambda x: [("FAM", "family")], lambda x: x["st"], lambda s: True, self.ST, "fixture", "R1", "FAM")

    def test_REAL_legacy_totals_equal_the_W34_table_with_U_in_R(self):
        import run_gfc09 as RG
        ms = RG.legacy_members({}); rows = G9.decompose(ms, lambda x: [(x["unit"], "family")], lambda x: x["state"], RG.counted, RG.STATES, "legacy", "R1", "all")
        tot = {f"{h}_{b}": sum(r[f"{h}_{b}"] for r in rows) for h in C.HAPS for b in ("T", "M", "U", "D", "R")}
        self.assertEqual(tot, dict(Gar_T=3856, Gar_M=2318, Gar_U=0, Gar_D=1003, Gar_R=535, Mac_T=3662, Mac_M=2119, Mac_U=0, Mac_D=993, Mac_R=550))
        self.assertEqual(len(rows), 126); self.assertTrue(all(r["check_sums"] == "ok" for r in rows))

    def test_no_gain_or_loss_wording_in_the_code(self):
        import re
        for root, _, files in os.walk(CODE):
            for f in files:
                if f.endswith(".py") and f != "test_fixround.py":
                    txt = open(os.path.join(root, f), encoding="utf-8").read().lower()
                    self.assertIsNone(re.search(r"lineage-specific (expansion|contraction)|species-specific (expansion|contraction)", txt), f)


if __name__ == "__main__":
    unittest.main()

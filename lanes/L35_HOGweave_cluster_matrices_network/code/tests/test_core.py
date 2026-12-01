"""Fixture tests of the pure aggregators (known answers; POS- / NEG- cells judged alone). No file of the project is read.

    python -B -m unittest tests.test_core -v
"""
import os, sys, unittest
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from hogweave import core as C, universe as U

N = [0]


def m(hap, locus, hog="", kind="cluster", comp="", state=None, og="OG1", hog_kind=None, residual="", **kw):
    N[0] += 1
    d = dict(copy_id=kw.pop("copy_id", f"{hap}:c{N[0]}"), hap=hap, chrom=f"{hap}_chr1", start=N[0] * 1000, end=N[0] * 1000 + 500, strand="+", locus=locus, locus_kind=kind,
             component=comp, r5_state=state or ("matched" if comp else "unresolved"), og=og, og_revised=og, hog=hog, hog_kind=(hog_kind or ("hog" if hog else "")),
             hog_parent="", residual_class="" if hog else (residual or "unassigned_OG"), integrity="unknown", annotated=True, copy_class="annotated protein-coding")
    d.update(kw)
    return d


def illustration(b_kind="cluster"):
    """contract 02 section 2: Gar A {H2 x3, H4 x2, unassigned x1}, Mac A' {H2 x2, H3 x3, unassigned x1}, Gar B {H4 x1}, Mac B' {H4 x1}; A-A' and B-B' matched"""
    cb = "CM_B" if b_kind == "cluster" else ""
    return ([m("Gar", "A", "H2", comp="CM_A") for _ in range(3)] + [m("Gar", "A", "H4", comp="CM_A") for _ in range(2)] + [m("Gar", "A", "", comp="CM_A", og="")] +
            [m("Mac", "A'", "H2", comp="CM_A") for _ in range(2)] + [m("Mac", "A'", "H3", comp="CM_A") for _ in range(3)] + [m("Mac", "A'", "", comp="CM_A", og="")] +
            [m("Gar", "B", "H4", kind=b_kind, comp=cb)] + [m("Mac", "B'", "H4", kind=b_kind, comp=cb)])


class Composition(unittest.TestCase):
    def test_POS_contract_illustration_wide_matrix(self):
        long = C.composition_long(illustration(), "HOG"); wide, cols, sz = C.composition_wide(long)
        got = {r["row"]: (r["H2"], r["H3"], r["H4"], r["unassigned_OG"], r["all_eligible_copies"]) for r in wide}
        self.assertEqual(got, {"A": (3, 0, 2, 1, 6), "A'": (2, 3, 0, 1, 6), "B": (0, 0, 1, 0, 1), "B'": (0, 0, 1, 0, 1)})
        self.assertEqual(cols[-3:], ["n_unresolved", "n_loci_in_row", "all_eligible_copies"])

    def test_unknown_is_not_zero(self):
        wide, cols, _ = C.composition_wide(C.composition_long(illustration(), "HOG")); a = [r for r in wide if r["row"] == "A"][0]
        self.assertEqual((a["H3"], a["n_unresolved"]), (0, 1))                      # H3 not observed in A, and one copy of A has no group: never 'absent'
        self.assertIn("unassigned_OG", cols)

    def test_row_sums_and_dispersed_row(self):
        ms = illustration("single"); long = C.composition_long(ms, "HOG"); wide, _, sz = C.composition_wide(long)
        self.assertEqual(sum(r["all_eligible_copies"] for r in wide), len(ms))
        self.assertEqual(sorted(r["row"] for r in wide), ["A", "A'", "DISPERSED|Gar", "DISPERSED|Mac"])
        per = {}
        for r in long:
            per[r["locus"]] = per.get(r["locus"], 0) + r["n_copies"]
        self.assertEqual(per, {"A": 6, "A'": 6, "B": 1, "B'": 1})

    def test_levels_are_separate_partitions(self):
        ms = illustration(); og = C.composition_long(ms, "OG")
        self.assertEqual({r["group"] for r in og}, {"OG1", "unassigned_OG"})
        self.assertEqual(sum(r["n_copies"] for r in og), len(ms))

    def test_multi_group_copy_is_flagged_never_summed(self):
        ms = [m("Gar", "A", "H1", og="OG1;OG2"), m("Gar", "A", "H1"), m("Gar", "A", "H1")]
        long = C.composition_long(ms, "OG"); self.assertEqual(sorted((r["group"], r["n_copies"], r["n_multi_group_copies"]) for r in long), [("OG1", 3, 1), ("OG2", 1, 1)])
        self.assertEqual(long[0]["n_locus_copies"], 3)
        self.assertEqual(C.tmudr(ms, "OG")[0]["Gar_T"], 3)                          # ALL row: the copy once

    def test_residual_group_is_its_own_kind(self):
        ms = [m("Gar", "A", "R1", hog_kind="residual"), m("Mac", "A'", "R1", hog_kind="residual"), m("Gar", "A", "H1"), m("Mac", "A'", "H1"), m("Gar", "A", "S1", hog_kind="singleton")]
        long = C.composition_long(ms, "HOG")
        self.assertTrue(all(r["may_contain_more_than_one_ancestral_gene"] == (r["group"] == "R1") for r in long))
        t = C.group_tally(C.repertoire(ms, "HOG"), ms, "HOG")
        res = [r for r in t if r["group_class"].startswith("residual") and r["category"] == "shared: equal copy number"][0]
        oth = [r for r in t if r["group_class"].startswith("groups") and r["category"] == "shared: equal copy number"][0]
        self.assertEqual((res["n_groups"], oth["n_groups"]), (1, 1))
        _, _, sz = C.composition_wide(long); self.assertEqual(sz["residual_group_columns"], 1)

    def test_residual_classes_exclusive(self):
        f = U.residual_class
        self.assertEqual(f("", False, "leaf of a subset tree", "unresolved_by_root"), "unassigned_OG")
        self.assertEqual(f("OG1", False, "leaf of a subset tree", "unresolved_by_root"), "OG_only_HOG_unresolved")
        self.assertEqual(f("OG1", False, "not a tree input (network only)", ""), "tree_ineligible")
        self.assertEqual(f("OG1", False, "tree input, no tree delivered", ""), "pending")
        self.assertEqual(f("OG1", True, "leaf of a subset tree", "assigned"), "")
        self.assertEqual(U.integrity_class("pseudogene record", "INTACT"), "disrupted")
        self.assertEqual(U.integrity_class("annotated protein-coding", "INTACT; PARTIAL"), "unknown")


class Occupancy(unittest.TestCase):
    def test_POS_H4_one_locus_plus_one_dispersed(self):
        oc = {(r["group"], r["hap"]): r for r in C.occupancy(illustration("single"), "HOG")}
        g = oc[("H4", "Gar")]; self.assertEqual((g["n_copies"], g["n_loci_occupied"], g["n_dispersed"], g["largest_locus_id"], g["fraction_in_largest_locus"]), (3, 1, 1, "A", round(2 / 3, 4)))
        self.assertEqual(g["co_occupying_groups"], ["H2"]); self.assertEqual(g["n_unresolved_candidates_in_occupied_loci"], 1)
        k = oc[("H4", "Mac")]; self.assertEqual((k["n_copies"], k["n_loci_occupied"], k["n_dispersed"], k["fraction_in_largest_locus"]), (1, 0, 1, 0.0))
        b = oc[("H4", "both")]; self.assertEqual((b["n_copies"], b["n_loci_occupied"], b["n_dispersed"]), (4, 1, 2))
        self.assertEqual(g["conservation_across_species"][:10], "not tested")

    def test_POS_one_group_over_four_clusters(self):
        ms = [m("Gar", f"L{i}", "H9") for i in range(4) for _ in range(3)]
        r = [x for x in C.occupancy(ms, "HOG") if x["hap"] == "Gar"][0]
        self.assertEqual((r["n_loci_occupied"], r["n_copies"], r["fraction_in_largest_locus"], r["n_dispersed"]), (4, 12, 0.25, 0))
        s = [x for x in C.occupancy_summary(C.occupancy(ms, "HOG")) if x["hap"] == "Gar" and x["measure"].startswith("groups_in_more_than_one_cluster_locus")][0]
        self.assertEqual((s["called"], s["tested"]), (1, 1))

    def test_sum_rule(self):
        for r in C.occupancy(illustration("single"), "HOG"):
            if r["hap"] != "both":
                self.assertEqual(r["n_copies_in_cluster_loci"] + r["n_dispersed"], r["n_copies"])


class SharedPrivate(unittest.TestCase):
    def test_POS_illustration_classes(self):
        sp = {(r["unit"], r["group"]): r for r in C.shared_private(illustration(), "HOG")}
        h3 = sp[("CM_A", "H3")]; self.assertEqual((h3["local_class"], h3["counterpart_state"], h3["elsewhere"], h3["n_unresolved_copies_other_side"]),
                                                  ("observed_only_Mac", "unresolved", "not_observed_elsewhere_in_the_other_haplotype", 1))
        h4 = sp[("CM_A", "H4")]; self.assertEqual((h4["local_class"], h4["counterpart_state"], h4["elsewhere"], h4["elsewhere_loci"]), ("observed_only_Gar", "unresolved", "shared_globally_locally_different", "B'=1"))
        h2 = sp[("CM_A", "H2")]; self.assertEqual((h2["local_class"], h2["dosage"], h2["delta_Mac_minus_Gar"], h2["delta_direction"]), ("shared_local", "unequal", -1, "more Gar (d<0)"))
        self.assertEqual(sp[("CM_B", "H4")]["dosage"], "equal")
        self.assertEqual(len(sp), len(C.shared_private(illustration(), "HOG")))        # each unit x group once

    def test_tri_state_never_absent_without_a_record(self):
        self.assertFalse([r for r in C.shared_private(illustration(), "HOG") if r["counterpart_state"] == "callable_absent"])
        ms = [m("Gar", "A", "H7", comp="CM_A", state="counterpart_absent_callable"), m("Mac", "A'", "H8", comp="CM_A")]
        sp = {r["group"]: r for r in C.shared_private(ms, "HOG")}
        self.assertEqual(sp["H7"]["counterpart_state"], "callable_absent"); self.assertEqual(sp["H8"]["counterpart_state"], "unresolved")

    def test_unmatched_locus_is_not_a_private_group(self):
        ms = [m("Gar", "X", "H5"), m("Gar", "X", "H5"), m("Gar", "X", "H5")]
        r = C.shared_private(ms, "HOG")[0]
        self.assertEqual((r["local_class"], r["unit_kind"], r["delta_Mac_minus_Gar"]), ("unmatched_locus", "unmatched_cluster_locus", ""))

    def test_NEG_haplotype_label_swap_flips_the_classes(self):
        ms = illustration(); sw = [dict(x, hap="Mac" if x["hap"] == "Gar" else "Gar") for x in ms]
        a = {(r["unit"], r["group"]): r["local_class"] for r in C.shared_private(ms, "HOG")}; b = {(r["unit"], r["group"]): r["local_class"] for r in C.shared_private(sw, "HOG")}
        self.assertEqual((a[("CM_A", "H3")], b[("CM_A", "H3")]), ("observed_only_Mac", "observed_only_Gar"))
        self.assertEqual((a[("CM_A", "H4")], b[("CM_A", "H4")]), ("observed_only_Gar", "observed_only_Mac"))
        self.assertEqual(a[("CM_A", "H2")], b[("CM_A", "H2")])

    def test_repertoire_observed_only_vs_unknown(self):
        rp = {r["group"]: r for r in C.repertoire(illustration(), "HOG")}
        self.assertEqual((rp["H4"]["repertoire_class"], rp["H2"]["repertoire_class"]), ("both_haps", "both_haps"))
        # fix round: the Gar locus A holds a copy without an orthogroup, so H3 (seen only in Mac) has an unresolved candidate at the counterpart
        self.assertEqual((rp["H3"]["repertoire_class"], rp["H3"]["species_only_class"], rp["H3"]["cand_no_OG_at_counterpart_loci"], rp["H3"]["supported_absent"]),
                         ("observed_only_Mac", "observed_only_with_unresolved_candidate", 1, "not tested"))
        self.assertEqual(rp["H3"]["state_other_hap_rule_before_fix"], "observed_only")              # the first-round rule, kept for comparison
        ms = illustration() + [m("Gar", "A", "", comp="CM_A", og="OG1", residual="pending")]      # a Gar copy of the same orthogroup without a group
        rp = {r["group"]: r for r in C.repertoire(ms, "HOG")}
        self.assertEqual((rp["H3"]["species_only_class"], rp["H3"]["cand_ungrouped_same_OG_at_counterpart_loci"], rp["H3"]["n_candidates_at_counterpart_loci"]), ("observed_only_with_unresolved_candidate", 1, 2))

    def test_tally_keeps_species_only_and_unresolved_apart(self):
        ms = illustration(); t = C.group_tally(C.repertoire(ms, "HOG"), ms, "HOG")
        g = {r["category"]: r for r in t if r["group_class"].startswith("groups")}
        self.assertEqual(g["shared: equal copy number"]["n_groups"] + g["shared: more Gar copies"]["n_groups"] + g["shared: more Mac copies"]["n_groups"], 2)
        self.assertEqual(g["species-only: observed only in Mac: observed_only_with_unresolved_candidate"]["n_groups"], 1)
        self.assertEqual(g["species-only: observed only in Mac: observed_only_no_candidate"]["n_groups"], 0)
        u = [r for r in t if r["group_class"] == "copies without a group"][0]; self.assertEqual((u["n_copies_Gar"], u["n_copies_Mac"]), (1, 1))


class Decomposition(unittest.TestCase):
    def fixture(self):
        return ([m("Gar", "A", "H1", comp="CM1") for _ in range(4)] + [m("Mac", "A1", "H1", comp="CM1") for _ in range(2)] + [m("Mac", "A2", "H1", comp="CM1") for _ in range(2)] +      # split 1 : 2, one component
                [m("Gar", "U", "H2", state="counterpart_absent_callable") for _ in range(3)] +                                                                                  # recorded callable absence
                [m("Gar", "R", "", og="") for _ in range(3)] +                                                                                                               # unresolved locus, copies without a group
                [m("Mac", "d1", "H2", kind="single", dispersed_relation=True), m("Mac", "d2", "H1", kind="below_minimum"), m("Mac", "d2", "H3", kind="below_minimum")])

    def test_buckets(self):
        td = {r["group"]: r for r in C.tmudr(self.fixture(), "HOG")}; a = td["ALL (family universe of the view)"]
        self.assertEqual([a[k] for k in ("Gar_T", "Gar_M", "Gar_U", "Gar_D", "Gar_R", "Mac_T", "Mac_M", "Mac_U", "Mac_D", "Mac_R")], [10, 4, 3, 0, 3, 7, 4, 0, 3, 0])
        self.assertEqual((a["dT"], a["dM"], a["dU"], a["dD"], a["dR"], a["dO"]), (-3, 0, -3, 3, -3, -3))
        self.assertTrue(all(r["check_T"] == "ok" and r["check_dT"] == "ok" for r in td.values()))
        self.assertEqual(a["Mac_D_with_positional_counterpart_locus"], 1)                                   # a dispersed copy with a positional relation stays D
        self.assertEqual((td["unassigned_OG"]["Gar_R"], td["unassigned_OG"]["Gar_T"]), (3, 3))             # group uncertainty is its own row, the bucket comes from the locus
        self.assertIn("U from recorded", a["U_note"])

    def test_unknown_group_can_be_M(self):
        ms = [m("Gar", "A", "", comp="CM1", og=""), m("Mac", "A'", "H1", comp="CM1")]
        self.assertEqual(C.tmudr(ms, "HOG")[0]["Gar_M"], 1)

    def test_U_is_zero_without_a_callable_record(self):
        ms = [m("Gar", "A", "H1") for _ in range(3)]; a = C.tmudr(ms, "HOG")[0]
        self.assertEqual((a["Gar_U"], a["Gar_R"]), (0, 3)); self.assertIn("decision 38b", a["U_note"])

    def test_bucket_ignores_the_group(self):
        ms = self.fixture(); import random
        labs = [x["hog"] for x in ms]; random.Random(1).shuffle(labs)
        sh = [dict(x, hog=l, hog_kind="hog" if l else "", residual_class="" if l else "unassigned_OG") for x, l in zip(ms, labs)]
        keys = ("Gar_T", "Gar_M", "Gar_U", "Gar_D", "Gar_R", "Mac_T", "Mac_M", "Mac_U", "Mac_D", "Mac_R")
        self.assertEqual([C.tmudr(ms, "HOG")[0][k] for k in keys], [C.tmudr(sh, "HOG")[0][k] for k in keys])

    def test_largest_columns(self):
        td = C.tmudr(self.fixture(), "HOG", {"Gar": "A", "Mac": "A1"})[0]
        self.assertEqual((td["Gar_M_largest_to_largest"], td["Mac_M_largest_to_largest"], td["Gar_M_largest_to_anywhere"]), (4, 2, 4))

    def test_copy_in_two_buckets_is_refused(self):
        a = m("Gar", "A", "H1", comp="CM1"); b = dict(a, locus="Z", locus_kind="single", component="")
        with self.assertRaises(ValueError):
            C.tmudr([a, b], "HOG")


class Discordance(unittest.TestCase):
    def test_component_level_flag_H3_H4(self):
        ms = illustration(); rows = C.discordance(ms, ms)
        comp = [(r["group_a"], r["group_b"], r["same_OG"]) for r in rows if r["flag"].startswith("component_level")]
        self.assertEqual(comp, [("H4", "H3", "yes")])
        self.assertTrue(all("not merged" in r["status"] for r in rows))
        lp = C.discordant_locus_pairs(rows); self.assertEqual((lp[0]["locus_a"], lp[0]["locus_b"], lp[0]["n_component_level_group_pairs"]), ("A", "A'", 1))

    def test_copy_level_flag(self):
        a = m("Gar", "A", "H3", comp="CM1", copy_id="Gar:x", microsynteny_vs_group="partner in another group", pangene_partners="Mac:y")
        b = m("Mac", "A'", "H4", comp="CM1", copy_id="Mac:y", microsynteny_vs_group="partner in another group", pangene_partners="Gar:x")
        rows = [r for r in C.discordance([a, b], [a, b], {"H3": "node3", "H4": "node4"}) if r["flag"].startswith("copy_level")]
        self.assertEqual(len(rows), 1)                                               # the pair once, not once per direction
        self.assertEqual((rows[0]["copy_a"], rows[0]["copy_b"], rows[0]["same_component"], rows[0]["provenance_node_a"]), ("Gar:x", "Mac:y", "yes", "node3"))

    def test_NEG_same_group_partner_is_not_flagged(self):
        a = m("Gar", "A", "H3", comp="CM1", copy_id="Gar:x", microsynteny_vs_group="partner in the same group", pangene_partners="Mac:y")
        b = m("Mac", "A'", "H3", comp="CM1", copy_id="Mac:y")
        self.assertEqual(C.discordance([a, b], [a, b]), [])


class NegShuffle(unittest.TestCase):
    def test_reproducible_and_labelled(self):
        ms = [m("Gar", f"L{i}", f"H{i}") for i in range(5) for _ in range(4)]
        a, b = C.neg_label_shuffle(ms, draws=20, seed=3), C.neg_label_shuffle(ms, draws=20, seed=3)
        self.assertEqual(a, b); self.assertEqual(a[0]["observed"], 1.0); self.assertGreater(a[0]["NEG-_mean"], 1.5); self.assertIn("NEG-", a[0]["note"])


if __name__ == "__main__":
    unittest.main()

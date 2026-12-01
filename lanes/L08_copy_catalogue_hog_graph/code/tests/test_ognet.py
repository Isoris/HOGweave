"""Addendum 5, items HOG.FC03.I01-I19 and I28: orthogroup-relationship network, missing members, merge / split proposals,
revised layer, coherent subsets, representative selection and the domain-level input, on the synthetic fixture
(fixtures/make_synth_ognet.py). POS- / NEG- cases are named in the test names. Needs the L07 package (aamultik) next to this lane."""
import os, shutil, sys, tempfile, unittest
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE)
L07 = os.path.join(os.path.dirname(os.path.dirname(CODE)), "L07_multik_protein_matcher", "code")
for p in (CODE, os.path.join(CODE, "fixtures"), L07):
    if p not in sys.path:
        sys.path.insert(0, p)
import make_synth_ognet as F
from gfcgraph import ognet as O, subsets as U
from gfcgraph.model import read_tsv


def _rd(p):
    with open(p, encoding="utf-8") as f:
        return f.read()


class Base(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import aamultik
        cls.aa = aamultik; cls.fx = fx = F.build()
        cls.sim = O.kmer_similarity({r["seq_id"]: r["sequence"] for r in fx["seqs"] if r["sequence"]}, fx["neg"])
        cls.N = O.build_network(fx["seqs"], cls.sim, fx["domains"], None, fx["old_trees"], F.positions(fx), fx["synteny"], fx["group_schemes"])
        cls.og_before = dict(cls.N.og_of)
        cls.cand = O.evaluate_candidates(cls.N); cls.merges, cls.splits = O.propose_boundaries(cls.N)
        cls.ver, cls.rev = O.revised_layer(cls.N, cls.cand, cls.merges, cls.splits, "FIX")
        cls.subs, cls.links, cls.groups, cls.near = U.define_subsets(cls.N, cls.rev)
        cls.out = tempfile.mkdtemp(prefix="ognet_")
        cls.table, cls.leafmap, cls.reduced, cls.notree, cls.man = U.export_subsets(cls.N, cls.subs, cls.links, cls.near, cls.rev, fx["tier"], cls.out, "FIX", domain_classes=["PFA"])

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.out, ignore_errors=True)

    def row(self, seq, og):
        return next(r for r in self.cand if r["seq_id"] == seq and r["orthogroup"] == og)


class TestTypedEvidence(Base):
    def test_set_measures_equal_the_L07_API_at_every_k(self):
        seqs = {r["seq_id"]: r["sequence"] for r in self.fx["seqs"] if r["sequence"]}
        for a, b in (("G1", "M1"), ("G1", "Da_Q"), ("gFrag", "G1"), ("G5", "G1"), ("G1", "G3d")):
            rec = self.aa.pair_similarity(seqs[a], seqs[b])
            for k in self.sim.ks:
                self.assertAlmostEqual(self.sim.j(a, b, k), rec[f"jaccard_set_k{k}"], places=9)
                self.assertAlmostEqual(self.sim.set_containment(a, b, k), rec[f"containment_set_a_in_b_k{k}"], places=9)
                self.assertAlmostEqual(self.sim.set_containment(b, a, k), rec[f"containment_set_b_in_a_k{k}"], places=9)

    def test_retained_pairs_carry_set_multiset_and_directional_containment_at_every_k(self):
        r = self.N.pair[("G1", "gFrag")]
        for k in self.sim.ks:
            for m in ("J_set", "J_multiset", "C_count_a_in_b", "C_count_b_in_a", "C_set_a_in_b", "C_set_b_in_a"):
                self.assertIn(f"{m}_k{k}", r)
        self.assertGreater(r["C_set_b_in_a_k4"], r["C_set_a_in_b_k4"])          # the fragment is contained in the full copy, not the reverse

    def test_coverage_proxy_is_directional(self):
        full, part = self.sim.coverage("G1", "gFrag", 4), self.sim.coverage("gFrag", "G1", 4)
        self.assertGreater(part[1], 0.9); self.assertLess(full[1], 0.5)

    def test_architecture_strings_keep_order_and_collapse_repeats(self):
        a = self.N.arch["G5"]; self.assertEqual(a["arch_ordered"], "PFZ-PFA-PFA-PFA"); self.assertEqual(a["arch_class"], "PFZ-PFA(n)")
        self.assertEqual(O.arch_relation(("PFB", "PFC"), ("PFC", "PFB")), "different_order"); self.assertEqual(O.arch_relation(("PFA",), ("PFZ", "PFA")), "partial")
        self.assertEqual(O.arch_relation(("PFB", "PFC"), ("PFD",)), "different_domain_set")
        two = O.architecture([(1, 50, "PF15227"), (5, 48, "PF00097"), (60, 100, "PF00643")]); self.assertEqual(two["arch_class"], "RING-Bbox")

    def test_one_table_per_evidence_kind_and_no_score_column(self):
        for t in (self.N.edges_multik, self.N.edges_domain, self.N.edges_evolution, self.N.edges_position, self.N.edges_og, self.N.edges_og_multik):
            self.assertTrue(t)
        kinds = {e["kind"] for e in self.N.edges_og}; self.assertTrue({"domain", "evolution", "position", "coverage"} <= kinds)
        for r in self.merges + self.splits + self.cand:
            self.assertFalse([c for c in r if "score" in c.lower()])
        self.assertTrue(all(f"evidence_{k}" in self.merges[0] for k in O.KINDS))

    def test_old_tree_relation_and_imported_groups_are_evolution_edges(self):
        e = [x for x in self.N.edges_og if x["og_a"] == "OG1" and x["og_b"] == "OG2" and x["kind"] == "evolution"]
        self.assertIn("interleaved", [x["value"] for x in e]); self.assertTrue(any(x["metric"] == "groups_shared_hogX" for x in e))

    def test_POS_domain_only_relationship_is_kept_and_flagged(self):
        m = next(r for r in self.merges if (r["og_a"], r["og_b"]) == ("OG1", "OG4"))
        self.assertEqual(m["proposal"], "domain_level_only"); self.assertTrue(m["domain_level_only"]); self.assertEqual(m["kinds_present"], "domain")
        self.assertFalse(m["applied_in_revised_layer"])
        only = O.domain_only_pairs(self.N); self.assertTrue(any({e["og_a"], e["og_b"]} == {"OG1", "OG4"} for e in only))
        self.assertTrue(all(e in self.N.edges_domain for e in only))           # flagged, still in the network

    def test_NEG_related_groups_with_a_sequence_relation_are_not_domain_only(self):
        m = next(r for r in self.merges if (r["og_a"], r["og_b"]) == ("OG1", "OG5"))
        self.assertEqual(m["proposal"], "related_distinct"); self.assertFalse(m["domain_level_only"])


class TestMissingMembersAndBoundaries(Base):
    def test_POS_missing_member_is_recovered_with_its_evidence_kinds(self):
        r = self.row("gMiss", "OG1"); self.assertEqual(r["state"], "proposed_member"); self.assertEqual(r["original_orthogroup"], "")
        self.assertTrue({"multik", "coverage", "domain", "position"} <= set(r["kinds_supporting"].split(";"))); self.assertTrue(r["primary"])
        v = next(x for x in self.rev if x["seq_id"] == "gMiss"); self.assertEqual((v["revised_group"], v["change"], v["original_orthogroup"]), ("OG1+OG2", "recovered_member", ""))

    def test_NEG_fragment_is_a_candidate_and_is_not_forced_into_a_tree(self):
        r = self.row("gFrag", "OG1"); self.assertEqual(r["state"], "candidate"); self.assertIn("fragment", r["probable_cause"]); self.assertIn("not forced", r["tree_note"])
        self.assertNotIn("gFrag", [x["seq_id"] for x in self.leafmap]); self.assertIn("gFrag", [x["seq_id"] for x in self.notree])
        self.assertEqual(next(x for x in self.rev if x["seq_id"] == "gFrag")["change"], "unassigned")

    def test_NEG_unrelated_candidate_is_rejected_and_kept(self):
        r = next(x for x in self.cand if x["seq_id"] == "gRand"); self.assertEqual(r["state"], "rejected"); self.assertIn("gRand", self.N.seqs)

    def test_candidate_without_protein_is_evaluated_on_position_only_and_never_proposed(self):
        r = next(x for x in self.cand if x["seq_id"] == "gWin"); self.assertEqual((r["state"], r["kinds_supporting"]), ("candidate", "position")); self.assertIn("never a tree input", r["tree_note"])

    def test_POS_two_orthogroups_proposed_for_merge(self):
        m = next(r for r in self.merges if (r["og_a"], r["og_b"]) == ("OG1", "OG2"))
        self.assertEqual(m["proposal"], "merge"); self.assertTrue(m["evidence_multik"] and m["evidence_evolution"] and m["evidence_domain"]); self.assertEqual(m["small_orthogroup"], "OG2")

    def test_POS_orthogroup_proposed_for_split_by_architecture(self):
        s = next(r for r in self.splits if r["orthogroup"] == "OG3"); self.assertEqual(s["proposal"], "split_by_architecture"); self.assertIn("different_domain_set", s["evidence_domain"])
        g = {x["seq_id"]: x for x in self.rev}; self.assertNotEqual(g["G3b"]["revised_group"], g["G3d"]["revised_group"])
        self.assertEqual(g["F3b"]["revised_group"], g["G3b"]["revised_group"]); self.assertIn("no domain positions", g["F3b"]["basis"])    # placed by similarity, said so

    def test_NEG_repeat_number_alone_is_no_split(self):
        self.assertFalse([r for r in self.splits if r["orthogroup"] in ("OG1", "OG5")])

    def test_proposals_are_a_new_versioned_layer_and_the_original_assignment_is_untouched(self):
        self.assertEqual(self.N.og_of, self.og_before); self.assertTrue(self.ver.startswith("REV|FIX|v1|"))
        ver2, rev2 = O.revised_layer(self.N, self.cand, self.merges, self.splits, "FIX"); self.assertEqual((ver2, rev2), (self.ver, self.rev))
        self.assertTrue(all("original_orthogroup" in r for r in self.rev)); self.assertEqual(next(x for x in self.rev if x["seq_id"] == "g2x")["original_orthogroup"], "OG2")
        none = O.revised_layer(self.N, [], [], [], "FIX")[1]; self.assertTrue(all(r["change"] in ("unchanged", "unassigned") for r in none))


class TestSubsets(Base):
    def leaves(self, sid):
        return {r["seq_id"] for r in self.leafmap if r["subset_id"] == sid}

    def test_separate_trees_for_distinct_architectures_joint_tree_for_the_merged_groups(self):
        t = {r["revised_groups"]: r for r in self.table}
        self.assertEqual(t["OG1+OG2"]["tree_state"], "tree_input"); self.assertNotEqual(t["OG4"]["subset_id"], t["OG1+OG2"]["subset_id"])
        self.assertTrue(all(r["why"] and r["joint_or_separate"] for r in self.table)); self.assertEqual(len({r["subset_id"] for r in self.table if r["tree_state"] == "tree_input"}), 4)

    def test_POS_all_eligible_Gar_Mac_and_sister_species_copies_are_retained(self):
        s = self.leaves("FIX_S01"); self.assertTrue({"G1", "G2", "M1", "g2x", "m2x", "gMiss", "F1", "A1"} <= s)
        self.assertFalse([r for r in self.reduced if self.fx["tier"](self.N.seqs[r["seq_id"]]) != "C"])

    def test_POS_planted_ancient_paralogous_lineage_is_kept_NEG_nearest_per_species_drops_it(self):
        s = self.leaves("FIX_S01"); Q = set(self.fx["lineage_Q"]); self.assertGreaterEqual(len(s & Q), 3)
        naive = set(U.nearest_per_species(self.N, self.subs[0], ["G1", "G2", "M1"], self.fx["tier"])); self.assertFalse(naive & Q)

    def test_redundant_distant_sequences_are_reduced_by_the_two_documented_rules_and_listed(self):
        r = {x["seq_id"]: x for x in self.reduced}
        self.assertEqual({k for k, v in r.items() if v["rule"].startswith("R1")}, {"Od_E2", "Od_E3", "Od_E4"}); self.assertTrue(all(v["kept_instead"] for v in r.values()))
        self.assertEqual({k for k, v in r.items() if v["rule"].startswith("R2")}, {"Db_P", "Db_Q"})
        self.assertTrue({"Od_P", "Od_Q", "Fc_P", "Fc_Q"} <= self.leaves("FIX_S01"))

    def test_POS_multi_domain_protein_contributes_domain_sequences_only(self):
        self.assertNotIn("G5", [r["seq_id"] for r in self.leafmap]); d = read_tsv(os.path.join(self.out, "FIX_domain_map.tsv"))
        g5 = [r for r in d if r["seq_id"] == "G5"]; self.assertEqual(len(g5), 3); self.assertTrue(all(r["eligible"] == "True" and r["whole_protein_tree_state"] != "tree_input" for r in g5))
        self.assertEqual({r["arch_ordered"] for r in g5}, {"PFZ-PFA-PFA-PFA"}); self.assertEqual({r["copy_id"] for r in g5}, {"Gar:G5"})
        fa = _rd(os.path.join(self.out, self.man["domain_level"]["file"])); self.assertEqual(fa.count(">"), self.man["domain_level"]["domain_sequences"])
        self.assertEqual(len(next(r for r in d if r["seq_id"] == "G1" and r["eligible"] == "True")["domain_id"]), 7)

    def test_files_leaf_map_manifest_and_13_taxon_variant(self):
        t = next(r for r in self.table if r["subset_id"] == "FIX_S01"); fa = _rd(os.path.join(self.out, t["file_17taxa"]))
        self.assertEqual(fa.count(">"), t["T1_17taxa"]); self.assertEqual(t["T1_17taxa"], t["T1_A"] + t["T1_B"] + t["T1_C"])
        ids = [l[1:] for l in fa.splitlines() if l.startswith(">")]; self.assertEqual(sorted(ids), sorted(r["leaf_id"] for r in self.leafmap if r["subset_id"] == "FIX_S01"))
        self.assertTrue(all(i[0] == "M" and i[1:].isdigit() for i in ids)); self.assertIn(t["file_17taxa"], self.man["files_md5"])
        for f in ("FIX_subsets.tsv", "FIX_subset_leaf_map.tsv", "FIX_reduced.tsv", "FIX_not_in_any_tree.tsv", "FIX_subset_links.tsv", "FIX_subsets_manifest.json"):
            self.assertTrue(os.path.exists(os.path.join(self.out, f)))
        tab2, lm2, _, _, _ = U.export_subsets(self.N, self.subs, self.links, self.near, self.rev, self.fx["tier"], self.out, "FIX", projected=["Fix_apu", "Far_c"], domain_classes=["PFA"])
        t2 = next(r for r in tab2 if r["subset_id"] == "FIX_S01"); self.assertEqual(t2["file_13taxa"], "FIX_S01_T1_13taxa.faa"); self.assertLess(t2["T1_13taxa"], t2["T1_17taxa"])

    def test_NEG_group_of_uncertain_candidates_without_a_family_domain_is_network_only(self):
        sub = next(x for x in self.subs if x["groups"] == ["OG3/a2"]); self.assertTrue(U.in_family(self.N, sub, ["PFA"]))          # holds supported candidates
        old = {s: self.N.seqs[s]["membership_state"] for s in sub["sequences"]}
        try:
            for s in sub["sequences"]:
                self.N.seqs[s]["membership_state"] = "candidate"
            self.assertFalse(U.in_family(self.N, sub, ["PFA"])); self.assertTrue(U.in_family(self.N, sub, ["PFD"])); self.assertTrue(U.in_family(self.N, sub, None))
        finally:
            for s, v in old.items():
                self.N.seqs[s]["membership_state"] = v

    def test_priority_column_separates_duplication_questions_from_single_copy_groups(self):
        t = {r["revised_groups"]: r for r in self.table}; self.assertTrue(t["OG1+OG2"]["priority"].startswith("1")); self.assertTrue(t["OG4"]["priority"].startswith("2"))

    def test_every_sequence_is_in_a_tree_input_or_listed_with_a_reason(self):
        seen = {r["seq_id"] for r in self.leafmap} | {r["seq_id"] for r in self.reduced} | {r["seq_id"] for r in self.notree}
        self.assertEqual(seen, set(self.N.seqs)); self.assertTrue(all(r["reasons"] for r in self.notree))


if __name__ == "__main__":
    unittest.main()

"""Lane L58 (gfcgraph 0.7.2): the family is a parameter.

  TestLoader                 family definition files: wrong id, missing orthogroup, overlapping labels ... refused with a message; rebuild from labels
  TestRecordValues           the registry gives TRIM / CTL the values the code had before (labels, fixtures, domain classes, size check, folders, job rules)
  TestHaplotypePartnerRule   known answer on a planted group network: POS- split-by-haplotype pair joined; NEG- unrelated, non-reciprocal, mixed, too small: not joined; control count
  TestPlantedFamilyPath      a third family 'PLT' from a definition file: three orthogroups with planted trees (duplication before the Gar-Mac split,
                             a species-only group, a residual case) through b4.process_tree; file names carry the family id; readers accept it
  TestRunCheck               mixed gfcgraph versions refused (same family, different families, inside one folder); opt-in equivalence
  TestBlocks                 block occupancy and the flag column 'fragment model' on a planted alignment
  TestFlaggedClass           flagged-class tokens of the L13 sources text
  TestReaders                L22 fc10 and L28 take a registered family without a code edit; TRIM / CTL values unchanged

    python -B -W error -m unittest tests.test_families -v          (synthetic inputs only; no NLR table, fixture or tree is read or made)
"""
import csv, importlib.util, json, os, random, sys, tempfile, unittest
sys.dont_write_bytecode = True
CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); WL = os.path.dirname(os.path.dirname(CODE))
sys.path.insert(0, CODE); sys.path.insert(0, os.path.join(CODE, "validation"))
import gfcgraph as G
from gfcgraph import families as F, subsets as U, blocks as BL, b4 as P4


def definition(fid="PLT", labels=("PLT001", "PLT002"), **over):
    d = {"schema": F.SCHEMA, "id": fid, "name": f"planted family {fid}", "status": "PROPOSAL", "in_default_runs": False, "fixture": f"family_{fid.lower()}",
         "catalogue": {"unit_labels": list(labels), "related_labels": [], "membership_table": "", "genes_table": ""},
         "l13": {"unit_name": f"{fid} unit", "other_labels": [], "trees": [], "pfam_rule": {"text": "x", "all_of": ["PF99999"], "any_of": []}, "table": f"{fid}_GROUPS_{{date}}.tsv", "origin_label": f"L13 {fid}_GROUPS", "table_order": 1},
         "cut": {"unit_prefix": fid, "extra_labels": [], "inv": [], "inv_root": "", "h1_names": [], "trees": {}, "slugs": []},
         "orthogroups": {"derived_from": "catalogue.unit_labels", "rule": "planted", "run_id": "planted run A", "table": "planted_orthogroups.tsv", "table_md5": "0" * 32, "ids": ["OGA", "OGB", "OGC"]},
         "domain_classes": {"default": "one", "options": {"one": ["PLANTDOM"], "two": ["PLANTDOM", "RING"]}, "pfam": {"PLANTDOM": ["PF99999"]}},
         "max_sequences": {"default": 50, "options": [50, 80]},
         "flagged_classes": [{"id": "planted_flag", "source": {"table": "t.tsv", "where": {"flag": "True"}}, "default": "out"}],
         "subset_rules": {"haplotype_partner": {"enabled": True, "min_members": 2}},
         "tree_jobs": {"priority": "1", "scope13": "all", "t2": [], "hold_over_cap": True, "min_free_mb": 1000},
         "outputs": {"tag": f"{fid}_planted", "work_root": f"X:\\planted_{fid}", "state_tag": f"{fid}_planted"}, "names": {"l28": "planted", "fc10_long": "planted family"}}
    d.update(over); return d


def write_def(folder, d, name=None):
    p = os.path.join(folder, name or d["id"] + F.SUFFIX)
    with open(p, "w", encoding="utf-8") as f:
        json.dump(d, f)
    return p


def write_tsv(path, cols, rows):
    with open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n"); w.writerow(cols); w.writerows(rows)
    return path


class TestLoader(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(); self.d = self.tmp.name

    def tearDown(self):
        self.tmp.cleanup()

    def refused(self, d, text, name=None):
        with self.assertRaises(F.FamilyDefinitionError) as c:
            F.load_family(write_def(self.d, d, name))
        self.assertIn(text, str(c.exception)); return str(c.exception)

    def test_POS_a_valid_definition_loads_and_answers_the_old_keys(self):
        f = F.load_family(write_def(self.d, definition())); self.assertEqual((f["fix"], f["unit_labels"], f.id), ("family_plt", ["PLT001", "PLT002"], "PLT")); self.assertEqual(len(f["definition_md5"]), 32)

    def test_NEG_wrong_id_is_refused_with_the_reason(self):
        self.refused(definition("plt"), "wrong id", "plt.family.json")                                   # lower case
        self.refused(definition("ALL"), "reserved")                                                        # reserved word
        self.refused(definition("PLT"), "the file name must be <id>", "XYZ.family.json")                   # id is not the file name
        self.refused(definition("A"), "wrong id", "A.family.json")                                         # too short
        with self.assertRaises(F.FamilyDefinitionError) as c:
            F.get("NOPE")
        self.assertIn("wrong id: unknown family 'NOPE'", str(c.exception)); self.assertIn("NOPE.family.json", str(c.exception)); self.assertIn("TRIM", str(c.exception))

    def test_NEG_overlapping_labels_are_refused_with_both_families_named(self):
        write_def(self.d, definition("AAA", ("PLT001", "PLT002"))); write_def(self.d, definition("BBB", ("PLT002", "PLT003")))
        with self.assertRaises(F.FamilyDefinitionError) as c:
            F.load_registry(self.d)
        m = str(c.exception); self.assertIn("overlapping labels", m); self.assertIn("PLT002", m); self.assertIn("AAA", m); self.assertIn("BBB", m)
        d = definition(); d["catalogue"]["related_labels"] = ["PLT002"]; self.refused(d, "overlapping labels")          # unit and related label of one family
        d = definition(labels=("PLT001", "PLT001")); self.refused(d, "repeats a label")

    def test_NEG_register_applies_the_cross_family_rule_to_the_live_registry(self):
        p = write_def(self.d, definition("ZZZ", ("GFC012",)))                    # GFC012 is a unit label of NLR
        with self.assertRaises(F.FamilyDefinitionError) as c:
            F.register(p)
        self.assertIn("overlapping labels", str(c.exception)); self.assertNotIn("ZZZ", F.ids())

    def test_NEG_missing_orthogroup_and_another_orthogroup_run_are_refused(self):
        t = write_tsv(os.path.join(self.d, "ogA.tsv"), ["Orthogroup", "Clarias_gariepinus", "Clarias_macrocephalus"], [["OGA", "g1, g2", "m1"], ["OGB", "g3", ""]])
        d = definition(); d["orthogroups"].update(table=t, table_md5=F._md5(t), ids=["OGA", "OGB", "OGC"]); f = F.load_family(write_def(self.d, d))
        with self.assertRaises(F.FamilyDefinitionError) as c:
            F.check_orthogroups(f)
        self.assertIn("missing orthogroup(s) OGC", str(c.exception)); self.assertIn("planted run A", str(c.exception))
        d["orthogroups"]["ids"] = ["OGA", "OGB"]; f = F.load_family(write_def(self.d, d)); self.assertEqual(F.check_orthogroups(f)["n_ids"], 2)
        t2 = write_tsv(os.path.join(self.d, "ogB.tsv"), ["Orthogroup", "Clarias_gariepinus", "Clarias_macrocephalus"], [["N0.HOG7", "g1, g2", "m1"]])
        with self.assertRaises(F.FamilyDefinitionError) as c:
            F.check_orthogroups(f, og_table=t2)
        self.assertIn("another orthogroup run", str(c.exception)); self.assertIn("rebuild-orthogroups", str(c.exception))
        d2 = definition(); d2["orthogroups"].pop("run_id"); self.refused(d2, "must name the orthogroup run")
        d3 = definition(); d3["orthogroups"]["derived_from"] = "hand list"; self.refused(d3, "never a hand list")

    def test_POS_the_snapshot_is_rebuilt_from_the_labels_when_the_orthogroup_run_changes(self):
        mem = write_tsv(os.path.join(self.d, "mem.tsv"), ["gfc_id", "hap", "gid"], [["PLT001", "Gar", "g1"], ["PLT001", "Gar", "g2"], ["PLT002", "Mac", "m1"], ["XXX001", "Gar", "g9"], ["PLT002", "Mac", "m5"]])
        genA = write_tsv(os.path.join(self.d, "genA.tsv"), ["hap", "gid", "og"], [["Gar", "g1", "OGA"], ["Gar", "g2", "OGA"], ["Mac", "m1", "OGB"], ["Gar", "g9", "OGZ"], ["Mac", "m5", ""]])
        ogA = write_tsv(os.path.join(self.d, "ogA.tsv"), ["Orthogroup", "Clarias_gariepinus", "Clarias_macrocephalus"], [["OGA", "g1, g2", ""], ["OGB", "", "m1"], ["OGZ", "g9", ""]])
        d = definition(); d["catalogue"].update(membership_table=mem, genes_table=genA); d["orthogroups"].update(table=ogA, ids=[]); p = write_def(self.d, d)
        og, per = F.rebuild_orthogroups(p, date="2026-12-01"); f = F.load_family(p)
        self.assertEqual((f["orthogroups"]["ids"], og["member_genes"], og["member_genes_without_orthogroup"]), (["OGA", "OGB"], 4, 1))      # OGZ belongs to another label: not taken
        self.assertEqual(og["single_haplotype_ids"], {"Gar": ["OGA"], "Mac": ["OGB"]}); self.assertEqual(F.check_orthogroups(f)["run_id"], "planted run A")
        # a later orthogroup run: other ids for the same genes. The old snapshot is refused; one rebuild from the labels gives the new ids.
        genB = write_tsv(os.path.join(self.d, "genB.tsv"), ["hap", "gid", "og"], [["Gar", "g1", "N0.HOG1"], ["Gar", "g2", "N0.HOG1"], ["Mac", "m1", "N0.HOG1"], ["Gar", "g9", "N0.HOG2"], ["Mac", "m5", "N0.HOG3"]])
        ogB = write_tsv(os.path.join(self.d, "ogB.tsv"), ["Orthogroup", "Clarias_gariepinus", "Clarias_macrocephalus"], [["N0.HOG1", "g1, g2", "m1"], ["N0.HOG2", "g9", ""], ["N0.HOG3", "", "m5"]])
        with self.assertRaises(F.FamilyDefinitionError):
            F.check_orthogroups(f, og_table=ogB)
        with self.assertRaises(F.FamilyDefinitionError) as c:                    # the genes table still carries run A: said, nothing written
            F.rebuild_orthogroups(p, og_table=ogB, run_id="planted run B")
        self.assertIn("another orthogroup run", str(c.exception)); self.assertEqual(F.load_family(p)["orthogroups"]["ids"], ["OGA", "OGB"])
        with open(p, encoding="utf-8") as fh:
            d = json.load(fh)
        d["catalogue"]["genes_table"] = genB; write_def(self.d, d)
        og, per = F.rebuild_orthogroups(p, og_table=ogB, run_id="planted run B", date="2026-12-02"); f = F.load_family(p)
        self.assertEqual((f["orthogroups"]["ids"], f["orthogroups"]["run_id"], f["unit_labels"]), (["N0.HOG1", "N0.HOG3"], "planted run B", ["PLT001", "PLT002"])); F.check_orthogroups(f)

    def test_NEG_domain_classes_switches_and_flagged_classes(self):
        d = definition(); d["domain_classes"]["options"]["one"] = ["NOPFAM"]; self.refused(d, "have no Pfam accessions")
        d = definition(); d["domain_classes"]["pfam"]["PLANTDOM"] = ["PF00059"]; self.refused(d, "in two domain classes")          # PF00059 is CTLD in the network settings
        d = definition(); d["domain_classes"]["default"] = "three"; self.refused(d, "is not one of the options")
        d = definition(); d["flagged_classes"][0]["source"] = {"genes": ["g1"]}; self.refused(d, "not a hand list")
        f = F.load_family(write_def(self.d, definition()))
        with self.assertRaises(F.FamilyDefinitionError):
            F.resolve_switches(f, domain_classes="nine")
        with self.assertRaises(F.FamilyDefinitionError):
            F.resolve_switches(f, flagged={"other_class": "in"})
        s = F.resolve_switches(f); self.assertEqual((s["domain_classes"], s["max_sequences"], s["flagged"]), (["PLANTDOM"], 50, {"planted_flag": "out"}))
        s = F.resolve_switches(f, "two", 80, "in"); self.assertEqual((s["domain_classes"], s["max_sequences"], s["flagged"]), (["PLANTDOM", "RING"], 80, {"planted_flag": "in"}))
        self.assertTrue(all("PROPOSAL" in r["status"] for r in s["report"])); self.assertEqual([r["is_default"] for r in s["report"]], [False, False, False, True] + [True] * 7)          # 0.7.5 (L64 fix round): rows 5-11 = the seven explicit pipeline settings (families.PIPELINE_DEFAULTS), at their defaults here


class TestRecordValues(unittest.TestCase):
    def test_registry_gives_TRIM_and_CTL_the_values_of_the_code_before_L58(self):
        import b2_family_repertoire as B2, b5_og_network_subsets as B5, b4_rebuilt_trees as B4C, cut_family_fixtures as CF
        self.assertEqual({k: (B2.FAMILIES[k]["fix"], B2.FAMILIES[k]["unit_labels"]) for k in ("TRIM", "CTL")}, {"TRIM": ("family_trim", ["GFC007", "GFC008", "GFC009"]), "CTL": ("family_ctl", ["GFC003", "GFC005"])})
        self.assertEqual({k: B5.DOMAIN_CLASSES[k] for k in ("CTL", "TRIM")}, {"CTL": ["CTLD"], "TRIM": ["RING", "Bbox", "PRY", "SPRY"]}); self.assertEqual({k: B5.MAX_SEQUENCES[k] for k in ("CTL", "TRIM")}, {"CTL": 600, "TRIM": 450})
        for k in ("TRIM", "CTL"):
            self.assertEqual((B2.out_dir(k), B5.net_dir_of(k), B5.sub_dir_of(k), F.results_dir(k, "rebuilt_trees")), (B2.OUT, B5.NET, B5.SUB, B4C.OUT))
            self.assertEqual(F.get(k)["l13"]["origin_label"], "L13 TRIM16_CTL_GROUPS"); self.assertFalse(F.get(k)["subset_rules"]["haplotype_partner"]["enabled"]); self.assertEqual(F.get(k)["flagged_classes"], [])
            self.assertEqual(F.get(k)["status"], "of_record"); self.assertTrue(all(r["is_default"] for r in F.resolve_switches(F.get(k))["report"]))
        self.assertEqual({f: {k: v for k, v in CF.FAM[f].items() if k in CF.FAM_BEFORE_L58[f]} for f in CF.FAM_BEFORE_L58}, CF.FAM_BEFORE_L58)
        self.assertEqual((F.default_ids(), F.ordered_default_ids(), B2.default_families()), (["CTL", "TRIM"], ["TRIM", "CTL"], ["CTL", "TRIM"]))      # sorted(FAMILIES) of before = CTL, TRIM
        self.assertEqual((F.get("TRIM")["tree_jobs"]["scope13"], F.get("TRIM")["tree_jobs"]["t2"], F.get("CTL")["tree_jobs"]["scope13"], F.get("CTL")["tree_jobs"]["t2"]), (["TRIM_S01", "TRIM_S02", "TRIM_S03", "TRIM_S04"], ["TRIM_S01"], "all", ["CTL_S01"]))

    def test_NLR_is_a_PROPOSAL_named_only_on_request_with_its_own_folders(self):
        n = F.get("NLR"); self.assertEqual((n["status"], n["in_default_runs"], n["unit_labels"], n["fixture"]), ("PROPOSAL", False, ["GFC012", "GFC015"], "family_nlr")); self.assertNotIn("NLR", F.default_ids())
        s = F.resolve_switches(n); self.assertEqual((s["domain_classes"], s["max_sequences"], s["flagged"]), (["NACHT", "FISNA", "LRR", "PYD", "CARD"], 450, {"immune_catalogue_only": "out"}))
        self.assertTrue(all(r["status"].startswith("PROPOSAL") for r in s["report"])); self.assertTrue(n["subset_rules"]["haplotype_partner"]["enabled"])
        for kind in ("tree_inputs", "og_network", "rebuilt_trees"):
            self.assertIn("NLR", os.path.basename(F.results_dir("NLR", kind))); self.assertNotEqual(F.results_dir("NLR", kind), F.results_dir("TRIM", kind))
        self.assertEqual(n["orthogroups"]["derived_from"], "catalogue.unit_labels"); self.assertTrue(n["orthogroups"]["run_id"]); self.assertIn("OG0000412", n["orthogroups"]["single_haplotype_ids"]["Gar"]); self.assertIn("OG0000177", n["orthogroups"]["single_haplotype_ids"]["Mac"])

    def test_versions(self):
        self.assertEqual(G.__version__, "0.7.6"); self.assertEqual(P4.GFCGRAPH_VERSION, "0.7.6")


class FakeNet:
    """a planted group network: similarity given per pair of groups (within a group 0.9), NEG- floor 0.1"""
    def __init__(self, groups, cross):
        import numpy as np
        self.seqs = {}; self.og_of = {}; self.rev = []
        for g, (hap, n) in groups.items():
            for i in range(n):
                h = hap if hap in ("Gar", "Mac") else ("Gar", "Mac")[i % 2] if hap == "mixed" else ""
                s = f"{g}_{i}"; self.seqs[s] = dict(catalogue=bool(h), hap=h, species="Clarias_gariepinus" if h == "Gar" else "Clarias_macrocephalus" if h == "Mac" else "Out_sp")
                self.og_of[s] = "OG_" + g; self.rev.append(dict(seq_id=s, revised_group=g))
        ids = list(self.seqs); self.pos = {s: i for i, s in enumerate(ids)}; self.Jp = np.zeros((len(ids), len(ids)))
        for a in ids:
            for b in ids:
                ga, gb = a.rsplit("_", 1)[0], b.rsplit("_", 1)[0]
                self.Jp[self.pos[a], self.pos[b]] = 0.9 if ga == gb else cross.get((ga, gb), cross.get((gb, ga), 0.0))
        self.floor = {5: 0.1}; self.S = {"primary_k": 5, "joint_min_frac_related": 0.5, "joint_min_frac_closer": 0.2}; self.arch = {}; self.edges_og = []


class TestHaplotypePartnerRule(unittest.TestCase):
    """gfcgraph 0.7.3: the rule after the verifier (Y05). Planted cases a-f of v05_haplotype_partner.py as tests.
    FakeNet: similarity within a group 0.9; given per pair of groups otherwise; NEG- floor 0.1."""
    def run_rule(self, groups, cross, hp=None, edges=(), **kw):
        N = FakeNet(groups, cross); rep = {}; N.edges_og = [dict(kind="evolution", metric="groups_shared_planted", value="1", og_a=min("OG_" + a, "OG_" + b), og_b=max("OG_" + a, "OG_" + b), detail="") for a, b in edges]; hp = dict({"enabled": True, "min_members": 2}, **kw) if hp is None else hp
        subs, links, g, near = U.define_subsets(N, N.rev, haplotype_partner=hp, report=rep)
        return {frozenset(x["groups"]) for x in subs}, links, rep

    def test_a_POS_true_split_pair_is_joined_and_the_join_is_reported_with_sizes(self):
        subs, links, rep = self.run_rule({"G1": ("Gar", 3), "C1": ("Mac", 3), "OUT": ("", 3)}, {("G1", "C1"): 0.5, ("OUT", "G1"): 0.3})
        self.assertIn(frozenset(["G1", "C1"]), subs); self.assertEqual(rep["joined_by_this_rule"], [["C1", "G1"]]); j = rep["joins"][0]
        self.assertEqual((j["sequences_a"], j["sequences_b"], j["sequences_after"], j["groups_after"]), (3, 3, 6, 2)); self.assertEqual(rep["possible_opposite_haplotype_pairs"], 1)
        row = next(l for l in links if {l["group_a"], l["group_b"]} == {"G1", "C1"}); self.assertTrue(row["joint"]); self.assertIn("among all groups", row["evidence"])

    def test_b_NEG_a_closer_mixed_group_vetoes_the_join(self):
        subs, links, rep = self.run_rule({"G1": ("Gar", 3), "C1": ("Mac", 3), "MX": ("mixed", 4)}, {("G1", "MX"): 0.8, ("G1", "C1"): 0.6})
        self.assertNotIn(frozenset(["G1", "C1"]), subs); self.assertEqual(rep["joined_by_this_rule"], []); self.assertFalse(any(l["joint"] for l in links))
        self.assertTrue(any(x["pair"] == ["C1", "G1"] and "best partner of G1 is MX" in x["reason"] for x in rep["not_joined"]))

    def test_c_NEG_three_way_tie_is_refused_and_reported_not_decided_by_name(self):
        subs, links, rep = self.run_rule({"G1": ("Gar", 3), "C1": ("Mac", 3), "C2": ("Mac", 3)}, {("G1", "C1"): 0.5, ("G1", "C2"): 0.5})
        self.assertEqual(rep["joined_by_this_rule"], []); self.assertEqual(subs, {frozenset([g]) for g in ("G1", "C1", "C2")})
        self.assertEqual(rep["groups_with_a_tied_best_partner"], {"G1": ["C1", "C2"]}); self.assertEqual(sorted(x["pair"] for x in rep["not_joined"] if "tie" in x["reason"]), [["C1", "G1"], ["C2", "G1"]])

    def test_c2_NEG_two_to_one_tie_is_refused(self):
        subs, links, rep = self.run_rule({"G1": ("Gar", 3), "G2": ("Gar", 3), "C1": ("Mac", 3)}, {("G1", "C1"): 0.5, ("G2", "C1"): 0.5})
        self.assertEqual(rep["joined_by_this_rule"], []); self.assertEqual(rep["groups_with_a_tied_best_partner"], {"C1": ["G1", "G2"]}); self.assertEqual(len(subs), 3)

    def test_d_POS_two_Gar_only_groups_for_one_Mac_only_group_only_the_better_pair_is_joined(self):
        subs, links, rep = self.run_rule({"G1": ("Gar", 3), "G2": ("Gar", 3), "C1": ("Mac", 3)}, {("G1", "C1"): 0.6, ("G2", "C1"): 0.4})
        self.assertEqual(rep["joined_by_this_rule"], [["C1", "G1"]]); self.assertIn(frozenset(["G2"]), subs); self.assertTrue(any(x["pair"] == ["C1", "G2"] and "best partner of C1 is G1" in x["reason"] for x in rep["not_joined"]))

    def test_e_NEG_singletons_below_min_members_are_not_joined_and_min_members_is_a_setting(self):
        g = {"G1": ("Gar", 1), "C1": ("Mac", 1)}; c = {("G1", "C1"): 0.8}
        subs, links, rep = self.run_rule(g, c); self.assertEqual((rep["joined_by_this_rule"], rep["haplotype_specific_groups"]), ([], {}))
        subs, links, rep = self.run_rule(g, c, min_members=1); self.assertEqual(rep["joined_by_this_rule"], [["C1", "G1"]])

    def test_f_size_check_is_binding_and_a_join_merges_whole_components_which_is_reported(self):
        # G1 is joint (joint rule, through planted evolutionary evidence) with the mixed group M1, C1 with the mixed group M2; G1 and C1 are each other's closest group
        g = {"G1": ("Gar", 3), "M1": ("mixed", 4), "C1": ("Mac", 3), "M2": ("mixed", 4)}; c = {("G1", "M1"): 0.3, ("C1", "M2"): 0.3, ("G1", "C1"): 0.5}; e = (("G1", "M1"), ("C1", "M2"))
        base, _, _ = self.run_rule(g, c, hp={"enabled": False}, edges=e); self.assertEqual(base, {frozenset(["C1", "M2"]), frozenset(["G1", "M1"])})
        subs, links, rep = self.run_rule(g, c, edges=e, max_sequences=20); self.assertEqual(subs, {frozenset(g)}); j = rep["joins"][0]
        self.assertEqual((j["sequences_a"], j["sequences_b"], j["sequences_after"], j["groups_after"], j["size_check"]), (7, 7, 14, 4, 20)); self.assertIn("merges two joint-rule components", j["note"])
        subs, links, rep = self.run_rule(g, c, edges=e, max_sequences=10)                      # 14 > 10: the join is NOT made, and it is listed
        self.assertEqual(subs, {frozenset(["C1", "M2"]), frozenset(["G1", "M1"])}); self.assertEqual(rep["joined_by_this_rule"], []); self.assertEqual(rep["size_check_binding"], 10)
        self.assertTrue(any("size check" in x["reason"] and x["sequences_a"] + x["sequences_b"] == 14 for x in rep["not_joined"]))

    def test_control_uses_the_same_criteria_and_gives_denominators(self):
        g = {"G1": ("Gar", 3), "G2": ("Gar", 3), "C1": ("Mac", 3), "C2": ("Mac", 2)}; c = {("G1", "G2"): 0.5, ("C1", "C2"): 0.4, ("G1", "C1"): 0.3}
        subs, links, rep = self.run_rule(g, c)                       # each Gar-only group is the other's best partner (same haplotype): control pair, never joined
        self.assertEqual(rep["CONTROL_reciprocal_best_same_haplotype_pairs"], [["C1", "C2"], ["G1", "G2"]]); self.assertEqual((rep["CONTROL_possible_same_haplotype_pairs"], rep["possible_opposite_haplotype_pairs"]), (2, 4))
        self.assertEqual((rep["CONTROL_same_haplotype_pairs_meeting_criteria_1_to_3"], rep["opposite_haplotype_pairs_meeting_criteria_1_to_3"]), (2, 1)); self.assertEqual(rep["joined_by_this_rule"], []); self.assertFalse(any(l["joint"] for l in links))

    def test_NEG_rule_off_is_the_code_path_of_the_record(self):
        g = {"G1": ("Gar", 3), "C1": ("Mac", 3)}; c = {("G1", "C1"): 0.5}
        off, links, rep = self.run_rule(g, c, hp={"enabled": False}); self.assertEqual((off, rep["enabled"]), ({frozenset(["G1"]), frozenset(["C1"])}, False))
        N = FakeNet(g, c); self.assertEqual(U.define_subsets(N, N.rev)[1], links)


def setUpModule():          # 0.7.6: the planted family path below pins the outcomes of the scheme of 0.7.0 - 0.7.5 (loss-aware roots), which stays selectable by name
    P4.ROOT_RULE_DEFAULT = "H19_loss_aware_2026-12-01"


def tearDownModule():
    P4.ROOT_RULE_DEFAULT = "author_2026-11-29"


class TestPlantedFamilyPath(unittest.TestCase):
    """family PLT = a definition file outside the registry folder, three orthogroups, one planted tree per orthogroup (17-taxon species tree of the fixtures):
       PLT_S01 (OGA) duplication BEFORE the Gar-Mac split, both paralogues kept     -> two groups {G1, M1}, {G2, M2}
       PLT_S02 (OGB) duplication on the Gar tip, no Mac copy (species-only)           -> one Gar-only group {G1, G2}
       PLT_S03 (OGC) duplication before the split under the support rule (residual)  -> one residual group, never written stable"""
    @classmethod
    def setUpClass(cls):
        import b4_planted_cells as PC
        cls.PC = PC; cls.tmp = tempfile.TemporaryDirectory(); d = cls.tmp.name
        cls.fam = F.register(write_def(d, definition()))
        st = PC.species_tree(); sides = PC.side_sets(st)
        with open(PC.SPTREE, encoding="utf-8") as f:
            st_txt = f.read()
        spec = {"PLT_S01": ("N12", frozenset(), False, [["G1", "M1"], ["G2", "M2"]]), "PLT_S02": (PC.GAR, frozenset([PC.MAC]), False, [["G1", "G2"]]), "PLT_S03": ("N12", frozenset(), True, [["G1", "M1"], ["G2", "M2"]])}
        cls.res = {}; cls.run_dir = os.path.join(d, "PLT_RUN"); os.makedirs(cls.run_dir); copies = []
        for i, (sid, (X, drop, lowsup, exp_tags)) in enumerate(sorted(spec.items())):
            rng = random.Random(20261201 + i); body = PC.build(st, st.root, X, None, lowsup, False, rng, [0], drop, sides); body = body[0] if isinstance(body, tuple) else body
            nwk = body.rsplit(":", 1)[0] + ";"; labs = [x.split(":")[0].lstrip("(") for x in nwk.replace(")", ",").split(",") if "|" in x]; tags = {l: PC.tag_of(l) for l in labs if PC.tag_of(l)}
            t = dict(newick=nwk, expected=[e for e in (sorted(l for l, tg in tags.items() if tg in s) for s in exp_tags) if e]); wd = os.path.join(d, sid); os.makedirs(wd)
            cls.res[sid] = (PC.run_tree(t, wd, st_txt), tags)
            for c in cls.res[sid][0]["result"]["copies"]:
                copies.append(dict(c, subset_id=sid))
        r0 = cls.res["PLT_S01"][0]["result"]; cols = ["subset_id", "copy_id", "group", "group_kind", "assignment_state", "state", "scheme"]
        write_tsv(os.path.join(cls.run_dir, f"B4_copies_{cls.fam.id}.tsv"), cols, [[c.get(k, "") for k in cols] for c in copies])
        with open(os.path.join(cls.run_dir, f"B4_run_info_{cls.fam.id}.json"), "w", encoding="utf-8") as f:
            json.dump(dict(family=cls.fam.id, gfcgraph_version=G.__version__, root_set=P4.ROOT_SET_CORE, residual_scope=P4.RESIDUAL_SCOPE), f)
        cls.copies = copies; cls.scheme = r0["scheme"]

    @classmethod
    def tearDownClass(cls):
        F.unregister("PLT"); cls.tmp.cleanup()

    def test_POS_duplication_before_the_Gar_Mac_split_gives_two_groups_each_with_one_Gar_and_one_Mac_copy(self):
        r, tags = self.res["PLT_S01"]; self.assertEqual(r["core"], "RIGHT"); self.assertEqual((r["n_groups"], r["residual_groups"]), (2, 0))
        self.assertEqual(sorted(sorted(c["copy_id"][:3] for c in self.copies if c["subset_id"] == "PLT_S01" and c["group"] == g) for g in {c["group"] for c in self.copies if c["subset_id"] == "PLT_S01"}), [["Gar", "Mac"], ["Gar", "Mac"]])
        self.assertEqual(r["states"], {"assigned_root_stable_group": 4})

    def test_POS_species_only_group_is_one_Gar_only_group(self):
        r, tags = self.res["PLT_S02"]; self.assertEqual(r["core"], "RIGHT"); self.assertEqual((r["n_groups"], r["residual_groups"]), (1, 0)); self.assertEqual(sorted(tags.values()), ["G1", "G2"])
        self.assertEqual({c["copy_id"][:3] for c in self.copies if c["subset_id"] == "PLT_S02"}, {"Gar"}); self.assertEqual(len({c["group"] for c in self.copies if c["subset_id"] == "PLT_S02"}), 1)

    def test_NEG_residual_case_is_returned_as_residual_never_as_a_stable_group(self):
        r, tags = self.res["PLT_S03"]; self.assertEqual(r["core"], "RESIDUAL"); cp = [c for c in self.copies if c["subset_id"] == "PLT_S03"]
        self.assertEqual(({c["group_kind"] for c in cp}, {c["assignment_state"] for c in cp}, len(cp)), ({"residual"}, {"in_residual_group"}, 4)); self.assertEqual({c["group_stability"] for c in cp}, {P4.RESIDUAL_TEXT})

    def test_no_planted_tree_gives_a_wrong_and_stable_group(self):
        self.assertNotIn("WRONG_STABLE", {r["core"] for r, _ in self.res.values()})

    def test_file_names_and_scheme_carry_the_family_id_and_version_and_the_reader_check_accepts_the_family(self):
        self.assertEqual(sorted(os.listdir(self.run_dir)), ["B4_copies_PLT.tsv", "B4_run_info_PLT.json"]); self.assertEqual(list(G.run_info(self.run_dir)), ["PLT"])
        self.assertEqual(G.assert_run_compatible(self.run_dir)["PLT"]["gfcgraph_version"], "0.7.6"); self.assertIn("gfcgraph_0.7.6", self.scheme)
        for kind in ("tree_inputs", "og_network", "rebuilt_trees"):
            self.assertTrue(F.results_dir("PLT", kind).endswith(f"{kind}_PLT_planted"))
        self.assertTrue(F.subsets_dir("PLT").endswith(os.path.join("tree_inputs_PLT_planted", "subsets"))); self.assertEqual(F.work_root("PLT"), "X:\\planted_PLT")

    def test_the_registered_family_is_seen_by_the_scripts_without_a_code_edit(self):
        import b2_family_repertoire as B2, b5_og_network_subsets as B5
        self.assertIs(B2.FAMILIES, F.registry()); self.assertTrue("PLT" in B2.FAMILIES); self.assertEqual((B2.FAMILIES["PLT"]["fix"], B2.FAMILIES["PLT"]["unit_labels"]), ("family_plt", ["PLT001", "PLT002"])); self.assertNotIn("PLT", B2.default_families())
        self.assertTrue(B5.sub_dir_of("PLT").endswith(os.path.join("tree_inputs_PLT_planted", "subsets"))); self.assertEqual(F.parse_ids("TRIM,PLT"), ["TRIM", "PLT"])


class TestRunCheck(unittest.TestCase):
    def folder(self, root, name, fams):
        d = os.path.join(root, name); os.makedirs(d)
        for fam, ver in fams.items():
            write_tsv(os.path.join(d, f"B4_copies_{fam}.tsv"), ["copy_id", "group_kind", "assignment_state"], [["Gar:x", "hog", "assigned_root_stable_group"]])
            with open(os.path.join(d, f"B4_run_info_{fam}.json"), "w", encoding="utf-8") as f:
                json.dump(dict(gfcgraph_version=ver, root_set="every_loss_aware_root", residual_scope="core_roots_all_configs"), f)
        return d

    def test_mixed_versions_are_refused_and_equal_versions_pass(self):
        with tempfile.TemporaryDirectory() as t:
            a = self.folder(t, "T1_071", {"TRIM": "0.7.1", "CTL": "0.7.1"}); b = self.folder(t, "T2_072", {"TRIM": "0.7.2", "CTL": "0.7.2"}); n = self.folder(t, "NLR_072", {"NLR": "0.7.2"})
            c = self.folder(t, "T2_071", {"TRIM": "0.7.1", "CTL": "0.7.1"}); m = self.folder(t, "MIX", {"TRIM": "0.7.1", "NLR": "0.7.2"}); old = self.folder(t, "OLD", {"TRIM": "0.6.0"})
            self.assertEqual(sorted(G.assert_run_compatible(a, same_as=[c])), ["CTL", "TRIM"]); self.assertEqual(list(G.assert_run_compatible(n)), ["NLR"]); G.assert_run_compatible(a)       # the 0.7.1 record alone is still readable
            for run, other, text in ((a, b, "gfcgraph_version differs"), (n, a, "gfcgraph_version differs between NLR_072"), (a, n, "gfcgraph_version differs between T1_071")):
                with self.assertRaises(G.RunIncompatible) as e:
                    G.assert_run_compatible(run, same_as=[other])
                self.assertIn(text, str(e.exception))
            with self.assertRaises(G.RunIncompatible) as e:                         # two versions inside one folder
                G.assert_run_compatible(m)
            self.assertIn("differs between the families of MIX", str(e.exception))
            with self.assertRaises(G.RunIncompatible):
                G.assert_run_compatible(old)
            self.assertEqual(list(G.assert_run_compatible(n, same_as=[a], accept_equivalent=True)), ["NLR"])          # opt-in only; 0.7.1 / 0.7.2 differ in the version token alone
            with self.assertRaises(G.RunIncompatible):
                G.assert_run_compatible(n, same_as=[old], accept_equivalent=True)

    def test_partial_family_overlap_does_not_hide_a_different_scheme(self):
        """verifier Y07: record {TRIM, CTL 0.7.1} against a same_as folder {TRIM 0.7.1, NLR 0.7.2} or {TRIM 0.7.1, NLR other residual scope}"""
        import json as J
        with tempfile.TemporaryDirectory() as t:
            rec = self.folder(t, "REC", {"TRIM": "0.7.1", "CTL": "0.7.1"}); mixv = self.folder(t, "MIXV", {"TRIM": "0.7.1", "NLR": "0.7.2"}); mixs = self.folder(t, "MIXS", {"TRIM": "0.7.1", "NLR": "0.7.1"})
            pth = os.path.join(mixs, "B4_run_info_NLR.json")
            with open(pth, encoding="utf-8") as f:
                d = J.load(f)
            d["residual_scope"] = "residual_tree_as_delivered"
            with open(pth, "w", encoding="utf-8") as f:
                J.dump(d, f)
            for other, text in ((mixv, "gfcgraph_version differs between the families of MIXV"), (mixs, "residual_scope differs between the families of MIXS")):
                with self.assertRaises(G.RunIncompatible) as e:
                    G.assert_run_compatible(rec, same_as=[other])
                self.assertIn(text, str(e.exception))
            self.assertEqual(sorted(G.assert_run_compatible(rec, same_as=[mixv], accept_equivalent=True)), ["CTL", "TRIM"])          # versions only, by the opt-in
            with self.assertRaises(G.RunIncompatible):                                 # another residual scope is never equivalent
                G.assert_run_compatible(rec, same_as=[mixs], accept_equivalent=True)
            from gfcgraph import runcheck as RC
            self.assertIn("T1 17-taxon", RC.EQUIVALENT_NOTE); self.assertIn("T2 and 13 taxa were not recomputed", RC.EQUIVALENT_NOTE); self.assertEqual(RC.EQUIVALENT, (("0.7.1", "0.7.2", "0.7.3", "0.7.4", "0.7.5"),))


class TestBlocks(unittest.TestCase):
    def test_known_answer_on_a_planted_alignment(self):
        n = 100; full = "A" * n; aln = {"full": full, "n_only": "A" * 40 + "-" * 60, "c_only": "-" * 55 + "A" * 45, "short_both": "A" * 20 + "-" * 50 + "A" * 30, "at055": "A" * 55 + "-" * 45, "empty": "-" * n}
        r = {x["leaf_id"]: x for x in BL.block_occupancy(aln)}
        self.assertEqual({k: v["fragment_flag_PROPOSAL"] for k, v in r.items()}, {"full": "no", "n_only": "N-terminal only (t 0.50; t 0.60)", "c_only": "C-terminal only (t 0.50; t 0.60)",
                                                                           "short_both": "short, both ends (t 0.60)", "at055": "N-terminal only (t 0.60)", "empty": "no residues (t 0.50; t 0.60)"})
        self.assertEqual((r["n_only"]["N_half_occupancy"], r["n_only"]["C_half_occupancy"], r["n_only"]["first_col"], r["n_only"]["last_col"], r["n_only"]["residue_share_of_longest"]), (0.8, 0.0, 1, 40, 0.4))
        self.assertEqual((r["c_only"]["Q1_occupancy"], r["c_only"]["Q2_occupancy"], r["c_only"]["Q3_occupancy"], r["c_only"]["Q4_occupancy"], r["c_only"]["part"]), (0.0, 0.0, 0.8, 1.0, "C-terminal only"))
        self.assertEqual((r["at055"]["fragment_at_t0.50"], r["at055"]["fragment_at_t0.60"]), (False, True)); self.assertEqual(len(r), len(aln))          # nothing is filtered: one row per sequence
        with self.assertRaises(ValueError):
            BL.block_occupancy({"a": "AAA", "b": "AA"})

    def test_family_table_keeps_every_sequence_and_names_missing_alignments(self):
        with tempfile.TemporaryDirectory() as t:
            p = os.path.join(t, "PLT_S01_17taxa_T1.trim.faa")
            with open(p, "w", encoding="utf-8") as f:
                f.write(">L1\nAAAAAAAAAA\n>L2\nAAAA------\n")
            out, n, missing = BL.family_table("PLT", [("PLT_S01_17taxa_T1", "PLT_S01", p), ("PLT_S02_17taxa_T1", "PLT_S02", os.path.join(t, "none.faa"))],
                                              [dict(subset_id="PLT_S01", leaf_id="L2", seq_id="s2", copy_id="Gar:x", species="Clarias_gariepinus", tier="A")], os.path.join(t, "PLT_block_occupancy.tsv"))
            rows = list(F._rows(out)); self.assertEqual((n, missing, len(rows)), (2, ["PLT_S02_17taxa_T1"], 2)); self.assertIn("fragment_flag_PROPOSAL", rows[0]); self.assertNotIn("fragment model", rows[0]); 
            with open(out, encoding="utf-8") as fh:
                self.assertIn("NOT VALIDATED", fh.readline())
            self.assertEqual([(r["leaf_id"], r["copy_id"], r["fragment_flag_PROPOSAL"]) for r in rows], [("L1", "", "no"), ("L2", "Gar:x", "N-terminal only (t 0.50; t 0.60)")])


class TestFlaggedClass(unittest.TestCase):
    def test_tokens_layers_and_membership(self):
        import b2_family_repertoire as B2
        from gfcgraph import eligibility as E
        tok = "flagged class immune_catalogue_only (rule of the family definition NLR; not a catalogue label)"
        self.assertEqual(B2.flagged_of(tok), (["immune_catalogue_only"], True)); self.assertEqual(B2.flagged_of(tok + " | run-1 orthogroup of a member (OG0000002)"), (["immune_catalogue_only"], False))
        self.assertEqual(B2.flagged_of("W33 genome member GFC012 (name + orthogroup (M046))"), ([], False))
        L, win = B2.layers_of(tok, ["GFC012", "GFC015"]); self.assertEqual((L, win), ({"flagged_class"}, False)); self.assertEqual(E.membership_state(L, win)[0], "candidate")          # never 'supported': no unit label
        L, win = B2.layers_of("W33 genome member GFC012 (name + orthogroup (M046)) | " + tok, ["GFC012", "GFC015"]); self.assertEqual(E.membership_state(L, win)[0], "supported")


class TestReaders(unittest.TestCase):
    def old(self, path, name):
        import importlib.machinery
        ld = importlib.machinery.SourceFileLoader(name, path); spec = importlib.util.spec_from_loader(name, ld); m = importlib.util.module_from_spec(spec); ld.exec_module(m); return m

    def test_L22_fc10_takes_NLR_from_the_registry_and_keeps_TRIM_CTL(self):
        code = os.path.join(WL, "L22_FC10_microsynteny_hog_glyphs", "code"); sys.path.insert(0, code)
        try:
            from fc10 import config as C
            old = self.old(os.path.join(code, "fc10", "config.py_before_L58"), "fc10_config_before_L58")
        finally:
            sys.path.remove(code)
        for k in ("TRIM", "CTL", "SYN"):
            self.assertEqual((C.FAMILY_NAME[k], C.FAMILY_SHORT[k], C.LEGACY_KEYWORDS[k]), (old.FAMILY_NAME[k], old.FAMILY_SHORT[k], old.LEGACY_KEYWORDS[k]))
        for k in ("TRIM", "CTL"):
            a, b = C.paths(k), old.paths(k); a.pop("family"); b.pop("family"); self.assertEqual({x: os.path.normpath(v) if isinstance(v, str) and x != "assignment_run" and v else v for x, v in a.items()}, {x: os.path.normpath(v) if isinstance(v, str) and x != "assignment_run" and v else v for x, v in b.items()})
        self.assertEqual((C.FAMILIES, C.CANDIDATE_LEGACY["TRIM"], C.CANDIDATE_LEGACY["CTL"]), (("TRIM", "CTL"), "ubiquitin-protein ligase trim16-like", "c-type lectin domain"))
        self.assertIn("NLR", C.ALL_FAMILIES); self.assertEqual(C.FAMILY_SHORT["NLR"], "NLR family"); p = C.paths("NLR")
        self.assertTrue(all("NLR_2026-12-01" in p[k] and "TRIM_CTL" not in p[k] for k in C.FAMILY_FOLDER_KEYS)); self.assertIn("NLR_candidates.tsv", p["catalogue"]); self.assertIn("0.3.1", C.VERSION)

    def test_L28_takes_NLR_from_the_registry_and_keeps_TRIM_CTL(self):
        code = os.path.join(WL, "L28_duplication_age_bracketed", "code"); sys.path.insert(0, code)
        try:
            import l28_lib as L
        finally:
            sys.path.remove(code)
        self.assertEqual(({k: L.FAMS[k] for k in ("TRIM", "CTL")}, {k: L.FAMNAME[k] for k in ("TRIM", "CTL")}), ({"TRIM": "trim", "CTL": "ctl"}, {"TRIM": "TRIM16-like", "CTL": "C-type lectin"}))
        self.assertEqual((L.FAMS["NLR"], L.FAMNAME["NLR"], L.DEFAULT_FAMILIES), ("nlr", "NLR", ("TRIM", "CTL")))
        for k in ("TRIM", "CTL"):
            self.assertEqual((os.path.normpath(L.sub_dir(k)), os.path.normpath(L.b4_root(k)), L.trees_dir(k)), (os.path.normpath(L.SUB), os.path.normpath(L.B4ROOT), r"D:\_WL_tree_rebuild_TRIM_CTL_2026-11-29\b4_trees"))
        self.assertIn("NLR_2026-12-01", L.sub_dir("NLR")); self.assertIn("rebuilt_trees_NLR_2026-12-01", L.b4_root("NLR")); self.assertEqual(L.LIFTON_FIX.format(fam=L.FAMS["NLR"], hap="Gar").split(os.sep)[-2], "family_nlr")

    def test_L35_reads_the_family_through_B2_FAMILIES_which_answers_for_NLR(self):
        import b2_family_repertoire as B2                       # L35 hogweave is NOT edited by this lane (its fix round is running): graphlayer / run_hogweave read these two keys
        self.assertEqual((B2.FAMILIES["NLR"]["fix"], B2.FAMILIES["NLR"]["unit_labels"]), ("family_nlr", ["GFC012", "GFC015"]))


class TestFixRound_0_7_3(unittest.TestCase):
    """one test per fix of the round after the verifier (2026-12-01)"""
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(); self.d = self.tmp.name

    def tearDown(self):
        self.tmp.cleanup()

    def refused(self, d, text):
        with self.assertRaises(F.FamilyDefinitionError) as c:
            F.load_family(write_def(self.d, d))
        self.assertIn(text, str(c.exception))

    def test_fix1_one_strict_command_line(self):
        ok = F.script_args("x.py", flags=("--overwrite",), argv=["x.py", "--family=NLR"]); self.assertEqual((ok.family_ids, ok.family_given), (["NLR"], True))
        argv = ["x.py", "--family=NLR", "--overwrite"]; F.script_args("x.py", flags=("--overwrite",), argv=argv); self.assertEqual(argv, ["x.py", "--family", "NLR", "--overwrite"])          # canonical form for code that reads argv
        self.assertEqual(F.script_args("x.py", argv=["x.py", "--family", "TRIM,NLR"]).family_ids, ["TRIM", "NLR"]); d = F.script_args("x.py", argv=["x.py"]); self.assertEqual((d.family_ids, d.family_given), (["TRIM", "CTL"], False))
        import contextlib, io
        for bad in (["--Family", "NLR"], ["--family"], ["--family", "NOPE"], ["--famly=NLR"], ["--fam", "NLR"], ["--family", "--overwrite"], ["--family="], ["NLR"], ["--overwrit"]):
            with self.subTest(argv=bad), contextlib.redirect_stderr(io.StringIO()) as err, self.assertRaises(SystemExit) as c:
                F.script_args("x.py", flags=("--overwrite",), argv=["x.py"] + bad)
            self.assertEqual(c.exception.code, 2); self.assertTrue(err.getvalue())
        m = F.script_args("l14", modes=("plan", "run-local"), valued=("--only",), flags=("--dry-run",), argv=["l14", "plan", "--dry-run", "--family=NLR"]); self.assertEqual((m.mode, m.dry_run, m.family_ids), ("plan", True, ["NLR"]))
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            F.script_args("l14", modes=("plan",), argv=["l14", "replan"])
        existing = os.path.join(self.d, "domains.cut.tsv"); open(existing, "w").close()
        with contextlib.redirect_stderr(io.StringIO()) as err, self.assertRaises(SystemExit) as c:
            F.refuse_overwrite([existing], False, "the domain cut of a frozen fixture")
        self.assertEqual(c.exception.code, 2); self.assertIn("--overwrite", err.getvalue()); F.refuse_overwrite([existing], True, "x"); F.refuse_overwrite([existing + ".absent"], False, "x")
        for rel, calls in (("L08_copy_catalogue_hog_graph/code/validation/cut_domains.py", 1), ("L08_copy_catalogue_hog_graph/code/validation/cut_pangenes.py", 1), ("L08_copy_catalogue_hog_graph/code/validation/cut_7sp_trees.py", 1),
                           ("L14_tree_rebuild_TRIM_CTL/code/l14_20_stage2.py", 1), ("L13_orthogroup_HOG_inputs_inventory/code/l13_extend.py", 0)):
            with open(os.path.join(WL, rel), encoding="utf-8") as f:
                src = f.read()
            self.assertIn("FAMREG.script_args(", src); self.assertNotIn("argv_ids()", src); self.assertGreaterEqual(src.count("refuse_overwrite("), calls, rel)

    def test_fix2_L28_names_carry_the_family_and_a_PROPOSAL_family_is_never_a_run_of_record(self):
        code = os.path.join(WL, "L28_duplication_age_bracketed", "code"); sys.path.insert(0, code)
        try:
            import l28_lib as L
        finally:
            sys.path.remove(code)
        self.assertEqual(L.run_label_and_tag(["TRIM", "CTL"], "2026-12-01", True), ("RUN OF RECORD", "2026-12-01")); self.assertEqual(L.run_label_and_tag(["TRIM", "CTL"], "2026-11-30", False), ("TEST TREES, NOT THE RUN OF RECORD", "2026-11-30_TEST"))
        lab, tag = L.run_label_and_tag(["NLR"], "2026-12-01", True); self.assertEqual(tag, "NLR_2026-12-01_PROPOSAL"); self.assertTrue(lab.startswith("PROPOSAL family run")); self.assertNotIn("RUN OF RECORD", lab)
        lab, tag = L.run_label_and_tag(["NLR"], "2026-12-01", False); self.assertEqual(tag, "NLR_2026-12-01_TEST"); self.assertIn("TEST TREES", lab)
        self.assertEqual(L.run_label_and_tag(["TRIM"], "2026-12-01", True), ("RUN OF RECORD", "TRIM_2026-12-01")); self.assertEqual(L.run_label_and_tag(["TRIM", "CTL", "NLR"], "2026-12-01", True)[1], "TRIM_CTL_NLR_2026-12-01_PROPOSAL")
        with open(os.path.join(code, "l28_run.py"), encoding="utf-8") as f:
            src = f.read()
        self.assertIn("L.run_label_and_tag(", src); self.assertIn("refuse_overwrite(", src)

    def test_fix4_the_dry_run_says_where_plan_as_coded_places_each_job(self):
        import family_def as FD
        rows, summ = FD.dry_run_rows("NLR"); by = {r["proxy_subset"]: r for r in rows}; pl = summ["plan_as_coded_flagged_out"]["600col"]
        self.assertEqual((by["OG0000062"]["plan_places_17taxa_600col"], by["OG0000062"]["plan_places_13taxa_600col"], by["OG0000092"]["plan_places_17taxa_600col"], by["OG0000116"]["plan_places_17taxa_600col"]), ("galaxy",) * 4)
        self.assertEqual((by["OG0000412"]["plan_places_17taxa_600col"], by["OG0000002"]["plan_places_17taxa_600col"]), ("local", "held (above the size check)"))
        self.assertEqual(len(pl["galaxy_jobs"]), 4); self.assertTrue(all(any(x.startswith(o) for x in pl["galaxy_jobs"]) for o in ("OG0000062 17", "OG0000062 13", "OG0000092 17", "OG0000116 17")))
        j = summ["joined_haplotype_pair_example"]; self.assertEqual((j["n_17taxa"], j["n_13taxa"]), (123, 92)); self.assertIn("galaxy", j["17taxa_600col"])
        with open(os.path.join(WL, "L14_tree_rebuild_TRIM_CTL", "code", "l14_20_stage2.py"), encoding="utf-8") as f:
            src = f.read()
        self.assertIn("NEEDS_GALAXY_FLAG and not GALAXY_FLAG", src); self.assertIn('tree_jobs"].get("local_max_min", 20.0)', src)

    def test_fix6_loader_refusals_of_the_verifier(self):
        d = definition(); d["orthogroups"]["ids"] = []; self.refused(d, "empty orthogroup snapshot")
        d = definition(); d["orthogroups"].pop("table_md5"); self.refused(d, "table_md5 is missing")
        d = definition(); d["in_default_runs"] = True; self.refused(d, "PROPOSAL family cannot have in_default_runs true")
        d = definition(); d["status"] = "of_record"; self.refused(d, "family of record cannot switch the haplotype-partner rule on")
        for key, val in (("tag", "TRIM_CTL_2026-11-29"), ("work_root", "D:\\_WL_tree_rebuild_TRIM_CTL_2026-11-29"), ("state_tag", "2026-11-29"), ("work_root", "D:\\_WL_tree_rebuild_TRIM_CTL_2026-11-29\\nlr")):
            d = definition("ZZZ", ("PLT008", "PLT009")); d["outputs"][key] = val
            with self.subTest(key=key, val=val), self.assertRaises(F.FamilyDefinitionError) as c:
                F.register(write_def(self.d, d))
            self.assertTrue("is used by both" in str(c.exception) or "lies inside the work folder" in str(c.exception)); self.assertNotIn("ZZZ", F.ids())
        genes = write_tsv(os.path.join(self.d, "genes.tsv"), ["hap", "gid", "og", "pfam"], [["Gar", "g1", "OGA", "PF99999;PF00001"], ["Mac", "m1", "OGB", ""]])
        d = definition(); d["catalogue"]["genes_table"] = genes; f = F.load_family(write_def(self.d, d)); self.assertEqual(F.check_domain_accessions(f), {"PLANTDOM": {"PF99999": 1}})
        d["domain_classes"]["pfam"]["PLANTDOM"] = ["PF99999", "PF88888"]; f = F.load_family(write_def(self.d, d))
        with self.assertRaises(F.FamilyDefinitionError) as c:
            F.check_domain_accessions(f)
        self.assertIn("PF88888", str(c.exception)); self.assertIn("occur in no gene", str(c.exception))
        import contextlib, io
        d["domain_classes"]["allow_empty_class"] = True; f = F.load_family(write_def(self.d, d))
        with contextlib.redirect_stderr(io.StringIO()) as err:
            self.assertEqual(F.check_domain_accessions(f)["PLANTDOM"]["PF88888"], 0)
        self.assertIn("WARNING", err.getvalue())
        line = F.proposal_line(F.get("NLR"))
        for word in ("PROPOSAL", "GFC012 + GFC015", "L47_proposal", "size check 450", "immune_catalogue_only out", "haplotype-partner rule on", "13-taxon scope all", "orthogroup run"):
            self.assertIn(word, line)
        F._WARNED.discard(os.path.abspath(F.get("NLR")["definition_file"]))
        with contextlib.redirect_stderr(io.StringIO()) as err:
            F.load_family(F.get("NLR")["definition_file"]); F.load_family(F.get("NLR")["definition_file"])
        self.assertEqual(err.getvalue().count("NOTE (gfcgraph.families): family NLR is a PROPOSAL"), 1)

    def test_fix6_preflight_checks_the_orthogroup_run_and_the_memory_at_the_start_of_a_step(self):
        import contextlib, io
        r = F.preflight(["TRIM", "NLR"], "test step", min_free_mb=0); self.assertEqual((r["NLR"]["n_ids"], r["TRIM"]["domain_accessions"]), (28, {})); self.assertEqual(r["NLR"]["domain_accessions"]["LRR"], {"PF13516": r["NLR"]["domain_accessions"]["LRR"]["PF13516"]})
        self.assertTrue(all(v > 0 for x in r["NLR"]["domain_accessions"].values() for v in x.values()))
        with contextlib.redirect_stderr(io.StringIO()) as err, self.assertRaises(SystemExit) as c:
            F.preflight(["TRIM"], "test step", min_free_mb=10 ** 9)
        self.assertEqual(c.exception.code, 3); self.assertIn("STOP (memory) before test step", err.getvalue())
        p = write_def(self.d, definition("QQQ", ("PLT006", "PLT007"))); F.register(p)          # its orthogroup table does not exist: the step stops before anything is written
        try:
            with contextlib.redirect_stderr(io.StringIO()) as err, self.assertRaises(SystemExit) as c:
                F.preflight(["QQQ"], "test step", min_free_mb=0)
            self.assertEqual(c.exception.code, 3); self.assertIn("STOPPED before test step", err.getvalue())
        finally:
            F.unregister("QQQ")
        for rel in ("L08_copy_catalogue_hog_graph/code/validation/b2_family_repertoire.py", "L08_copy_catalogue_hog_graph/code/validation/b5_og_network_subsets.py", "L08_copy_catalogue_hog_graph/code/validation/b4_rebuilt_trees.py",
                    "L08_copy_catalogue_hog_graph/code/validation/cut_family_fixtures.py", "L13_orthogroup_HOG_inputs_inventory/code/l13_extend.py", "L14_tree_rebuild_TRIM_CTL/code/l14_20_stage2.py"):
            with open(os.path.join(WL, rel), encoding="utf-8") as f:
                self.assertIn("preflight(", f.read(), rel)

    def test_fix7_NACHT_associated_class_is_off_by_default_and_LRR_is_PF13516(self):
        n = F.get("NLR"); dc = n["domain_classes"]; self.assertEqual((dc["pfam"]["LRR"], dc["pfam"]["NACHT-associated"], dc["unused_accessions"]["LRR"]), (["PF13516"], ["PF17776", "PF17779"], ["PF00560", "PF12799", "PF13855"]))
        self.assertNotIn("NACHT-associated", F.resolve_switches(n)["domain_classes"]); s = F.resolve_switches(n, "L47_proposal_plus_NACHT_associated")
        self.assertIn("NACHT-associated", s["domain_classes"]); self.assertIn("L47_proposal_plus_NACHT_associated", s["report"][0]["options"]); self.assertFalse(s["report"][0]["is_default"]); self.assertIn("PF13516", dc["note"])

    def test_fix8_L28_takes_tree_folder_and_figure_rows_from_the_family_list(self):
        for fn, words in (("l28_b4_residual_check.py", ("L.trees_dir(a.families.split", 'default=None')), ("l28_figure.py", ("add_gridspec(_nf, 2", "len(a.families.split"))):
            with open(os.path.join(WL, "L28_duplication_age_bracketed", "code", fn), encoding="utf-8") as f:
                src = f.read()
            for w in words:
                self.assertIn(w, src, fn)
            self.assertNotIn('default=r"D:\\_WL_tree_rebuild_TRIM_CTL', src)


if __name__ == "__main__":
    unittest.main(verbosity=2)

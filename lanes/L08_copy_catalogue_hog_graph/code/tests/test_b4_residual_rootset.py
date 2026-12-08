"""B4 residual kind, root set and per-copy state (2026-12-01; change request of L28, coordinator decisions 33 / 39; author
input of 1 Dec, section D points 2-4).

 TestResidualKindAndRootSet   the synthetic tree with a planted history (fixtures/synth_reconcile; truth_NX.tsv holds one
                              residual group): kind and flags reach the stored scheme and every table; a residual group is
                              never stable; the stored scheme uses the loss-aware roots; the full root set is a sensitivity.
 TestPerCopyState             closed vocabularies; reason codes only from texts that the pipeline records (the texts are
                              produced here by the pipeline functions themselves); 'not_recorded' when nothing was recorded.
 TestPlantedCells             the 11 planted cells of the L28 control as fixtures (validation/b4_planted_cells.py, seed
                              20261130), REPS replicates per cell here; the 200-replicate run is a separate command:
                                  python -B validation/b4_planted_cells.py
POS- = the known answer comes back. NEG- = the wrong statement is not made. Synthetic trees only.

    python -B -W error -m unittest tests.test_b4_residual_rootset -v        (from the code folder)
"""
import hashlib, os, sys, unittest
sys.dont_write_bytecode = True
CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, CODE); sys.path.insert(0, os.path.join(CODE, "validation"))
import gfcgraph as G
from gfcgraph import b4, eligibility, subsets
from tests import test_reconcile as T
from tests.test_b4 import _pruned_tree
import b4_planted_cells as PC

RES = frozenset(["Gar:gA3", "Gar:gA4", "Mac:mA3", "Mac:mA4"])        # the planted group with the duplication of support 30/40 inside (truth_NX.tsv: residual)
REPS = 20                                                              # replicates per planted cell in the unit suite (the first 20 of the 200 of the separate command)



def setUpModule():          # 0.7.6: this module tests the scheme of gfcgraph 0.7.0 - 0.7.5 (loss-aware roots), which stays selectable by name
    b4.ROOT_RULE_DEFAULT = "H19_loss_aware_2026-12-01"


def tearDownModule():
    b4.ROOT_RULE_DEFAULT = "author_2026-11-29"


class TestResidualKindAndRootSet(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.g = T.graph(); cls.r = b4.process_tree(cls.g, "T_rec", T.ST_TXT, ["NY", "NX"], outgroup=["Fix_out"], panels={"3taxa": ["Fix_sis"]})
        cls.rows = b4.group_provenance(cls.g, "T_rec", T.ST_TXT, cls.r, outgroup=["Fix_out"])

    def test_POS_planted_kinds_come_back_in_the_stored_scheme(self):
        r = self.r; kinds = {S: k["kind"] for S, k in r["levels"]["NX"]["kinds"].items()}
        self.assertEqual(kinds, dict(T.TRUTH)); self.assertEqual(kinds[RES], "residual")                 # truth_NX.tsv: 3 hog + 1 residual
        N = self.g.nodes; hogs = {frozenset(c for c in (e["src"] for e in self.g.edges_of("in_hog", dst=h))): N[h] for h in self.g.nodes_of("hog") if N[h].get("scheme") == r["scheme"] and N[h]["level"] == "NX"}
        self.assertEqual({S: h["kind"] for S, h in hogs.items()}, dict(T.TRUTH))
        h = hogs[RES]; self.assertEqual(h["stability_state"], b4.RESIDUAL_TEXT); self.assertIn(h["stability_state_by_scores"], ("stable", "conditional", "unstable"))
        self.assertTrue({"unresolved_node_inside", "low_support_inside", "residual_under_core_roots"} <= set(h["flags"]))
        self.assertEqual(self.g.meta["hog_schemes"][r["scheme"]]["residual_groups"]["NX"], 1)

    def test_NEG_a_residual_group_is_never_reported_as_stable_in_any_table(self):
        r = self.r; rc = [c for c in r["copies"] if c["copy_id"] in RES]; self.assertEqual(len(rc), 4)
        for c in rc:
            self.assertEqual((c["state"], c["group_kind"], c["group_stability"], c["assignment_state"], c["assignment_cause"]),
                             ("assigned", "residual", b4.RESIDUAL_TEXT, "in_residual_group", "unresolved_duplication_inside_group_support_below_rule"))
            self.assertEqual(c["group_flags"].split(";")[-1][:9], "residual_"); self.assertNotIn("stable", c["group_stability"].split(":")[0])
        sg = next(x for x in r["stability"]["groups"] if frozenset(x["members"]) == RES)                # the member-set table
        self.assertEqual((sg["state"], sg["group_kind"]), (b4.RESIDUAL_TEXT, "residual")); self.assertIn(sg["state_by_scores"], ("stable", "conditional", "unstable"))
        pv = next(x for x in self.rows if x["level"] == "NX" and frozenset(x["copies"].split(";")) == RES)   # the per-group provenance table
        self.assertEqual((pv["group_kind"], pv["group_stability"], pv["kind_under_core_roots"]), ("residual", b4.RESIDUAL_TEXT, "residual")); self.assertIn("unresolved_node_inside", pv["group_flags"].split(";"))
        lv, nd, key = b4.figure_tables(self.g, "T_rec", r["copies"])                                     # the figure tables
        self.assertEqual({x["group_kind"] for x in lv if x["copy_id"] in RES}, {"residual"}); gid = rc[0]["group"]
        k = next(x for x in key if x["group"] == gid); self.assertEqual((k["group_kind"], k["stability"]), ("residual", b4.RESIDUAL_TEXT))
        for table in (r["copies"], lv):                                                                  # no row of a residual group carries the word stable as its state
            self.assertFalse([x for x in table if x.get("group_kind") == "residual" and x["group_stability"] in ("stable", "conditional", "unstable")])

    def test_NEG_groups_without_an_unresolved_node_keep_their_kind_and_state(self):
        r = self.r; other = [c for c in r["copies"] if c["group"] and c["copy_id"] not in RES]; self.assertEqual(len(other), 7)
        self.assertEqual({c["group_kind"] for c in other}, {"hog"}); self.assertEqual({c["assignment_state"] for c in other}, {"assigned_root_stable_group"})
        self.assertTrue(all(c["group_stability"] == c["group_stability_by_scores"] and c["group_stability"] in ("stable", "conditional", "unstable") for c in other))
        self.assertFalse([c for c in other if "residual" in c["group_flags"]])
        g5 = next(x for x in r["stability"]["groups"] if x["members"] == ["Gar:gA5", "Mac:mA5"]); self.assertEqual((g5["state"], g5["state_by_scores"], g5["group_kind"]), ("stable", "stable", "hog"))

    def test_stored_scheme_uses_the_loss_aware_roots_and_the_full_root_set_is_a_sensitivity(self):
        r = self.r; self.assertEqual(b4.LOSS_AWARE_ROOTS, ("min_dup_min_loss",)); self.assertEqual(b4.DEFAULT_ROOTS, ("min_dup", "min_dup_min_loss", "midpoint"))   # the name the L28 / L14 scripts import keeps its value
        self.assertEqual(r["root_specs"], ["min_dup_min_loss", {"outgroup": ["Fix_out"]}]); self.assertEqual(r["sensitivity_root_specs"], ["min_dup", "min_dup_min_loss", "midpoint", {"outgroup": ["Fix_out"]}])
        m = self.g.meta["hog_schemes"][r["scheme"]]; self.assertEqual((m["root_set"], m["sensitivity_root_set"], m["residual_scope"]), (b4.ROOT_SET_LOSS_AWARE, b4.ROOT_SET_FULL, "core_roots_all_configs")); self.assertIn("no root chosen", m["root"])
        L = r["levels"]["NX"]; F = L["full_root_set"]; self.assertTrue(F["run"]); self.assertGreater(F["n_roots"], L["n_roots"])
        self.assertTrue(all(c["root"].startswith(("min_dup_min_loss#", "outgroup:")) for c in G.configurations_from_trees(self.g, [dict(topology="ML", tree_id="T_rec", species_tree=T.ST_TXT, panel="a", repertoire="a", roots=r["root_specs"])], "NX")[0]))
        s = next(x for x in r["sensitivity"] if x["level"] == "NX")
        self.assertEqual((s["core_roots_run"], s["full_roots_run"], s["core_groups_root_stable"], s["core_groups_residual"], s["core_copies_in_residual_groups"]), (L["n_roots"], F["n_roots"], 4, 1, 4))
        self.assertEqual({c["root_set"] for c in r["copies"]}, {b4.ROOT_SET_LOSS_AWARE}); self.assertTrue(all(c["state_full_root_set"] in ("assigned", "unresolved_by_root", "excluded_interval") for c in r["copies"]))
        # the full root set of this call = the scheme the earlier code stored (roots = DEFAULT_ROOTS): same groups, same unresolved copies
        g2 = T.graph(); old = b4.process_tree(g2, "T_rec", T.ST_TXT, ["NY", "NX"], roots=b4.DEFAULT_ROOTS, outgroup=["Fix_out"], sensitivity_roots=None)
        for lev in ("NY", "NX"):
            self.assertEqual((r["levels"][lev]["full_root_set"]["groups"], r["levels"][lev]["full_root_set"]["unresolved"], r["levels"][lev]["full_root_set"]["n_roots"]),
                             (old["levels"][lev]["groups"], old["levels"][lev]["unresolved"], old["levels"][lev]["n_roots"]))
        self.assertFalse(old["levels"]["NX"]["full_root_set"]["run"]); self.assertEqual({c["state_full_root_set"] for c in old["copies"]}, {"not_run"})
        self.assertEqual({x["root_stable_under_full_root_set"] for x in b4.group_provenance(g2, "T_rec", T.ST_TXT, old)}, {"not_run"})
        self.assertEqual({x["n_roots_run"] for x in self.rows if x["level"] == "NX"}, {L["n_roots"]}); self.assertEqual({x["consistency"] for x in self.rows}, {"ok"})   # provenance runs the roots of the stored scheme

    def test_no_tied_root_is_picked_NEG_copy_whose_group_differs_between_loss_aware_roots_is_unresolved(self):
        a = {"x1": "p", "x2": "p", "y": "q"}; b = {"x1": "p", "x2": "q", "y": "q"}
        self.assertEqual(b4._core([a, b]), ([], ["x1", "x2", "y"]))
        cfg = [dict(name="c1", partition=a, group_kinds={"p": ("hog", ()), "q": ("singleton", ())}), dict(name="c2", partition=dict(a), group_kinds={"p": ("residual", ("unresolved_node_inside",)), "q": ("singleton", ())})]
        k = b4.group_kind_over({"x1", "x2"}, cfg); self.assertEqual((k["kind"], k["n_readings"], k["residual_in"], k["kinds"]), ("residual", 2, ["c2"], {"hog": 1, "residual": 1}))   # residual in ANY reading
        self.assertEqual(b4.group_kind_over({"y"}, cfg)["kind"], "singleton"); self.assertEqual(b4.group_kind_over({"x1", "y"}, cfg)["n_readings"], 0)                               # not one whole group: no reading counts
        self.assertEqual(b4.group_kind_over({"x1", "x2", "zz"}, cfg)["kind"], "residual")                 # a copy absent from the configuration (repertoire) does not hide the kind

    def test_residual_scope_is_explicit(self):
        with self.assertRaises(ValueError):
            b4.process_tree(T.graph(), "T_rec", T.ST_TXT, ["NX"], residual_scope="some")
        res = lambda r: {S for S, k in r["levels"]["NX"]["kinds"].items() if k["kind"] == "residual"}
        ga = T.graph(); ra = b4.process_tree(ga, "T_rec", T.ST_TXT, ["NY", "NX"], outgroup=["Fix_out"], residual_scope="any_reading")
        self.assertTrue(res(self.r) <= res(ra)); self.assertEqual(self.r["levels"]["NX"]["groups"], ra["levels"]["NX"]["groups"])   # the scope never changes membership

    def test_primary_level_absent_is_unresolved_after_analysis_with_its_cause(self):
        g = T.graph(); _pruned_tree(g, "T_q", {"Fix_mac"}); r = b4.process_tree(g, "T_q", T.ST_TXT, ["NY", "NX"], outgroup=["Fix_out"])
        self.assertEqual((r["primary_level"], r["primary_level_requested"]), ("NY", "NX"))
        self.assertEqual({(c["assignment_state"], c["assignment_cause"]) for c in r["copies"]}, {("unresolved_after_analysis", "gar_mac_level_not_assessable")})


class TestFixRound_0_7_1(unittest.TestCase):
    """fix round after the independent verifier (findings F1-F7, decisions H1 / H7): residual scope, one column usable alone,
    scheme id with root set / scope / version, reader-side check of a run folder"""
    @classmethod
    def setUpClass(cls):
        cls.r = {}; cls.g = {}
        for sc in b4.RESIDUAL_SCOPES:
            cls.g[sc] = T.graph(); cls.r[sc] = b4.process_tree(cls.g[sc], "T_rec", T.ST_TXT, ["NY", "NX"], outgroup=["Fix_out"], panels={"3taxa": ["Fix_sis"]}, residual_scope=sc)

    def test_default_scope_counts_core_root_readings_of_every_configuration_and_never_the_sensitivity_roots(self):
        self.assertEqual((b4.RESIDUAL_SCOPE, b4.RESIDUAL_SCOPES), ("core_roots_all_configs", ("core_roots_all_configs", "core_roots", "any_reading")))
        res = lambda sc: {S for S, k in self.r[sc]["levels"]["NX"]["kinds"].items() if k["kind"] == "residual"}
        self.assertTrue(res("core_roots") <= res("core_roots_all_configs") <= res("any_reading")); self.assertIn(RES, res("core_roots"))
        for sc in b4.RESIDUAL_SCOPES:                                             # the scope never changes membership, and every scope is reported under every scope
            self.assertEqual(self.r[sc]["levels"]["NX"]["groups"], self.r["core_roots"]["levels"]["NX"]["groups"])
            for S, k in self.r[sc]["levels"]["NX"]["kinds"].items():
                self.assertEqual(k["residual_by_scope"], self.r["any_reading"]["levels"]["NX"]["kinds"][S]["residual_by_scope"]); self.assertEqual(k["kind"] == "residual", k["residual_by_scope"][sc])
                fl = set(k["flags"]); want = dict(core_roots="residual_under_core_roots" in fl, core_roots_all_configs=bool(fl & {"residual_under_core_roots", "residual_in_other_configuration"}),
                                                  any_reading=bool(fl & set(b4.RESIDUAL_SOURCE_FLAGS)))
                self.assertEqual(k["residual_by_scope"], want)                    # the rule, read back from the flags: sensitivity roots count under any_reading only
            s = next(x for x in self.r[sc]["sensitivity"] if x["level"] == "NX")
            self.assertEqual([s[f"residual_groups_{x}"] for x in b4.RESIDUAL_SCOPES], [len(res(x)) for x in b4.RESIDUAL_SCOPES]); self.assertEqual(s["core_groups_residual"], len(res(sc)))

    def test_same_rule_for_stored_and_non_stored_member_sets(self):
        for sc in b4.RESIDUAL_SCOPES:
            r = self.r[sc]; stored = r["levels"]["NX"]["kinds"]
            for gr in r["stability"]["groups"]:
                S = frozenset(gr["members"]); fl = set(gr["group_flags"])
                if S in stored:
                    self.assertEqual(gr["group_kind"], stored[S]["kind"])
                else:                                                             # a non-stored set is residual exactly when a reading OF THE SCOPE says so
                    self.assertEqual(gr["group_kind"] == "residual", "residual_in_a_configuration" in fl); self.assertFalse({"residual_in_a_configuration", "residual_outside_the_scope"} <= fl)
                self.assertEqual(gr["state"] == b4.RESIDUAL_TEXT, gr["group_kind"] == "residual")

    def test_one_column_is_enough_NEG_a_residual_copy_never_reads_as_plainly_assigned(self):
        r = self.r[b4.RESIDUAL_SCOPE]
        for c in r["copies"]:
            self.assertEqual(c["state_with_kind"], b4.state_with_kind(c["state"], c["group_kind"])); self.assertNotEqual(c["state_with_kind"], "assigned")
            self.assertEqual("residual" in c["state_with_kind"], c["group_kind"] == "residual"); self.assertIn(c["group_NY_kind"], ("hog", "singleton", "residual"))
        self.assertEqual({c["state"] for c in r["copies"] if c["copy_id"] in RES}, {"assigned"})                                  # the old column is untouched
        self.assertEqual({c["state_with_kind"] for c in r["copies"] if c["copy_id"] in RES}, {"assigned: residual group (may hold > 1 ancestral gene)"})
        self.assertEqual((b4.state_with_kind("unresolved_by_root"), b4.state_with_kind("assigned", "hog"), b4.state_with_kind("assigned", "")), ("unresolved_by_root", "assigned: group of kind hog", "assigned: group kind not recorded"))
        N = self.g[b4.RESIDUAL_SCOPE].nodes; ny = {c["group_NY"]: c["group_NY_kind"] for c in r["copies"]}
        self.assertEqual(ny, {N[h]["hog_id"]: N[h]["kind"] for h in self.g[b4.RESIDUAL_SCOPE].nodes_of("hog") if N[h].get("scheme") == r["scheme"] and N[h]["level"] == "NY"})
        lv, nd, key = b4.figure_tables(self.g[b4.RESIDUAL_SCOPE], "T_rec", r["copies"]); self.assertTrue(all(x["state_with_kind"] for x in lv))
        self.assertIn("reciprocal loss", b4.ONE_TO_ONE_NOTE); self.assertIn("groups_one_gar_one_mac_not_residual", r["sensitivity"][0])

    def test_scheme_id_carries_root_set_scope_and_version(self):
        ids = {sc: self.r[sc]["scheme"] for sc in b4.RESIDUAL_SCOPES}; self.assertEqual(len(set(ids.values())), 3)
        s = ids["core_roots_all_configs"]; self.assertTrue(s.startswith("MLREC|T_rec~")); self.assertTrue(s.endswith(f"|every_loss_aware_root+outgroup|species_overlap|s80+95|residual_core_roots_all_configs|gfcgraph_{G.__version__}"))
        self.assertNotIn("every_root_of_the_ensemble", s); self.assertNotIn(":", s.split("|", 2)[2])
        full = b4.process_tree(T.graph(), "T_rec", T.ST_TXT, ["NX"], roots=b4.DEFAULT_ROOTS, sensitivity_roots=None)["scheme"]; self.assertIn("|every_root_of_the_full_set|", full)
        self.assertEqual((b4.root_set_token(["midpoint"]), b4.root_set_token([{"outgroup": ["x"]}])), ("every_root_of_midpoint", "every_root_of_no_named_root+outgroup"))
        self.assertTrue(all(c["scheme"] == s for c in self.r["core_roots_all_configs"]["copies"])); self.assertEqual(G.set_scheme_of_record(self.g["core_roots_all_configs"], s), [s])
        self.assertEqual((G.__version__, self.r["any_reading"]["gfcgraph_version"]), ("0.7.7", "0.7.7"))          # 0.7.7 = outgroup root in the sensitivity set of the author's rule; 0.7.6 since the root-rule switch of 2026-12-08; 0.7.5 since the L64 fix round; 0.7.4 since lane L64; 0.7.3 since the L58 fix round; 0.7.2 since lane L58 (family as a parameter); was ("0.7.1", "0.7.1")

    def test_assert_run_compatible(self):
        import json, tempfile, shutil
        tmp = tempfile.mkdtemp()
        try:
            def run(name, ver, cols, scope="core_roots_all_configs"):
                d = os.path.join(tmp, name); os.makedirs(d)
                with open(os.path.join(d, "B4_run_info_TRIM.json"), "w", encoding="utf-8") as f:
                    json.dump(dict({"gfcgraph_version": ver} if ver else {}, root_set=b4.ROOT_SET_LOSS_AWARE, residual_scope=scope), f)
                with open(os.path.join(d, "B4_copies_TRIM.tsv"), "w", encoding="utf-8") as f:
                    f.write("# comment\n" + "\t".join(cols) + "\n")
                return d
            new = run("new", "0.7.1", ["copy_id", "state", "group_kind", "assignment_state"])
            self.assertEqual(G.assert_run_compatible(new)["TRIM"]["gfcgraph_version"], "0.7.1"); self.assertEqual(G.assert_run_compatible(new, same_as=new)["TRIM"]["residual_scope"], "core_roots_all_configs")
            for bad, word in ((run("old", "", ["copy_id", "state"]), "no gfcgraph_version"), (run("v070", "0.7.0", ["copy_id", "state", "group_kind", "assignment_state"]), "0.7.0 < 0.7.1"),
                              (run("nocol", "0.7.1", ["copy_id", "state"]), "lacks the column(s) group_kind, assignment_state"), (os.path.join(tmp, "absent"), "no B4_run_info")):
                with self.assertRaises(G.RunIncompatible) as e:
                    G.assert_run_compatible(bad)
                self.assertIn(word, str(e.exception))
            with self.assertRaises(G.RunIncompatible) as e:                                      # folders of two versions or scopes are never compared silently
                G.assert_run_compatible(new, same_as=[run("otherscope", "0.7.1", ["copy_id", "state", "group_kind", "assignment_state"], scope="core_roots")])
            self.assertIn("residual_scope differs", str(e.exception)); self.assertEqual(G.assert_run_compatible(os.path.join(tmp, "v070"), min_version="0.7.0")["TRIM"]["gfcgraph_version"], "0.7.0")
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


class TestPerCopyState(unittest.TestCase):
    def test_closed_vocabularies_on_a_processed_tree(self):
        g = T.graph(); r = b4.process_tree(g, "T_rec", T.ST_TXT, ["NY", "NX"], outgroup=["Fix_out"])
        for c in r["copies"]:
            self.assertIn(c["assignment_state"], b4.ASSIGNMENT_STATES); self.assertIn(c["assignment_cause"], b4.ASSIGNMENT_CAUSES)
            self.assertEqual(c["discovery_source"], ";".join(g.nodes[c["copy_id"]]["sources"])); self.assertTrue(c["discovery_source"])      # passed through from the catalogue, never rewritten
        self.assertEqual(b4.assignment_state("assigned", "hog"), ("assigned_root_stable_group", "")); self.assertEqual(b4.assignment_state("assigned", "singleton")[0], "assigned_root_stable_group")
        self.assertEqual(b4.assignment_state("assigned", "residual")[0], "in_residual_group"); self.assertEqual(b4.assignment_state("unresolved_by_root"), ("unresolved_after_analysis", "unresolved_by_root"))
        self.assertEqual(b4.assignment_state("excluded_interval", "hog"), ("leaf_excluded_from_assignment", "excluded_copy"))
        self.assertEqual(b4.assignment_state("assigned", "hog", primary_level_assessable=False), ("unresolved_after_analysis", "gar_mac_level_not_assessable"))
        self.assertEqual(b4.assignment_state("not_grouped_at_this_level"), ("unresolved_after_analysis", "not_grouped_at_this_level"))

    def test_POS_every_reason_text_the_pipeline_writes_has_a_code(self):
        seq = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWERVMGDGERQFSTLKSTVEAIWAGIKATEAAVSEEFGLAPFLPDQIHFVHSQELLSRYPDLDAKGRERAIAKDLGAVFLVGIGGKLSDGHRHDVRAPDYDDWSTPSELGHAGLNGDILVWNPVLEDAFELSSMGIRVDADTLKHQLALTGDEDRLELEWHQALLRGEMPQTIGGGIGQSRLTMLLLQLPHIGQVQAGVWPAAVRESVPSLL"
        base = dict(species="Clarias_gariepinus", catalogue=True, excluded=False, copy_class="annotated protein-coding", flags=[], domains=["PF1"], membership_state="supported", duplicate_of="", isoform_of="")
        rows = [dict(base, seq_id=f"ref{i}", copy_id=f"Gar:r{i}", sequence=seq) for i in range(3)]
        rows += [dict(base, seq_id="excl", copy_id="Gar:e", sequence=seq, excluded=True), dict(base, seq_id="dup", copy_id="Gar:d", sequence=seq, duplicate_of="ref0"), dict(base, seq_id="iso", copy_id="Gar:i", sequence=seq, isoform_of="ref0"),
                 dict(base, seq_id="rej", copy_id="Gar:j", sequence=seq, membership_state="rejected"), dict(base, seq_id="nop", copy_id="Gar:n", sequence="", copy_class="pseudogene record"),
                 dict(base, seq_id="stop", copy_id="Gar:s", sequence=seq[:150] + "*" + seq[150:]), dict(base, seq_id="unk", copy_id="Gar:u", sequence=seq[:200] + "X" * 140), dict(base, seq_id="low", copy_id="Gar:l", sequence="A" * 340),
                 dict(base, seq_id="frag", copy_id="Gar:f", sequence=seq[:60]), dict(base, seq_id="long", copy_id="Gar:g", sequence=seq * 2), dict(base, seq_id="nodom", copy_id="Gar:o", sequence=seq, domains=["PF9"])]
        el, med, rules = eligibility.tree_eligibility(rows, ["PF1"]); texts = [w for r in el for w in r["reasons"]]
        texts += subsets.sequence_checks("") + subsets.sequence_checks(seq[:150] + "*" + seq[150:]) + subsets.sequence_checks(seq[:200] + "X" * 140) + subsets.sequence_checks("A" * 340)
        # texts written inline by subsets.select_sequences / export_subsets (copied from the tables of record TRIM_ / CTL_not_in_any_tree.tsv)
        texts += ["fragment: length 37 < 0.5 x median 551 of the subset", "length outlier in this subset: length 1200 > 1.8 x median 551 (architectures not comparable; domain-level input instead)",
                  "no supported candidate and no family domain in a Gar / Mac member: network only (uncertain candidates are not forced into a tree)", "no eligible Gar / Mac copy: network only",
                  "fewer than 4 tree-input sequences: network only", "in no revised group (unassigned candidate: stays in the network, no forced tree membership)", "copy in an excluded assembly interval",
                  "duplicate record of one physical copy (kept: x)", "membership rejected"]
        self.assertGreaterEqual(len(set(texts)), 18); codes = {x: b4.reason_codes([x]) for x in texts}
        self.assertFalse({x: c for x, c in codes.items() if c != [c[0]] or c[0] in (b4.REASON_NO_CODE, b4.REASON_NOT_RECORDED)})          # one code each, none unmapped
        self.assertEqual({c[0] for c in codes.values()} | {"long_spliced_alignment_rule"}, set(b4.REASON_VOCABULARY) - {b4.REASON_NO_CODE, b4.REASON_NOT_RECORDED})  # every code of the vocabulary is reachable from a recorded text
        self.assertEqual(b4.reason_codes("no protein sequence; length outlier in this subset: length 9 > 1.8 x median 5 (architectures not comparable; domain-level input instead)"), ["no_protein_sequence", "length_outlier_above_limit"])
        self.assertEqual(b4.exclusion_reason(["rule:long_spliced_alignment (span 80822 bp > 30000)"])[0], ["long_spliced_alignment_rule"]); self.assertEqual(b4.exclusion_reason(["LG15_dup"])[0], ["excluded_assembly_interval"])

    def test_NEG_a_reason_is_never_invented(self):
        s = b4.state_outside_trees()                                                                    # nothing recorded anywhere
        self.assertEqual((s["assignment_state"], s["reason_code"], s["reason_recorded_text"], s["reason_recorded_at"]), ("not_in_tree", "not_recorded", "", b4.AT_NONE))
        s = b4.state_outside_trees(subset_reasons=["the sequence looks odd"])                           # a recorded text outside the table: shown verbatim, no code guessed
        self.assertEqual((s["reason_code"], s["reason_recorded_text"]), (b4.REASON_NO_CODE, "the sequence looks odd"))
        s = b4.state_outside_trees(tree_input_subset="X_S01", subset_tree_delivered=False, subset_reasons=["fragment: length 3 < 0.5 x median 9 of the subset"])
        self.assertEqual((s["assignment_state"], s["assignment_cause"], s["reason_code"]), ("analysis_not_completed", "no_tree_file_delivered_for_the_subset", ""))      # a tree input waiting for its tree is not 'unresolved'
        s = b4.state_outside_trees(tree_input_subset="X_S01", subset_tree_delivered=True, subset_scheme_stored=True)
        self.assertEqual((s["assignment_state"], s["reason_code"]), ("not_in_tree", "not_recorded"))                 # a tree input absent from the delivered tree: nobody recorded why
        s = b4.state_outside_trees(tree_input_subset="X_S01", subset_tree_delivered=True, subset_scheme_stored=False)
        self.assertEqual((s["assignment_state"], s["assignment_cause"]), ("unresolved_after_analysis", "no_requested_level_assessable"))

    def test_POS_recorded_reasons_are_passed_through_with_the_step_that_recorded_them(self):
        s = b4.state_outside_trees(subset_reasons=["fragment: length 37 < 0.5 x median 551 of the subset"], broad_reasons=["length outlier: length 900 > 1.8 x median 400 (multi-domain protein or possible fused model; no rule supports a cut into segments)"])
        self.assertEqual((s["reason_code"], s["reason_recorded_at"]), ("fragment_below_length_limit", b4.AT_SUBSETS))        # the subset step decides the tree inputs: its record comes first, the broad one is not mixed in
        s = b4.state_outside_trees(broad_reasons=["no protein sequence (pseudogene record)", "membership rejected"])
        self.assertEqual((s["reason_code"], s["reason_recorded_at"], s["reason_recorded_text"]), ("no_protein_sequence;membership_rejected", b4.AT_BROAD, "no protein sequence (pseudogene record) | membership rejected"))
        s = b4.state_outside_trees(excluded=True, exclusion_names=["rule:long_spliced_alignment (span 80822 bp > 30000)"], subset_reasons=["no protein sequence"])
        self.assertEqual((s["reason_code"], s["reason_recorded_at"]), ("long_spliced_alignment_rule;no_protein_sequence", b4.AT_CATALOGUE + " + " + b4.AT_SUBSETS))
        s = b4.state_outside_trees(excluded=True, exclusion_names=["Mac_LG15_inverted_copy"], broad_reasons=["copy in an excluded assembly interval"])
        self.assertEqual(s["reason_code"], "excluded_assembly_interval"); self.assertIn("Mac_LG15_inverted_copy", s["reason_recorded_text"])
        for st in ("assigned_root_stable_group", "in_residual_group", "unresolved_after_analysis", "leaf_excluded_from_assignment", "not_in_tree", "analysis_not_completed"):
            self.assertIn(st, b4.ASSIGNMENT_STATES)
        self.assertEqual(len(b4.ASSIGNMENT_STATES), 6)


class TestPlantedCells(unittest.TestCase):
    """the 11 planted cells of L28_B4_group_assignment_planted_control_2026-11-30.tsv through b4.process_tree; each POS- cell judged alone"""
    @classmethod
    def setUpClass(cls):
        rows, cls.recs = PC.run_cells(REPS, keep=True)
        cls.core = {r["cell"].split(" ")[0]: r for r in rows if r["root_set"].startswith("STORED")}; cls.full = {r["cell"].split(" ")[0]: r for r in rows if r["root_set"].startswith("SENSITIVITY")}
        cls.noflag = {r["cell"].split(" ")[0]: r for r in rows if r["root_set"].startswith("loss-aware roots WITHOUT")}

    def test_fixture_trees_are_the_stream_of_the_L28_control(self):
        t = PC.planted_trees(REPS); self.assertEqual(len(t), 11 * REPS); self.assertEqual([x["cell"] for x in t[::REPS]], list(range(1, 12)))
        self.assertEqual(hashlib.md5("\n".join(x["newick"] for x in t).encode()).hexdigest(), FIXTURE_MD5)          # pinned: the builder is deterministic (seed 20261130 + first cell of the block)
        self.assertEqual(PC.planted_trees(2)[1]["newick"], t[1]["newick"])                                           # a shorter run analyses the same first replicates

    def test_all_eleven_cells_were_run_with_every_replicate(self):
        self.assertEqual(sorted(self.core), sorted(PC.CELL_IDS)); self.assertEqual({r["tested"] for r in self.core.values()}, {REPS}); self.assertEqual({r["n12_not_assessable"] for r in self.core.values()}, {0.0})

    def test_NEG_no_POS_cell_has_a_wrong_and_stable_group(self):
        for cid, r in self.core.items():
            if r["kind"] == "POS-":
                with self.subTest(cell=cid):
                    self.assertLessEqual(r["wrong_and_stable"], 0.05); self.assertEqual(r["wrong_and_stable"], 0.0)

    def test_POS_cells_1_to_8_and_10_give_the_right_partition_or_are_reported_unresolved(self):
        for cid in ("B4-1", "B4-2", "B4-3", "B4-4", "B4-5", "B4-6", "B4-7", "B4-8", "B4-10"):
            with self.subTest(cell=cid):
                r = self.core[cid]; self.assertTrue(r["right_partition"] >= 0.80 or (r["wrong_and_stable"] == 0.0 and "unresolved" in r["verdict"]), r)
                self.assertEqual(r["returned_as_residual_not_stable"], 0.0)                                 # no false residual in these cells (B4-7: low support on other branches; B4-8: low support below the level)
                self.assertEqual(r["called"], EXPECTED_RIGHT[cid], r)                                       # pinned counts of this fixed-seed run
                self.assertGreaterEqual(r["right_partition"], 0.80)

    def test_POS_duplications_after_the_split_are_resolved_by_the_loss_aware_roots_and_unresolved_under_the_full_set(self):
        for cid in ("B4-2", "B4-3", "B4-4", "B4-8"):
            with self.subTest(cell=cid):
                self.assertEqual(self.core[cid]["right_partition"], 1.0)                                    # the power defect of the change request (finding 1) is gone
                self.assertEqual((self.full[cid]["right_partition"], self.full[cid]["unresolved_by_root_no_wrong_claim"], self.full[cid]["wrong_and_stable"]), (0.0, 1.0, 0.0))   # the sensitivity output still shows the earlier behaviour

    def test_NEG_cell_9_is_returned_as_residual_never_as_stable(self):
        r = self.core["B4-9"]; self.assertEqual((r["returned_as_residual_not_stable"], r["wrong_and_stable"], r["right_partition"]), (1.0, 0.0, 0.0))
        self.assertEqual(self.noflag["B4-9"]["wrong_and_stable"], 1.0)                                      # the same groups WITHOUT the kind are the defect of the change request (finding 2)
        for x in [x for x in self.recs if x["cell"] == "B4-9"]:
            cp = x["result"]["copies"]; self.assertEqual({c["group_kind"] for c in cp}, {"residual"}); self.assertEqual({c["group_stability"] for c in cp}, {b4.RESIDUAL_TEXT})
            self.assertEqual({c["assignment_state"] for c in cp}, {"in_residual_group"}); self.assertEqual(len(x["result"]["levels"]["N12"]["groups"]), 1)
            N = x["graph"].nodes; self.assertEqual({N[h]["kind"] for h in x["graph"].nodes_of("hog")}, {"residual"})
            self.assertTrue(all("residual_under_core_roots" in c["group_flags"].split(";") for c in cp))

    def test_LIMIT_1_reciprocal_loss_is_a_documented_limitation_of_tree_methods(self):
        """truth: two single-copy groups ({M1} and {G2}, each paralogue lost on one side). The gene tree is then a speciation
        pattern (one Gar copy, one Mac copy, no duplication node), so the method returns ONE group of both copies, not residual
        and not flagged. No tree-based method can see this; it is stated as a limitation, and this test pins the behaviour."""
        r = self.core["LIMIT-1"]; self.assertEqual(r["kind"], "known limitation"); self.assertEqual((r["wrong_and_stable"], r["returned_as_residual_not_stable"], r["right_partition"]), (1.0, 0.0, 0.0))
        self.assertEqual(self.full["LIMIT-1"]["wrong_and_stable"], 0.0); self.assertEqual(self.full["LIMIT-1"]["unresolved_by_root_no_wrong_claim"], 1.0)   # under the full root set the pair was unresolved (hidden, not seen)
        for x in [x for x in self.recs if x["cell"] == "LIMIT-1"]:
            L = x["result"]["levels"]["N12"]; self.assertEqual([len(g) for g in L["groups"]], [2]); self.assertEqual([k["kind"] for k in L["kinds"].values()], ["hog"])
            self.assertEqual({c["assignment_state"] for c in x["result"]["copies"]}, {"assigned_root_stable_group"})


FIXTURE_MD5 = "cba2908df1aa935e810b24a689d0fa1f"      # md5 of the 220 Newick texts (11 cells x 20 replicates) joined by newlines
# replicates with the right partition out of 20 (regression pin of the fixed-seed run; the replicates that are not right are unresolved_by_root, none is wrong)
EXPECTED_RIGHT = {"B4-1": 19, "B4-2": 20, "B4-3": 20, "B4-4": 20, "B4-5": 20, "B4-6": 19, "B4-7": 19, "B4-8": 20, "B4-10": 17}


if __name__ == "__main__":
    unittest.main()

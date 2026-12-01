"""Tests of the evidence-integration interface (gfcgraph.integrate) on SYNTHETIC fixtures (fixtures/synth + fixtures/synth_evidence)
and on ONE real family cut for the layout (fixtures/family_chitinase: acidic mammalian chitinase-like, GFC096). No genome result.
POS- = must be attached / kept. NEG- = must be refused or sent to the ledger.

    python -B -m unittest discover -s tests -v
"""
import contextlib, io, json, os, sys, tempfile, unittest
sys.dont_write_bytecode = True
CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, CODE)
import gfcgraph as G
import gfc_graph as cli

SYN = os.path.join(CODE, "fixtures", "synth", "config.json")
EVD = os.path.join(CODE, "fixtures", "synth_evidence")
MAP = os.path.join(EVD, "mapping.json")
FAM = os.path.join(CODE, "fixtures", "family_chitinase")


def loaded():
    g = G.build_file(SYN); G.import_mapping(g, MAP); return g


def write(folder, name, header, rows):
    p = os.path.join(folder, name)
    with open(p, "w", encoding="utf-8", newline="\n") as f:
        f.write("\t".join(header) + "\n" + "".join("\t".join(str(x) for x in r) + "\n" for r in rows))
    return p


class Base(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.g = loaded(); cls.N = cls.g.nodes; cls.units = cls.g.meta["view_names"]["units"]
        cls.led = cls.g.ledgers["evidence_reconcile"]

    def reasons(self, file, row=None):
        return [r["reason"] for r in self.led if r["file"] == file and (row is None or r["row"] == str(row))]

    def vals(self, target, measure, other=None):
        return sorted(str(r["value"]) for r in G.evidence_of(self.g, target, other, measure=measure))


class TestRulePhysicalIndependent(Base):
    def test_POS_physical_records_attach_to_copies_by_id_and_by_coordinates(self):
        self.assertEqual(self.vals("Gar:gA2", "intervening_genes"), ["1.0"])
        self.assertEqual(self.vals("Gar:gA5", "organization_class"), ["tandem"])           # row without an id, placed by its interval

    def test_NEG_mechanism_column_is_refused_in_the_physical_dimension(self):
        self.assertIn("measure refused: R1: a mechanism is not a physical measurement and is never set from proximity", self.reasons("phys_copies.tsv", "*"))
        self.assertFalse([m for m in self.g.nodes_of("measure") if "MECH" in self.N[m]["measure"]])

    def test_NEG_physical_import_creates_or_changes_no_duplication_node(self):
        g = G.build_file(SYN)
        with open(MAP, encoding="utf-8") as f:
            m = json.load(f)
        G.import_mapping(g, {"evidence": [s for s in m["evidence"] if s["dimension"] == "physical_organization"]}, EVD)
        self.assertEqual(g.nodes_of("dup_node"), []); self.assertTrue(g.nodes_of("measure"))
        self.assertFalse([e for e in g.edges_of("measure_on") if g.nodes[e["dst"]]["type"] == "dup_node"])

    def test_NEG_physical_record_on_a_duplication_node_is_refused(self):
        g = loaded(); n0 = len(g.nodes_of("measure"))
        n = G.import_evidence(g, {"file": "node_measures.tsv", "source_lane": "X", "dimension": "physical_organization",
                                  "target": {"type": "dup_node", "tree": "tree", "node": "node"}, "measures": [{"column": "gar_leaves"}]}, EVD)
        self.assertEqual((n["attached"], len(g.nodes_of("measure"))), (0, n0))
        self.assertTrue(any("R1: a physical-organisation record cannot be attached to a duplication node" in r["reason"] for r in g.ledgers["evidence_reconcile"]))

    def test_NEG_mechanism_from_proximity_is_refused_as_history_too(self):
        g = loaded(); n0 = len(g.nodes_of("measure"))
        for basis in ("proximity", "copy_number"):
            G.import_evidence(g, {"file": "phys_copies.tsv", "source_lane": "X", "dimension": "duplication_history", "basis": basis,
                                  "target": {"type": "copy", "hap": "hap", "id": "gene"}, "measures": [{"column": "MECH_PRIMARY", "type": "category"}]}, EVD)
        self.assertEqual(len(g.nodes_of("measure")), n0)


class TestRuleDuplicationHistory(Base):
    def test_POS_duplication_nodes_are_imported_with_their_identifiers(self):
        d = {n: (self.N[n]["tree_id"], self.N[n]["node_id"], self.N[n]["position"], self.N[n]["position_as_given"], self.N[n]["support"]) for n in self.g.nodes_of("dup_node")}
        self.assertEqual(d, {"DN|T_alpha|n1": ("T_alpha", "n1", "before_split", "pre_split", "95"),
                             "DN|T_alpha|n2": ("T_alpha", "n2", "within_Gar_lineage", "Gar_lineage", "80"),
                             "DN|T_alpha|n3": ("T_alpha", "n3", "unresolved", "odd_value", "10")})
        self.assertEqual(self.g.sources("DN|T_alpha|n2", "copy_under_dup_node"), ["Gar:gA1", "Gar:gA2"])
        self.assertEqual(self.vals("DN|T_alpha|n2", "gar_leaves_below"), ["2.0"])

    def test_NEG_unknown_position_is_unresolved_and_duplicates_are_listed(self):
        self.assertEqual(sorted(self.reasons("dup_nodes.tsv")), ["duplicate tree node in the source: first row kept", "position not in the vocabulary: stored as unresolved"])
        self.assertIn("unmatched: duplication node DN|T_alpha|n9 was not imported", self.reasons("node_measures.tsv"))

    def test_NEG_unequal_copy_numbers_or_missing_annotation_never_make_a_lineage_duplication(self):
        with tempfile.TemporaryDirectory() as t:
            write(t, "counts.tsv", ["orthogroup", "Gar_genes", "Mac_genes", "call", "tree", "node"], [("OG0000005", 3, 1, "Gar_lineage", "T_x", "n1")])
            g = loaded(); before = (sorted(g.nodes_of("dup_node")), len(g.nodes_of("measure")))
            for basis in ("copy_number", "annotation_presence", "proximity", None):
                spec = {"file": "counts.tsv", "source_lane": "X", "dimension": "duplication_history",
                        "target": {"type": "orthogroup", "run": "gs", "id": "orthogroup", "expect_members": {"Gar": "Gar_genes"}},
                        "measures": [{"column": "call", "name": "lineage_specific_duplication", "type": "category"}]}
                node = {"file": "counts.tsv", "source_lane": "X", "tree": "tree", "node": "node", "position": "call", "position_map": {"Gar_lineage": "within_Gar_lineage"}}
                if basis is not None:
                    spec["basis"] = node["basis"] = basis
                self.assertEqual(G.import_evidence(g, spec, t)["attached"], 0); self.assertEqual(G.import_dup_nodes(g, node, t), 0)
            self.assertEqual((sorted(g.nodes_of("dup_node")), len(g.nodes_of("measure"))), before)
            self.assertEqual(sum("R2: duplication history needs" in r["reason"] for r in g.ledgers["evidence_reconcile"]), 4)
            # the same counts are accepted as what they are: a count, in another dimension, with no history attached
            ok = G.import_evidence(g, {"file": "counts.tsv", "source_lane": "X", "dimension": "physical_organization",
                                       "target": {"type": "orthogroup", "run": "gs", "id": "orthogroup", "expect_members": {"Gar": "Gar_genes"}},
                                       "measures": [{"column": "Mac_genes", "name": "annotated_genes_Mac_as_given", "units": "genes"}]}, t)
            self.assertEqual(ok["attached"], 1); self.assertEqual(sorted(g.nodes_of("dup_node")), before[0]); G.gate(g)

    def test_POS_orthogroup_of_the_same_run_checked_by_member_counts(self):
        self.assertEqual(self.vals("OG|gs|OG0000005", "firm_events_before_split"), ["2.0"])
        self.assertEqual(self.reasons("og_records.tsv", "OG0000006"), ["id found but membership differs: source {'Gar': 7, 'Mac': 3}, catalogue {'Gar': 5, 'Mac': 3}"])


class TestRuleSequenceDivergence(Base):
    def test_POS_divergence_is_stored_as_measured_on_the_pair(self):
        r = G.evidence_of(self.g, "Gar:gA1", "Mac:mA1")
        self.assertEqual(sorted((x["measure"], x["value"], x["units"]) for x in r),
                         [("aa_identity", 0.95, "fraction"), ("dN_dS", 0.2, "ratio"), ("dS", 0.05, "substitutions per synonymous site")])
        self.assertEqual(G.evidence_of(self.g, "Gar:gA1"), [x for x in G.evidence_of(self.g, "Gar:gA1") if x["target_type"] != "pair"])   # pair records are not copy records

    def test_NEG_selection_label_is_never_imported(self):
        self.assertIn("measure refused: R3: an interpretation (selection / functional label) is not a sequence measurement", self.reasons("pairs_seq.tsv", "*"))
        self.assertFalse([m for m in self.g.nodes_of("measure") if "selection" in f"{self.N[m]['measure']} {self.N[m]['value']}".lower()])
        with tempfile.TemporaryDirectory() as t:
            write(t, "p.tsv", ["hap", "a", "b", "class"], [("Gar", "gA1", "gA2", "positive selection"), ("Gar", "gA2", "gA3", "class II")])
            g = loaded()
            n = G.import_evidence(g, {"file": "p.tsv", "source_lane": "X", "dimension": "sequence_divergence", "target": {"type": "pair", "hap": "hap", "a": {"id": "a"}, "b": {"id": "b"}},
                                      "measures": [{"column": "class", "name": "divergence_class", "type": "category"}]}, t)
            self.assertEqual((n["attached"], n["ledger"]), (1, 1)); G.gate(g)

    def test_not_estimable_values_are_records_not_zeros(self):
        r = {x["measure"]: (x["state"], x["value"]) for x in G.evidence_of(self.g, "Gar:gA2", "Gar:gA3") if x["source_lane"] == "FIX-D1"}
        self.assertEqual(r["dS"], ("not_estimable", None)); self.assertEqual(r["aa_identity"], ("measured", 0.8))


class TestRulePopulationResolution(Base):
    def test_POS_distinguishable_copies_keep_copy_resolution(self):
        r = G.evidence_of(self.g, "Gar:gA1", measure="snp_per_kb")[0]
        self.assertEqual((r["resolution"], r["value"], r["reassigned_from"]), ("copy", 2.5, ""))

    def test_POS_indistinguishable_copy_is_reported_at_the_locus_and_says_so(self):
        self.assertEqual(G.evidence_of(self.g, "Gar:gA2", measure="snp_per_kb"), [])
        locus = [l for l in G.view_loci(self.g, self.units) if l.endswith("FUX01|Gar|G1:1000-9300")][0]
        r = G.evidence_of(self.g, locus, measure="snp_per_kb")[0]
        self.assertEqual((r["resolution"], r["target_type"], r["value"], r["reassigned_from"]), ("aggregate", "locus", 4.0, "Gar:gA2"))
        self.assertIn("copies not distinguishable in the source: reported at locus level", r["note"])

    def test_NEG_copy_level_population_record_needs_a_declaration(self):
        g = loaded(); spec = {"file": "population.tsv", "source_lane": "X", "dimension": "population_variation", "target": {"type": "copy", "hap": "hap", "id": "gene"},
                              "measures": [{"column": "snp_per_kb"}]}
        self.assertEqual(G.import_evidence(g, spec, EVD)["attached"], 0)
        self.assertTrue(any("R4: a copy-level population record must declare" in r["reason"] for r in g.ledgers["evidence_reconcile"]))
        spec["distinguishable"] = {"col": "unique"}                                           # declared, but no aggregate target for the others
        n = G.import_evidence(g, spec, EVD); self.assertEqual((n["attached"], n["not_estimable"], n["ledger"]), (2, 1, 2))
        self.assertTrue(any("copy not distinguishable and no aggregate_to declared: not attached" in r["reason"] for r in g.ledgers["evidence_reconcile"]))

    def test_POS_hog_record_placed_through_its_member_genes(self):
        self.assertEqual(self.vals("HG|DBN8|OG0000001.1", "hog_specific_markers"), ["3.0"])


class TestReconciliation(Base):
    def test_NEG_every_unplaced_row_is_in_the_ledger_with_its_reason(self):
        self.assertEqual(self.reasons("phys_copies.tsv", "gZZ"), ["unmatched: no copy for this id / interval"])
        self.assertEqual(self.reasons("phys_copies.tsv", "4"), ["one-to-many: interval overlaps 2 copies (Gar:gA4;Gar:gX1)"])
        self.assertEqual(self.reasons("phys_copies.tsv", "gA3"), ["id and coordinates disagree: gA3 is Gar:gA3, interval hits ['Gar:gA2']"])
        self.assertEqual(self.reasons("pairs_seq.tsv", "4"), ["both ids of the pair resolve to the same physical copy"])
        self.assertEqual(self.reasons("locus_hist.tsv", "X_C03"), ["a cluster / locus id alone is not accepted: give coordinates or member genes"])
        self.assertTrue(self.reasons("locus_hist.tsv", "X_C04")[0].startswith("one-to-many: 2 loci"))
        self.assertEqual([r[:44] for r in self.reasons("hog_records.tsv")], ["a HOG / orthogroup id alone is not accepted:", "id names another group than the members: id ", "one-to-many: member genes lie in 2 groups (H"])

    def test_NEG_targets_in_an_excluded_interval_are_listed_and_not_attached(self):
        self.assertEqual(self.reasons("phys_copies.tsv", "gA8"), ["target in excluded assembly interval (FIX_G2_duplicate_interval): Gar:gA8"])
        self.assertEqual(self.reasons("pairs_seq.tsv", "5"), ["side b: target in excluded assembly interval (FIX_G2_duplicate_interval): Gar:gA8"])
        self.assertEqual(self.reasons("locus_hist.tsv", "X_C05"), ["target in excluded assembly interval (FIX_G2_duplicate_interval)"])
        self.assertEqual(G.evidence_of(self.g, "Gar:gA8"), []); self.assertEqual(self.g.edges_of("measure_on", dst="Gar:gA8"), [])

    def test_POS_historical_ids_resolve_through_aliases_and_membership(self):
        self.assertEqual(G.reconcile_copy(self.g, {"h": "Gar", "i": "rna-gA1.t2"}, {"hap": "h", "id": "i"}), ("Gar:gA1", ""))
        self.assertEqual(G.reconcile_copy(self.g, {"h": "Gar", "i": "unannot:G1:8000-9300"}, {"hap": "h", "id": "i"})[0], "Gar:miniprot:G1:8000-9300:+")
        locus = [l for l in G.view_loci(self.g, self.units) if l.endswith("FUX01|Gar|G2:900000-905000")][0]
        self.assertEqual(self.vals(locus, "neighbourhood_conservation"), ["conserved"])       # cluster X_C02, placed by its member genes


class TestConflictsAndStatus(Base):
    def test_POS_two_sources_that_disagree_are_both_kept(self):
        r = G.evidence_of(self.g, "Gar:gA1", measure="organization_class")
        self.assertEqual(sorted((x["source_lane"], x["value"]) for x in r), [("FIX-D1", "tandem"), ("FIX-O1", "proximal")])
        self.assertEqual(len({x["conflict_group"] for x in r}), 1); self.assertTrue(r[0]["conflict_group"].startswith("CF|"))
        self.assertEqual(r[0]["conflicts_with"], [r[1]["record_id"]])
        p = G.evidence_of(self.g, "Gar:gA1", "Gar:gA2", measure="aa_identity")
        self.assertEqual(sorted(x["value"] for x in p), [0.7, 0.9]); self.assertTrue(all(x["conflict_group"] for x in p))

    def test_NEG_agreement_or_small_numeric_difference_is_no_conflict(self):
        self.assertEqual({x["conflict_group"] for x in G.evidence_of(self.g, "Gar:gA2", measure="organization_class")}, {""})
        self.assertEqual({x["conflict_group"] for x in G.evidence_of(self.g, "Gar:gA2", "Gar:gA3", measure="aa_identity")}, {""})

    def test_records_are_provisional_and_tied_to_the_catalogue(self):
        d = G.catalogue_digest(self.g)
        self.assertEqual({(self.N[m]["status"], self.N[m]["catalogue_digest"]) for m in self.g.nodes_of("measure") + self.g.nodes_of("dup_node")}, {("PROVISIONAL", d)})
        self.assertEqual({i["catalogue_digest"] for i in self.g.meta["evidence_imports"]}, {d})

    def test_NEG_records_of_another_catalogue_fail_the_gate(self):
        g = loaded(); g.nodes["Gar:gA5"]["end"] += 10                                          # the catalogue changed after the import
        bad = [r["name"] for r in G.check(g) if not r["ok"]]
        self.assertIn("E08_provisional_and_current", bad)
        with self.assertRaises(G.GateError):
            G.gate(g)

    def test_NEG_tampering_is_caught_by_the_gate(self):
        g = loaded(); m = g.nodes_of("measure")[0]; g.add_edge("measure_on", m, "Gar:gA8")
        self.assertIn("E03_no_record_on_excluded_copy", [r["name"] for r in G.check(g) if not r["ok"]])
        g = loaded(); m = [x for x in g.nodes_of("measure") if g.nodes[x]["dimension"] == "physical_organization"][0]
        g.nodes[m]["target_type"] = "dup_node"
        self.assertIn("E04_physical_independent_of_history", [r["name"] for r in G.check(g) if not r["ok"]])
        g = loaded(); g.nodes["DN|T_alpha|n2"]["basis"] = "copy_number"
        self.assertIn("E05_history_has_basis", [r["name"] for r in G.check(g) if not r["ok"]])

    def test_POS_gate_passes_and_import_is_order_independent(self):
        G.gate(self.g)
        with open(MAP, encoding="utf-8") as f:
            m = json.load(f)
        g = G.build_file(SYN, reverse=True); G.import_mapping(g, {"dup_nodes": m["dup_nodes"], "evidence": list(reversed(m["evidence"]))}, EVD)
        self.assertEqual(sorted(g.nodes), sorted(self.g.nodes)); self.assertEqual(g.digest(), self.g.digest())


class TestRetrieval(Base):
    def test_counts_per_dimension_and_resolution(self):
        self.assertEqual(G.evidence_counts(self.g), {
            ("duplication_history", "HOG", "measured"): 2, ("physical_organization", "copy", "measured"): 8, ("physical_organization", "locus", "measured"): 2,
            ("population_variation", "HOG", "measured"): 1, ("population_variation", "aggregate", "measured"): 2, ("population_variation", "copy", "measured"): 2,
            ("population_variation", "copy", "not_estimable"): 1, ("sequence_divergence", "pair", "measured"): 9, ("sequence_divergence", "pair", "not_estimable"): 2})

    def test_view_table_keeps_not_measured_apart_from_zero(self):
        t = {r["target"]: r for r in G.evidence_view_table(self.g, self.units, "copy", [("population_variation", "snp_per_kb")])}
        c = "population_variation:snp_per_kb"
        self.assertEqual((t["Gar:gA1"][c], t["Gar:gA4"][c], t["Gar:gA5"][c], t["Gar:gA6"][c], t["Gar:gA2"][c]), ("2.5", "0.0", "not_estimable", "not_measured", "not_measured"))
        s = {r["group"]: r for r in G.summarize(self.g, self.units, "population_variation", "snp_per_kb")}
        self.assertEqual({k: s["FUX01"][k] for k in ("targets", "measured", "zero", "not_estimable", "not_measured")},
                         {"targets": 16, "measured": 2, "zero": 1, "not_estimable": 1, "not_measured": 13})
        self.assertEqual((s["FUX04"]["measured"], s["FUX04"]["not_measured"], s["FUX04"]["median_measured"]), (0, 3, ""))

    def test_tables_at_locus_and_group_level_across_views(self):
        loc = {r["target"].split("|", 2)[2]: r for r in G.evidence_view_table(self.g, self.units, "locus")}
        self.assertEqual(loc["FUX01|Gar|G1:1000-9300"]["population_variation:snp_per_kb"], "4.0")
        self.assertEqual(loc["FUX01|Gar|G1:1000-9300"]["physical_organization:neighbourhood_conservation"], "conserved")
        self.assertEqual(loc["FUX01|Mac|M1:1000-7600"]["physical_organization:neighbourhood_conservation"], "not_measured")
        hog = {r["group"]: r for r in G.evidence_view_table(self.g, self.g.meta["view_names"]["hog_dbn8"], "group")}
        self.assertEqual(hog["OG0000001.1"]["population_variation:hog_specific_markers"], "3.0")
        self.assertEqual(hog["OG0000001.2"]["population_variation:hog_specific_markers"], "not_measured")
        cp = {r["target"]: r for r in G.evidence_view_table(self.g, self.units, "copy")}
        self.assertEqual(cp["Gar:gA1"]["physical_organization:organization_class"], "tandem | proximal"); self.assertEqual(len(cp["Gar:gA1"]["conflict_groups"]), 1)

    def test_export_reload_and_cli(self):
        with tempfile.TemporaryDirectory() as t, contextlib.redirect_stdout(io.StringIO()) as buf:
            self.assertEqual(cli.main(["build", "--config", SYN, "--out", t]), 0)
            self.assertEqual(cli.main(["attach", t, "--mapping", MAP]), 0)
            g2 = G.Graph.load(t); self.assertEqual(g2.digest(), self.g.digest()); self.assertEqual(G.records_table(g2), G.records_table(self.g))
            with open(os.path.join(t, "evidence_records.tsv"), encoding="utf-8") as f:
                head = f.read(400)
            self.assertIn("PROVISIONAL evidence records, valid only for the copy catalogue " + G.catalogue_digest(self.g)[:16], head)
            self.assertTrue(os.path.exists(os.path.join(t, "ledger_evidence_reconcile.tsv")))
            self.assertEqual(cli.main(["evidence", t]), 0); self.assertEqual(cli.main(["evidence", t, "--target", "Gar:gA1", "--other", "Gar:gA2"]), 0)
            self.assertEqual(cli.main(["evidence", t, "--summary", "units", "population_variation", "snp_per_kb"]), 0)
        self.assertIn("sequence_divergence\tpair\tmeasured\t9", buf.getvalue())

    def test_inventory_row_becomes_an_import_entry(self):
        row = {"file": "pairs_other.tsv", "worklane": "FIX-V3", "dimension": "sequence_divergence", "resolution": "pair", "hap_column": "hap",
               "key_columns": "gene_a;gene_b", "measure_columns": "pident:fraction:number", "method": "fixture protein alignment"}
        spec = G.spec_from_inventory(row); spec["measures"][0]["name"] = "aa_identity_inventory"
        g = G.build_file(SYN); n = G.import_evidence(g, spec, EVD)
        self.assertEqual((n["attached"], n["ledger"]), (2, 0)); self.assertEqual(spec["target"], {"type": "pair", "hap": "hap", "a": {"id": "gene_a"}, "b": {"id": "gene_b"}})


class TestOneRealFamilyLayout(unittest.TestCase):
    """Layout test on a frozen cut of real WL05 / WL06 rows for GFC096 (acidic mammalian chitinase-like). Not a result."""
    @classmethod
    def setUpClass(cls):
        cls.g = G.build_file(os.path.join(FAM, "config.json")); cls.res = G.import_mapping(cls.g, os.path.join(FAM, "mapping.json"))

    def test_real_layouts_are_read_and_every_row_is_placed(self):
        g = self.g
        self.assertEqual(len(G.find_copies(g, hap="Gar")), 7); self.assertEqual(len(G.find_copies(g, hap="Mac")), 6)
        got = {(f, d): (n if isinstance(n, int) else (n["attached"], n["not_estimable"], n["ledger"])) for _, f, d, n in self.res}
        self.assertEqual(got, {("WL05_D2b_duplication_events.cut.tsv", "dup_nodes"): 15,
                               ("WL05_D1_genes_modes.cut.tsv", "physical_organization"): (12, 0, 1),      # D1 `mode` refused (review 2026-11-29); n_partners kept
                               ("WL05_D1_pairs_modes.cut.tsv", "sequence_divergence"): (123, 12, 0),
                               ("WL05_D1_pairs_modes.cut.tsv", "physical_organization"): (61, 20, 0),
                               ("WL06_evol_genes_all.cut.tsv", "duplication_history"): (12, 0, 0),
                               ("WL06_evol_genes_all.cut.tsv", "sequence_divergence"): (11, 1, 0),
                               ("WL06_evol_genes_genome.cut.tsv", "population_variation"): (14, 10, 0),
                               ("WL06_locus_outcomes.cut.tsv", "physical_organization"): (2, 0, 0)})
        led = g.ledgers.get("evidence_reconcile", []); self.assertEqual([r["target_type"] for r in led], ["D1_mode"]); self.assertIn("measure refused", led[0]["reason"]); G.gate(g)    # only the refused D1 mode (review 2026-11-29)

    def test_what_the_layouts_allow(self):
        g = self.g; N = g.nodes
        pos = sorted(N[d]["position"] for d in g.nodes_of("dup_node"))
        self.assertEqual({p: pos.count(p) for p in set(pos)}, {"before_split": 9, "not_applicable": 6})
        self.assertEqual(g.edges_of("copy_under_dup_node"), [])                              # D2b lists no leaves: nodes cannot be tied to copies
        self.assertEqual(G.evidence_of(g, "Mac:LOC128510606"), [])                            # a LiftOn copy that no WL05 / WL06 table of the cut holds
        r = G.evidence_of(g, "Gar:LOC128510014", "Gar:LOC128510015", measure="dS")
        self.assertEqual([(x["source_lane"], round(x["value"], 4)) for x in r], [("WL05/D1", 0.1017)])
        self.assertEqual({N[m]["resolution"] for m in g.nodes_of("measure") if N[m]["dimension"] == "population_variation"}, {"aggregate"})
        vid = g.meta["view_names"]["labels"]; loc = [l for l in G.view_loci(g, vid) if "Gar|C_gar_LG22" in l][0]
        self.assertEqual([x["value"] for x in G.evidence_of(g, loc, measure="sister_genome_outcome")], ["SIMILAR"])

    def test_NEG_real_columns_that_the_rules_refuse(self):
        g = G.build_file(os.path.join(FAM, "config.json"))
        copy = {"type": "copy", "hap": "hap", "id": "locus"}
        a = G.import_evidence(g, {"file": "WL06_evol_genes_all.cut.tsv", "source_lane": "WL06", "dimension": "physical_organization", "target": copy,
                                  "measures": [{"column": "MECH_PRIMARY", "type": "category"}, {"column": "POS_CLASS", "type": "category"}]}, FAM)
        self.assertEqual((a["attached"], a["refused_measures"]), (0, 2))                      # review 2026-11-29: MECH_PRIMARY refused (mechanism), POS_CLASS refused (not in the allowed measures of the dimension)
        b = G.import_evidence(g, {"file": "WL05_D1_pairs_modes.cut.tsv", "source_lane": "WL05/D1", "dimension": "duplication_history", "basis": "ks_clock",
                                  "target": {"type": "pair", "hap": "hap", "a": {"id": "a"}, "b": {"id": "b"}},
                                  "measures": [{"column": "age", "type": "category"}, {"column": "polarity", "type": "category"}]}, FAM)
        self.assertEqual(b["attached"], 0)                                                    # dS-clock "age" is not a phylogenetic basis
        c = G.import_evidence(g, {"file": "WL06_evol_genes_all.cut.tsv", "source_lane": "WL06", "dimension": "sequence_divergence",
                                  "target": {"type": "copy", "id": "locus"}, "measures": [{"column": "KS_MIN_PARALOG"}]}, FAM)
        self.assertEqual(c["attached"] + c["not_estimable"], 1)                               # without the haplotype only ids present in one haplotype resolve
        self.assertEqual(sum("ambiguous: id" in r["reason"] for r in g.ledgers["evidence_reconcile"]), 11)
        d = G.import_evidence(g, {"file": "WL06_evol_genes_all.cut.tsv", "source_lane": "WL06", "dimension": "sequence_divergence",
                                  "target": {"type": "copy", "hap": "hap", "id": "gene"}, "measures": [{"column": "KS_MIN_PARALOG"}]}, FAM)
        self.assertEqual(d["attached"], 0)                                                    # OrthoFinder ids (Cgari_...) are not aliases of the catalogue
        G.gate(g)


if __name__ == "__main__":
    unittest.main(verbosity=2)


class TestInventoryRowsL11(unittest.TestCase):
    """Three rows of the L11 identifier check (frozen in fixtures/family_chitinase/L11_identifier_check.cut.tsv) turned into import
    entries and run on the one-family cut. The inventory rows carry no dimension and no measure column: those are added here."""
    CUT = {"D1_genes_modes.tsv": "WL05_D1_genes_modes.cut.tsv", "D1_pairs_modes.tsv": "WL05_D1_pairs_modes.cut.tsv", "evol_genes_v02_all.tsv": "WL06_evol_genes_all.cut.tsv"}

    def setUp(self):
        from gfcgraph.model import read_tsv
        self.rows = {os.path.basename(r["source_file"].replace("\\", "/")): r for r in read_tsv(os.path.join(FAM, "L11_identifier_check.cut.tsv"))}
        self.g = G.build_file(os.path.join(FAM, "config.json"))

    def spec(self, name, dimension, column, name_=None):
        s = G.spec_from_inventory(self.rows[name]); s["file"] = self.CUT[name]; s["dimension"] = dimension; s["source_lane"] = "L11 row"
        s["measures"] = [{"column": column, "name": name_ or column, "type": "category" if column == "mode" else "number"}]
        return s

    def test_POS_gene_id_row_fits_as_written(self):
        s = self.spec("D1_genes_modes.tsv", "physical_organization", "n_partners")
        self.assertEqual(s["target"], {"type": "copy", "hap": "hap", "id": "gene"}); self.assertEqual(G.import_evidence(self.g, s, FAM)["attached"], 12)

    def test_NEG_real_D1_mode_rows_never_enter_as_physical_evidence_under_any_name_EVOL_WL0506_I006(self):
        for nm in ("mode", "organization_class", "position_class"):                # the real column `mode` (tandem / proximal / ...), also when renamed to an allowed measure name
            g = G.build_file(os.path.join(FAM, "config.json")); s = self.spec("D1_genes_modes.tsv", "physical_organization", "mode", nm); n = G.import_evidence(g, s, FAM)
            self.assertEqual((n["attached"], n["refused_measures"]), (0, 1)); self.assertFalse([m for m in g.nodes_of("measure")])
            self.assertTrue(any("refused" in r["reason"] for r in g.ledgers["evidence_reconcile"])); G.gate(g)

    def test_NEG_mode_vocabulary_in_the_values_refuses_the_column_whatever_its_name(self):
        import tempfile
        with tempfile.TemporaryDirectory() as t:
            with open(os.path.join(t, "x.tsv"), "w", encoding="utf-8") as f:
                f.write("hap\tgene\tarrangement\nGar\tgene-LOC128510771\ttandem\nGar\tgene-LOC128510605\tWGD\n")
            g = G.build_file(os.path.join(FAM, "config.json"))
            n = G.import_evidence(g, {"file": "x.tsv", "source_lane": "X", "dimension": "physical_organization", "target": {"type": "copy", "hap": "hap", "id": "gene"},
                                      "measures": [{"column": "arrangement", "name": "organization_class", "type": "category"}]}, t)
            self.assertEqual((n["attached"], n["refused_measures"]), (0, 1)); self.assertIn("vocabulary", " ".join(r["reason"] for r in g.ledgers["evidence_reconcile"]))

    def test_NEG_L11_do_not_promote_row_is_refused_and_caveats_are_carried_EVOL_WL0506_I036_I047(self):
        from gfcgraph.model import read_tsv
        inv = {r["reliability"]: r for r in read_tsv(os.path.join(FAM, "L11_inventory_reliability.cut.tsv"))}; self.assertEqual(set(inv), {"reusable", "reusable_with_caveat", "do_not_promote"})
        def spec(rel, dim, col, typ="number"):
            row = dict(inv[rel], haplotype_from="hap", columns="a,b", key_columns=""); s = G.spec_from_inventory(row); s["file"] = "WL05_D1_pairs_modes.cut.tsv"; s["source_lane"] = "L11 " + inv[rel]["row_id"]
            s["dimension"] = dim; s["target"] = {"type": "pair", "hap": "hap", "a": {"id": "a"}, "b": {"id": "b"}}; s["measures"] = [{"column": col, "name": col, "type": typ}]; return s
        g = G.build_file(os.path.join(FAM, "config.json"))
        bad = spec("do_not_promote", "duplication_history", "mode", "category"); bad["basis"] = "gene_tree"; self.assertEqual(bad["reliability"], "do_not_promote")
        n = G.import_evidence(g, bad, FAM); self.assertEqual(n["attached"], 0); self.assertIn("do_not_promote", g.ledgers["evidence_reconcile"][-1]["reason"])
        cav = spec("reusable_with_caveat", "sequence_divergence", "dS"); n = G.import_evidence(g, cav, FAM); self.assertGreater(n["attached"], 0)
        recs = [g.nodes[m] for m in g.nodes_of("measure")]; self.assertTrue(all(r["inventory_reliability"] == "reusable_with_caveat" and "inventory reliability" in r["uncertainty"] for r in recs))
        self.assertTrue(any(r["reason"].startswith("flag:") for r in g.ledgers["evidence_reconcile"]))
        ok = spec("reusable", "physical_organization", "gene_dist"); self.assertEqual(ok["reliability"], "reusable"); self.assertIn("affected_by_assembly_duplicates", ok)
        self.assertGreater(G.import_evidence(g, ok, FAM)["attached"], 0); G.gate(g)

    def test_POS_transcript_pair_row_fits_as_written(self):
        s = self.spec("D1_pairs_modes.tsv", "sequence_divergence", "dS")
        self.assertEqual(s["target"], {"type": "pair", "hap": "hap", "a": {"id": "a"}, "b": {"id": "b"}})
        n = G.import_evidence(self.g, s, FAM); self.assertEqual((n["attached"] + n["not_estimable"], n["ledger"]), (27, 0))

    def test_NEG_orthofinder_id_row_needs_a_bridge_and_the_haplotype_from_the_id(self):
        s = self.spec("evol_genes_v02_all.tsv", "sequence_divergence", "KS_MIN_PARALOG")
        n = G.import_evidence(self.g, s, FAM); self.assertEqual((n["attached"], n["ledger"]), (0, 12))        # as written: nothing resolves
        s["derive"] = [{"new": "gene_from_sid", "col": "gene", "map": {"file": "WL06_evol_genes_genome.cut.tsv", "from": "sid", "to": "gene"}}]
        s["target"] = {"type": "copy", "id": "gene_from_sid", "hap": {"col": "gene", "regex": "^(C[a-z]+)_", "values": {"Cgari": "Gar", "Cmacr": "Mac"}}}
        n = G.import_evidence(self.g, s, FAM); self.assertEqual((n["attached"] + n["not_estimable"], n["ledger"]), (12, 0)); G.gate(self.g)

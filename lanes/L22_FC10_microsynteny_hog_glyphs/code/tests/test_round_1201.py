"""Fixture tests of the 1 Dec 2026 round (synthetic; NOT validation on real data). Run from code\\:
   python -B -m unittest tests.test_round_1201 -v
C1 residual mark, C2 label source, C3 states and reason codes (column present / absent), C4 discovery routes, C5 equal scale and
scale bar, C6 manuscript mode, C7 orthogroup strip, C8 size table; fragments layout; assembly gaps; orientation runs."""
import os, sys, io, shutil, tempfile, unittest, contextlib
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE)); sys.path.insert(0, HERE)
import pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from fc10 import config as C, data as D, extra as E, render as R, ms as M
import make_fixture as F


def build(root, schema=False, residual_list=False, edit=None, of_record=False):
    ov = F.make(root); rec = os.path.join(ov["assignment_root"], "RUN_OF_RECORD_synthetic", "B4_copies_SYN.tsv")
    a = pd.read_csv(rec, sep="\t", comment="#"); cat = pd.read_csv(ov["catalogue"], sep="\t")
    if schema:                                                   # the columns of the config block, as the upstream code will write them
        a["group_kind"] = ["residual" if g == "N12.gBBB" else ("root_stable" if isinstance(g, str) and g else "") for g in a.group]
        a["group_flags"] = ""; a["assignment_state"] = ["assigned" if s == "assigned" else "unresolved_by_root" for s in a.state]
        cat["reason_code"] = ["dc" if c == "Gar:f9" else "" for c in cat.copy_id]
        cat["discovery_source"] = ["miniprot;synteny" if c == "Gar:f10" else "lifton" for c in cat.copy_id]
    cat["sources_of_copy"] = ["wl06_h1;candidate" if c == "Gar:f10" else "braker3;lifton" for c in cat.copy_id]; cat["length"] = 500; cat["domains"] = "PF00622;PF00643"
    if edit:
        a, cat = edit(a, cat)
    a.to_csv(rec, sep="\t", index=False); cat.to_csv(ov["catalogue"], sep="\t", index=False)
    if residual_list:
        ov["residual_copies"] = os.path.join(root, "residual.tsv")
        pd.DataFrame([dict(family="SYN", subset_id="SYN_S01", level="N12", copy_id=c, leaf=c, residual_group_size=5) for c in ("Gar:f1", "Gar:f2", "Gar:f3", "Mac:f1", "Mac:f2")]).to_csv(ov["residual_copies"], sep="\t", index=False)
    ov["of_record"] = of_record
    p = C.paths("SYN", ov)
    with contextlib.redirect_stdout(io.StringIO()):
        cat = D.load_catalogue(p); asg = D.load_assignments(p); ann = D.annotate(cat, asg); oto = D.load_oto(p); leg, _ = D.group_legend(p, ann); pairs = D.locus_pairs(p, ann, oto)
        tabs = D.build_pair(p, ann, oto, pairs.iloc[0].to_dict(), leg)
    return dict(p=p, cat=cat, ann=ann, tabs=tabs)


class Base(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.root = tempfile.mkdtemp(prefix="fc10_r1201_"); cls.col = build(os.path.join(cls.root, "col"), schema=True); cls.fb = build(os.path.join(cls.root, "fb")); cls.rl = build(os.path.join(cls.root, "rl"), residual_list=True)
    @classmethod
    def tearDownClass(cls):
        plt.close("all"); shutil.rmtree(cls.root, ignore_errors=True)
    def copies(self, x):
        return x["tabs"]["copies"].set_index("copy_id")


class TestVocabulary(Base):
    def test_C1_residual_from_column(self):
        c = self.copies(self.col)
        self.assertEqual(c.assignment_status["Gar:f4"], "assigned_residual"); self.assertEqual(c.group_residual["Gar:f4"], "yes"); self.assertEqual(c.assignment_status["Gar:f1"], "assigned"); self.assertEqual(c.group_residual["Gar:f1"], "no")
        self.assertEqual(c.assignment_state["Gar:f4"], "residual group"); self.assertNotIn("group_kind", c.fallbacks["Gar:f4"]); self.assertEqual(c.group_id["Gar:f4"], "N12.gBBB")
    def test_C1_residual_fallback_list_and_not_recorded(self):
        c = self.copies(self.rl); self.assertEqual(c.assignment_status["Gar:f1"], "assigned_residual"); self.assertEqual(c.assignment_status["Gar:f4"], "assigned"); self.assertIn("group_kind: column absent, residual groups read from the residual-copies list", c.fallbacks["Gar:f1"])
        c = self.copies(self.fb); self.assertEqual(c.group_residual["Gar:f1"], "not_recorded"); self.assertEqual(c.assignment_status["Gar:f1"], "assigned"); self.assertIn("residual kind not recorded", c.fallbacks["Gar:f1"])
        self.assertTrue(any("NOT RECORDED" in l for l in self.fb["p"]["schema_log"]))
    def test_C2_label_source(self):
        self.assertEqual(self.fb["tabs"]["meta"]["label_prefix"], "C"); self.assertEqual(C.label_prefix(True, "N12"), "H"); self.assertEqual(C.label_prefix(True, "N0"), "C")
        self.assertTrue(C.run_is_refused_as_record("L14_CHECK_T1_17taxa_2026-12-01")); self.assertTrue(C.run_is_refused_as_record("B4fix_TRIM_S06")); self.assertFalse(C.run_is_refused_as_record("L14_B4_RECORD_2026-12-02"))
        x = build(os.path.join(self.root, "rec"), schema=True, of_record=True); self.assertEqual(x["tabs"]["meta"]["label_prefix"], "H")
        rows, info = M.render_pair(x["tabs"], dpi=60); self.assertTrue(all(v.startswith("H") for v in info["labels"].values())); plt.close(info["fig"])
        rows, info = M.render_pair(self.fb["tabs"], dpi=60); self.assertTrue(all(v.startswith("C") for v in info["labels"].values())); plt.close(info["fig"])
        self.assertEqual(R.display_label("H3", "C"), "C3"); self.assertEqual(R.display_label("H3", ""), "H3")
    def test_C3_reason_code_column_and_fallback(self):
        c = self.copies(self.col); self.assertEqual(c.reason_code["Gar:f9"], "dc"); self.assertNotIn("reason_code", c.fallbacks["Gar:f9"])
        c = self.copies(self.fb); self.assertEqual(c.reason_code["Gar:f9"], "np"); self.assertIn("reason_code: column absent, code from the text of catalogue column reasons", c.fallbacks["Gar:f9"])
        self.assertEqual(c.reason_text["Gar:f9"], "no protein sequence (pseudogene record)"); self.assertEqual(c.reason_code["Gar:f1"], "")
        self.assertEqual(D.reason_code_of("membership rejected;no protein sequence (x)"), "mr+np"); self.assertEqual(D.reason_code_of("fragment: length 12 < 0.5 x median 544.5"), "fr")
        self.assertEqual(D.reason_code_of("a text the vocabulary does not hold"), "ot"); self.assertEqual(D.reason_code_of(""), "nr")
    def test_C3_two_states_and_unknown_state(self):
        c = self.copies(self.col); self.assertEqual(c.assignment_state["Gar:f8"], "unresolved after analysis"); self.assertEqual(c.assignment_state["Gar:f10"], "analysis not yet completed")
        self.assertNotEqual(C.STATUS["unresolved_by_root"][1], C.STATUS["assignment_pending"][1]); self.assertNotIn("pending", set(C.STATE_CLASS.values()))
        def ed(a, cat):
            a["assignment_state"] = ["a_new_word" if c == "Gar:f8" else ("pending" if c == "Mac:f7" else "assigned") for c in a.copy_id]; return a, cat
        c = self.copies(build(os.path.join(self.root, "unk"), edit=ed))
        self.assertEqual(c.assignment_status["Gar:f8"], "state_not_in_vocabulary"); self.assertEqual(c.group_id["Gar:f8"], ""); self.assertEqual(c.assignment_state["Mac:f7"], "analysis not yet completed")
    def test_C4_discovery_routes_separate_from_assignment(self):
        c = self.copies(self.col); self.assertEqual(c.discovery_source["Gar:f10"], "M;Y"); self.assertEqual(c.discovery_source["Gar:f1"], "L"); self.assertNotIn("discovery_source", c.fallbacks["Gar:f10"])
        c = self.copies(self.fb); self.assertEqual(c.discovery_source["Gar:f10"], "A;K"); self.assertEqual(c.discovery_source["Gar:f1"], "B;L"); self.assertIn("discovery_source: column absent", c.fallbacks["Gar:f1"])
        self.assertEqual(c.assignment_status["Gar:f10"], "assignment_pending")          # the route never changes the assignment


class TestManuscriptMode(Base):
    def draw(self, x=None, **kw):
        kw.setdefault("detail", "diagnostic")                     # fix round: strips and codes are drawn in the diagnostic version only
        rows, info = M.render_pair((x or self.col)["tabs"], outbase=os.path.join(self.root, "out", self.id().split(".")[-1]), formats=("png", "pdf"), dpi=80, **kw); return rows.set_index("check"), info
    def test_C5_C6_C7_page_passes_its_audit(self):
        a, info = self.draw(stamp="DRAFT")
        self.assertEqual(list(a[a.status == "FAIL"].index), []); self.assertEqual(a.value["one_glyph_per_copy_drawn"], 18); self.assertEqual(a.value["copies_drawn_equal_catalogue_interval"], "{'Gar': 11, 'Mac': 7}")
        self.assertEqual(a.status["identical_physical_scale_bp_per_mm"], "PASS"); bp = list(info["bp_per_mm"].values()); self.assertAlmostEqual(bp[0], bp[1], places=6); self.assertEqual(a.status["scale_bar_drawn"], "PASS")
        self.assertIn("assigned_residual=4", a.value["glyphs_by_state"]); self.assertEqual(a.status["residual_groups_carry_the_residual_mark"], "PASS"); self.assertIn("glyph:assigned_residual", info["legend_keys"])
        self.assertNotIn("nb:rearrangement", info["legend_keys"]); self.assertEqual(info["links_omitted"], {"one_to_one_not_supported": 0, "ambiguous_many": 2})      # no orange; ambiguous links stay out (the fixture's unsupported pair has its partner outside the window: table only)
        self.assertIn("og:OGSYN", info["legend_keys"]); self.assertIn("code:dc", info["legend_keys"]); self.assertIn("disc:M", info["legend_keys"]); self.assertIn("disc:Y", info["legend_keys"])
        self.assertEqual(a.status["every_colour_and_mark_in_the_key"], "PASS"); self.assertGreaterEqual(float(a.value["smallest_text_pt_at_printed_width"]), 6.5); self.assertAlmostEqual(info["width_mm"], 183.0)
        self.assertEqual(a.detail["fallbacks_used_because_columns_absent"], "assignment_state: column absent, state read from column state");       # only the copy of the per-subset TEST run, whose file has no such column
        self.assertTrue(os.path.getsize(info["files"][1]) > 5000); plt.close(info["fig"])
        f = M.crosswalk(self.col["tabs"], info, os.path.join(self.root, "out", "cw.tsv")); cw = pd.read_csv(f, sep="\t", comment="#"); self.assertEqual(sorted(cw.group_id), ["N12.gAAA", "N12.gBBB", "N12.gCCC"]); self.assertEqual(set(cw[cw.group_id == "N12.gBBB"].residual_group), {"yes"})
    def test_inset_holds_the_dense_copies_once(self):
        a, info = self.draw(); self.assertIn("Gar", info["insets"]); self.assertGreaterEqual(info["insets"]["Gar"]["copies"], 4); self.assertGreaterEqual(info["insets"]["Gar"]["magnification"], 2.0); plt.close(info["fig"])
        a2, info2 = self.draw(inset=False); self.assertEqual(info2["insets"], {}); self.assertEqual(a2.value["one_glyph_per_copy_drawn"], 18); plt.close(info2["fig"])
    def test_fallbacks_are_named_in_the_audit(self):
        a, info = self.draw(self.fb); d = a.detail["fallbacks_used_because_columns_absent"]; plt.close(info["fig"])
        for k in ("assignment_state: column absent", "group_kind: column absent", "reason_code: column absent", "discovery_source: column absent"):
            self.assertIn(k, d)
    def test_NEG_residual_group_drawn_as_plain_group_fails(self):
        t = dict(self.col["tabs"]); c = t["copies"].copy(); c.loc[c.copy_id == "Gar:f1", "group_residual"] = "yes"; t["copies"] = c
        with self.assertRaises(R.AuditError) as e:
            M.render_pair(t, dpi=60)
        self.assertTrue("residual_groups_carry_the_residual_mark" in str(e.exception) or "one_residual_kind_per_group" in str(e.exception))
    def test_NEG_copy_missing_from_the_page_fails(self):
        x = build(os.path.join(self.root, "negc"), schema=True); cat = pd.read_csv(x["p"]["catalogue"], sep="\t"); new = cat.iloc[[0]].copy(); new["copy_id"] = "Gar:planted"; new["start"] += 50_000; new["end"] += 50_000
        pd.concat([cat, new]).to_csv(x["p"]["catalogue"], sep="\t", index=False)
        with self.assertRaises(R.AuditError) as e:
            M.render_pair(x["tabs"], dpi=60)
        self.assertIn("copies_drawn_equal_catalogue_interval", str(e.exception))
    def test_diagnostic_mode_draws_residual_mark_and_codes(self):
        rows, info = R.render(self.col["tabs"], mode="gallery", outbase=os.path.join(self.root, "out", "diag"), formats=("png",), dpi=80); a = rows.set_index("check"); plt.close(info["fig"])
        self.assertEqual(list(a[a.status == "FAIL"].index), []); self.assertIn("glyph:assigned_residual", info["legend_kinds"]); self.assertIn("codes", info["legend_kinds"]); self.assertIn("assigned_residual=4", a.value["glyphs_by_state"])
        self.assertIn("link:ambiguous_many", info["legend_kinds"]); self.assertIn("nb:one-to-one partner outside the window or not supported", info["legend_kinds"])           # the diagnostic page keeps every layer
    def test_fragments_layout_counts_and_lists_what_is_outside(self):
        fr = pd.DataFrame([dict(haplotype="Gar", chromosome=F.GAR, start=560_000, end=606_000), dict(haplotype="Mac", chromosome=F.MAC, start=1_650_000, end=1_704_000)])
        rows, info = M.render_fragments(self.col["tabs"], fr, outbase=os.path.join(self.root, "out", "frag"), formats=("png",), dpi=80, title_parts=["Synthetic fragments"]); a = rows.set_index("check"); plt.close(info["fig"])
        self.assertEqual(list(a[a.status == "FAIL"].index), []); self.assertEqual(a.value["one_glyph_per_copy_drawn"], 12); self.assertEqual(a.value["not_drawn_or_dropped"], 6); self.assertIn("Gar:f9", a.detail["not_drawn_or_dropped"])
        self.assertEqual(a.status["identical_physical_scale_bp_per_mm"], "PASS")


class TestUpstreamSchemaOfRecord(Base):
    """the names and values of L08 RECEIPT_L08_B4_residual_rootset_2026-12-01.md, section 2 (SCHEMA FOR READERS)"""
    def test_values_of_the_receipt_and_the_copy_states_table(self):
        def ed(a, cat):
            a["group_kind"] = ["residual" if g == "N12.gBBB" else ("singleton" if g == "N12.gDDD" else ("hog" if isinstance(g, str) and g else "")) for g in a.group]
            a["group_flags"] = ["residual_in_other_configuration" if g == "N12.gAAA" else "" for g in a.group]          # a caution flag on a hog: NOT a residual group
            a["assignment_state"] = ["in_residual_group" if g == "N12.gBBB" else ("assigned_root_stable_group" if s == "assigned" else "unresolved_after_analysis") for g, s in zip(a.group, a.state)]
            a["assignment_cause"] = ["" if s == "assigned" else "unresolved_by_root" for s in a.state]; a["reason_code"] = ""; a["discovery_source"] = "lifton;braker3"
            return a, cat
        root = os.path.join(self.root, "rcpt"); x = build(root, edit=ed); p = x["p"]; folder = os.path.join(p["assignment_root"], "RUN_OF_RECORD_synthetic")
        st = pd.DataFrame([dict(copy_id="Gar:f9", assignment_state="not_in_tree", assignment_cause="see_reason_code", reason_code="no_protein_sequence;fragment_below_length_limit", discovery_source="lifton_pseudogene"),
                           dict(copy_id="Gar:f10", assignment_state="analysis_not_completed", assignment_cause="no_tree_file_delivered_for_the_subset", reason_code="", discovery_source="candidate;wl06_h1"),
                           dict(copy_id="Gar:f1", assignment_state="assigned_root_stable_group", assignment_cause="", reason_code="", discovery_source="lifton;braker3")])
        st.to_csv(os.path.join(folder, "B4_copy_states_SYN.tsv"), sep="\t", index=False); p.pop("_cache", None)
        with contextlib.redirect_stdout(io.StringIO()):
            cat = D.load_catalogue(p); asg = D.load_assignments(p); ann = D.annotate(cat, asg)
        c = ann.set_index("copy_id")
        self.assertEqual(c.assignment_status["Gar:f4"], "assigned_residual"); self.assertEqual(c.assignment_status["Gar:f1"], "assigned"); self.assertEqual(c.group_residual["Gar:f1"], "no")
        self.assertEqual(c.assignment_status["Mac:f6"], "residual_singleton"); self.assertEqual(c.assignment_status["Gar:f8"], "unresolved_by_root")
        self.assertEqual(c.assignment_status["Gar:f9"], "not_in_a_tree"); self.assertEqual(c.reason_code["Gar:f9"], "np+fr"); self.assertNotIn("reason_code", c.fallbacks["Gar:f9"]); self.assertEqual(c.discovery_source["Gar:f9"], "P")
        self.assertEqual(c.assignment_status["Gar:f10"], "assignment_pending"); self.assertEqual(c.discovery_source["Gar:f10"], "K;A"); self.assertEqual(c.discovery_source["Gar:f1"], "L;B")
        self.assertTrue(any("B4_copy_states" in l for l in p["schema_log"]))


class TestSizesGapsRuns(Base):
    def test_C8_size_table(self):
        x = self.col; s = E.size_table(x["p"], x["tabs"], x["cat"], labels={"Gar:f1": "C1"}).set_index("copy_id")
        self.assertEqual(len(s), 18); self.assertEqual(int(s.genomic_span_bp["Gar:f1"]), 4001); self.assertEqual(int(s.protein_length_aa["Gar:f1"]), 500); self.assertEqual(s.domain_architecture["Gar:f1"], "PF00622;PF00643")
        self.assertEqual(s.cds_length_bp["Gar:f1"], ""); self.assertIn("no gene model with a CDS", s.cds_source["Gar:f1"]); self.assertEqual(s.figure_label["Gar:f1"], "C1")
        f = E.write_size_table(s.reset_index(), os.path.join(self.root, "out", "sizes.tsv")); self.assertTrue(open(f, encoding="utf-8").readline().startswith("# Per-copy sizes"))
    def test_cds_table_from_gff(self):
        g = os.path.join(self.root, "mini.gff3"); L = ["##gff-version 3", "c1\tx\tgene\t1\t900\t.\t+\t.\tID=gene-G1", "c1\tx\tmRNA\t1\t900\t.\t+\t.\tID=rna-1;Parent=gene-G1", "c1\tx\tCDS\t1\t300\t.\t+\t0\tID=cds-1;Parent=rna-1",
                                                     "c1\tx\tCDS\t601\t900\t.\t+\t0\tID=cds-1b;Parent=rna-1", "c1\tx\tmRNA\t1\t900\t.\t+\t.\tID=rna-2;Parent=gene-G1", "c1\tx\tCDS\t1\t90\t.\t+\t0\tID=cds-2;Parent=rna-2"]
        open(g, "w").write("\n".join(L) + "\n"); p = dict(genes_Gar=g, gene_cache=os.path.join(self.root, "cache2")); t = E.cds_table(p, "Gar").set_index("gid")
        self.assertEqual((int(t.n_transcripts_with_cds["G1"]), int(t.cds_bp_longest["G1"]), t.transcript_longest["G1"]), (2, 600, "rna-1"))
    def test_assembly_gaps_from_fasta(self):
        fa = os.path.join(self.root, "a.fa"); seq = "A" * 70 + "N" * 25 + "C" * 55 + "n" * 3 + "G" * 27
        with open(fa, "w", newline="\n") as f:
            f.write(">c1\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n")
        open(fa + ".fai", "w").write(f"c1\t{len(seq)}\t4\t60\t61\n")
        g, msg = E.assembly_gaps(dict(fasta_Gar=fa), "Gar", "c1", 1, 180); self.assertEqual([(r.start, r.end) for r in g.itertuples()], [(71, 95), (151, 153)])
        g, msg = E.assembly_gaps(dict(fasta_Gar=fa), "Gar", "c1", 80, 120); self.assertEqual([(r.start, r.end) for r in g.itertuples()], [(80, 95)])
        g, msg = E.assembly_gaps(dict(fasta_Gar=""), "Gar", "c1", 1, 10); self.assertIn("NOT drawn", msg)
    def test_orientation_runs(self):
        d = pd.DataFrame(dict(start=[1, 10, 20, 30, 40], end=[5, 15, 25, 35, 45], strand=list("++-++"))); r = E.orientation_runs(d); self.assertEqual(list(r.n), [2, 1, 2]); self.assertEqual(list(r.strand), ["+", "-", "+"])


if __name__ == "__main__":
    unittest.main(verbosity=2)

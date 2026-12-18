"""Tests of hogweave_modules.tiptracks (WL135 increment 2): planted tree with answers written by hand, then the leaf counts of
Fig. 8 a of the stored figure ledger (skipped where the stored tables are not on this machine).

    python -B -X utf8 -m unittest tests.test_tiptracks -v          (from the repository root)
Stored tables: folder in HOGWEAVE_B4_TRIM, domain atlas tables in HOGWEAVE_DOMATLAS (parent of domatlas_TRIM_all)."""
import collections
import importlib.util
import os
import sys
import tempfile
import unittest

sys.dont_write_bytecode = True
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
from hogweave_modules import locusmap as LM, tiptracks as TT, weaveguard as WG  # noqa: E402

BRIDGE_MD5 = "713b72e3152adac8913a93ac16e8ff4c"   # 18 Dec: Page.mark = RAW for an empty key list; weavesuite/bridge.py needs the same change

HAS_MPL = importlib.util.find_spec("matplotlib") is not None
B4 = os.environ.get("HOGWEAVE_B4_TRIM", "E:/_WL88_HOGweave_rootrule_2026-12-08/B4/AUTHOR_RULE_NO_OUTGROUP_T1_17taxa_gfc077_2026-12-08")
ATLAS = os.environ.get("HOGWEAVE_DOMATLAS", "F:/data/_WL135_weave_sequence_features_r03_2026-12-17/cases/_dev_increment2")
WL52 = "WL52_InterProScan_merged"

# ((g1:1,m1:1)90/96:1,(a1:1,a2:2)50/75:1,g2:3)root ... g1 and m1 share the gene id LOC1
NODES = [("0", "", "False", "", "", ""), ("1", "0", "False", "1", "90", "96"), ("2", "1", "True", "1", "", ""), ("3", "1", "True", "1", "", ""), ("4", "0", "False", "1", "50", "75"),
         ("5", "4", "True", "1", "", ""), ("6", "4", "True", "2", "", ""), ("7", "0", "True", "3", "", "")]
LEAVES = [("2", "L1", "Clarias_gariepinus", "Gar", "Gar:LOC1", "g1p"), ("3", "L2", "Clarias_macrocephalus", "Mac", "Mac:LOC1", "m1p"), ("5", "L3", "Channallabes_apus", "", "", "a1p"),
          ("6", "L4", "Channallabes_apus", "", "", "a2p"), ("7", "L5", "Clarias_gariepinus", "Gar", "", "g2p")]


def nodes():
    lab = {r[0]: "%s|%s|T" % (r[2], r[1]) for r in LEAVES}
    return [dict(tree_id="T", node_index=a, parent_index=b, is_leaf=c, branch_length=d, support_1=e, support_2=f, label_as_given=lab.get(a, "")) for a, b, c, d, e, f in NODES]


def leaves():
    return [dict(tree_id="T", node_index=i, leaf_id=k, species=s, hap=h, copy_id=c, seq_id=p, leaf_label="%s|%s|T" % (s, k), group="G1" if c else "", group_kind="hog" if c else "",
                 state_with_kind="assigned: group of kind hog" if c else "not a catalogue copy") for i, k, s, h, c, p in LEAVES]


def arch():
    return [dict(copy_id=c, call_basis="b", call_state=s, arch_types=a, n_instances=n, seq_id="protein:" + c, reason=w, protein_len=ln)
            for c, s, a, n, w, ln in (("Gar:LOC1", "called", "RING > SPRY", "2", "", "100"), ("Mac:LOC1", "run_no_hit", "", "0", "nothing passed", "90"), ("Gar:LOC9", "not assessed", "", "", "no protein record", ""))]


INST = [dict(copy_id="Gar:LOC1", call_basis="b", call_state="called", acc=a, start0=s, end0=e) for a, s, e in (("RING", "5", "40"), ("SPRY", "50", "95"))]
SRC = dict(leaves="leaves.tsv", architecture="architecture.tsv")


def built(**kw):
    return TT.build(leaves(), nodes(), "T", arch(), INST, "b", ["Gar:LOC1", "Gar:LOC9"], **kw)


def check_states(rows):
    s = {(r["leaf_id"], r["character"].split(":")[0]): r["state"] for r in rows}
    assert s[("L3", "architecture")] == s[("L4", "architecture")] == "not assessed", "a species without a domain run"
    assert s[("L1", "architecture")] == "RING > SPRY" and s[("L2", "architecture")] == "run_no_hit"


class Planted(unittest.TestCase):
    def test_leaf_states(self):
        info = leaves()
        rows = TT.leaf_states("T", info, TT.architecture_index(arch(), "b"), "b", SRC)
        check_states(rows)
        self.assertEqual({r["kind"] for r in rows}, {"observed"})
        self.assertEqual(len(rows), 2 * len(info))
        self.assertEqual([r["reason"] for r in rows if r["leaf_id"] == "L3" and r["character"].startswith("arch")], ["no domain run for this species"])
        # Gar and Mac share LOC1 and stay two leaves with their own states; a Gar leaf without a copy id is not matched to anything
        self.assertEqual({r["copy_id"] for r in rows if r["copy_id"].endswith("LOC1")}, {"Gar:LOC1", "Mac:LOC1"})
        self.assertEqual([r["state"] for r in rows if r["leaf_id"] == "L5"], ["not assessed", "not assessed"])

    def test_must_fail_no_run_written_as_no_domain(self):
        rows = TT.leaf_states("T", leaves(), TT.architecture_index(arch(), "b"), "b", SRC)
        wrong = [dict(r, state="run_no_hit") if r["reason"].startswith("no domain run") else r for r in rows]
        with self.assertRaises(AssertionError):
            check_states(wrong)

    def test_clade_and_rows(self):
        r = built()
        self.assertEqual((r["n"]["leaves_shown"], r["n"]["leaves_tree"], r["n"]["declared_in_tree"], r["n"]["declared_in_clade"]), (1, 5, 1, 1))     # smallest clade = the leaf itself
        e = r["shown"][-1]
        self.assertEqual((e["copy_id"], e["call_state"], e["place"]), ("Gar:LOC9", "not assessed", "no leaf in any stored tree"))
        two = TT.build(leaves(), nodes(), "T", arch(), INST, "b", ["Gar:LOC1", "Mac:LOC1"])
        self.assertEqual([(x["label"], x["call_state"]) for x in two["shown"]], [("Gar LOC1 \u2021", "called"), ("Mac LOC1 \u2021", "run_no_hit")])
        self.assertEqual(two["support"], (90.0, 96.0))

    def test_collapsed_clade_keeps_its_leaves(self):
        order = TT.annotate(TT.Tree(nodes()).rooted())
        info = TT.check_leaves(TT.Tree(nodes()), leaves())
        rows = TT.layout(order[0], order, info)
        self.assertEqual(sorted((w["kind"], len(w["node"]["leaves"])) for w in rows), [("collapsed clade", 2), ("leaf", 1), ("leaf", 1), ("leaf", 1)])

    def test_display_root_changes_no_distance(self):
        def dist(root):
            order = TT.annotate(root)
            up = {}
            for x in order:
                for c in x["ch"]:
                    up[id(c)] = x
            tips = {x["leaf"]: x for x in order if "leaf" in x}

            def path(x):
                out = [x]
                while id(x) in up:
                    x = up[id(x)]
                    out.append(x)
                return out
            res = {}
            for a in tips:
                for b in tips:
                    if a < b:
                        pa, pb = path(tips[a]), {id(x) for x in path(tips[b])}
                        m = next(x for x in pa if id(x) in pb)
                        res[a, b] = round(tips[a]["depth"] + tips[b]["depth"] - 2 * m["depth"], 9)
            return res
        d = dist(TT.Tree(nodes()).rooted())
        self.assertEqual(d[2, 3], 2.0)
        self.assertEqual(d[2, 6], 5.0)
        for edge in ((0, 1), (4, 6), (0, 7)):
            self.assertEqual(dist(TT.Tree(nodes()).rooted(edge)), d)
        with self.assertRaises(TT.TipTrackError):
            TT.Tree(nodes()).rooted((1, 7))

    def refuse(self, text, fn):
        with self.assertRaisesRegex(TT.TipTrackError, text):
            fn()

    def test_refusals(self):
        L = leaves()
        L[1] = dict(L[1], copy_id="Gar:LOC1")
        self.refuse("do not agree", lambda: TT.check_leaves(TT.Tree(nodes()), L))
        self.refuse("leaves in the node table", lambda: TT.check_leaves(TT.Tree(nodes()), leaves()[:-1]))
        self.refuse("no row in the domain atlas", lambda: TT.build(leaves(), nodes(), "T", arch(), INST, "b", ["Gar:LOC77"]))
        self.refuse("no row of the call basis", lambda: TT.build(leaves(), nodes(), "T", arch(), INST, "other", ["Gar:LOC1"]))
        self.refuse("in the instance table", lambda: TT.build(leaves(), nodes(), "T", arch(), INST[:1], "b", ["Gar:LOC1"]))
        self.refuse("no leaf of this tree", lambda: TT.build(leaves(), nodes(), "T", arch(), INST, "b", ["Gar:LOC9"]))

    @unittest.skipUnless(HAS_MPL, "matplotlib missing")
    def test_render_keeps_the_word_provisional(self):
        with tempfile.TemporaryDirectory() as d:
            def put(name, rows, note=""):
                return LM.write_table(os.path.join(d, name), rows, list(rows[0]), [note] if note else [])
            p = [put("l.tsv", leaves(), "PROVISIONAL: planted. More text"), put("n.tsv", nodes()), put("a.tsv", arch()), put("i.tsv", INST)]
            r = TT.render(p[0], p[1], "T", p[2], p[3], "b", ["Gar:LOC1", "Mac:LOC1", "Gar:LOC9"], "planted copies", os.path.join(d, "fig"), dpi=80, guard="none")
            tables = [f for f in r["files"] if f.endswith(".tsv")]
            self.assertEqual(len(tables), 3)                # no GUARD_ table: the raw run writes a manifest only
            for f in tables:
                self.assertTrue(any("PROVISIONAL" in c for c in TT.comments(f)), f)
            fig, _m = TT.draw(r["res"], "planted copies", ["PROVISIONAL tree"])
            self.assertTrue(any("PROVISIONAL" in t.get_text() for t in fig.axes[0].texts))
            fig.axes[0].text(182.0, 5.0, "a text that runs over the edge")
            self.refuse("outside the page", lambda: TT.check_page(fig))


    def faa(self, d, name, **seqs):
        p = os.path.join(d, name)
        with open(p, "w", encoding="utf-8") as fh:
            fh.write("".join(">%s x\n%s\n" % (k, v) for k, v in seqs.items()))
        return p

    def test_protein_of_tree_and_search(self):
        """Q12: the sequences decide, not the ids; without sequences the answer is `not checked`"""
        A = TT.architecture_index([dict(r, seq_id="protein:%s:%s" % (r["copy_id"][:3], r["copy_id"][:3] + "_rec")) for r in arch()], "b")
        with tempfile.TemporaryDirectory() as d:
            T = dict(Gar=self.faa(d, "t1", g1p="MKTA*", g2p="MM"), Mac=self.faa(d, "t2", m1p="MKTAA"))
            Q = dict(Gar=self.faa(d, "q1", Gar_rec="mkta"), Mac=self.faa(d, "q2", Mac_rec="MKTAV"))
            c = TT.protein_check(leaves(), A, T, Q)
            self.assertEqual([c[k][0] for k in ("L1", "L2", "L3", "L5")], ["same", "different", "not checked", "not checked"])
            self.assertIn("tree m1p, 5 residues; domain search Mac_rec, 5 residues", c["L2"][1])
            self.assertEqual({w for w, _t in TT.protein_check(leaves(), A).values()}, {"not checked"})
            self.assertEqual(TT.protein_check(leaves(), A, T, dict(Gar=Q["Gar"]))["L2"], ("not checked", "not checked {sequence of Mac_rec not found}"))
            self.refuse("given together", lambda: TT.protein_check(leaves(), A, T))

    @unittest.skipUnless(HAS_MPL, "matplotlib missing")
    def test_page_prints_label_mark_and_different_protein(self):
        checks = {"L1": ("same", "same protein sequence"), "L2": ("different", "different protein: x")}
        res = TT.build(leaves(), nodes(), "T", arch(), INST, "b", ["Gar:LOC1", "Mac:LOC1"], checks=checks)

        class Bound(WG.Page):
            def ask(self, objects):
                self.banner, self.key = "", ["Labels: \u00b0 classification never assessed."]
                return [dict(dict.fromkeys(WG.IDENTITY_COLS, "x"), object_key=o["object_key"], figure_label=o["object_key"][:3] + " L6 (classification unresolved)") for o in objects]
        page = Bound(".", "none")
        TT.resolve_labels(res, page)
        fig, _m = TT.draw(res, "planted copies", [], key_lines=page.key)
        s = [t.get_text() for t in fig.axes[0].texts]
        self.assertEqual(s.count("different protein in the tree"), 0)
        self.assertEqual(s.count("searched, no domain found; different protein in the tree"), 1)
        self.assertTrue({"Gar L6 (classification unresolved)", "Mac L6 (classification unresolved)"} <= set(s))
        raw = WG.Page(".", "none")
        TT.resolve_labels(res, raw)
        fig, _m = TT.draw(res, "planted copies", [raw.banner], key_lines=raw.key)
        self.assertIn("RAW / UNBOUND: identity of 2 of 2 objects not resolved; not for publication", [t.get_text() for t in fig.axes[0].texts])

    def test_guard_bridge_is_the_copy_of_weavesuite(self):
        """hogweave_modules/weaveguard.py = weavesuite/bridge.py, byte by byte; compared with the origin where it is on this machine"""
        own = LM._md5(WG.__file__)
        self.assertEqual(own, BRIDGE_MD5)
        origin = os.environ.get("WEAVESUITE_ROOT", "")
        if origin:
            self.assertEqual(own, LM._md5(os.path.join(origin, "weavesuite", "bridge.py")))


class Stored(unittest.TestCase):
    """leaf counts of Fig. 8 a (stored figure ledger): 98 of 543 leaves, Gar 31, Mac 23, other 44, 29 of 34 records, groups 2 / 47 / 4"""

    def test_fig8_counts(self):
        p = [os.path.join(B4, "B4_figure_leaves_TRIM.tsv"), os.path.join(B4, "B4_figure_nodes_TRIM.tsv"), os.path.join(ATLAS, "domatlas_TRIM_all", "architecture.tsv"),
             os.path.join(ATLAS, "domatlas_TRIM_all", "domain_instance.tsv"), os.path.join(ATLAS, "domatlas_TRIM16like", "architecture.tsv")]
        if not all(os.path.exists(x) for x in p):
            self.skipTest("stored tables not on this machine {missing runtime dependency}")
        T = [LM.read_table(x) for x in p]
        r = TT.build(T[0], T[1], "TRIM_S01", T[2], T[3], WL52, [x["copy_id"] for x in T[4]])
        n = r["n"]
        self.assertEqual((n["leaves_shown"], n["leaves_tree"], n["gar"], n["mac"], n["other"]), (98, 543, 31, 23, 44))
        self.assertEqual((n["declared"], n["declared_in_tree"], n["declared_in_clade"], n["rows_outside"]), (44, 34, 29, 15))
        self.assertEqual(n["kinds"], {"hog": 2, "residual": 47, "singleton": 4})
        self.assertEqual(collections.Counter(e["call_state"] for e in r["shown"] if e["in_declared_set"] == "yes"), {"called": 36, "not assessed": 6, "run_no_hit": 2})
        s = [x for x in TT.leaf_states("TRIM_S01", r["leaves"], r["arch"], WL52, SRC) if x["character"].startswith("architecture")]
        self.assertEqual(len(s), 543)
        self.assertEqual({x["state"] for x in s if x["haplotype_or_species"] not in ("Gar", "Mac")}, {"not assessed"})
        self.assertTrue(TT.provisional(p[:2]))


if __name__ == "__main__":
    unittest.main()

"""Fixture tests of the group-provenance join (2026-12-01; synthetic, NOT validation on real data). Run from code\\:
   python -B -W error -m unittest tests.test_provenance -v
POS-: a toy B4 folder with B4_group_provenance_SYN.tsv -> group_root_node_id and node_cut_support filled from it.
NEG-: no provenance table -> every table identical byte for byte to the code before 2026-12-01 (tests\\ref\\data_before_2026-12-01.py),
      and the run log says the table is absent; a provenance row with an unknown group -> counted and named in the run log.
Finder: the newest non-test run that holds the provenance table is preferred; without any such run, the newest run (as before)."""
import os, sys, io, shutil, tempfile, unittest, time, importlib.util, contextlib
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE)); sys.path.insert(0, HERE)
import pandas as pd
from fc10 import config as C, data as D
import make_fixture as F

_spec = importlib.util.spec_from_file_location("fc10._data_before_ref", os.path.join(HERE, "ref", "data_before_2026-12-01.py"))
OLD = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(OLD)

PCOLS = ["subset_id", "tree_id", "scheme", "level", "level_is_primary", "group", "n_copies", "copies", "gene_tree_node_id", "SH_aLRT", "UFBoot", "meets_high_confidence"]
PROV = [  # planted: two primary groups, one group at N0 (column group_N0), one row whose group is unknown to B4_copies
    ["SYN_S01", "SYN_S01", F.SCHEME, "N12", "yes", "N12.gAAA", "5", "Gar:f1;Gar:f2;Gar:f3;Mac:f1;Mac:f2", "SYN_S01:aaaaaaaaaaaa", "97.5", "100.0", "yes"],
    ["SYN_S01", "SYN_S01", F.SCHEME, "N12", "yes", "N12.gDDD", "1", "Mac:f6", "SYN_S01:dddddddddddd", "", "", "not_applicable_terminal_branch"],
    ["SYN_S01", "SYN_S01", F.SCHEME, "N0", "no", "N0.gROOT", "16", "x", "SYN_S01:rrrrrrrrrrrr", "", "", "not_applicable_whole_tree"],
    ["SYN_S01", "SYN_S01", F.SCHEME, "N12", "yes", "N12.gUNKNOWN", "2", "Gar:zz1;Gar:zz2", "SYN_S01:uuuuuuuuuuuu", "40.0", "30.0", "no"],
]
OLD_GRN = "species-tree node N12; gene-tree node not written by the run (group defined over every root)"


def write_prov(folder, rows):
    with open(os.path.join(folder, "B4_group_provenance_SYN.tsv"), "w", encoding="utf-8", newline="") as f:
        f.write("# synthetic provenance fixture\n"); pd.DataFrame(rows, columns=PCOLS).to_csv(f, sep="\t", index=False)


def tables(mod, p):
    """every table the data layer gives for the first locus pair, as bytes (written by write_tables + the assignment table)"""
    p = dict(p); p.pop("_cache", None); p.pop("run_log", None)
    with contextlib.redirect_stdout(io.StringIO()):
        cat = mod.load_catalogue(p); asg = mod.load_assignments(p); ann = mod.annotate(cat, asg); oto = mod.load_oto(p)
        leg, _ = mod.group_legend(p, ann, write=False); pairs = mod.locus_pairs(p, ann, oto); tabs = mod.build_pair(p, ann, oto, pairs.iloc[0].to_dict(), leg)
    out = tempfile.mkdtemp(prefix="fc10_prov_tab_")
    try:
        paths = mod.write_tables(tabs, out, "T"); b = {}
        for k, v in paths.items():
            with open(v, "rb") as fh:
                b[k] = fh.read()
    finally:
        shutil.rmtree(out, ignore_errors=True)
    # 2026-12-01 (schema columns): the columns added on that day are taken out before the comparison; every earlier column must stay byte-identical
    new_cols = set(D.NEW_COLUMNS) | {"reason_code_run", "discovery_source_run", "fallbacks_run"}
    import pandas as _pd, io as _io
    cp = _pd.read_csv(_io.BytesIO(b["copies"]), sep="\t", comment=None, skiprows=2, dtype=str, keep_default_na=False)
    b["copies"] = b["copies"].split(b"\n", 2)[0] + b"\n" + b["copies"].split(b"\n", 2)[1] + b"\n" + cp[[c for c in cp.columns if c not in new_cols]].to_csv(sep="\t", index=False, lineterminator="\n").encode()
    b["copies"] = b["copies"].replace(b"\r\n", b"\n").replace(C.VERSION.encode(), b"VERSION")
    for k in list(b):
        b[k] = b[k].replace(b"\r\n", b"\n").replace(C.VERSION.encode(), b"VERSION").replace(b"fc10 0.1.0 (2026-11-30)", b"VERSION")
    asg = asg[[c for c in asg.columns if c not in new_cols]]; ann = ann[[c for c in ann.columns if c not in new_cols]]
    b["assignments"] = asg.to_csv(sep="\t", index=False).encode(); b["annotated"] = ann.to_csv(sep="\t", index=False).encode()
    b["runs"] = repr([(r[0], r[1]) for r in mod.assignment_runs(p)]).encode()
    return b, asg, p


class TestProvenance(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.t0 = time.time(); cls.root = tempfile.mkdtemp(prefix="fc10_prov_")
    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.root, ignore_errors=True); print(f"\n[test_provenance] {time.time() - cls.t0:.1f} s", file=sys.stderr)

    def fixture(self, name, prov=None):
        r = os.path.join(self.root, name); ov = F.make(r); p = C.paths("SYN", ov)
        if prov is not None:
            write_prov(os.path.join(ov["assignment_root"], "RUN_OF_RECORD_synthetic"), prov)
        return p

    def test_POS_fields_filled_from_provenance(self):
        p = self.fixture("pos", PROV[:3]); p["run_log"] = []
        with contextlib.redirect_stdout(io.StringIO()):
            a = D.load_assignments(p).set_index("copy_id")
        self.assertEqual(a.group_root_node_id["Gar:f1"], "SYN_S01:aaaaaaaaaaaa"); self.assertEqual(a.group_root_node_id["Mac:f2"], "SYN_S01:aaaaaaaaaaaa")
        self.assertTrue(a.node_cut_support["Gar:f1"].startswith("SH-aLRT 97.5 / UFBoot 100.0 (yes); member set stable: overall 1.0"))   # stability text kept after it
        self.assertEqual(a.node_cut_support["Mac:f6"], "SH-aLRT  / UFBoot  (not_applicable_terminal_branch)")
        self.assertEqual(a.group_root_node_id["Gar:f6"], OLD_GRN)                     # group without a provenance row keeps the earlier text
        self.assertEqual(a.group_root_node_id["Gar:f8"], ""); self.assertEqual(a.node_cut_support["Gar:f8"], "")   # no group, nothing filled
        log = [l for l in p["run_log"] if "RUN_OF_RECORD_synthetic" in l]
        self.assertEqual(len(log), 1); self.assertIn("3 rows read", log[0]); self.assertIn("3 joined", log[0]); self.assertIn("0 NOT joined", log[0])
        self.assertTrue(any("B4fix_SYN_S02" in l and "ABSENT" in l for l in p["run_log"]))         # the test run without the table says so

    def test_NEG_no_provenance_identical_to_code_before(self):
        p = self.fixture("neg_absent")
        new, asg, pn = tables(D, p); old, _, _ = tables(OLD, p)
        self.assertEqual(sorted(new), sorted(old))
        for k in old:
            self.assertEqual(new[k], old[k], f"table {k} differs from the code before 2026-12-01")
        p2 = dict(p); p2["run_log"] = []
        with contextlib.redirect_stdout(io.StringIO()):
            D.load_assignments(p2)
        self.assertEqual(len(p2["run_log"]), 2); self.assertTrue(all("ABSENT" in l for l in p2["run_log"]))

    def test_NEG_unknown_group_is_reported_not_used(self):
        p = self.fixture("neg_unknown", PROV); p["run_log"] = []
        with contextlib.redirect_stdout(io.StringIO()) as out:
            a = D.load_assignments(p)
        log = [l for l in p["run_log"] if "RUN_OF_RECORD_synthetic" in l][0]
        self.assertIn("4 rows read", log); self.assertIn("3 joined", log); self.assertIn("1 NOT joined", log); self.assertIn("SYN_S01|N12|N12.gUNKNOWN", log)
        self.assertIn("N12.gUNKNOWN", out.getvalue())                                    # printed too
        self.assertFalse(a.group_root_node_id.str.contains("uuuu").any()); self.assertFalse(a.node_cut_support.str.contains("40.0").any())

    def test_finder_prefers_newest_run_with_provenance(self):
        p = self.fixture("finder"); B = p["assignment_root"]; rec = os.path.join(B, "RUN_OF_RECORD_synthetic"); newer = os.path.join(B, "RUN_newer_without_provenance")
        shutil.copytree(rec, newer); t = time.time()
        os.utime(os.path.join(rec, "B4_copies_SYN.tsv"), (t - 3600, t - 3600)); os.utime(os.path.join(newer, "B4_copies_SYN.tsv"), (t, t))
        runs = lambda m: [r[0] for r in m.assignment_runs(p) if r[1] == "run of record"]
        self.assertEqual(runs(D), ["RUN_newer_without_provenance"]); self.assertEqual(runs(OLD), runs(D))          # no table anywhere: newest, as before
        write_prov(rec, PROV[:1])
        self.assertEqual(runs(D), ["RUN_OF_RECORD_synthetic"]); self.assertEqual(runs(OLD), ["RUN_newer_without_provenance"])
        write_prov(newer, PROV[:1])
        self.assertEqual(runs(D), ["RUN_newer_without_provenance"])                     # both hold it: newest
        p2 = dict(p); p2["assignment_run"] = "RUN_OF_RECORD_synthetic"; os.remove(os.path.join(rec, "B4_group_provenance_SYN.tsv"))
        self.assertEqual([r[0] for r in D.assignment_runs(p2) if r[1] == "run of record"], ["RUN_OF_RECORD_synthetic"])   # a named run is never overridden


if __name__ == "__main__":
    unittest.main(verbosity=2)

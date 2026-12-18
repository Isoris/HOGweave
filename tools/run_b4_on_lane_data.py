"""Run the B4 command of THIS repository (gfcgraph of the branch) on the data of the lane working copy, without editing that copy.

Why: the family cuts, subset tables and network tables of TRIM16-like and C-type lectin are in the lane folder
(F:\\data\\_WL_GFC_SD_closure_2026-11-29\\L08_copy_catalogue_hog_graph), which the repository does not hold (real-data
fixtures are left out by rule). The lane copy of gfcgraph is the code of 0.7.5; the repository holds 0.7.7 (root rule of 0.7.6; outgroup root as a sensitivity root since 0.7.7).

What it does
  1. compares the lane copy with the repository copy, file by file (line ends ignored): every gfcgraph module and the three
     validation scripts must be the same, except the files named in CHANGED. Any other difference stops the run.
  2. imports gfcgraph from the LANE folder (so every path of the package and of the scripts points at the lane data), with the
     CHANGED modules taken from the repository (an import finder for exactly those module names).
  3. executes validation/b4_rebuilt_trees.py of the REPOSITORY as __main__, with __file__ = the lane path of that script and
     the scratch folder replaced by --scratch. Arguments after `--` go to the B4 command unchanged.
Nothing is written into the lane folder when --out-root is given to the B4 command (required here).

    python -B -X utf8 tools/run_b4_on_lane_data.py --scratch E:/.../scratch -- --trees-dir <dir> --family TRIM --label <label> --out-root E:/.../B4 --root-rule author_2026-11-29
"""
import argparse
import hashlib
import importlib.abc
import importlib.util
import json
import os
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REPO_CODE = os.path.join(REPO, "lanes", "L08_copy_catalogue_hog_graph", "code")
LANE_CODE = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\code"
CHANGED = {"gfcgraph/b4.py", "gfcgraph/version.py", "validation/b4_rebuilt_trees.py"}          # the files of the 0.7.6 change
SAME = ["validation/b2_family_repertoire.py", "validation/b1_regression.py"]
SCR_LINE = 'SCR = r"D:\\_WL_GFC_SD_closure_2026-11-29_data\\L08_b4_scratch"'


def norm_md5(path):
    with open(path, "rb") as fh:
        return hashlib.md5(fh.read().replace(b"\r\n", b"\n")).hexdigest()


def compare(lane_code):
    """-> (rows, unexpected differences)"""
    rels = sorted("gfcgraph/" + f for f in os.listdir(os.path.join(REPO_CODE, "gfcgraph")) if f.endswith(".py")) + SAME + ["validation/b4_rebuilt_trees.py"]
    rows, bad = [], []
    for rel in rels:
        a, b = os.path.join(REPO_CODE, rel), os.path.join(lane_code, rel)
        ma, mb = norm_md5(a), norm_md5(b) if os.path.exists(b) else "not found"
        same = ma == mb
        rows.append(dict(file=rel, repository_md5=ma, lane_md5=mb, same=same, expected="differs (0.7.6 change)" if rel in CHANGED else "same"))
        if rel not in CHANGED and not same:
            bad.append(rel)
    return rows, bad


class RepoModules(importlib.abc.MetaPathFinder):
    """gfcgraph.<name> for the CHANGED modules comes from the repository; everything else from the lane folder"""
    def __init__(self):
        self.map = {"gfcgraph." + os.path.basename(r)[:-3]: os.path.join(REPO_CODE, r) for r in CHANGED if r.startswith("gfcgraph/")}

    def find_spec(self, fullname, path, target=None):
        if fullname in self.map:
            return importlib.util.spec_from_file_location(fullname, self.map[fullname])
        return None


def main():
    argv = sys.argv[1:]
    rest = argv[argv.index("--") + 1:] if "--" in argv else []
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--lane-code", default=LANE_CODE)
    ap.add_argument("--scratch", required=True)
    ap.add_argument("--min-free-mb", type=float, default=1200)
    a = ap.parse_args(argv[:argv.index("--")] if "--" in argv else argv)
    if "--out-root" not in rest:
        sys.exit("STOPPED: give --out-root to the B4 command (after --), so that nothing is written into the lane folder.")
    rows, bad = compare(a.lane_code)
    print(json.dumps(dict(files_compared=len(rows), same=sum(r["same"] for r in rows), differing=[r["file"] for r in rows if not r["same"]])), flush=True)
    if bad:
        sys.exit("STOPPED: the lane copy and the repository copy differ where they must be the same (or are the same where 0.7.6 changes them): %s" % bad)
    try:
        import psutil, time
        while psutil.virtual_memory().available / 2 ** 20 < a.min_free_mb:
            print("memory gate: waiting for %d MB" % a.min_free_mb, flush=True)
            time.sleep(20)
    except ImportError:
        pass
    sys.meta_path.insert(0, RepoModules())
    sys.path.insert(0, a.lane_code)
    import gfcgraph
    assert os.path.normcase(os.path.dirname(gfcgraph.__file__)) == os.path.normcase(os.path.join(a.lane_code, "gfcgraph")), gfcgraph.__file__
    assert os.path.normcase(gfcgraph.b4.__file__) == os.path.normcase(os.path.join(REPO_CODE, "gfcgraph", "b4.py")), gfcgraph.b4.__file__
    print("gfcgraph %s; package folder %s; b4 from %s; default root rule %s" % (gfcgraph.__version__, os.path.dirname(gfcgraph.__file__), gfcgraph.b4.__file__, gfcgraph.b4.ROOT_RULE_DEFAULT), flush=True)
    src_path = os.path.join(REPO_CODE, "validation", "b4_rebuilt_trees.py")
    with open(src_path, encoding="utf-8") as fh:
        src = fh.read()
    assert src.count(SCR_LINE) == 1, "scratch line not found once"
    src = src.replace(SCR_LINE, "SCR = %r" % a.scratch)
    lane_script = os.path.join(a.lane_code, "validation", "b4_rebuilt_trees.py")
    sys.argv = [lane_script] + rest
    exec(compile(src, lane_script, "exec"), {"__name__": "__main__", "__file__": lane_script})


if __name__ == "__main__":
    main()

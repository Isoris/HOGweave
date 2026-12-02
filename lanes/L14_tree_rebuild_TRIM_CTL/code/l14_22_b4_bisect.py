"""L14 diagnostic (2026-11-29): find which subset tree makes the L08 B4 command stop (execution only; the L08 code is not edited).
Runs `python -B validation\\b4_rebuilt_trees.py --trees-dir <one-subset dir> --family FAM --label L14_diag_<sid>` once per staged subset
(each in its own temporary folder on D:) and records exit code and the last error line.
Output: ../RESULTS/B4_per_subset_diagnostic_2026-11-29.tsv
usage: python l14_22_b4_bisect.py [B4_TREES_DIR]"""
import os, sys, glob, shutil, subprocess, time
SRC = sys.argv[1] if len(sys.argv) > 1 else r"D:\_WL_tree_rebuild_TRIM_CTL_2026-11-29\b4_trees"
L08 = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\code"
TMP = r"D:\_WL_tree_rebuild_TRIM_CTL_2026-11-29\b4_diag"
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "RESULTS", "B4_per_subset_diagnostic_2026-11-29.tsv")
sids = sorted({os.path.basename(f).split("_17taxa")[0] for f in glob.glob(os.path.join(SRC, "*.treefile"))})
rows = []
for sid in sids:
    d = os.path.join(TMP, sid); os.makedirs(d, exist_ok=True)
    for f in glob.glob(os.path.join(SRC, sid + "_*")):
        shutil.copyfile(f, os.path.join(d, os.path.basename(f)))
    t0 = time.time()
    r = subprocess.run([sys.executable, "-B", r"validation\b4_rebuilt_trees.py", "--trees-dir", d, "--family", sid.split("_")[0], "--label", "L14_diag_" + sid],
                       cwd=L08, capture_output=True, text=True)
    err = [l for l in (r.stderr or "").splitlines() if l.strip()]
    rows.append((sid, r.returncode, round(time.time() - t0), err[-1] if err else ""))
    print(sid, r.returncode, err[-1] if err else "", flush=True)
with open(OUT, "w", encoding="utf-8", newline="\n") as f:
    f.write("subset_id\tb4_exit_code\tseconds\tlast_error_line\n")
    for x in rows:
        f.write("\t".join(str(v) for v in x) + "\n")

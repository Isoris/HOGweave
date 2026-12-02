"""Lane L90, Part 2 (coordinator decision of 2 Dec, option A). Builds a LANE-LOCAL copy ('mirror') of the pipeline code in the state
gfcgraph 0.7.3 (first version with the family as a parameter; lane L58 measured its TRIM / CTL tables equal to the 0.7.1 record but for
the version token). Nothing in the lanes L08 / L13 / L14 / L22 / L35 / L58 / L64 is edited: files are READ there and written here.

Rule per file of L08 code and L14 code: content = '<file>_before_L64' when that backup exists (state before lane L64 = 0.7.3),
else '<file>_before_L64fix' when it exists (a file L64 touched only in its fix round), else the file as it is (not touched by L64).
Files created by L64 (no 0.7.3 state) are left out. In the copies, the absolute lane paths of L08 / L13 / L14 (code, RESULTS, scratch
on D:) are replaced by the mirror paths, so that no step of the copy can write into a lane of record; every replaced line is counted
in the manifest. Output: MIRROR on D: + RESULTS\\MANIFEST_mirror_gfc073_2026-12-02.tsv."""
import os, sys, shutil, hashlib, re, csv
WL = r"F:\data\_WL_GFC_SD_closure_2026-11-29"
M = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L90_2026-12-02\MIRROR_gfc073"
RES = os.path.join(WL, "L90_locus_maps_and_hogweave_more_families", "RESULTS")
LANES = {"L08": "L08_copy_catalogue_hog_graph", "L13": "L13_orthogroup_HOG_inputs_inventory", "L14": "L14_tree_rebuild_TRIM_CTL"}
NEW_IN_L64 = {r"gfcgraph\negpool.py", r"tests\test_l64_fixes.py", r"tests\test_l64_fixround.py"}
SKIP_DIRS = {"__pycache__", "family_nlr"}
SUBS = [(WL + "\\" + v, M + "\\" + v) for v in LANES.values()] + \
       [(r"D:\_WL_GFC_SD_closure_2026-11-29_data\L08_", M + r"\data\L08_"), (r"D:\_WL_tree_rebuild_", M + r"\data\_WL_tree_rebuild_")]
SUBS += [(a.replace("\\", "/"), b.replace("\\", "/")) for a, b in SUBS]
# the three inputs of record that the gate and the steps READ from RESULTS folders: copied into the mirror unchanged
KEEP_READ = [r"L14_tree_rebuild_TRIM_CTL\RESULTS\COST_MODEL_fit_2026-11-29.json"]


def md5(b):
    return hashlib.md5(b).hexdigest()


def main():
    rows = []
    for key in ("L08", "L14", "L13"):
        src = os.path.join(WL, LANES[key], "code"); dst = os.path.join(M, LANES[key], "code")
        for root, dirs, files in os.walk(src):
            dirs[:] = [d for d in dirs if d not in SKIP_DIRS]
            for f in files:
                if "_before_" in f or ".bak" in f or f.endswith(".pyc"):
                    continue
                rel = os.path.relpath(os.path.join(root, f), src)
                if key == "L08" and rel in NEW_IN_L64:
                    rows.append(dict(lane=key, file=rel, source="LEFT OUT: created by lane L64 (no 0.7.3 state)", md5_source="", md5_copy="", path_lines_replaced=0)); continue
                if key == "L08" and rel.startswith("families") and "NLR" in rel:
                    rows.append(dict(lane=key, file=rel, source="LEFT OUT: NLR definition (lane L88 handles NLR)", md5_source="", md5_copy="", path_lines_replaced=0)); continue
                p = os.path.join(root, f); use = p; what = "file as it is (not touched by lane L64)"
                if key in ("L08", "L14"):
                    if os.path.exists(p + "_before_L64"):
                        use = p + "_before_L64"; what = "backup _before_L64 (state before lane L64 = 0.7.3)"
                    elif os.path.exists(p + "_before_L64fix"):
                        use = p + "_before_L64fix"; what = "backup _before_L64fix (lane L64 touched it only in its fix round)"
                b = open(use, "rb").read(); out = b; n = 0
                if f.endswith((".py", ".json", ".ps1", ".md")):
                    try:
                        t = b.decode("utf-8"); t2 = t
                        for a_, b_ in SUBS:
                            n += sum(1 for l in t2.split("\n") if a_ in l); t2 = t2.replace(a_, b_)
                            # JSON files carry the same paths with doubled backslashes
                            a2, b2 = a_.replace("\\", "\\\\"), b_.replace("\\", "\\\\")
                            if a2 != a_:
                                n += sum(1 for l in t2.split("\n") if a2 in l); t2 = t2.replace(a2, b2)
                        out = t2.encode("utf-8")
                    except UnicodeDecodeError:
                        pass
                o = os.path.join(dst, rel); os.makedirs(os.path.dirname(o), exist_ok=True); open(o, "wb").write(out)
                rows.append(dict(lane=key, file=rel, source=what + ": " + os.path.basename(use), md5_source=md5(b), md5_copy=md5(out), path_lines_replaced=n))
    for rel in KEEP_READ:
        o = os.path.join(M, rel); os.makedirs(os.path.dirname(o), exist_ok=True); shutil.copy2(os.path.join(WL, rel), o)
        rows.append(dict(lane="input", file=rel, source="input of record copied unchanged (read by the copy)", md5_source=md5(open(o, "rb").read()), md5_copy=md5(open(o, "rb").read()), path_lines_replaced=0))
    for kind in ("tree_inputs_TRIM_CTL_2026-11-29", "og_network_TRIM_CTL_2026-11-29"):          # read by the gate (b4 on three TRIM trees)
        s = os.path.join(WL, LANES["L08"], "RESULTS", kind); o = os.path.join(M, LANES["L08"], "RESULTS", kind)
        if not os.path.exists(o):
            shutil.copytree(s, o)
        rows.append(dict(lane="input", file=os.path.join(LANES["L08"], "RESULTS", kind), source="folder of record copied unchanged (read by the gate)", md5_source="", md5_copy="", path_lines_replaced=0))
    for d in ("L13_orthogroup_HOG_inputs_inventory\\RESULTS", "L14_tree_rebuild_TRIM_CTL\\RESULTS", "data"):
        os.makedirs(os.path.join(M, d), exist_ok=True)
    os.makedirs(RES, exist_ok=True); f = os.path.join(RES, "MANIFEST_mirror_gfc073_2026-12-02.tsv")
    with open(f, "w", encoding="utf-8", newline="") as fh:
        fh.write(f"# Lane L90, 2 Dec 2026. Lane-local copy of the pipeline code restored to gfcgraph 0.7.3: {M}. One row per file: which file or backup the content came from, md5 of that source, md5 of the copy (differs only where absolute lane paths were replaced by mirror paths: column path_lines_replaced). No file outside the mirror and this lane was written.\n")
        w = csv.DictWriter(fh, fieldnames=["lane", "file", "source", "md5_source", "md5_copy", "path_lines_replaced"], delimiter="\t"); w.writeheader(); w.writerows(rows)
    print(len(rows), "rows ->", f)
    from collections import Counter
    print(Counter(r["source"].split(":")[0] for r in rows)); print("files with replaced path lines:", [(r["lane"], r["file"], r["path_lines_replaced"]) for r in rows if r["path_lines_replaced"]])


if __name__ == "__main__":
    main()

"""Lane L93: a lane-local PINNED copy of the pipeline code for the orchestrator (`python -m hogweave_export run`).

Source: lane L90's mirror (gfcgraph 0.7.3 + L13 + L14 + hogweave + fc10, family as a parameter; manifest of that mirror:
L90 RESULTS\\MANIFEST_mirror_gfc073_2026-12-02.tsv). The mirror is READ; this copy is written under the L93 data folder, and the
absolute mirror root inside the copied text files is replaced by the pin root, so that no step run from the pin writes into
another lane. Result folders of L90's own check families (MYG, CYS) are not copied: a flow run starts clean.
Why 0.7.3 and not 0.7.5: the 0.7.3 copy exists with a manifest and ran two families end to end today; a 0.7.5 pin needs a new
cut from the lanes L08 / L64 (not done in this round).

  python -B -X utf8 make_pin.py            writes the pin + RESULTS\\MANIFEST_pin_gfc073_L93_<date>.tsv"""
import os, sys, shutil, hashlib, csv, json, datetime
SRC = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L90_2026-12-02\MIRROR_gfc073"
DST = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L93_2026-12-02\PIN_gfc073"
RES = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "RESULTS")
SKIP_DIR = {"__pycache__"}
SKIP_PREFIX = ("rebuilt_trees_CYS", "rebuilt_trees_MYG", "tree_inputs_CYS", "tree_inputs_MYG", "og_network_CYS", "og_network_MYG", "_WL_tree_rebuild_CYS", "_WL_tree_rebuild_MYG", "L35_hogweave_out", "L08_b4_scratch", "gate", "family_cys", "family_myg")
TEXT = (".py", ".json", ".sh", ".ps1", ".md", ".txt")


def main():
    rows = []
    variants = [(SRC, DST), (SRC.replace("\\", "/"), DST.replace("\\", "/")), (SRC.replace("\\", "\\\\"), DST.replace("\\", "\\\\"))]
    for root, dirs, files in os.walk(SRC):
        dirs[:] = [d for d in dirs if d not in SKIP_DIR and not d.startswith(SKIP_PREFIX)]
        rel = os.path.relpath(root, SRC)
        for f in files:
            if f.endswith(".pyc") or (f.endswith(".tsv") and "_GROUPS_" in f and ("CYS" in f or "MYG" in f)) or (f.startswith("STAGE2_") and ("_CYS_" in f or "_MYG_" in f)):          # state of lane L90's own check runs: a flow run starts clean
                continue
            p = os.path.join(root, f); q = os.path.join(DST, rel, f); os.makedirs(os.path.dirname(q), exist_ok=True)
            b = open(p, "rb").read(); out = b; n = 0
            if f.endswith(TEXT):
                try:
                    t = b.decode("utf-8")
                    for a_, b_ in variants:
                        n += t.count(a_); t = t.replace(a_, b_)
                    out = t.encode("utf-8")
                except UnicodeDecodeError:
                    pass
            with open(q, "wb") as fh:
                fh.write(out)
            rows.append(dict(file=os.path.join(rel, f), md5_source=hashlib.md5(b).hexdigest(), md5_copy=hashlib.md5(out).hexdigest(), mirror_root_occurrences_replaced=n, bytes=len(out)))
    os.makedirs(RES, exist_ok=True)
    mf = os.path.join(RES, f"MANIFEST_pin_gfc073_L93_{datetime.date.today().isoformat()}.tsv")
    with open(mf, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(f"# lane L93 pin of the pipeline code: copy of {SRC} (lane L90 mirror, gfcgraph 0.7.3) into {DST}; the mirror root inside text files is replaced by the pin root; result folders of MYG / CYS not copied\n")
        w = csv.DictWriter(fh, list(rows[0].keys()), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
    print(len(rows), "files copied;", sum(r["mirror_root_occurrences_replaced"] for r in rows), "path occurrences replaced; manifest", mf)


if __name__ == "__main__":
    main()

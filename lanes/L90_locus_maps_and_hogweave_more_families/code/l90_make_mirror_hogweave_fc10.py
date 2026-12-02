"""Lane L90, Part 2. Lane-local copies of hogweave 0.1.1 (lane L35 code) and fc10 0.3.1 (lane L22 code) inside the mirror, so that a
family that is not TRIM / C-type lectin can be read from the mirror folders. The lanes L35 and L22 are READ, never written.
hogweave: the four places of L58's patch note (PATCH_NOTE_for_L35_hogweave_family_id_2026-12-01.md) + the paths that must point at
the mirror (gfcgraph 0.7.3 copy, fc10 copy, output root). fc10: only paths (lanes read by the copy keep their real location).
Every changed line is written as a diff: RESULTS\\DIFF_mirror_hogweave_fc10_2026-12-02.txt; manifest rows are appended to
RESULTS\\MANIFEST_mirror_hogweave_fc10_2026-12-02.tsv."""
import os, hashlib, difflib, csv
WL = r"F:\data\_WL_GFC_SD_closure_2026-11-29"
M = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L90_2026-12-02\MIRROR_gfc073"
RES = os.path.join(WL, "L90_locus_maps_and_hogweave_more_families", "RESULTS")
L35 = "L35_HOGweave_cluster_matrices_network"; L22 = "L22_FC10_microsynteny_hog_glyphs"
MJ = M.replace("\\", "/")
PATCH = {
    (L35, r"hogweave\graphlayer.py"): [
        ('L08_CODE = os.path.join(WL, "L08_copy_catalogue_hog_graph", "code")', f'L08_CODE = r"{M}\\L08_copy_catalogue_hog_graph\\code"          # L90 mirror: gfcgraph 0.7.3 lane copy', "path: gfcgraph copy"),
        ('L22_CODE = os.path.join(WL, "L22_FC10_microsynteny_hog_glyphs", "code")', f'L22_CODE = r"{M}\\L22_FC10_microsynteny_hog_glyphs\\code"          # L90 mirror: fc10 lane copy', "path: fc10 copy"),
        ('d.pins = {os.path.relpath(p, WL): md5(p, 12) for p in _PINNED if os.path.exists(p)}', 'd.pins = {(os.path.relpath(p, WL) if os.path.splitdrive(p)[0].lower() == os.path.splitdrive(WL)[0].lower() else p): md5(p, 12) for p in _PINNED if os.path.exists(p)}          # L90 mirror: the copies are on another drive', "path: pinned files of the copies are on D:"),
        (r'GENE_CACHE = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L35_2026-12-01\gene_cache"', f'GENE_CACHE = r"{M}\\data\\L35_gene_cache"          # L90 mirror', "path: cache of the copy"),
    ],
    (L35, r"hogweave\universe.py"): [
        ('ELIGIBILITY = os.path.join(WL, "L08_copy_catalogue_hog_graph", "RESULTS", "tree_inputs_TRIM_CTL_2026-11-29", "{fam}_eligibility.tsv")',
         f'ELIGIBILITY = r"{M}\\L08_copy_catalogue_hog_graph\\RESULTS\\tree_inputs_FAMILYTAG\\{{fam}}_eligibility.tsv"          # L90 mirror, patch note 1: FAMILYTAG is replaced per family in load (below)', "patch note 1"),
        ('    pe = eligibility or ELIGIBILITY.format(fam=fam)',
         '    from gfcgraph import families as _F          # L90 mirror, patch note 1: the folder of the family comes from its definition\n    pe = eligibility or os.path.join(_F.results_dir(fam, "tree_inputs"), f"{fam}_eligibility.tsv")', "patch note 1"),
        ('B4_ROOT = os.path.join(WL, "L08_copy_catalogue_hog_graph", "RESULTS", "rebuilt_trees_TRIM_CTL_2026-11-29")',
         f'B4_ROOT = r"{M}\\L08_copy_catalogue_hog_graph\\RESULTS\\rebuilt_trees_MYG_L90check_2026-12-02"          # L90 mirror, patch note 2: run folders of the check family', "patch note 2"),
    ],
    (L35, "run_hogweave.py"): [
        ('HIST_NAME = {"TRIM": "trim16-like", "CTL": "c-type lectin"}',
         'HIST_NAME = {"TRIM": "trim16-like", "CTL": "c-type lectin"}\ntry:          # L90 mirror, patch note 3: names of the other families from their definition files\n    from gfcgraph import families as _F\n    for _k, _v in _F.registry().items():\n        HIST_NAME.setdefault(_k, _v.label("hogweave_historical", _k))\nexcept Exception as _e:\n    print("NOTE: family registry not read for HIST_NAME:", _e)', "patch note 3"),
        ('BULK = "D:/_WL_GFC_SD_closure_2026-11-29_data/L35_2026-12-01"', f'BULK = "{MJ}/data/L35_hogweave_out"          # L90 mirror: outputs of the copy', "path: outputs of the copy"),
        ('family="pilot families only (TRIM + CTL)"', 'family="families of this call (check run of lane L90, not the families of record)"', "patch note 4 (wording)"),
    ],
    (L22, r"fc10\config.py"): [
        ('WL = os.path.dirname(LANE)', 'WL = os.path.dirname(LANE)\nREAL_WL = r"F:\\data\\_WL_GFC_SD_closure_2026-11-29"          # L90 mirror: lanes that the copy only READS keep their real place', "path"),
        ('residual_copies_fallback=os.path.join(WL, "L14_tree_rebuild_TRIM_CTL"', 'residual_copies_fallback=os.path.join(REAL_WL, "L14_tree_rebuild_TRIM_CTL"', "path"),
        ('oto_pairs=os.path.join(WL, "L07_multik_protein_matcher"', 'oto_pairs=os.path.join(REAL_WL, "L07_multik_protein_matcher"', "path"),
        ('oto_position=os.path.join(WL, "L07_multik_protein_matcher"', 'oto_position=os.path.join(REAL_WL, "L07_multik_protein_matcher"', "path"),
        ('sd_copies=os.path.join(WL, "L04_SD_pair_groups"', 'sd_copies=os.path.join(REAL_WL, "L04_SD_pair_groups"', "path"),
        ('trim16_facet_table=os.path.join(WL, "L21_FC09_cluster_architecture"', 'trim16_facet_table=os.path.join(REAL_WL, "L21_FC09_cluster_architecture"', "path"),
        ('trim16_record_table=os.path.join(WL, "L21_FC09_cluster_architecture"', 'trim16_record_table=os.path.join(REAL_WL, "L21_FC09_cluster_architecture"', "path"),
        ('bulk="D:/_WL_GFC_SD_closure_2026-11-29_data/L22_FC10_outputs_2026-11-30"', f'bulk="{MJ}/data/L22_FC10_outputs"', "path: outputs of the copy"),
        ('bulk_2026_12="D:/_WL_GFC_SD_closure_2026-11-29_data/L22_FC10_2026-12-01"', f'bulk_2026_12="{MJ}/data/L22_FC10_2026-12"', "path: outputs of the copy"),
    ],
}


def md5(b):
    return hashlib.md5(b).hexdigest()


def main():
    rows = []; diffs = []
    for lane in (L35, L22):
        src = os.path.join(WL, lane, "code"); dst = os.path.join(M, lane, "code")
        for root, dirs, files in os.walk(src):
            dirs[:] = [d for d in dirs if d not in ("__pycache__", "tests", "ref")]
            for f in files:
                if not f.endswith(".py"):
                    continue
                p = os.path.join(root, f); rel = os.path.relpath(p, src); b = open(p, "rb").read(); t = b.decode("utf-8"); t2 = t; notes = []
                for old, new, why in PATCH.get((lane, rel), []):
                    n = t2.count(old)
                    if n != 1:
                        raise SystemExit(f"{lane} {rel}: expected one occurrence of the line to patch, found {n}: {old[:90]}")
                    t2 = t2.replace(old, new); notes.append(why)
                o = os.path.join(dst, rel); os.makedirs(os.path.dirname(o), exist_ok=True); open(o, "wb").write(t2.encode("utf-8"))
                if t2 != t:
                    diffs += list(difflib.unified_diff(t.splitlines(), t2.splitlines(), fromfile=os.path.join(WL, lane, "code", rel), tofile=o, lineterm="", n=0))
                rows.append(dict(lane=lane[:3], file=rel, source="file as it is" + (" + patched lines: " + "; ".join(notes) if notes else ""), md5_source=md5(b), md5_copy=md5(t2.encode("utf-8")), lines_patched=len(notes)))
    os.makedirs(os.path.join(M, L35, "RESULTS"), exist_ok=True); os.makedirs(os.path.join(M, L22, "RESULTS"), exist_ok=True)
    with open(os.path.join(RES, "MANIFEST_mirror_hogweave_fc10_2026-12-02.tsv"), "w", encoding="utf-8", newline="") as fh:
        fh.write(f"# Lane L90, 2 Dec 2026. Lane-local copies of hogweave 0.1.1 (L35 code) and fc10 0.3.1 (L22 code) in {M}; tests folders not copied. Changed lines: DIFF_mirror_hogweave_fc10_2026-12-02.txt.\n")
        w = csv.DictWriter(fh, fieldnames=["lane", "file", "source", "md5_source", "md5_copy", "lines_patched"], delimiter="\t"); w.writeheader(); w.writerows(rows)
    open(os.path.join(RES, "DIFF_mirror_hogweave_fc10_2026-12-02.txt"), "w", encoding="utf-8").write("\n".join(diffs) + "\n")
    print(len(rows), "files;", sum(1 for r in rows if r["lines_patched"]), "patched;", len(diffs), "diff lines")


if __name__ == "__main__":
    main()

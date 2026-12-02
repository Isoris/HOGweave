"""Lane L90: log of fix round 2 (after VERIFIER2 of Part 2; coordinator message of 2 Dec, items 1-5) -> RESULTS\\FIX_ROUND_L90_part2_2026-12-02.tsv.
Read from the files as they are on disk; no pipeline step was rerun in this round."""
import os, json, glob, time
import pandas as pd
D = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L90_2026-12-02"; RES = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L90_locus_maps_and_hogweave_more_families\RESULTS"
rows = []


def add(item, what, file, changed, check):
    rows.append(dict(item=item, page_or_table=what, file=file, written=time.strftime("%H:%M", time.localtime(os.path.getmtime(file))) if os.path.exists(file) else "MISSING", what_changed=changed, audit_or_check=check))


for fam in ("MYG", "CYS"):
    f = os.path.join(RES, f"PART2_headline_{fam}_2026-12-02_b.tsv"); head = [l[2:].strip() for l in open(f, encoding="utf-8") if l.startswith("# HEADLINE")]
    d = pd.read_csv(f, sep="\t", comment="#", dtype=str)
    add(1, f"headline table {fam}", f, "two corrected headline sentences as comment lines; column universe_split on every row; " + str(int((~d.universe_split.str.startswith("WHOLE")).sum())) + " split rows added (label's own orthogroups / other members), counted from B4_end_to_end (17 and 13 taxa) and hogweave locus_membership; the first table is kept beside it",
        "numbers of the split equal VERIFIER2 claims C10-C19 (compared by eye, row by row for the headline sentences): " + " || ".join(head))
for fam, pid, lead in (("MYG", "MYG_P01", ""), ("CYS", "CYS_P02", ""), ("CYS", "CYS_P04", "")):
    f = glob.glob(os.path.join(D, "locus_maps_checkrun", fam, f"L90_locus_map_{pid}_*_b.done.json"))
    if f:
        r = json.load(open(f[0], encoding="utf-8"))
        add(2, f"check-run locus map {pid}", r["png"], "title names the cluster for what it is (not the labelled family) + a grey line 'No copy on this page carries the catalogue label ...'; stamp 'CHECK RUN, not of record' (footer keeps 'DRAFT, not placed'); the first page is kept beside it (same name without _b)",
            f"renderer audit FAIL {r['audit_fail']}; note: {r.get('audit_note', '') or 'none'}")
    else:
        add(2, f"check-run locus map {pid}", os.path.join(D, "locus_maps_checkrun", fam, pid + "_b"), "NOT RENDERED", "")
    for g in (os.path.join(D, "locus_maps_checkrun", f"L90_LOCUS_MAPS_{fam}_checkrun_2026-12-02_b.pdf"), os.path.join(RES, f"INDEX_locus_maps_{fam}_checkrun_2026-12-02_b.tsv")):
        if not any(x["file"] == g for x in rows):
            add(2, f"merge / index {fam}", g, "4 pages, the re-titled page(s) in place of the first", "")
for fam in ("MYG", "CYS"):
    f = os.path.join(RES, f"FAMILY_DEFINITION_PROPOSAL_{fam}_2026-12-02.md"); t = open(f, encoding="utf-8").read()
    add(3, f"definition proposal {fam}", f, "dated section appended at the end (text above it unchanged): what the Pfam-class route (and, for MYG, the GENESPACE-orthogroup route: 5 TRIM16-like copies, Mac:LOC128532950 counted in Mac M) brings into the candidate table; three options for the author", "section present: " + str("## Added 2 Dec 2026, after the independent verifier" in t))
c = glob.glob(os.path.join(D, "locus_maps_record", "FIG3C_layout_TRIM16_LG02_LG08", "*compact_panel_2026-12-02_b.done.json"))
if c:
    r = json.load(open(c[0], encoding="utf-8"))
    add(4, "compact TRIM16-like panel", r["png"], f"key entry for the second residual group (H5, 'also a residual group (1 copy)'; 'outlined (any colour)'); runs of marks written '3 x' BEFORE the mark, bold; key line reworded; {r['width_mm']} x {r['height_mm']} mm (the first compact page, 80.6 mm, is kept); looked at at print size",
        f"audit in report mode, FAIL rows {r['audit_fail']} (by design: copies sharing one label); smallest type {r['smallest_font_pt']} pt")
f = os.path.join(RES, "INDEX_locus_maps_orthogroup_layer_only_2026-12-02.tsv"); d = pd.read_csv(f, sep="\t", comment="#")
add(5, "INDEX of the orthogroup-layer pages", f, "column audit_fail replaced by audit_not_applicable + audit_fail_other_checks; one-line explanation in the header (table rewritten from the page records; no page rendered again)",
    f"columns: audit_fail present {('audit_fail' in d.columns)}; audit_not_applicable = 1 on {int(d.audit_not_applicable.sum())} of {len(d)} pages; audit_fail_other_checks > 0 on {int((d.audit_fail_other_checks > 0).sum())}")
f = os.path.join(RES, "MANIFEST_mirror_gfc073_2026-12-02.tsv"); n = sum(1 for l in open(f, encoding="utf-8") if "NEW in the mirror only" in l)
add(5, "manifest of the mirror", f, "64 fixture files of the two check families added (the 2 definition files were added before the first hand-back)", f"rows 'NEW in the mirror only': {n} (66 expected)")
out = os.path.join(RES, "FIX_ROUND_L90_part2_2026-12-02.tsv")
with open(out, "w", encoding="utf-8", newline="") as fh:
    fh.write("# Lane L90, 2 Dec 2026. Fix round 2, after VERIFIER2 (items 1-5 of the coordinator message). Renders and tables only; no pipeline step rerun. Code: l90_apply_fixround2_patch.py, l90_apply_fixround2_patch_b.py, l90_part2_headline_b.py, l90_fixround2_notes_manifest.py; scripts before the round: *_before_fixround2.\n")
    pd.DataFrame(rows).to_csv(fh, sep="\t", index=False)
print(out, len(rows)); print(pd.DataFrame(rows)[["item", "page_or_table", "written", "audit_or_check"]].to_string()[:3000])

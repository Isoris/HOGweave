"""Lane L90: log of the fix round after the verifier of Part 1 (coordinator message of 2 Dec): one row per page, read from the
.done.json of the pages as they are on disk now -> RESULTS\\FIX_ROUND_L90_part1_2026-12-02.tsv."""
import os, json, glob, time
import pandas as pd
OUT = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L90_2026-12-02\locus_maps_record"
RES = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L90_locus_maps_and_hogweave_more_families\RESULTS"
ALL = ("key line names the haplotypes 'of the F1 assembly'; _VALUES_SHOWN: tree_group_kind = group / residual / singleton (kind of the record) + column discovery_route; grey line explains title counts against cluster counts; "
       "line 'counterpart window of the record from N one-to-one pairs (k drawn as links on this page)' {k = supported one-to-one links of neighbouring genes drawn in the page windows, which are wider than the window of the record: k can exceed N}")
rows = []
for fam in ("CTL", "TRIM"):
    for f in sorted(glob.glob(os.path.join(OUT, fam, "*.done.json"))):
        r = json.load(open(f, encoding="utf-8")); fl = r.get("flags", ""); extra = []
        if "letters left off" in r.get("audit_note", ""):
            extra.append("item 1: letters of the discovery route left off this page (they overprinted); strict audit passes without them")
        for part in fl.split(" | "):
            if "beyond the counterpart window" in part:
                extra.append("item 2: " + part)
        if "none drawn" in fl or "(1 drawn" in fl:
            extra.append("item 2: pair count with the number drawn: " + [p for p in fl.split(" | ") if "drawn as links" in p][0])
        if "LG15" in fl:
            extra.append("item 3: the masked part of Cgar LG15 has its own glyph (hatched, dark red outline) and its own key entry 'interval masked in assembly v1.0.2'")
        new = "drawn as links" in fl or "not placed with support" in fl
        rows.append(dict(page=r["page_id"], file=r["png"], rendered_again=time.strftime("%H:%M", time.localtime(os.path.getmtime(f))) if new else "NOT rendered again (still the page of the first round)",
                         what_changed=(ALL + ("; " + "; ".join(extra) if extra else "")) if new else "", audit_fail=r.get("audit_fail", ""), audit_warn=r.get("audit_warn", ""), audit_note=r.get("audit_note", ""), flags=fl))
d3 = os.path.join(OUT, "FIG3C_layout_TRIM16_LG02_LG08")
idx = os.path.join(RES, "INDEX_fig3C_layout_TRIM16like_44_40_2026-12-02.tsv")
if os.path.exists(idx):
    x = pd.read_csv(idx, sep="\t", comment="#")
    for r in x.itertuples():
        main = "main version" in r.what
        rows.append(dict(page="Fig3C layout, " + ("main" if main else "supplementary"), file=r.png, rendered_again=time.strftime("%H:%M", time.localtime(os.path.getmtime(r.png))),
                         what_changed=("item 5: grey line under the title states that H1, the largest group, is a RESIDUAL group (count read from the table); key wording '(n of m copy boxes as drawn; a copy inside an inset is drawn twice ...)'; key line 'of the F1 assembly'"
                                       + ("; end coordinates written at the two ends of each track" if main else "; end coordinates NOT added on this version (the slot holds the discovery letters: the strict audit refused the overlap); they stay in the line 'Drawn, left to right'")
                                       + "; INDEX_fig3C holds both rows again"), audit_fail=r.audit_fail, audit_warn=r.audit_warn, audit_note="", flags=""))
c = glob.glob(os.path.join(d3, "*compact_panel*.done.json"))
if c:
    r = json.load(open(c[0], encoding="utf-8"))
    rows.append(dict(page="Fig3C layout, COMPACT panel (new, item 6)", file=r["png"], rendered_again=time.strftime("%H:%M", time.localtime(os.path.getmtime(c[0]))),
                     what_changed=f"new page: {r['width_mm']} x {r['height_mm']} mm, smallest type {r['smallest_font_pt']} pt at that size; one label per run of copies in a row with the same label (x n + bar; a run ends where another gene lies between two copies); no insets, no names on the links, "
                                  "labels in one row per track, short key inside, end coordinates on the tracks; looked at at print size (file ..._print_size_200dpi.png)",
                     audit_fail=r["audit_fail"], audit_warn="", audit_note="audit in report mode: the two FAIL rows are the checks 'glyph x glyph' and 'glyph x text' between copies that SHARE one label by design (" + r["audit_fail_rows"][:160] + " ...); all other checks pass", flags=""))
f = os.path.join(RES, "FIX_ROUND_L90_part1_2026-12-02.tsv")
with open(f, "w", encoding="utf-8", newline="") as fh:
    fh.write("# Lane L90, 2 Dec 2026. Fix round after the verifier of Part 1 (items 1-6 of the coordinator message). One row per page as it is on disk. Code: l90_apply_fixround_patch.py (the patch), l90_fig3c_compact_panel.py; the map script before the round: code\\l90_locus_maps_record.py_before_fixround.\n")
    pd.DataFrame(rows).to_csv(fh, sep="\t", index=False)
d = pd.DataFrame(rows); print(f, len(d), "| not rendered again:", int(d.rendered_again.str.startswith("NOT").sum()), "| audit FAIL pages:", list(d[d.audit_fail.astype(str).isin(["1", "2", "3"])].page))

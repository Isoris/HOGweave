"""Lane L90: one-time patch of l90_locus_maps_record.py for the fix round after the verifier of Part 1 (2 Dec 2026). Kept as the record of
what changed; the file before the patch is saved beside it as l90_locus_maps_record.py_before_fixround."""
import os, shutil
HERE = os.path.dirname(os.path.abspath(__file__)); p = os.path.join(HERE, "l90_locus_maps_record.py")
if not os.path.exists(p + "_before_fixround"):
    shutil.copy2(p, p + "_before_fixround")
t = open(p, encoding="utf-8").read()


def rep(a, b, n=1):
    global t
    assert t.count(a) == n, (t.count(a), a[:70]); t = t.replace(a, b)


# ---- A. words, regex, gap / mask glyph, letters switch, track-end coordinates
rep('''_t0 = R.Page.t
def _t(self, x, y, s, kind="text", **kw):
    if isinstance(s, str):
        for a, b in WORDS:
            s = s.replace(a, b)
    return _t0(self, x, y, s, kind=kind, **kw)
R.Page.t = _t
''', '''WORDS = WORDS + (("gariepinus}$ haplotype", "gariepinus}$ haplotype of the F1 assembly"), ("macrocephalus}$ haplotype", "macrocephalus}$ haplotype of the F1 assembly"))
import re as _re
_t0 = R.Page.t
def _t(self, x, y, s, kind="text", **kw):
    if isinstance(s, str):
        for a, b in WORDS:
            s = s.replace(a, b)
        if STATE["insets_note"]:
            s = _re.sub(r"\\((\\d+) of (\\d+) copy boxes\\)", r"(\\1 of \\2 copy boxes as drawn; a copy inside an inset is drawn twice, on the track and in the inset)", s)
    return _t0(self, x, y, s, kind=kind, **kw)
R.Page.t = _t

# fix round of 2 Dec (verifier of Part 1): switches read by the wrappers below; set per page by the caller
STATE = dict(insets_note=False, letters=True, end_coords=False, seg=None, mask_drawn=False)
MASKFC = "#f6dedb"; MASKEC = "#8B0000"
_rect0 = R.Page.rect
def _rect(self, x, y, w, h, **kw):
    s = STATE["seg"]
    if s is not None and kw.get("zorder") == 6.5 and abs(h - 2.0) < 1e-9:          # an assembly-gap box of draw_track: inside an interval masked in v1.0.2 it gets its own glyph
        f = (x + w / 2 - s["x0"]) / (s["x1"] - s["x0"]); f = 1 - f if s["rev"] else f; pos = s["lo"] + f * (s["hi"] - s["lo"])
        if any(hh == s["hap"] and ch == s["chrom"] and a - 1000 <= pos <= b + 1000 for hh, ch, a, b in C.MASKED):
            kw.update(fc=MASKFC, ec=MASKEC, hatch="xxxx"); STATE["mask_drawn"] = True
    return _rect0(self, x, y, w, h, **kw)
R.Page.rect = _rect
_track0 = M.draw_track
def _track(K, seg, yt, up, cp, show_disc=True):
    STATE["seg"] = seg
    try:
        _track0(K, seg, yt, up, cp, show_disc=show_disc and STATE["letters"])
    finally:
        STATE["seg"] = None
    if STATE["end_coords"] and "mag" not in seg:                                  # coordinates at the two ends of a main track (not of an inset)
        inner = 1 if up else -1; edge = yt + M.HTR if up else yt; a, b = (seg["hi"], seg["lo"]) if seg["rev"] else (seg["lo"], seg["hi"])
        for x_, v, ha in ((seg["x0"], a, "left"), (seg["x1"], b, "right")):
            tx = K.P.t(x_, edge + inner * 2.45, f"{v / 1e6:.2f} Mb", ha=ha, fontsize=M.SMALL, color=M.GREYT, kind="coord", zorder=6.6, bbox=dict(fc="white", ec="none", pad=0.15)); tx._fc10_boxed_ok = True
M.draw_track = _track
_legend0 = M.legend
def _legend(K, y, W, inw, meta, links_drawn, insets, bar_words, family_words="family gene"):
    F = _legend0(K, y, W, inw, meta, links_drawn, insets, bar_words, family_words)
    if STATE["mask_drawn"]:
        F.newline(force=True); F.entry(lambda x, y_: K.P.rect(x + 0.6, y_ - 1.0, 1.6, 2.0, fc=MASKFC, ec=MASKEC, hatch="xxxx", lw=0.5), 2.8, "interval masked in assembly v1.0.2 (run of N; its records are outside the run of record)", "gap")
    return F
M.legend = _legend
''')
# ---- B. values table: kind of the record
rep('tree_group_kind=r.group_kind,', 'tree_group_kind={"assigned": "group", "assigned_residual": "residual", "residual_singleton": "singleton"}.get(r.assignment_status, ""), discovery_route=getattr(r, "discovery_source", ""),')
# ---- C. pages: record window kept, distance of a cluster beyond it
rep('''                ws, we = int(x.window_start), int(x.window_end)
''', '''                ws, we = int(x.window_start), int(x.window_end); pg["rec_window"] = (str(x.window_chrom), ws, we)
''')
rep('''                on.append(dict(short=q.short, node=q.node, hap=h, chrom=q.chrom, start=int(q.start), end=int(q.end), n_copies=int(q.n_copies), state=q.r5_state, whole=bool(whole),''',
    '''                rw = pg.get("rec_window"); beyond = 0
                if rw and h != lead and q.chrom == rw[0]:
                    beyond = max(0, rw[1] - int(q.end), int(q.start) - rw[2])
                on.append(dict(short=q.short, node=q.node, hap=h, chrom=q.chrom, start=int(q.start), end=int(q.end), n_copies=int(q.n_copies), state=q.r5_state, whole=bool(whole), beyond_bp=int(beyond),''')
rep('''    if not placed:
        flags.append("counterpart not placed")
    elif "widened" in pg["window_state"]:
        pass
    elif not oth:
        flags.append(f"counterpart region placed from {pg['n_neighbour_pairs']} one-to-one pairs of neighbouring genes; no cluster of the family in it (not evidence of absence)")
''', '''    nsup = int(tabs["meta"].get("n_supported_neighbour_pairs", 0)); drawn_w = f"{nsup if nsup else 'none'} drawn as links on this page"
    if not placed:
        flags.append("counterpart not placed")
    elif "widened" in pg["window_state"]:
        pass
    elif not oth:
        flags.append(f"counterpart region placed from {pg['n_neighbour_pairs']} one-to-one pairs of neighbouring genes ({drawn_w}); no cluster of the family in it (not evidence of absence)")
    else:
        flags.append(f"counterpart window of the record from {pg['n_neighbour_pairs']} one-to-one pairs of neighbouring genes ({drawn_w})")
    for x in oth:
        if x.get("beyond_bp", 0) > 0:
            flags.append(f"{x['short']} lies {x['beyond_bp'] / 1e3:.0f} kb beyond the counterpart window of the record; drawn in the 200-kb widening")
''')
rep('''records without a tree group (grey marks): {cnt['copies_without_tree_group']} of {cnt['n_Gar'] + cnt['n_Mac']}"]''',
    '''records without a tree group (grey marks): {cnt['copies_without_tree_group']} of {cnt['n_Gar'] + cnt['n_Mac']}",
           "counts in the title = catalogue records drawn inside the window, second records overlapping a copy left out; counts beside a cluster id = copies of the cluster in the table of the run"]''')
rep('''    try:
        rows, info = call(True)
    except R.AuditError as e:
        audit_note = str(e)[:600]; rows, info = call(False)
    fig = info["fig"]; save_page(fig, base); plt.close(fig)''',
    '''    STATE.update(letters=True, mask_drawn=False, insets_note=False, end_coords=False)
    try:
        rows, info = call(True)
    except R.AuditError as e:
        first = str(e)[:300]
        try:                                          # second try, strict audit: the letters of the discovery route are left off (they overprint at this density)
            STATE.update(letters=False, mask_drawn=False)
            kw["subtitle"] = sub + ["letters of the discovery route of unannotated candidates are not drawn on this page (they overprint at this density): column discovery_route of the values table"]
            rows, info = call(True); audit_note = "strict audit passed with the discovery letters left off; with them: " + first
        except R.AuditError as e2:
            audit_note = str(e2)[:600]; rows, info = call(False)
    fig = info["fig"]; save_page(fig, base); plt.close(fig); STATE.update(letters=True)''')
# ---- D. Fig. 3C layout: H1 statement, inset wording, end coordinates
rep('''    for detail, name, dpi, tparts, letter in (("main", f"Fig3C_layout_TRIM16like_44_40_main_{DATE}", 1200, title, "C"),''',
    '''    nm = cp[inw & cp.in_named_universe.astype(bool) & cp.assignment_status.isin(C.GROUPED)]; big = nm.group_id.value_counts()
    gid0 = big.index[0]; n0 = int(big.iloc[0]); res0 = bool((nm[nm.group_id == gid0].group_residual == "yes").all()); ntot = after["Gar"] + after["Mac"]
    h1line = (f"The largest tree group ({n0} of the {ntot} copies; label H1) is a RESIDUAL group: the tree of record does not split these copies into separate ancestral genes" if res0
              else f"The largest tree group holds {n0} of the {ntot} copies")
    print("largest group", gid0, n0, "residual:", res0)
    for detail, name, dpi, tparts, letter in (("main", f"Fig3C_layout_TRIM16like_44_40_main_{DATE}", 1200, title, "C"),''')
rep('''        rows, info = M.render_pair(tabs, outbase=base, title_parts=tparts, stamp="DRAFT: not placed", letter=letter, dpi=dpi, strict=True, family_words=fw, audit_rows=ex, inset=True, run_words=rw, detail=detail, formats=(),
                                   subtitle=None if detail == "main" else ["supplementary version: every catalogue record, orthogroup strip, discovery letters, reason codes", RUNLINE])''',
    '''        STATE.update(letters=True, mask_drawn=False, insets_note=True, end_coords=True)
        rows, info = M.render_pair(tabs, outbase=base, title_parts=tparts, stamp="DRAFT: not placed", letter=letter, dpi=dpi, strict=True, family_words=fw, audit_rows=ex, inset=True, run_words=rw, detail=detail, formats=(),
                                   subtitle=[h1line] if detail == "main" else [h1line, "supplementary version: every catalogue record, orthogroup strip, discovery letters, reason codes", RUNLINE])
        STATE.update(insets_note=False, end_coords=False)''')
open(p, "w", encoding="utf-8").write(t)
print("patched", p)

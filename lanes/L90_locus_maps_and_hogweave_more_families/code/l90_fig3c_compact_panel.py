"""Lane L90, fix round of 2 Dec 2026, item 6: COMPACT panel-size version of the Fig. 3C-layout page of the TRIM16-like locus (44 / 40
copies, members of the cluster table of record). Width 183 mm, height about 70-80 mm, type not below 6.5 pt at that size.
Same data and same renderer page (fc10 ms.render_pair, imported), with three display changes made HERE by replacing functions at run
time (no fc10 file is edited): (1) one label per RUN of consecutive copies that carry the same label (tree group, or the same
state without a tree group) with the number of copies of the run (x n) and a bar over the run; (2) no insets, no names on the links;
(3) a short key. Because one label stands for several copies, the renderer's check 'one glyph per copy' cannot hold as written: the
page is exported with the audit in report mode and the per-copy list is in _VALUES_SHOWN (column label_on_page = label of its run).

  python -B -X utf8 l90_fig3c_compact_panel.py"""
import sys, os, json
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd
import l90_locus_maps_record as L
from l90_locus_maps_record import C, D, M, R, F3, E
from matplotlib.patches import Polygon

TIMES = "×"
NB = None          # neighbouring genes of the page: a run of copies ends where another gene lies between two copies


def plan_c(seg, cp, lab, xlo, xhi, tmax=3, codes_on=True):
    d = cp.sort_values("start"); runs = []
    for r in d.itertuples():
        k = r.group_id if r.assignment_status in C.GROUPED else "state:" + r.assignment_status
        between = NB[(NB.haplotype == seg["hap"]) & (NB.chromosome == seg["chrom"]) & (NB.start > runs[-1]["end"]) & (NB.end < r.start)] if (runs and NB is not None) else []
        if runs and runs[-1]["k"] == k and len(between) == 0:
            runs[-1]["idx"].append(r.Index); runs[-1]["end"] = max(runs[-1]["end"], int(r.end))
        else:
            runs.append(dict(k=k, idx=[r.Index], start=int(r.start), end=int(r.end), st=r.assignment_status, gid=r.group_id))
    xs = [M.X(seg, (u["start"] + u["end"]) / 2) for u in runs]
    def n_(u):
        return f"{TIMES}{len(u['idx'])}" if len(u["idx"]) > 1 else ""
    labs = [(lab[u["gid"]][0] + n_(u)) if u["st"] in C.GROUPED else "" for u in runs]
    codes = ["" if u["st"] in C.GROUPED else n_(u) for u in runs]
    ws = [M.gw(l) + (M.cw(c) + 1.0 if c else 0.0) for l, c in zip(labs, codes)]
    one = one_row(xs, ws, xlo + 0.5, xhi - 0.5)
    if one is not None:
        gx, tier, mode, nt = one, np.zeros(len(xs), int), "leaders", 1
    else:
        gx, tier, mode, nt = M.place_glyphs(xs, ws, xlo, xhi, tmax, gap=0.9)
    gx = np.array([min(max(g, w / 2 + 0.4), M.PAGE_W - w / 2 - 0.4) for g, w in zip(gx, ws)])
    return dict(idx=[u["idx"][0] for u in runs], xs=xs, gx=gx, tier=tier, mode=mode, nt=int(nt), labs=labs, codes=codes, ws=ws, runs=runs)


def one_row(xs, ws, lo, hi, gap=0.7):
    """all labels in ONE row, order kept, each as near to its run as the neighbours allow; None when they do not fit"""
    n = len(xs)
    if n == 0 or sum(ws) + gap * (n - 1) > hi - lo:
        return None
    order = list(np.argsort(xs, kind="stable")); g = np.array(xs, float); a = g.copy(); b = g.copy(); prev = None
    for i in order:
        m = lo + ws[i] / 2 if prev is None else a[prev] + ws[prev] / 2 + gap + ws[i] / 2
        a[i] = max(g[i], m); prev = i
    prev = None
    for i in order[::-1]:
        m = hi - ws[i] / 2 if prev is None else b[prev] - ws[prev] / 2 - gap - ws[i] / 2
        b[i] = min(g[i], m); prev = i
    x = (a + b) / 2; prev = None
    for i in order:
        m = lo + ws[i] / 2 if prev is None else x[prev] + ws[prev] / 2 + gap + ws[i] / 2
        x[i] = max(x[i], m); prev = i
    prev = None
    for i in order[::-1]:
        m = hi - ws[i] / 2 if prev is None else x[prev] - ws[prev] / 2 - gap - ws[i] / 2
        x[i] = min(x[i], m); prev = i
    return x


RUN_LABEL = {}          # copy_id -> label of its run (for the values table)


def draw_c(K, seg, yt, up, cp, plan):
    P = K.P; sgn = -1 if up else 1; edge = yt if up else yt + M.HTR; base = edge + sgn * (M.OGG + M.OGH + 0.3); off = M.STEMm if plan["mode"] == "stagger" else M.LEAD
    for j, u in enumerate(plan["runs"]):
        r = cp.loc[u["idx"][0]]; x0 = plan["xs"][j]; gx = plan["gx"][j]; yc = base + sgn * (off + M.TPm * (plan["tier"][j] + 0.5)); st = u["st"]
        lab0, col = K.lab.get(u["gid"], ("", "")) if st in C.GROUPED else ("", ""); ec = col or M.HOLLOW; lab = plan["labs"][j]
        if len(u["idx"]) > 1:                                   # bar over the copies of the run
            a, b = sorted((M.X(seg, u["start"]), M.X(seg, u["end"]))); yb = edge + sgn * 0.55
            P.line([a, b], [yb, yb], color=ec, lw=1.0, zorder=5.6); P.line([x0, x0], [yb, edge + sgn * 0.9], color=ec, lw=0.4, zorder=5.5)
        if plan["mode"] == "stagger":
            P.line([x0, x0], [edge + sgn * 0.55, yc], color=ec, lw=0.4, zorder=5.5)
        else:
            P.line([x0, x0, gx, gx], [edge + sgn * 0.55, base + sgn * 0.3, base + sgn * (off - 0.3), yc], color=ec, lw=0.35, zorder=5.5)
        if st in C.GROUPED:
            w = M.gw(lab); M.pill(P, gx, yc, w, col, lab, residual=(st == "assigned_residual"), h=M.PILL, fontsize=M.FS); bb = (gx - w / 2, yc - M.PILL / 2, gx + w / 2, yc + M.PILL / 2); K.used.add("glyph:" + st)
        else:
            code = plan["codes"][j]
            if code:
                wc = M.cw(code); n_txt = code[1:] + "\u2009" + TIMES
                tx = P.t(gx - (M.MARKm + wc) / 2, yc + 0.05, n_txt, fontsize=M.FS, color=M.INK, kind="code", zorder=7.3, fontweight="bold"); tx._fc10_owner = r.copy_id; tx._fc10_boxed_ok = True
                M.draw_mark(P, st, gx + wc / 2, yc, ""); bb = (gx - (M.MARKm + wc) / 2, yc - M.MARKm / 2, gx + (M.MARKm + wc) / 2, yc + M.MARKm / 2)
            else:
                bb = M.draw_mark(P, st, gx, yc, "", owner=r.copy_id)
            K.used.add("glyph:" + C.STATE_CLASS.get(st, st))
        for ix in u["idx"]:
            q = cp.loc[ix]; RUN_LABEL[q.copy_id] = lab if st in C.GROUPED else (C.STATE_CLASS.get(st, st) + (" " + plan["codes"][j] if plan["codes"][j] else ""))
            P.items.append(dict(kind="glyph", id=q.copy_id, hap=seg["hap"], status=st, group_id=q.group_id if st in C.GROUPED else "", colour=col, label=lab0, code="", x_gene=x0, x_glyph=gx, bbox=bb,
                                mode=plan["mode"], seg=seg["name"], nested=False))


def legend_c(K, y, W, inw, meta, links_drawn, insets, bar_words, family_words="family gene"):
    P = K.P; F = M.Flow(P, y - 4.0, W); u = K.used          # the line 'Drawn, left to right' is not written on the compact panel (ends are on the tracks): the key starts in its place
    def sw(fc, **kw):
        return lambda x, y_: P.rect(x, y_ - 0.95, 2.8, 1.9, fc=fc, **kw)
    F.entry(sw(M.TEAL), 2.8, family_words, "box:annotated")
    if "nb:anchor" in u:
        F.entry(sw(M.PURPLE), 2.8, "neighbouring gene with a supported one-to-one partner", "nb:anchor")
    if "nb:context" in u:
        F.entry(sw(M.CONTEXT), 2.8, "other gene", "nb:context")
    if "sd" in u:
        F.entry(lambda x, y_: P.rect(x, y_ - 0.25, 2.8, 0.5, fc=M.SDC), 2.8, "segmental duplication", "sd")
    if "run" in u:
        def ar(x, y_):
            P.line([x, x + 3.2], [y_, y_], color=M.RUNC, lw=0.5); P.ov.add_patch(Polygon([(x + 3.9, y_), (x + 2.8, y_ - 0.55), (x + 2.8, y_ + 0.55)], closed=True, fc=M.RUNC, ec="none", zorder=6))
        F.entry(ar, 3.9, "copies on one strand", "run")
    F.entry(None, 0, "boxes above the line, + strand; below, − strand", "strand")
    asg = inw[inw.assignment_status.isin(C.GROUPED)]
    if "glyph:assigned" in u:
        ex = asg[asg.assignment_status == "assigned"].iloc[0]; l_, c_ = K.lab[ex.group_id]
        F.entry(lambda x, y_: M.pill(P, x + M.gw(l_) / 2, y_, M.gw(l_), c_, l_, h=M.PILL, fontsize=M.FS), M.gw(l_), f"H, tree group at the ancestor of {M.CG} and {M.CM}", "glyph:assigned")
    if "glyph:assigned_residual" in u:
        big = asg[asg.assignment_status == "assigned_residual"].group_id.value_counts(); l2, c2 = K.lab[big.index[0]]
        F.entry(lambda x, y_: M.pill(P, x + M.gw(l2) / 2, y_, M.gw(l2), c2, l2, residual=True, h=M.PILL, fontsize=M.FS), M.gw(l2),
                f"outlined (any colour): residual group (may hold more than one ancestral gene); {l2} holds {int(big.iloc[0])} of the {len(inw)} copies", "glyph:assigned_residual")
        for g3 in big.index[1:]:          # every further residual group gets its own key entry (VERIFIER2 C21: H5 has an outline of another colour)
            l3, c3 = K.lab[g3]
            F.entry(lambda x, y_, l3=l3, c3=c3: M.pill(P, x + M.gw(l3) / 2, y_, M.gw(l3), c3, l3, residual=True, h=M.PILL, fontsize=M.FS), M.gw(l3), f"also a residual group ({int(big[g3])} cop{'y' if int(big[g3]) == 1 else 'ies'})", "glyph:assigned_residual")
    for cls, st, words in (("single copy at this level", "residual_singleton", "single copy at this level"), ("analysis not yet completed", "assignment_pending", "analysis not yet completed"),
                           ("not in a tree", "not_in_a_tree", "not in a tree"), ("not among the catalogue copies", "not_in_catalogue", "named copy without a catalogue row"), ("unresolved after analysis", "unresolved", "unresolved after analysis")):
        if "glyph:" + cls in u:
            F.entry(lambda x, y_, st=st: M.draw_mark(P, st, x + M.MARKm / 2, y_), M.MARKm, words, "glyph:" + cls)
    F.entry(None, 0, f"H1{TIMES}5 or 3\u2009{TIMES} before a mark, with a bar: that many copies in a row with this label or mark, no other gene between them", "runs")
    for lt in links_drawn:
        words, _, style = C.LINKS[lt]
        F.entry(lambda x, y_, st=style: P.line([x, x + 4.2], [y_, y_], **st), 4.2, C.LINKS_SHORT[lt], "link:" + lt)
    F.entry(None, 0, f"{M.CG}, $\\mathit{{C.\\ gariepinus}}$ haplotype; {M.CM}, $\\mathit{{C.\\ macrocephalus}}$ haplotype (track drawn right to left)", "hap")
    return F


def main():
    import matplotlib.pyplot as plt
    ctx = L.context("TRIM"); p = ctx["p"]; L.wait_memory()
    tabs, frags = F3.trim16_tabs(ctx); cp = tabs["copies"]; u = L.record_members(); inw = cp.role == "in the plotted neighbourhood"
    gid = cp.gene_id.astype(str).str.replace("gene-", "", regex=False)
    cp["in_named_universe"] = pd.Series([bool(n) and (g in u[h]) for n, g, h in zip(cp.in_named_universe, gid, cp.haplotype)], index=cp.index); tabs["copies"] = cp
    after = {h: int((inw & (cp.haplotype == h) & cp.in_named_universe).sum()) for h in ("Gar", "Mac")}
    if after != {"Gar": 44, "Mac": 40}:
        raise SystemExit(f"members of the cluster table of record give {after}, not 44 / 40")
    tabs["meta"]["named_universe"]["expected"] = after
    global NB; NB = tabs["neighbours"]
    d = os.path.join(L.OUT, "FIG3C_layout_TRIM16_LG02_LG08"); base = os.path.join(d, f"Fig3C_layout_TRIM16like_44_40_compact_panel_{L.DATE}_b")
    title = ["Internal organization of the TRIM16-like gene cluster:", f"{after['Gar']} and {after['Mac']} copies", f"on {M.CG} LG02 and {M.CM} LG08"]
    keep = (M.plan_glyphs, M.draw_glyphs, M.legend); t_keep = R.Page.t
    def t_compact(self, x, y, s, kind="text", **kw):
        return t_keep(self, x, y, "" if kind == "axis_note" else s, kind=kind, **kw)
    R.Page.t = t_compact
    M.plan_glyphs = plan_c; M.draw_glyphs = draw_c; M.legend = legend_c; L.STATE.update(letters=True, mask_drawn=False, insets_note=False, end_coords=True)
    try:
        rows, info = M.render_pair(tabs, outbase=base, title_parts=title, stamp="DRAFT: not placed", letter="C", dpi=1200, strict=False, family_words="TRIM16-like copy", inset=False,
                                   run_words="copies on one strand", detail="main", formats=(), max_names=0, tmax=1)
    finally:
        M.plan_glyphs, M.draw_glyphs, M.legend = keep; L.STATE.update(end_coords=False); R.Page.t = t_keep
    fig = info["fig"]; L.footer(fig); fig.savefig(base + ".png", dpi=1200); fig.savefig(base + ".pdf"); fig.savefig(base + "_print_size_200dpi.png", dpi=200); plt.close(fig)
    info["label_of_copy"] = dict(RUN_LABEL); pg = dict(locus_pair_id="TRIM16_LG02_LG08_compact", clusters=[])
    L.values_table(tabs, info, pg, pd.DataFrame(columns=["copy_id"]), base + "_VALUES_SHOWN.tsv", f"Lane L90, {L.DATE}. TRIM16-like locus, COMPACT panel (one label per run of consecutive copies; label_on_page = label of the run of the copy). 44 / 40 copies = members of the cluster table of record. DRAFT, not placed.")
    fails = rows[rows.status == "FAIL"]
    rec = dict(what="TRIM16-like locus, Fig. 3C layout, COMPACT panel version", png=base + ".png", pdf=base + ".pdf", print_size_png=base + "_print_size_200dpi.png", width_mm=round(info["width_mm"], 1), height_mm=round(info["height_mm"], 1),
               copies_counted=json.dumps(info.get("copies_counted", "")), labels_drawn=len([1 for k in RUN_LABEL]), audit_fail=len(fails), audit_fail_rows="; ".join(f"{r.check}: {str(r.detail)[:160]}" for r in fails.itertuples()),
               smallest_font_pt=str(rows.set_index("check")["value"].get("smallest_text_pt_at_printed_width", "")), audit_file=info.get("audit_file", ""), values_shown=base + "_VALUES_SHOWN.tsv")
    json.dump(rec, open(base + ".done.json", "w", encoding="utf-8"), indent=1); print(json.dumps(rec, indent=0)[:2500])


if __name__ == "__main__":
    main()

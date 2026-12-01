"""Order F-C10, renderer and built-in audit.

Physical map: ported from the script that drew the original extended-data microsynteny figure
(manuscript_ready/_figure_upgrades_2026-11-26/U2_gene_family_clusters/code/build_companion_figure.py + u2_common.py, read only):
page in mm, two chromosome tracks (Cgar blue, Cmac red), boxes above the line = + strand and below = - strand, family boxes
tall and teal, neighbour boxes low, black SD bars, cluster outline, label spreading by pooled adjacent violators.
New here: the glyph layer (one glyph per family copy, from the plot table only), the typed link layer, the audit.
One code path, two modes: 'main' (facet at publication size, 90 mm wide) and 'gallery' (full neighbourhood, 10 in wide)."""
import os, math
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.text as mtext
from matplotlib.patches import Rectangle, FancyBboxPatch
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
from . import config as C
from . import data as D

GAR, MAC, TEAL, AMBER, PURPLE, INK, GREYT, OTHERG = "#2f7fc1", "#d9482f", "#2a9d8f", "#e8a33a", "#8e6bbf", "#17252D", "#3D4650", "#b4bcc4"
TEAL_L, HOLLOW = "#bfe3dd", "#6b747c"
PHYSICAL = {TEAL, TEAL_L, AMBER, PURPLE, OTHERG, "#ffffff"}
CG, CM = r"$\mathit{Cgar}$", r"$\mathit{Cmac}$"
HAPTXT = {"Gar": CG, "Mac": CM}; HAPCOL = {"Gar": GAR, "Mac": MAC}
MMIN = 1 / 25.4
MODES = {"main": dict(W=90.0, scale=1.0, L0=8.6, gap=10.5, tmax=3, names=6, elsewhere=False, min_w=0.30),
         "gallery": dict(W=183.0, scale=254.0 / 183.0, L0=11.5, gap=15.0, tmax=5, names=60, elsewhere=True, min_w=0.30)}
FS = 7.0; TP = 3.4; PILL_H = 2.9; MARK = 2.3; HTR = 2.8; STEM = 1.0; SLANT = 2.6
NB_COL = {"supported one-to-one partner in the window": PURPLE, "one-to-one partner outside the window or not supported": AMBER, "other gene": OTHERG}


class AuditError(RuntimeError):
    pass


def _rc(s):
    plt.rcParams.update({"font.family": "Arial", "font.size": FS * s, "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
                         "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold",
                         "axes.linewidth": 0.5 * s, "xtick.major.width": 0.4 * s, "xtick.major.size": 1.4 * s, "xtick.major.pad": 0.8 * s, "xtick.labelsize": FS * s,
                         "axes.edgecolor": INK, "xtick.color": INK, "text.color": INK, "hatch.linewidth": 0.35 * s, "figure.dpi": 150})


class Page:
    """a page in design mm from the top-left corner; `scale` enlarges page, text and lines together"""
    def __init__(self, W, H, scale):
        self.W, self.H, self.s = W, H, scale; _rc(scale)
        self.fig = plt.figure(figsize=(W * scale * MMIN, H * scale * MMIN)); self.R = self.fig.canvas.get_renderer()
        self.ov = self.fig.add_axes([0, 0, 1, 1]); self.ov.set_xlim(0, W); self.ov.set_ylim(H, 0); self.ov.axis("off"); self.ov.patch.set_alpha(0); self.ov.set_zorder(5)
        self.items = []
    def ax(self, l, t, w, h):
        return self.fig.add_axes([l / self.W, 1 - (t + h) / self.H, w / self.W, h / self.H])
    def t(self, x, y, s, kind="text", **kw):
        kw.setdefault("fontsize", FS); kw["fontsize"] *= self.s; kw.setdefault("va", "center"); kw.setdefault("ha", "left"); kw.setdefault("color", INK); kw.setdefault("zorder", 8)
        tx = self.ov.text(x, y, s, **kw); tx._fc10_kind = kind; return tx
    def wmm(self, tx):
        return tx.get_window_extent(self.R).width / self.fig.dpi * 25.4 / self.s
    def bbox_mm(self, artist):
        b = artist.get_window_extent(self.R); k = 25.4 / self.fig.dpi / self.s; Hp = self.H
        return (b.x0 * k, Hp - b.y1 * k, b.x1 * k, Hp - b.y0 * k)
    def rect(self, x, y, w, h, **kw):
        kw.setdefault("lw", 0); kw["lw"] *= self.s; kw.setdefault("zorder", 6); p = Rectangle((x, y), w, h, **kw); self.ov.add_patch(p); return p
    def line(self, xs, ys, **kw):
        kw.setdefault("color", INK); kw.setdefault("lw", 0.5); kw["lw"] *= self.s; kw.setdefault("zorder", 4); kw.setdefault("solid_capstyle", "butt")
        if isinstance(kw.get("ls"), tuple):
            kw["ls"] = (kw["ls"][0], tuple(v * 1.0 for v in kw["ls"][1]))
        l, = self.ov.plot(xs, ys, **kw); return l
    def marker(self, x, y, m, size_mm, **kw):
        kw.setdefault("zorder", 7); l, = self.ov.plot([x], [y], marker=m, ms=size_mm * self.s / 25.4 * 72, ls="none", **kw); return l


def pill(P, x, yc, w, col, lab, residual=False, h=None, fontsize=None):
    """group glyph: a rounded box w x PILL_H (design mm) centred at (x, yc) with the short label inside.
    residual=True (2026-12-01): the group may contain more than one ancestral gene: white box with a thick outline in the group
    colour and a dark label, so that it cannot be read as a root-stable group."""
    r = (h or PILL_H) / 2; kw = dict(fontsize=fontsize) if fontsize else {}
    if residual:
        e = 0.28
        P.ov.add_patch(FancyBboxPatch((x - w / 2 + r, yc), w - 2 * r, 0.0, boxstyle=f"round,pad={r - e},rounding_size={r - e}", fc="white", ec=col, lw=1.15 * P.s, zorder=7, mutation_aspect=1))
        P.t(x, yc + 0.05, lab, ha="center", color=INK, kind="glyph_label", zorder=8, **kw)
    else:
        P.ov.add_patch(FancyBboxPatch((x - w / 2 + r, yc), w - 2 * r, 0.0, boxstyle=f"round,pad={r},rounding_size={r}", fc=col, ec="white", lw=0.35 * P.s, zorder=7, mutation_aspect=1))
        P.t(x, yc + 0.05, lab, ha="center", color="white" if _lum(col) < 0.6 else INK, kind="glyph_label", zorder=8, **kw)


def display_label(short_label, prefix):
    """label drawn = letter of the label source (C until the run of record, then H; decision 23) + the number of the lookup"""
    return (prefix + str(short_label)[1:]) if (prefix and short_label) else str(short_label)


def mark_code(row):
    """compact code drawn beside a mark: the recorded reason for a copy not in a tree, the recorded state for an unresolved copy"""
    st = row.assignment_status
    if st in ("not_tree_eligible", "not_in_a_tree", "excluded_from_assignment"):
        return str(getattr(row, "reason_code", "") or "")
    if st == "unresolved" and str(getattr(row, "assignment_note", "")).startswith("different groups in two subset trees"):
        return C.UNRESOLVED_CODES["two_subset_trees"][0]                    # V10
    return C.UNRESOLVED_CODES.get(st, ("", ""))[0] if st in C.UNRESOLVED_CODES else ""


CODE_FS = 6.5


def _code_w(code):
    return (0.35 + 1.22 * len(code)) if code else 0.0


def spread(xs, d, lo, hi):
    """positions at least d apart with least squared displacement, order kept (pool adjacent violators); ported"""
    n = len(xs)
    if n == 0:
        return np.array([])
    y = [x - d * i for i, x in enumerate(xs)]; blocks = []
    for v in y:
        blocks.append([v, 1])
        while len(blocks) > 1 and blocks[-2][0] > blocks[-1][0]:
            a_, b_ = blocks.pop(), blocks.pop(); blocks.append([(a_[0] * a_[1] + b_[0] * b_[1]) / (a_[1] + b_[1]), a_[1] + b_[1]])
    fit = np.concatenate([[m_] * n_ for m_, n_ in blocks]) + d * np.arange(n)
    fit = np.maximum(fit, lo + d * np.arange(n)); fit = np.minimum(fit, hi - d * np.arange(n)[::-1])
    return fit


def _lum(hexc):
    r, g, b = [int(hexc[i:i + 2], 16) / 255 for i in (1, 3, 5)]; return 0.299 * r + 0.587 * g + 0.114 * b


def _glyph_w(label):
    return (1.3 + 1.75 + 1.42 * (len(label) - 1)) if label else MARK


def place_glyphs(xs, ws, lo, hi, tmax, gap=0.35):
    """glyph centres for genes at xs (page mm, real coordinates). Returns (x, tier, mode, n_tiers). Mode 'stagger': the glyph
    stays at the x of its gene and moves up one tier when it would touch another; mode 'leaders' (only when more than tmax
    tiers would be needed): glyphs are spread in rows, order kept, and a leader joins each glyph to the real position."""
    n = len(xs); order = np.argsort(xs, kind="stable"); tier = np.zeros(n, int); free = []
    for i in order:
        l = xs[i] - ws[i] / 2
        for k in range(len(free) + 1):
            if k == len(free):
                free.append(-1e9)
            if l >= free[k] + gap:
                tier[i] = k; free[k] = xs[i] + ws[i] / 2; break
    if len(free) <= tmax or n == 0:
        return np.array(xs, float), tier, "stagger", (max(tier) + 1 if n else 0)
    d = max(ws) + gap; rows = max(1, math.ceil(n * d / (hi - lo))); gx = np.zeros(n)
    for r in range(rows):
        idx = [i for j, i in enumerate(order) if j % rows == r]
        gx[idx] = spread([xs[i] for i in idx], d, lo + d / 2, hi - d / 2); tier[idx] = r
    return gx, tier, "leaders", rows


def _wrap(P, parts, width, sep="  ·  ", fontsize=FS):
    """join text parts into lines no wider than width (design mm)"""
    lines = []; cur = ""
    for s in parts:
        cand = (cur + sep + s) if cur else s
        t = P.t(0, 0, cand, fontsize=fontsize); w = P.wmm(t); t.remove()
        if w <= width or not cur:
            cur = cand
        else:
            lines.append(cur); cur = s
    if cur:
        lines.append(cur)
    return lines


def integration_lines(tabs, mode):
    """the short grey line: what other analyses establish about this locus pair, in reader words, only what the panel is about"""
    m = tabs["meta"]; it = m.get("integration", {}); parts = []
    pa = sorted(it.get("panel_A", []), key=lambda r: -(r["Gar_copies"] + r["Mac_copies"]))
    if pa:
        parts.append(("panel A" if mode == "main" else "main-figure panel A") + f": {pa[0]['Gar_copies']} and {pa[0]['Mac_copies']} copies in the largest cluster")
    co = sorted(it.get("correspondence", []), key=lambda r: (-r["largest"], -(r["Gar_copies"] + r["Mac_copies"])))
    if co:
        parts.append(f"cluster pair between the haplotypes: {co[0]['pair_class']}")
    if m.get("n_gar_neighbours_with_partner", 0):
        k = m['n_supported_neighbour_pairs']; parts.append(f"{k} neighbouring one-to-one gene pair{'s' if k != 1 else ''} supported")
    return parts


def render(tabs, mode="gallery", outbase=None, letter=None, formats=("png", "pdf", "svg"), dpi=450, strict=True, audit_dir=None, date=C.DATE, names=None, layers=None, stamp=None, codes=True):
    """draw one locus pair from the plot tables, run the audit, export. Returns (audit rows DataFrame, info dict)."""
    M = dict(MODES[mode]); M["names"] = M["names"] if names is None else names; W = M["W"]; s = M["scale"]; L0 = M["L0"]; WD = W - L0 - 2.4; meta = tabs["meta"]; win = meta["windows"]; rev = {"Gar": False, "Mac": bool(meta["reversed"])}
    cp = tabs["copies"]; inw = cp[cp.role == "in the plotted neighbourhood"].reset_index(drop=True); nb = tabs["neighbours"]; links = tabs["links"]; leg = tabs["legend"].set_index("group_id")
    PRE = meta.get("label_prefix", "")                      # '' = labels of the lookup as they are (tables built before 2026-12-01)

    def X(h, pos):
        ch, lo, hi = win[h]; f = (pos - lo) / (hi - lo); return L0 + WD * ((1 - f) if rev[h] else f)

    # ---------- measure pass on a scratch page: label heights, tiers
    P = Page(W, 50, s)
    nG, nM = int((inw.haplotype == 'Gar').sum()), int((inw.haplotype == 'Mac').sum()); where = f"{CG} LG{win['Gar'][0][-2:]} and {CM} LG{win['Mac'][0][-2:]}"
    tparts = [f"{C.FAMILY_SHORT.get(meta['family'], meta['family_name'])}: {nG} and {nM} copies,", where] if mode == "main" else [f"{meta['family_name']}: {nG} and {nM} copies", f"around the clusters on {where}"]
    title = " ".join(tparts); tx0 = (4.6 if letter else 0.3)
    tlines = _wrap(P, tparts, W - tx0 - 0.5, sep=" ", fontsize=FS + 0.5)
    glines = _wrap(P, integration_lines(tabs, mode), W - tx0 - 0.5)
    if mode == "main":
        glines = glines[:1]                                  # one short grey line in the facet; the rest is in the caption and the source data
    gn = nb[(nb.haplotype == "Gar") & (nb.neighbour_class != "other gene")].copy()
    if len(gn):
        gn["x"] = [X("Gar", (a + b) / 2) for a, b in zip(gn.start, gn.end)]
        out = tabs["outline"]; og = out[out.haplotype == "Gar"]
        c0 = (og.start.min() + og.end.max()) / 2 if len(og) else (win["Gar"][1] + win["Gar"][2]) / 2
        gn["prio"] = (~gn.inside_cluster_outline).astype(int) * 1e12 + ((gn.start + gn.end) / 2 - c0).abs()
        if mode == "main":
            gn = gn[gn.label_is_symbol & (gn.neighbour_class == "supported one-to-one partner in the window")]
        cap = min(M["names"], int(WD // 2.75)); gn = gn.sort_values("prio").head(cap).sort_values("x")
    labh = 0.0
    for r in gn.itertuples():
        t_ = P.t(0, 0, r.label, fontstyle="italic" if r.label_is_symbol else "normal"); labh = max(labh, P.wmm(t_)); t_.remove()
    glyph = {}
    for h in ("Gar", "Mac"):
        d = inw[inw.haplotype == h]
        xs = [X(h, (a + b) / 2) for a, b in zip(d.start, d.end)]
        labs = [display_label(leg.short_label.get(g, ""), PRE) if st in C.GROUPED else "" for g, st in zip(d.group_id, d.assignment_status)]
        cds_ = [mark_code(r) if (codes and mode != "main") else "" for r in d.itertuples()]
        gx, tier, gm, nt = place_glyphs(xs, [_glyph_w(l) + _code_w(c) for l, c in zip(labs, cds_)], L0, L0 + WD, M["tmax"])
        glyph[h] = dict(idx=list(d.index), xs=xs, gx=gx, tier=tier, mode=gm, nt=nt, labs=labs, codes=cds_)
    plt.close(P.fig)
    zone = {h: (glyph[h]["nt"] * TP + (STEM if glyph[h]["mode"] == "stagger" else 2.4)) if glyph[h]["nt"] else 0.0 for h in glyph}
    y = 0.8; yt = y + 1.6; y += 3.6 * len(tlines) + 0.4; yg = y + 1.2; y += 3.0 * len(glines) + (0.8 if glines else 0)
    ynb = y + labh + (0.8 if labh else 0); t0 = ynb + (SLANT if labh else 0) + zone["Gar"] + 0.6; t1 = t0 + HTR + M["gap"]
    ynote = t1 + HTR + zone["Mac"] + 2.4; y = ynote + 2.2
    # elsewhere strip content
    shown = set(inw[inw.assignment_status.isin(C.GROUPED)].group_id); els = cp[cp.role != "in the plotted neighbourhood"]
    els_g = els[els.group_id.isin(shown) & els.assignment_status.isin(C.GROUPED)]
    estrip = M["elsewhere"] and len(shown) > 0
    y_els = y + 1.0
    if estrip:
        y += 3.4 + 2 * 6.4 + 0.6
    y_leg = y + 1.6
    # legend entries (built now, laid out after the page exists)
    st_present = [k for k in C.STATUS if (inw.assignment_status == k).any() and k not in C.GROUPED]
    H = y_leg + 30                                                     # provisional; trimmed after the legend is laid out
    P = Page(W, H, s); fig = P.fig
    # ---------- title, grey line
    if letter:
        P.t(0.0, yt, letter, fontsize=10.0, fontweight="bold", kind="letter")
    for i, l in enumerate(tlines):
        P.t(tx0, yt + 3.6 * i, l, fontsize=FS + 0.5, fontweight="bold", kind="title")
    for i, l in enumerate(glines):
        P.t(tx0, yg + 3.0 * i, l, color="#6f7880", kind="integration")
    if stamp:
        P.t(W - 0.4, yt, stamp, ha="right", color="#c0392b", fontweight="bold", kind="stamp")
    # ---------- tracks (ported)
    tracks = {}
    for h, top in (("Gar", t0), ("Mac", t1)):
        ch, lo, hi = win[h]; a = P.ax(L0, top, WD, HTR); a.set_xlim((hi / 1e6, lo / 1e6) if rev[h] else (lo / 1e6, hi / 1e6)); a.set_ylim(0, 1); a.set_yticks([]); a.patch.set_alpha(0); a.set_zorder(3)
        for sp in a.spines.values():
            sp.set_visible(False)
        a.plot([lo / 1e6, hi / 1e6], [0.5, 0.5], color=HAPCOL[h], lw=0.4 * s, zorder=1, solid_capstyle="butt")
        wmin = (hi - lo) / 1e6 / WD * M["min_w"] * 0.5
        def tier_(st, tall):
            if st == "+":
                return (0.54, 0.46 if tall else 0.30)
            if st == "-":
                return (0.0, 0.46) if tall else (0.16, 0.30)
            return (0.27, 0.46) if tall else (0.35, 0.30)
        for r in nb[nb.haplotype == h].itertuples():
            y0, ht = tier_(r.strand, False); w_ = max((r.end - r.start) / 1e6, wmin); col = NB_COL[r.neighbour_class]
            a.add_patch(Rectangle((r.start / 1e6, y0), w_, ht, fc=col, lw=0, zorder=3 if col != OTHERG else 2))
            P.items.append(dict(kind="box", sub="neighbour", id=r.gene_id, hap=h, strand=r.strand, y0=y0, w=w_, true_w=(r.end - r.start) / 1e6, wmin=wmin, colour=col))
        for r in inw[inw.haplotype == h].itertuples():
            y0, ht = tier_(r.strand, True); w_ = max((r.end - r.start) / 1e6, wmin * 2)
            kw = dict(fc=TEAL, lw=0) if r.copy_status == "annotated" else dict(fc=TEAL_L, ec=TEAL, lw=0.3 * s, hatch="//////") if r.copy_status == "disrupted" else dict(fc="#ffffff", ec=TEAL, lw=0.5 * s)
            a.add_patch(Rectangle((r.start / 1e6, y0), w_, ht, zorder=4, **kw))
            P.items.append(dict(kind="box", sub="family", id=r.copy_id, hap=h, strand=r.strand, y0=y0, w=w_, true_w=(r.end - r.start) / 1e6, wmin=wmin * 2, colour=kw["fc"]))
        a.set_xticks([])
        tv = MaxNLocator(nbins=6 if mode == "gallery" else 4, steps=[1, 2, 2.5, 5, 10]).tick_values(lo / 1e6, hi / 1e6)
        for t in [t for t in tv if lo / 1e6 - 1e-9 <= t <= hi / 1e6 + 1e-9]:
            xt = X(h, t * 1e6); ye = top + HTR if h == "Gar" else top; sg = 1 if h == "Gar" else -1
            P.line([xt, xt], [ye, ye + sg * 0.6], lw=0.4, zorder=6)
            tk_ = P.t(xt, ye + sg * 2.9, f"{t:g}", ha="center", kind="tick", zorder=9, bbox=dict(fc="white", ec="none", pad=0.25 * s))
        tracks[h] = a
        P.t(0.0, top + HTR / 2, f"{HAPTXT[h]}\nLG{ch[-2:]}", color=HAPCOL[h], linespacing=1.0, kind="track_label")
        for r in tabs["outline"][tabs["outline"].haplotype == h].itertuples():
            xa, xb = sorted((X(h, max(r.start, lo)), X(h, min(r.end, hi)))); P.rect(xa - 0.25, top - 0.35, xb - xa + 0.5, HTR + 0.7, fc="none", ec=HAPCOL[h], lw=0.6, zorder=6)
            P.items.append(dict(kind="outline", hap=h, id=f"{r.chromosome}:{r.start}-{r.end}"))
        ysd = top + HTR + 0.75 if h == "Gar" else top - 1.25
        for r in tabs["sd"][tabs["sd"].haplotype == h].itertuples():
            xa, xb = sorted((X(h, max(r.start, lo)), X(h, min(r.end, hi)))); P.rect(xa, ysd, max(xb - xa, 0.3), 0.5, fc="#111111", zorder=6)
            P.items.append(dict(kind="sd", hap=h, id=r.sd_copy_id))
    revs = [h for h in rev if rev[h]]
    note = "position (Mb); each track has its own scale" + ("".join(f"; {HAPTXT[h]} axis runs right to left (track reversed for collinearity; strands as annotated)" for h in revs) if mode == "gallery"
                               else "".join(f"; {HAPTXT[h]} axis runs right to left" for h in revs))
    P.t(L0 + WD, ynote, note, ha="right", color=GREYT, kind="axis_note")
    # ---------- links (separate correspondence layer; only from the link table)
    ya, yb = t0 + HTR, t1; drawn_types = []
    order = ["ambiguous_many", "one_to_one_not_supported", "one_to_one_supported", "gene_based_pair"]
    for lt in order:
        words, in_main, style = C.LINKS[lt]; d = links[(links.link_type == lt) & links.drawable] if len(links) else links
        if mode == "main" and not in_main:
            P.items += [dict(kind="link_omitted", id=r.link_id, link_type=lt) for r in d.itertuples()]; continue
        for r in d.itertuples():
            P.line([X("Gar", r.gar_mid), X("Mac", r.mac_mid)], [ya, yb], zorder=2 + order.index(lt) * 0.1, alpha=0.9, **style)
            P.items.append(dict(kind="link", id=r.link_id, link_type=lt))
        if len(d):
            drawn_types.append(lt)
    # ---------- neighbour names (Cgar side)
    if len(gn):
        xl = spread(list(gn.x), 2.75, L0 + 1.2, L0 + WD - 1.2)
        for r, xp in zip(gn.itertuples(), xl):
            col = NB_COL[r.neighbour_class]
            P.line([xp, xp, r.x, r.x], [ynb, ynb + 0.2, ynb + SLANT, t0], color=col, lw=0.35, zorder=1.5, alpha=0.85)
            P.t(xp, ynb - 0.3, r.label, rotation=90, ha="center", va="bottom", fontstyle="italic" if r.label_is_symbol else "normal", kind="gene_name")
    # ---------- glyph layer: one glyph per plotted family copy, read from the plot table only
    for h in ("Gar", "Mac"):
        g = glyph[h]; up = h == "Gar"; base = t0 if up else t1 + HTR; sgn = -1 if up else 1; off = STEM if g["mode"] == "stagger" else 2.4
        for j, ix in enumerate(g["idx"]):
            r = inw.loc[ix]; x0 = g["xs"][j]; gx = g["gx"][j]; yc = base + sgn * (off + TP * (g["tier"][j] + 0.5)); st = r.assignment_status
            col = leg.colour_hex.get(r.group_id, "") if st in C.GROUPED else ""
            ec = col if col else HOLLOW
            if g["mode"] == "stagger":
                P.line([x0, x0], [base, yc], color=ec, lw=0.4, zorder=5.5)
            else:
                P.line([x0, x0, gx, gx], [base, base + sgn * 0.6, base + sgn * (off - 0.3), yc], color=ec, lw=0.35, zorder=5.5)
            if st in C.GROUPED:
                lab = g["labs"][j]; w = _glyph_w(lab)
                pill(P, gx, yc, w, col, lab, residual=(st == "assigned_residual"))
                bb = (gx - w / 2, yc - PILL_H / 2, gx + w / 2, yc + PILL_H / 2)
            else:
                mk = C.STATUS[st][1]
                if mk == "dotted":
                    P.marker(gx, yc, "o", MARK, mfc="white", mec=HOLLOW, mew=0.5 * s); P.marker(gx, yc, "o", 0.55, mfc=HOLLOW, mec=HOLLOW, mew=0, zorder=7.5)
                else:
                    P.marker(gx, yc, mk, MARK, mfc="white", mec=HOLLOW, mew=0.55 * s)
                lab = ""; cd = g["codes"][j]; cw = _code_w(cd); bb = (gx - MARK / 2 - cw / 2, yc - MARK / 2, gx + MARK / 2 + cw / 2, yc + MARK / 2)
                if cd:                                         # the mark moves left by half the code width so that mark + code stay centred on the stem
                    for art in P.ov.lines[-(2 if mk == "dotted" else 1):]:
                        art.set_xdata([gx - cw / 2])
                    P.t(gx - cw / 2 + MARK / 2 + 0.25, yc + 0.05, cd, fontsize=CODE_FS, color=GREYT, kind="code")
            P.items.append(dict(kind="glyph", id=r.copy_id, hap=h, status=st, group_id=r.group_id if st in C.GROUPED else "", colour=col, label=lab, x_gene=x0, x_glyph=gx, bbox=bb, mode=g["mode"],
                                code=(g["codes"][j] if st not in C.GROUPED else "")))
    # ---------- copies of the groups shown here, elsewhere in the genome (gallery)
    if estrip:
        ne = {h: int((els.haplotype == h).sum()) for h in ("Gar", "Mac")}
        P.t(0.3, y_els + 1.4, f"Copies elsewhere in the genome: {ne['Gar']} {CG}, {ne['Mac']} {CM} (all in the source data). Those in a group shown above, same label and colour:", kind="elsewhere")
        for i, h in enumerate(("Gar", "Mac")):
            yy = y_els + 3.4 + 2.2 + i * 6.4; P.t(0.3, yy, HAPTXT[h], color=HAPCOL[h], kind="elsewhere"); x = L0; d = els_g[els_g.haplotype == h].sort_values(["chromosome", "start"]); k = 0
            for r in d.itertuples():
                lab = display_label(leg.short_label[r.group_id], PRE); col = leg.colour_hex[r.group_id]; w = _glyph_w(lab); txt = f"LG{r.chromosome[-2:]} {(r.start + r.end) / 2e6:.2f}"
                if x + w + 12.5 > W - 14:
                    P.t(x, yy, f"and {len(d) - k} more", color=GREYT, kind="elsewhere"); break
                pill(P, x + w / 2, yy, w, col, lab, residual=(r.assignment_status == "assigned_residual"))
                tt = P.t(x + w + 0.5, yy, txt, color=GREYT, kind="elsewhere"); P.items.append(dict(kind="glyph_elsewhere", id=r.copy_id, hap=h, group_id=r.group_id, colour=col, label=lab))
                x += w + 0.5 + P.wmm(tt) + 2.2; k += 1
            if len(d) == 0:
                P.t(x, yy, "none", color=GREYT, kind="elsewhere")
    # ---------- hook for optional layers (for example population copy prevalence, when validated): each callable draws with its
    # own symbols and its own legend words; nothing is drawn by default and group colours are never reused
    for fn in (layers or []):
        fn(P, dict(X=X, tracks_top={"Gar": t0, "Mac": t1}, track_height=HTR, tabs=tabs, mode=mode))
    # ---------- legend (compact; flows and wraps)
    lx = [0.3]; ly = [y_leg]; legend_kinds = set()
    def room(w):
        if lx[0] + w > W - 0.3 and lx[0] > 0.4:
            lx[0] = 0.3; ly[0] += 3.3
    def entry(draw, w_sw, label, key):
        t_ = P.t(0, 0, label, kind="legend"); wl = P.wmm(t_); room(w_sw + 0.8 + wl + 2.6)
        draw(lx[0], ly[0]); t_.set_position((lx[0] + w_sw + 0.8, ly[0])); lx[0] += w_sw + 0.8 + wl + 2.6; legend_kinds.add(key)
    def newline():
        if lx[0] > 0.4:
            lx[0] = 0.3; ly[0] += 3.3
    statuses = set(inw.copy_status); full = mode != "main"          # main facet: compact legend, the physical layer is explained in the caption
    if full:
        entry(lambda x, y_: P.rect(x, y_ - 0.9, 2.6, 1.8, fc=TEAL), 2.6, "family gene" + (", annotated" if len(statuses) > 1 else ""), "box:annotated")
    else:
        statuses = set()
    if "disrupted" in statuses:
        entry(lambda x, y_: P.rect(x, y_ - 0.9, 2.6, 1.8, fc=TEAL_L, ec=TEAL, lw=0.3, hatch="//////"), 2.6, "disrupted (pseudogene record)", "box:disrupted")
    if "unannotated" in statuses:
        entry(lambda x, y_: P.rect(x, y_ - 0.9, 2.6, 1.8, fc="white", ec=TEAL, lw=0.5), 2.6, "unannotated candidate", "box:unannotated")
    for k, lab in (("supported one-to-one partner in the window", "neighbour with a supported one-to-one partner"), ("one-to-one partner outside the window or not supported", "neighbour, partner elsewhere or not supported"), ("other gene", "other gene")):
        if full and (nb.neighbour_class == k).any():
            entry(lambda x, y_, c=NB_COL[k]: P.rect(x, y_ - 0.9, 2.6, 1.8, fc=c), 2.6, lab, "nb:" + k)
    if full and len(tabs["outline"]):
        entry(lambda x, y_: (P.rect(x, y_ - 0.9, 2.4, 1.8, fc="none", ec=GAR, lw=0.6), P.rect(x + 2.9, y_ - 0.9, 2.4, 1.8, fc="none", ec=MAC, lw=0.6)), 5.3, "cluster", "outline")
    if full and len(tabs["sd"]):
        entry(lambda x, y_: P.rect(x, y_ - 0.3, 2.6, 0.6, fc="#111111"), 2.6, "segmental duplication", "sd")
    if full:
        entry(lambda x, y_: None, -0.8, "boxes above the line, + strand; below, − strand", "strand")
    newline()
    asg = inw[inw.assignment_status.isin(C.GROUPED)]
    if len(asg):
        kinds = sorted(set(asg.group_kind)); ex = (asg[asg.assignment_status == "assigned"] if (asg.assignment_status == "assigned").any() else asg).iloc[0]
        lab = display_label(leg.short_label[ex.group_id], PRE); col = leg.colour_hex[ex.group_id]; w = _glyph_w(lab); exres = ex.assignment_status == "assigned_residual"
        if PRE == "C":
            kinds = ["cladeC"]
        elif PRE == "H":
            kinds = ["HOG"]
        what = " / ".join(({"HOG": "H, orthologous group", "clade": "C, clade", "cladeC": "C, clade of the gene tree"} if mode == "main" else {"HOG": "H, hierarchical orthologous group", "clade": "C, phylogenetic clade",
                           "cladeC": "C, clade of the gene tree"})[k] for k in kinds)
        def dr(x, y_):
            pill(P, x + w / 2, y_, w, col, lab, residual=exres)
        lev = meta['level_name'].replace('C. gariepinus', r'$\mathit{C.\ gariepinus}$').replace('C. macrocephalus', r'$\mathit{C.\ macrocephalus}$')
        if mode == "main":
            lev = lev.replace("last common ancestor of ", "ancestor of ").replace(r"$\mathit{C.\ gariepinus}$", CG).replace(r"$\mathit{C.\ macrocephalus}$", CM)
        entry(dr, w, f"{what} at the {lev}" + ("" if mode == "main" else "; same label and colour, same group"), "glyph:assigned")
        rs = asg[asg.assignment_status == "assigned_residual"]
        if len(rs):
            l2 = display_label(leg.short_label[rs.iloc[0].group_id], PRE); c2 = leg.colour_hex[rs.iloc[0].group_id]; w2 = _glyph_w(l2)
            entry(lambda x, y_: pill(P, x + w2 / 2, y_, w2, c2, l2, residual=True), w2, "outlined label: residual group, may contain more than one ancestral gene", "glyph:assigned_residual")
        nrec = int((asg.group_residual == "not_recorded").sum()) if "group_residual" in asg else 0
        if nrec:
            entry(lambda x, y_: None, -0.8, f"residual kind not recorded for {nrec} of the groups' copies (test runs)", "glyph:residual_not_recorded")
    for k in st_present:
        mk = C.STATUS[k][1]
        def dm(x, y_, mk=mk):
            if mk == "dotted":
                P.marker(x + MARK / 2, y_, "o", MARK, mfc="white", mec=HOLLOW, mew=0.5 * s); P.marker(x + MARK / 2, y_, "o", 0.55, mfc=HOLLOW, mec=HOLLOW, mew=0, zorder=7.5)
            else:
                P.marker(x + MARK / 2, y_, mk, MARK, mfc="white", mec=HOLLOW, mew=0.55 * s)
        entry(dm, MARK + 0.5, C.STATUS_SHORT[k] if mode == "main" else C.STATUS[k][0], "glyph:" + k)
    used_codes = sorted({c for h in glyph for c in glyph[h].get("codes", []) if c})
    if used_codes:
        newline(); words = dict(C.REASON_CODES); words.update({v[0]: v[1] for v in C.UNRESOLVED_CODES.values()})
        parts = sorted({x for c in used_codes for x in c.split("+")})
        for ln in _wrap(P, ["codes beside a mark (recorded by the pipeline)"] + [f"{c}, {words.get(c, 'code not in the vocabulary')}" for c in parts], W - 0.8, sep="; "):
            newline(); P.t(0.3, ly[0], ln, kind="legend"); lx[0] = W; legend_kinds.add("codes")
    newline()
    for lt in drawn_types:
        words, _, style = C.LINKS[lt]
        entry(lambda x, y_, st=style: P.line([x, x + 4.2], [y_, y_], **st), 4.2, C.LINKS_SHORT[lt] if mode == "main" else words, "link:" + lt)
    if PRE:                                                  # footer: label source and run label (2026-12-01)
        runs = "; ".join(meta.get("assignment_runs", [])[:3]) + (" ..." if len(meta.get("assignment_runs", [])) > 3 else "")
        newline(); foot = (f"Group labels: {'H = run of record' if meta.get('of_record') else 'C = check or test run, not the run of record'}; run {runs or 'none'}; catalogue {meta.get('catalogue_version', '')}; {C.VERSION}")
        for ln in _wrap(P, foot.split("; "), W - 0.8, sep="; "):
            newline(); P.t(0.3, ly[0], ln, color="#6f7880", fontsize=CODE_FS, kind="provenance"); lx[0] = W
    Hfin = ly[0] + (2.4 if lx[0] > 0.4 else -0.9)
    # trim the page to its content
    P.H = Hfin; fig.set_size_inches(W * s * MMIN, Hfin * s * MMIN); P.ov.set_ylim(Hfin, 0)
    for h, top in (("Gar", t0), ("Mac", t1)):
        tracks[h].set_position([L0 / W, 1 - (top + HTR) / Hfin, WD / W, HTR / Hfin])
    fig.canvas.draw(); P.R = fig.canvas.get_renderer()
    info = dict(mode=mode, width_mm=W * s, height_mm=Hfin * s, design_width_mm=W, design_height_mm=Hfin, scale=s, reversed=revs, glyph_mode={h: glyph[h]["mode"] for h in glyph},
                glyph_tiers={h: int(glyph[h]["nt"]) for h in glyph}, legend_kinds=sorted(legend_kinds), names_drawn=len(gn), title=title, integration=glines, note=note)
    rows = audit(P, tabs, info)
    if outbase:
        os.makedirs(os.path.dirname(outbase), exist_ok=True)
        ad = audit_dir or os.path.dirname(outbase); os.makedirs(ad, exist_ok=True)
        fa = os.path.join(ad, f"FIGURE_AUDIT_{meta['family']}_{meta['locus_pair_id']}_{mode}_{date}.tsv")
        with open(fa, "w", encoding="utf-8", newline="") as fh:
            fh.write(f"# Audit written by the renderer ({C.VERSION}) for {os.path.basename(outbase)}; FAIL in a counting or tracing check stops the export.\n"); rows.to_csv(fh, sep="\t", index=False)
        info["audit_file"] = fa
    fails = rows[rows.status == "FAIL"]
    if len(fails) and strict:
        plt.close(fig); raise AuditError("figure audit failed: " + " | ".join(f"{r.check}: {r.detail}" for r in fails.itertuples()))
    if outbase:
        for f in formats:
            fig.savefig(f"{outbase}.{f}", **({"dpi": dpi} if f == "png" else {}))
        info["files"] = [f"{outbase}.{f}" for f in formats]
    info["fig"] = fig
    return rows, info


# ------------------------------------------------------------------ audit
def _ov(a, b, tol=0.05):
    return min(a[2], b[2]) - max(a[0], b[0]) > tol and min(a[3], b[3]) - max(a[1], b[1]) > tol


def audit(P, tabs, info):
    """acceptance gates 2-5 on what was DRAWN (P.items and the text artists) against the tables and a fresh read of the files"""
    meta = tabs["meta"]; cp = tabs["copies"]; inw = cp[cp.role == "in the plotted neighbourhood"]; leg = tabs["legend"]; links = tabs["links"]; rows = []
    def add(check, gate, ok, value, expected, detail="", warn=False):
        rows.append(dict(check=check, gate=gate, status="PASS" if ok else ("WARN" if warn else "FAIL"), value=value, expected=expected, detail=detail))
    G = [i for i in P.items if i["kind"] == "glyph"]; ids = [g["id"] for g in G]
    # gate 2: every glyph traces to one gene and one versioned assignment
    add("glyph_traces_to_one_copy", 2, sorted(ids) == sorted(inw.copy_id) and len(set(ids)) == len(ids), len(ids), len(inw), "each glyph id is one row of the plot table in the plotted neighbourhood")
    bad = []
    cix = inw.set_index("copy_id")
    for g in G:
        if g["id"] not in cix.index:
            bad.append(g["id"] + ": not in the plot table"); continue
        r = cix.loc[g["id"]]
        if g["status"] not in C.STATUS:
            bad.append(f"{g['id']}: unknown status {g['status']}")
        elif g["status"] in C.GROUPED:
            f = str(r.assignment_file)
            if not r.group_id or not f or not os.path.exists(f):
                bad.append(f"{g['id']}: group glyph without a group id or an assignment file on disk")
            elif C.version_of(f) not in str(r.source_version):
                bad.append(f"{g['id']}: assignment file changed since the table was built")
        elif g["group_id"] or g["colour"]:
            bad.append(f"{g['id']}: status {g['status']} drawn with a group")
    add("glyph_has_versioned_assignment_or_explicit_status", 2, not bad, len(bad), 0, "; ".join(bad[:6]))
    # gate 5: counts against the catalogue (fresh read of the file)
    exp = {}
    try:
        cat = D.read_tsv(meta["catalogue"]); cat = cat[cat.membership_state.isin(["supported", "candidate"])]
        for h in ("Gar", "Mac"):
            ch, lo, hi = meta["windows"][h]; exp[h] = int(((cat.hap == h) & (cat.chrom == ch) & (cat.end > lo) & (cat.start < hi)).sum())
    except Exception as e:
        exp = {"error": str(e)}
    got = {h: sum(1 for g in G if g["hap"] == h) for h in ("Gar", "Mac")}
    add("copies_per_haplotype_equal_catalogue", 5, got == exp, str(got), str(exp), "glyphs drawn per haplotype against supported + candidate catalogue copies in the two windows (file read again)")
    gg = {}
    for g in G:
        if g["status"] in C.GROUPED:
            gg[(g["group_id"], g["hap"])] = gg.get((g["group_id"], g["hap"]), 0) + 1
    eg = {}; a_err = ""; hap = cix.haplotype; skip = set(inw[inw.assignment_status.isin(["level_not_assessable", "excluded_interval", "unresolved"])].copy_id)
    try:
        for f in sorted(set(inw.assignment_file) - {""}):
            a = D.read_tsv(f).drop_duplicates(["subset_id", "copy_id"]); a = a[(a.state == "assigned") & a.group.notna() & (a.group != "")]
            a = a[a.groupby(["subset_id", "group"]).copy_id.transform("nunique") > 1]
            a = a[a.copy_id.isin(set(inw[inw.assignment_file == f].copy_id) - skip)]
            for r in a.itertuples():
                eg[(r.group, hap[r.copy_id])] = eg.get((r.group, hap[r.copy_id]), 0) + 1
    except Exception as e:
        a_err = str(e)
    add("copies_per_group_equal_assignment_files", 5, gg == eg and not a_err, len(gg), len(eg), a_err or "; ".join(f"{k}: drawn {gg.get(k, 0)}, file {eg.get(k, 0)}" for k in sorted(set(gg) | set(eg)) if gg.get(k, 0) != eg.get(k, 0))[:400])
    # gate 4: ids / hues identical
    dupc = leg[leg.duplicated("colour_hex", keep=False)]; dupl = leg[leg.duplicated("short_label", keep=False)]; dupg = leg[leg.duplicated("group_id", keep=False)]
    add("legend_one_colour_one_label_per_group", 4, dupc.empty and dupl.empty and dupg.empty, len(dupc) + len(dupl) + len(dupg), 0,
        ("duplicate colour: " + ", ".join(dupc.group_id) + " " if len(dupc) else "") + ("duplicate label: " + ", ".join(dupl.group_id) if len(dupl) else ""))
    L = leg.set_index("group_id"); mm = [g["id"] for g in G + [i for i in P.items if i["kind"] == "glyph_elsewhere"] if g.get("group_id") and (g["group_id"] not in L.index or g["colour"] != L.colour_hex[g["group_id"]] or g["label"][1:] != L.short_label[g["group_id"]][1:])]
    add("glyph_colour_and_label_from_lookup", 4, not mm, len(mm), 0, "; ".join(mm[:6]))
    cols = sorted({(g["group_id"], g["colour"]) for g in G if g["colour"]}); near = []
    for i in range(len(cols)):
        for j in range(i + 1, len(cols)):
            a, b = cols[i][1], cols[j][1]; dist = math.sqrt(sum((int(a[k:k + 2], 16) - int(b[k:k + 2], 16)) ** 2 for k in (1, 3, 5)))
            if dist < 45:
                near.append(f"{L.short_label[cols[i][0]]}/{L.short_label[cols[j][0]]}")
    add("group_colours_on_page_distinguishable", 4, not near, len(near), 0, "close colours (labels still differ): " + ", ".join(near[:8]) if near else "", warn=True)
    add("gene_boxes_keep_physical_colours", 4, all(i["colour"] in PHYSICAL for i in P.items if i["kind"] == "box") and not ({i["colour"] for i in P.items if i["kind"] == "box"} & set(leg.colour_hex)),
        len({i["colour"] for i in P.items if i["kind"] == "box"}), "physical palette only", "no gene box takes a group colour")
    # gate 3: coordinates, strand, reversal
    B = [i for i in P.items if i["kind"] == "box"]
    bs = [b["id"] for b in B if (b["strand"] == "+" and b["y0"] < 0.5) or (b["strand"] == "-" and b["y0"] + 0.1 > 0.5 and b["y0"] > 0.2)]
    add("strand_above_below_as_annotated", 3, not bs, len(bs), 0, "; ".join(map(str, bs[:5])))
    bw = [b["id"] for b in B if abs(b["w"] - max(b["true_w"], b["wmin"])) > 1e-12]
    add("box_width_from_coordinates_only", 3, not bw, len(bw), 0, "width = gene length (a drawing minimum for very short genes); never copy number or dosage")
    texts = [t for t in P.fig.findobj(mtext.Text) if t.get_visible() and t.get_text().strip()]
    notes = " ".join(t.get_text() for t in texts if getattr(t, "_fc10_kind", "") == "axis_note")
    need = [h for h in info["reversed"] if (HAPTXT[h] + " axis runs right to left") not in notes]; extra = [h for h in ("Gar", "Mac") if h not in info["reversed"] and (HAPTXT[h] + " axis runs right to left") in notes]
    for h in ("Gar", "Mac"):
        a = [ax for ax in P.fig.axes if ax is not P.ov][0 if h == "Gar" else 1]; x0, x1 = a.get_xlim()
        if (x0 > x1) != (h in info["reversed"]):
            need.append(h + ": axis direction differs from the table")
    add("reversed_axis_declared", 3, not need and not extra, len(info["reversed"]), len(info["reversed"]), "; ".join(need + extra) or ("reversed: " + ", ".join(info["reversed"]) if info["reversed"] else "no track reversed"))
    off = [g["id"] for g in G if g["mode"] == "stagger" and abs(g["x_gene"] - g["x_glyph"]) > 1e-9]
    add("glyphs_at_real_positions_or_with_leaders", 3, not off, len(off), 0, "; ".join(f"{h}: {info['glyph_mode'][h]}, {info['glyph_tiers'][h]} tier(s)" for h in info["glyph_mode"]))
    # gate 5: ribbons
    Lk = [i for i in P.items if i["kind"] == "link"]; om = [i for i in P.items if i["kind"] == "link_omitted"]
    badl = [i["id"] for i in Lk if i["link_type"] not in C.LINKS or ("link:" + i["link_type"]) not in info["legend_kinds"]]
    expd = int(links.drawable.sum()) if len(links) else 0
    add("every_ribbon_has_an_evidence_type_in_the_legend", 5, not badl and len(Lk) + len(om) == expd, len(Lk), expd - len(om),
        f"drawn {len(Lk)}; ambiguous links left to the gallery / source data: {len(om)}; links with a partner outside the windows (table only): {int((~links.drawable).sum()) if len(links) else 0}")
    add("no_ribbon_from_group_membership", 4, all(i["link_type"] in C.LINKS for i in Lk), len(Lk), len(Lk), "link types come from the link table only: " + ", ".join(sorted({i['link_type'] for i in Lk})))
    # gate 6: collisions (bounding boxes), page
    gb = [(g["id"], g["bbox"]) for g in G]; gcol = [f"{gb[i][0]} x {gb[j][0]}" for i in range(len(gb)) for j in range(i + 1, len(gb)) if _ov(gb[i][1], gb[j][1])]
    add("glyph_glyph_overlap", 6, not gcol, len(gcol), 0, "; ".join(gcol[:5]))
    tb = [(t, P.bbox_mm(t)) for t in texts if getattr(t, "_fc10_kind", "") not in ("glyph_label", "code")]
    tt = []
    for i in range(len(tb)):
        for j in range(i + 1, len(tb)):
            if _ov(tb[i][1], tb[j][1], 0.15):
                tt.append(f"'{tb[i][0].get_text()[:18]}' x '{tb[j][0].get_text()[:18]}'")
    add("text_text_overlap", 6, not tt, len(tt), 0, "; ".join(tt[:6]), warn=True)
    gt = [f"{g[0]} x '{t.get_text()[:18]}'" for g in gb for t, b in tb if _ov(g[1], b, 0.1)]
    add("glyph_text_overlap", 6, not gt, len(gt), 0, "; ".join(gt[:6]), warn=True)
    outp = [t.get_text()[:20] for t, b in tb if b[0] < -0.3 or b[1] < -0.3 or b[2] > P.W + 0.3 or b[3] > P.H + 0.3]
    add("text_inside_page", 6, not outp, len(outp), 0, "; ".join(outp[:5]), warn=True)
    fs = min(t.get_fontsize() for t in texts) / P.s
    add("smallest_text_at_publication_scale_pt", 6, fs >= 6.99, round(fs, 2), ">= 7", "", warn=True)
    add("page_height_at_most_A4", 6, info["height_mm"] <= 297, round(info["height_mm"], 1), "<= 297 mm", f"width {info['width_mm']:.1f} mm", warn=True)
    boxes = [t for t in texts if t.get_bbox_patch() is not None and getattr(t, "_fc10_kind", "") != "tick"]
    add("no_callout_or_teaching_box_no_tree", 4, not boxes, len(boxes), 0, "no text sits in a filled box; the renderer has no tree layer")
    # 2026-12-01: states, residual kind, codes, fallbacks (counts for the page record; a residual group drawn as a plain group fails)
    stc = {}
    for g in G:
        stc[g["status"]] = stc.get(g["status"], 0) + 1
    add("glyphs_by_state", 5, sum(stc.values()) == len(inw), "; ".join(f"{k}={v}" for k, v in sorted(stc.items())), len(inw), "one glyph per copy; states as in the plot table")
    if "group_residual" in inw.columns:
        wrong = [g["id"] for g in G if g["id"] in cix.index and ((cix.group_residual[g["id"]] == "yes") != (g["status"] == "assigned_residual"))]
        add("residual_groups_carry_the_residual_mark", 2, not wrong, len(wrong), 0, f"copies in residual groups: {int((inw.group_residual == 'yes').sum())}; residual kind not recorded: {int((inw.group_residual == 'not_recorded').sum())}" + ("; " + "; ".join(wrong[:5]) if wrong else ""))
        badc = [g["id"] for g in G if g.get("code") and g["id"] in cix.index and g["status"] in ("not_tree_eligible", "not_in_a_tree") and g["code"] != str(cix.reason_code[g["id"]])]
        add("reason_codes_equal_the_plot_table", 2, not badc, len(badc), 0, "codes drawn beside 'not in a tree' marks are the reason_code of the plot table: " + ", ".join(sorted({g['code'] for g in G if g.get('code')})))
        fbs = sorted({x.split(":")[0] for v in inw.fallbacks.astype(str) for x in v.split("; ") if x})
        add("fallbacks_used_because_columns_absent", 0, True, len(fbs), "0 when the upstream columns exist", "; ".join(fbs) or "none")
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ caption (scaffold of the specification, section 6)
def caption(tabs, info, figure_label):
    m = tabs["meta"]; cp = tabs["copies"]; inw = cp[cp.role == "in the plotted neighbourhood"]; n = {h: int((inw.haplotype == h).sum()) for h in ("Gar", "Mac")}
    st = inw.assignment_status.value_counts().to_dict(); asg = inw[inw.assignment_status.isin(C.GROUPED)]; kinds = sorted(set(asg.group_kind))
    what = {("HOG",): "hierarchical orthologous groups (H)", ("clade",): "phylogenetic clades (C)", ("HOG", "clade"): "hierarchical orthologous groups (H) and phylogenetic clades (C)"}.get(tuple(sorted(kinds, reverse=True)), "groups")
    if m.get("label_prefix") == "C":
        what = "clades of the gene tree (C; a check run of the group assignment, not the run of record)"
    nres = int((asg.assignment_status == "assigned_residual").sum())
    s = [f"{figure_label} Comparative genomic neighbourhoods of the {m['family_name']} in C. gariepinus and C. macrocephalus "
         f"({m['windows']['Gar'][0].replace('C_gar_', '')} {m['windows']['Gar'][1] / 1e6:.2f}-{m['windows']['Gar'][2] / 1e6:.2f} Mb and {m['windows']['Mac'][0].replace('C_mac_', '')} {m['windows']['Mac'][1] / 1e6:.2f}-{m['windows']['Mac'][2] / 1e6:.2f} Mb; {C.ASSEMBLY}).",
         f"Gene positions and strands are shown on chromosome tracks (boxes above the line, + strand; below, - strand); box width is gene length. The {n['Gar']} and {n['Mac']} family copies drawn are the supported and candidate copies of the provisional genome-wide catalogue"
         + (", with disrupted and unannotated copies marked" if set(inw.copy_status) - {"annotated"} else "") + "; outlined regions denote the clusters (three or more family copies at most 500 kb apart)."]
    if info["reversed"]:
        s.append("The " + " and ".join("C. macrocephalus" if h == "Mac" else "C. gariepinus" for h in info["reversed"]) + " track is drawn right to left for collinearity; strands are as annotated.")
    if len(asg):
        g = asg.groupby("group_id").haplotype.value_counts().unstack(fill_value=0).reindex(columns=["Gar", "Mac"], fill_value=0)
        s.append(f"Glyphs identify {what} at the {m['level_name']}, cut on reconciled maximum-likelihood gene trees of the genome-wide repertoire; the same label and colour mark the same group in both species. "
                 f"{len(asg)} of {len(inw)} copies carry a group ({len(g)} groups; {int(((g.Gar > 0) & (g.Mac > 0)).sum())} with copies in both haplotypes in this neighbourhood)."
                 + (f" Outlined labels mark residual groups, which may contain more than one ancestral gene ({nres} copies)." if nres else ""))
    else:
        s.append(f"No copy of this neighbourhood has a tree-based group yet: glyphs show the assignment state only (level: {m['level_name']}).")
    other = [f"{v} {C.STATUS[k][0]}" for k, v in st.items() if k not in C.GROUPED]
    if other:
        s.append("Copies without a group are shown by hollow grey glyphs and are not placed in any group: " + "; ".join(other) + ".")
    Lk = tabs["links"]; dr = Lk[Lk.drawable] if len(Lk) else Lk; parts = []
    for lt in C.LINKS:
        k = int((dr.link_type == lt).sum()) if len(dr) else 0
        if k and ("link:" + lt) in info["legend_kinds"]:
            parts.append(f"{C.LINKS[lt][0]} ({k})")
    if parts:
        s.append("Links denote " + "; ".join(parts) + ". Membership of the same group never draws a link.")
    na = int((dr.link_type == "ambiguous_many").sum()) if len(dr) else 0
    if na and "link:ambiguous_many" not in info["legend_kinds"]:
        s.append(f"{na} ambiguous gene-based links between family copies are not drawn here (extended-data gallery and source data).")
    if len(tabs["sd"]):
        s.append("Black bars, segmental duplications.")
    if any(k in st for k in ("assignment_pending",)) or (len(asg) and set(asg.assignment_run_kind) - {"run of record"}):
        s.append("PROVISIONAL: the catalogue is not frozen" + ("; groups shown come from test runs of the assignment, not from the run of record" if len(asg) and set(asg.assignment_run_kind) - {"run of record"} else "") + ("; assignment pending for " + str(st.get("assignment_pending", 0)) + " copies" if st.get("assignment_pending") else "") + ".")
    s.append("The drawing reports observed positions and group membership; it does not show a duplication, a loss or a direction of change.")
    return " ".join(s)

"""The cluster card figure: one compact page per cluster, drawn from the exported tables only (no new analysis).

Panel style of the project: compact canvas so type reads large, every colour and symbol named inside the card, short ids,
red footer 'DRAFT, not placed'. Colours of the GROUPS: fixed 8-slot categorical order (never cycled); further groups are grey
and keep their number, so identity never rests on colour alone. The ORGANISATION strip uses no colour of that palette: member
genes are sand boxes that carry the letter code of their sequence class, other genes are hollow. SD pairs (provisional) are
brown arcs on their own to-scale line: solid = both ends contained in the span, dashed = an end reaches beyond it; arcs over the
same ends are stacked so that the number drawn is the number stated."""
import textwrap
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle, Arc

PALETTE = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
GREY = "#b9b9b9"; INK = "#1a1a1a"; INK2 = "#5a5a5a"; RED = "#b00020"; MASK = "#8B0000"
SAND = "#efe6cf"; SAND_E = "#6b5d3a"; HOLLOW_E = "#9a9a9a"; SDC = "#7a4a00"
W = 7.2; MARG = 0.25; PER_ROW = 30; ORG_ROW = 40; DPI = 278
FS_T, FS_S, FS_B, FS_N = 10.5, 8.2, 7.6, 6.6


def wrap(s, fs, width_in):
    n = max(20, int(width_in * 72 / (0.53 * fs)))
    return textwrap.wrap(s, n, break_long_words=True) or [""]


def assign_colours(keys_by_count):
    """keys ordered by decreasing count -> {key: (number, colour)}; slots in fixed order, the 9th and later grey"""
    return {k: (i + 1, PALETTE[i] if i < len(PALETTE) else GREY) for i, k in enumerate(keys_by_count)}


def _arrow(ax, x, y, w, h, strand, fc, ec, lw, ls="-"):
    t = min(w * 0.38, 0.09)
    if strand == "+":
        pts = [(x, y), (x + w - t, y), (x + w, y + h / 2), (x + w - t, y + h), (x, y + h)]
    elif strand == "-":
        pts = [(x + t, y), (x + w, y), (x + w, y + h), (x + t, y + h), (x, y + h / 2)]
    else:
        pts = [(x, y), (x + w, y), (x + w, y + h), (x, y + h)]
    ax.add_patch(Polygon(pts, closed=True, fc=fc, ec=ec, lw=lw, ls=ls, joinstyle="miter"))


def _mark(ax, x, y, counted, model):
    if counted and model:
        ax.plot([x], [y], marker="o", ms=3.4, mfc=INK, mec=INK, mew=0.6, ls="")
    elif model:
        ax.plot([x], [y], marker="o", ms=3.4, mfc="white", mec=INK, mew=0.7, ls="")
    elif counted:
        ax.plot([x], [y], marker="^", ms=3.8, mfc=INK, mec=INK, mew=0.6, ls="")
    else:
        ax.plot([x], [y], marker="x", ms=3.4, mec=INK, mew=0.8, ls="")


def org_rows(org):
    return max(1, (len(org.get("genes", [])) + ORG_ROW - 1) // ORG_ROW)


def draw_org_strip(ax, org, x0, y, inner, per_row=ORG_ROW, h=0.20, pitch=0.44, letters=True):
    """genes of the span in order: member = sand box with the class letters, other gene = hollow; returns the y below the strip"""
    g = org["genes"]; gw = inner / per_row
    for i, q in enumerate(g):
        r, k = divmod(i, per_row); bx = x0 + k * gw + 0.008; by = y - r * pitch - h
        if q["member"] and q.get("cls", "") in ("", "nc"):
            _arrow(ax, bx, by, gw - 0.016, h, q["strand"], "#d4d4d4", SAND_E, 0.5)          # member without a sequence class: neutral glyph, no letter
        elif q["member"]:
            _arrow(ax, bx, by, gw - 0.016, h, q["strand"], SAND, SAND_E, 0.5)
            if letters and q.get("cls"):
                ax.text(bx + (gw - 0.016) / 2, by + h / 2 - 0.003, q["cls"][:3], fontsize=5.6 if len(q["cls"]) == 1 else 4.4, color=INK, ha="center", va="center")
        else:
            _arrow(ax, bx, by, gw - 0.016, h, q["strand"], "white", HOLLOW_E, 0.5)
            if q.get("record_copy"):
                ax.text(bx + (gw - 0.016) / 2, by + h / 2 - 0.012, "*", fontsize=7.5, color=INK, ha="center", va="center", fontweight="bold")
        if q.get("boundary_after"):
            ax.plot([bx + gw - 0.008, bx + gw - 0.008], [by - 0.06, by + h + 0.06], color=INK, lw=1.1)
        if q.get("module"):
            ax.plot([bx, bx + gw - 0.016], [by - 0.05, by - 0.05], color=INK, lw=1.4, solid_capstyle="butt")
    return y - pitch * max(1, (len(g) + per_row - 1) // per_row)


def stack_arcs(arcs, fx):
    """[(x1, x2, level, size of its stack)]: arcs whose two feet lie at (nearly) the same places are put on separate levels, so that the number drawn is the number stated"""
    feet = []
    for q in arcs:
        u, v = sorted((fx(sum(q["a"]) / 2), fx(sum(q["b"]) / 2)))
        if v - u < 0.14:
            m = (u + v) / 2; u, v = m - 0.07, m + 0.07          # a floor on the arc size keeps short pairs visible (their ends are the bars, to scale)
        feet.append((u, v))
    group = []          # [feet of the first arc, [indices]]
    for i, (u, v) in sorted(enumerate(feet), key=lambda t: t[1]):
        for g in group:
            if abs(g[0][0] - u) < 0.07 and abs(g[0][1] - v) < 0.07:
                g[1].append(i); break
        else:
            group.append([(u, v), [i]])
    out = [None] * len(arcs)
    for g in group:
        for lev, i in enumerate(g[1]):
            out[i] = (feet[i][0], feet[i][1], lev, len(g[1]))
    return out


def sd_panel_height(arcs):
    return min(1.25, 0.34 + 0.05 * len(arcs))


def arc_heights(feet, top):
    """one height per arc, every arc another one (rank by width, then by level in its stack): two arcs never lie on each other"""
    order = sorted(range(len(feet)), key=lambda i: (feet[i][1] - feet[i][0], feet[i][2], i)); n = len(order); out = [0.0] * n
    for r, i in enumerate(order):
        out[i] = 0.12 + (top - 0.12) * (r / (n - 1) if n > 1 else 0.5)
    return out


def draw_card(card, png=None, pdf=None):
    """card: dict(title, subtitle, copies, colours, key_rows, layer_note, bar_title, text, footer, span, masks, org=None|dict, sd=None|dict, stamp='')"""
    cp = card["copies"]; n = len(cp)
    rows = max(1, (n + PER_ROW - 1) // PER_ROW)
    inner = W - 2 * MARG
    title_l = wrap(card["title"], FS_T, inner - (1.9 if card.get("stamp") else 0)); sub_l = [l for s in card["subtitle"] for l in wrap(s, FS_S, inner)]
    text_l = [l for s in card["text"] for l in wrap(s, FS_B, inner)]
    krows = card["key_rows"]; kcols = 2; klines = (len(krows) + kcols - 1) // kcols
    org = card.get("org"); sd = card.get("sd")
    org_h = 0.0
    if org is not None:
        if org.get("genes"):
            key_l = wrap("   ".join(org["key"]), FS_N, inner)
            org_h = 0.22 + 0.44 * org_rows(org) + 0.13 * len(key_l) + 0.14
        else:
            org_h = 0.22 + 0.15 * len(wrap(org.get("state", ""), FS_B, inner)) + 0.10
    sd_h = 0.0
    if sd is not None and sd.get("arcs"):
        sd_p = sd_panel_height(sd["arcs"])
        sd_h = 0.22 + sd_p + 0.08 + 0.13 * len(wrap(sd["note"], FS_N, inner)) + 0.12
    H = (0.22 + 0.19 * len(title_l) + 0.15 * len(sub_l) + 0.10 + 0.62 + 0.22 + rows * 0.56 + 0.34 + sd_h + org_h + 0.52 + 0.20 + klines * 0.165 + 0.12 + 0.145 * len(text_l) + 0.42)
    fig = plt.figure(figsize=(W, H), dpi=DPI)
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
    y = H - 0.22
    if card.get("stamp"):
        ax.text(W - MARG, y, card["stamp"], fontsize=FS_S, color=RED, fontweight="bold", va="top", ha="right")
    for l in title_l:
        ax.text(MARG, y, l, fontsize=FS_T, fontweight="bold", color=INK, va="top"); y -= 0.19
    for l in sub_l:
        ax.text(MARG, y, l, fontsize=FS_S, color=INK, va="top"); y -= 0.15
    y -= 0.10
    # ---- position track, to scale
    lab, a, b = card["span"]; span = max(1, b - a)
    ax.text(MARG, y, f"Position on {lab}, to scale (one tick per copy)", fontsize=FS_B, color=INK2, va="top"); y -= 0.30
    x0, x1 = MARG + 0.05, W - MARG - 0.05
    ax.plot([x0, x1], [y, y], color=INK2, lw=0.8, solid_capstyle="butt")
    for (ma, mb_) in card.get("masks", []):
        xa = x0 + (max(a, ma) - a) / span * (x1 - x0); xb = x0 + (min(b, mb_) - a) / span * (x1 - x0)
        if xb > xa:
            ax.add_patch(Rectangle((xa, y - 0.07), xb - xa, 0.14, fc="#f6dedb", ec=MASK, lw=0.5, hatch="xxxx"))
    for c in cp:
        xm = x0 + ((c["start"] + c["end"]) / 2 - a) / span * (x1 - x0)
        xm = min(max(xm, x0), x1)
        ax.plot([xm, xm], [y - 0.085, y + 0.085], color=card["colours"].get(c["key"], (0, GREY))[1], lw=1.1, solid_capstyle="butt")
    ax.text(x0, y - 0.13, "%.2f Mb" % (a / 1e6), fontsize=FS_N, color=INK2, va="top", ha="left")
    ax.text(x1, y - 0.13, "%.2f Mb" % (b / 1e6), fontsize=FS_N, color=INK2, va="top", ha="right")
    ax.text((x0 + x1) / 2, y - 0.13, "span %s kb" % format(int(round(span / 1e3)), ","), fontsize=FS_N, color=INK2, va="top", ha="center")
    y -= 0.32
    # ---- copies in order
    ax.text(MARG, y, card["layer_note"], fontsize=FS_B, color=INK2, va="top"); y -= 0.22
    bw = inner / PER_ROW; bh = 0.25
    for i, c in enumerate(cp):
        r, k = divmod(i, PER_ROW)
        bx = MARG + k * bw + 0.012; by = y - r * 0.56 - bh
        num, col = card["colours"].get(c["key"], (0, GREY))
        res = c["kind"] == "residual"
        _arrow(ax, bx, by, bw - 0.024, bh, c["strand"], col, INK if res else "white", 1.5 if res else 0.4)
        ax.text(bx + (bw - 0.024) / 2, by + bh / 2 - 0.004, str(num) if num else "-", fontsize=FS_N, color="white" if col not in (GREY, "#f2a600", "#ee7fac") else INK, ha="center", va="center", fontweight="bold")
        _mark(ax, bx + (bw - 0.024) / 2, by - 0.085, c["counted"], c["model"])
        if k == 0:
            ax.text(MARG - 0.03, by + bh / 2, str(i + 1), fontsize=5.6, color=INK2, ha="right", va="center")
    y -= rows * 0.56
    kx = MARG; ky = y - 0.06
    for (cnt, mod, words) in ((True, True, "counted, gene model"), (False, True, "gene model, not counted"), (True, False, "counted, no gene model"), (False, False, "not counted, no gene model")):
        if any((bool(c["counted"]), bool(c["model"])) == (cnt, mod) for c in cp) or (cnt and mod):
            _mark(ax, kx + 0.05, ky, cnt, mod); ax.text(kx + 0.13, ky, words, fontsize=FS_N, color=INK, va="center"); kx += 0.20 + 0.062 * len(words)
    if any(c["kind"] == "residual" for c in cp):
        _arrow(ax, kx, ky - 0.055, 0.2, 0.11, "+", "white", INK, 1.3); ax.text(kx + 0.25, ky, "black outline: residual group", fontsize=FS_N, color=INK, va="center"); kx += 1.75
    ax.text(W - MARG, ky, "arrow = strand", fontsize=FS_N, color=INK2, va="center", ha="right")
    y -= 0.34
    # ---- SD pairs inside the cluster, to scale (optional layer, provisional)
    if sd_h:
        ax.text(MARG, y, sd["title"], fontsize=FS_B, color=INK2, va="top"); y -= 0.22
        base = y - sd_p
        ax.plot([x0, x1], [base, base], color=INK2, lw=0.6)
        fx = lambda p: x0 + (min(max(p, a), b) - a) / span * (x1 - x0)
        feet = stack_arcs(sd["arcs"], fx)
        for q, (u, v, lev, size), h in zip(sd["arcs"], feet, arc_heights(feet, sd_p - 0.04)):
            for s0, s1 in (q["a"], q["b"]):
                ax.plot([fx(s0), max(fx(s1), fx(s0) + 0.012)], [base, base], color=SDC, lw=3.0, solid_capstyle="butt")
            ax.add_patch(Arc(((u + v) / 2, base), v - u, 2 * h, theta1=0, theta2=180, ec=SDC, lw=0.9, ls="-" if q["contained"] else "--"))
            m = ("i" if q["inverted"] else "") + ("o" if q["self_overlap"] else "")
            if m:
                ax.text((u + v) / 2, base + h, m, fontsize=5.6, color=SDC, ha="center", va="center", bbox=dict(boxstyle="round,pad=0.05", fc="white", ec="none"))
        y = base - 0.08
        for l in wrap(sd["note"], FS_N, inner):
            ax.text(MARG, y, l, fontsize=FS_N, color=INK, va="top"); y -= 0.13
        y -= 0.12
    # ---- organisation strip (optional layer)
    if org is not None:
        ax.text(MARG, y, org["title"], fontsize=FS_B, color=INK2, va="top"); y -= 0.22
        if not org.get("genes"):
            for l in wrap(org.get("state", "organisation not computed"), FS_B, inner):
                ax.text(MARG, y, l, fontsize=FS_B, color=INK, va="top"); y -= 0.15
            y -= 0.10
        else:
            y = draw_org_strip(ax, org, MARG, y, inner)
            for l in wrap("   ".join(org["key"]), FS_N, inner):
                ax.text(MARG, y, l, fontsize=FS_N, color=INK, va="top"); y -= 0.13
            y -= 0.14
    # ---- composition bar (the cluster's row of the cluster x group matrix)
    ax.text(MARG, y, card["bar_title"], fontsize=FS_B, color=INK2, va="top"); y -= 0.20
    tot = sum(k[4] for k in krows) or 1; bx = MARG; gap = 0.02
    for (num, col, kind, label, count) in krows:
        w = inner * count / tot
        if w > gap:
            ax.add_patch(Rectangle((bx, y - 0.2), w - gap, 0.2, fc=col, ec=INK if kind == "residual" else "none", lw=1.2 if kind == "residual" else 0))
            if w > 0.2:
                ax.text(bx + (w - gap) / 2, y - 0.1, str(count), fontsize=FS_N, color="white" if col not in (GREY, "#f2a600", "#ee7fac") else INK, ha="center", va="center", fontweight="bold")
        bx += w
    y -= 0.32
    cw = inner / kcols
    for i, (num, col, kind, label, count) in enumerate(krows):
        c_, r_ = divmod(i, klines)
        kx = MARG + c_ * cw; ky = y - r_ * 0.165
        ax.add_patch(Rectangle((kx, ky - 0.055), 0.2, 0.11, fc=col, ec=INK if kind == "residual" else "none", lw=1.1 if kind == "residual" else 0))
        ax.text(kx + 0.1, ky, str(num) if num else "+", fontsize=5.8, color="white" if col not in (GREY, "#f2a600", "#ee7fac") else INK, ha="center", va="center", fontweight="bold")
        s = f"{label}  ({count})"
        mx = int((cw - 0.32) * 72 / (0.56 * FS_N))
        ax.text(kx + 0.27, ky, s if len(s) <= mx else s[:mx - 1] + "…", fontsize=FS_N, color=INK, va="center")
    y -= klines * 0.165 + 0.12
    for l in text_l:
        ax.text(MARG, y, l, fontsize=FS_B, color=INK, va="top"); y -= 0.145
    ax.text(MARG, 0.12, "DRAFT, not placed" + (" · " + card["stamp"] if card.get("stamp") else ""), fontsize=FS_S, color=RED, fontweight="bold", va="bottom")
    ax.text(W - MARG, 0.12 if not card.get("stamp") else 0.27, card["footer"], fontsize=5.8, color=INK2, va="bottom", ha="right")
    if png:
        fig.savefig(png, dpi=DPI)
    if pdf is not None:
        pdf.savefig(fig)
    plt.close(fig)
    return H

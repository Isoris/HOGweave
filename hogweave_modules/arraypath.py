"""arraypath: class paths of tandem arrays and per-copy metrics (lane WL121, 9 Dec 2026).

Learned from Supplementary Fig. S-R13 (array structure, substitution and indel; 2 Nov 2026), part 1:
  A  class path: one cell per array element, C. gariepinus above, C. macrocephalus below; cell colour = class present in both
     species (teal) / in one species only (species colour) / no usable sequence (grey); a tick marks an element without a
     counterpart; where an array has more cells than print pixels, each pixel shows the mean colour of its cells (no cell dropped)
  B  path distance per array: total (filled dot) and excess (open dot)
  C-E paired per-species violins of per-copy metrics (dot median, line IQR; 'n=k' when fewer than 5 copies)
Generic for tandem gene arrays and tandem repeat arrays: the inputs are an element table with class labels and a per-copy
metric table. Classes are the sequence-identity classes written by the alphabet step; this module joins nothing by gene name.
The per-copy substitution / indel diagram (S-R13 part 2) belongs to ArchWeave (copy architecture): archweave/copydiagram.py.

Tables (TSV, '#' comments):
  loci      locus_id, label, section, n_Gar, n_Mac, n_shared_classes, n_Gar_only_classes, n_Mac_only_classes, path_distance,
            path_distance_excess [, mac_reversed, n_Gar_used, n_Mac_used, mark]
  paths     locus_id, haplotype, path   (class tokens separated by '.', or one character each; '|' = no usable sequence)
  elements  locus_id, haplotype, position (1-based along the drawn path), no_counterpart (yes / no)       optional
  copies    locus_id, haplotype, <metric columns>                                                          per copy"""
import math

from . import figstyle as S

NAME = "arraypath"
VERSION = "0.1.0.dev0"
NOSEQ = S.GREY_NOSEQ
ZEBRA = "#f5f7f8"


def tokens(s):
    s = str(s)
    return s.split(".") if "." in s else list(s)


def _tint(c, a=0.85):
    return S.blend(c, a)


def class_path(ax, x, y, w, toks_gar, toks_mac, ticks=None, used=None, strip_h=2.2, offsets=(0.8, 3.6), px_per_mm=500 / 25.4, fig=None, audit=None, locus=""):
    """draw one row of panel A into mm-canvas `ax` at (x, y) (top of the row), path width w for the longer path.
    ticks: {'Gar': [positions], 'Mac': [...]} elements without a counterpart (1-based). used: {'Gar': (usable, n)} to write
    'k of n usable' beside a strip that is mostly without sequence. Returns the set of shared classes."""
    import numpy as np
    shared = set(t for t in toks_gar if t != "|") & set(t for t in toks_mac if t != "|")
    nmax = max(len(toks_gar), len(toks_mac), 1)
    for toks, own, off in ((toks_gar, "Gar", offsets[0]), (toks_mac, "Mac", offsets[1])):
        n = len(toks)
        if n == 0:
            continue
        wd = w * n / nmax
        rgb = np.array([_tint(NOSEQ, 1.0) if t == "|" else _tint(S.TEAL) if t in shared else _tint(S.SPECIES_COLOUR[own]) for t in toks])
        npx = max(1, int(wd * px_per_mm))
        if n > npx:
            if audit is not None:
                audit.append(dict(panel="A", locus=locus, item="%s cells averaged per print pixel (no cell dropped)" % own, value="%d cells on %d pixels" % (n, npx)))
            edges = np.linspace(0, n, npx + 1).astype(int)
            rgb = np.array([rgb[a:b].mean(axis=0) for a, b in zip(edges[:-1], edges[1:])])
        ax.imshow(rgb[None, :, :], extent=(x, x + wd, y + off + strip_h, y + off), aspect="auto", interpolation="nearest", zorder=2)
        cw = wd / n
        if cw >= 0.35:
            for j in range(1, n):
                ax.plot([x + j * cw] * 2, [y + off, y + off + strip_h], color="white", lw=0.35, zorder=3, solid_capstyle="butt")
        if ticks and n > 400 and ticks.get(own) and audit is not None:
            audit.append(dict(panel="A", locus=locus, item="%s ticks of elements without a counterpart not drawn (more than 400 cells)" % own, value=len(ticks[own])))
        if ticks and n <= 400:
            yy = (y + off - 0.5, y + off) if own == "Gar" else (y + off + strip_h, y + off + strip_h + 0.5)
            for p in ticks.get(own, []):
                ax.plot([x + (p - 0.5) * cw] * 2, yy, color="black", lw=0.4, zorder=4, solid_capstyle="butt")
        if used and own in used and used[own][0] < 0.5 * n:
            ax.text(x + wd + 0.8, y + off + strip_h / 2, "%d of %d usable" % (used[own][0], n), fontsize=S.FS, color="#5f6b73", va="center")
    return shared


def violin(ax, values, yy, colour, lim, half=1.25, grid_n=300):
    """one half-row violin of `values` at height yy (data coordinates of ax: x = metric, y = mm rows): Gaussian kernel with an
    IQR bandwidth floored at 3 % of the axis, no density beyond the observed values, dot median, line IQR.
    Returns (n, median, q1, q3) or (n, None, None, None) when fewer than 5 values (written as 'n=k')."""
    import numpy as np
    v = np.asarray([x for x in values if x == x], float)
    if len(v) < 5:
        ax.text(0.015 * lim, yy, "n=%d" % len(v), fontsize=S.FS, va="center", ha="left", color=colour, zorder=4)
        return len(v), None, None, None
    grid = np.linspace(0, lim, grid_n)
    bw = max(0.03 * lim, 0.9 * (np.percentile(v, 75) - np.percentile(v, 25)) / 1.34 * len(v) ** -0.2)
    sample = v if len(v) <= 4000 else np.random.default_rng(1).choice(v, 4000, replace=False)
    dens = np.exp(-0.5 * ((grid[:, None] - sample[None, :]) / bw) ** 2).sum(axis=1)
    dens = dens / dens.max() * half
    inside = (grid >= v.min()) & (grid <= v.max())
    ax.fill_between(grid[inside], (yy - dens)[inside], (yy + dens)[inside], color=colour, alpha=0.22, lw=0, zorder=1.5)
    q1, m, q3 = np.percentile(v, [25, 50, 75])
    ax.plot([q1, q3], [yy, yy], color=colour, lw=0.6, solid_capstyle="butt", zorder=3)
    ax.plot([m], [yy], "o", ms=2.0, mfc=colour, mec="none", zorder=3.5, clip_on=False)
    return len(v), float(m), float(q1), float(q3)


def render_page(loci, paths, copies, metrics, out_base, elements=None, title_banner=None, width=183.0, dpi=S.DPI, formats=("png", "pdf"),
                row_h=6.6, group_h=4.4):
    """part 1 of S-R13 from tables. metrics: list of dict(column, title, subtitle, lim, ticks). Rows in the order of `loci`,
    grouped by loci['section']. Writes the figure and <out_base>_VALUES_SHOWN.tsv. Returns dict(files, height, shown)."""
    from . import locusmap as LM
    S.setup()
    sections = []
    for r in loci:
        if not sections or sections[-1][0] != r.get("section", ""):
            sections.append((r.get("section", ""), []))
        sections[-1][1].append(r)
    Y_KEY, Y_HEAD, Y_ROWS = 2.5 + (6.3 if title_banner else 0), 7.3 + (6.3 if title_banner else 0), 16.7 + (6.3 if title_banner else 0)
    n_rows = len(loci)
    H = Y_ROWS + group_h * len(sections) + row_h * n_rows + 9.0
    fig = S.new_figure(width, H)
    if title_banner:
        S.banner(fig, 0.3, 1, title_banner)
    X_LAB, X_PATH, W_PATH, X_N, X_CLS, X_D, W_D = 1.0, 28.5, 42.0, 73.5, 86.5, 99.5, 14.5
    nm = len(metrics)
    x_m0 = X_D + W_D + 6.0
    w_m = (width - 1.0 - x_m0 - 4.0 * (nm - 1)) / max(nm, 1)
    canvas = S.canvas_mm(fig, 0, 0, width, H)
    row_y, y = {}, Y_ROWS
    for name, rows in sections:
        canvas.text(X_LAB, y + 2.5, name, fontsize=S.FS_TITLE, fontweight="bold", va="center")
        y += group_h
        for r in rows:
            row_y[r["locus_id"]] = y
            y += row_h
    y_end = y
    for k, r in enumerate(loci):
        if k % 2 == 0:
            from matplotlib.patches import Rectangle
            canvas.add_patch(Rectangle((0, row_y[r["locus_id"]]), width, row_h, fc=ZEBRA, lw=0, zorder=-5))
    # key and headers
    x = X_LAB
    for lab, c in (("Class in both species", S.TEAL), (S.SPECIES_TEXT["Gar"] + " only", S.GAR), (S.SPECIES_TEXT["Mac"] + " only", S.MAC), ("No usable sequence", NOSEQ)):
        x = S.swatch(fig, x, Y_KEY - 1.0, _tint(c), lab, dx=2.2)
    canvas.plot([x + 0.4] * 2, [Y_KEY - 0.9, Y_KEY + 0.9], color="black", lw=0.5)
    S.text_mm(fig, x + 1.6, Y_KEY - 0.9, "Element with no counterpart")
    S.letter(fig, X_PATH, Y_HEAD, "A")
    S.text_mm(fig, X_PATH + 3.6, Y_HEAD, "Class path, one cell per element", fontsize=S.FS_TITLE + 0.5)
    S.text_mm(fig, X_PATH, Y_HEAD + 3.9, S.SPECIES_TEXT["Gar"] + " above, " + S.SPECIES_TEXT["Mac"] + " below")
    S.text_mm(fig, X_N, Y_HEAD, "Elements")
    S.text_mm(fig, X_N, Y_HEAD + 3.9, "Gar/Mac")
    S.text_mm(fig, X_CLS, Y_HEAD, "Classes")
    S.text_mm(fig, X_CLS, Y_HEAD + 3.9, "both", color=S.TEAL)
    S.text_mm(fig, X_CLS + 5.4, Y_HEAD + 3.9, "G", color=S.GAR)
    S.text_mm(fig, X_CLS + 7.8, Y_HEAD + 3.9, "M", color=S.MAC)
    S.letter(fig, X_D, Y_HEAD, "B")
    S.text_mm(fig, X_D + 3.6, Y_HEAD, "Path distance", fontsize=S.FS_TITLE + 0.5)
    canvas.plot([X_D + 1], [Y_HEAD + 4.9], "o", ms=2.0, mfc=S.NAVY, mec="none")
    canvas.text(X_D + 2.0, Y_HEAD + 4.9, "total", fontsize=S.FS, va="center")
    canvas.plot([X_D + 9.0], [Y_HEAD + 4.9], "o", ms=2.0, mfc="white", mec=S.NAVY, mew=0.5)
    canvas.text(X_D + 10.0, Y_HEAD + 4.9, "excess", fontsize=S.FS, va="center")
    shown, audit = [], []
    pmap = {(p["locus_id"], p["haplotype"]): p["path"] for p in paths}
    for r in loci:
        y0 = row_y[r["locus_id"]]
        yc = y0 + row_h / 2
        canvas.text(X_LAB, yc, r.get("label", r["locus_id"]) + (" " + r["mark"] if r.get("mark") else ""), fontsize=S.FS_TITLE + 0.5, va="center")
        tg = tokens(pmap.get((r["locus_id"], "Gar"), ""))
        tm = tokens(pmap.get((r["locus_id"], "Mac"), ""))
        if LM._true(r.get("mac_reversed")):
            tm = tm[::-1]
        ticks = {"Gar": [], "Mac": []}
        for e in elements or []:
            if e["locus_id"] == r["locus_id"] and LM._true(e.get("no_counterpart")):
                ticks[e["haplotype"]].append(int(float(e["position"])))
        used = {h: (int(float(r["n_%s_used" % h])), len(t)) for h, t in (("Gar", tg), ("Mac", tm)) if r.get("n_%s_used" % h, "") != ""}
        class_path(canvas, X_PATH, y0, W_PATH, tg, tm, ticks=ticks, used=used, audit=audit, locus=r["locus_id"])
        canvas.text(X_N, yc, "%s/%s" % (r["n_Gar"], r["n_Mac"]), fontsize=S.FS, va="center")
        xx = X_CLS
        for val, c, sep in ((r["n_shared_classes"], S.TEAL, True), (r["n_Gar_only_classes"], S.GAR, True), (r["n_Mac_only_classes"], S.MAC, False)):
            canvas.text(xx, yc, str(val), color=c, fontsize=S.FS, va="center")
            xx += 1.25 * len(str(val)) + 0.1
            if sep:
                canvas.text(xx, yc, "/", fontsize=S.FS, va="center")
                xx += 0.8
        shown.append(dict(panel="A", locus=r["locus_id"], item="elements Gar/Mac", value="%s/%s" % (r["n_Gar"], r["n_Mac"])))
    axD = S.ax_mm(fig, X_D, Y_ROWS, W_D, y_end - Y_ROWS)
    _guide(axD, y_end, Y_ROWS, [0, 0.5, 1], ["0", "0.5", "1"], 1.02)
    for r in loci:
        yc = row_y[r["locus_id"]] + row_h / 2
        no_units = [h for h in ("Gar", "Mac") if r.get("n_%s_used" % h, "") != "" and int(float(r["n_%s_used" % h])) == 0]
        if r.get("path_distance", "") in ("", "NA", "nan") or no_units:
            axD.text(0.0, yc, "not defined", fontsize=S.FS, va="center", color="#5f6b73")
            audit.append(dict(panel="B", locus=r["locus_id"], item="path distance not drawn",
                              value="no usable element in " + ", ".join(no_units) if no_units else "no value in the table"))
            continue
        d, e = float(r["path_distance"]), float(r["path_distance_excess"])
        axD.plot([d], [yc], "o", ms=2.0, mfc=S.NAVY, mec="none", zorder=3, clip_on=False)
        axD.plot([e], [yc], "o", ms=2.0, mfc="white", mec=S.NAVY, mew=0.5, zorder=2.5, clip_on=False)
        shown.append(dict(panel="B", locus=r["locus_id"], item="path distance total / excess", value="%.4f / %.4f" % (d, e)))
    for j, m in enumerate(metrics):
        xx = x_m0 + j * (w_m + 4.0)
        S.letter(fig, xx, Y_HEAD, "CDEFGH"[j])
        S.text_mm(fig, xx + 3.6, Y_HEAD, m["title"], fontsize=S.FS_TITLE + 0.5)
        S.text_mm(fig, xx, Y_HEAD + 3.9, m.get("subtitle", ""))
        ax = S.ax_mm(fig, xx, Y_ROWS, w_m, y_end - Y_ROWS)
        _guide(ax, y_end, Y_ROWS, m["ticks"], [("%g" % t) for t in m["ticks"]], m["lim"])
        beyond = 0
        for r in loci:
            for h, off in (("Gar", 0.29), ("Mac", 0.71)):
                vals = []
                for c in copies:
                    if c["locus_id"] == r["locus_id"] and c["haplotype"] == h and c.get(m["column"], "") not in ("", "NA", "nan"):
                        vals.append(float(c[m["column"]]))
                beyond += sum(v > m["lim"] for v in vals)
                n, med, q1, q3 = violin(ax, vals, row_y[r["locus_id"]] + row_h * off, S.SPECIES_COLOUR[h], m["lim"])
                if n > 4000:
                    audit.append(dict(panel="CDEFGH"[j], locus=r["locus_id"], item="%s %s density from a sample of 4000 copies (numpy default_rng seed 1); median and IQR from all" % (m["column"], h), value=n))
                if n < 5:
                    audit.append(dict(panel="CDEFGH"[j], locus=r["locus_id"], item="%s %s violin not drawn (fewer than 5 copies; n written)" % (m["column"], h), value=n))
                shown.append(dict(panel="CDEFGH"[j], locus=r["locus_id"], item="%s %s n, median, IQR" % (m["column"], h),
                                  value="%d, %s" % (n, "-" if med is None else "%.4g [%.4g-%.4g]" % (med, q1, q3))))
        shown.append(dict(panel="CDEFGH"[j], locus="all", item="%s values beyond the axis" % m["column"], value=beyond))
        if beyond:
            audit.append(dict(panel="CDEFGH"[j], locus="all", item="%s values beyond the axis limit %g (not drawn)" % (m["column"], m["lim"]), value=beyond))
    files = S.save(fig, out_base, dpi=dpi, formats=formats)
    files.append(LM.write_table(out_base + "_VALUES_SHOWN.tsv", shown, ["panel", "locus", "item", "value"], ["arraypath %s" % VERSION]))
    files.append(LM.write_table(out_base + "_AUDIT.tsv", audit, ["panel", "locus", "item", "value"], ["arraypath %s: what was not drawn, and why" % VERSION]))
    import matplotlib.pyplot as plt
    plt.close(fig)
    return dict(files=files, height=H, shown=shown)


def _guide(ax, y_end, y_top, ticks, labels, lim):
    ax.set_xlim(0, lim)
    ax.set_ylim(y_end, y_top)
    ax.set_yticks([])
    ax.set_xticks(ticks)
    ax.set_xticklabels(labels)
    ax.patch.set_alpha(0)
    ax.spines["left"].set_visible(False)
    ax.spines["bottom"].set_position(("outward", 1.5))
    ax.tick_params(axis="x", labelsize=S.FS, pad=1.5, length=1.8)
    for v in ticks:
        ax.axvline(v, color=S.GRID, lw=0.4, zorder=0)

"""House style of the locus, cluster, alluvial and array figures (lane WL121, 9 Dec 2026).

One copy of this file lives in each tool that draws these figures (HOGweave: hogweave_modules/figstyle.py; ArchWeave:
archweave/figstyle.py); the two copies have the same content. The written form of the rules is STYLE_locus_figures.md of
lane WL121 and MANUAL.md of each tool. The constants come from satellite_style.py / supp_style.py (SatChain and the
repetitive part of the manuscript) and the fc10 0.3.1 renderer; nothing here reads a project path.

Page geometry is in mm from the TOP-LEFT of the page. Colours have one meaning each:
  GAR blue / MAC red        the two haplotype species (C. gariepinus / C. macrocephalus)
  TEAL                      family gene and its links; "equal"; "class in both species"
  PURPLE                    neighbour / flank with a supported partner inside the window; observed value
  ORANGE                    partner beyond the window; "group in one cluster only"
  SD_BEIGE, SEGMENT         SD union on a strip; identical segment band
  GREY_*                    everything not highlighted
matplotlib is imported when a function needs it, so that the portable layer of the tool still loads without it."""

MM = 1 / 25.4
NAVY = "#17252D"
MUTED = "#8A949C"
GAR = "#2f7fc1"
MAC = "#d9482f"
TEAL = "#2a9d8f"
PURPLE = "#8e6bbf"
ORANGE = "#e8a33a"
SEGMENT = "#FBEBC8"
GREY_GENE = "#aeb6bc"
GREY_LINK = "#d6dade"
GREY_OUT = "#c8c8c8"
GREY_NOSEQ = "#dde2e6"
GRID = "#E5E7EB"
SPECIES_COLOUR = {"Gar": GAR, "Mac": MAC}
SPECIES_TEXT = {"Gar": r"$\mathit{C.\,gariepinus}$", "Mac": r"$\mathit{C.\,macrocephalus}$"}
SPECIES_SHORT = {"Gar": r"$\mathit{Cg}$", "Mac": r"$\mathit{Cm}$"}
# fc10 0.3.1 group palette (no purple, no teal: those mean anchors and family boxes on the same page)
GROUP_PALETTE = ["#d95f02", "#1f78b4", "#e7298a", "#66a61e", "#e6ab02", "#b2182b", "#4d4d4d", "#a6761d", "#fb8072", "#80b1d3", "#b3de69",
                 "#8c510a", "#d6604d", "#4393c3", "#878787", "#f46d43", "#74add1", "#c51b7d", "#fdae61", "#313695", "#a50026", "#7f7f00",
                 "#000000", "#e08214"]
STRIP_PALETTE = ["#5b6770", "#c2a36b", "#9db8cf", "#cdaecb", "#a9c39a", "#e3c3a0", "#8f8f62", "#c7c7c7"]
STRIP_SINGLE = "#ececec"
FS = 6.0              # ticks, keys, values, track names
FS_TITLE = 6.5        # panel titles (bold)
FS_BANNER = 8.0       # banners and panel letters (bold)
FS_MIN = 5.5          # floor (FR055)
DPI = 1200            # FR082: placed figures at 1200 dpi PNG + vector PDF
LW_AX = 0.5
LW_THIN = 0.35


def blend(colour, alpha, on="#ffffff"):
    """colour at `alpha` over `on` (opaque tint, prints as drawn)"""
    from matplotlib.colors import to_rgb
    return tuple(alpha * a + (1 - alpha) * b for a, b in zip(to_rgb(colour), to_rgb(on)))


SD_BEIGE_ALPHA = 0.38


def setup():
    """matplotlib rc of the house style; returns the font face used"""
    import matplotlib
    import matplotlib.font_manager as fm
    av = {f.name for f in fm.fontManager.ttflist}
    face = next((f for f in ("Arial", "TeX Gyre Heros", "Liberation Sans") if f in av), "DejaVu Sans")
    matplotlib.rcParams.update({"svg.fonttype": "none", "pdf.fonttype": 42, "font.family": face, "font.size": FS,
                                "text.color": NAVY, "axes.labelcolor": NAVY, "axes.edgecolor": NAVY, "xtick.color": NAVY, "ytick.color": NAVY,
                                "axes.linewidth": LW_AX, "xtick.major.width": LW_AX, "ytick.major.width": LW_AX, "xtick.major.size": 1.6,
                                "ytick.major.size": 1.6, "xtick.labelsize": FS, "ytick.labelsize": FS, "axes.labelsize": FS,
                                "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
                                "figure.facecolor": "white", "savefig.facecolor": "white",
                                "mathtext.fontset": "custom", "mathtext.rm": face, "mathtext.it": face + ":italic", "mathtext.bf": face + ":bold",
                                "mathtext.bfit": face + ":italic:bold"})
    return face


def new_figure(w_mm=183.0, h_mm=200.0):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    return plt.figure(figsize=(w_mm * MM, h_mm * MM))


def size_mm(fig):
    w, h = fig.get_size_inches()
    return w / MM, h / MM


def ax_mm(fig, left, top, w, h, **kw):
    """axes at (left, top) with size (w, h), all in mm from the top-left of the figure"""
    W, H = size_mm(fig)
    return fig.add_axes([left / W, 1 - (top + h) / H, w / W, h / H], **kw)


def canvas_mm(fig, left, top, w, h):
    """axes whose data coordinates ARE mm of the page (x to the right, y downwards), axis off: for drawing by hand"""
    a = ax_mm(fig, left, top, w, h)
    a.set_xlim(left, left + w)
    a.set_ylim(top + h, top)
    a.axis("off")
    a.patch.set_alpha(0)
    return a


def text_mm(fig, x, y, s, **kw):
    W, H = size_mm(fig)
    kw.setdefault("va", "top")
    kw.setdefault("fontsize", FS)
    kw.setdefault("color", NAVY)
    return fig.text(x / W, 1 - y / H, s, **kw)


def letter(fig, left, top, s):
    """bold capital panel letter, 8 pt"""
    return text_mm(fig, left, top, str(s).upper(), fontsize=FS_BANNER, fontweight="bold")


def banner(fig, top, num, text, rule=True):
    """numbered banner of the house contract (assemble_v2.banner): hairline at `top` mm, number at 0.5 mm, text at 5 mm, 8 pt bold.
    rule=False drops the full-width hairline (FIGURE_RULES FR012 asks for no full-width separator; open author decision)."""
    from matplotlib.lines import Line2D
    W, H = size_mm(fig)
    if rule:
        fig.add_artist(Line2D([0, 1], [1 - top / H] * 2, color=NAVY, lw=0.5, transform=fig.transFigure))
    text_mm(fig, 0.5, top + 1.0, str(num), fontsize=FS_BANNER, fontweight="bold")
    text_mm(fig, 5.0, top + 1.0, text, fontsize=FS_BANNER, fontweight="bold")


def swatch(fig, x, y, colour, label, dx=2.0, ec="none", hatch=None, fs=FS):
    """one key entry at (x, y) mm (y = top of the text line); returns the x after the entry"""
    from matplotlib.patches import Rectangle
    W, H = size_mm(fig)
    fig.add_artist(Rectangle((x / W, 1 - (y + 1.9) / H), dx / W, 1.7 / H, transform=fig.transFigure, fc=colour, ec=ec,
                             lw=0.3 if ec != "none" else 0, hatch=hatch))
    t = text_mm(fig, x + dx + 0.7, y + 0.1, label, fontsize=fs)
    return x + dx + 0.7 + text_width_mm(fig, t) + 2.8


def text_width_mm(fig, t):
    """advance width of a text artist in mm, from the glyph outlines (device independent: the screen renderer at 100 dpi
    under-measures hinted text by up to about 10 %, which made key entries collide at 600-1200 dpi)"""
    from matplotlib.textpath import TextPath
    s = t.get_text()
    if not s:
        return 0.0
    try:
        w_pt = TextPath((0, 0), s, size=t.get_fontsize(), prop=t.get_fontproperties()).get_extents().width
    except Exception:
        r = fig.canvas.get_renderer()
        return t.get_window_extent(renderer=r).width / fig.dpi / MM * 1.1
    return w_pt / 72.0 * 25.4


def nice_step(span, target_n=5):
    """a 1-2-2.5-5 step giving about target_n ticks over span"""
    import math
    if span <= 0:
        return 1.0
    raw = span / target_n
    e = 10 ** math.floor(math.log10(raw))
    for k in (1, 2, 2.5, 5, 10):
        if k * e >= raw:
            return k * e
    return 10 * e


def save(fig, base, dpi=DPI, formats=("png", "pdf")):
    """PNG at `dpi` (default 1200, FR082) + vector PDF (+ SVG when asked); returns the written paths"""
    out = []
    for f in formats:
        p = "%s.%s" % (base, f)
        fig.savefig(p, dpi=dpi if f == "png" else None)
        out.append(p)
    return out

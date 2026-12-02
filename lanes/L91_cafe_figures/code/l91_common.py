"""L91 common helpers for the three CAFE5 figures (WL12, 2 Dec 2026). Light: csv + matplotlib only.
Inputs = L78 RESULTS tables, read under the conditions of L78 VERIFIER\\PLOTREADY_checked_2026-12-02.tsv:
rule runs only (base_t1_17, base_t1_12, base_t2_17, base_t2_12), internal branches only, node ids never joined across runs.
"""
import os, csv, itertools
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

csv.field_size_limit(10 ** 9)
HERE = os.path.dirname(os.path.abspath(__file__))
WL = os.path.abspath(os.path.join(HERE, "..", ".."))
L78 = os.path.join(WL, "L78_cafe5_miniprot_declared_reasons", "RESULTS")
OUT = os.path.join(HERE, "..", "RESULTS")
DATE = "2026-12-02"
VER = "_b"          # fix round after VERIFIER\\FIGURES_checked_L91_2026-12-02.tsv (layout and wording only)
F_TREE = os.path.join(L78, f"PLOTREADY_CAFE_tree_{DATE}.tsv")
F_TOP = os.path.join(L78, f"PLOTREADY_CAFE_top_families_{DATE}.tsv")
F_FAM = os.path.join(L78, f"CAFE_family_table_{DATE}.tsv")
F_A4 = os.path.join(L78, f"A4_rule_all_orthogroups_Clariidae_stem_{DATE}.tsv")
F_ARR = os.path.join(L78, "C_plot_ready", f"PLOT_myoglobin_like_arrays_Gar_Mac_{DATE}.tsv")
F_LOC = os.path.join(L78, "C_plot_ready", f"PLOT_myoglobin_like_locus_map_Gar_Mac_{DATE}.tsv")
F_INV = r"F:\data\Gariepinus_families_v1.0\_snp_indel_calling_galaxy_2026-10\regions\inversions41_named.bed"

plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42, "axes.linewidth": 0.6,
                     "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold"})
INK, MID, RED, GREY = "#191919", "#666666", "#c0392b", "#a9b0b3"
INC, DEC = "#f47230", "#257de0"                       # supported increase / decrease (shape ^ / v as second encoding)
SRC_STYLE = {"own": dict(marker="o", color="#00b894"), "liftover": dict(marker="s", color="#6a4ce2"), "projection": dict(marker="D", color="#f2a600")}
SRC_LONG = {"own": "own annotation of that genome", "liftover": "lift-over of the C. gariepinus RefSeq (LiftOn)", "projection": "protein projection of another species' RefSeq (miniprot)"}
RULE_RUNS = ["base_t1_17", "base_t1_12", "base_t2_17", "base_t2_12"]
RUN_SHORT = {"base_t1_17": "17 proteomes, tree 1", "base_t1_12": "12 proteomes, tree 1", "base_t2_17": "17 proteomes, tree 2", "base_t2_12": "12 proteomes, tree 2"}
# annotation source per proteome (L78 CAFE_branch_changes, column counts_source)
SOURCE = {"Clarias_gariepinus": ("liftover", "LiftOn of C. gariepinus RefSeq GCF_024256425.1 (Gar haplotype)"),
          "Clarias_macrocephalus": ("liftover", "LiftOn of C. gariepinus RefSeq GCF_024256425.1 (Mac haplotype)"),
          "Channallabes_apus": ("projection", "miniprot projection of C. gariepinus RefSeq"), "Clarias_dussumieri": ("projection", "miniprot projection of C. gariepinus RefSeq"),
          "Clarias_fuscus": ("own", "GWH GWHBKKP00000000 (maker)"), "Plotosus_lineatus": ("projection", "miniprot projection of N. graeffei RefSeq"),
          "Trichomycterus_rosablanca": ("projection", "miniprot projection of I. punctatus RefSeq"),
          "Ameiurus_melas": ("own", "GenBank"), "Hemibagrus_wyckioides": ("own", "GenBank"), "Silurus_meridionalis": ("own", "GenBank"),
          "Ictalurus_furcatus": ("own", "RefSeq"), "Ictalurus_punctatus": ("own", "RefSeq"), "Pangasianodon_hypophthalmus": ("own", "RefSeq"), "Neoarius_graeffei": ("own", "RefSeq"),
          "Tachysurus_vachellii": ("own", "RefSeq"), "Tachysurus_fulvidraco": ("own", "RefSeq"), "Silurus_aristotelis": ("own", "RefSeq")}
ONE_REFSEQ = ["Clarias_macrocephalus", "Clarias_gariepinus", "Channallabes_apus", "Clarias_dussumieri"]
S12 = ["Ictalurus_furcatus", "Ictalurus_punctatus", "Ameiurus_melas", "Pangasianodon_hypophthalmus", "Neoarius_graeffei", "Hemibagrus_wyckioides", "Tachysurus_vachellii",
       "Tachysurus_fulvidraco", "Silurus_meridionalis", "Silurus_aristotelis", "Clarias_fuscus", "Clarias_gariepinus"]
ABBR = {"Channallabes": "Ch.", "Pangasianodon": "Pa.", "Plotosus": "Pl.", "Tachysurus": "Ta.", "Trichomycterus": "Tr."}
# stem nodes per run: L78 VERIFIER CLAIMS C08 (node ids are per run)
STEMS = {"base_t1_17": {"Clariidae": "<30>", "Ictaluridae": "<24>", "Bagridae": "<27>"}, "base_t1_12": {"Clariidae": "<23>", "Ictaluridae": "<18>", "Bagridae": "<20>"},
         "base_t2_17": {"Clariidae": "<23>", "Ictaluridae": "<32>", "Bagridae": "<28>"}, "base_t2_12": {"Clariidae": "<16>", "Ictaluridae": "<22>", "Bagridae": "<18>"}}


def sp_plain(name):
    g, s = name.split("_")
    return f"{ABBR.get(g, g[0] + '.')} {s}"


def sp_tex(name, hap=True):
    g, s = name.split("_")
    t = r"$\it{" + ABBR.get(g, g[0] + ".") + r"\," + s + "}$"
    if hap and name == "Clarias_gariepinus": t += " (Gar)"
    if hap and name == "Clarias_macrocephalus": t += " (Mac)"
    return t


def read_tsv(path):
    with open(path, encoding="utf8", newline="") as fh:
        rows = [r for r in csv.reader((l for l in fh if not l.startswith("#")), delimiter="\t")]
    h = rows[0]
    return [dict(zip(h, r)) for r in rows[1:]]


class Tree:
    """Tree of one CAFE5 run rebuilt from the PLOTREADY table (node, parent, branch_length)."""
    def __init__(self, run):
        rows = [r for r in read_tsv(F_TREE) if r["run"] == run]
        assert rows, run
        self.run = run
        self.row = {r["node"]: r for r in rows}
        self.parent = {r["node"]: r["parent"] for r in rows}
        self.bl = {r["node"]: float(r["branch_length"]) for r in rows}
        self.tipname = {r["node"]: r["name"] for r in rows if r["is_tip"] == "True"}
        self.children = {}
        for n, p in self.parent.items(): self.children.setdefault(p, []).append(n)
        roots = set(self.parent.values()) - set(self.parent)
        assert len(roots) == 1
        self.root = roots.pop()
        self.internal = [n for n in self.parent if n not in self.tipname]
        self.depth = {self.root: 0.0}
        stack = [self.root]
        while stack:
            p = stack.pop()
            for c in self.children.get(p, []):
                self.depth[c] = self.depth[p] + self.bl[c]; stack.append(c)
        self.height = max(self.depth.values())
        assert all(abs(self.depth[t] - self.height) < 0.01 for t in self.tipname), "not ultrametric"
        self.age = {n: self.height - d for n, d in self.depth.items()}

    def tips_under(self, n):
        if n in self.tipname: return [self.tipname[n]]
        return [t for c in self.children[n] for t in self.tips_under(c)]

    def order(self, flips):
        out = []
        def walk(n):
            if n in self.tipname: out.append(n); return
            ch = sorted(self.children[n])
            if flips.get(n): ch = ch[::-1]
            for c in ch: walk(c)
        walk(self.root); return out

    def ycoords(self, tip_order):
        y = {t: float(i) for i, t in enumerate(tip_order)}
        def walk(n):
            if n in y: return y[n]
            y[n] = sum(walk(c) for c in self.children[n]) / len(self.children[n]); return y[n]
        walk(self.root); return y

    def best_layout(self, top_first, must_seq=()):
        """Choose child orders: tips of top_first (list of species, in the wanted order) on top; among the remaining rotations take the one
        with the largest minimum vertical distance between horizontal segments that are close in age (no near-collinear branches)."""
        inner = [n for n in self.internal + [self.root]]
        best = None
        for bits in itertools.product((0, 1), repeat=len(inner)):
            fl = dict(zip(inner, bits)); od = self.order(fl); names = [self.tipname[t] for t in od]
            if names[:len(top_first)] != top_first: continue
            if must_seq and must_seq[0] in names and names[names.index(must_seq[0]):names.index(must_seq[0]) + len(must_seq)] != list(must_seq): continue
            y = self.ycoords(od)
            segs = [(self.age[self.parent[n]], self.age[n], y[n]) for n in self.parent]
            score = 9.0
            for (a0, a1, ya), (b0, b1, yb) in itertools.combinations(segs, 2):
                gap = max(a1 - b0, b1 - a0)          # ages run high -> low
                if gap < 14 and abs(ya - yb) < score: score = abs(ya - yb)
            if best is None or score > best[0] + 1e-9: best = (score, od, y)
        assert best is not None, "top_first order not possible"
        return best[1], best[2]


def draw_tree(ax, T, tip_order, y, grey_nodes=(), bold_nodes=(), dashed_nodes=(), lw=1.0):
    """Rectangular tree, x = age. Returns obstacle boxes (data coords) of the lines."""
    obs = []
    for n in T.parent:
        p = T.parent[n]; col = GREY if n in grey_nodes else INK; w = 2.4 if n in bold_nodes else lw
        ax.plot([T.age[p], T.age[n]], [y[n], y[n]], color=col, lw=w, ls=(0, (3, 1.6)) if n in dashed_nodes else "-", solid_capstyle="butt", zorder=3)
        obs.append((T.age[p], y[n], T.age[n], y[n]))
    for p, ch in T.children.items():
        ys = [y[c] for c in ch]; col = GREY if (p in grey_nodes or all(c in grey_nodes for c in ch)) else INK
        ax.plot([T.age[p]] * 2, [min(ys), max(ys)], color=col, lw=lw, solid_capstyle="projecting", zorder=2)
        obs.append((T.age[p], min(ys), T.age[p], max(ys)))
    return obs


def to_in(ax, x, y):
    fig = ax.figure
    px = ax.transData.transform((x, y)); return px[0] / fig.dpi, px[1] / fig.dpi


def hit(b, boxes):
    return any(not (b[2] <= q[0] or b[0] >= q[2] or b[3] <= q[1] or b[1] >= q[3]) for q in boxes)


def updown_label(fig, cx, cy, up, down, fs=7.4, grey=False, bold=False):
    """'^ up  v down' centred on (cx, cy) in inches; marker colour carries the direction, numbers stay in ink."""
    tr = fig.dpi_scale_trans; cw = fs * 0.556 / 72; mk = 0.062; gap = 0.055
    w = updown_width(up, down, fs); x = cx - w / 2; tc = GREY if grey else INK
    for val, m, c in ((up, "^", INC), (down, "v", DEC)):
        fig.add_artist(Line2D([x + mk / 2], [cy], marker=m, ms=fs * 0.62, mfc=GREY if grey else c, mec="none", ls="", transform=tr, zorder=9))
        x += mk + 0.012
        fig.text(x, cy, str(val), fontsize=fs, color=tc, ha="left", va="center_baseline", transform=tr, zorder=9, fontweight="bold" if bold else "normal")
        x += cw * len(str(val)) + gap
    return w


def updown_width(up, down, fs=7.4):
    cw = fs * 0.556 / 72
    return 2 * (0.062 + 0.012) + cw * (len(str(up)) + len(str(down))) + 0.055


def footer(fig, extra=""):
    fig.text(0.008, 0.004, "DRAFT, not placed." + (" " + extra if extra else ""), fontsize=6.2, color=RED, va="bottom", ha="left", linespacing=1.15)


def save(fig, stem, dpi=600):
    os.makedirs(OUT, exist_ok=True)
    b = os.path.join(OUT, stem)
    fig.savefig(b + ".pdf"); fig.savefig(b + ".png", dpi=dpi)
    w, h = fig.get_size_inches()
    print(f"{stem}: {w * 25.4:.0f} x {h * 25.4:.0f} mm; png {int(w * dpi)} px wide")


def write_values(stem, header, rows, notes=()):
    with open(os.path.join(OUT, stem + "_VALUES_SHOWN.tsv"), "w", encoding="utf8", newline="") as fh:
        for n in notes: fh.write("# " + n + "\n")
        w = csv.writer(fh, delimiter="\t", lineterminator="\n"); w.writerow(header); w.writerows(rows)


def a17_name():
    """A-number of the candidate polymorphic inversion at LG11:30.17 Mb in the 41-inversion table."""
    with open(F_INV, encoding="utf8") as fh:
        for l in fh:
            f = l.rstrip("\n").split("\t")
            if len(f) >= 4 and f[0].endswith("LG11") and abs(int(f[1]) - 30173373) < 5000: return f[3], int(f[1]), int(f[2])
    raise SystemExit("LG11:30.17 Mb not found in inversions41_named.bed")

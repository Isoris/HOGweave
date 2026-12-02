"""L14 tree figures (2026-11-29). House rules: 450 dpi, 10 in wide, A4 height per page (tree split over pages only because 429 labels do not fit one
readable page), text 11-13 pt for titles / keys, leaf labels 7 pt, every colour labelled, direct labels, sentence-style key, Gar / Mac / outgroup tags,
support shown as two classes (high confidence = SH-aLRT >= 80 and UFBoot >= 95; weaker = all other branches), PNG per page + one PDF + source-data TSV.
Figure 1 (this lane, stage 1): C-type lectin build 2 (GFC003 c_type_lectin_domain): ML tree with the branches absent from the consensus tree marked,
the consensus tree with the branches absent from the ML tree marked, and a summary page of the 46 differing splits.
Trees are drawn as written by IQ-TREE (unrooted, first leaf at the base); no root is implied.
Generic use for stage-2 trees: draw_tree(newick_path, other_tree_path_or_None, title, out_prefix, leaf_label_fn).
usage: python l14_11_fig_tree.py"""
import os, sys, csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from l14_lib import parse_newick, splits, leaves, parse_support

HERE = os.path.dirname(os.path.abspath(__file__)); FIG = os.path.join(HERE, "..", "RESULTS", "figures"); os.makedirs(FIG, exist_ok=True)
GROUP = [("Clarias_gariepinus", "Gar", "#0072B2", "Gar (C. gariepinus haplotype)"),
         ("Clarias_macrocephalus", "Mac", "#D55E00", "Mac (C. macrocephalus haplotype)"),
         ("Clarias_fuscus", "C. fuscus", "#009E73", "C. fuscus (sister of Mac)"),
         ("Channallabes_apus", "Ch. apus", "#CC79A7", "Ch. apus / C. dussumieri (projected proteomes)"),
         ("Clarias_dussumieri", "C. dussumieri", "#CC79A7", None)]
OUT_COL = "#555555"; HI = "#000000"; LO = "#a8a8a8"; DIFF = "#E69F00"
SHORT = {"Ameiurus_melas": "A. melas", "Hemibagrus_wyckioides": "H. wyckioides", "Ictalurus_furcatus": "I. furcatus", "Ictalurus_punctatus": "I. punctatus",
         "Neoarius_graeffei": "N. graeffei", "Pangasianodon_hypophthalmus": "P. hypophthalmus", "Plotosus_lineatus": "P. lineatus", "Silurus_aristotelis": "S. aristotelis",
         "Silurus_meridionalis": "S. meridionalis", "Tachysurus_fulvidraco": "T. fulvidraco", "Tachysurus_vachellii": "T. vachellii", "Trichomycterus_rosablanca": "T. rosablanca"}
LEAVES_PER_PAGE = 75


def group_of(sp):
    for s, tag, col, _ in GROUP:
        if sp == s:
            return tag, col
    return SHORT.get(sp, sp), OUT_COL


def gene_map():
    m = {}
    p = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L12_tree_inputs_inventory\RESULTS\LEAF_RESOLUTION_2026-11-29.tsv"
    for r in csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"):
        if r.get("panel_protein_id") and r.get("gene_id"):
            m[r["panel_protein_id"]] = r["gene_id"]
    return m


def layout(root):
    """x = distance from root, y = leaf index; returns list of nodes in post-order with coordinates."""
    order = []; st = [(root, 0.0)]
    pos = {}
    # pre-order to get x
    while st:
        n, x = st.pop(); pos[id(n)] = [x, None]; order.append(n)
        for c in reversed(n.children):
            st.append((c, x + (c.length or 0.0)))
    k = 0
    for n in order:
        if not n.children:
            pos[id(n)][1] = k; k += 1
    def ymid(n):
        if pos[id(n)][1] is None:
            ys = [ymid(c) for c in n.children]; pos[id(n)][1] = (min(ys) + max(ys)) / 2
        return pos[id(n)][1]
    sys.setrecursionlimit(100000); ymid(root)
    return order, pos, k


def leafset(n, memo):
    if id(n) in memo:
        return memo[id(n)]
    s = frozenset([n.name]) if not n.children else frozenset().union(*[leafset(c, memo) for c in n.children])
    memo[id(n)] = s; return s


def draw_tree(nwk, other, title, out_prefix, label_fn, other_name, this_name, note, parse_leaf=None, extra=None, extra_key=None, gallery=None):
    root = parse_newick(open(nwk, encoding="utf-8").read())
    A = frozenset(leaves(root)); ref = min(A)
    oth = set(splits(parse_newick(open(other, encoding="utf-8").read()))[0]) if other else None
    order, pos, nleaf = layout(root); memo = {}
    xmax = max(p[0] for p in pos.values())
    rows = []; segs = []; marks = []
    for n in order:
        x, y = pos[id(n)]
        if n.children:
            ys = [pos[id(c)][1] for c in n.children]; segs.append(("v", x, min(ys), max(ys), HI, 0.9))
        if n is root:
            continue
        px = pos[id(n.parent)][0]
        sh, uf = parse_support(n.label) if n.children else (None, None)
        cls = "leaf branch"; col = HI; lw = 0.9; differs = False
        if n.children:
            side = leafset(n, memo); key = side if ref not in side else A - side
            trivial = len(side) < 2 or len(side) > len(A) - 2
            high = (sh is None and uf is not None and uf >= 95) or (sh is not None and sh >= 80 and uf is not None and uf >= 95)
            cls = "high confidence" if high else "weaker"
            col = HI if high else LO; lw = 1.6 if high else 0.8
            if oth is not None and not trivial and key not in oth:
                differs = True; col = DIFF; lw = 2.6; marks.append((x, y))
            rows.append(dict(tree=this_name, node_y=round(y, 2), n_leaves_below=len(side), sh_alrt=sh if sh is not None else "", ufboot=uf if uf is not None else "",
                             support_class=cls, absent_from_other_tree=differs))
        segs.append(("h", px, x, y, col, lw))
    lab = []
    for n in order:
        if not n.children:
            sp, pid = parse_leaf(n.name) if parse_leaf else (n.name.split("|")[0], n.name.split("|")[1])
            tag, col = group_of(sp); lab.append((pos[id(n)][1], pos[id(n)][0], label_fn(tag, sp, pid) + ((extra or {}).get(n.name, ("", "", ""))[1]), col, tag, n.name))
    lab.sort()
    pages = (nleaf + LEAVES_PER_PAGE - 1) // LEAVES_PER_PAGE
    pdf = PdfPages(out_prefix + ".pdf"); pngs = []
    for pg in range(pages):
        y0, y1 = pg * LEAVES_PER_PAGE - 0.5, min(nleaf, (pg + 1) * LEAVES_PER_PAGE) - 0.5
        kpage = int(y1 - y0); H = min(11.69, 3.6 + 0.118 * kpage); Y = lambda inch: 1 - inch / H
        fig = plt.figure(figsize=(10, H)); ax = fig.add_axes([0.03, 0.9 / H, 0.46, (H - 3.6) / H])
        for kind, a, b, c, col, lw in segs:
            if kind == "h":
                if y0 - 1 <= c <= y1 + 1:
                    ax.plot([a, b], [c, c], color=col, lw=lw, solid_capstyle="butt")
            else:
                if b <= y1 + 1 and c >= y0 - 1:
                    ax.plot([a, a], [max(b, y0 - 1), min(c, y1 + 1)], color=col, lw=0.9)
        for y, x, txt, col, tag, full in lab:
            if y0 <= y <= y1:
                tt = ax.text(x + xmax * 0.008, y, txt, va="center", ha="left", fontsize=7, color=col, clip_on=False)
                if extra and full in extra and len(extra[full]) > 2 and extra[full][2]:
                    ax.annotate(extra[full][2], xy=(1, 0.5), xycoords=tt, xytext=(4, 0), textcoords="offset points", va="center", ha="left", fontsize=6.5, color="#8a8a8a", annotation_clip=False)
                if extra and full in extra and extra[full][0]:
                    ax.scatter([x], [y], s=22, marker="s", color=extra[full][0], edgecolor="black", linewidths=0.3, zorder=6)
        mk = [(mx, my) for mx, my in marks if y0 - 0.5 <= my <= y1 + 0.5]
        if mk:
            ax.scatter([m[0] for m in mk], [m[1] for m in mk], s=34, color=DIFF, edgecolor="black", linewidths=0.4, zorder=5)
        ax.set_ylim(y1 + 0.5, y0 - 0.5); ax.set_xlim(0, xmax * 1.02); ax.axis("off")
        # scale bar
        sb = fig.add_axes([0.03, 0.15 / H, 0.46, 0.45 / H]); sb.set_xlim(0, xmax * 1.02); sb.set_ylim(0, 1); sb.axis("off")
        sb.plot([0, 0.2], [0.85, 0.85], color="black", lw=1.2); sb.text(0.0, 0.55, "scale: 0.2 substitutions / site", ha="left", va="top", fontsize=9)
        fig.text(0.03, Y(0.29), title, fontsize=13, weight="bold", va="top")
        fig.text(0.03, Y(0.56), f"Page {pg + 1} of {pages}: leaves {int(y0 + 1.5)}-{int(y1 + 0.5)} of {nleaf} in tree order. {note}", fontsize=9.5, va="top")
        # key (every colour labelled, sentences)
        ky = Y(0.88); st_ = 0.19 / H
        fig.text(0.03, ky, "Black thick branch: high confidence (SH-aLRT >= 80 and UFBoot >= 95).", fontsize=9.5, color=HI, va="top")
        fig.text(0.03, ky - st_, "Grey thin branch: weaker support (below either threshold).", fontsize=9.5, color="#777777", va="top")
        if oth is not None:
            fig.text(0.03, ky - 2 * st_, f"Orange branch and dot: split absent from the {other_name}.", fontsize=9.5, color=DIFF, va="top")
        lx = 0.60
        for i, (s, tag, col, desc) in enumerate([g for g in GROUP if g[3]] + [(None, "outgroup", OUT_COL, "Grey label: other catfish species (named)")]):
            fig.text(lx, ky - st_ * i, (desc if s is None else f"{desc}: label colour"), fontsize=9.5, color=col, va="top")
        if extra_key:
            import textwrap as _tw; fig.text(0.03, ky - 5.3 * st_, "\n".join(_tw.wrap(extra_key, 128)), fontsize=9.5, va="top", color="#333333", linespacing=1.3)
        fig.savefig(f"{out_prefix}_p{pg + 1:02d}.png", dpi=450); pdf.savefig(fig); (gallery.savefig(fig) if gallery is not None else None); pngs.append(f"{out_prefix}_p{pg + 1:02d}.png"); plt.close(fig)
    pdf.close()
    with open(out_prefix + "_source_data.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("record\ttree\tleaf_order\tleaf_id\tlabel\tgroup\tpage\n")
        for i, (y, x, txt, col, tag, full) in enumerate(lab):
            f.write(f"leaf\t{this_name}\t{i + 1}\t{full}\t{txt}\t{tag}\t{int(y // LEAVES_PER_PAGE) + 1}\n")
        f.write("record\ttree\tnode_y\tn_leaves_below\tsh_alrt\tufboot\tsupport_class\tabsent_from_other_tree\n")
        for r in rows:
            f.write("branch\t" + "\t".join(str(r[c]) for c in ("tree", "node_y", "n_leaves_below", "sh_alrt", "ufboot", "support_class", "absent_from_other_tree")) + "\n")
    return pngs, rows


def summary_page(tsv, out_prefix, lnl_ml, lnl_con):
    R = list(csv.DictReader(open(tsv, encoding="utf-8"), delimiter="\t"))
    fig = plt.figure(figsize=(10, 7.5)); ax = fig.add_axes([0.1, 0.12, 0.52, 0.66])
    for which, col, mk, lab in (("ML_only", DIFF, "o", "Orange circle: split only in the\nML tree (y = its UFBoot)"), ("consensus_only", "#56B4E9", "s", "Blue square: split only in the\nconsensus tree (y = bootstrap support)")):
        xs = [int(r["smaller_side_n"]) for r in R if r["split_in"] == which]
        ys = [float(r["ml_ufboot"] if which == "ML_only" else r["consensus_support"]) for r in R if r["split_in"] == which]
        ax.scatter(xs, ys, s=46, c=col, marker=mk, edgecolor="black", lw=0.5)
        ax.text(1.02, 0.80 if which == "ML_only" else 0.66, lab, transform=ax.transAxes, color=col, fontsize=11, va="top", linespacing=1.3)
    ax.axhline(95, color="black", lw=1, ls="--"); ax.text(1.02, 95, "Dashed line: UFBoot 95\n(high-confidence threshold)", transform=ax.get_yaxis_transform(), fontsize=10.5, va="center")
    ax.set_xscale("log"); ax.set_xlabel("Leaves on the smaller side of the split (log scale)", fontsize=12); ax.set_ylabel("Support (%)", fontsize=12); ax.set_ylim(-3, 103)
    ax.tick_params(labelsize=11); from matplotlib.ticker import FixedLocator, FixedFormatter; ax.xaxis.set_major_locator(FixedLocator([2, 5, 10, 20, 50, 100, 200])); ax.xaxis.set_major_formatter(FixedFormatter(["2", "5", "10", "20", "50", "100", "200"])); ax.xaxis.set_minor_formatter(FixedFormatter([]))
    fig.text(0.1, 0.95, "C-type lectin build 2: the 46 splits that differ between the ML and the consensus tree", fontsize=13, weight="bold")
    fig.text(0.1, 0.86, f"RF distance 46 (23 + 23). lnL ML tree {lnl_ml}; lnL consensus tree {lnl_con} (IQ-TREE report).\nNone of the differing splits reaches 95; all 224 ML splits with SH-aLRT >= 80 and UFBoot >= 95 are in the consensus tree.", fontsize=10.5, linespacing=1.4)
    
    fig.savefig(out_prefix + ".png", dpi=450); fig.savefig(out_prefix + ".pdf"); plt.close(fig)


if __name__ == "__main__":
    GM = gene_map()
    def lab(tag, sp, pid):
        if tag in ("Gar", "Mac"):
            return f"{tag} {GM.get(pid, pid)} ({pid})"
        return f"{tag} {pid}"
    B2 = r"F:\data\manuscript_ready\_gene_functional\_status_2026-10-31\family_trees_rerun\families\c_type_lectin_domain"
    CON = os.path.join(HERE, "..", "RESULTS", "CTL_build2_consensus_2026-11-29.contree")
    note = "Drawn as written by IQ-TREE (unrooted)."
    draw_tree(B2 + r"\c_type_lectin_domain.treefile", CON, "C-type lectin build 2 (GFC003): ML tree, JTT+F+R7, 429 leaves", os.path.join(FIG, "CTL_build2_ML_tree_2026-11-29"),
              lab, "consensus tree", "ML", note)
    draw_tree(CON, B2 + r"\c_type_lectin_domain.treefile", "C-type lectin build 2 (GFC003): UFBoot consensus tree, 429 leaves", os.path.join(FIG, "CTL_build2_consensus_tree_2026-11-29"),
              lab, "ML tree", "consensus", note + " Support = UFBoot only.")
    summary_page(os.path.join(HERE, "..", "RESULTS", "CTL_ML_vs_consensus_splits_2026-11-29.tsv"), os.path.join(FIG, "CTL_build2_ML_vs_consensus_splits_2026-11-29"),
                 "-94097.0066", "-94095.5558")
    print("done")

"""FP08 of the L45 figure plan (layer comparison): the same copies grouped by orthogroup (left) and by tree group at the
Gar-Mac ancestor (right). Drawn by the coordinator (Fable) from the L35 locus_membership table of the named run.
Usage: python -B -X utf8 fig_layers_og_to_tree_group_coordinator.py [run_folder_name] [dpi]
Universe = count-eligible Gar + Mac copies of the view inclusive_gap500kb_min3 that have an orthogroup. Copies without a
tree group are drawn as their own block on the right, by state. Tables only; nothing recomputed.
L84 (2026-12-02): the universe was "copies with an orthogroup", which dropped a copy that sits in a tree group but has no orthogroup
(CTL: Mac:LOC128508682, group N12.g2cc97879), so the parts gave 124 + 97 = 221 against 222 counted copies of the record {definition}.
The universe is now copies with an orthogroup OR a tree group; such a copy is drawn on the left as the block "no orthogroup", and the
header prints groups and copies so that the parts add to the record total. Output suffix _corrected_2026-12-02; original in .before_L84."""
import sys, os, glob
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, PathPatch, Patch
from matplotlib.path import Path

BASE = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L35_2026-12-01"
RUN = sys.argv[1] if len(sys.argv) > 1 else "RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01"
DPI = int(sys.argv[2]) if len(sys.argv) > 2 else 200
VIEW = "inclusive_gap500kb_min3"
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "..", "RESULTS", "FIGURE_by_coordinator", f"matrices_network_{RUN}"); os.makedirs(OUT, exist_ok=True)
OF_RECORD = RUN.upper().startswith("RECORD")
STAMP = ("groups from the run of record " if OF_RECORD else "DRAFT: groups from a check run, not of record; ") + f"run {RUN}; orthogroups = OrthoFinder 17-species run (to be redone with a later OrthoFinder version: orthogroup side PROVISIONAL)"
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42})
INK, MID = "#222222", "#7a7a7a"; C_OG = "#7b5fb5"; C_GRP = "#2a9d8f"; C_RES = "#d1730a"; C_NO = "#bdbdbd"
NAMES = {"TRIM": "TRIM16-like and related", "CTL": "C-type lectin"}; NAMES_L84 = NAMES
rd = lambda p: pd.read_csv(p, sep="\t", comment="#", low_memory=False)
def one(p):
    f = sorted(glob.glob(p)); assert f, p; return f[0]
def ribbon(ax, x0, x1, a0, a1, b0, b1, fc, alpha):
    xm = (x0 + x1) / 2
    v = [(x0, a1), (xm, a1), (xm, b1), (x1, b1), (x1, b0), (xm, b0), (xm, a0), (x0, a0), (x0, a1)]
    c = [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.LINETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.CLOSEPOLY]
    ax.add_patch(PathPatch(Path(v, c), fc=fc, ec="none", alpha=alpha, zorder=2))

audit = []
for fam in ("TRIM", "CTL"):
    d = os.path.join(BASE, RUN, fam)
    if not os.path.isdir(d): print("missing", d); continue
    m = rd(one(os.path.join(d, f"locus_membership_{fam}*"))); m = m[(m["view"] == VIEW) & (m.OG.notna() | m.HOG.notna())].drop_duplicates("copy_id").copy()
    NOOG = "no orthogroup"; n_noog = int(m.OG.isna().sum()); m["OG"] = m.OG.fillna(NOOG)
    m["kind"] = np.where(m.HOG.isna(), "none", np.where(m.HOG_kind.astype(str) == "residual", "residual", "group"))
    state = m.assignment_state.astype(str).str.replace("_", " ")
    m["right"] = np.where(m.HOG.notna(), m.HOG.astype(str), "no tree group: " + state)
    n = len(m); ogs = [g for g in m.groupby("OG").size().sort_values(ascending=False).index if g != NOOG] + ([NOOG] if n_noog else []); opos = {g: i for i, g in enumerate(ogs)}
    m["o"] = m.OG.map(opos); krank = {"group": 0, "residual": 0, "none": 1}
    rg = m.groupby("right").agg(o=("o", "mean"), k=("kind", "first"), c=("copy_id", "size")).reset_index()
    rg["kr"] = rg.k.map(krank); rg = rg.sort_values(["kr", "o", "c"], ascending=[True, True, False]); rights = list(rg.right); rkind = dict(rg[["right", "k"]].values)
    FIGH = 9.6; fig = plt.figure(figsize=(10, FIGH)); ax = fig.add_axes([0, 0.085, 1, 0.80]); ax.set_xlim(0, 10); ax.set_ylim(0, 7); ax.axis("off")
    X = [2.45, 6.25]; CW = 0.24; top, bot = 6.55, 0.1
    def blocks(keys, col):
        gap = min(0.045, 0.9 / max(len(keys) - 1, 1)); unit = (top - bot - gap * (len(keys) - 1)) / n; y = top; B = {}
        for g in keys:
            c = int((m[col] == g).sum()); B[g] = (y - c * unit, y); y -= c * unit + gap
        return B, unit
    BL, ul = blocks(ogs, "OG"); BR, ur = blocks(rights, "right")
    for g, (y0, y1) in BL.items(): ax.add_patch(Rectangle((X[0] - CW / 2, y0), CW, y1 - y0, fc=C_NO if g == NOOG else C_OG, ec="white", lw=0.25, zorder=3))
    for g, (y0, y1) in BR.items(): ax.add_patch(Rectangle((X[1] - CW / 2, y0), CW, y1 - y0, fc={"group": C_GRP, "residual": C_RES, "none": C_NO}[rkind[g]], ec="white", lw=0.25, zorder=3))
    fl = m.groupby(["OG", "right"]).size().reset_index(name="c"); fl["oa"] = fl.OG.map(opos); fl["ob"] = fl.right.map({g: i for i, g in enumerate(rights)})
    ca = {g: BL[g][1] for g in BL}; cb = {g: BR[g][1] for g in BR}; ya, yb = {}, {}
    for r in fl.sort_values(["oa", "ob"]).itertuples(): ya[(r.OG, r.right)] = (ca[r.OG] - r.c * ul, ca[r.OG]); ca[r.OG] -= r.c * ul
    for r in fl.sort_values(["ob", "oa"]).itertuples(): yb[(r.OG, r.right)] = (cb[r.right] - r.c * ur, cb[r.right]); cb[r.right] -= r.c * ur
    for r in fl.itertuples():
        k = rkind[r.right]; (a0, a1), (b0, b1) = ya[(r.OG, r.right)], yb[(r.OG, r.right)]
        ribbon(ax, X[0] + CW / 2, X[1] - CW / 2, a0, a1, b0, b1, {"group": C_GRP, "residual": C_RES, "none": C_NO}[k], 0.55 if k != "none" else 0.35)
    last = 1e9
    for g in ogs:
        y0, y1 = BL[g]; c = int((m.OG == g).sum()); ng = m[(m.OG == g) & m.HOG.notna()].HOG.nunique()
        if g == NOOG:
            ax.text(X[0] - CW / 2 - 0.08, (y0 + y1) / 2 - 0.03, f"no orthogroup, in a tree group:\n{c} cop{'y' if c == 1 else 'ies'} ({', '.join(m[m.OG == g].copy_id.astype(str))})", ha="right", va="top", fontsize=7, color=INK)
        elif (y1 - y0) >= 0.022 * (top - bot) and last - (y0 + y1) / 2 >= 0.17:
            ax.text(X[0] - CW / 2 - 0.08, (y0 + y1) / 2, f"{g}  {c} copies, {ng} tree group{'s' if ng != 1 else ''}", ha="right", va="center", fontsize=7); last = (y0 + y1) / 2
    last = 1e9
    for g in rights:
        y0, y1 = BR[g]; c = int((m.right == g).sum())
        if ((y1 - y0) >= 0.022 * (top - bot) or rkind[g] == "none") and last - (y0 + y1) / 2 >= 0.17:
            sub = m[m.right == g]; lab = g if rkind[g] == "none" else f"{g}{' (residual)' if rkind[g] == 'residual' else ''}"
            ax.text(X[1] + CW / 2 + 0.08, (y0 + y1) / 2, f"{lab}  {c} copies ({int((sub.hap == 'Gar').sum())} Gar / {int((sub.hap == 'Mac').sum())} Mac)", ha="left", va="center", fontsize=7,
                    color=C_RES if rkind[g] == "residual" else INK); last = (y0 + y1) / 2
    ng_ = sum(1 for g in rights if rkind[g] == "group"); nr_ = sum(1 for g in rights if rkind[g] == "residual"); nn = int((m.kind == "none").sum())
    mo = m[m.OG != NOOG]; per = mo[mo.HOG.notna()].groupby("OG").HOG.nunique(); mix = mo[mo.HOG.notna()].groupby("HOG").OG.nunique()
    cg, cr = int((m.kind == "group").sum()), int((m.kind == "residual").sum()); n_og = len(ogs) - (1 if n_noog else 0)
    ax.text(X[0], top + 0.1, f"Orthogroups\n{n_og} with counted copies ({n - n_noog} copies)" + (f"\n+ {n_noog} cop{'y' if n_noog == 1 else 'ies'} without an orthogroup" if n_noog else ""), ha="center", va="bottom", fontsize=9.5, fontweight="bold", color="#3a2468")
    ax.text(X[1], top + 0.1, f"Tree groups at the ancestor of the two species\n{ng_} groups ({cg} copies) + {nr_} residual groups ({cr} copies)\n= {ng_ + nr_} groups, {cg + cr} counted copies; {nn} copies without a tree group", ha="center", va="bottom", fontsize=9.5, fontweight="bold", color="#0f4f48")
    fig.text(0.012, 0.985, f"{NAMES_L84.get(fam, fam)}: the same {n} copies grouped by orthogroup and by tree group" + (f" ({n - n_noog} with an orthogroup + {n_noog} in a tree group without one)" if n_noog else ""), fontsize=11.5 if not n_noog else 10.2, fontweight="bold", va="top")
    fig.text(0.012, 0.957, "block height = number of copies (Gar + Mac); a ribbon joins the orthogroup and the tree group of the same copies; an orthogroup that fans out is divided by the trees",
             fontsize=8, va="top", color=MID)
    fig.legend(handles=[Patch(fc=C_OG, label="orthogroup"), Patch(fc=C_GRP, label="tree group"), Patch(fc=C_RES, label="residual group (may hold more than one ancestral gene)"),
                        Patch(fc=C_NO, label="no tree group (state written at the block)")], loc="lower left", bbox_to_anchor=(0.012, 0.045), frameon=False, fontsize=7.6, ncol=4, columnspacing=1.4, handlelength=1.3)
    fig.text(0.012, 0.028, f"Orthogroups divided into more than one tree group: {int((per > 1).sum())} of {int((per > 0).sum())} with a tree group (most: {int(per.max())}). "
             f"Tree groups holding copies of more than one orthogroup: {int((mix > 1).sum())} of {len(mix)}.", fontsize=7.6, va="bottom")
    fig.text(0.012, 0.008, STAMP, fontsize=6.4, color=INK if OF_RECORD else "#b03a2e", va="bottom")
    base = os.path.join(OUT, f"FIGURE_layers_orthogroup_to_tree_group_{fam}_{RUN}_corrected_2026-12-02"); fig.savefig(base + ".pdf"); fig.savefig(base + ".png", dpi=DPI); plt.close(fig)
    fl.drop(columns=["oa", "ob"]).assign(right_kind=fl.right.map(rkind)).to_csv(base + "_FLOWS.tsv", sep="\t", index=False)
    audit.append(dict(family=fam, copies=n, copies_with_orthogroup=n - n_noog, copies_in_a_tree_group_without_orthogroup=n_noog, orthogroups=n_og, tree_groups=ng_, residual_groups=nr_, copies_in_tree_groups=int((m.kind == "group").sum()), copies_in_residual_groups=int((m.kind == "residual").sum()),
                      counted_copies_in_groups_total=cg + cr, copies_without_tree_group=nn, orthogroups_divided=int((per > 1).sum()), tree_groups_with_2_or_more_orthogroups=int((mix > 1).sum())))
pd.DataFrame(audit).to_csv(os.path.join(OUT, f"AUDIT_FP08_layers_{RUN}_corrected_2026-12-02.tsv"), sep="\t", index=False); print(pd.DataFrame(audit).T.to_string())

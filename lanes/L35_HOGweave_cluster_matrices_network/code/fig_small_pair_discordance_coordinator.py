"""FP05 + FP06 of the L45 figure plan: the small TRIM cluster pair Gar LG20 / Mac LG11, copies coloured by tree group, the
'same orthogroup, same position, different tree group' flags drawn as links, and the group table. Drawn by the coordinator (Fable).
Usage: python -B -X utf8 fig_small_pair_discordance_coordinator.py [run_folder_name] [dpi]
Reads locus_membership, locus_group_discordance and small_cluster_LG20_LG11_group_occupancy of the named L35 run. Tables only."""
import sys, os, glob
import pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Patch
from matplotlib.lines import Line2D

BASE = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L35_2026-12-01"
RUN = sys.argv[1] if len(sys.argv) > 1 else "CHECK_L14_CHECK_T1_17taxa_2026-12-01"
DPI = int(sys.argv[2]) if len(sys.argv) > 2 else 200
VIEW = "inclusive_gap500kb_min3"
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "..", "RESULTS", "FIGURE_by_coordinator", f"matrices_network_{RUN}"); os.makedirs(OUT, exist_ok=True)
OF_RECORD = RUN.upper().startswith("RECORD")
STAMP = ("groups from the run of record " if OF_RECORD else "DRAFT: groups from a check run, not of record; ") + f"run {RUN}; flags only: nothing is merged or split (Supplementary Note R-CL, backward look)"
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42})
INK, MID = "#222222", "#7a7a7a"; GAR, MAC = "#2f7ec2", "#e0452f"
PAL = ["#2a9d8f", "#7b5fb5", "#c2478a", "#3d6fb0", "#5b8c2a", "#8a6d1f"]; RES = "#d1730a"; NOGRP = "#c9c9c9"
rd = lambda p: pd.read_csv(p, sep="\t", comment="#", low_memory=False)
def one(p):
    f = sorted(glob.glob(p)); assert f, p; return f[0]
d = os.path.join(BASE, RUN, "TRIM")
m = rd(one(os.path.join(d, "locus_membership_TRIM*"))); m = m[m["view"] == VIEW]
sm = rd(one(os.path.join(d, "small_cluster_LG20_LG11*"))); sm = sm[sm["view"] == VIEW] if "view" in sm else sm
dc = rd(one(os.path.join(d, "locus_group_discordance_TRIM*"))); dc = dc[(dc["view"] == VIEW) & (dc.stage == "recovered")]
loci = {}
for hap, ch in (("Gar", "LG20"), ("Mac", "LG11")):
    x = m[(m.hap == hap) & m.chrom.str.endswith(ch) & (m.R4_locus_kind == "cluster")]; lid = x.sort_values("start").R4_locus.iloc[0]; loci[hap] = m[m.R4_locus == lid].sort_values("start").reset_index(drop=True)
allc = pd.concat(loci.values()); groups = [g for g in sm.drop_duplicates("group").group if g in set(allc.HOG.dropna())]
lab = dict(sm.drop_duplicates("group")[["group", "old_figure_label"]].values); kind = dict(sm.drop_duplicates("group")[["group", "group_kind"]].values)
col = {}; k = 0
for g in groups:
    if str(kind.get(g)) == "residual": col[g] = RES
    else: col[g] = PAL[k % len(PAL)]; k += 1
def short(c): c = c.split(":", 1)[1]; return c if not c.startswith("wl06") else "unannotated\ncandidate"
# geometry: equal bp scale; a copy far from the others is drawn after an axis break
W, H = 10, 6.6; fig = plt.figure(figsize=(W, H)); ax = fig.add_axes([0.02, 0.36, 0.96, 0.50]); ax.axis("off")
fig.text(0.02, 0.975, "A small TRIM16-like cluster: same orthogroup, same position, different tree groups", fontsize=11.5, fontweight="bold", va="top")
fig.text(0.02, 0.935, "boxes = copies on one bp scale (arrow = strand), colour = tree group at the ancestor of the two species; dashed links = copies of the two haplotypes that are\n"
         "positional partners but sit in different tree groups (a flag, examined in the backward look); grey = copies with no tree group", fontsize=8, va="top", color=MID)
ytr = {"Gar": 0.72, "Mac": 0.22}; bh = 0.10; xpos = {}; GAP = 2.0e5; span = 0
geo = {}; LAB = {}
for hap, x in loci.items():
    core = x[(x.start - x.start.min()) < 6.0e5]; far = x[~x.index.isin(core.index)]; s0 = core.start.min(); e0 = core.end.max(); geo[hap] = (s0, e0, far)
    span = max(span, (e0 - s0) + (4.0e4 * len(far) + (6.0e4 if len(far) else 0)))
ax.set_xlim(-0.05 * span, 1.03 * span); ax.set_ylim(0, 1)
for hap, x in loci.items():
    s0, e0, far = geo[hap]; y = ytr[hap]; c = GAR if hap == "Gar" else MAC
    ax.plot([0, e0 - s0], [y, y], color=c, lw=1.6, zorder=1); ax.text(-0.045 * span, y, f"{hap}\n{x.chrom.iloc[0].split('_')[-1]}", color=c, fontsize=9.5, fontweight="bold", va="center")
    yc = y + 0.085 if hap == "Mac" else y - 0.085
    ax.text(0, yc, f"{s0 / 1e6:.2f} Mb", fontsize=6.5, color=MID, ha="left", va="center"); ax.text(e0 - s0, yc, f"{e0 / 1e6:.2f} Mb", fontsize=6.5, color=MID, ha="right", va="center", zorder=6, bbox=dict(fc="white", ec="none", alpha=0.9, pad=0.6))
    lastx, level = -1e18, 0
    for i, r in enumerate(x.itertuples()):
        isfar = r.Index in far.index
        if isfar:
            a0 = (e0 - s0) + 6.0e4; a1 = a0 + 2.2e4; ax.plot([e0 - s0 + 1.2e4, a1 + 1e4], [y, y], color=c, lw=1.6, ls=(0, (1, 2)))
            ax.text(a0 + 1.1e4, y + 0.13 if hap == "Mac" else y - 0.13, f"at {r.start / 1e6:.2f} Mb\n(not to scale)", fontsize=6, color=MID, ha="center", va="center")
        else: a0, a1 = r.start - s0, max(r.end - s0, r.start - s0 + 0.012 * span)
        fc = col.get(r.HOG, NOGRP); tip = 0.006 * span; ybase = y - bh / 2
        pts = [(a0, ybase), (a1 - tip, ybase), (a1, y), (a1 - tip, ybase + bh), (a0, ybase + bh)] if r.strand == "+" else [(a1, ybase), (a0 + tip, ybase), (a0, y), (a0 + tip, ybase + bh), (a1, ybase + bh)]
        ax.add_patch(Polygon(pts, closed=True, fc=fc, ec=INK if r.annotated else MID, lw=0.6, ls="-" if r.annotated else (0, (2, 1)), zorder=3))
        xpos[r.copy_id] = ((a0 + a1) / 2, y)
        if r.annotated: LAB.setdefault(hap, []).append(((a0 + a1) / 2, short(r.copy_id).replace("\n", " ")))
for hap, items in LAB.items():
    up = (hap == "Gar"); y = ytr[hap]; items = sorted(items); xs = [x for x, _ in items]; gap = 0.034 * span; pos = list(xs)
    for i in range(1, len(pos)): pos[i] = max(pos[i], pos[i - 1] + gap)
    for i in range(len(pos) - 2, -1, -1):          # pull groups back so that shifts are shared left and right
        if pos[i + 1] - pos[i] > gap and pos[i] > xs[i]: pos[i] = max(xs[i], pos[i] - (pos[i] - xs[i]) / 2)
    for i in range(1, len(pos)): pos[i] = max(pos[i], pos[i - 1] + gap)
    sgn = 1 if up else -1
    for (x0, txt), xl in zip(items, pos):
        ax.plot([x0, xl], [y + sgn * bh / 2, y + sgn * 0.072], color=MID, lw=0.4, zorder=2)
        ax.text(xl, y + sgn * 0.076, txt, fontsize=5.8, ha="left" if up else "right", va="bottom" if up else "top", rotation=50, rotation_mode="anchor", color=INK)
# links: copy-level flags between the two loci, one line per pair
cp = dc[dc.flag.str.startswith("copy_level") & dc.copy_a.isin(xpos) & dc.copy_b.isin(xpos)]
for r in cp.itertuples():
    (xa, ya), (xb, yb) = xpos[r.copy_a], xpos[r.copy_b]; ax.plot([xa, xb], [ya - bh / 2, yb + bh / 2], color="#d1730a", lw=0.7, ls=(0, (3, 2)), alpha=0.75, zorder=2)
# same gene name in both haplotypes (lift-over name): thin grey guide
names = {}
for cid in xpos: names.setdefault(cid.split(":", 1)[1], []).append(cid)
nsame = 0
for nm, ids in names.items():
    if len(ids) == 2 and not nm.startswith("wl06"):
        (xa, ya), (xb, yb) = [xpos[i] for i in sorted(ids)]; ax.plot([xa, xb], [ya - bh / 2, yb + bh / 2], color="#9a9a9a", lw=0.5, zorder=1); nsame += 1
hd = [Patch(fc=col[g], ec=INK, lw=0.5, label=f"{lab.get(g, '')}  {g}" + ("  (residual: may hold more than one ancestral gene)" if col[g] == RES else "")) for g in groups]
hd += [Patch(fc=NOGRP, ec=INK, lw=0.5, label="no tree group"), Patch(fc=NOGRP, ec=MID, lw=0.8, ls=(0, (2, 1)), label="dashed outline, no name = unannotated candidate copy"), Line2D([], [], color="#d1730a", ls=(0, (3, 2)), lw=1, label=f"positional partners in different tree groups ({len(cp)} copy pairs flagged)"),
       Line2D([], [], color="#9a9a9a", lw=0.8, label=f"same gene name in both haplotypes ({nsame})")]
fig.legend(handles=hd, loc="upper left", bbox_to_anchor=(0.02, 0.345), frameon=False, fontsize=7, ncol=2, columnspacing=1.5, handlelength=1.6)
# table
t = sm[sm.hap.isin(["Gar", "Mac"])].pivot_table(index=["old_figure_label", "group", "group_kind"], columns="hap", values="n_copies_genome_wide", aggfunc="first").reset_index()
so = dict(sm.drop_duplicates("group")[["group", "species_only_class"]].values); og = dict(sm.drop_duplicates("group")[["group", "original_orthogroups"]].values)
rows = [["label", "tree group", "kind", "orthogroup", "copies Gar", "copies Mac", "reading"]]
for r in t.itertuples():
    rd_ = str(so.get(r.group)); rd_ = "seen in both" if rd_ == "nan" else ("seen in one haplotype; UNRESOLVED candidate at the counterpart, not an absence" if "unresolved" in rd_ else rd_.replace("_", " "))
    rows.append([r.old_figure_label, r.group, {"hog": "group", "singleton": "group of one copy", "residual": "residual group"}.get(r.group_kind, r.group_kind), str(og.get(r.group)).strip("[]'"), int(r.Gar), int(r.Mac), rd_])
tb = fig.add_axes([0.02, 0.045, 0.96, 0.15]); tb.axis("off"); xs = [0.0, 0.05, 0.19, 0.30, 0.39, 0.46, 0.53]
for i, row in enumerate(rows):
    for xx, v in zip(xs, row): tb.text(xx, 1 - i * 0.2, str(v), fontsize=7.2, fontweight="bold" if i == 0 else "normal", va="top", color=INK)
tb.plot([0, 1], [0.86, 0.86], color=INK, lw=0.6); tb.set_xlim(0, 1); tb.set_ylim(0, 1.05)
fig.text(0.02, 0.012, STAMP, fontsize=6.6, color=INK if OF_RECORD else "#b03a2e", va="bottom")
base = os.path.join(OUT, f"FIGURE_small_TRIM_pair_position_vs_group_{RUN}"); fig.savefig(base + ".pdf"); fig.savefig(base + ".png", dpi=DPI); plt.close(fig)
pd.DataFrame(rows[1:], columns=rows[0]).to_csv(base + "_GROUP_TABLE.tsv", sep="\t", index=False)
print({h: len(x) for h, x in loci.items()}, "flag pairs", len(cp), "same-name pairs", nsame)

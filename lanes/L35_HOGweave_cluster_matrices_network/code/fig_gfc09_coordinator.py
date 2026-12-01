"""GFC-09 spatial decomposition DRAFT figure, drawn by the coordinator (Fable) from the L35 plot-ready tables.
Usage: python -B fig_gfc09_coordinator.py [dpi]  (default 300; PDF always). Reads RESULTS/GFC09_2026-12-01/*.tsv only."""
import sys, os, textwrap
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D

DPI = int(sys.argv[1]) if len(sys.argv) > 1 else 300
HERE = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(HERE, "..", "RESULTS", "GFC09_2026-12-01")
OUT = os.path.join(HERE, "..", "RESULTS", "FIGURE_by_coordinator"); os.makedirs(OUT, exist_ok=True)
D = "2026-12-01"; rd = lambda n: pd.read_csv(os.path.join(R, n), sep="\t", comment="#")
bars = rd(f"GFC09_plot_ready_paired_stacked_bars_{D}.tsv"); short = rd(f"GFC09_shortlist_families_per_flag_{D}.tsv")
leg = bars[bars.universe.str.startswith("legacy")].copy()
plt.rcParams.update({"font.family": "Arial", "font.size": 8.5, "pdf.fonttype": 42, "axes.linewidth": 0.6})
INK, MID = "#222222", "#8a8a8a"; GAR, MAC = "#2f7ec2", "#e0452f"
FLAGS = [("difference_predominantly_within_matched_clusters", "difference inside matched clusters", "#3b3b3b", "o"),
         ("difference_predominantly_outside_matched_clusters", "difference outside matched clusters", "#b9770e", "s"),
         ("opposing_differences_inside_and_outside", "opposite differences inside and outside", "#7b3fa0", "D"),
         ("similar_totals_different_spatial_distribution", "similar totals, different distribution", "#1b8a6b", "^")]
def first_flag(s):
    s = str(s)
    for k, lab, c, m in FLAGS[::-1][1:2] + FLAGS[2:3] + FLAGS[1:2] + FLAGS[0:1]:   # opposing first, then similar, outside, within
        pass
    for key in (FLAGS[2][0], FLAGS[3][0], FLAGS[1][0], FLAGS[0][0]):
        if key in s: return key
    return "none"

fig = plt.figure(figsize=(10.0, 7.6))
fig.text(0.012, 0.985, "Where the copy-number differences sit: matched clusters or the rest of the genome", fontsize=11.5, fontweight="bold", va="top")
fig.text(0.012, 0.958, "126 gene-family units, annotated copies; difference = copies in $\\it{C.\\ gariepinus}$ minus copies in $\\it{C.\\ macrocephalus}$",
         fontsize=8.6, va="top", color=MID)

# ---- A: dM vs dO per family unit
u = leg.drop_duplicates("unit")[["unit", "unit_label", "dT_Gar_minus_Mac", "dM", "dO", "pattern_flags_PROPOSAL"]].copy()
u["flag"] = u.pattern_flags_PROPOSAL.map(first_flag)
a = fig.add_axes([0.075, 0.250, 0.36, 0.625])
lim = float(np.nanmax(np.abs(u[["dM", "dO"]].values))) * 1.08
a.axhline(0, color=MID, lw=0.6); a.axvline(0, color=MID, lw=0.6)
xs = np.linspace(-lim, lim, 400); a.plot(xs, -xs, color=MID, lw=0.6, ls=":")
a.set_xscale("symlog", linthresh=5, linscale=1.0); a.set_yscale("symlog", linthresh=5, linscale=1.0)
n0 = u[u.flag == "none"]; a.plot(n0.dM, n0.dO, "o", ms=3.2, mfc="#cfcfcf", mec="none")
for key, lab, c, m in FLAGS:
    d = u[u.flag == key]; a.plot(d.dM, d.dO, m, ms=5.2, mfc=c, mec="white", mew=0.5)
a.set_xlim(-lim, lim); a.set_ylim(-lim, lim)
TK = [-40, -20, -10, -5, 0, 5, 10, 20, 40]
a.set_xticks(TK); a.set_yticks(TK); a.set_xticklabels([str(t) for t in TK], fontsize=7.5); a.set_yticklabels([str(t) for t in TK], fontsize=7.5); a.minorticks_off()
a.set_xlabel("difference inside matched clusters (copies)", fontsize=9); a.set_ylabel("difference outside matched clusters (copies)", fontsize=9)
for s in ("top", "right"): a.spines[s].set_visible(False)
a.text(0.985, 0.515, "more in $\\it{C.\\ gariepinus}$", transform=a.transAxes, ha="right", va="bottom", fontsize=7.4, color=GAR)
a.text(0.015, 0.515, "more in $\\it{C.\\ macrocephalus}$", transform=a.transAxes, ha="left", va="bottom", fontsize=7.4, color=MAC)
a.text(14, -22, "equal totals", rotation=-45, fontsize=7.2, color=MID, ha="center", va="center")
lab_units = u.reindex(u[["dM", "dO"]].abs().max(axis=1).sort_values(ascending=False).index).head(4)
for _, r in lab_units.iterrows():
    t = r.unit_label if len(str(r.unit_label)) < 30 else str(r.unit_label)[:28] + "."
    a.annotate(t, (r.dM, r.dO), xytext=(7, 6 if r.dO >= 0 else 7), textcoords="offset points", fontsize=7, color=INK)
fig.text(0.012, 0.905, "A", fontsize=13, fontweight="bold", va="top"); fig.text(0.045, 0.902, "Each point is one family unit (axes compressed beyond 5 copies)", fontsize=9.2, va="top")
n_by = u.flag.value_counts()
fig.legend(handles=[Line2D([], [], marker=m, ls="", ms=6, mfc=c, mec="white", label=f"{lab} ({int(n_by.get(key, 0))})") for key, lab, c, m in FLAGS] +
           [Line2D([], [], marker="o", ls="", ms=4, mfc="#cfcfcf", mec="none", label=f"none of these ({int(n_by.get('none', 0))})")],
           loc="upper left", bbox_to_anchor=(0.070, 0.185), frameon=False, fontsize=7.4, labelspacing=0.3, handletextpad=0.4, ncol=2, columnspacing=1.0)

# ---- B: paired stacked bars for the shortlist (three per flag)
sel = short.sort_values(["flag", "rank"]).groupby("flag", sort=False).head(3)
order = [k for k, *_ in FLAGS]; sel["o"] = sel.flag.map({k: i for i, k in enumerate(order)}); sel = sel.sort_values(["o", "rank"])
b = fig.add_axes([0.655, 0.250, 0.33, 0.625])
y = 0; yt, yl = [], []; xmax = float(max(sel.Gar_T.max(), sel.Mac_T.max()))
for key, lab, c, m in FLAGS:
    d = sel[sel.flag == key]
    if not len(d): continue
    b.text(-0.01 * xmax, y - 0.75, lab, fontsize=7.8, fontweight="bold", color=c, ha="left", va="center")
    for _, r in d.iterrows():
        for k, (hap, col, M, O) in enumerate((("Gar", GAR, r.Gar_M, r.Gar_O), ("Mac", MAC, r.Mac_M, r.Mac_O))):
            yy = y + k * 0.42
            b.add_patch(Rectangle((0, yy - 0.17), M, 0.34, fc=col, ec=col, lw=0.8))
            b.add_patch(Rectangle((M, yy - 0.17), O, 0.34, fc="white", ec=col, lw=0.8))
            b.text(M + O + xmax * 0.012, yy, f"{int(M)} + {int(O)}", va="center", ha="left", fontsize=6.6, color=INK)
        yt.append(y + 0.21); yl.append("\n".join(textwrap.wrap(str(r.unit_label), 30)[:2])); y += 1.15
    y += 0.95
b.set_ylim(y - 0.8, -1.3); b.set_xlim(0, xmax * 1.22)
b.set_yticks(yt); b.set_yticklabels(yl, fontsize=7.2); b.tick_params(axis="y", length=0, pad=4)
b.set_xlabel("copies (inside matched clusters + outside)", fontsize=9)
for s in ("top", "right", "left"): b.spines[s].set_visible(False)
fig.text(0.47, 0.905, "B", fontsize=13, fontweight="bold", va="top"); fig.text(0.503, 0.902, "Three example units per pattern", fontsize=9.2, va="top")
fig.legend(handles=[Patch(fc=GAR, ec=GAR, label="$\\it{C.\\ gariepinus}$, inside matched clusters"), Patch(fc="white", ec=GAR, label="$\\it{C.\\ gariepinus}$, outside"),
                    Patch(fc=MAC, ec=MAC, label="$\\it{C.\\ macrocephalus}$, inside matched clusters"), Patch(fc="white", ec=MAC, label="$\\it{C.\\ macrocephalus}$, outside")],
           loc="upper left", bbox_to_anchor=(0.50, 0.185), frameon=False, fontsize=7.2, ncol=2, columnspacing=1.2, handlelength=1.3)
fig.text(0.012, 0.085, "Outside = dispersed copies and copies in clusters without a resolved counterpart.\nNo cluster is called absent in the other haplotype (no callable-absence evidence).\nPatterns are descriptive flags with proposed thresholds, not classes; no gain or loss is inferred.",
         fontsize=7.0, color=INK, va="top", linespacing=1.35)
fig.text(0.012, 0.004, "DRAFT, provisional: catalogue before the freeze; clusters by the 500-kb rule.", fontsize=7.0, color="#b03a2e", va="bottom")
base = os.path.join(OUT, f"FIGURE_GFC09_spatial_decomposition_DRAFT_{D}")
fig.savefig(base + ".pdf"); fig.savefig(base + f"_{DPI}dpi.png", dpi=DPI)
print("written", base, "| units", len(u), "| flags", n_by.to_dict(), "| shortlist rows", len(sel))

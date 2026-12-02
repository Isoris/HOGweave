"""Internal organisation of gene clusters on the cluster table of record (500-kb rule): drawn by the coordinator (Fable) from the
plot-ready tables of the L21 additions fix round (gfcarch 0.2.1). Usage: python -B -X utf8 fig_architecture_record_coordinator.py [dpi]
A  every cluster on the two descriptor axes (continuum), named loci written
B  how many clusters carry each descriptor flag, per haplotype (share of the clusters where the flag can be evaluated)
C  do the two haplotypes agree on a flag at matched clusters, against re-pairing within size classes (NEG-)
Descriptors are flags with PROPOSAL thresholds, not types; nothing here is of record (catalogue before the freeze)."""
import sys, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

DPI = int(sys.argv[1]) if len(sys.argv) > 1 else 200
HERE = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(HERE, "..", "RESULTS", "additions_fix_2026-12-01", "run_L24_gap500kb_record", "plot_ready")
OUT = os.path.join(HERE, "..", "RESULTS", "FIGURE_by_coordinator"); os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42, "axes.linewidth": 0.6})
INK, MID = "#222222", "#7a7a7a"; GAR, MAC = "#2f7ec2", "#e0452f"
rd = lambda n: pd.read_csv(os.path.join(R, n), sep="\t", comment="#", low_memory=False)
m = rd("PLOT_i_fingerprint_map.tsv"); fc = rd("PLOT_ii_flag_counts.tsv"); pa = rd("PLOT_iii_pair_agreement.tsv")
NAME = {"P1_homogeneous_tandem": "one sequence subgroup, same orientation", "P2_multi_variant_tandem": "several paralogous subgroups in one array", "P3_composite_periodic": "repeated composite unit",
        "P4_mixed_orientation": "mixed orientation", "P4s_strand_blocks_supported": "strand blocks", "P5_interrupted": "interrupted by other genes", "P6_internally_partitioned": "internal partitions", "P5u_interrupted_by_unrelated_genes": "interrupted by unrelated genes",
        "S1_regular": "regular spacing", "S4_sequence_partitioned": "sequence classes in separate parts", "S4c_class_change_point": "one class change point", "S6_nested": "separate duplicated blocks inside",
        "X1_multi_family_composite": "genes of another family inside", "X2_spacers_share_20mers": "spacers share exact 20-mers", "X3_one_long_step": "one long gap (500-kb rule joins two groups)"}
fig = plt.figure(figsize=(10, 9.0))
fig.text(0.012, 0.988, "How gene clusters are organised inside: a continuum described by flags", fontsize=11.5, fontweight="bold", va="top")
fig.text(0.012, 0.962, f"cluster table of record (500-kb rule, at least 3 members); {len(m)} clusters counted once ({int((m.hap == 'Gar').sum())} Gar, {int((m.hap == 'Mac').sum())} Mac); catalogue before the freeze: nothing of record",
         fontsize=7.9, va="top", color=MID)
# ---- A
ax = fig.add_axes([0.07, 0.52, 0.40, 0.39]); fig.text(0.012, 0.925, "A", fontsize=13, fontweight="bold")
mm = m[m.in_primary_model.astype(str).str.lower() == "true"] if "in_primary_model" in m else m
for hap, col in (("Gar", GAR), ("Mac", MAC)):
    x = mm[mm.hap == hap]; ax.scatter(x.axis1, x.axis2, s=4 + 1.6 * np.sqrt(x.n_members.clip(upper=200)) ** 2 / 4, color=col, alpha=0.45, lw=0, label=f"{hap} ({len(x)})")
nl = mm[mm.named_locus.notna() & ~mm.named_locus.astype(str).str.contains("(cluster", regex=False)]   # the largest cluster of each named locus only
nls = nl.sort_values(["named_locus", "hap"]).reset_index(drop=True)
for k, r in enumerate(nls.itertuples()):
    ax.scatter([r.axis1], [r.axis2], s=34, facecolor="none", edgecolor=INK, lw=0.9)
    ax.annotate(str(k + 1), (r.axis1, r.axis2), xytext=(4, 4), textcoords="offset points", fontsize=6.4, fontweight="bold", color=INK, bbox=dict(fc="white", ec="none", alpha=0.85, pad=0.3))
ax.text(0.985, 0.03, "named loci (largest cluster of each)\n" + "\n".join(f"{k + 1}  {r.named_locus} {r.hap}" for k, r in enumerate(nls.itertuples())), transform=ax.transAxes, ha="right", va="bottom", fontsize=5.9, linespacing=1.25,
        bbox=dict(fc="white", ec="#cfcfcf", lw=0.4, alpha=0.9, pad=2.5))
ax.set_xlabel("descriptor axis 1", fontsize=8); ax.set_ylabel("descriptor axis 2", fontsize=8); ax.legend(frameon=False, fontsize=7, loc="best", title="clusters in the model", title_fontsize=7)
ax.set_title("no separate groups: clusters spread along the axes", fontsize=8.4, loc="left")
for s in ("top", "right"): ax.spines[s].set_visible(False)
# ---- B
bx = fig.add_axes([0.70, 0.52, 0.28, 0.39]); fig.text(0.50, 0.925, "B", fontsize=13, fontweight="bold")
f3 = fc[fc.subset == fc.subset.iloc[0]]; flags = [f for f in NAME if f in set(f3.flag)]; out = []
for i, f in enumerate(flags):
    for hi, (hap, col) in enumerate((("Gar", GAR), ("Mac", MAC))):
        r = f3[(f3.flag == f) & (f3.hap == hap)]
        if not len(r): continue
        r = r.iloc[0]; ne = int(r.n_evaluable) if pd.notna(r.n_evaluable) else 0; nt = int(r.n_true) if pd.notna(r.n_true) else 0
        if ne == 0: bx.text(0.005, i + (hi - 0.5) * 0.36, "not testable", fontsize=5.4, va="center", color=MID); continue
        sh = nt / ne; bx.barh(i + (hi - 0.5) * 0.36, sh, 0.34, color=col); bx.text(sh + 0.008, i + (hi - 0.5) * 0.36, f"{nt}/{ne}", fontsize=5.3, va="center", color=MID)
        out.append(dict(panel="B", flag=f, hap=hap, n_true=nt, n_evaluable=ne))
bx.set_yticks(range(len(flags))); bx.set_yticklabels([NAME[f] for f in flags], fontsize=6.6); bx.invert_yaxis(); bx.set_xlim(0, 0.85); bx.set_xlabel("share of clusters where the flag can be evaluated", fontsize=7.4)
bx.set_title(f"flags per haplotype ({fc.subset.iloc[0]})", fontsize=8.4, loc="left"); bx.tick_params(axis="y", length=0)
for s in ("top", "right", "left"): bx.spines[s].set_visible(False)
# ---- C
cx = fig.add_axes([0.38, 0.075, 0.42, 0.36]); fig.text(0.012, 0.455, "C", fontsize=13, fontweight="bold")
p = pa[pa.state.astype(str) == "tested"].copy(); p = p[p.flag.isin(NAME)].sort_values("concordance", ascending=False).reset_index(drop=True)
for i, r in enumerate(p.itertuples()):
    ok = str(r.passes_bonferroni_size_stratified).lower() == "true"
    cx.plot([r.NEG_size_stratified_median, r.NEG_size_stratified_q95], [i, i], color="#b03a2e", lw=3, alpha=0.5, solid_capstyle="butt"); cx.plot(r.NEG_size_stratified_median, i, "|", color="#b03a2e", ms=7)
    cx.plot(r.concordance, i, "o", ms=5.5, mfc=INK if ok else "white", mec=INK); cx.text(1.005, i, f"both {int(r.both)}, one {int(r.only_cluster_a + r.only_cluster_b)}, neither {int(r.neither)}", fontsize=5.6, va="center", color=MID)
    out.append(dict(panel="C", flag=r.flag, hap="pairs", n_true=r.concordance, n_evaluable=r.n_pairs_evaluable))
cx.set_yticks(range(len(p))); cx.set_yticklabels([NAME[f] for f in p.flag], fontsize=6.8); cx.invert_yaxis(); cx.set_xlim(0.45, 1.0); cx.set_xlabel("share of matched Gar-Mac cluster pairs with the same flag state", fontsize=7.6)
cx.set_title(f"agreement between the haplotypes ({int(p.n_pairs.max())} matched pairs)", fontsize=8.4, loc="left"); cx.tick_params(axis="y", length=0)
for s in ("top", "right", "left"): cx.spines[s].set_visible(False)
cx.legend(handles=[Line2D([], [], marker="o", ls="", mfc=INK, mec=INK, ms=5.5, label="observed, above the NEG- after correction"), Line2D([], [], marker="o", ls="", mfc="white", mec=INK, ms=5.5, label="observed, not above"),
                   Line2D([], [], color="#b03a2e", lw=3, alpha=0.5, label="NEG- pairs re-made within size\nclasses (median to 95th percentile)")], frameon=False, fontsize=6.4, loc="lower left", bbox_to_anchor=(-0.90, -0.02))
fig.text(0.012, 0.012, "DRAFT. Thresholds of the flags are PROPOSAL. Withdrawn after verification and not shown as findings: subarrays (0 of 299 under the corrected test),\ndensity gradient (not testable at these sizes), "
         "transposable elements (library holds gene-family sequence).", fontsize=6.4, color="#b03a2e", va="bottom")
base = os.path.join(OUT, "FIGURE_cluster_architecture_record_DRAFT_2026-12-01"); fig.savefig(base + ".pdf"); fig.savefig(base + ".png", dpi=DPI); plt.close(fig)
pd.DataFrame(out).to_csv(base + "_VALUES_SHOWN.tsv", sep="\t", index=False); print("ok", len(mm), len(flags), len(p))

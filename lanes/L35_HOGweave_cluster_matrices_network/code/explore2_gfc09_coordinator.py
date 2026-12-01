"""Second exploration round (coordinator, Fable): copy universe, family size, keyword class, matched pairs, stage.
No arguments. Reads L35 GFC-09 tables + L27 family attributes. Writes RESULTS/EXPLORE_by_coordinator/ (pages 7-11)."""
import os, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
HERE = os.path.dirname(os.path.abspath(__file__)); D = "2026-12-01"
R = os.path.join(HERE, "..", "RESULTS", f"GFC09_{D}"); BIG = rf"D:\_WL_GFC_SD_closure_2026-11-29_data\L35_2026-12-01\GFC09_{D}"
OUT = os.path.join(HERE, "..", "RESULTS", "EXPLORE_by_coordinator")
rd = lambda p: pd.read_csv(p, sep="\t", comment="#", low_memory=False)
stt = rd(os.path.join(BIG, f"GFC09_legacy_category_by_state_long_{D}.tsv")); r1 = rd(os.path.join(R, f"GFC09_legacy_decomposition_R1_family_{D}.tsv"))
sc = rd(os.path.join(BIG, f"GFC09_plot_ready_scatter_by_resolution_{D}.tsv")); bars = rd(os.path.join(R, f"GFC09_plot_ready_paired_stacked_bars_{D}.tsv"))
plt.rcParams.update({"font.family": "Arial", "font.size": 8.5, "pdf.fonttype": 42, "axes.linewidth": 0.6})
INK, MID = "#222222", "#8a8a8a"; GAR, MAC = "#2f7ec2", "#e0452f"; rng = np.random.default_rng(20261202); B = 2000
STAMP = "EXPLORATION, provisional: catalogue before the freeze; 500-kb clusters; tree groups not from the run of record."
def page(t, s):
    f = plt.figure(figsize=(10, 7.2)); f.text(0.012, 0.985, t, fontsize=11.5, fontweight="bold", va="top"); f.text(0.012, 0.955, s, fontsize=8.6, va="top", color=MID)
    f.text(0.012, 0.008, STAMP, fontsize=6.8, color="#b03a2e", va="bottom"); return f
def clean(a):
    for s in ("top", "right"): a.spines[s].set_visible(False)
pages, log = [], []

# ---------- page 7: the same decomposition under four nested copy universes
LAD = [("annotated, not disrupted", ["intact", "orf_not_checked"]), ("+ disrupted\n(= annotated copies)", ["intact", "orf_not_checked", "disrupted"]),
       ("+ pseudogene records", ["intact", "orf_not_checked", "disrupted", "pseudogene_record"]), ("+ unannotated candidates\n(all recorded copies)", ["intact", "orf_not_checked", "disrupted", "pseudogene_record", "unannot_candidate"])]
rows = []; fam_tabs = {}
for lab, sts in LAD:
    w = stt[stt.state.isin(sts)].groupby(["family", "haplotype", "category"]).n_copies.sum().unstack(fill_value=0)
    for c in "MUDR":
        if c not in w.columns: w[c] = 0
    w["T"] = w[list("MUDR")].sum(axis=1); w["O"] = w["T"] - w["M"]
    g = w.xs("Gar", level="haplotype"); m = w.xs("Mac", level="haplotype").reindex(g.index).fillna(0)
    t = pd.DataFrame(dict(dT=g["T"] - m["T"], dM=g.M - m.M, dO=g.O - m.O, GT=g["T"], MT=m["T"], GM=g.M, MM=m.M)); fam_tabs[lab] = t
    def st(ix):
        q = t.loc[ix]; return (q.dM.abs().sum() / max(q.dM.abs().sum() + q.dO.abs().sum(), 1), (q.dT > 0).sum() / max((q.dT != 0).sum(), 1))
    obs = st(t.index); bs = np.array([st(rng.choice(t.index, len(t))) for _ in range(B)])
    per = (t.dM.abs() / (t.dM.abs() + t.dO.abs())).dropna()
    rows.append(dict(universe=lab.replace("\n", " "), Gar_T=int(t.GT.sum()), Mac_T=int(t.MT.sum()), Gar_M=int(t.GM.sum()), Mac_M=int(t.MM.sum()), more_Gar=int((t.dT > 0).sum()), equal=int((t.dT == 0).sum()), more_Mac=int((t.dT < 0).sum()),
                     share_Gar_among_unequal=obs[1], sg_lo=np.percentile(bs[:, 1], 2.5), sg_hi=np.percentile(bs[:, 1], 97.5), pooled_share_inside=obs[0], ps_lo=np.percentile(bs[:, 0], 2.5), ps_hi=np.percentile(bs[:, 0], 97.5),
                     median_family_share_inside=per.median(), opposite_signs=int((np.sign(t.dM) * np.sign(t.dO) < 0).sum())))
L = pd.DataFrame(rows); L.to_csv(os.path.join(OUT, f"EXPLORE_P7_copy_universe_ladder_{D}.tsv"), sep="\t", index=False)
fig = page("7  Does the answer depend on which copies are counted?", "legacy catalogue, 126 families; four nested copy universes, left to right")
x = np.arange(len(L)); xl = [l for l, _ in LAD]
a = fig.add_axes([0.07, 0.56, 0.38, 0.28]); a.plot(x, L.Gar_T, "o-", color=GAR, label="Gar, all copies"); a.plot(x, L.Mac_T, "o-", color=MAC, label="Mac, all copies")
a.plot(x, L.Gar_M, "s--", color=GAR, ms=4, label="Gar, in matched clusters"); a.plot(x, L.Mac_M, "s--", color=MAC, ms=4, label="Mac, in matched clusters")
for xi, g_, m_ in zip(x, L.Gar_T, L.Mac_T): a.text(xi, max(g_, m_) + 60, f"{g_:,} / {m_:,}", ha="center", fontsize=7)
a.set_xticks(x); a.set_xticklabels(xl, fontsize=6.8); clean(a); a.set_title("copies in the catalogue (Gar / Mac)", fontsize=9, loc="left"); a.legend(frameon=False, fontsize=6.8, loc="center right"); a.set_ylim(1800, L[["Gar_T", "Mac_T"]].values.max() + 250)
a = fig.add_axes([0.57, 0.56, 0.38, 0.28]); b = 0
for col, c, lab in (("more_Gar", GAR, "more copies in Gar"), ("equal", "#cfcfcf", "equal"), ("more_Mac", MAC, "more copies in Mac")):
    a.bar(x, L[col], bottom=b, color=c, edgecolor="white", width=0.7, label=lab)
    for xi, v, bb in zip(x, L[col], np.broadcast_to(b, len(x))): a.text(xi, bb + v / 2, str(int(v)), ha="center", va="center", fontsize=7.4, color="white" if col != "equal" else INK)
    b = b + L[col].values
a.set_xticks(x); a.set_xticklabels(xl, fontsize=6.8); clean(a); a.set_title("families by direction of the difference", fontsize=9, loc="left"); a.legend(frameon=False, fontsize=6.8, ncol=3, loc="upper center", bbox_to_anchor=(0.5, 1.0)); a.set_ylim(0, 150)
for j, (col, lo, hi, ttl, ref) in enumerate((("share_Gar_among_unequal", "sg_lo", "sg_hi", "among unequal families: share with more Gar copies", 0.5), ("pooled_share_inside", "ps_lo", "ps_hi", "share of differing copies inside matched clusters (pooled)", None))):
    a = fig.add_axes([0.07 + j * 0.50, 0.12, 0.38, 0.28]); a.errorbar(x, L[col], yerr=[L[col] - L[lo], L[hi] - L[col]], fmt="o-", color=INK, capsize=3, lw=1.1)
    for xi, v, l_, h_ in zip(x, L[col], L[lo], L[hi]): a.text(xi, h_ + 0.03, f"{v:.2f}", ha="center", fontsize=7.4)
    if ref: a.axhline(ref, color=MID, lw=0.7, ls="--")
    if j == 1: a.plot(x, L.median_family_share_inside, "D", mfc="white", mec=INK, ms=5); a.text(x[-1] + 0.12, L.median_family_share_inside.iloc[-1], "median\nfamily", fontsize=6.8, va="center")
    a.set_xticks(x); a.set_xticklabels(xl, fontsize=6.8); a.set_ylim(0, 1.08); a.set_xlim(-0.4, len(x) - 0.3); clean(a); a.set_title(ttl, fontsize=9, loc="left")
fig.text(0.012, 0.045, "Bars: 95 %, families resampled 2,000 times.", fontsize=7); pages.append(fig); log.append(("P7", L.round(3).to_string()))

# ---------- page 8: family size
t2 = fam_tabs[LAD[1][0]]; t4 = fam_tabs[LAD[3][0]]
fig = page("8  Do large families behave differently?", "one point per family; left and middle: annotated copies; right: all recorded copies")
for i, (t, yv, yl, ttl) in enumerate(((t2, t2.dT, "difference in copies, Gar minus Mac", "difference against family size (annotated)"), (t2, t2.GM / t2.GT.clip(lower=1), "fraction of Gar copies in matched clusters", "clustering against family size"), (t4, t4.dT, "difference in copies, Gar minus Mac", "difference against family size (all recorded copies)"))):
    a = fig.add_axes([0.07 + i * 0.32, 0.20, 0.25, 0.58]); sz = (t.GT + t.MT) / 2; a.plot(sz, yv, "o", ms=3.4, mfc=INK, mec="none", alpha=0.55); a.set_xscale("log"); clean(a)
    if i != 1: a.axhline(0, color=MID, lw=0.6); a.set_yscale("symlog", linthresh=5); a.set_yticks([-40, -10, -5, 0, 5, 10, 40]); a.set_yticklabels([-40, -10, -5, 0, 5, 10, 40], fontsize=7); a.minorticks_off(); a.set_xscale("log")
    rho = pd.Series(sz.values).corr(pd.Series(np.abs(yv.values) if i != 1 else yv.values), method="spearman")
    a.set_xlabel("mean copies per haplotype", fontsize=8); a.set_ylabel(yl, fontsize=8); a.set_title(ttl, fontsize=8.6, loc="left")
    a.text(0.03, 0.97, f"Spearman of size with {'|difference|' if i != 1 else 'fraction'}: {rho:.2f}", transform=a.transAxes, va="top", fontsize=7.2)
    log.append((f"P8 panel {i}", f"rho {rho:.3f}"))
rel = (t2.dT.abs() / ((t2.GT + t2.MT) / 2).clip(lower=1)); rel4 = (t4.dT.abs() / ((t4.GT + t4.MT) / 2).clip(lower=1))
fig.text(0.07, 0.10, f"relative difference |dT| / mean copies: annotated median {rel.median():.2f} (IQR {rel.quantile(.25):.2f}-{rel.quantile(.75):.2f}); all recorded copies median {rel4.median():.2f} (IQR {rel4.quantile(.25):.2f}-{rel4.quantile(.75):.2f}); families within two-fold: {(np.maximum(t2.GT, t2.MT) <= 2 * np.minimum(t2.GT, t2.MT).clip(lower=1)).sum()} of {len(t2)}", fontsize=7.6)
pages.append(fig); log.append(("P8 rel", f"annotated {rel.median():.3f} all {rel4.median():.3f}"))

# ---------- page 9: keyword class
att = None
try:
    att = pd.read_csv(r"F:\data\_WL_GFC_SD_closure_2026-11-29\L27_family_biological_attributes\RESULTS\FAMILY_ATTRIBUTES_2026-11-30.tsv", sep="\t", comment="#")
except Exception as e: log.append(("P9", f"attributes not read: {e}"))
fig = page("9  Does the biological class of a family matter?", "families grouped by the keyword category used in Fig. 3A (lane L27 attribute table); annotated copies")
if att is not None:
    key = lambda s: s.astype(str).str.lower().str.replace(r"[^a-z0-9]+", " ", regex=True).str.strip()
    att.columns = [str(c).strip().lstrip("\ufeff") for c in att.columns]
    FC = [c for c in att.columns if c.lower() == "family"][0]; KC = [c for c in att.columns if "fig3a_keyword" in c.lower()][0]
    a_ = att.assign(k=key(att[FC]), fig3A_keyword_category=att[KC])[["k", "fig3A_keyword_category"]].drop_duplicates("k")
    q = r1.assign(k=key(r1.unit_label)).merge(a_, on="k", how="left"); matched = int(q.fig3A_keyword_category.notna().sum())
    q["cls"] = q.fig3A_keyword_category.fillna("not matched to the table").astype(str).str.slice(0, 26)
    q.loc[q.cls.isin(["nan", "", "none", "-"]), "cls"] = "no keyword"
    order = q.groupby("cls").size().sort_values(ascending=False).index.tolist()
    T9 = []
    for j, (col, yl) in enumerate((("Gar_f_matched", "fraction of Gar copies in matched clusters"), ("dT", "difference in copies, Gar minus Mac"))):
        a = fig.add_axes([0.10 + j * 0.47, 0.26, 0.37, 0.56])
        for i, c in enumerate(order):
            v = q[q.cls == c][col].dropna().values
            a.plot(np.full(len(v), i) + rng.uniform(-0.18, 0.18, len(v)), v, "o", ms=3.2, mfc=INK, mec="none", alpha=0.5)
            if len(v): a.plot([i - 0.3, i + 0.3], [np.median(v)] * 2, color="#b03a2e", lw=1.6)
            if j == 0: T9.append(dict(keyword_class=c, families=len(v), median_f_matched_Gar=np.median(v) if len(v) else np.nan, median_dT=q[q.cls == c].dT.median(), families_more_Gar=int((q[q.cls == c].dT > 0).sum()), families_more_Mac=int((q[q.cls == c].dT < 0).sum())))
        a.set_xticks(range(len(order))); a.set_xticklabels([f"{c}\n({(q.cls == c).sum()})" for c in order], rotation=40, ha="right", fontsize=7); clean(a); a.set_ylabel(yl, fontsize=8)
        if j == 1: a.axhline(0, color=MID, lw=0.6); a.set_yscale("symlog", linthresh=5); a.set_yticks([-10, -5, 0, 5, 10, 40]); a.set_yticklabels([-10, -5, 0, 5, 10, 40], fontsize=7); a.minorticks_off()
    T9 = pd.DataFrame(T9); T9.to_csv(os.path.join(OUT, f"EXPLORE_P9_keyword_class_{D}.tsv"), sep="\t", index=False)
    fig.text(0.10, 0.06, f"red bar = median; {matched} of {len(q)} family units matched to the attribute table by name; classes with few families cannot be compared.", fontsize=7.4)
    log.append(("P9", T9.round(2).to_string()))
pages.append(fig)

# ---------- page 10: matched cluster pairs
p5 = sc[sc.universe.str.startswith("legacy") & (sc.resolution == "R5 matched component")].dropna(subset=["n_Gar", "n_Mac"]).copy()
p5["size"] = (p5.n_Gar + p5.n_Mac) / 2; p5["d"] = p5.n_Gar - p5.n_Mac; p5["rel"] = p5.d.abs() / p5["size"].clip(lower=1)
fig = page("10  Matched cluster pairs: how different are the two members of a pair?", f"{len(p5)} matched components of the legacy catalogue (annotated copies)")
a = fig.add_axes([0.07, 0.16, 0.36, 0.64]); a.axhline(0, color=MID, lw=0.6); a.plot(p5["size"], p5.d, "o", ms=3.6, mfc=INK, mec="none", alpha=0.5); a.set_xscale("log"); a.set_yscale("symlog", linthresh=5)
a.set_yticks([-10, -5, 0, 5, 10, 30]); a.set_yticklabels([-10, -5, 0, 5, 10, 30], fontsize=7); a.minorticks_off(); clean(a); a.set_xlabel("mean copies in the pair"); a.set_ylabel("copies in the Gar cluster minus copies in the Mac cluster")
bins = [(3, 5), (5, 10), (10, 20), (20, 1000)]; T10 = []
for lo_, hi_ in bins:
    e = p5[(p5["size"] >= lo_) & (p5["size"] < hi_)]
    T10.append(dict(size_class=f"{lo_} to {hi_ - 1}" if hi_ < 1000 else f"{lo_} or more", pairs=len(e), equal=int((e.d == 0).sum()), within_one_copy=int((e.d.abs() <= 1).sum()), median_abs_difference=e.d.abs().median(), median_relative_difference=e.rel.median(), more_Gar=int((e.d > 0).sum()), more_Mac=int((e.d < 0).sum())))
T10 = pd.DataFrame(T10); T10.to_csv(os.path.join(OUT, f"EXPLORE_P10_matched_pairs_by_size_{D}.tsv"), sep="\t", index=False)
top = p5.reindex(p5.d.abs().sort_values(ascending=False).index).head(10)
txt = "pairs by size (mean copies):\n" + "\n".join(f"  {r.size_class:>10}: {r.pairs:3d} pairs, equal {r.equal}, within one copy {r.within_one_copy}, median relative difference {r.median_relative_difference:.2f}" for r in T10.itertuples())
txt += "\n\nten most different pairs (Gar / Mac copies):\n" + "\n".join(f"  {str(r.unit_label)[:38]:<38} {int(r.n_Gar)} / {int(r.n_Mac)}" for r in top.itertuples())
fig.text(0.48, 0.80, txt, fontsize=7.6, va="top", family="DejaVu Sans Mono"); pages.append(fig); log.append(("P10", T10.round(2).to_string() + "\n" + top[["unit_label", "n_Gar", "n_Mac"]].to_string()))

# ---------- page 11: the two pilot families, annotated versus recovered stage
pb = bars[bars.universe.str.startswith("pilot")].copy(); pb["stage"] = np.where(pb.universe.str.contains("stage annotated"), "annotated", "recovered")
fig = page("11  The two pilot families: what copy recovery changes", "network catalogue, check-run groups; solid = in matched clusters, light = dispersed, hatched = in clusters with unresolved counterpart")
T11 = []
for i, fam in enumerate(sorted(pb.family.unique())[:2]):
    a = fig.add_axes([0.09 + i * 0.47, 0.20, 0.36, 0.60]); xx = 0; xt = []; xn = []
    for stg in ("annotated", "recovered"):
        for hap, col in (("Gar", GAR), ("Mac", MAC)):
            r = pb[(pb.family == fam) & (pb.stage == stg) & (pb.haplotype == hap)]
            if not len(r): continue
            r = r.iloc[0]; a.bar(xx, r.matched_M, color=col, width=0.8); a.bar(xx, r.D, bottom=r.matched_M, color=col, alpha=0.35, width=0.8); a.bar(xx, r.R, bottom=r.matched_M + r.D, color="white", edgecolor=col, hatch="////", width=0.8)
            a.text(xx, r["T"] + 5, f"{int(r['T'])}", ha="center", fontsize=7.6); a.text(xx, r.matched_M / 2, f"{int(r.matched_M)}", ha="center", va="center", fontsize=7.2, color="white")
            xt.append(xx); xn.append(f"{hap}\n{stg}"); xx += 1; T11.append(dict(family=fam, stage=stg, haplotype=hap, T=int(r["T"]), M=int(r.matched_M), D=int(r.D), R=int(r.R), f_matched=r.f_matched))
        xx += 0.5
    a.set_xticks(xt); a.set_xticklabels(xn, fontsize=7.4); clean(a); a.set_ylabel("copies"); a.set_title({"TRIM": "TRIM16-like and related", "CTL": "C-type lectin"}.get(fam, fam), fontsize=9.2, loc="left")
T11 = pd.DataFrame(T11); T11.to_csv(os.path.join(OUT, f"EXPLORE_P11_pilot_stage_{D}.tsv"), sep="\t", index=False); pages.append(fig); log.append(("P11", T11.to_string()))

with PdfPages(os.path.join(OUT, f"EXPLORE_round2_copy_number_dimensions_{D}.pdf")) as pdf:
    for i, f in enumerate(pages, 7):
        pdf.savefig(f); f.savefig(os.path.join(OUT, f"EXPLORE_page{i}_{D}.png"), dpi=140); plt.close(f)
out = "\n\n".join(f"== {k}\n{v}" for k, v in log); open(os.path.join(OUT, f"EXPLORE_round2_numbers_{D}.txt"), "w", encoding="utf-8").write(out); print(out)

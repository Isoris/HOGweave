"""Exploration gallery for the copy-number comparison (coordinator, Fable). One page per question.
Reads the L35 GFC-09 tables (RESULTS + D:) and the L09 per-fish cohort table. Writes RESULTS/EXPLORE_by_coordinator/.
Usage: python -B explore_gfc09_coordinator.py   (no arguments)"""
import os, sys, textwrap
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__)); D = "2026-12-01"
R = os.path.join(HERE, "..", "RESULTS", f"GFC09_{D}"); BIG = rf"D:\_WL_GFC_SD_closure_2026-11-29_data\L35_2026-12-01\GFC09_{D}"
OUT = os.path.join(HERE, "..", "RESULTS", "EXPLORE_by_coordinator"); os.makedirs(OUT, exist_ok=True)
rd = lambda p: pd.read_csv(p, sep="\t", comment="#", low_memory=False)
sc = rd(os.path.join(BIG, f"GFC09_plot_ready_scatter_by_resolution_{D}.tsv"))
r1 = rd(os.path.join(R, f"GFC09_legacy_decomposition_R1_family_{D}.tsv"))
r23 = rd(os.path.join(BIG, f"GFC09_legacy_decomposition_R2_R3_subfamily_{D}.tsv"))
stt = rd(os.path.join(BIG, f"GFC09_legacy_category_by_state_long_{D}.tsv"))
plt.rcParams.update({"font.family": "Arial", "font.size": 8.5, "pdf.fonttype": 42, "axes.linewidth": 0.6})
INK, MID = "#222222", "#8a8a8a"; GAR, MAC = "#2f7ec2", "#e0452f"
rng = np.random.default_rng(20261201); B = 2000
STAMP = "EXPLORATION, provisional: catalogue before the freeze; 500-kb clusters; tree groups not from the run of record."
log = []
def wilson(k, n, z=1.96):
    if n == 0: return (np.nan, np.nan)
    p = k / n; d = 1 + z * z / n; c = p + z * z / (2 * n); h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return ((c - h) / d, (c + h) / d)
def page(title, sub):
    fig = plt.figure(figsize=(10, 7.2))
    fig.text(0.012, 0.985, title, fontsize=11.5, fontweight="bold", va="top"); fig.text(0.012, 0.955, sub, fontsize=8.6, va="top", color=MID)
    fig.text(0.012, 0.008, STAMP, fontsize=6.8, color="#b03a2e", va="bottom"); return fig
def clean(a):
    for s in ("top", "right"): a.spines[s].set_visible(False)
pages = []
leg = sc[sc.universe.str.startswith("legacy")]; pil = sc[sc.universe.str.startswith("pilot")]

# ---------- page 1: at which resolution do the two haplotypes differ?
fig = page("1  At which level do the two haplotypes differ?", "each point = one unit of the level; grey line = equal; legacy catalogue, 126 families (tree groups: historical cut)")
res = [("R1 broad family", "family"), ("R2 orthogroup", "orthogroup"), ("R3 group at the Gar-Mac ancestor", "group at the Gar-Mac ancestor"), ("R5 matched component", "matched cluster pair")]
summ = []
for i, (rk, lab) in enumerate(res):
    d = leg[leg.resolution == rk].dropna(subset=["n_Gar", "n_Mac"])
    a = fig.add_axes([0.06 + i * 0.238, 0.50, 0.19, 0.36])
    jit = lambda v: v + rng.uniform(-0.18, 0.18, len(v)) if rk != "R1 broad family" else v
    a.plot(jit(d.n_Gar.values) + 0.5, jit(d.n_Mac.values) + 0.5, "o", ms=2.6, mfc=INK, mec="none", alpha=0.35)
    mx = max(d.n_Gar.max(), d.n_Mac.max()) * 1.3 + 1; a.plot([0.4, mx], [0.4, mx], color=MID, lw=0.7)
    a.set_xscale("log"); a.set_yscale("log"); a.set_xlim(0.4, mx); a.set_ylim(0.4, mx)
    tk = [t for t in (0, 1, 3, 10, 30, 100, 300) if t + 0.5 < mx]; a.set_xticks([t + 0.5 for t in tk]); a.set_yticks([t + 0.5 for t in tk])
    a.set_xticklabels(tk, fontsize=7); a.set_yticklabels(tk, fontsize=7); a.minorticks_off(); clean(a)
    a.set_title(lab, fontsize=9, loc="left"); a.set_xlabel("copies, Gar", fontsize=8, color=GAR)
    if i == 0: a.set_ylabel("copies, Mac", fontsize=8, color=MAC)
    n = len(d); eq = int((d.n_Gar == d.n_Mac).sum()); g = int((d.n_Gar > d.n_Mac).sum()); m = int((d.n_Gar < d.n_Mac).sum())
    one = int(((d.n_Gar == 0) | (d.n_Mac == 0)).sum())
    fam = d.family.values; fams = np.unique(fam); idx = {f: np.where(fam == f)[0] for f in fams}
    une = (d.n_Gar.values != d.n_Mac.values).astype(float); gm = (d.n_Gar.values > d.n_Mac.values).astype(float); ne = une.copy()
    bs_u, bs_g = [], []
    for _ in range(B):
        pick = np.concatenate([idx[f] for f in rng.choice(fams, len(fams))])
        bs_u.append(une[pick].mean()); bs_g.append(gm[pick].sum() / max(une[pick].sum(), 1))
    summ.append(dict(level=lab, n=n, equal=eq, more_Gar=g, more_Mac=m, in_one_haplotype_only=one, share_unequal=une.mean(),
                     unequal_lo=np.percentile(bs_u, 2.5), unequal_hi=np.percentile(bs_u, 97.5), share_Gar_among_unequal=g / max(g + m, 1),
                     gar_lo=np.percentile(bs_g, 2.5), gar_hi=np.percentile(bs_g, 97.5)))
    a.text(0.03, 0.97, f"{n} units\nequal {eq}\nmore Gar {g}\nmore Mac {m}\nin one haplotype only {one}", transform=a.transAxes, va="top", fontsize=6.9)
S = pd.DataFrame(summ); S.to_csv(os.path.join(OUT, f"EXPLORE_P1_resolution_summary_{D}.tsv"), sep="\t", index=False)
for j, (col, lo, hi, ttl, ref) in enumerate((("share_unequal", "unequal_lo", "unequal_hi", "share of units with unequal copy number", None),
                                             ("share_Gar_among_unequal", "gar_lo", "gar_hi", "among unequal units: share with more Gar copies", 0.5))):
    a = fig.add_axes([0.17 + j * 0.43, 0.10, 0.24, 0.26]); y = np.arange(len(S))[::-1]
    a.errorbar(S[col], y, xerr=[S[col] - S[lo], S[hi] - S[col]], fmt="o", ms=5, color=INK, lw=1.1, capsize=2.5)
    for yy, v, l, h in zip(y, S[col], S[lo], S[hi]): a.text(1.02, yy, f"{v:.2f} ({l:.2f} to {h:.2f})", va="center", fontsize=7.2, transform=a.get_yaxis_transform())
    if ref is not None: a.axvline(ref, color=MID, lw=0.7, ls="--")
    a.set_yticks(y); a.set_yticklabels(S.level if j == 0 else [""] * len(S), fontsize=7.6); a.set_xlim(0, 1); a.set_ylim(-0.6, len(S) - 0.4); clean(a)
    a.set_title(ttl, fontsize=8.8, loc="left"); a.tick_params(labelsize=7)
fig.text(0.012, 0.045, "Intervals: 95 % from resampling whole families 2,000 times (units of one family are not independent). They describe spread across families, not measurement error.", fontsize=7, color=INK)
pages.append(fig); log.append(("P1", S.round(3).to_string()))

# ---------- page 2: groups (HOG level) in the two pilot families
fig = page("2  Tree groups in TRIM and C-type lectin: copies per group in each haplotype", "check-run groups at the Gar-Mac ancestor, recovered stage; circle area = number of groups at that position")
p3 = pil[(pil.resolution == "R3 group at the Gar-Mac ancestor") & (pil.stage == "recovered")]
t2 = []; NAMES = {"TRIM": "TRIM16-like and related", "CTL": "C-type lectin"}
for i, famkey in enumerate(sorted(p3.family.unique())[:2]):
    d = p3[p3.family == famkey]
    for k, (kind, col, lab) in enumerate((("group (hog / singleton)", INK, "group"), ("residual group (may hold > 1 ancestral gene)", "#d1730a", "residual group: may hold more than one ancestral gene"))):
        a = fig.add_axes([0.07 + i * 0.49, 0.53 - k * 0.44, 0.36, 0.33]); e = d[d.unit_kind == kind]
        c = e.groupby(["n_Gar", "n_Mac"]).size().reset_index(name="n")
        mx = max(3, int(max(e.n_Gar.max(), e.n_Mac.max())) if len(e) else 3) + 1
        a.plot([-0.5, mx], [-0.5, mx], color=MID, lw=0.7)
        a.scatter(c.n_Gar, c.n_Mac, s=18 + 26 * np.sqrt(c.n) * 3, color=col, alpha=0.75, lw=0)
        for _, r in c.iterrows(): a.text(r.n_Gar, r.n_Mac, str(int(r.n)), ha="center", va="center", fontsize=6.5, color="white")
        lim = min(mx, 12) if kind.startswith("group") else mx
        a.set_xlim(-0.6, lim); a.set_ylim(-0.6, lim); clean(a); a.tick_params(labelsize=7)
        a.set_xlabel("copies, Gar", fontsize=8, color=GAR); a.set_ylabel("copies, Mac", fontsize=8, color=MAC)
        n = len(e); eq = int((e.n_Gar == e.n_Mac).sum()); g0 = int((e.n_Mac == 0).sum()); m0 = int((e.n_Gar == 0).sum())
        a.set_title(f"{NAMES.get(famkey, famkey)}: {lab}", fontsize=8.4, loc="left")
        a.text(0.98, 0.98, f"{n} groups; equal {eq}\nseen only in Gar {g0}; only in Mac {m0}\n(none of these is free of unresolved candidates)" if kind.startswith("group") else f"{n} residual groups", transform=a.transAxes, ha="right", va="top", fontsize=6.9)
        t2.append(dict(family=famkey, kind=lab, groups=n, equal=eq, only_Gar=g0, only_Mac=m0, more_Gar=int((e.n_Gar > e.n_Mac).sum()), more_Mac=int((e.n_Gar < e.n_Mac).sum())))
T2 = pd.DataFrame(t2); T2.to_csv(os.path.join(OUT, f"EXPLORE_P2_pilot_groups_{D}.tsv"), sep="\t", index=False); pages.append(fig); log.append(("P2", T2.to_string()))

# ---------- page 3: fraction of copies in matched clusters per family, with intervals; catalogue-wide shares with bootstrap
fig = page("3  How much of each family sits in matched clusters, and where the differences are", "legacy catalogue, annotated copies; left: families with at least 20 copies in both haplotypes, 95 % Wilson intervals on copies")
a = fig.add_axes([0.07, 0.12, 0.40, 0.72]); d = r1[(r1.Gar_T >= 20) & (r1.Mac_T >= 20)].copy()
for _, r in d.iterrows():
    gl, gh = wilson(r.Gar_M, r.Gar_T); ml, mh = wilson(r.Mac_M, r.Mac_T)
    a.plot([gl, gh], [r.Mac_f_matched] * 2, color=GAR, lw=0.7, alpha=0.6); a.plot([r.Gar_f_matched] * 2, [ml, mh], color=MAC, lw=0.7, alpha=0.6)
a.plot(d.Gar_f_matched, d.Mac_f_matched, "o", ms=3.6, mfc=INK, mec="white", mew=0.4); a.plot([0, 1], [0, 1], color=MID, lw=0.7)
dd = d.assign(gap=(d.Gar_f_matched - d.Mac_f_matched).abs()).sort_values("gap", ascending=False).head(5)
for _, r in dd.iterrows(): a.annotate(str(r.unit_label)[:26], (r.Gar_f_matched, r.Mac_f_matched), xytext=(5, 4), textcoords="offset points", fontsize=6.8)
a.set_xlim(-0.03, 1.03); a.set_ylim(-0.03, 1.03); clean(a); a.set_xlabel("fraction of Gar copies in matched clusters", color=GAR); a.set_ylabel("fraction of Mac copies in matched clusters", color=MAC)
a.set_title(f"{len(d)} families", fontsize=9, loc="left")
fams = r1.index.values
def stats(ix):
    q = r1.loc[ix]; return (q.dM.abs().sum() / (q.dM.abs().sum() + q.dO.abs().sum()), q.dM.sum() / q.dT.sum() if q.dT.sum() else np.nan,
                            q.Gar_M.sum() / q.Gar_T.sum(), q.Mac_M.sum() / q.Mac_T.sum(), (np.sign(q.dM) * np.sign(q.dO) < 0).mean())
obs = stats(fams); bs = np.array([stats(rng.choice(fams, len(fams))) for _ in range(B)])
labs = ["share of the absolute difference that is\ninside matched clusters", "net difference inside matched clusters\nover the net total difference", "fraction of Gar copies in matched clusters", "fraction of Mac copies in matched clusters", "share of families with opposite signs\ninside and outside"]
a = fig.add_axes([0.70, 0.30, 0.25, 0.54]); y = np.arange(5)[::-1]; lo = np.nanpercentile(bs, 2.5, axis=0); hi = np.nanpercentile(bs, 97.5, axis=0)
a.errorbar(obs, y, xerr=[np.array(obs) - lo, hi - np.array(obs)], fmt="o", color=INK, ms=5, lw=1.1, capsize=2.5)
for yy, v, l, h in zip(y, obs, lo, hi): a.text(v, yy + 0.22, f"{v:.2f} ({l:.2f} to {h:.2f})", ha="center", fontsize=7.2)
a.set_yticks(y); a.set_yticklabels(labs, fontsize=7.4); a.set_xlim(0, 1.25); a.set_ylim(-0.6, 4.7); clean(a); a.set_title("Catalogue-wide, 126 families", fontsize=9, loc="left")
fig.text(0.54, 0.20, "Intervals: 95 %, families resampled 2,000 times.\nThe copy counts come from one assembly per haplotype:\nthe intervals show how much the summary depends on\nwhich families are in the catalogue.", fontsize=7.2, va="top")
T3 = pd.DataFrame(dict(quantity=[l.replace("\n", " ") for l in labs], value=obs, lo95=lo, hi95=hi)); T3.to_csv(os.path.join(OUT, f"EXPLORE_P3_catalogue_shares_bootstrap_{D}.tsv"), sep="\t", index=False)
pages.append(fig); log.append(("P3", T3.round(3).to_string()))

# ---------- page 4: the same inside / outside view at orthogroup and group level
fig = page("4  Inside versus outside matched clusters, one level down", "difference Gar minus Mac per unit; legacy catalogue; axes compressed beyond 5 copies; diagonal = equal totals")
T4 = []
for i, (lv, lab) in enumerate((("R1", "family"), ("R2 orthogroup (proxy of the W34 table)", "orthogroup"), ("R3 group (HISTORICAL build-1 ML tree cut at N12)", "tree group (historical cut)"))):
    d = r1 if lv == "R1" else r23[(r23.level == lv) & (r23.unit_kind != "residual_class")]
    a = fig.add_axes([0.07 + i * 0.315, 0.20, 0.25, 0.60]); lim = 60
    a.axhline(0, color=MID, lw=0.6); a.axvline(0, color=MID, lw=0.6); xs = np.linspace(-lim, lim, 300); a.plot(xs, -xs, color=MID, lw=0.6, ls=":")
    c = d.groupby(["dM", "dO"]).size().reset_index(name="n")
    a.scatter(c.dM, c.dO, s=6 + 5 * np.sqrt(c.n), color=INK, alpha=0.55, lw=0)
    a.set_xscale("symlog", linthresh=5); a.set_yscale("symlog", linthresh=5); a.set_xlim(-lim, lim); a.set_ylim(-lim, lim)
    TK = [-40, -10, -5, 0, 5, 10, 40]; a.set_xticks(TK); a.set_yticks(TK); a.set_xticklabels(TK, fontsize=7); a.set_yticklabels(TK if i == 0 else [], fontsize=7); a.minorticks_off(); clean(a)
    n = len(d); nz = int(((d.dM != 0) | (d.dO != 0)).sum()); opp = int((np.sign(d.dM) * np.sign(d.dO) < 0).sum()); ins = int(((d.dM != 0) & (d.dO == 0)).sum()); out = int(((d.dM == 0) & (d.dO != 0)).sum())
    a.set_title(f"{lab}: {n} units", fontsize=9, loc="left"); a.set_xlabel("difference inside matched clusters", fontsize=8)
    if i == 0: a.set_ylabel("difference outside matched clusters", fontsize=8)
    a.text(0.03, 0.03, f"any difference {nz}\nonly inside {ins}\nonly outside {out}\nopposite signs {opp}", transform=a.transAxes, fontsize=7, va="bottom")
    T4.append(dict(level=lab, units=n, any_difference=nz, only_inside=ins, only_outside=out, opposite_signs=opp, both_zero=n - nz))
T4 = pd.DataFrame(T4); T4.to_csv(os.path.join(OUT, f"EXPLORE_P4_inside_outside_by_level_{D}.tsv"), sep="\t", index=False); pages.append(fig); log.append(("P4", T4.to_string()))

# ---------- page 5: integrity classes inside each category
fig = page("5  What kind of copies sit where", "legacy catalogue, all 126 families summed; copy state as recorded in the catalogue")
STATES = [("intact", "#3b3b3b"), ("disrupted", "#b9770e"), ("pseudogene_record", "#7b3fa0"), ("unannot_candidate", "#1b8a6b"), ("orf_not_checked", "#bdbdbd")]
CATS = [("M", "in matched clusters"), ("D", "dispersed"), ("R", "in clusters,\ncounterpart unresolved")]
w = stt.groupby(["haplotype", "category", "state"]).n_copies.sum().unstack(fill_value=0)
a = fig.add_axes([0.10, 0.14, 0.52, 0.68]); xp = []; xl = []; x = 0; T5 = []
for cat, cl in CATS:
    for hap, col in (("Gar", GAR), ("Mac", MAC)):
        b = 0
        for s, c in STATES:
            v = float(w.loc[(hap, cat), s]) if (hap, cat) in w.index and s in w.columns else 0
            a.bar(x, v, bottom=b, color=c, edgecolor="white", lw=0.5, width=0.8); b += v; T5.append(dict(haplotype=hap, category=cat, state=s, copies=int(v)))
        a.text(x, b + 25, f"{int(b):,}", ha="center", fontsize=7.2); a.text(x, -0.035, hap, ha="center", va="top", fontsize=8, color=col, transform=a.get_xaxis_transform()); x += 1
    xp.append(x - 1.5); xl.append(cl); x += 0.6
a.set_xticks(xp); a.set_xticklabels(xl, fontsize=8.2); a.tick_params(axis="x", length=0, pad=16); clean(a); a.set_ylabel("copies")
fig.legend(handles=[Patch(fc=c, label=s.replace("_", " ").replace("unannot", "unannotated")) for s, c in STATES], loc="upper left", bbox_to_anchor=(0.66, 0.80), frameon=False, fontsize=8, title="copy state", alignment="left")
T5 = pd.DataFrame(T5); T5.to_csv(os.path.join(OUT, f"EXPLORE_P5_states_by_category_{D}.tsv"), sep="\t", index=False)
sh = T5.pivot_table(index=["category", "haplotype"], columns="state", values="copies", aggfunc="sum"); sh = (sh.T / sh.sum(axis=1)).T.round(3)
fig.text(0.66, 0.50, "share of non-intact copies\n" + "\n".join(f"{c} {h}: {1 - sh.loc[(c, h), 'intact']:.2f}" for c, _ in CATS for h in ("Gar", "Mac")), fontsize=8, va="top")
pages.append(fig); log.append(("P5", sh.to_string()))

# ---------- page 6: population spread beside the assembly counts (cohort k-mer estimates, not of record)
pf = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L09_nucleotide_kmer_engine\RESULTS\PERFISH_cohort_CC_genotype_estimates_2026-12-01.tsv"
fig = page("6  Spread among 30 broodstock fish beside the two assembly counts", "k-mer copy equivalents of Gar sequence per fish (not of record: control gates open); squares = annotated copies in the assembly")
ASM = {"TAAR": (154, 152), "CaSR_like": (90, 93), "C_type_lectin": (64, 61), "TRIM16_like": (45, 41), "histone_H2B_like": (8, 42), "hatching_enzyme_2_like": (7, 10), "aerolysin_like": (3, 10)}
T6 = []
if os.path.exists(pf):
    q = rd(pf); a = fig.add_axes([0.26, 0.14, 0.62, 0.68]); y = 0; yt = []; yl = []
    for famkey, (ga, ma) in ASM.items():
        cols = [c for c in q.columns if c.startswith("est_") and c.endswith("|Gar_words") and famkey.split("_like")[0].lower()[:6] in c.lower()]
        if not cols: log.append(("P6 missing", famkey)); continue
        v = pd.to_numeric(q[cols[0]], errors="coerce").dropna().values
        a.plot(v, np.full(len(v), y) + rng.uniform(-0.16, 0.16, len(v)), "o", ms=3.2, mfc=MID, mec="none", alpha=0.75)
        med, q1, q3 = np.median(v), np.percentile(v, 25), np.percentile(v, 75)
        a.plot([q1, q3], [y, y], color=INK, lw=2.2); a.plot([v.min(), v.max()], [y, y], color=INK, lw=0.8); a.plot(med, y, "|", ms=13, mew=1.6, color=INK)
        a.plot(ga, y + 0.33, "s", ms=6, mfc=GAR, mec="white"); a.plot(ma, y - 0.33, "s", ms=6, mfc=MAC, mec="white")
        yt.append(y); yl.append(famkey.replace("_", " ").replace("C type", "C-type")); y += 1
        T6.append(dict(family=famkey, column=cols[0], n_fish=len(v), median=med, q1=q1, q3=q3, min=v.min(), max=v.max(), assembly_Gar=ga, assembly_Mac=ma))
    a.set_xscale("log"); a.set_yticks(yt); a.set_yticklabels(yl, fontsize=8.4); a.set_ylim(y - 0.4, -0.7); clean(a); a.set_xlabel("copies (assembly) or copy equivalents (fish), log scale")
    fig.legend(handles=[Line2D([], [], marker="s", ls="", mfc=GAR, mec="white", ms=7, label="Gar assembly, annotated copies"), Line2D([], [], marker="s", ls="", mfc=MAC, mec="white", ms=7, label="Mac assembly, annotated copies"),
                        Line2D([], [], marker="o", ls="", mfc=MID, mec="none", ms=5, label="one fish"), Line2D([], [], color=INK, lw=2.2, label="interquartile range; thin line = range; tick = median")],
               loc="upper left", bbox_to_anchor=(0.26, 0.905), frameon=False, fontsize=7.6, ncol=2)
T6 = pd.DataFrame(T6); T6.to_csv(os.path.join(OUT, f"EXPLORE_P6_population_spread_{D}.tsv"), sep="\t", index=False); pages.append(fig); log.append(("P6", T6.round(2).to_string()))

with PdfPages(os.path.join(OUT, f"EXPLORE_copy_number_dimensions_{D}.pdf")) as pdf:
    for i, f in enumerate(pages, 1):
        pdf.savefig(f); f.savefig(os.path.join(OUT, f"EXPLORE_page{i}_{D}.png"), dpi=140); plt.close(f)
open(os.path.join(OUT, f"EXPLORE_numbers_{D}.txt"), "w", encoding="utf-8").write("\n\n".join(f"== {k}\n{v}" for k, v in log))
print("\n\n".join(f"== {k}\n{v}" for k, v in log))

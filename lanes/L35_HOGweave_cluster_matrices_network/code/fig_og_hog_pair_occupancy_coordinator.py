"""FP02 + FP04 of the L45 figure plan, drawn by the coordinator (Fable) from the L35 tables.
Usage: python -B -X utf8 fig_og_hog_pair_occupancy_coordinator.py [run_folder_name] [dpi]
FP02: cluster x orthogroup matrix beside cluster x tree-group matrix, SAME cluster rows; tree-group columns sit under their orthogroup.
FP04: how many cluster loci one group occupies (orthogroup level and tree-group level), with the groups that span most clusters named.
Reads tables only; every page stamped with the run label."""
import sys, os, glob
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle, Patch

BASE = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L35_2026-12-01"
RUN = sys.argv[1] if len(sys.argv) > 1 else "CHECK_L14_CHECK_T1_17taxa_2026-12-01"
DPI = int(sys.argv[2]) if len(sys.argv) > 2 else 200
# L84 (2026-12-02), author rule of 2 Dec: with the environment variable L84_LABELLED=1 every column of the two matrices gets a number and the figure
# a numbered key (orthogroups; tree groups with the number of their orthogroup), the occupancy panels each get their own key, the files are
# written with the suffix _labelled and no table is rewritten. Without the variable nothing changes (original in .before_L84).
LAB = os.environ.get("L84_LABELLED") == "1"; SFX = "_labelled" if LAB else ""; KCOLS = 6; KROW = 0.098
VIEW, STAGE = "inclusive_gap500kb_min3", "recovered"
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "..", "RESULTS", "FIGURE_by_coordinator", f"matrices_network_{RUN}")
os.makedirs(OUT, exist_ok=True)
OF_RECORD = RUN.upper().startswith("RECORD")
STAMP = ("groups from the run of record " if OF_RECORD else "DRAFT: groups from a check run, not of record; ") + f"run {RUN}; clusters by the 500-kb rule, at least 3 copies; recovered copies"
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42, "axes.linewidth": 0.6})
INK, MID = "#222222", "#8a8a8a"; GAR, MAC = "#2f7ec2", "#e0452f"
C_OG = LinearSegmentedColormap.from_list("o", ["#e3dcf2", "#7b5fb5", "#3a2468"])
C_GRP = LinearSegmentedColormap.from_list("g", ["#d6ebe7", "#2a9d8f", "#0f4f48"]); C_RES = LinearSegmentedColormap.from_list("r", ["#f8dfc0", "#d1730a", "#7a3f00"])
NAMES = {"TRIM": "TRIM16-like and related", "CTL": "C-type lectin"}
META = ["row", "hap", "chrom", "start", "end", "locus_kind", "component", "r5_state"]
TAIL = ["OG_only_HOG_unresolved", "pending", "tree_ineligible", "unassigned_OG", "n_unresolved", "n_loci_in_row", "all_eligible_copies"]
rd = lambda p: pd.read_csv(p, sep="\t", comment="#", low_memory=False)
def one(pattern):
    f = sorted(glob.glob(pattern)); assert f, pattern; return f[0]
def loc_label(hap, chrom, start): return f"{hap} {str(chrom).split('_')[-1]}:{float(start) / 1e6:.2f} Mb"
def order_rows(w):
    cl = w[w.locus_kind == "cluster"].copy()
    cl["comp"] = cl.component.fillna("none"); first = cl[cl.hap == "Gar"].groupby("comp").agg(ch=("chrom", "min"), st=("start", "min"))
    cl["ord_c"] = cl.comp.map(lambda c: (str(first.ch.get(c, "zz")), float(first.st.get(c, 9e12))))
    cl["unres"] = (cl.r5_state != "matched").astype(int)
    return cl.sort_values(["unres", "ord_c", "comp", "hap", "chrom", "start"]).reset_index(drop=True)
def draw(a, M, cmaps, nr):
    for i in range(nr):
        for j in range(M.shape[1]):
            v = M[i, j]
            if v > 0:
                a.add_patch(Rectangle((j, i), 1, 1, fc=cmaps[j](min(v, 8) / 8), ec="white", lw=0.3))
                if v >= 2: a.text(j + 0.5, i + 0.52, str(int(v)), ha="center", va="center", fontsize=4.4, color="white" if v >= 4 else INK)
    for i in range(nr + 1): a.axhline(i, color="#f0f0f0", lw=0.3, zorder=0)
    a.set_xlim(0, M.shape[1]); a.set_ylim(nr, 0); a.set_xticks([])
    for s in a.spines.values(): s.set_visible(False)

audit = []
for fam in ("TRIM", "CTL"):
    d = os.path.join(BASE, RUN, fam)
    if not os.path.isdir(d): print("missing", d); continue
    wo = rd(one(os.path.join(d, "wide", f"cluster_x_OG_wide_{fam}_{VIEW}_{STAGE}*"))); wh = rd(one(os.path.join(d, "wide", f"cluster_x_HOG_N12_wide_{fam}_{VIEW}_{STAGE}*")))
    occ = rd(one(os.path.join(d, f"group_locus_occupancy_{fam}*"))); occ = occ[(occ["view"] == VIEW) & (occ.stage == STAGE)]
    mem = rd(one(os.path.join(d, f"locus_membership_{fam}*"))); mem = mem[mem["view"] == VIEW]
    kind = dict(occ[occ.level == "HOG"].drop_duplicates("group")[["group", "group_kind"]].values)
    par = mem.dropna(subset=["HOG", "OG"]).groupby("HOG").OG.agg(lambda s: s.value_counts().index[0]).to_dict()
    npar = mem.dropna(subset=["HOG", "OG"]).groupby("HOG").OG.nunique().to_dict()
    co, ch = order_rows(wo), order_rows(wh)
    assert list(co.row) == list(ch.row), "row order differs between the OG and the group table"
    nr = len(co)
    ogc = [c for c in wo.columns if c not in META + TAIL]; MO = co[ogc].fillna(0).values.astype(float); k = MO.sum(0) > 0; ogc = [c for c, x in zip(ogc, k) if x]; MO = MO[:, k]
    fr = np.array([np.argmax(MO[:, j] > 0) for j in range(MO.shape[1])]); o = np.lexsort((-MO.sum(0), fr)); ogc = [ogc[j] for j in o]; MO = MO[:, o]
    hgc = [c for c in wh.columns if c not in META + TAIL]; MH = ch[hgc].fillna(0).values.astype(float); k = MH.sum(0) > 0; hgc = [c for c, x in zip(hgc, k) if x]; MH = MH[:, k]
    ogpos = {g: i for i, g in enumerate(ogc)}
    key = [(ogpos.get(par.get(g), 10 ** 6), int(np.argmax(MH[:, j] > 0)), -MH[:, j].sum()) for j, g in enumerate(hgc)]
    o = sorted(range(len(hgc)), key=lambda j: key[j]); hgc = [hgc[j] for j in o]; MH = MH[:, o]
    isres = np.array([str(kind.get(g, "")) == "residual" for g in hgc]); hpar = [par.get(g) for g in hgc]
    # ---------------- FP02: paired matrices
    no, nh = len(ogc), len(hgc); KH = ((int(np.ceil(no / KCOLS)) + int(np.ceil(nh / KCOLS))) * KROW + 0.85) if LAB else 0.0; NUMH = 0.17 if LAB else 0.0
    H = max(5.4, 0.19 * nr + 3.0) + KH + NUMH; fig = plt.figure(figsize=(10, H))
    fig.text(0.012, 1 - 0.18 / H, f"{NAMES.get(fam, fam)}: the same clusters read by orthogroup and by tree group", fontsize=11.5, fontweight="bold", va="top")
    fig.text(0.012, 1 - 0.46 / H, "rows = cluster loci (same order in both matrices); left columns = orthogroups; right columns = tree groups at the ancestor of the two species,\nplaced under their orthogroup (alternating bands); number = copies; an empty row = copies with no orthogroup or no tree group yet",
             fontsize=8, va="top", color=MID)
    top = 1 - (1.45 + NUMH) / H; bot = (0.95 + KH) / H; L0 = 0.20; W = 0.785; gap = 0.018; wO = (W - gap) * no / (no + nh); wH = (W - gap) - wO
    a = fig.add_axes([L0, bot, wO, top - bot]); draw(a, MO, [C_OG] * no, nr)
    a.set_yticks(np.arange(nr) + 0.5); a.set_yticklabels([f"{loc_label(r.hap, r.chrom, r.start)}  ({int(r.all_eligible_copies)})" for r in co.itertuples()], fontsize=6.4)
    for t, h in zip(a.get_yticklabels(), co.hap): t.set_color(GAR if h == "Gar" else MAC)
    a.tick_params(axis="y", length=0, pad=2)
    b = fig.add_axes([L0 + wO + gap, bot, wH, top - bot]); draw(b, MH, [C_RES if r else C_GRP for r in isres], nr); b.set_yticks([])
    # bands of the parent orthogroup above the group matrix and on the orthogroup matrix
    hb = fig.add_axes([L0 + wO + gap, top + 0.004, wH, 0.12 / H]); hb.set_xlim(0, nh); hb.set_ylim(0, 1); hb.axis("off")
    ho = fig.add_axes([L0, top + 0.004, wO, 0.12 / H]); ho.set_xlim(0, no); ho.set_ylim(0, 1); ho.axis("off")
    shade = {g: ("#7b5fb5" if i % 2 == 0 else "#c9bde6") for i, g in enumerate(ogc)}
    for j, g in enumerate(ogc): ho.add_patch(Rectangle((j, 0), 1, 1, fc=shade[g], ec="white", lw=0.2))
    for j, p in enumerate(hpar): hb.add_patch(Rectangle((j, 0), 1, 1, fc=shade.get(p, "#dddddd"), ec="none"))
    i = 0
    while i < nr:
        j = i
        while j + 1 < nr and co.comp[j + 1] == co.comp[i] and co.unres[j + 1] == co.unres[i]: j += 1
        a.axhline(j + 1, color=MID, lw=0.5); b.axhline(j + 1, color=MID, lw=0.5); i = j + 1
    nsplit = pd.Series([p for p in hpar if p in ogpos]).value_counts(); nmulti = int((nsplit > 1).sum())
    if LAB:
        for (x0_, w_, n_, cols_) in ((L0, wO, no, ["#3a2468"] * no), (L0 + wO + gap, wH, nh, ["#a85a00" if r_ else "#0f4f48" for r_ in isres])):
            nm = fig.add_axes([x0_, top + 0.004 + 0.12 / H, w_, NUMH / H]); nm.set_xlim(0, n_); nm.set_ylim(0, 1); nm.axis("off"); cfs = min(5.2, 0.82 * w_ * 10 * 72 / n_)
            for j in range(n_): nm.text(j + 0.5, 0.06, str(j + 1), rotation=90, ha="center", va="bottom", fontsize=cfs, color=cols_[j])
        ro, rh = int(np.ceil(no / KCOLS)), int(np.ceil(nh / KCOLS)); ky = (0.30 + KH - 0.20) / H
        fig.text(0.012, ky, f"Key to the {no} orthogroup columns (left matrix)", fontsize=7.0, fontweight="bold", va="bottom", color="#3a2468")
        for k, g in enumerate(ogc): fig.text(0.012 + (k // ro) * (0.976 / KCOLS), ky - (0.03 + (k % ro + 1) * KROW) / H, f"{k + 1}  {g}", fontsize=6.0, va="bottom", color=INK)
        ky2 = ky - (0.40 + ro * KROW) / H
        fig.text(0.012, ky2, f"Key to the {nh} tree-group columns (right matrix; in brackets = number of its orthogroup in the left matrix; orange = residual group)", fontsize=7.0, fontweight="bold", va="bottom", color="#0f4f48")
        for k, g in enumerate(hgc):
            fig.text(0.012 + (k // rh) * (0.976 / KCOLS), ky2 - (0.03 + (k % rh + 1) * KROW) / H, f"{k + 1}  {g} ({ogpos[hpar[k]] + 1 if hpar[k] in ogpos else '-'})", fontsize=6.0, va="bottom", color="#a85a00" if isres[k] else INK)
        print(f"LABELS OG-beside-group matrix {fam}: rows named {nr} of {nr}; orthogroup columns numbered {no} of {no}; tree-group columns numbered {nh} of {nh}; key entries {no + nh} of {no + nh}; not placed 0")
    fig.text(L0, top + (0.20 + NUMH) / H, f"{no} orthogroups with copies in clusters", fontsize=7.4, va="bottom", color="#3a2468")
    fig.text(L0 + wO + gap, top + (0.20 + NUMH) / H, f"{nh} tree groups ({int((~isres).sum())} groups, {int(isres.sum())} residual groups), {int(MH.sum())} of the {int(MO.sum())} copies\n{nmulti} orthogroups hold more than one tree group (most: {int(nsplit.max())})",
             fontsize=7.4, va="bottom", color="#0f4f48")
    nun = int(co.unres.sum())
    if nun: fig.text(0.012, bot + (top - bot) * nun / nr / 2, "counterpart\nunresolved", rotation=90, ha="left", va="center", fontsize=6.4, color=MID)
    fig.text(0.012, bot + (top - bot) * (nun + (nr - nun) / 2) / nr, "matched cluster pairs", rotation=90, ha="left", va="center", fontsize=6.6, color=INK)
    fig.legend(handles=[Patch(fc="#7b5fb5", label="orthogroup (copies)"), Patch(fc="#2a9d8f", label="tree group"), Patch(fc="#d1730a", label="residual group (may hold more than one ancestral gene)"),
                        Patch(fc=GAR, label="Gar locus"), Patch(fc=MAC, label="Mac locus")], loc="lower left", bbox_to_anchor=(L0, (0.30 + KH) / H), frameon=False, fontsize=7.2, ncol=5, columnspacing=1.2, handlelength=1.2)
    fig.text(0.012, 0.10 / H, STAMP, fontsize=6.6, color=INK if OF_RECORD else "#b03a2e", va="bottom")
    base = os.path.join(OUT, f"FIGURE_cluster_x_OG_beside_group_{fam}_{RUN}{SFX}"); fig.savefig(base + ".pdf"); fig.savefig(base + ".png", dpi=DPI); plt.close(fig)
    if not LAB: pd.DataFrame({"column_order": np.arange(1, nh + 1), "tree_group": hgc, "kind": [str(kind.get(g, "")) for g in hgc], "orthogroup_of_most_copies": hpar,
                  "n_orthogroups_among_its_copies": [npar.get(g, 0) for g in hgc], "copies_in_clusters": MH.sum(0).astype(int)}).to_csv(base + "_GROUP_COLUMNS.tsv", sep="\t", index=False)
    if not LAB: pd.DataFrame({"column_order": np.arange(1, no + 1), "orthogroup": ogc, "copies_in_clusters": MO.sum(0).astype(int), "tree_groups_under_it": [int(nsplit.get(g, 0)) for g in ogc]}).to_csv(base + "_OG_COLUMNS.tsv", sep="\t", index=False)
    audit.append(dict(family=fam, figure="FP02", cluster_rows=nr, orthogroups=no, tree_groups=nh, residual_groups=int(isres.sum()), orthogroups_with_more_than_one_tree_group=nmulti,
                      copies_in_OG_matrix=int(MO.sum()), copies_in_group_matrix=int(MH.sum()), tree_groups_with_copies_of_2_or_more_orthogroups=int(sum(npar.get(g, 0) > 1 for g in hgc))))
    # ---------------- FP04: occupancy
    fig = plt.figure(figsize=(10, 5.6))
    fig.text(0.012, 0.975, f"{NAMES.get(fam, fam)}: in how many clusters does one group sit?", fontsize=11.5, fontweight="bold", va="top")
    fig.text(0.012, 0.925, "left and middle: number of groups by the number of cluster loci they occupy, per haplotype; right: the groups spread over most cluster loci (both haplotypes)", fontsize=8, va="top", color=MID)
    for ip, (lev, lab, col) in enumerate((("OG", "orthogroups", "#7b5fb5"), ("HOG", "tree groups", "#2a9d8f"))):
        ax = fig.add_axes([0.06 + ip * 0.25, 0.17, 0.20, 0.63]); x = occ[(occ.level == lev) & occ.hap.isin(["Gar", "Mac"]) & (occ.n_copies > 0)].copy()
        if lev == "HOG": x = x[x.group_kind != "residual"]
        x["nl"] = (x.n_loci_occupied - x.n_dispersed_loci).clip(lower=0).astype(int) if "n_dispersed_loci" in x else x.n_loci_occupied
        mx = int(max(4, x.nl.max())); bins = np.arange(0, mx + 1)
        for hap, c, off in (("Gar", GAR, -0.2), ("Mac", MAC, 0.2)):
            v = x[x.hap == hap].nl.value_counts().reindex(bins, fill_value=0); ax.bar(bins + off, v.values, 0.38, color=c, label=hap)
            for bx, by in zip(bins, v.values):
                if by: ax.text(bx + off, by, str(int(by)), ha="center", va="bottom", fontsize=6)
        ax.set_xticks(bins); ax.set_xlabel("cluster loci occupied (0 = dispersed copies only)", fontsize=8); ax.set_ylabel(f"{lab} (number)" if ip == 0 else "", fontsize=8)
        ax.set_title(lab + ("" if lev == "OG" else " (residual groups left out)"), fontsize=8.6, color=col, loc="left"); ax.set_yscale("symlog", linthresh=10)
        for s in ("top", "right"): ax.spines[s].set_visible(False)
        if ip == 0 or LAB: ax.legend(frameon=False, fontsize=7.4, title=("one bar = number of " + lab) if LAB else None, title_fontsize=7.2)
        audit.append(dict(family=fam, figure=f"FP04 {lev}", groups_Gar=int((x.hap == "Gar").sum()), groups_Mac=int((x.hap == "Mac").sum()),
                          in_2_or_more_cluster_loci_Gar=int(((x.hap == "Gar") & (x.nl >= 2)).sum()), in_2_or_more_cluster_loci_Mac=int(((x.hap == "Mac") & (x.nl >= 2)).sum())))
    ax = fig.add_axes([0.66, 0.17, 0.32, 0.63]); t = pd.DataFrame({"g": hgc, "Gar": (MH[(ch.hap == "Gar").values] > 0).sum(0), "Mac": (MH[(ch.hap == "Mac").values] > 0).sum(0),
                                                                   "cop": MH.sum(0).astype(int), "res": isres, "og": hpar})
    t["tot"] = t.Gar + t.Mac; t = t.sort_values(["tot", "cop"], ascending=False).head(14).iloc[::-1].reset_index(drop=True)
    ax.barh(t.index, -t.Gar, color=GAR); ax.barh(t.index, t.Mac, color=MAC); ax.axvline(0, color=INK, lw=0.6)
    ax.set_yticks(t.index); ax.set_yticklabels([f"{g}{' (residual)' if r else ''}  {og}  n={c}" for g, r, og, c in zip(t.g, t.res, t.og, t.cop)], fontsize=5.8)
    for tl, r in zip(ax.get_yticklabels(), t.res): tl.set_color("#a85a00" if r else INK)
    m = int(max(t.Gar.max(), t.Mac.max())); ax.set_xlim(-m - 0.5, m + 0.5); ax.set_xticks(range(-m, m + 1)); ax.set_xticklabels([abs(v) for v in range(-m, m + 1)], fontsize=6.5)
    ax.set_xlabel("cluster loci holding the group:  Gar (left)  |  Mac (right)", fontsize=8); ax.set_title("tree group, its orthogroup, copies in clusters", fontsize=8.6, loc="left")
    for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", length=0)
    if LAB:
        ax.legend(handles=[Patch(fc=GAR, label="Gar cluster loci"), Patch(fc=MAC, label="Mac cluster loci")], loc="lower right", frameon=True, framealpha=0.92, facecolor="white", edgecolor="#d5dbda", fontsize=6.8,
                  title=f"one row = one tree group ({len(t)} named)", title_fontsize=7.0)
        print(f"LABELS occupancy {fam}: tree groups named in panel C {len(t)} of {len(t)}; panels A and B are counts per bin (no named objects); not placed 0")
    fig.text(0.012, 0.02, STAMP, fontsize=6.6, color=INK if OF_RECORD else "#b03a2e", va="bottom")
    base = os.path.join(OUT, f"FIGURE_group_across_clusters_occupancy_{fam}_{RUN}{SFX}"); fig.savefig(base + ".pdf"); fig.savefig(base + ".png", dpi=DPI); plt.close(fig)
if not LAB: pd.DataFrame(audit).to_csv(os.path.join(OUT, f"AUDIT_FP02_FP04_{RUN}.tsv"), sep="\t", index=False)
print(pd.DataFrame(audit).to_string())

"""Cluster x group matrices and the network of clusters, drawn by the coordinator (Fable) from the L35 tables.
Usage: python -B fig_matrices_network_coordinator.py [run_folder_name] [dpi]
  run_folder_name = a folder under D:\\_WL_GFC_SD_closure_2026-11-29_data\\L35_2026-12-01 (default: the CHECK T1 run).
One PDF + PNG per family and figure; every page stamped with the run label. Reads tables only."""
import sys, os, glob, re
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D

BASE = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L35_2026-12-01"
RUN = sys.argv[1] if len(sys.argv) > 1 else "CHECK_L14_CHECK_T1_17taxa_2026-12-01"
DPI = int(sys.argv[2]) if len(sys.argv) > 2 else 200
# L84 (2026-12-02), author rule of 2 Dec (every row, column and node named): with the environment variable L84_LABELLED=1 the matrix gets a number
# above every column and a numbered key of the tree groups under the panel, the files are written with the suffix _labelled and no table is
# rewritten. Without the variable the script draws exactly what it drew before (original in .before_L84).
LAB = os.environ.get("L84_LABELLED") == "1"; SFX = "_labelled" if LAB else ""; KCOLS = 6; KROW = 0.098
VIEW, STAGE = "inclusive_gap500kb_min3", "recovered"
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "..", "RESULTS", "FIGURE_by_coordinator", f"matrices_network_{RUN}")
os.makedirs(OUT, exist_ok=True)
OF_RECORD = RUN.upper().startswith("RECORD")
STAMP = ("groups from the run of record " if OF_RECORD else "DRAFT: groups from a check run, not of record; ") + f"run {RUN}; clusters by the 500-kb rule, at least 3 copies; recovered copies"
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42, "axes.linewidth": 0.6})
INK, MID = "#222222", "#8a8a8a"; GAR, MAC = "#2f7ec2", "#e0452f"
C_GRP = LinearSegmentedColormap.from_list("g", ["#d6ebe7", "#2a9d8f", "#0f4f48"]); C_RES = LinearSegmentedColormap.from_list("r", ["#f8dfc0", "#d1730a", "#7a3f00"])
C_CLS = LinearSegmentedColormap.from_list("c", ["#e6e6e6", "#8a8a8a", "#3b3b3b"])
CLS = [("OG_only_HOG_unresolved", "orthogroup known,\ngroup unresolved"), ("pending", "analysis not\ncompleted"), ("tree_ineligible", "not in a tree"), ("unassigned_OG", "no orthogroup")]
NAMES = {"TRIM": "TRIM16-like and related", "CTL": "C-type lectin"}
rd = lambda p: pd.read_csv(p, sep="\t", comment="#", low_memory=False)
def one(pattern):
    f = sorted(glob.glob(pattern)); assert f, pattern; return f[0]
def loc_label(hap, chrom, start):
    return f"{hap} {str(chrom).split('_')[-1]}:{float(start) / 1e6:.2f} Mb"
summary = []

for fam in ("TRIM", "CTL"):
    d = os.path.join(BASE, RUN, fam)
    if not os.path.isdir(d): print("missing", d); continue
    w = rd(one(os.path.join(d, "wide", f"cluster_x_HOG_N12_wide_{fam}_{VIEW}_{STAGE}*")))
    occ = rd(one(os.path.join(d, f"group_locus_occupancy_{fam}*")))
    occ = occ[(occ["view"] == VIEW) & (occ.stage == STAGE) & (occ.level == "HOG")]
    kind = dict(occ.drop_duplicates("group")[["group", "group_kind"]].values)
    meta = ["row", "hap", "chrom", "start", "end", "locus_kind", "component", "r5_state"]; tail = [c for c, _ in CLS] + ["n_unresolved", "n_loci_in_row", "all_eligible_copies"]
    gcols = [c for c in w.columns if c not in meta and c not in tail]
    cl = w[w.locus_kind == "cluster"].copy()
    cl["comp"] = cl.component.fillna("none"); first = cl[cl.hap == "Gar"].groupby("comp").agg(ch=("chrom", "min"), st=("start", "min"))
    cl["ord_c"] = cl.comp.map(lambda c: (str(first.ch.get(c, "zz")), float(first.st.get(c, 9e12))))
    cl["unres"] = (cl.r5_state != "matched").astype(int)
    cl = cl.sort_values(["unres", "ord_c", "comp", "hap", "chrom", "start"]).reset_index(drop=True)
    M = cl[gcols].fillna(0).values.astype(float); keep = M.sum(axis=0) > 0
    gk = [g for g, k in zip(gcols, keep) if k]; M = M[:, keep]
    isres = np.array([str(kind.get(g, "")) == "residual" for g in gk])
    firstrow = np.array([np.argmax(M[:, j] > 0) for j in range(M.shape[1])]); tot = M.sum(axis=0)
    order = np.lexsort((-tot, firstrow)); gk = [gk[j] for j in order]; M = M[:, order]; isres = isres[order]
    C = cl[[c for c, _ in CLS]].fillna(0).values.astype(float)
    nr, ng = M.shape
    # ---------------- figure 1: matrix
    KH = (int(np.ceil(ng / KCOLS)) * KROW + 0.45) if LAB else 0.0; NUMH = 0.17 if LAB else 0.0
    H = max(5.2, 0.19 * nr + 2.6) + KH + NUMH; fig = plt.figure(figsize=(10, H))
    fig.text(0.012, 1 - 0.18 / H, f"{NAMES.get(fam, fam)}: which tree groups sit in which cluster", fontsize=11.5, fontweight="bold", va="top")
    fig.text(0.012, 1 - 0.46 / H, "rows = cluster loci, matched pairs of the two haplotypes next to each other; columns = groups at the ancestor of the two species; number = copies",
             fontsize=8.2, va="top", color=MID)
    top = 1 - (1.25 + NUMH) / H; bot = (0.95 + KH) / H; L0, L1 = 0.215, 0.80
    a = fig.add_axes([L0, bot, L1 - L0, top - bot]); a.set_xlim(0, ng); a.set_ylim(nr, 0)
    for i in range(nr):
        for j in range(ng):
            v = M[i, j]
            if v > 0:
                cm = C_RES if isres[j] else C_GRP; a.add_patch(Rectangle((j, i), 1, 1, fc=cm(min(v, 8) / 8), ec="white", lw=0.3))
                if v >= 2: a.text(j + 0.5, i + 0.52, str(int(v)), ha="center", va="center", fontsize=4.6, color="white" if v >= 4 else INK)
    for i in range(nr + 1): a.axhline(i, color="#f0f0f0", lw=0.3, zorder=0)
    a.set_xticks([]); a.set_yticks(np.arange(nr) + 0.5)
    a.set_yticklabels([f"{loc_label(r.hap, r.chrom, r.start)}  ({int(r.all_eligible_copies)})" for r in cl.itertuples()], fontsize=6.4)
    for t, h in zip(a.get_yticklabels(), cl.hap): t.set_color(GAR if h == "Gar" else MAC)
    a.tick_params(axis="y", length=0, pad=2)
    for s in a.spines.values(): s.set_visible(False)
    hd = fig.add_axes([L0, top + 0.004, L1 - L0, 0.10 / H]); hd.set_xlim(0, ng); hd.set_ylim(0, 1); hd.axis("off")
    for j in range(ng): hd.add_patch(Rectangle((j, 0), 1, 1, fc="#d1730a" if isres[j] else "#2a9d8f", ec="white", lw=0.2))
    if LAB:
        nm = fig.add_axes([L0, top + 0.004 + 0.10 / H, L1 - L0, NUMH / H]); nm.set_xlim(0, ng); nm.set_ylim(0, 1); nm.axis("off"); cfs = min(5.2, 0.82 * (L1 - L0) * 10 * 72 / ng)
        for j in range(ng): nm.text(j + 0.5, 0.06, str(j + 1), rotation=90, ha="center", va="bottom", fontsize=cfs, color="#a85a00" if isres[j] else "#0f4f48")
        ky = (0.30 + KH - 0.20) / H; fig.text(0.012, ky, f"Key to the {ng} columns (number above the column = tree group; orange = residual group)", fontsize=7.0, fontweight="bold", va="bottom")
        nrow_k = int(np.ceil(ng / KCOLS))
        for k, g in enumerate(gk):
            fig.text(0.012 + (k // nrow_k) * (0.976 / KCOLS), ky - (0.03 + (k % nrow_k + 1) * KROW) / H, f"{k + 1}  {g}", fontsize=6.0, va="bottom", color="#a85a00" if isres[k] else INK)
        print(f"LABELS matrix {fam}: rows named {nr} of {nr}; columns numbered {ng} of {ng}; key entries {ng} of {ng}; not placed 0")
    fig.text(L0, top + (0.16 + NUMH) / H, f"{ng} groups with copies in clusters: {int((~isres).sum())} groups, {int(isres.sum())} residual groups (may hold more than one ancestral gene)", fontsize=7.2, va="bottom")
    # component brackets
    br = fig.add_axes([0.012, bot, 0.03, top - bot]); br.set_xlim(0, 1); br.set_ylim(nr, 0); br.axis("off")
    i = 0; ncomp = 0
    while i < nr:
        j = i
        while j + 1 < nr and cl.comp[j + 1] == cl.comp[i] and cl.unres[j + 1] == cl.unres[i]: j += 1
        if cl.unres[i] == 0 and cl.comp[i] != "none":
            br.plot([0.8, 0.8], [i + 0.15, j + 0.85], color=INK, lw=1.0); ncomp += 1
        a.axhline(j + 1, color=MID, lw=0.5)
        i = j + 1
    nun = int(cl.unres.sum())
    if nun: br.text(0.2, nr - nun / 2, "counterpart\nunresolved", rotation=90, ha="center", va="center", fontsize=6.4, color=MID)
    br.text(0.2, (nr - nun) / 2, "matched cluster pairs (bracket = one pair or group of loci)", rotation=90, ha="center", va="center", fontsize=6.6, color=INK)
    # class columns on the right
    b = fig.add_axes([L1 + 0.012, bot, 0.115, top - bot]); b.set_xlim(0, 4); b.set_ylim(nr, 0)
    for i in range(nr):
        for j in range(4):
            v = C[i, j]
            if v > 0:
                b.add_patch(Rectangle((j, i), 1, 1, fc=C_CLS(min(v, 10) / 10), ec="white", lw=0.4)); b.text(j + 0.5, i + 0.52, str(int(v)), ha="center", va="center", fontsize=5.2, color="white" if v >= 5 else INK)
    b.set_yticks([]); b.set_xticks(np.arange(4) + 0.5); b.set_xticklabels([l for _, l in CLS], rotation=90, fontsize=6.2); b.xaxis.tick_top(); b.tick_params(axis="x", length=0, pad=1)
    for s in b.spines.values(): s.set_visible(False)
    fig.text(L1 + 0.07, bot - 0.10 / H, "copies without a group", fontsize=7, ha="center", va="top", color=MID)
    fig.legend(handles=[Patch(fc="#2a9d8f", label="group"), Patch(fc="#d1730a", label="residual group"), Patch(fc="#8a8a8a", label="copies without a group"),
                        Line2D([], [], color=GAR, lw=3, label="Gar locus (copies)"), Line2D([], [], color=MAC, lw=3, label="Mac locus (copies)")],
               loc="lower left", bbox_to_anchor=(L0, (0.30 + KH) / H), frameon=False, fontsize=7.2, ncol=5, columnspacing=1.2, handlelength=1.2)
    fig.text(0.012, 0.10 / H, STAMP, fontsize=6.6, color=INK if OF_RECORD else "#b03a2e", va="bottom")
    base = os.path.join(OUT, f"FIGURE_cluster_x_group_matrix_{fam}_{RUN}{SFX}"); fig.savefig(base + ".pdf"); fig.savefig(base + ".png", dpi=DPI); plt.close(fig)
    if not LAB: pd.DataFrame({"column_order": np.arange(1, ng + 1), "group": gk, "kind": np.where(isres, "residual", [str(kind.get(g, "")) for g in gk]), "copies_in_clusters": M.sum(axis=0).astype(int),
                  "cluster_loci_Gar": (M[(cl.hap == "Gar").values] > 0).sum(axis=0), "cluster_loci_Mac": (M[(cl.hap == "Mac").values] > 0).sum(axis=0)}).to_csv(base + "_COLUMN_CROSSWALK.tsv", sep="\t", index=False)
    if not LAB: cl.assign(row_order=np.arange(1, nr + 1))[["row_order", "hap", "chrom", "start", "end", "component", "r5_state", "all_eligible_copies"]].to_csv(base + "_ROW_CROSSWALK.tsv", sep="\t", index=False)
    # ---------------- figure 2: network of clusters
    n = rd(one(os.path.join(d, f"cluster_network_nodes_{fam}*"))); e = rd(one(os.path.join(d, f"cluster_network_edges_{fam}*")))
    n = n[(n["view"] == VIEW) & (n.node_kind == "cluster_locus")].copy(); e = e[e["view"] == VIEW]
    pos = {}
    for hap, xx in (("Gar", 0.0), ("Mac", 1.0)):
        q = n[n.hap == hap].sort_values(["chrom", "start"]).reset_index(drop=True)
        for k, r in q.iterrows(): pos[r.node] = (xx, k / max(len(q) - 1, 1), r)
    H2 = max(5.5, 0.26 * max((n.hap == "Gar").sum(), (n.hap == "Mac").sum()) + 1.9); fig = plt.figure(figsize=(10, H2))
    fig.text(0.012, 1 - 0.18 / H2, f"{NAMES.get(fam, fam)}: network of cluster loci in the two haplotypes", fontsize=11.5, fontweight="bold", va="top")
    fig.text(0.012, 1 - 0.46 / H2, "circle = cluster locus (area = copies), in genome order; dark line = positional correspondence; teal line = loci that share a tree group; orange dashed = share only residual groups",
             fontsize=8.2, va="top", color=MID)
    a = fig.add_axes([0.20, 0.75 / H2, 0.60, 1 - 1.55 / H2]); a.set_xlim(-0.05, 1.05); a.set_ylim(1.04, -0.04); a.axis("off")
    pe = e[e.edge_type == "positional"].drop_duplicates(["node_a", "node_b"]); ce = e[e.edge_type == "composition_HOG"]
    npos = ncompe = 0; ECOL = {"shared group": ("#2a9d8f", "-"), "mixed": ("#2a9d8f", "-"), "shared residual group only": ("#d1730a", (0, (3, 2)))}; nclass = {}
    HASC = "edge_class" in ce.columns
    for r in ce.itertuples():
        if r.node_a in pos and r.node_b in pos:
            (x1, y1, _), (x2, y2, _) = pos[r.node_a], pos[r.node_b]; kcls = str(r.edge_class) if HASC else "not classed"; ecol, els = ECOL.get(kcls, ("#2a9d8f", "-")); nclass[kcls] = nclass.get(kcls, 0) + 1
            if x1 == x2:
                a.annotate("", xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle="-", color=ecol, ls=els, lw=0.6, alpha=0.55, connectionstyle=f"arc3,rad={0.25 if x1 == 0 else -0.25}"))
            else: a.plot([x1, x2], [y1, y2], color=ecol, ls=els, lw=0.4 + 1.4 * float(getattr(r, "jaccard", 0) or 0), alpha=0.5)
            ncompe += 1
    for r in pe.itertuples():
        if r.node_a in pos and r.node_b in pos:
            (x1, y1, _), (x2, y2, _) = pos[r.node_a], pos[r.node_b]; a.plot([x1, x2], [y1, y2], color=INK, lw=1.3, alpha=0.85); npos += 1
    for node, (xx, yy, r) in pos.items():
        col = GAR if r.hap == "Gar" else MAC; un = str(r.r5_state) != "matched"
        a.scatter([xx], [yy], s=14 + 9 * float(r.n_copies), color="white" if un else col, edgecolor=col, lw=1.2, zorder=3)
        a.text(xx + (-0.035 if xx == 0 else 0.035), yy, f"{str(r.chrom).split('_')[-1]}:{float(r.start) / 1e6:.1f} Mb  ({int(r.n_copies)})", ha="right" if xx == 0 else "left", va="center", fontsize=6.8, color=col)
    a.text(0, -0.035, "C. gariepinus haplotype", ha="center", fontsize=9, color=GAR, style="italic"); a.text(1, -0.035, "C. macrocephalus haplotype", ha="center", fontsize=9, color=MAC, style="italic")
    fig.legend(handles=[Line2D([], [], color=INK, lw=1.3, label=f"positional correspondence ({npos} locus pairs)"), Line2D([], [], color="#2a9d8f", lw=1.0, label=f"share a tree group ({nclass.get('shared group', 0)} pairs; + {nclass.get('mixed', 0)} also sharing a residual group)" if HASC else f"shared tree groups ({ncompe} locus pairs; kinds not marked)"),
                        Line2D([], [], color="#d1730a", lw=1.0, ls=(0, (3, 2)), label=f"share only residual groups ({nclass.get('shared residual group only', 0)} pairs): not one shared ancestral gene"),
                        Line2D([], [], marker="o", ls="", mfc=GAR, mec=GAR, ms=7, label="matched locus"), Line2D([], [], marker="o", ls="", mfc="white", mec=GAR, ms=7, label="counterpart unresolved")],
               loc="lower center", bbox_to_anchor=(0.5, 0.22 / H2), frameon=False, fontsize=7.2, ncol=3)
    fig.text(0.012, 0.10 / H2, STAMP, fontsize=6.6, color=INK if OF_RECORD else "#b03a2e", va="bottom")
    if LAB: print(f"LABELS network {fam}: nodes named {len(pos)} of {len(pos)} (locus and copies written at every node); not placed 0")
    base2 = os.path.join(OUT, f"FIGURE_cluster_network_{fam}_{RUN}{SFX}"); fig.savefig(base2 + ".pdf"); fig.savefig(base2 + ".png", dpi=DPI); plt.close(fig)
    summary.append(dict(family=fam, run=RUN, cluster_rows=nr, rows_Gar=int((cl.hap == "Gar").sum()), rows_Mac=int((cl.hap == "Mac").sum()), rows_counterpart_unresolved=nun, matched_brackets=ncomp, group_columns=ng,
                        residual_columns=int(isres.sum()), copies_in_groups=int(M.sum()), copies_without_group=int(C.sum()), network_nodes=len(pos), positional_locus_pairs=npos, composition_locus_pairs=ncompe, **{"pairs_" + k.replace(" ", "_"): v for k, v in nclass.items()}))
S = pd.DataFrame(summary)
if not LAB: S.to_csv(os.path.join(OUT, f"FIGURE_AUDIT_matrices_network_{RUN}.tsv"), sep="\t", index=False)
print(S.T.to_string())

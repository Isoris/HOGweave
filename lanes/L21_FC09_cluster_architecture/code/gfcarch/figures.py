"""Figures of a finished run (house style: 10 in wide, at most A4 height, text 11-13 pt, PNG 450 dpi + PDF + source data,
every colour labelled, direct labels with real names, species names italic, text selectable in the PDF).

Integration rule (author, 2026-11-30): each locus shown carries, in one small grey line, what the other analyses establish
about it and the panel depends on (counterpart class in the other haplotype, member genes in segmental duplications, the
family's copy numbers); nothing else; no internal identifiers on a figure."""
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                          # noqa: E402
import numpy as np                                       # noqa: E402
import pandas as pd                                      # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages     # noqa: E402
from matplotlib.patches import FancyArrow, Rectangle     # noqa: E402

from . import alt_tables                                 # noqa: E402
from . import features as F                              # noqa: E402
from . import paths as P                                 # noqa: E402

plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none", "font.family": "DejaVu Sans", "font.size": 11,
                     "axes.titlesize": 12, "axes.labelsize": 11, "xtick.labelsize": 10.5, "ytick.labelsize": 10.5, "legend.fontsize": 10.5,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.8, "figure.dpi": 100})
HAP = {"Gar": ("#0072B2", r"$\it{C.\ gariepinus}$ haplotype"), "Mac": ("#D55E00", r"$\it{C.\ macrocephalus}$ haplotype")}
HAP_TXT = {"Gar": "C. gariepinus haplotype", "Mac": "C. macrocephalus haplotype"}
CLASS_COL = ["#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#7A5195", "#8C564B", "#000000"]
OTHER_CLASS = "#BDBDBD"
INK, GREY, LIGHT = "#222222", "#6E6E6E", "#D9D9D9"
PARTS = [("part_copy_number", "different copy number", "#4D4D4D"), ("part_class_turnover", "classes on one side only", "#E69F00"),
         ("part_reordering", "same classes, other order", "#009E73"), ("part_orientation", "same place, other strand", "#CC79A7")]
NICE = {n: n.replace("_", " ") for n in F.F_NAMES}
NICE.update(intermember_dist_median="distance between copies", intermember_dist_qcd="spread of distances", spacing_per_gene_length="distance / gene length",
            member_bp_fraction="share of span in copies", uninterrupted_step_fraction="neighbours with no other gene", intervening_per_step="other genes per step",
            steps_ge2_intervening_fraction="steps with 2+ other genes", cooriented_fraction="same-strand neighbours", strand_entropy="strand mix",
            longest_strand_run_share="longest same-strand run", convergent_fraction="head-on junctions", divergent_fraction="back-to-back junctions",
            class_richness="number of sequence classes", class_entropy_norm="class evenness", class_dominance="largest class share",
            intervening_unit_fraction="share of other genes", self_transition_fraction="same class next door", dispersed_recurrence_fraction="classes that recur apart",
            transition_entropy_norm="variety of neighbour pairs", identity_rank_distance_rho="similarity falls with distance", lag_match_excess="class recurrence at a lag",
            start_step_qcd="irregular spacing", start_regular_share="regular spacing share", exact_repeat_coverage="exact repeated unit coverage",
            module_coverage="called block coverage", sim_median="protein similarity", sim_iqr="spread of similarity",
            adjacent_minus_nonadjacent_sim="neighbours more alike", n_members="gene number", span_bp="span")
GROUP_NICE = {"compactness": "compactness", "continuity": "continuity", "orientation": "orientation", "composition": "composition",
              "path_organisation": "path organisation", "periodicity": "periodicity", "modularity": "modularity", "sequence_conservation": "sequence conservation", "size": "size"}


def save(fig, base, source=None, log=print):
    fig.savefig(base + ".png", dpi=450)
    fig.savefig(base + ".pdf")
    plt.close(fig)
    if source is not None:
        (source if isinstance(source, pd.DataFrame) else pd.DataFrame(source)).to_csv(base + "_source_data.tsv", sep="\t", index=False, lineterminator="\n", float_format="%.6g")
    log(f"  wrote {os.path.basename(base)}.png / .pdf")


class Ctx:
    def __init__(self, run_dir):
        self.dir = run_dir
        self.S = alt_tables.load_state(run_dir)
        self.ext = self.S["ext_rows"]
        self.cfg = self.S["cfg"]
        self.dk = f'{self.cfg["class_display_identity"]:g}'
        self.fit = self.S["fits"][self.cfg["shape_min_members"]]
        self.rule = self.S["label"].split("|", 1)[1].strip() if "|" in self.S["label"] else self.S["label"]
        self.rule = self.rule.replace(", baseline, superseded by spec 13", " (earlier rule, to be replaced by the rank rule)")

    def labels(self, c):
        q = self.S["qc"][c]
        L = self.S["labels"][self.dk][q["family_id"]]
        return {u["gene_id"]: L.get(f'{q["hap"]}|{u["gene_id"]}', "?") for u in self.S["units"][c] if u["is_core"]}

    def name(self, c, short=False):
        e = self.ext[c]
        fam = (e.get("family_name") or e["family_id"]).strip()
        if short and len(fam) > 30:
            fam = fam[:28] + "…"
        return fam

    def where(self, c):
        e = self.ext[c]
        ch = str(e["chrom"]).split("_")[-1]
        return f'{ch}: {e["start"] / 1e6:.2f}-{e["end"] / 1e6:.2f} Mb'

    def context(self, c):
        """one short grey line: what other analyses say about this locus (only what a locus panel depends on)"""
        e = self.ext[c]
        bits = []
        k = str(e.get("partner_correspondence_classes") or e.get("correspondence_class_best_partner") or "").strip()
        if k and k != "nan":
            words = {"concordant counterpart": "counterpart at the same position", "syntenic counterpart with internal rearrangement": "counterpart at the same position, rearranged inside",
                     "one-to-many": "one cluster facing several", "unresolved": "counterpart unresolved", "relocated candidate": "candidate counterpart at another position"}
            bits.append("other haplotype: " + " / ".join(words.get(x.strip(), x.strip()) for x in k.split(";")))
        elif "n_homologous_partners" in e:
            bits.append("other haplotype: no counterpart cluster assigned")
        if "members_overlapping_sd" in e:
            n = int(e["members_overlapping_sd"])
            bits.append(f'{n} of {int(e["n_members"])} copies in segmental duplications' if n else "no copy in a segmental duplication")
        g, m = str(e.get("family_copies_Gar", "")), str(e.get("family_copies_Mac", ""))
        if g not in ("", "nan") and m not in ("", "nan"):
            bits.append(f"family genome-wide: {g} C. gariepinus / {m} C. macrocephalus copies")
        return " · ".join(bits)


def draw_locus(ax, ctx, c, y=0.0, h=0.5, labels=True, max_label=40, colour_map=None):
    """gene arrows drawn from coordinates; members coloured by sequence class, other genes grey outline, gaps hatched"""
    us = ctx.S["units"][c]
    lab = ctx.labels(c)
    lo, hi = min(u["start0"] for u in us), max(u["end"] for u in us)
    span = max(1, hi - lo)
    if colour_map is None:
        cnt = {}
        for v in lab.values():
            cnt[v] = cnt.get(v, 0) + 1
        top = sorted(cnt, key=lambda k: (-cnt[k], k))[:len(CLASS_COL)]
        colour_map = {k: CLASS_COL[i] for i, k in enumerate(top)}
    ax.plot([0, span / 1e3], [y, y], color=LIGHT, lw=1.0, zorder=1)
    mem = [u for u in us if u["is_core"]]
    for u in us:
        x0, x1 = (u["start0"] - lo) / 1e3, (u["end"] - lo) / 1e3
        w = x1 - x0
        if u["unit_kind"] == "assembly_gap":
            ax.add_patch(Rectangle((x0, y - h / 2), max(w, span / 1e3 * 0.004), h, facecolor="white", edgecolor=INK, hatch="////", lw=0.5, zorder=2))
            continue
        head = min(w, span / 1e3 * 0.012)
        if u["is_core"]:
            fc, ec, z, lw = colour_map.get(lab.get(u["gene_id"]), OTHER_CLASS), "white", 4, 0.3
        elif u["unit_kind"] == "pseudogene_record":
            fc, ec, z, lw = "white", GREY, 3, 0.7
        else:
            fc, ec, z, lw = "#EDEDED", GREY, 3, 0.5
        hh = h if u["is_core"] else h * 0.6
        wmin = max(w, span / 1e3 * 0.004)
        if u["strand_chrom"] == "-":
            ax.add_patch(FancyArrow(x0 + wmin, y, -wmin, 0, width=hh * 0.62, head_width=hh, head_length=min(head, wmin), length_includes_head=True, fc=fc, ec=ec, lw=lw, zorder=z,
                                    linestyle="--" if u["unit_kind"] == "pseudogene_record" else "-"))
        else:
            ax.add_patch(FancyArrow(x0, y, wmin, 0, width=hh * 0.62, head_width=hh, head_length=min(head, wmin), length_includes_head=True, fc=fc, ec=ec, lw=lw, zorder=z,
                                    linestyle="--" if u["unit_kind"] == "pseudogene_record" else "-"))
    if labels and len(mem) <= max_label:
        last = -1e9
        for u in mem:
            xm = ((u["start0"] + u["end"]) / 2 - lo) / 1e3
            if xm - last > span / 1e3 * 0.018:
                ax.text(xm, y + h * 0.62, lab.get(u["gene_id"], "?"), ha="center", va="bottom", fontsize=8.5, color=INK)
                last = xm
    return span / 1e3, colour_map


def class_key(ax, x, y, dy=0.0):
    """legend of the locus diagrams, in words"""
    items = [("colour = sequence class of a copy (letter above; classes at 70 % protein identity, shown for display)", CLASS_COL[0], "fill"),
             ("grey = classes beyond the seven largest of the locus", OTHER_CLASS, "fill"),
             ("pale outline = another gene inside the cluster; dashed = pseudogene record; hatched = assembly gap; arrow = strand", "#EDEDED", "out")]
    for i, (t, c, k) in enumerate(items):
        ax.text(x, y - i * dy, "■ " if k == "fill" else "□ ", color=c if k == "fill" else GREY, fontsize=11, transform=ax.transAxes, va="top")
        ax.text(x + 0.022, y - i * dy, t, color=GREY, fontsize=9.5, transform=ax.transAxes, va="top")


def representatives(ctx):
    """loci to draw: the medoid of every supported group, or (continuum) loci at the ends and the centre of the first two axes"""
    fit = ctx.fit
    ids = fit["design"]["ids"]
    sc = fit["pca"]["scores"]
    D = fit["D"]
    out = []
    if fit.get("display_k"):
        lab = fit["ward"][fit["display_k"]]
        for g in sorted(set(lab)):
            idx = np.where(lab == g)[0]
            m = idx[int(np.argmin(D[np.ix_(idx, idx)].sum(axis=1)))]
            out.append((ids[m], f"group {g} (n = {len(idx)}), most central locus"))
    else:
        cen = int(np.argmin(D.sum(axis=1)))
        out.append((ids[cen], "centre of the cloud"))
        for k, nm in ((0, "axis 1"), (1, "axis 2")):
            order = np.argsort(sc[:, k])
            # the locus nearest the 2nd and the 98th percentile (extremes that are not single outliers)
            for q, side in ((0.02, "low end"), (0.98, "high end")):
                i = order[int(round(q * (len(order) - 1)))]
                out.append((ids[i], f"{side} of {nm}"))
    # example families named by the author: the largest cluster of each haplotype, whatever its place in the cloud
    for kw in getattr(ctx, "examples", ()):
        for hap in sorted({ctx.S["qc"][c]["hap"] for c in ids}):
            cand = [c for c in ids if ctx.S["qc"][c]["hap"] == hap and kw.lower() in ctx.name(c).lower()]
            if cand:
                c = max(cand, key=lambda x: ctx.S["table"][x]["n_members"])
                out.append((c, "example family, largest cluster of this haplotype"))
    seen, res = set(), []
    for c, w in out:
        if c not in seen:
            seen.add(c)
            res.append((c, w))
    return res


def axis_words(ctx, k, n=3):
    pc = ctx.fit["pca"]
    names = ctx.fit["design"]["names"]
    ld = pc["loadings"][k]
    order = np.argsort(-np.abs(ld))[:n]
    hi = [NICE[names[j]] for j in order if ld[j] > 0]
    lo = [NICE[names[j]] for j in order if ld[j] < 0]
    return hi, lo


def fig_main(ctx, base, log=print):
    fit = ctx.fit
    des, pc = fit["design"], fit["pca"]
    ids = des["ids"]
    sc = pc["scores"]
    reps = representatives(ctx)
    nrep = len(reps)
    H = min(11.69, 5.3 + 1.0 * nrep + 0.7)
    fig = plt.figure(figsize=(10, H))
    top = 5.0 / H
    rect_y, rect_h = 1 - top + 0.75 / H, top - 1.15 / H
    ax = fig.add_axes([0.075, rect_y, 0.36, rect_h])
    supported = bool(fit.get("display_k"))
    hap = np.array([ctx.S["qc"][c]["hap"] for c in ids])
    if supported:
        lab = fit["ward"][fit["display_k"]]
        for g in sorted(set(lab)):
            m = lab == g
            ax.scatter(sc[m, 0], sc[m, 1], s=16, color=CLASS_COL[(g - 1) % len(CLASS_COL)], edgecolor="white", lw=0.4, label=f"group {g} (n = {int(m.sum())})")
        ax.legend(frameon=False, loc="best", handletextpad=0.2)
    else:
        for h in sorted(set(hap)):
            m = hap == h
            col, txt = HAP.get(h, (GREY, h))
            ax.scatter(sc[m, 0], sc[m, 1], s=15, color=col, alpha=0.75, edgecolor="white", lw=0.4, label=f"{txt} (n = {int(m.sum())})")
        ax.legend(frameon=False, loc="best", handletextpad=0.2, fontsize=9.5)
    for i, (c, w) in enumerate(reps, 1):
        j = ids.index(c)
        ax.scatter([sc[j, 0]], [sc[j, 1]], s=70, facecolor="none", edgecolor=INK, lw=1.3, zorder=5)
        ax.annotate(ctx.name(c, short=True), (sc[j, 0], sc[j, 1]), xytext=(6, 6), textcoords="offset points", fontsize=9.5, color=INK, zorder=6,
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.8))
    ax.set_xlabel(f"axis 1 ({pc['ratio'][0] * 100:.0f} % of the variance)")
    ax.set_ylabel(f"axis 2 ({pc['ratio'][1] * 100:.0f} %)")
    ax.set_title("A  Gene clusters ordered by internal architecture", loc="left", fontweight="bold")
    ax.grid(color=LIGHT, lw=0.5)
    ax.set_axisbelow(True)
    # ---- B loadings
    axb = fig.add_axes([0.71, rect_y, 0.27, rect_h])
    names = des["names"]
    order = sorted(range(len(names)), key=lambda j: (F.GROUPS.index(des["groups"][j]), j))
    yy = np.arange(len(order))[::-1]
    for off, k, col, nm in ((0.19, 0, INK, "axis 1"), (-0.19, 1, "#9A9A9A", "axis 2")):
        axb.barh(yy + off, pc["loadings"][k][order], height=0.34, color=col, label=nm)
    axb.set_yticks(yy)
    axb.set_yticklabels([NICE[names[j]] for j in order], fontsize=9)
    axb.axvline(0, color=INK, lw=0.6)
    axb.set_xlabel("weight of the feature on the axis")
    axb.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2, fontsize=9.5, handlelength=1)
    axb.set_title("B  What the axes measure", loc="left", fontweight="bold")
    prev = None
    for y, j in zip(yy, order):
        g = des["groups"][j]
        if g != prev and prev is not None:
            axb.axhline(y + 0.5, color=LIGHT, lw=0.6)
        prev = g
    # ---- C loci
    y0 = 1 - top - 0.012
    hrow = (y0 - 0.085) / max(1, nrep)
    fig.text(0.02, y0 + 0.004, "C  " + ("Most central locus of each group" if supported else "Loci along the two axes (no discrete groups: see text)") + ", drawn to scale", fontsize=12, fontweight="bold")
    src = []
    for i, (c, w) in enumerate(reps):
        a = fig.add_axes([0.03, y0 - (i + 1) * hrow + hrow * 0.06, 0.94, hrow * 0.38])
        span, _ = draw_locus(a, ctx, c)
        a.set_xlim(-span * 0.005, span * 1.005)
        a.set_ylim(-0.5, 0.75)
        a.axis("off")
        a.plot([0, span], [-0.45, -0.45], color=GREY, lw=0.8)
        a.text(span / 2, -0.5, f"{span:,.0f} kb", ha="center", va="top", fontsize=8.5, color=GREY)
        hp = ctx.S["qc"][c]["hap"]
        fig.text(0.03, y0 - (i + 1) * hrow + hrow * 0.88, f"{ctx.name(c)}", fontsize=11, color=INK, fontweight="bold", va="center")
        fig.text(0.97, y0 - (i + 1) * hrow + hrow * 0.88, f"{HAP.get(hp, ('', hp))[1]}, {ctx.where(c)}", fontsize=9.5, color=HAP.get(hp, (INK,))[0], va="center", ha="right")
        fig.text(0.03, y0 - (i + 1) * hrow + hrow * 0.72, f"{w} · {int(ctx.S['table'][c]['n_members'])} copies", fontsize=9.5, color=INK, va="center")
        fig.text(0.03, y0 - (i + 1) * hrow + hrow * 0.58, ctx.context(c), fontsize=8.6, color=GREY, va="center")
        src.append(dict(panel="C", locus=ctx.name(c), haplotype=hp, position=ctx.where(c), role=w, context=ctx.context(c), cluster_id=c))
    ka = fig.add_axes([0.03, 0.004, 0.94, 0.072])
    ka.axis("off")
    class_key(ka, 0.0, 0.98, dy=0.33)
    rows = [dict(panel="A", cluster_id=c, locus=ctx.name(c), haplotype=ctx.S["qc"][c]["hap"], axis1=sc[i, 0], axis2=sc[i, 1],
                 group=(int(fit["ward"][fit["display_k"]][i]) if supported else "")) for i, c in enumerate(ids)]
    rows += [dict(panel="B", feature=NICE[n], feature_group=g, axis1=pc["loadings"][0][j], axis2=pc["loadings"][1][j]) for j, (n, g) in enumerate(zip(names, des["groups"]))]
    save(fig, base, pd.DataFrame(rows + src), log)


def fig_overlays(ctx, base, log=print):
    """external overlays AFTER discovery: haplotype, segmental duplications, counterpart class, family"""
    fit = ctx.fit
    ids = fit["design"]["ids"]
    sc = fit["pca"]["scores"]
    fig, axs = plt.subplots(2, 2, figsize=(10, 9.2))
    e = [ctx.ext[c] for c in ids]
    rows = [dict(cluster_id=c, locus=ctx.name(c), axis1=sc[i, 0], axis2=sc[i, 1]) for i, c in enumerate(ids)]

    def panel(ax, cats, order, cols, title, key):
        cats = np.array(cats)
        for k in order:
            m = cats == k
            if m.any():
                ax.scatter(sc[m, 0], sc[m, 1], s=14, color=cols[k], edgecolor="white", lw=0.3, alpha=0.85, label=f"{k} (n = {int(m.sum())})")
        ax.set_title(title, loc="left", fontweight="bold")
        ax.legend(frameon=False, fontsize=9.5, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=1, handletextpad=0.1)
        ax.set_xlabel("axis 1")
        ax.set_ylabel("axis 2")
        ax.grid(color=LIGHT, lw=0.5)
        ax.set_axisbelow(True)
        for r, k in zip(rows, cats):
            r[key] = k
    hp = [HAP_TXT.get(x["hap"], x["hap"]) for x in e]
    hcol = {HAP_TXT[k]: HAP[k][0] for k in HAP}
    extra = [h for h in dict.fromkeys(hp) if h not in hcol]
    for h, col in zip(extra, ["#555555", "#AAAAAA", "#222222"]):
        hcol[h] = col
    panel(axs[0, 0], hp, list(HAP_TXT.values()) + extra, hcol, "A  Haplotype", "haplotype")
    sd = ["no copy in a segmental duplication" if not x.get("members_overlapping_sd") else "under half of the copies in segmental duplications" if x["members_overlapping_sd_fraction"] < 0.5
          else "half or more of the copies in segmental duplications" for x in e]
    panel(axs[0, 1], sd, ["no copy in a segmental duplication", "under half of the copies in segmental duplications", "half or more of the copies in segmental duplications"],
          {"no copy in a segmental duplication": "#BDBDBD", "under half of the copies in segmental duplications": "#6BAED6", "half or more of the copies in segmental duplications": "#08519C"},
          "B  Segmental duplications (provisional pairs)", "segmental_duplications")
    def kc(x):
        k = str(x.get("partner_correspondence_classes") or "")
        if not k or k == "nan":
            return "no counterpart cluster assigned"
        if "one-to-many" in k:
            return "one cluster facing several"
        if "rearrangement" in k:
            return "counterpart with internal rearrangement"
        if "concordant" in k:
            return "counterpart at the same position"
        return "unresolved or relocated"
    cc = [kc(x) for x in e]
    panel(axs[1, 0], cc, ["counterpart at the same position", "counterpart with internal rearrangement", "one cluster facing several", "unresolved or relocated", "no counterpart cluster assigned"],
          {"counterpart at the same position": "#BDBDBD", "counterpart with internal rearrangement": "#009E73", "one cluster facing several": "#E69F00",
           "unresolved or relocated": "#CC79A7", "no counterpart cluster assigned": "#000000"}, "C  Counterpart in the other haplotype", "counterpart")
    # D: the two haplotype loci of one family joined (homologous loci are not independent points)
    ax = axs[1, 1]
    ax.scatter(sc[:, 0], sc[:, 1], s=8, color=LIGHT)
    pos = {c: i for i, c in enumerate(ids)}
    n = 0
    for a, b in ctx.S.get("indep_pairs", []):
        if a in pos and b in pos:
            ax.plot([sc[pos[a], 0], sc[pos[b], 0]], [sc[pos[a], 1], sc[pos[b], 1]], color=GREY, lw=0.6, alpha=0.7)
            n += 1
    ax.plot([], [], color=GREY, lw=0.8, label=f"line = the largest homologous cluster pair of a family (n = {n})")
    ax.scatter([], [], s=10, color=LIGHT, label="all clusters of the model")
    ax.set_title("D  Homologous clusters of the two haplotypes", loc="left", fontweight="bold")
    ax.legend(frameon=False, fontsize=9.5, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=1)
    ax.set_xlabel("axis 1")
    ax.set_ylabel("axis 2")
    ax.grid(color=LIGHT, lw=0.5)
    fig.tight_layout(h_pad=2.0)
    save(fig, base, rows, log)


def fig_homolog(ctx, base, log=print):
    pr = pd.DataFrame([r for r in ctx.S["pair_rows"] if r.get("cutoff_key") == "grid_median"])
    cons = pd.DataFrame(ctx.S["cons_rows"])
    if pr.empty:
        return
    ind = {(a, b) for a, b in ctx.S.get("indep_pairs", [])}
    pr = pr[[(a, b) in ind for a, b in zip(pr.cluster_a, pr.cluster_b)]].copy()
    pr["diff"] = (pr.n_a != pr.n_b)
    fig = plt.figure(figsize=(10, 10.8))
    gs = fig.add_gridspec(1, 2, wspace=0.08, left=0.10, right=0.98, top=0.955, bottom=0.60)
    src = []
    for j, (flag, ttl) in enumerate(((False, "same copy number in both haplotypes"), (True, "copy number differs"))):
        ax = fig.add_subplot(gs[0, j])
        d = pr[pr["diff"] == flag].sort_values("d_signed").reset_index(drop=True)
        bot = np.zeros(len(d))
        for k, nm, col in PARTS:
            ax.bar(np.arange(len(d)), d[k], bottom=bot, width=0.86, color=col, label=nm, linewidth=0)
            bot += d[k].values
        ax.set_ylim(0, 1.02)
        ax.set_xlim(-0.8, max(len(d), 1) - 0.2)
        ax.set_xticks([])
        ax.set_xlabel(f"{len(d)} families (one cluster pair each), sorted\n" + ("median distance %.2f (IQR %.2f-%.2f)" % (d.d_signed.median(), d.d_signed.quantile(.25), d.d_signed.quantile(.75)) if len(d) else "no pair"))
        ax.set_title(("A  " if j == 0 else "B  ") + ttl, loc="left", fontweight="bold")
        if j == 0:
            ax.set_ylabel("path distance between the two haplotypes\n(0 = same order of classes and strands)")
            ax.legend(frameon=False, loc="upper left", fontsize=10, handlelength=1.1)
        else:
            ax.set_yticklabels([])
        for r in d.to_dict("records"):
            src.append(dict(panel="A" if j == 0 else "B", family=ctx.name(r["cluster_a"]), copies_gariepinus=r["n_a"], copies_macrocephalus=r["n_b"],
                            counterpart_class=r.get("correspondence_class", ""), **{k: r[k] for k, _, _ in PARTS}, distance=r["d_signed"]))
    ax = fig.add_axes([0.30, 0.115, 0.50, 0.40])
    c = cons[(cons.state == "tested") & (cons.in_test_family)]
    feats = [n for n in F.F_SHAPE if n in set(c.feature)]
    feats.sort(key=lambda n: (F.GROUPS.index(F.F_GROUP[n]), F.F_SHAPE.index(n)))
    yy = np.arange(len(feats))[::-1]
    ax.axvline(1.0, color=INK, lw=0.8)
    ax.text(1.02, len(feats) - 1.0, "NEG- clusters\nre-paired at random", ha="left", va="center", fontsize=9.5, color=INK)
    alpha = 0.05 / max(1, len(feats))
    for sub, col, mk, off in (("copy number equal", "#8C8C8C", "o", 0.17), ("copy number differs", "#000000", "s", -0.17)):
        cs = c[c.subset == sub].set_index("feature")
        xs = [cs.loc[n, "ratio_to_random_pairs"] if n in cs.index else np.nan for n in feats]
        sig = [bool(n in cs.index and cs.loc[n, "kept_between_haplotypes"]) for n in feats]
        npair = int(cs["n_pairs"].max()) if len(cs) else 0
        ax.scatter(xs, yy + off, s=42, marker=mk, facecolor=[col if s else "white" for s in sig], edgecolor=col, lw=1.1, zorder=3, label=f"{sub} ({npair} families)")
        for n, x, s, y in zip(feats, xs, sig, yy):
            src.append(dict(panel="C", feature=NICE[n], feature_group=GROUP_NICE[F.F_GROUP[n]], subset=sub, ratio_to_random_pairs=x, more_alike_than_random=s,
                            p=cs.loc[n, "p_more_alike_than_random_pairs"] if n in cs.index else np.nan, n_families=cs.loc[n, "n_pairs"] if n in cs.index else np.nan))
    ax.set_yticks(yy)
    ax.set_yticklabels([NICE[n] for n in feats], fontsize=10)
    prev = None
    for y, n in zip(yy, feats):
        g = F.F_GROUP[n]
        if g != prev:
            ax.text(1.02, y, GROUP_NICE[g], transform=ax.get_yaxis_transform(), fontsize=9.5, color=GREY, va="center")
            if prev is not None:
                ax.axhline(y + 0.5, color=LIGHT, lw=0.6)
        prev = g
    ax.set_xlabel("difference between the two haplotype clusters of a family,\nrelative to random pairs (below 1 = kept between haplotypes)")
    ax.set_xlim(0, max(1.25, np.nanmax([s["ratio_to_random_pairs"] for s in src if s["panel"] == "C"] + [1.2]) * 1.05))
    ax.set_title("C  Which properties are kept between the haplotypes", loc="left", fontweight="bold")
    ax.grid(axis="x", color=LIGHT, lw=0.5)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, loc="upper left", bbox_to_anchor=(-0.58, -0.17), ncol=2, fontsize=10, title="filled = more alike than random pairs (permutation P, corrected for the number of features)", title_fontsize=9.5)
    save(fig, base, src, log)


def fig_controls(ctx_dir, base, log=print):
    f = os.path.join(ctx_dir, "architecture_control_results.tsv")
    if not os.path.exists(f):
        log("  controls figure skipped: architecture_control_results.tsv not in the run folder")
        return
    d = pd.read_csv(f, sep="\t", comment="#")
    fig = plt.figure(figsize=(10, 10.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.25, 1], hspace=0.38, wspace=1.25, left=0.27, right=0.975, top=0.95, bottom=0.08)
    pos = d[d.control_group == "POS-"]
    ax = fig.add_subplot(gs[0, 0])
    cases = list(dict.fromkeys(pos.case))
    sizes = sorted(pos["size"].unique())
    for i, cs in enumerate(cases):
        for j, s in enumerate(sizes):
            r = pos[(pos.case == cs) & (pos["size"] == s)]
            if len(r):
                r = r.iloc[0]
                ax.scatter(j, len(cases) - 1 - i, s=620, color="#2B6E4F" if r.passed else "white", edgecolor="#2B6E4F", lw=1.4)
                ax.text(j, len(cases) - 1 - i, f"{int(r.n_called)}/{int(r.n_tested)}", ha="center", va="center", fontsize=7.6, color="white" if r.passed else INK)
    ax.set_yticks(range(len(cases)))
    ax.set_yticklabels([c.replace("POS-", "POS- ").replace("_", " ") for c in cases][::-1], fontsize=9.6)
    ax.set_xticks(range(len(sizes)))
    ax.set_xticklabels([str(int(s)) for s in sizes])
    ax.set_xlabel("repeats (or copies) planted")
    ax.set_xlim(-0.6, len(sizes) - 0.4)
    ax.set_ylim(-0.6, len(cases) - 0.4)
    ax.set_title("A  Planted architectures recovered", loc="left", fontweight="bold")
    ax.text(0.0, -0.17, "filled = at least 80 % recovered; open = below", transform=ax.transAxes, fontsize=9.5, color=GREY)
    neg = d[d.control_group == "NEG-"]
    ax = fig.add_subplot(gs[0, 1])
    rows = list(dict.fromkeys(zip(neg.case, neg.statement)))
    for i, (cs, stt) in enumerate(rows):
        for j, s in enumerate(sizes):
            r = neg[(neg.case == cs) & (neg.statement == stt) & (neg["size"] == s)]
            if len(r):
                r = r.iloc[0]
                ax.scatter(j, len(rows) - 1 - i, s=620, color="white" if r.passed else "#B2182B", edgecolor="#555555" if r.passed else "#B2182B", lw=1.4)
                ax.text(j, len(rows) - 1 - i, f"{int(r.n_called)}/{int(r.n_tested)}", ha="center", va="center", fontsize=7.6, color=INK if r.passed else "white")
    ax.set_yticks(range(len(rows)))
    stw = {"module_called": "block called", "lag_supported": "lag recurrence called", "run_supported": "single-gene repetition called",
           "orient_supported": "strand blocks called", "spacing_regular": "regular spacing called"}
    csw = {"NEG-equal_spacing_random_order": "NEG- equal spacing,\nrandom order", "NEG-order_shuffle_same_composition": "NEG- order shuffled",
           "NEG-orientation_shuffle_same_counts": "NEG- strands shuffled", "NEG-random_positions": "NEG- random positions"}
    ax.set_yticklabels([f"{csw.get(c, c)}:\n{stw.get(s, s)}" for c, s in rows][::-1], fontsize=8.6)
    ax.set_xticks(range(len(sizes)))
    ax.set_xticklabels([str(int(s)) for s in sizes])
    ax.set_xlabel("size parameter")
    ax.set_xlim(-0.6, len(sizes) - 0.4)
    ax.set_ylim(-0.6, len(rows) - 0.4)
    ax.set_title("B  False calls", loc="left", fontweight="bold")
    ax.text(0.0, -0.17, "open = at most 5 % called", transform=ax.transAxes, fontsize=9.5, color=GREY)
    dm = d[d.control_group == "POS-damage"].copy()
    dm["kind"] = dm.case.str.replace("POS-damage: ", "")
    dm["level"] = dm.cell.str.extract(r"(\d+(?:\.\d+)?) % per unit")[0].astype(float)
    dm["base"] = dm.cell.str.split(";").str[0]
    for j, kind in enumerate(["units removed", "label noise"]):
        ax = fig.add_subplot(gs[1, j])
        for (b, g), ls, mk in zip(dm[dm.kind == kind].groupby("base"), ["-", "--", ":"], ["o", "s", "^"]):
            g = g.sort_values("level")
            ax.plot(g.level, g.rate, ls=ls, marker=mk, color=INK, lw=1.4, ms=5, label="POS- " + b)
        ax.axhline(0.8, color=GREY, lw=0.7)
        ax.text(20, 0.81, "80 %", ha="right", va="bottom", fontsize=9, color=GREY)
        ax.set_ylim(0, 1.04)
        ax.set_xlabel(("genes removed" if kind == "units removed" else "genes with a wrong class") + " (%)")
        ax.set_ylabel("planted unit still called")
        ax.set_title(("C  " if j == 0 else "D  ") + ("Genes removed" if j == 0 else "Wrong class labels"), loc="left", fontweight="bold")
        ax.legend(frameon=False, fontsize=9, loc="lower left")
    save(fig, base, d, log)


def fig_sensitivity(ctx, base, log=print, compare=None):
    fit = ctx.fit
    ks = sorted(fit["ward"])
    st = pd.DataFrame(fit["stability_rows"])
    fig = plt.figure(figsize=(10, 9.6))
    axs = np.array([[fig.add_axes([0.09, 0.585, 0.38, 0.365]), fig.add_axes([0.60, 0.585, 0.385, 0.365])],
                    [fig.add_axes([0.335, 0.095, 0.215, 0.375]), fig.add_axes([0.775, 0.095, 0.21, 0.375])]])
    ax = axs[0, 0]
    ax.plot(ks, [fit["silhouette"][k] for k in ks], "-o", color=INK, lw=1.6, label="observed clusters")
    for kind, col, nm in (("gaussian", "#8C8C8C", "NEG- one cloud, same correlations"), ("marginal", "#C9A227", "NEG- each feature shuffled alone")):
        q = np.array([[np.percentile(fit["null"][kind][k], p) for p in (5, 50, 95)] for k in ks])
        ax.fill_between(ks, q[:, 0], q[:, 2], color=col, alpha=0.3, lw=0)
        ax.plot(ks, q[:, 1], color=col, lw=1.2, label=nm + " (median, 5-95 %)")
    ax.set_xlabel("number of groups cut from the tree")
    ax.set_ylabel("separation of the groups (mean silhouette)")
    ax.set_title("A  Are there separate groups?", loc="left", fontweight="bold")
    ax.legend(frameon=False, fontsize=8.6, loc="upper right")
    ax = axs[0, 1]
    data = [fit["subsample_ari"][k] for k in ks]
    vp = ax.violinplot(data, positions=ks, widths=0.8, showextrema=False)
    for b in vp["bodies"]:
        b.set_facecolor("#8C8C8C")
        b.set_alpha(0.6)
    ax.scatter(ks, [np.median(x) for x in data], color=INK, s=22, zorder=3, label="median of the subsamples (80 % of the loci each)")
    ax.axhline(ctx.cfg["types_rule"]["min_subsample_ari"], color=GREY, lw=0.7)
    ax.text(ks[-1] + 0.4, ctx.cfg["types_rule"]["min_subsample_ari"] + 0.01, "proposed limit", ha="right", fontsize=9, color=GREY)
    ax.set_ylim(0, 1.03)
    ax.set_xlabel("number of groups cut from the tree")
    ax.set_ylabel("agreement with the full fit\n(adjusted Rand index)")
    ax.set_title("B  Do the groups survive resampling?", loc="left", fontweight="bold")
    ax.legend(frameon=False, fontsize=9.3, loc="lower left")
    ax = axs[1, 0]
    dims = [("feature-group removal", "one feature group\nleft out"), ("threshold / annotation alternative", "one class cut-off, pseudogenes\ncounted, or other scaling rule"),
            ("size-sensitive model (shape features + gene number + span as a ninth group)", "gene number and span\nadded to the model"),
            ("size-matched (fit inside one size stratum)", "fit inside one\nsize class"),
            ("other configuration: average linkage on Gower distance (all predeclared features, missing values left out per pair)", "another distance\nand linkage"),
            ("input set: minimum cluster size (open author decision D01)", "clusters of 3+ instead\nof 5+ genes")]
    yl, rows = [], []
    for i, (dname, nice) in enumerate(dims):
        v = st[(st.dimension == dname) & st.statistic.str.contains("adjusted Rand")]["value"].dropna().values
        if len(v):
            ax.scatter(v, np.full(len(v), len(dims) - 1 - i) + np.linspace(-0.22, 0.22, len(v)), s=12, color="#555555", alpha=0.75)
            ax.plot([np.median(v)] * 2, [len(dims) - 1 - i - 0.32, len(dims) - 1 - i + 0.32], color=INK, lw=2)
        yl.append(f"{nice} (n = {len(v)})")
        rows += [dict(panel="C", dimension=nice, adjusted_rand_index=x) for x in v]
    ax.set_yticks(range(len(dims)))
    ax.set_yticklabels(yl[::-1], fontsize=9.3)
    ax.set_xlim(-0.05, 1.03)
    ax.set_xlabel("agreement with the primary fit\n(adjusted Rand index; dot = one\nconfiguration, bar = median)")
    ax.set_title("C  Sensitivity to settings", loc="right", fontweight="bold")
    ax.grid(axis="x", color=LIGHT, lw=0.5)
    ax = axs[1, 1]
    sa = pd.DataFrame(fit["size_association"])
    sa = sa[sa.kind == "feature"].copy()
    sa["nice"] = sa.variable.map(NICE)
    sa = sa.sort_values("rho_n_members")
    yy = np.arange(len(sa))
    ax.barh(yy, sa.rho_n_members, color="#555555", height=0.7)
    ax.set_yticks(yy)
    ax.set_yticklabels(sa.nice, fontsize=8.4)
    ax.axvline(0, color=INK, lw=0.6)
    ax.set_xlim(-1, 1)
    ax.set_xlabel("rank correlation with\ngene number\n(not a model feature)")
    ax.set_title("D  Effect of size", loc="left", fontweight="bold")
    rows += [dict(panel="A", k=k, silhouette=fit["silhouette"][k], null_gaussian_q95=float(np.percentile(fit["null"]["gaussian"][k], 95)),
                  null_marginal_q95=float(np.percentile(fit["null"]["marginal"][k], 95)), subsample_ari_median=float(np.median(fit["subsample_ari"][k]))) for k in ks]
    rows += [dict(panel="D", feature=r.nice, rho_gene_number=r.rho_n_members, rho_span=r.rho_span) for r in sa.itertuples()]
    save(fig, base, rows, log)


def gallery(ctx, path, max_pages=0, log=print):
    """one page per cluster: the locus to scale, its signed class path, the four statements, the context line. Text is text."""
    S = ctx.S
    ids = sorted(S["units"], key=lambda c: (ctx.name(c).lower(), S["qc"][c]["hap"], c))
    if max_pages:
        ids = ids[:max_pages]
    with PdfPages(path) as pdf:
        for n, c in enumerate(ids, 1):
            fig = plt.figure(figsize=(10, 5.6))
            hp = S["qc"][c]["hap"]
            fig.text(0.03, 0.93, ctx.name(c), fontsize=13, fontweight="bold", color=INK)
            fig.text(0.03, 0.875, f"{HAP_TXT.get(hp, hp)}, {ctx.where(c)} · {int(S['table'][c]['n_members'])} copies · {S['qc'][c]['n_other_genes']} other genes · span {S['qc'][c]['span_bp'] / 1e3:,.0f} kb",
                     fontsize=10.5, color=HAP.get(hp, (INK,))[0])
            fig.text(0.03, 0.835, ctx.context(c), fontsize=8.6, color=GREY)
            fig.text(0.03, 0.80, "cluster calls: " + ctx.rule, fontsize=8, color=GREY)
            ax = fig.add_axes([0.03, 0.57, 0.94, 0.19])
            span, _ = draw_locus(ax, ctx, c, max_label=60)
            ax.set_xlim(-span * 0.005, span * 1.005)
            ax.set_ylim(-0.6, 0.9)
            ax.axis("off")
            ax.plot([0, span], [-0.5, -0.5], color=GREY, lw=0.8)
            ax.text(span, -0.55, f"{span:,.0f} kb", ha="right", va="top", fontsize=9, color=GREY)
            lab = ctx.labels(c)
            pth = P.path_string(S["units"][c], lab)
            lines, cur = [], ""
            for tok in pth.split():
                if len(cur) + len(tok) > 118:
                    lines.append(cur)
                    cur = ""
                cur += tok + " "
            lines.append(cur)
            fig.text(0.03, 0.50, "Path (class and strand of each copy; x = other gene, p = pseudogene record, |N| = assembly gap):", fontsize=9.5, color=INK)
            fig.text(0.03, 0.475, "\n".join(lines[:5]) + ("\n…" if len(lines) > 5 else ""), fontsize=8.8, color=INK, va="top", family="DejaVu Sans Mono")
            st = S["mod"][c][ctx.dk]["statements"]
            mods = [m for m in S["mod"][c][ctx.dk]["modules"] if m["called"]]

            def s3(t, p, sup, why):
                return (f"supported (P = {p:.3f})" if sup else f"not supported (P = {p:.3f})") if t else f"not tested ({why})"
            txt = [f"Single-gene repetition: longest run {st['longest_run']} copies; {s3(st['run_tested'], st['run_p'], st['run_supported'], st['run_reason'])}",
                   "Repeated block: " + ("; ".join(f"{m['kind'].replace('_', ' ')}: unit {m['unit']}, {m['n_repeats']} copies of the unit, {m['members_in_module']} genes (P = {m['order_p']:.3f})" for m in mods)
                                         if mods else ("none called" + (f" ({st['module_reason']})" if st['module_reason'] else ""))),
                   f"Class recurrence at a lag: best lag {st['best_lag']}; {s3(st['lag_tested'], st['lag_p'], st['lag_supported'], st['lag_reason'])}",
                   f"Strand blocks: {s3(st['orient_tested'], st['orient_p'], st['orient_supported'], st['orient_reason'])}",
                   f"Regular spacing: {s3(st['spacing_tested'], st['spacing_p'], st['spacing_regular'], st['spacing_reason'])} (spacing alone never makes a periodic unit)"]
            fig.text(0.03, 0.275, "\n".join(x[:150] for x in txt), fontsize=9.3, color=INK, va="top", linespacing=1.4)
            ka = fig.add_axes([0.03, 0.005, 0.94, 0.075])
            ka.axis("off")
            class_key(ka, 0.0, 1.0, dy=0.34)
            fig.text(0.97, 0.93, f"{n} / {len(ids)}", ha="right", fontsize=9, color=GREY)
            pdf.savefig(fig)
            if n == 1:
                fig.savefig(path[:-4] + "_example_page.png", dpi=200)
            plt.close(fig)
    log(f"  wrote {os.path.basename(path)} ({len(ids)} pages)")


def make_all(run_dir, gallery_max=0, log=print, tag=None, examples=()):
    ctx = Ctx(run_dir)
    ctx.examples = tuple(examples)
    fd = os.path.join(run_dir, "figures")
    os.makedirs(fd, exist_ok=True)
    tag = tag or "2026-11-30"
    if "pca" in ctx.fit:
        fig_main(ctx, os.path.join(fd, f"Fig_cluster_architecture_ordination_and_loci_{tag}"), log)
        fig_overlays(ctx, os.path.join(fd, f"Fig_cluster_architecture_overlays_{tag}"), log)
        fig_sensitivity(ctx, os.path.join(fd, f"FigS_cluster_architecture_sensitivity_{tag}"), log)
    fig_homolog(ctx, os.path.join(fd, f"Fig_cluster_architecture_homologous_comparison_{tag}"), log)
    fig_controls(run_dir, os.path.join(fd, f"FigS_cluster_architecture_controls_{tag}"), log)
    if gallery_max >= 0:
        gallery(ctx, os.path.join(fd, f"Gallery_cluster_paths_one_page_per_cluster_{tag}.pdf"), gallery_max, log)
    return ctx

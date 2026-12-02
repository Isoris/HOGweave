"""Lane L104 step 6: organisation strips of the TRIM16-like locus (unit clusters TRIM-G06 on Gar LG02, TRIM-M13 on Mac LG08).

    python -B fig_trim16_strips.py

One strip figure per haplotype (copies in genomic order in two rows, strand arrows, colour + letter = sequence class, tree-group
label H1-H5 above, brackets under called modules, sub-array boundaries / the long step, intra-cluster SD pairs of lane L95 as
arcs) and one paired figure. PNG 600 dpi + PDF + VALUES_SHOWN.tsv each. DRAFT, not placed. Categorical colours: the validated
default palette of the dataviz skill, fixed order (most frequent class first over both haplotypes), same class = same colour
in every figure; the class letter is printed in the arrow, so identity is never colour alone."""
import collections
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                     # noqa: E402
from matplotlib.patches import Polygon, Rectangle, Arc   # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import l104_paths as L                              # noqa: E402
import fixround_lib as FX                           # noqa: E402

PAL = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
GREY, INK, INK2 = "#b9b9b9", "#191919", "#666666"
HLAB = {"N12.g6e6bd0fd": "H1", "N12.g5066a197": "H2", "N12.g0b5fb9f4": "H3", "N12.g63708454": "H4", "N12.g6ad485ef": "H5"}
LOCI = {"Gar": ("TRIM-G06", "C. gariepinus haplotype, LG02"), "Mac": ("TRIM-M13", "C. macrocephalus haplotype, LG08")}
SIZES = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L22_FC10_2026-12-01\record_2026-12-01\R2_fig3C_TRIM16_LG02_LG08\Fig3C_DRAFT_main_facet_full_width_2026-12-01_SIZES_per_copy.tsv"
OUT = os.path.join(L.RES, "figures")
STAMP = "DRAFT, not placed"
SDTXT = "provisional, SD pairs not frozen"
plt.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42, "svg.fonttype": "none"})


def load():
    gp = collections.defaultdict(list)
    for r in L.read_tsv(os.path.join(L.RES, f"organisation_gene_path_UNITS_{L.DATE}.tsv")):
        gp[r["cluster_id"]].append(r)
    mods = collections.defaultdict(list)
    for r in L.read_tsv(os.path.join(L.RES, f"organisation_modules_UNITS_{L.DATE}.tsv")):
        mods[r["cluster_id"]].append(r)
    sub = collections.defaultdict(list)
    for r in L.read_tsv(os.path.join(L.ADD, "cluster_subarrays.tsv")):
        if r["segmentation"] == "spacing":
            sub[r["cluster_id"]].append(r)
    bnd = {r["cluster_id"]: r for r in L.read_tsv(os.path.join(L.ADD, "cluster_spacing_boundaries.tsv"))}
    sdp = collections.defaultdict(list)
    for r in L.read_tsv(os.path.join(L.ADD, "cluster_intra_sd_pairs.tsv")):
        sdp[r["cluster_id"]].append(r)
    per = {r["cluster_id"]: r for r in L.read_tsv(os.path.join(L.RES, f"organisation_per_cluster_UNITS_{L.DATE}.tsv"))}
    # TRIM16-like copies of record (44 Gar / 40 Mac) = members of the cluster table of record, union of the three TRIM16-like labels over the locus (rule of lanes L61 / L77 / L90, decision H58)
    named = set()
    for r in L.read_tsv(os.path.join(L.L21, "RESULTS", "inputs_derived", "clusters_bp_gap_500kb_v1.0.2_2026-12-01.tsv")):
        if r["gfc_id"] in ("GFC007", "GFC008", "GFC009") and ((r["chrom"] == "C_gar_LG02" and int(r["end"]) >= 3770000 and int(r["start"]) <= 5570000) or (r["chrom"] == "C_mac_LG08" and int(r["end"]) >= 40850000 and int(r["start"]) <= 42050000)):
            named |= {r["hap"] + ":" + g for g in r["gids"].split(";")}
    return gp, mods, sub, bnd, sdp, per, named


def locus(cid, gp, mods, sub, bnd, sdp, named):
    path = sorted(gp[cid], key=lambda r: int(r["order"]))
    mem, others, nested = [], [], []
    n_between = 0
    for r in path:
        if r["unit_kind"] == "member":
            if mem:
                mem[-1]["others_after"] = n_between
            mem.append(dict(r, k=len(mem) + 1, others_after=0, named=r["copy_id"] in named, ann=r.get("strand_source", "").startswith("strand from the annotation"), H=HLAB.get(r["tree_group"], "")))
            n_between = 0
        elif r["unit_kind"] == "other_gene" and r["copy_category"].startswith("copy of record"):
            if mem:
                mem[-1]["record_copy_after"] = r["gene_id"]            # fix round C5: a copy of record that is not a unit member
            nested.append(r)
        elif r["unit_kind"] == "other_gene":
            n_between += 1
            others.append(r)
    step_genes = []
    b0 = bnd.get(cid, {})
    if b0.get("spacing_structure") == "one long step":
        k0 = int(float(b0["boundary_step"]))
        lo_, hi_ = int(mem[k0 - 1]["end"]), int(mem[k0]["start"])
        step_genes = [r["gene_id"] for r in path if r["unit_kind"] == "other_gene" and int(r["start"]) > lo_ and int(r["end"]) < hi_]
        flanks = (mem[k0 - 1]["gene_id"], mem[k0]["gene_id"])
    else:
        flanks = ()
    called = [m for m in mods.get(cid, []) if m["called"] == "True"]
    seg = sorted(sub.get(cid, []), key=lambda r: int(r["segment"]))
    bounds = [int(s["last_member_order"]) for s in seg[:-1]] if len(seg) > 1 else []
    b = bnd.get(cid, {})
    long_step = None
    if b and b.get("spacing_structure") == "one long step":
        long_step = dict(after=int(float(b["boundary_step"])), bp=int(float(b["boundary_step_bp"])), others=b.get("other_genes_in_step", ""), q=b.get("q_position_null", ""))
    return dict(cid=cid, mem=mem, called=called, bounds=bounds, long_step=long_step, sd=sdp.get(cid, []), bnd=b, n_other=len(others), nested=nested, step_genes=step_genes, flanks=flanks,
                tested=[m for m in mods.get(cid, []) if m.get("module_P_nominal", "") not in ("", "nan")])


def xpos_of(mem, bp):
    """fractional copy order of a genomic position (interpolated between copy midpoints)"""
    mids = [(int(m["start"]) + int(m["end"])) / 2 for m in mem]
    if bp <= mids[0]:
        return 1.0
    if bp >= mids[-1]:
        return float(len(mem))
    for i in range(len(mids) - 1):
        if mids[i] <= bp <= mids[i + 1]:
            return i + 1 + (bp - mids[i]) / max(1.0, mids[i + 1] - mids[i])
    return float(len(mem))


def arrow(ax, x, y, strand, face, edge=INK, w=0.82, h=0.5, lw=0.6, hatch=None):
    a, b = x - w / 2, x + w / 2
    t = 0.3
    if strand == "+":
        pts = [(a, y - h / 2), (b - t, y - h / 2), (b, y), (b - t, y + h / 2), (a, y + h / 2)]
    elif strand == "-":
        pts = [(b, y - h / 2), (a + t, y - h / 2), (a, y), (a + t, y + h / 2), (b, y + h / 2)]
    else:
        pts = [(a, y - h / 2), (b, y - h / 2), (b, y + h / 2), (a, y + h / 2)]
    ax.add_patch(Polygon(pts, closed=True, facecolor=face, edgecolor=edge, linewidth=lw, hatch=hatch, joinstyle="miter"))


def colours(loci):
    cnt = collections.Counter()
    for d in loci.values():
        for m in d["mem"]:
            if m["label_path"] != "no sequence class":
                cnt[m["label_path"]] += 1
    multi = [c for c, n in sorted(cnt.items(), key=lambda t: (-t[1], t[0])) if n >= 2]
    col = {c: PAL[i] for i, c in enumerate(multi[:8])}
    return col, cnt, multi


def face_of(m, col):
    if m["label_path"] == "no sequence class":
        return "white"
    return col.get(m["label_path"], GREY)


def text_ink(face):
    return "white" if face in ("#257de0", "#008a17", "#6a4ce2", "#ec4647") else INK


def strip(hap, d, col, cnt, per, values):
    mem = d["mem"]
    n = len(mem)
    brk = math.ceil(n / 2)
    if d["long_step"] and n * 0.3 <= d["long_step"]["after"] <= n * 0.7:
        brk = d["long_step"]["after"]
    rows = [mem[:brk], mem[brk:]]
    width = max(len(r) for r in rows)
    fig = plt.figure(figsize=(7.4, 6.15))
    ax = fig.add_axes([0.012, 0.01, 0.976, 0.905])
    ax.set_xlim(0.2, width + 0.8)
    ax.set_ylim(-6.0, 9.9)
    ax.axis("off")
    Y = [7.75, 4.55]
    rowof = {}
    for ri, row in enumerate(rows):
        y = Y[ri]
        for j, m in enumerate(row, 1):
            rowof[m["k"]] = (ri, j)
            fc = face_of(m, col)
            arrow(ax, j, y, m["strand_chrom"], fc, hatch=None)
            if m["label_path"] != "no sequence class":
                ax.text(j + (0.06 if m["strand_chrom"] == "-" else -0.06 if m["strand_chrom"] == "+" else 0), y - 0.01, m["label_path"], ha="center", va="center", fontsize=5.6 if len(m["label_path"]) > 1 else 6.6, color=text_ink(fc), fontweight="bold")
            if m["H"]:
                ax.text(j, y + 0.47, m["H"], ha="center", va="bottom", fontsize=6.4, color=INK, fontweight="bold" if m["H"] != "H1" else "normal")
            ax.text(j, y - 0.5, str(m["k"]) + ("*" if m["ann"] else ""), ha="center", va="top", fontsize=5.6, color=INK2)
            if m["others_after"] and j < len(row):
                ax.plot([j + 0.5, j + 0.5], [y - 0.36, y + 0.36], color=GREY, lw=1.6, solid_capstyle="butt", zorder=0)
            if m.get("record_copy_after"):
                ax.plot([j + 0.5], [y + 0.52], marker="D", ms=4.2, mfc="white", mec=INK, mew=0.8, lw=0, zorder=5)
                values.append(dict(figure=f"strip_{hap}", record="copy of record, not a unit member (nested record)", order_in_cluster=f"after copy {m['k']}", gene_id=m["record_copy_after"], note="diamond; not counted among the other genes"))
            values.append(dict(figure=f"strip_{hap}", record="copy", row=ri + 1, order_in_cluster=m["k"], copy_id=m["copy_id"], gene_id=m["gene_id"], chrom=m["chrom"], start=m["start"], end=m["end"], strand=m["strand_chrom"],
                               sequence_class=m["label_path"], class_copies_in_both_loci=cnt.get(m["label_path"], ""), colour=fc, tree_group=m["tree_group"], tree_group_label=m["H"], group_kind=m["group_kind"],
                               has_gene_model=m["has_gene_model"], other_genes_before_next_copy=m["others_after"], in_cluster_table_of_record_TRIM16like="yes" if m["named"] else "no", note="strand from the annotation record (copies.tsv records none)" if m["ann"] else ""))
        ax.text(0.55, y - 1.02, f"{int(row[0]['start']) / 1e6:.2f} Mb", ha="left", va="top", fontsize=6.6, color=INK2)
        ax.text(len(row) + 0.45, y - 1.02, f"{int(row[-1]['end']) / 1e6:.2f} Mb", ha="right", va="top", fontsize=6.6, color=INK2)
        ax.text(len(row) / 2 + 0.5, y - 1.02, f"copies {row[0]['k']} to {row[-1]['k']} in genomic order (number under each copy)", ha="center", va="top", fontsize=6.6, color=INK2)

    def vline(after, style, label, colr):
        ri, j = rowof[after]
        y = Y[ri]
        ax.plot([j + 0.5, j + 0.5], [y - 0.75, y + 1.15], color=colr, lw=1.1, ls=style, zorder=3)
        ax.text(j + 0.5, y + 1.2, label, ha="right" if j > len(rows[ri]) - 6 else "center", va="bottom", fontsize=6.4, color=colr)
    same = d["long_step"] and d["long_step"]["after"] in d["bounds"]
    for b in d["bounds"]:
        if not (same and b == d["long_step"]["after"]):
            vline(b, (0, (4, 2)), "sub-array boundary", INK)
        values.append(dict(figure=f"strip_{hap}", record="sub-array boundary (spacing segments)", order_in_cluster=b, note="after this copy"))
    if d["long_step"]:
        ls = d["long_step"]
        vline(ls["after"], (0, (1, 1.2)), ("sub-array boundary = " if same else "") + f"long step {ls['bp'] / 1e3:.0f} kb, {ls['others']} other genes", "#8B0000")
        values.append(dict(figure=f"strip_{hap}", record="one long step (spacing boundary, position null)", order_in_cluster=ls["after"], note=f"after this copy; {ls['bp']} bp; other genes {ls['others']}; q position null {ls['q']}"))
    # called modules: brackets under the copies
    for mi, m in enumerate(d["called"]):
        try:
            a, b = int(float(m["first_member_order"])), int(float(m["last_member_order"]))
        except ValueError:
            values.append(dict(figure=f"strip_{hap}", record="called block without member range (longest single-class run)", note=f"{m['kind']}: {m['unit']} x{m['n_repeats']}"))
            continue
        for ri in (0, 1):
            ks = [k for k in range(a, b + 1) if rowof[k][0] == ri]
            if not ks:
                continue
            j0, j1 = rowof[ks[0]][1], rowof[ks[-1]][1]
            yb = Y[ri] - 1.5 - 0.42 * mi
            ax.plot([j0 - 0.4, j0 - 0.4, j1 + 0.4, j1 + 0.4], [yb + 0.14, yb, yb, yb + 0.14], color=INK, lw=0.9)
            ax.text((j0 + j1) / 2, yb - 0.06, f"candidate module, copies {a}-{b}: {m['unit_shown']} x{m['n_repeats']} (nc = copy without sequence class)", ha="center", va="top", fontsize=6.0, color=INK)
            ax.text((j0 + j1) / 2, yb - 0.42, f"order test: nominal P {float(m['module_P_nominal']):.2g} (199 draws), BH q {float(m['module_q_BH']):.2g} over the order tests of the run; {m['unit_copies_agreement']}", ha="center", va="top", fontsize=6.0, color=INK)
        values.append(dict(figure=f"strip_{hap}", record="candidate module (bracket)", order_in_cluster=f"{a}-{b}", note=m["call_wording"]))
    # SD pairs
    for si, p in enumerate(d["sd"], 1):
        x1 = xpos_of(mem, (int(p["copy1_start0"]) + int(p["copy1_end"])) / 2)
        x2 = xpos_of(mem, (int(p["copy2_start0"]) + int(p["copy2_end"])) / 2)
        k1, k2 = min(n, max(1, round(x1))), min(n, max(1, round(x2)))
        (r1, j1), (r2, j2) = rowof[k1], rowof[k2]
        j1 += x1 - k1
        j2 += x2 - k2
        if r1 == r2:
            w = max(abs(j2 - j1), 0.5)
            ax.add_patch(Arc(((j1 + j2) / 2, Y[r1] + 0.95), w, min(1.9, 0.5 + 0.12 * w) * 2, theta1=0, theta2=180, color="#6a4ce2", lw=1.0))
        else:
            for r_, j_ in ((r1, j1), (r2, j2)):
                ax.plot([j_, j_], [Y[r_] + 0.95, Y[r_] + 1.6], color="#6a4ce2", lw=1.0)
                ax.text(j_, Y[r_] + 1.63, f"SD pair {si}", ha="center", va="bottom", fontsize=6.0, color=INK)
        values.append(dict(figure=f"strip_{hap}", record="intra-cluster SD pair (arc)", order_in_cluster=f"{x1:.2f} to {x2:.2f}", note=f"{p['pair_id']}; {p['pair_class']}; end 1 {int(p['copy1_start0']) + 1}-{p['copy1_end']}; end 2 {int(p['copy2_start0']) + 1}-{p['copy2_end']}; {SDTXT}"))
    # ---- legend (lower band of the panel, free of data)
    lx, ly = 0.55, 1.75
    ax.add_patch(Rectangle((0.35, -5.9), width + 0.3, 8.05, facecolor="white", edgecolor=GREY, lw=0.6))
    used = [c for c in col if any(m["label_path"] == c for m in mem)]
    nsing = sum(1 for m in mem if m["label_path"] != "no sequence class" and m["label_path"] not in col)
    nnc = sum(1 for m in mem if m["label_path"] == "no sequence class")
    nsq = sum(1 for m in mem if m["strand_chrom"] not in ("+", "-"))
    fs = 6.2
    X = FX.extra()
    up, cp = X["unit_pools"]["TRIM"], X["cluster_pool"][d["cid"]]
    ax.text(lx, ly, f"One arrow = one copy of the unit cluster ({n}); arrow direction = strand. Colour and letter = sequence class: local protein alignment (Smith-Waterman,", fontsize=fs, va="center", color=INK)
    ax.text(lx, ly - 0.5, f"BLOSUM62), identity >= 0.7 and coverage of the longer protein >= 0.5, complete linkage; pool = the {up['copies']} member copies ({up['with_protein']} with a protein) of the", fontsize=fs, va="center", color=INK)
    ax.text(lx, ly - 1.0, f"38 TRIM unit clusters, both haplotypes. Another pool gives other classes (this cluster alone: {cp['classes_cluster_pool']} classes, largest {cp['largest_class_cluster_pool']}). Copies in this cluster in brackets:", fontsize=fs, va="center", color=INK)
    step = (width - 0.6) / 6
    items = [(col[c], c, f"class {c} ({sum(1 for m in mem if m['label_path'] == c)})", "+") for c in used]
    nrow = math.ceil(len(items) / 6)
    pos = [(lx + 0.35 + (i % 6) * step, ly - 1.6 - 0.55 * (i // 6)) for i in range(len(items))]
    items += [(GREY, "", f"class with one copy in the two loci ({nsing})", "+"), ("white", "", f"no sequence class: no protein ({nnc})", "+"), ("white", "", f"square = copy without strand ({nsq})", ".")]
    pos += [(lx + 0.35, ly - 1.6 - 0.55 * nrow), (lx + 0.35 + 2.35 * step, ly - 1.6 - 0.55 * nrow), (lx + 0.35 + 4.3 * step, ly - 1.6 - 0.55 * nrow)]
    for (fc, lt, txt, sd_), (x, y) in zip(items, pos):
        arrow(ax, x, y, sd_, fc, w=0.7, h=0.36)
        if lt:
            ax.text(x - 0.05, y, lt, ha="center", va="center", fontsize=5.0 if len(lt) > 1 else 5.6, color=text_ink(fc), fontweight="bold")
        ax.text(x + 0.48, y, txt, ha="left", va="center", fontsize=fs, color=INK)
    y2 = ly - 1.6 - 0.55 * (nrow + 1)
    hs = collections.Counter(m["H"] for m in mem if m["H"])
    ax.text(lx, y2, "Above a copy: tree group at the ancestor of the two haplotypes, " + ", ".join(f"{h} ({hs[h]})" for h in sorted(hs)) + f"; no label = not in H1-H5 ({n - sum(hs.values())}).", fontsize=fs, va="center", color=INK)
    ax.text(lx, y2 - 0.5, "H1 and H5 are residual groups (may hold more than one ancestral gene).", fontsize=fs, va="center", color=INK)
    y3 = y2 - 1.05
    xm = lx + width * 0.5
    ax.plot([lx + 0.1, lx + 0.1], [y3 - 0.2, y3 + 0.2], color=GREY, lw=1.6)
    ax.text(lx + 0.3, y3, f"grey bar = other gene(s) between two copies ({d['n_other']} in the span)", fontsize=fs, va="center", color=INK)
    if d["nested"]:
        ax.plot([lx + width * 0.42], [y3], marker="D", ms=4.2, mfc="white", mec=INK, mew=0.8, lw=0)
        ax.text(lx + width * 0.42 + 0.35, y3, f"diamond = {d['nested'][0]['gene_id']}: copy of record, not a unit member (nested record)", fontsize=fs, va="center", color=INK)
    y3 -= 0.55
    ax.plot([lx, lx, lx + 0.9, lx + 0.9], [y3 + 0.1, y3 - 0.08, y3 - 0.08, y3 + 0.1], color=INK, lw=0.9)
    if d["called"]:
        ax.text(lx + 1.1, y3, f"bracket = candidate module ({len(d['called'])}): nominal order test, not supported after correction over the order tests of the run", fontsize=fs, va="center", color=INK)
    else:
        ax.text(lx + 1.1, y3, "bracket = candidate module (0): order tests of this cluster tested, not called (" + "; ".join(f"{FX.KIND.get(m['kind'], m['kind'])} P {float(m['module_P_nominal']):.3g}" for m in d["tested"]) + ")", fontsize=fs, va="center", color=INK)
    y4 = y3 - 0.55
    ax.plot([lx + 0.1, lx + 0.1], [y4 - 0.2, y4 + 0.2], color=INK, lw=1.1, ls=(0, (4, 2)))
    ax.text(lx + 0.3, y4, f"dashed = sub-array boundary, spacing ({len(d['bounds'])}; drawn dotted where it is the long step)", fontsize=fs, va="center", color=INK)
    ax.plot([xm + 3.5 * width / 29] * 2, [y4 - 0.2, y4 + 0.2], color="#8B0000", lw=1.1, ls=(0, (1, 1.2)))
    ax.text(xm + 3.5 * width / 29 + 0.2, y4, f"dotted = one long step ({1 if d['long_step'] else 0})", fontsize=fs, va="center", color=INK)
    y5 = y4 - 0.55
    ax.add_patch(Arc((lx + 0.45, y5 - 0.15), 0.9, 0.7, theta1=0, theta2=180, color="#6a4ce2", lw=1.0))
    ax.text(lx + 1.1, y5, f"arc = SD pair with both ends inside the cluster ({len(d['sd'])}); {SDTXT}", fontsize=fs, va="center", color=INK)
    cid = d["cid"]
    nann = sum(1 for m in mem if m["ann"])
    ax.text(lx, y5 - 0.55, f"* after a copy number = strand from the annotation record, copies.tsv records none ({nann}).", fontsize=fs, va="center", color=INK)
    ax.text(lx, y5 - 1.05, f"Strand runs {per[cid]['l104__strand_runs_counted_here']}"
            + (f" (the copy without strand is skipped; {per[cid]['l104__strand_runs_if_a_copy_without_strand_is_its_own_run']} if it is its own run)" if nsq else "")
            + f"; {per[cid]['l104__strand_runs_without_the_members_with_annotation_strand']} without the * copies", fontsize=fs, va="center", color=INK)
    values.append(dict(figure=f"strip_{hap}", record="strand runs", note=f"{per[cid]['l104__strand_runs_counted_here']} with all copies that have a strand; {per[cid]['l104__strand_runs_without_the_members_with_annotation_strand']} without the {nann} copies whose strand comes from the annotation record; "
                       f"TRIM16-like copies of the cluster table of record among the members: {sum(1 for m in mem if m['named'])}"))
    fig.text(0.015, 0.978, f"TRIM16-like locus, {LOCI[hap][1]}: organisation of unit cluster {cid}", fontsize=9.2, fontweight="bold", va="top", color=INK)
    fig.text(0.015, 0.938, f"{mem[0]['chrom']}:{int(mem[0]['start']) / 1e6:.2f}-{int(mem[-1]['end']) / 1e6:.2f} Mb; strand runs: {per[cid]['strand_runs']}", fontsize=6.6, va="top", color=INK2)
    fig.text(0.988, 0.942, STAMP, fontsize=8.6, fontweight="bold", va="top", ha="right", color="#8B0000")
    return fig


def paired(loci, col, cnt, values):
    fig = plt.figure(figsize=(7.4, 4.7))
    ax = fig.add_axes([0.012, 0.01, 0.976, 0.88])
    wmax = max(len(d["mem"]) for d in loci.values())
    ax.set_xlim(-0.5, wmax + 1.5)
    ax.set_ylim(-7.75, 6.3)
    ax.axis("off")
    Y = {"Gar": 4.2, "Mac": 0.9}
    xs = {}
    for hap, d in loci.items():
        y = Y[hap]
        off = (wmax - len(d["mem"])) / 2
        for m in d["mem"]:
            x = m["k"] + off
            xs[(hap, m["k"])] = x
            fc = face_of(m, col)
            arrow(ax, x, y, m["strand_chrom"], fc, w=0.86, h=0.62, lw=0.4)
            if m["label_path"] != "no sequence class":
                ax.text(x, y - 0.01, m["label_path"], ha="center", va="center", fontsize=3.3 if len(m["label_path"]) > 1 else 4.6, color=text_ink(fc), fontweight="bold")
            if m.get("record_copy_after"):
                ax.plot([x + 0.5], [y + (-0.62 if hap == "Gar" else 0.62)], marker="D", ms=3.6, mfc="white", mec=INK, mew=0.8, lw=0, zorder=5)
            if m["H"] and m["H"] != "H1":
                lift = 0.42 if m["H"] in ("H3",) else 0.0          # H3 sits beside H4 / H2: one step further out
                ax.text(x, y + (0.5 + lift if hap == "Gar" else -0.5 - lift), m["H"], ha="center", va="bottom" if hap == "Gar" else "top", fontsize=7.0, fontweight="bold", color=INK)
            if m["ann"]:
                ax.text(x, y + (-0.62 if hap == "Gar" else 0.5), "*", ha="center", va="center", fontsize=8, color=INK)
            if m["H"] == "H1":
                ax.plot([x], [y + (0.52 if hap == "Gar" else -0.52)], marker="o", ms=2.0, color=INK, lw=0)
            values.append(dict(figure="paired", record="copy", row=hap, order_in_cluster=m["k"], copy_id=m["copy_id"], gene_id=m["gene_id"], chrom=m["chrom"], start=m["start"], end=m["end"], strand=m["strand_chrom"],
                               sequence_class=m["label_path"], class_copies_in_both_loci=cnt.get(m["label_path"], ""), colour=fc, tree_group=m["tree_group"], tree_group_label=m["H"], group_kind=m["group_kind"], has_gene_model=m["has_gene_model"]))
        for b, style, colr in [(x_, (0, (4, 2)), INK) for x_ in d["bounds"] if not (d["long_step"] and x_ == d["long_step"]["after"])] + ([(d["long_step"]["after"], (0, (1, 1.2)), "#8B0000")] if d["long_step"] else []):
            ax.plot([b + off + 0.5] * 2, [y - 0.62, y + 0.62], color=colr, lw=1.1, ls=style, zorder=3)
        for p in d["sd"]:
            x1 = xpos_of(d["mem"], (int(p["copy1_start0"]) + int(p["copy1_end"])) / 2) + off
            x2 = xpos_of(d["mem"], (int(p["copy2_start0"]) + int(p["copy2_end"])) / 2) + off
            w = max(abs(x2 - x1), 0.6)
            ax.add_patch(Arc(((x1 + x2) / 2, y + (0.75 if hap == "Gar" else -0.75)), w, min(1.6, 0.6 + 0.05 * w), theta1=0 if hap == "Gar" else 180, theta2=180 if hap == "Gar" else 360, color="#6a4ce2", lw=1.0))
        nm = LOCI[hap][1]
        ax.text(-0.3, y + (1.75 if hap == "Gar" else -1.75), f"{nm}, {d['cid']}: {len(d['mem'])} copies, {d['mem'][0]['chrom'].split('_')[-1]} {int(d['mem'][0]['start']) / 1e6:.2f}-{int(d['mem'][-1]['end']) / 1e6:.2f} Mb",
                fontsize=7.6, va="center", color=INK, fontweight="bold")
    # links: tree groups with one copy on each haplotype
    for h in ("H2", "H3", "H4"):
        a = [m["k"] for m in loci["Gar"]["mem"] if m["H"] == h]
        b = [m["k"] for m in loci["Mac"]["mem"] if m["H"] == h]
        for i in a:
            for j in b:
                ax.plot([xs[("Gar", i)], xs[("Mac", j)]], [Y["Gar"] - 0.36, Y["Mac"] + 0.36], color=INK2, lw=0.8, zorder=0)
                values.append(dict(figure="paired", record=f"link: tree group {h}", order_in_cluster=f"Gar {i} - Mac {j}"))
    multi = [c for c in col if any(m["label_path"] == c for d in loci.values() for m in d["mem"])]
    ax.add_patch(Rectangle((-0.3, -7.65), wmax + 1.6, 6.1, facecolor="white", edgecolor=GREY, lw=0.6))
    up = FX.extra()["unit_pools"]["TRIM"]
    ax.text(0, -1.85, "One arrow = one copy, in genomic order; arrow direction = strand. Colour and letter = sequence class: local protein alignment", fontsize=6.3, va="center", color=INK)
    ax.text(0, -2.3, f"(Smith-Waterman, BLOSUM62), identity >= 0.7 and coverage of the longer protein >= 0.5, complete linkage, pool = {up['copies']} member copies", fontsize=6.3, va="center", color=INK)
    ax.text(0, -2.75, f"({up['with_protein']} with a protein) of the 38 TRIM unit clusters, both haplotypes; another pool gives other classes. Copies Gar / Mac in brackets:", fontsize=6.3, va="center", color=INK)
    items = [(col[c], f"class {c} ({sum(1 for m in loci['Gar']['mem'] if m['label_path'] == c)} / {sum(1 for m in loci['Mac']['mem'] if m['label_path'] == c)})") for c in multi]
    g = lambda hap, f: sum(1 for m in loci[hap]["mem"] if f(m))                                                    # noqa: E731
    items += [(GREY, f"one copy in the two loci ({g('Gar', lambda m: m['label_path'] != 'no sequence class' and m['label_path'] not in col)} / {g('Mac', lambda m: m['label_path'] != 'no sequence class' and m['label_path'] not in col)})"),
              ("white", f"no sequence class ({g('Gar', lambda m: m['label_path'] == 'no sequence class')} / {g('Mac', lambda m: m['label_path'] == 'no sequence class')})")]
    items += [("white", f"square = copy without strand ({g('Gar', lambda m: m['strand_chrom'] not in ('+', '-'))} / {g('Mac', lambda m: m['strand_chrom'] not in ('+', '-'))})")]
    step = (wmax + 0.8) / 4
    for i, (fc, txt) in enumerate(items):
        x = 0.5 + (i % 4) * step
        y = -3.3 - 0.5 * (i // 4)
        arrow(ax, x, y, "." if txt.startswith("square") else "+", fc, w=1.3, h=0.34, lw=0.4)
        ax.text(x + 0.95, y, txt, ha="left", va="center", fontsize=6.3, color=INK)
    y2 = -3.3 - 0.5 * math.ceil(len(items) / 4)
    ax.plot([0.3], [y2], marker="o", ms=2.0, color=INK, lw=0)
    ax.text(0.8, y2, f"dot = tree group H1, a residual group (may hold more than one ancestral gene): {g('Gar', lambda m: m['H'] == 'H1')} / {g('Mac', lambda m: m['H'] == 'H1')} copies; H2-H5 written; H5 is a residual group too", fontsize=6.3, va="center", color=INK)
    ax.plot([0.0, 0.6], [y2 - 0.5, y2 - 0.5], color=INK2, lw=0.8)
    ax.text(0.8, y2 - 0.5, "grey line = the two copies of one tree group (H2, H3, H4), one per haplotype", fontsize=6.3, va="center", color=INK)
    y3 = y2 - 1.0
    nsd = sum(len(d["sd"]) for d in loci.values())
    nls = sum(1 for d in loci.values() if d["long_step"])
    ax.plot([0.3, 0.3], [y3 - 0.17, y3 + 0.17], color="#8B0000", lw=1.1, ls=(0, (1, 1.2)))
    ga, ma = loci["Gar"], loci["Mac"]
    same_gap = bool(ga["step_genes"]) and ga["step_genes"] == list(reversed(ma["step_genes"])) and set(ga["flanks"]) == set(ma["flanks"])
    print("long step: Gar genes", ga["step_genes"], "flanks", ga["flanks"], "| Mac genes", ma["step_genes"], "flanks", ma["flanks"], "| one homologous gap (same genes, reversed order, same flanks):", same_gap)
    gap_txt = ""
    if same_gap:
        ax.text(0.8, y3 - 0.5, f"The two long steps are one homologous gap: the same {len(ga['step_genes'])} other genes, in reversed order, between {ga['flanks'][0]} and {ga['flanks'][1]} in both haplotypes.", fontsize=6.3, va="center", color=INK)
    ax.text(0.8, y3, f"dotted = one long step, also the only sub-array boundary by spacing ({nls}); each haplotype is drawn in its own coordinate direction" + gap_txt, fontsize=6.3, va="center", color=INK)
    values.append(dict(figure="paired", record="long steps of the two haplotypes", note=f"same other genes in reversed order and same flanking copies: {same_gap}; Gar {', '.join(ga['step_genes'])} between {' and '.join(ga['flanks'])}; Mac {', '.join(ma['step_genes'])} between {' and '.join(ma['flanks'])}"))
    y3 -= 1.0 if same_gap else 0.5
    ax.add_patch(Arc((0.5, y3 - 0.12), 1.6, 0.5, theta1=0, theta2=180, color="#6a4ce2", lw=1.0))
    ax.text(1.6, y3, f"arc = SD pair, both ends inside ({nsd}); {SDTXT}", fontsize=6.3, va="center", color=INK)
    if ga["nested"]:
        ax.plot([wmax * 0.5], [y3], marker="D", ms=3.6, mfc="white", mec=INK, mew=0.8, lw=0)
        ax.text(wmax * 0.5 + 0.5, y3, f"diamond = {ga['nested'][0]['gene_id']}: copy of record, not a unit member (nested record)", fontsize=6.3, va="center", color=INK)
    ax.text(0.3, y3 - 0.5, "*", fontsize=8, va="center", ha="center", color=INK)
    ax.text(0.8, y3 - 0.5, f"= strand from the annotation record, copies.tsv records none ({g('Gar', lambda m: m['ann'])} / {g('Mac', lambda m: m['ann'])})", fontsize=6.3, va="center", color=INK)
    fig.text(0.015, 0.975, "TRIM16-like locus: organisation of the two unit clusters, C. gariepinus above C. macrocephalus", fontsize=9.6, fontweight="bold", va="top", color=INK)
    fig.text(0.988, 0.93, STAMP, fontsize=9.0, fontweight="bold", va="top", ha="right", color="#8B0000")
    return fig


def save(fig, name, values):
    os.makedirs(OUT, exist_ok=True)
    base = os.path.join(OUT, name)
    fig.savefig(base + ".png", dpi=600)
    fig.savefig(base + ".pdf")
    plt.close(fig)
    cols = ["figure", "record", "row", "order_in_cluster", "copy_id", "gene_id", "chrom", "start", "end", "strand", "sequence_class", "class_copies_in_both_loci", "colour", "tree_group", "tree_group_label",
            "group_kind", "has_gene_model", "other_genes_before_next_copy", "in_cluster_table_of_record_TRIM16like", "note"]
    L.write_tsv(base + "_VALUES_SHOWN.tsv", values, cols, L.HEAD + [f"values shown in {name} ({STAMP}); SD pairs: {SDTXT}; H1-H5 = labels of Fig. 3C for the tree groups {HLAB}; sampling: none (every copy of the unit cluster is drawn)"])
    print("written", base + ".png")


def main():
    gp, mods, sub, bnd, sdp, per, named = load()
    loci = {hap: locus(cid, gp, mods, sub, bnd, sdp, named) for hap, (cid, _) in LOCI.items()}
    col, cnt, multi = colours(loci)
    print("classes with >= 2 copies in the two loci:", len(multi), "| coloured:", len(col))
    for hap, d in loci.items():
        mem = d["mem"]
        print(hap, d["cid"], "copies", len(mem), "| in the cluster table of record (TRIM16-like, 44 / 40):", sum(m["named"] for m in mem), "| with gene model:", sum(m["has_gene_model"] == "yes" for m in mem),
              "| classes:", len({m["label_path"] for m in mem if m["label_path"] != "no sequence class"}), "| no class:", sum(m["label_path"] == "no sequence class" for m in mem),
              "| modules called:", len(d["called"]), "| sub-array boundaries:", d["bounds"], "| long step:", d["long_step"], "| SD pairs:", len(d["sd"]), "| H:", dict(collections.Counter(m["H"] for m in mem)))
        v = []
        save(strip(hap, d, col, cnt, per, v), f"TRIM16like_organisation_strip_{hap}_{d['cid']}_DRAFT_{L.DATE}", v)
    v = []
    save(paired(loci, col, cnt, v), f"TRIM16like_organisation_paired_Gar_Mac_DRAFT_{L.DATE}", v)


if __name__ == "__main__":
    main()

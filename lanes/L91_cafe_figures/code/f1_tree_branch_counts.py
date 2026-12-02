"""F1 "Gene-count changes on the species tree" (L91, WL12). Usage: python -B -X utf8 f1_tree_branch_counts.py [dpi]
A = 17 proteomes on tree 1 (dated), B = 12 proteomes (one per annotation source) on tree 1, C = three stems in the four rule analyses.
Numbers = n_sig_expanded / n_sig_contracted of INTERNAL branches (L78 PLOTREADY_CAFE_tree; verifier: reproduced, tips never drawn)."""
import sys
from l91_common import *

DPI = int(sys.argv[1]) if len(sys.argv) > 1 else 600
FS = 7.4
fig = plt.figure(figsize=(7.2, 8.9))
W, H = fig.get_size_inches()
ntest = {}
for r in read_tsv(os.path.join(L78, f"CAFE_branch_changes_{DATE}.tsv")):
    ntest.setdefault(r["run"], set()).add(int(r["families_tested"]))
assert all(len(ntest[r]) == 1 for r in RULE_RUNS)
ntest = {r: ntest[r].pop() for r in RULE_RUNS}
VAL = []
LEAD = "#8d989b"


def tree_panel(run, rect_in, xlim, top_first, letter, title, sub, legend_anchor, bracket=False, name_w=46, title_dy=0.36):
    T = Tree(run); od, y = T.best_layout(top_first, must_seq=("Ictalurus_furcatus", "Ictalurus_punctatus", "Ameiurus_melas"))
    ax = fig.add_axes([rect_in[0] / W, rect_in[1] / H, rect_in[2] / W, rect_in[3] / H])
    n = len(od); ax.set_xlim(*xlim); ax.set_ylim(n - 0.35, -0.75)
    st = STEMS[run]; cl = st["Clariidae"]
    assert sorted(T.tips_under(cl)) == sorted(t for t in T.tipname.values() if t.split("_")[0] in ("Clarias", "Channallabes")), "Clariidae stem node"
    assert T.row[st["Ictaluridae"]]["name"] == "Ictaluridae (stem)" and T.row[st["Bagridae"]]["name"] == "Bagridae (stem)"
    crown = [m for m in T.internal if m != cl and set(T.tips_under(m)) <= set(T.tips_under(cl))]
    dus = [m for m, s in T.tipname.items() if s == "Clarias_dussumieri"]
    lines = draw_tree(ax, T, od, y, grey_nodes=crown, bold_nodes=[cl], dashed_nodes=dus)
    for s_ in ("top", "right", "left"): ax.spines[s_].set_visible(False)
    amax = 140 if T.height > 120 else 100
    ax.spines["bottom"].set_bounds(0, amax); ax.set_yticks([])
    ax.set_xticks(range(0, amax + 1, 20)); ax.tick_params(labelsize=7.4, length=2.5, pad=1.5)
    ax.set_xlabel("age (Ma, million years; tree 1 = dated species tree of record)", fontsize=7.6, labelpad=2)
    ax.xaxis.set_label_coords((xlim[0] - amax / 2) / (xlim[0] - xlim[1]), -0.085 * 3.0 / rect_in[3])
    obs = []; sc = rect_in[2] / (xlim[0] - xlim[1]); NX = -0.185 / sc
    fig.canvas.draw()
    def box(x0, y0, x1, y1, pad=0.022):
        a = to_in(ax, x0, y0); b = to_in(ax, x1, y1)
        return (min(a[0], b[0]) - pad, min(a[1], b[1]) - pad, max(a[0], b[0]) + pad, max(a[1], b[1]) + pad)
    obs += [box(*l) for l in lines]
    for t in od:                                        # tips: source marker + name
        sp = T.tipname[t]; k = SOURCE[sp][0]
        ax.plot([-0.09 / sc], [y[t]], ls="", ms=4.6 if k == "projection" else 5.2, mfc=SRC_STYLE[k]["color"], mec=INK, mew=0.4, marker=SRC_STYLE[k]["marker"], zorder=4, clip_on=False)
        ax.text(NX, y[t], sp_tex(sp), fontsize=7.9, va="center", ha="left", color=INK)
    obs.append(box(0.5, -1, xlim[1], n))
    if bracket:
        ys = [y[t] for t in od if T.tipname[t] in ONE_REFSEQ]
        assert max(ys) - min(ys) == len(ys) - 1
        xb = NX - name_w
        ax.plot([xb + 1.2, xb, xb, xb + 1.2], [min(ys) - 0.3, min(ys) - 0.3, max(ys) + 0.3, max(ys) + 0.3], color=MID, lw=0.8, clip_on=False)
        ax.text(xb - 2.0, (min(ys) + max(ys)) / 2, "4 of the 5 clariid proteomes\ncome from one annotation\n(C. gariepinus RefSeq; lift-over\non the two haplotypes, projection\non Ch. apus, C. dussumieri)", fontsize=6.5, va="center", ha="left", color=INK, linespacing=1.15)
    for nm, node, bold in (("Clariidae stem", cl, True), ("Ictaluridae stem", st["Ictaluridae"], False), ("Bagridae stem", st["Bagridae"], False)):
        xm = (T.age[T.parent[node]] + T.age[node]) / 2
        if nm == "Clariidae stem" and run.endswith("_12"): nm = "Clariidae stem\n(Gar + C. fuscus)"
        t = ax.text(xm, y[node] + 0.16, nm, fontsize=7.2, ha="center", va="top", linespacing=1.1, color=INK if bold else MID, fontweight="bold" if bold else "normal", zorder=6)
        fig.canvas.draw(); e = t.get_window_extent(); bb = (e.x0 / fig.dpi + 0.02, e.y0 / fig.dpi - 0.01, e.x1 / fig.dpi - 0.02, e.y1 / fig.dpi - 0.03)
        if hit(bb, obs) and " " in nm and "\n" not in nm:                # short stem: two lines under the branch
            t.set_text(nm.replace(" ", "\n")); fig.canvas.draw(); e = t.get_window_extent(); bb = (e.x0 / fig.dpi + 0.02, e.y0 / fig.dpi - 0.01, e.x1 / fig.dpi - 0.02, e.y1 / fig.dpi - 0.03)
        if hit(bb, obs):
            t.set_text(nm); t.set_position((T.age[node] - 2.0, y[node])); t.set_ha("left"); t.set_va("center"); t.set_text("\u2190 " + nm)
            fig.canvas.draw(); e = t.get_window_extent(); bb = (e.x0 / fig.dpi, e.y0 / fig.dpi, e.x1 / fig.dpi, e.y1 / fig.dpi)
        obs.append(bb)
    for m in T.internal:                                 # note that belongs to one branch
        if abs(T.bl[m] - 0.5) < 1e-6:
            t = ax.text(T.age[m] - 2.5, y[m], "branch set to 0.5 Ma (not dated)", fontsize=6.2, color=MID, va="center", ha="left", zorder=6)
            fig.canvas.draw(); e = t.get_window_extent(); obs.append((e.x0 / fig.dpi, e.y0 / fig.dpi, e.x1 / fig.dpi, e.y1 / fig.dpi))
    # key
    HND = [Line2D([], [], ls="", marker="^", ms=5, mfc=INC, mec="none", label="supported increase:\nnumber of orthogroups"),
           Line2D([], [], ls="", marker="v", ms=5, mfc=DEC, mec="none", label="supported decrease:\nnumber of orthogroups"),
           Line2D([0, 1], [0, 0], color=LEAD, lw=0.6, marker="o", ms=2.4, markevery=[1], label="number moved off a\nshort branch (dot =\nits branch)"),
           Line2D([], [], color=INK, lw=2.4, label="Clariidae stem")]
    if crown: HND += [Line2D([], [], color=GREY, lw=1.2, label="inside the clariid crown:\ndepends on the grafted\nC. dussumieri; not read"),
                      Line2D([], [], color=INK, lw=1.0, ls=(0, (3, 1.6)), label="C. dussumieri: grafted at\nthe branch midpoint,\nnot dated")]
    HND += [Line2D([], [], ls="", ms=5, mec=INK, mew=0.4, mfc=SRC_STYLE[k]["color"], marker=SRC_STYLE[k]["marker"], label=lab)
            for k, lab in (("own", "tip: own annotation"), ("liftover", "tip: lift-over annotation\n(Gar, Mac = the two haplo-\ntypes of the F1 assembly)"), ("projection", "tip: protein projection"))]
    if legend_anchor[0] == "row":
        for h_ in HND: h_.set_label(h_.get_label().replace(":\nnumber of orthogroups", " (orthogroups)").replace("a\nshort branch (dot =\nits branch)", "a short branch"))
        HND = [h_ for h_ in HND if "projection" not in h_.get_label()]
        for h_ in HND: h_.set_label(h_.get_label().replace("\n(Gar, Mac = the two haplo-\ntypes of the F1 assembly)", " (Gar = one of the\ntwo haplotypes of the F1 assembly)"))
        leg = ax.legend(handles=HND, loc="lower left", bbox_to_anchor=(0.0, 0.985), ncol=2, frameon=False, fontsize=6.6, handletextpad=0.4, columnspacing=1.2, labelspacing=0.3, borderpad=0.1, handlelength=1.3)
    else:
        leg = ax.legend(handles=HND, loc=legend_anchor[0], bbox_to_anchor=legend_anchor[1], bbox_transform=ax.transData, frameon=True, framealpha=1, facecolor="white", edgecolor="#d5dbda",
                        fontsize=6.5, handletextpad=0.5, labelspacing=0.5, borderpad=0.5, handlelength=1.3, title="tip branches: no number\n(not read)", title_fontsize=6.5)
        leg._legend_box.align = "left"
    leg.set_zorder(8)
    axb = ax.get_window_extent(); lim = (axb.x0 / fig.dpi + 0.02, to_in(ax, 0, n - 0.5)[1], to_in(ax, 1.0, 0)[0], axb.y1 / fig.dpi)
    # numbers: longest branches first; above the branch if it fits, else at the height of the branch, moved left to the first free place (leader line + dot)
    hh = 0.105; labs = []
    for m in sorted(T.internal, key=lambda k: -T.bl[k]):
        up, dn = int(T.row[m]["n_sig_expanded"]), int(T.row[m]["n_sig_contracted"]); w = updown_width(up, dn, FS)
        mx, my = to_in(ax, (T.age[T.parent[m]] + T.age[m]) / 2, y[m]); grey = m in crown
        far = False; cx_ = to_in(ax, T.age[m], y[m])[0] - 0.075 - w / 2
        blen = abs(to_in(ax, T.age[m], y[m])[0] - to_in(ax, T.age[T.parent[m]], y[m])[0])
        for cxl, cyl in ((mx, my + 0.1),) + (((cx_, my + 0.1), (cx_, my - 0.1)) if blen >= 0.55 * w else ()):   # on the branch: above, or just under / over its right end
            b = (cxl - w / 2 - 0.02, cyl - hh / 2 - 0.012, cxl + w / 2 + 0.02, cyl + hh / 2 + 0.012)
            if not hit(b, obs): break
        else:
            far = True; done = False
            for dy in (0, 0.12, -0.12, 0.24, -0.24, 0.36, -0.36):
                xr = to_in(ax, T.age[T.parent[m]], y[m])[0] - 0.05
                while True:
                    b = (xr - w - 0.03, my + dy - hh / 2 - 0.02, xr + 0.01, my + dy + hh / 2 + 0.02)
                    if b[0] < lim[0] or b[3] > lim[3]: break
                    if not hit(b, obs):
                        pts = [(xr + 0.03 + (mx - xr - 0.03) * k / 40, my + dy - dy * k / 40) for k in range(41)]
                        if not any(q[0] < px < q[2] and q[1] < py < q[3] for q in labs for px, py in pts): done = True
                        break
                    xr -= 0.03
                if done: break
            if not done: print("NOT PLACED", run, m)
            fig.add_artist(Line2D([xr + 0.015, mx], [my + dy, my], color=LEAD, lw=0.45, transform=fig.dpi_scale_trans, zorder=7))
            fig.add_artist(Line2D([mx], [my], marker="o", ms=2.4, mfc=LEAD, mec="none", ls="", transform=fig.dpi_scale_trans, zorder=7))
            cxl, cyl = xr - w / 2 - 0.01, my + dy
        labs.append(b)
        obs.append(b)
        updown_label(fig, cxl, cyl, up, dn, FS, grey=grey, bold=(m == cl))
        VAL.append([letter, run, RUN_SHORT[run], ntest[run], m, T.parent[m], ";".join(sorted(T.tips_under(m))), f"{T.bl[m]:g}", up, dn,
                    "Clariidae stem (highlighted)" if m == cl else ("grey: inside the clariid crown, depends on the C. dussumieri graft, not read" if grey else "internal branch"),
                    "number moved left at the height of the branch, leader line" if far else "number on the branch"])
    ty = rect_in[1] + rect_in[3] + title_dy
    fig.text(rect_in[0] / W, (ty + 0.015) / H, letter, fontsize=13, fontweight="bold", va="top")
    fig.text((rect_in[0] + 0.22) / W, ty / H, title, fontsize=9.6, fontweight="bold", va="top", color=INK)
    fig.text((rect_in[0] + 0.22) / W, (ty - 0.17) / H, sub, fontsize=6.9, va="top", color=MID, linespacing=1.2)
    return T


LAB = "annotated genes; CAFE5 base model, one lambda; family P < 0.05 and BH q < 0.05 over all {:,} orthogroups tested"
TA = tree_panel("base_t1_17", (0.12, 5.2, 6.98, 3.2), (148, -110), ["Clarias_fuscus", "Clarias_macrocephalus", "Clarias_gariepinus", "Channallabes_apus", "Clarias_dussumieri"],
                "A", "Gene-count changes on the species tree: 17 proteomes, tree 1", LAB.format(ntest["base_t1_17"]), ("upper left", (-59.5, 5.0)), bracket=True, name_w=51)
TB = tree_panel("base_t1_12", (0.12, 0.72, 4.45, 2.9), (172, -80), ["Clarias_fuscus", "Clarias_gariepinus"],
                "B", "12 proteomes, one per annotation source, tree 1", LAB.format(ntest["base_t1_12"]).replace("; family", ";\nfamily"), ("row", None), title_dy=0.98)

# C: the three stems in the four rule analyses (+ the 17-proteome crown branch that joins three proteomes of one annotation, grey)
ax = fig.add_axes([4.95 / W, 0.72 / H, 2.17 / W, 3.3 / H])
rows = []
for stem in ("Clariidae", "Ictaluridae", "Bagridae"):
    for run in ("base_t1_12", "base_t2_12", "base_t1_17", "base_t2_17"):
        T = TA if run == "base_t1_17" else TB if run == "base_t1_12" else Tree(run); nd = STEMS[run][stem]
        if stem != "Clariidae": assert T.row[nd]["name"] == stem + " (stem)"
        else: assert set(T.tips_under(nd)) == {t for t in T.tipname.values() if t.split("_")[0] in ("Clarias", "Channallabes")}
        rows.append((stem + " stem", run, nd, int(T.row[nd]["n_sig_expanded"]), int(T.row[nd]["n_sig_contracted"]), False, T))
for run in ("base_t1_17", "base_t2_17"):
    T = TA if run == "base_t1_17" else Tree(run)
    nd = [m for m in T.internal if set(T.tips_under(m)) == {"Clarias_gariepinus", "Channallabes_apus", "Clarias_dussumieri"}]; assert len(nd) == 1
    rows.append(("crown branch", run, nd[0], int(T.row[nd[0]]["n_sig_expanded"]), int(T.row[nd[0]]["n_sig_contracted"]), True, T))
TTL = {"Clariidae stem": "Clariidae stem", "Ictaluridae stem": "Ictaluridae stem (reference)", "Bagridae stem": "Bagridae stem (reference)",
       "crown branch": "Inside the clariid crown (17 proteomes only):\nbranch joining Gar, Ch. apus, C. dussumieri\n= three proteomes of one annotation;\nmade by the graft; not read"}
XL = -64; yc = 0.75; prev = None; g0 = None
for name, run, nd, up, dn, grey, T in rows:
    if name != prev:
        prev = name; nl = TTL[name].count("\n") + 1; yc += 0.55 + 0.78 * nl
        ax.text(XL, yc - 0.62, TTL[name], fontsize=7.0 if not grey else 6.4, fontweight="bold" if name == "Clariidae stem" else "normal", color=MID if grey else INK, va="bottom", ha="left", linespacing=1.12)
    ax.barh(yc, up, height=0.62, color=GREY if grey else INC, lw=0); ax.barh(yc, -dn, height=0.62, color=GREY if grey else DEC, lw=0)
    ax.text(up + 1.2, yc, str(up), fontsize=7.0, va="center", ha="left", color=MID if grey else INK)
    ax.text(-dn - 1.2, yc, str(dn), fontsize=7.0, va="center", ha="right", color=MID if grey else INK)
    ax.text(XL, yc, RUN_SHORT[run].replace(", ", " · "), fontsize=6.8, va="center", ha="left", color=MID if grey else INK)
    VAL.append(["C", run, RUN_SHORT[run], ntest[run], nd, T.parent[nd], ";".join(sorted(T.tips_under(nd))), f"{T.bl[nd]:g}", up, dn,
                name if not grey else "grey: inside the clariid crown (Gar, Ch. apus, C. dussumieri), depends on the graft, not read", "bar"])
    ax.plot([0, 0], [yc - 0.5, yc + 0.5], color=INK, lw=0.6)
    yc += 1.0
ax.set_xlim(XL, 54); ax.set_ylim(yc - 0.2, -0.4); ax.set_yticks([])
for s_ in ("top", "right", "left"): ax.spines[s_].set_visible(False)
ax.spines["bottom"].set_bounds(-10, 50); ax.set_xticks([-10, 0, 10, 20, 30, 40, 50]); ax.set_xticklabels(["10", "0", "10", "20", "30", "40", "50"]); ax.tick_params(labelsize=7.0, length=2.5, pad=1.5)
ax.set_xlabel("orthogroups with a supported change", fontsize=7.0, labelpad=2); ax.xaxis.set_label_coords((8 - XL) / (54 - XL), -0.065)
ax.plot([-26.5], [0.25], marker="v", ms=4.4, mfc=DEC, mec="none", ls=""); ax.text(-1.5, 0.25, "decrease", fontsize=6.6, color=INK, va="center", ha="right")
ax.text(1.5, 0.25, "increase", fontsize=6.6, color=INK, va="center", ha="left"); ax.plot([25.5], [0.25], marker="^", ms=4.4, mfc=INC, mec="none", ls="")
fig.text(4.72 / W, 4.615 / H, "C", fontsize=13, fontweight="bold", va="top")
fig.text(4.94 / W, 4.6 / H, "Clariidae stem and two\nreference stems, four analyses", fontsize=8.6, fontweight="bold", va="top", color=INK, linespacing=1.1)
fig.text(4.94 / W, 4.31 / H, "same rule as in A and B; tree 2 = OrthoFinder\nspecies tree made ultrametric (relative times)", fontsize=6.6, va="top", color=MID, linespacing=1.15)
footer(fig, "Supported change = change in annotated gene count under the birth-death model (rule stated before the runs).\n17-proteome numbers are read next to the 12-proteome numbers.")
STEM = f"FIGURE_F1_CAFE_tree_branch_counts_DRAFT_{DATE}{VER}"
save(fig, STEM, DPI)
write_values(STEM, ["panel", "run", "analysis", "orthogroups_tested", "node_id_of_that_run", "parent", "tips_under_the_branch", "branch_length", "n_supported_increase", "n_supported_decrease", "drawn_as", "label"],
             VAL, ["F1 values shown. Source: L78 PLOTREADY_CAFE_tree_2026-12-02.tsv (n_sig_expanded, n_sig_contracted; internal branches of the four rule runs only; base_t1_17x excluded; tips not drawn).",
                   "branch_length: tree 1 = Ma (C. dussumieri graft and the 0.5-Ma branch are not dated); tree 2 = relative units. Node ids are per run: never join across runs.",
                   "Panels A and B show tree 1; tree 2 values appear in panel C only (stems + the grey crown branch)."])

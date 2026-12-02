"""F3 "Myoglobin-like genes" (L91, WL12). Usage: python -B -X utf8 f3_myoglobin_like.py [dpi]
A = annotated genes of OG0000091 per proteome in tree order (annotation source marked; miniprot check not run);
B = locus sketch of the Gar and Mac haplotypes (L78 C_plot_ready; LiftOn v1.0 coordinates; arrays by 100-kb gap);
C = one text line with the HOGweave check-run result (L90 VERIFIER2 claim C18); no drawing of group structure."""
import sys, re
from matplotlib.patches import Rectangle
from l91_common import *

DPI = int(sys.argv[1]) if len(sys.argv) > 1 else 600
OG = "OG0000091"
top = {r["orthogroup"]: r for r in read_tsv(F_TOP)}; row = top[OG]
fam = None
with open(F_FAM, encoding="utf8", newline="") as fh:
    rd = csv.reader(fh, delimiter="\t"); hdr = next(rd)
    for r in rd:
        if r[0] == OG: fam = dict(zip(hdr, r)); break
loc = read_tsv(F_LOC); arr = read_tsv(F_ARR)
INVN, INV0, INV1 = a17_name()
# checks: arrays table against the per-copy table
for a in arr:
    cp = [g for g in loc if g["array_100kb"] == a["array_100kb"]]
    assert len(cp) == int(a["copies"]) and sum(g["og"] == OG for g in cp) == int(a[OG]) and min(int(g["start"]) for g in cp) == int(a["start"]) and max(int(g["end"]) for g in cp) == int(a["end"])
for hap, sp in (("Gar", "Clarias_gariepinus"), ("Mac", "Clarias_macrocephalus")):
    assert sum(g["og"] == OG for g in loc if g["haplotype"] == hap) == int(row["count_" + sp])
inv_flag = {g["id"]: g["inversion"] for g in loc}
assert all((g["inversion"] == "1.0") == (g["chrom"] == "C_gar_LG11" and INV0 <= int(g["start"]) and int(g["end"]) <= INV1) for g in loc if g["haplotype"] == "Gar")
L90 = os.path.join(WL, "L90_locus_maps_and_hogweave_more_families", "VERIFIER2", f"CLAIMS_checked_L90_part2_{DATE}.tsv")
c18 = [l for l in open(L90, encoding="utf8") if l.startswith("C18\t")][0]
assert "43 copies (22 Gar / 21 Mac" in c18 and "41 in one tree" in c18 and "3 tree groups, all residual" in c18 and "2 not in a tree" in c18
c13 = [l for l in open(os.path.join(os.path.dirname(L78), "VERIFIER", f"CLAIMS_checked_L78_{DATE}.tsv"), encoding="utf8") if l.startswith("C13\t")][0]
assert "12 unannotated Mac candidates" in c13
c12 = [l for l in open(L90, encoding="utf8") if l.startswith("C12\t")][0]
assert "12 = 7 unannotated candidates (missed-copy route WL06 H1) + 4 de novo models only (braker3) + 1 pseudogene record (LiftOn)" in c12 and "No Gar copy of these kinds" in c12

W, H = 7.2, 9.3
fig = plt.figure(figsize=(W, H)); VAL = []
# ---------------------------------------------------------------- A
T = Tree("base_t1_17"); od, y = T.best_layout(["Clarias_fuscus", "Clarias_macrocephalus", "Clarias_gariepinus", "Channallabes_apus", "Clarias_dussumieri"])
yb, ha = 6.3, 2.72
at = fig.add_axes([0.15 / W, yb / H, 1.5 / W, ha / H]); at.set_xlim(T.height + 2, -1); at.set_ylim(16.6, -0.6); at.axis("off")
draw_tree(at, T, od, y, lw=0.8)
at.text(T.height, 16.55, "species tree 1 (order only)", fontsize=6.2, color=MID, va="top", ha="left")
ab = fig.add_axes([3.22 / W, yb / H, 1.75 / W, ha / H]); ab.set_xlim(0, 28); ab.set_ylim(16.6, -0.6)
trn = ab.get_yaxis_transform()
for t in od:
    sp = T.tipname[t]; k = SOURCE[sp][0]; v = int(row["count_" + sp]); assert row["count_" + sp] == fam["count_" + sp]
    ab.plot([-0.80], [y[t]], ls="", ms=5.0, mfc=SRC_STYLE[k]["color"], mec=INK, mew=0.4, marker=SRC_STYLE[k]["marker"], transform=trn, clip_on=False)
    ab.text(-0.755, y[t], sp_tex(sp), fontsize=7.8, va="center", ha="left", transform=trn)
    ab.barh(y[t], v, height=0.62, color=SRC_STYLE[k]["color"], lw=0)
    ab.text(v + 0.5, y[t], str(v), fontsize=7.4, va="center", ha="left", color=INK)
    VAL.append(["A", "annotated genes in " + OG, sp, SOURCE[sp][0], SOURCE[sp][1], "", "", v, "in the 12-proteome set" if sp in S12 else "17-proteome set only"])
for s_ in ("top", "right", "left"): ab.spines[s_].set_visible(False)
ab.set_yticks([]); ab.set_xticks([0, 5, 10, 15, 20, 25]); ab.tick_params(labelsize=7.4, length=2.5, pad=1.5)
ab.set_xlabel("annotated genes in the myoglobin-like\northogroup (OG0000091), per proteome", fontsize=7.6, labelpad=2)
# notes that belong to the reading (right of the bars)
an = fig.add_axes([5.05 / W, yb / H, 2.1 / W, ha / H]); an.set_xlim(0, 1); an.set_ylim(16.6, -0.6); an.axis("off")
def brk(y0, y1, txt, bold=False):
    an.plot([0.045, 0.0, 0.0, 0.045], [y0 - 0.3, y0 - 0.3, y1 + 0.3, y1 + 0.3], color=MID, lw=0.8)
    an.text(0.06, (y0 + y1) / 2, txt, fontsize=6.6, va="center", ha="left", color=INK, linespacing=1.12, fontweight="bold" if bold else "normal")
yy = {T.tipname[t]: y[t] for t in od}
brk(yy["Clarias_fuscus"], yy["Clarias_fuscus"], "the only independent clariid\nannotation")
brk(yy["Clarias_macrocephalus"], yy["Clarias_gariepinus"], "one lift-over annotation (C. gariepinus\nRefSeq) on the two haplotypes")
brk(yy["Channallabes_apus"], yy["Clarias_dussumieri"], "protein projections of the same\nC. gariepinus RefSeq")
oth = [yy[s] for s in yy if s.split("_")[0] not in ("Clarias", "Channallabes")]; assert all(int(row["count_" + s]) == 1 for s in yy if s.split("_")[0] not in ("Clarias", "Channallabes")) and len(oth) == 12
chg = [int(float(fam[f"{r}|Clariidae_stem|change"])) for r in RULE_RUNS]; qmax = max(float(fam[f"{r}|Clariidae_stem|q"]) for r in RULE_RUNS)
brk(min(oth), max(oth), "one annotated gene in each of the\n12 other catfishes.\n\nminiprot check NOT RUN: whether\n\"one gene\" is a gene count or an\nannotation count is open.\n\nInferred change on the Clariidae\nstem (birth-death model):\n"
    + " / ".join(f"{c:+d}" for c in chg) + " genes\n(17 and 12 proteomes on tree 1,\n17 and 12 on tree 2; BH q < 0.05\nin all four).")
hk = [Line2D([], [], ls="", ms=5, mec=INK, mew=0.4, mfc=SRC_STYLE[k]["color"], marker=SRC_STYLE[k]["marker"], label=lab) for k, lab in
      (("own", "own annotation of\nthat genome"), ("liftover", "lift-over annotation\n(Gar, Mac)"), ("projection", "protein projection of\nanother species' RefSeq"))]
lg = ab.legend(handles=hk, loc="lower left", bbox_to_anchor=(4.6, 16.55), bbox_transform=ab.transData, frameon=True, framealpha=1, facecolor="white", edgecolor="#d5dbda", fontsize=6.5, handletextpad=0.4, labelspacing=0.4, borderpad=0.5,
               title="marker and bar colour =\nannotation source", title_fontsize=6.5)
lg._legend_box.align = "left"
fig.text(0.012, 0.995, "A", fontsize=13, fontweight="bold", va="top"); fig.text(0.045, 0.9935, "Myoglobin-like genes: annotated genes per proteome", fontsize=9.6, fontweight="bold", va="top")
VAL.append(["A", "inferred change on the Clariidae stem, four analyses (" + "; ".join(RUN_SHORT[r] for r in RULE_RUNS) + ")", "", "", "", "", "", " / ".join(f"{c:+d}" for c in chg), f"largest BH q {qmax:.3g}"])
# ---------------------------------------------------------------- B
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off"); ax.patch.set_alpha(0)
XA, XB = 1.02, 7.05; WIN = 3.7; ZK = 34.0                      # overview: 3.7 Mb over XB - XA; expanded arrays: ZK kb per inch
ROWS = [("Gar", "C_gar_LG11", 29.9), ("Gar", "C_gar_LG18", 4.3), ("Mac", "C_mac_LG19", 0.0), ("Mac", "C_mac_LG16", 2.3)]
tr16 = {}
for hap, col in (("Gar", "clusters500kb_Gar_ids"), ("Mac", "clusters500kb_Mac_ids")):
    m = re.match(r"(LG\d+):(\d+)-(\d+)\((\d+)\)$", top["OG0000003"][col]); tr16[hap] = (m.group(1), int(m.group(2)), int(m.group(3)), int(m.group(4)))
ytopB = 5.56
fig.text(0.012, (ytopB + 0.2) / H, "B", fontsize=13, fontweight="bold", va="top"); fig.text(0.045, (ytopB + 0.185) / H, "Where the copies lie in the two haplotypes of the F1 assembly", fontsize=9.6, fontweight="bold", va="top")
fig.text(0.045, (ytopB + 0.015) / H, "upper line of each row = 3.7-Mb window (positions in Mb); below it = the arrays of that window, expanded, all at one scale.\n"
         "Array = copies less than 100 kb apart. LiftOn v1.0 coordinates; strand not available.", fontsize=6.5, va="top", color=MID, linespacing=1.15)
yr = ytopB - 0.66
for hap, chrom, w0 in ROWS:
    lgname = chrom.split("_")[-1]; f = lambda mb: XA + (mb - w0) / WIN * (XB - XA)
    hapname = "C. gariepinus (Gar)" if hap == "Gar" else "C. macrocephalus (Mac)"
    ax.text(0.08, yr + 0.07, f"{hap} {lgname}", fontsize=8.2, fontweight="bold", va="center", ha="left")
    ax.text(0.08, yr - 0.08, "haplotype of\n" + hapname.replace(" (Gar)", "").replace(" (Mac)", ""), fontsize=6.2, va="top", ha="left", color=MID, linespacing=1.1, style="italic")
    if chrom == "C_gar_LG11":
        ax.add_patch(Rectangle((f(INV0 / 1e6), yr - 0.07), f(INV1 / 1e6) - f(INV0 / 1e6), 0.3, fc="#fbe3c0", ec="none", zorder=1))
        ax.text(f((INV0 + INV1) / 2e6) + 0.9, yr + 0.165, f"candidate polymorphic inversion 17 ({INVN} in the cohort numbering)", fontsize=6.6, ha="center", va="center", color=INK, zorder=3)
        VAL.append(["B", f"candidate polymorphic inversion 17 ({INVN})", hap, chrom, INV0, INV1, "", "", "shaded; inversions41_named.bed"])
    if hap == "Mac": ax.text(XA, yr + 0.13, "no inversion annotation in the Mac haplotype", fontsize=6.2, ha="left", va="center", color=MID)
    ax.plot([XA, XB], [yr, yr], color=INK, lw=1.0, zorder=2)
    for k in range(int(WIN / 0.5) + 2):
        mb = (int(w0 / 0.5 + 0.999999)) * 0.5 + 0.5 * k
        if mb < w0 - 1e-9 or mb > w0 + WIN + 1e-9: continue
        ax.plot([f(mb)] * 2, [yr, yr - 0.035], color=INK, lw=0.6); ax.text(f(mb), yr - 0.05, f"{mb:g}", fontsize=6.2, ha="center", va="top", color=MID)
    ax.text(XA - 0.05, yr - 0.05, "Mb", fontsize=6.2, ha="right", va="top", color=MID)
    if tr16[hap][0] == lgname:
        _, s0, s1, ng = tr16[hap]
        ax.plot([f(s0 / 1e6), f(s1 / 1e6)], [yr - 0.215] * 2, color="#8d989b", lw=2.6, solid_capstyle="butt")
        ax.text(f(s1 / 1e6) + 0.05, yr - 0.215, f"TRIM16-like cluster (OG0000003; {ng} genes)", fontsize=6.2, va="center", ha="left", color=MID)
        VAL.append(["B", "TRIM16-like cluster (OG0000003), 500-kb rule", hap, chrom, s0, s1, "", ng, "grey bar; L78 PLOTREADY_CAFE_top_families clusters500kb ids"])
    cps = [g for g in loc if g["chrom"] == chrom]
    for g in cps:
        x = f((int(g["start"]) + int(g["end"])) / 2e6); ax.plot([x, x], [yr, yr + 0.09], color=INK, lw=0.5, zorder=3)
    ars = sorted([a for a in arr if a["chrom"] == chrom], key=lambda a: int(a["start"]))
    # expanded arrays, packed left to right under their window position
    wz = [max((int(a["end"]) - int(a["start"])) / 1e3 / ZK, 0.07) for a in ars]; ctr = [f((int(a["start"]) + int(a["end"])) / 2e6) for a in ars]
    lab = []
    for a in ars:
        n91 = int(a[OG]); oth_ = int(a["copies"]) - n91
        lab.append(f"{n91} cop{'y' if n91 == 1 else 'ies'}" + (f" (+{oth_} other)" if oth_ else "") + (f" in {float(a['span_kb']):.0f} kb" if int(a["copies"]) > 1 else ""))
    need = [max(w_, 0.062 * len(l_) * 0.62 + 0.1) for w_, l_ in zip(wz, lab)]
    xs = []; cur = XA
    for c, n_ in zip(ctr, need):
        x0 = max(cur, c - n_ / 2); xs.append(x0); cur = x0 + n_ + 0.12
    over = cur - 0.12 - XB
    if over > 0:
        for i in range(len(xs) - 1, -1, -1):
            lim_ = (XB - need[i]) if i == len(xs) - 1 else xs[i + 1] - 0.12 - need[i]
            xs[i] = min(xs[i], lim_)
    yz = yr - 0.5
    for a, w_, n_, x0, l_, c in zip(ars, wz, need, xs, lab, ctr):
        xz = x0 + (n_ - w_) / 2; s0 = int(a["start"]); e0 = int(a["end"])
        ax.plot([f(s0 / 1e6), xz], [yr - 0.16, yz + 0.085], color="#b4bcbf", lw=0.45, zorder=1); ax.plot([f(e0 / 1e6), xz + w_], [yr - 0.16, yz + 0.085], color="#b4bcbf", lw=0.45, zorder=1)
        ax.plot([xz - 0.02, xz + w_ + 0.02], [yz, yz], color=INK, lw=0.7, zorder=2)
        for g in [g for g in loc if g["array_100kb"] == a["array_100kb"]]:
            gx = xz + (int(g["start"]) - s0) / 1e3 / ZK; gw = max((int(g["end"]) - int(g["start"])) / 1e3 / ZK, 0.02)
            ax.add_patch(Rectangle((gx, yz - 0.06), gw, 0.12, fc=INK if g["og"] == OG else "white", ec=INK, lw=0.6, zorder=3))
            VAL.append(["B", "copy", hap, chrom, g["start"], g["end"], g["id"] + " " + g["gene"], g["og"], f"array {a['array_100kb']}; " + ("counted (OG0000091)" if g["og"] == OG else "hollow: myoglobin-like by name, other orthogroup, not counted")
                        + ("; inside inversion 17" if g["inversion"] == "1.0" else "")])
        ax.plot([xz, xz, xz + w_, xz + w_], [yz - 0.085, yz - 0.11, yz - 0.11, yz - 0.085], color=INK, lw=0.6)
        ax.text(xz + w_ / 2, yz - 0.13, l_, fontsize=6.6, ha="center", va="top", color=INK)
        VAL.append(["B", "array (100-kb gap)", hap, chrom, s0, e0, a["array_100kb"], a[OG], f"{a['copies']} myoglobin-like copies by name; span {a['span_kb']} kb; label '{l_}'"])
    n_chr = sum(g["og"] == OG for g in cps); ngrp = len(ars)
    ax.text(0.08, yr - 0.40, f"{n_chr} copies, {ngrp} array{'s' if ngrp > 1 else ''}", fontsize=6.6, va="top", ha="left", color=INK)
    VAL.append(["B", "chromosome total", hap, chrom, "", "", "", n_chr, f"{ngrp} arrays; window {w0:g}-{w0 + WIN:g} Mb"])
    yr -= 0.94
# key of B
yk = yr + 0.94 - 0.5 - 0.39
ax.add_patch(Rectangle((0.10, yk - 0.05), 0.05, 0.1, fc=INK, ec=INK, lw=0.6)); ax.text(0.2, yk, "copy in OG0000091 (gene body to scale)", fontsize=6.4, va="center")
ax.add_patch(Rectangle((2.28, yk - 0.05), 0.05, 0.1, fc="white", ec=INK, lw=0.6)); ax.text(2.38, yk, "myoglobin-like by name, other orthogroup (OG0021963); not counted", fontsize=6.4, va="center")
ax.plot([5.72, 5.72 + 10 / ZK], [yk, yk], color=INK, lw=1.2); ax.text(5.72 + 10 / ZK + 0.05, yk, "10 kb (expanded arrays)", fontsize=6.4, va="center")
yk -= 0.17
ax.plot([0.125, 0.125], [yk - 0.05, yk + 0.05], color=INK, lw=0.5); ax.text(0.2, yk, "copy on the 3.7-Mb window", fontsize=6.4, va="center")
ax.add_patch(Rectangle((2.26, yk - 0.05), 0.1, 0.1, fc="#fbe3c0", ec="none")); ax.text(2.42, yk, "candidate polymorphic inversion (Gar haplotype coordinates)", fontsize=6.4, va="center")
ax.text(5.3, yk, "no copy lies in a segmental duplication", fontsize=6.4, va="center")
yk -= 0.17
gl = lambda ch: {g["gene"] for g in loc if g["chrom"] == ch}
sh1 = (len(gl("C_gar_LG11") & gl("C_mac_LG19")), len(gl("C_gar_LG11")), len(gl("C_mac_LG19"))); sh2 = (len(gl("C_gar_LG18") & gl("C_mac_LG16")), len(gl("C_gar_LG18")), len(gl("C_mac_LG16")))
assert not (gl("C_gar_LG11") & gl("C_mac_LG16")) and not (gl("C_gar_LG18") & gl("C_mac_LG19"))
g19 = [g["gene"] for g in loc if g["chrom"] == "C_mac_LG19"]; n19 = len(g19); twice = sorted({x for x in g19 if g19.count(x) == 2}); assert len(twice) == 1 and n19 == sh1[2] + 1
ogof = lambda ch: {g["gene"]: g["og"] for g in loc if g["chrom"] == ch}
swap = sorted(x for x in gl("C_gar_LG11") & gl("C_mac_LG19") if ogof("C_gar_LG11")[x] == "OG0021963" and ogof("C_mac_LG19")[x] == OG); assert len(swap) == 1
ax.text(0.1, yk - 0.06, "Mac counts are annotated copies: lane L90 lists 12 further Mac records in these loci (7 unannotated candidates, 4 de novo models only, 1 pseudogene record), none in Gar.\n"
        f"RefSeq gene ids shared between the haplotypes: Gar LG11 and Mac LG19 {sh1[0]} (of {sh1[1]} and {sh1[2]}); Gar LG18 and Mac LG16 {sh2[0]} (of {sh2[1]} and {sh2[2]}); none between the other pairs.\n"
        f"Mac LG19: {n19} copies, {sh1[2]} distinct gene ids ({twice[0]} twice); {swap[0]} is the uncounted open box (OG0021963) in Gar and a counted OG0000091 copy in Mac.", fontsize=6.4, va="center", linespacing=1.25)
VAL.append(["B", "note on gene ids", "Mac / Gar", "LG19 / LG11", "", "", twice[0] + "; " + swap[0], f"Mac LG19 {n19} copies, {sh1[2]} distinct ids", "one id twice in Mac LG19; one id in OG0021963 in Gar and in OG0000091 in Mac"])
yk -= 0.1
VAL.append(["B", "RefSeq gene ids (LOC) shared between haplotype chromosomes", "Gar / Mac", "LG11 / LG19; LG18 / LG16", "", "", "", f"{sh1[0]} of {sh1[1]} and {sh1[2]}; {sh2[0]} of {sh2[1]} and {sh2[2]}", "computed here from the locus map column gene"])
yk -= 0.1
assert all(g["SD"] == "0" for g in loc)
# ---------------------------------------------------------------- C
yk -= 0.3
fig.text(0.012, (yk + 0.07) / H, "C", fontsize=13, fontweight="bold", va="center")
ax.text(0.33, yk + 0.06, "HOGweave check run (definition proposed, not of record): 43 copies carry the myoglobin-like label (22 Gar, 21 Mac); 41 are in one gene tree,\n"
        "in three tree groups, all three residual (no copy in a root-stable non-residual group); 2 copies are not in a tree. Text only: group structure not drawn.", fontsize=6.6, va="center", ha="left", color=INK, linespacing=1.2)
VAL.append(["C", "HOGweave check run, myoglobin-like label (L90 VERIFIER2 C18; 17 taxa)", "", "", "", "", "", "43 label copies (22 Gar / 21 Mac); 41 in one tree; 3 tree groups, all residual; 2 not in a tree", "check run, definition proposed, not of record; text only"])
footer(fig, "Annotated copies; genome search (miniprot) not run. Positions: LiftOn v1.0.")
STEM = f"FIGURE_F3_myoglobin_like_counts_and_loci_DRAFT_{DATE}{VER}"
save(fig, STEM, DPI)
write_values(STEM, ["panel", "item", "species_or_haplotype", "annotation_source_or_chromosome", "source_detail_or_start", "end", "id", "value", "note"],
             [[v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8]] for v in VAL],
             ["F3 values shown. A: L78 PLOTREADY_CAFE_top_families row OG0000091 (= CAFE_family_table). B: L78 C_plot_ready PLOT_myoglobin_like_locus_map / _arrays (LiftOn v1.0 coordinates; arrays by 100-kb gap; strand not available).",
              "Inversion: inversions41_named.bed (" + f"{INVN} = C_gar_LG11:{INV0}-{INV1}" + "). C: L90 VERIFIER2 CLAIMS_checked_L90_part2 claim C18."])
print("bottom", yk)

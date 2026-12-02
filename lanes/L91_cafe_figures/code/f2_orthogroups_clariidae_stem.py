"""F2 "Orthogroups with a supported increase on the Clariidae stem" (L91, WL12). Usage: python -B -X utf8 f2_orthogroups_clariidae_stem.py [dpi]
Rows: six supported (4 of 4 analyses) | three that met the rule with 12 proteomes but were not tested with 17 | two largest inferred decreases
(not supported under the stated rule). Cells = annotated genes per proteome; right = inferred change on the Clariidae stem per analysis.
Tables: L78 PLOTREADY_CAFE_top_families (8 rows), CAFE_family_table + A4 (the three 12-proteome rows; verifier C05), under PLOTREADY_checked."""
import sys, math, re
from matplotlib.patches import Rectangle, FancyBboxPatch
from matplotlib.colors import LinearSegmentedColormap
from l91_common import *

DPI = int(sys.argv[1]) if len(sys.argv) > 1 else 600
GROUPS = [("Supported increase: same sign, family P < 0.05 and BH q < 0.05 in all four analyses (rule stated before the runs)", ["OG0000091", "OG0000115", "OG0000052", "OG0000044", "OG0000298", "OG0000421"]),
          ("Met the rule with 12 proteomes; NOT TESTED with 17 proteomes (reason on each row, last column)", ["OG0000000", "OG0000081", "OG0000226"]),
          ("Largest inferred decreases: NOT SUPPORTED under the stated rule (each fails one analysis)", ["OG0000003", "OG0000088"])]
NAME = {"OG0000091": "myoglobin-like", "OG0000115": "olfactory receptor class\nA-like protein 1", "OG0000052": "CMRF35-like molecules", "OG0000044": "trace amine-associated\nreceptor 1-like",
        "OG0000298": "MAD2L1-binding protein-like", "OG0000421": "cyclin-dependent kinase\ninhibitor 1B / 1C-like", "OG0000000": "trace amine-associated\nreceptor 13c-like",
        "OG0000081": "trichohyalin-like /\nGTPase IMAP 7-like", "OG0000226": "odorant receptor 131-2-like", "OG0000003": "TRIM16-like / TRIM25-like", "OG0000088": "uncharacterized"}
ALL = [o for _, g in GROUPS for o in g]
fam = {}
with open(F_FAM, encoding="utf8", newline="") as fh:
    rd = csv.reader(fh, delimiter="\t"); hdr = next(rd)
    for row in rd:
        if row[0] in ALL: fam[row[0]] = dict(zip(hdr, row))
assert len(fam) == 11
top = {r["orthogroup"]: r for r in read_tsv(F_TOP)}
a4 = {r["orthogroup"]: r for r in read_tsv(F_A4) if r["orthogroup"] in ALL}
# checks against the plot-ready tables
for o in ALL:
    src = top.get(o, a4[o]); parts = src["changes_rule_runs"].split(";"); assert len(parts) == 4
    for run, ptxt in zip(RULE_RUNS, parts):
        tested = fam[o][f"{run}|tested"] == "True"
        assert (ptxt == "absent") == (not tested), (o, run)
        if tested:
            m = re.match(r"(base_t\d_\d+):([+-]?\d+) \(famP ([\d.e-]+), q ([\d.e+-]+)\)", ptxt); assert m and m.group(1) == run, ptxt
            assert int(m.group(2)) == int(float(fam[o][f"{run}|Clariidae_stem|change"])), (o, run)
    if o in top:
        for k in top[o]:
            if k.startswith("count_"): assert top[o][k] == fam[o][k], (o, k)
assert [o for o in top if top[o]["supported"] == "True"] == GROUPS[0][1]
assert all(top[o]["supported"] == "False" for o in GROUPS[2][1]) and all(a4[o]["rule_runs_available"] == "2" for o in GROUPS[1][1])

T = Tree("base_t1_17"); od, _ = T.best_layout(["Clarias_fuscus", "Clarias_macrocephalus", "Clarias_gariepinus", "Channallabes_apus", "Clarias_dussumieri"])
SP = [T.tipname[t] for t in od]
W, H = 7.2, 9.36
fig = plt.figure(figsize=(W, H)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
X0, CW, RH = 1.6, 0.18, 0.385
XC = X0 + 17 * CW + 0.09; CC = 0.345; XJ = XC + 4 * CC + 0.07
cmap = LinearSegmentedColormap.from_list("seq", ["#f4f8fe", "#cce3fd", "#84b9f3", "#338ced", "#1757ac", "#0e3d7e"])
VMAX = max(int(fam[o]["count_" + s]) for o in ALL for s in SP)
def nrm(v): return math.log1p(v) / math.log1p(VMAX)
ytop = H - 0.42
fig.text(0.012, 0.992, "Orthogroups with a supported increase on the Clariidae stem", fontsize=10.4, fontweight="bold", va="top", color=INK)
fig.text(0.012, 0.970, "annotated genes per proteome (colour + number); change = change in annotated gene count on the Clariidae stem\nunder the birth-death model (CAFE5 base model, one lambda; BH q over all orthogroups tested in that analysis)", linespacing=1.15,
         fontsize=6.6, va="top", color=MID)
# column heads
yh = ytop - 2.1
for i, s in enumerate(SP):
    x = X0 + (i + 0.5) * CW
    ax.text(x + 0.02, yh + 0.47, sp_tex(s), rotation=90, ha="center", va="bottom", fontsize=7.4, color=INK)
    k = SOURCE[s][0]
    ax.plot([x], [yh + 0.34], ls="", ms=4.4 if k == "projection" else 5.0, mfc=SRC_STYLE[k]["color"], mec=INK, mew=0.4, marker=SRC_STYLE[k]["marker"])
    ax.plot([x], [yh + 0.14], ls="", ms=4.2, marker="o", mfc=INK if s in S12 else "white", mec=INK if s in S12 else "#b9c0c2", mew=0.6)
ax.text(X0 - 0.06, yh + 0.34, "annotation source", fontsize=6.8, ha="right", va="center", color=INK)
ax.text(X0 - 0.06, yh + 0.14, "in the 12-proteome set", fontsize=6.8, ha="right", va="center", color=INK)
ncl = sum(1 for s in SP if s.split("_")[0] in ("Clarias", "Channallabes")); assert ncl == 5 and all(s.split("_")[0] in ("Clarias", "Channallabes") for s in SP[:5])
ax.plot([X0 + 0.03, X0 + 5 * CW - 0.03], [yh + 1.74] * 2, color=INK, lw=1.0); ax.text(X0 + 2.5 * CW, yh + 1.77, "Clariidae", fontsize=7.4, ha="center", va="bottom", fontweight="bold")
ax.plot([X0 + 5 * CW + 0.03, X0 + 17 * CW - 0.03], [yh + 1.74] * 2, color=MID, lw=0.7); ax.text(X0 + 11 * CW, yh + 1.77, "other catfishes (tree order of F1)", fontsize=7.0, ha="center", va="bottom", color=MID)
for j, run in enumerate(RULE_RUNS):
    ax.text(XC + (j + 0.5) * CC + 0.02, yh + 0.08, RUN_SHORT[run], rotation=90, ha="center", va="bottom", fontsize=7.0, color=INK)
ax.plot([XC + 0.02, XC + 4 * CC - 0.02], [yh + 1.24] * 2, color=INK, lw=0.7)
ax.text(XC + 2 * CC, yh + 1.27, "inferred change on the\nClariidae stem (genes)\nand BH q, per analysis", fontsize=6.6, ha="center", va="bottom", color=INK, linespacing=1.1)
ax.text(XJ, yh + 0.08, "family unit of the\ncurated catalogue;\nphysical cluster\n(500 kb, 3 or more\nmembers) in the Gar /\nMac haplotype", fontsize=6.4, ha="left", va="bottom", color=INK, linespacing=1.12)
VAL = []; yc = yh - 0.02
for gname, ogs in GROUPS:
    yc -= 0.2
    ax.text(0.08, yc + 0.045, gname, fontsize=6.9, fontweight="bold", color=INK, va="bottom", ha="left")
    ax.plot([0.08, W - 0.08], [yc + 0.02] * 2, color=INK, lw=0.6)
    for o in ogs:
        d = fam[o]; rh = 0.47 if any(d[f"{r_}|tested"] != "True" for r_ in RULE_RUNS) else RH; yr = yc - rh; ym = yr + rh / 2
        ax.text(0.08, ym + 0.115, o, fontsize=7.4, fontweight="bold", va="center", ha="left", color=INK)
        ax.text(0.08, ym + 0.03, NAME[o], fontsize=6.5, va="top", ha="left", color=INK, linespacing=1.05)
        for i, s in enumerate(SP):
            v = int(d["count_" + s]); f = nrm(v)
            ax.add_patch(Rectangle((X0 + i * CW + 0.008, yr + 0.012), CW - 0.016, rh - 0.024, fc=cmap(f), ec="none"))
            ax.text(X0 + (i + 0.5) * CW, ym, str(v), fontsize=6.6, ha="center", va="center", color="white" if f > 0.56 else INK)
        chg = []
        for j, run in enumerate(RULE_RUNS):
            xc = XC + (j + 0.5) * CC
            if d[f"{run}|tested"] != "True":
                ax.text(xc, ym, "not\ntested", fontsize=6.0, ha="center", va="center", color=MID, linespacing=1.0); chg += ["not tested", "", "", ""]; continue
            c = int(float(d[f"{run}|Clariidae_stem|change"])); q = float(d[f"{run}|Clariidae_stem|q"]); fp = float(d[f"{run}|family_P"]); sig = fp < 0.05 and q < 0.05
            ax.add_patch(FancyBboxPatch((xc - 0.105, ym - 0.012), 0.21, 0.135, boxstyle="round,pad=0,rounding_size=0.03", fc=INK if sig else "white", ec=INK, lw=0.7))
            ax.text(xc, ym + 0.052, f"{c:+d}".replace("-", "−"), fontsize=6.8, ha="center", va="center", color="white" if sig else INK, fontweight="bold")
            qs = f"{q:.1e}".replace("e-0", "e-") if q < 0.001 else f"{q:.{1 - math.floor(math.log10(q))}f}"      # two significant digits
            ax.text(xc, ym - 0.085, qs, fontsize=6.1, ha="center", va="center", color=INK)
            chg += [c, f"{q:.3g}", f"{fp:g}" if fp > 0 else "<0.001 (printed 0; 1,000 simulations)", "filled" if sig else "open"]
        fu = d["family_unit"] or "no family unit"
        cg = d["clusters500kb_Gar_n"]; cm_ = d["clusters500kb_Mac_n"]
        yn = lambda v: "yes" if v not in ("", "0", "0.0") else "no"
        hw = "HOGweave TRIM input" if d["HOGweave_input_TRIM_Gar"] not in ("", "0.0") else ""
        why = ""
        if any(d[f"{r_}|tested"] != "True" for r_ in RULE_RUNS):
            cts = [int(d["count_" + s_]) for s_ in SP]; spread = max(cts) - min(cts)
            why = f"count spread\n{spread} \u2265 100" if spread >= 100 else ("no gene in\nTr. rosablanca" if d["count_Trichomycterus_rosablanca"] == "0" else "")
            assert why, o
        txt = f"{fu}\nGar {yn(cg)} \u00b7 Mac {yn(cm_)}" + ("\n" + hw if hw else "") + ("\nnot tested with 17:\n" + why if why else "")
        ax.text(XJ, ym, txt, fontsize=6.4 if not why else 6.0, ha="left", va="center", color=INK, linespacing=1.08)
        VAL.append([gname.split(":")[0].split(";")[0], o, NAME[o].replace("\n", " ")] + [d["count_" + s] for s in SP] + chg + [fu, yn(cg), cg.replace(".0", ""), d["clusters500kb_Gar_ids"], yn(cm_), cm_.replace(".0", ""), d["clusters500kb_Mac_ids"], hw, ("not tested with 17 proteomes: " + why.replace("\n", " ")) if why else ""])
        yc = yr
    yc -= 0.06
# keys (inside the figure, below the table)
yk = yc - 0.2
ax.text(0.08, yk + 0.02, "Keys", fontsize=7.0, fontweight="bold", va="center")
x = 0.5
for k, lab in (("own", "own annotation of that genome"), ("liftover", "lift-over of the C. gariepinus RefSeq (Gar and Mac haplotypes of the F1 assembly: one annotation)"),
               ("projection", "protein projection of another species' RefSeq (Ch. apus and C. dussumieri: of the same C. gariepinus RefSeq)")):
    ax.plot([x], [yk + 0.02], ls="", ms=5.0, mfc=SRC_STYLE[k]["color"], mec=INK, mew=0.4, marker=SRC_STYLE[k]["marker"]); ax.text(x + 0.08, yk + 0.02, lab, fontsize=6.4, va="center")
    yk -= 0.17
yk += 0.17
yk -= 0.19; x = 0.5
ax.plot([x], [yk], ls="", ms=4.2, marker="o", mfc=INK, mec=INK); ax.text(x + 0.08, yk, "in the 12-proteome set (one proteome per annotation source)", fontsize=6.4, va="center")
ax.plot([x + 2.95], [yk], ls="", ms=4.2, marker="o", mfc="white", mec="#b9c0c2", mew=0.6); ax.text(x + 3.03, yk, "in the 17-proteome set only", fontsize=6.4, va="center")
ax.text(x + 4.45, yk, "tree 2 = OrthoFinder species tree,\nrelative times", fontsize=6.4, va="center", linespacing=1.05)
yk -= 0.21; x = 0.5
ax.add_patch(FancyBboxPatch((x - 0.03, yk - 0.065), 0.21, 0.135, boxstyle="round,pad=0,rounding_size=0.03", fc=INK, ec=INK, lw=0.7)); ax.text(x + 0.075, yk, "+n", fontsize=6.8, ha="center", va="center", color="white", fontweight="bold")
ax.text(x + 0.24, yk, "family P < 0.05 and BH q < 0.05", fontsize=6.4, va="center")
ax.add_patch(FancyBboxPatch((x + 1.95, yk - 0.065), 0.21, 0.135, boxstyle="round,pad=0,rounding_size=0.03", fc="white", ec=INK, lw=0.7)); ax.text(x + 2.055, yk, "−n", fontsize=6.8, ha="center", va="center", color=INK, fontweight="bold")
ax.text(x + 2.22, yk, "q of 0.05 or more in that analysis", fontsize=6.4, va="center")
ax.text(x + 3.95, yk, "small number under the mark = BH q", fontsize=6.4, va="center")
yk -= 0.21; x = 0.5
ax.text(x - 0.03, yk, "annotated genes:", fontsize=6.4, va="center")
ticks = [0, 1, 2, 5, 10, 20, 50, VMAX]
for i, v in enumerate(ticks):
    ax.add_patch(Rectangle((x + 0.85 + i * 0.3, yk - 0.075), 0.28, 0.15, fc=cmap(nrm(v)), ec="none")); ax.text(x + 0.99 + i * 0.3, yk, str(v), fontsize=6.4, ha="center", va="center", color="white" if nrm(v) > 0.56 else INK)
ax.text(x + 0.85 + len(ticks) * 0.3 + 0.08, yk, "one colour scale for all rows (logarithmic)\nannotation counts; no genome search (miniprot check not run)", fontsize=6.4, va="center", linespacing=1.1)
footer(fig, "Six orthogroups = among those tested in all four analyses. Not-supported rows are shown for the record only.")
STEM = f"FIGURE_F2_CAFE_orthogroups_Clariidae_stem_DRAFT_{DATE}{VER}"
save(fig, STEM, DPI)
hdrv = ["row_group", "orthogroup", "name_shown"] + ["annotated_genes_" + s for s in SP]
for run in RULE_RUNS: hdrv += [f"{run}|change", f"{run}|BH_q", f"{run}|family_P", f"{run}|mark"]
hdrv += ["family_unit", "physical_cluster_Gar", "n_clusters_Gar", "clusters_Gar", "physical_cluster_Mac", "n_clusters_Mac", "clusters_Mac", "HOGweave_input", "reason_not_tested_with_17_proteomes"]
write_values(STEM, hdrv, VAL, ["F2 values shown. Counts, change, q, family P: L78 CAFE_family_table_2026-12-02.tsv (checked here against PLOTREADY_CAFE_top_families and A4_rule_all_orthogroups: 0 differences).",
                               "mark: filled = family P < 0.05 and BH q < 0.05 over all orthogroups tested in that analysis; open = not; change = inferred change in annotated gene count on the Clariidae stem.",
                               "Columns in the tree order of F1 panel A. physical cluster = 500-kb rule, minimum 3 members (L46); annotation sources in the legend."])
print("VMAX", VMAX, "rows", len(VAL), "bottom", yk)

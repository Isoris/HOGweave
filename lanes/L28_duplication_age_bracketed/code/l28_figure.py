"""L28 figure proposal: duplication landscape on the species-tree axis (left) beside the organization profile (right), per family.
Reads the node and profile tables of one run; writes PNG (500 dpi) + PDF + source data.
    python -B l28_figure.py [--tag 2026-11-30_TEST] [--ensemble LA|strict]
"""
import os, sys, csv, argparse, random
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import l28_lib as L

RES = os.path.join(os.path.dirname(HERE), "RESULTS")
POS = {"(above the root of the sampled species)": 0.0, "N0": 1.0, "N12": 2.0, "N13": 3.0, "N14": 4.0, "N15": 3.5, "(present: tip species)": 5.0}
XT = [(0.0, "older\nthan N0"), (1.0, "N0"), (2.0, "N12"), (3.0, "N13"), (3.5, "N15"), (4.0, "N14"), (5.0, "present")]
LANES = ["before the Gar-Mac split", "after the split, Gar lineage", "after the split, Mac lineage", "unresolved (support or root)"]
LANE_LAB = ["before the\nGar-Mac split", "after the split,\nGar lineage", "after the split,\nMac lineage", "unresolved\n(support / root)"]
COL = {"before the Gar-Mac split": "#4C6A92", "after the split, Gar lineage": "#B5651D", "after the split, Mac lineage": "#2E7D5B", "unresolved (support or root)": "#9A9A9A"}
ORG = ["tandem neighbours (no locus between the closest pair)", "same 500-kb region", "same chromosome, other region", "different chromosomes"]
ORG_LAB = ["tandem neighbours", "same 500-kb region", "same chromosome,\nother region", "different\nchromosomes"]
ORG_COL = ["#3B4CC0", "#8DB0FE", "#F4987A", "#B40426"]


def rd(path):
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t"))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--tag", default="2026-11-30_TEST"); ap.add_argument("--ensemble", default="LA"); ap.add_argument("--families", default=",".join(L.DEFAULT_FAMILIES))
    a = ap.parse_args(); sfx = "_LA" if a.ensemble == "LA" else ""; ens_name = L.LOSS_AWARE if sfx else L.STRICT
    N = rd(os.path.join(RES, f"L28_duplication_nodes_{a.tag}.tsv")); P = rd(os.path.join(RES, f"L28_profile_rows_{a.tag}.tsv"))
    posc = os.path.join(RES, f"L28_control_POS_cells_{a.tag.replace('_TEST', '')}.tsv")
    pos = [r for r in rd(posc) if r["root_ensemble"] == ens_name and r["kind"] == "POS-"] if os.path.exists(posc) else []
    plt.rcParams.update({"font.size": 11, "font.family": "DejaVu Sans"})
    _nf = len(a.families.split(","))          # 2026-12-01 fix round: one row per family of the call (two rows and the same canvas for the default TRIM,CTL)
    fig = plt.figure(figsize=(10, 10.4 if _nf == 2 else max(5.6, 5.2 * _nf))); rng = random.Random(1)
    gs = fig.add_gridspec(_nf, 2, width_ratios=[1.55, 1.0], hspace=0.5, wspace=0.42, left=0.14, right=0.97, top=0.89, bottom=0.17)
    src = []
    for fi, fam in enumerate(a.families.split(",")):
        ax = fig.add_subplot(gs[fi, 0])
        X = [r for r in N if r["family"] == fam and (int(r["Gar_leaves"]) > 0 or int(r["Mac_leaves"]) > 0)]
        counts = {l: 0 for l in LANES}
        for r in X:
            st = r["state" + sfx]
            if st in ("BRACKETED", "ONE_SIDED_TIP", "ONE_SIDED_ROOT") and r["age_class" + sfx] in LANES[:3]:
                lane = r["age_class" + sfx]
            elif st.startswith("UNRESOLVED"):
                lane = LANES[3]
            else:
                continue
            ob, yb = r["older_bound" + sfx], r["younger_bound" + sfx]
            x0, x1 = POS.get(ob), POS.get(yb)
            li = LANES.index(lane); y = 3 - li + rng.uniform(-0.36, 0.36); counts[lane] += 1
            src.append(dict(family=fam, root_ensemble=ens_name, node_id=r["node_id"], lane=lane, state=st, older_bound=ob, younger_bound=yb, x_older=x0 if x0 is not None else "", x_younger=x1 if x1 is not None else "", y=round(y, 3)))
            if x0 is None or x1 is None:
                continue
            c = COL[lane]
            if st == "ONE_SIDED_TIP":
                ax.annotate("", xy=(x1 + 0.12, y), xytext=(x0, y), arrowprops=dict(arrowstyle="->", color=c, lw=0.8, alpha=0.75))
            elif st == "ONE_SIDED_ROOT":
                ax.annotate("", xy=(x0 - 0.12, y), xytext=(x1, y), arrowprops=dict(arrowstyle="->", color=c, lw=0.8, alpha=0.75))
            else:
                ax.plot([x0, x1], [y, y], color=c, lw=0.8, alpha=0.75)
            ax.plot([x0, x1], [y, y], "o", ms=2.2, color=c, alpha=0.8)
        ax.axvline(2.0, color="black", lw=1.2, ls="--")
        ax.text(2.08, 3.45, "Gar-Mac split", ha="left", va="center", fontsize=11)
        ax.set_xlim(-0.3, 5.4); ax.set_ylim(-0.6, 3.6)
        ax.set_yticks([3, 2, 1, 0]); ax.set_yticklabels([f"{LANE_LAB[i]}\n(n = {counts[LANES[i]]})" for i in range(4)], fontsize=11)
        for i, l in enumerate(LANES):
            ax.get_yticklabels()[i].set_color(COL[l])
        ax.set_xticks([p for p, _ in XT]); ax.set_xticklabels([t for _, t in XT], fontsize=11)
        ax.set_title(f"{L.FAMNAME[fam]}: duplication nodes", fontsize=12, loc="left"); ax.set_xlabel("species-tree node (ordinal, not to scale; N13-N14 Gar side, N15 Mac side)", fontsize=11)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        # ----- organization profile
        bx = fig.add_subplot(gs[fi, 1]); Q = [p for p in P if p["family"] == fam and p["root_ensemble"] == ens_name]
        groups = [(LANES[0], [p for p in Q if p["age_class"] == LANES[0]]), (LANES[1], [p for p in Q if p["age_class"] == LANES[1]]),
                  (LANES[2], [p for p in Q if p["age_class"] == LANES[2]]), ("NEG- shuffled ages", Q)]
        for gi, (g, rows) in enumerate(groups):
            y = 3 - gi; left = 0.0; n = len(rows)
            for oi, oc in enumerate(ORG):
                k = sum(1 for p in rows if p["org_class"] == oc); w = k / n if n else 0
                bx.barh(y, w, left=left, color=ORG_COL[oi], edgecolor="white", height=0.66, hatch="//" if gi == 3 else None)
                if w >= 0.14:
                    bx.text(left + w / 2, y, str(k), ha="center", va="center", fontsize=11, color="white" if oi in (0, 3) else "black")
                src.append(dict(family=fam, root_ensemble=ens_name, profile_group=g, org_class=oc, rows=k, total=n, fraction=round(w, 3)))
                left += w
        bx.set_yticks([3, 2, 1, 0]); bx.set_yticklabels([f"{LANE_LAB[0]}\n(n = {len(groups[0][1])})", f"{LANE_LAB[1]}\n(n = {len(groups[1][1])})", f"{LANE_LAB[2]}\n(n = {len(groups[2][1])})", f"NEG- ages\nshuffled (pooled)"], fontsize=11)
        bx.set_xlim(0, 1); bx.set_xlabel("fraction of node x haplotype rows\n(hatched NEG- = all ages pooled)", fontsize=11); bx.set_ylim(-0.6, 3.6)
        bx.set_title("organization of the closest pair", fontsize=12, loc="left")
        for s in ("top", "right"):
            bx.spines[s].set_visible(False)
    # colour key for the organization classes, written as labels (no numbers)
    kx = fig.add_axes([0.14, 0.01, 0.84, 0.06]); kx.axis("off")
    for i, (lab, c) in enumerate(zip(ORG_LAB, ORG_COL)):
        x0 = (i % 2) * 0.5; y0 = 0.6 if i < 2 else 0.1
        kx.add_patch(plt.Rectangle((x0, y0), 0.03, 0.3, color=c, transform=kx.transAxes))
        kx.text(x0 + 0.04, y0 + 0.15, "organization: " + lab.replace("\n", " "), va="center", fontsize=11, transform=kx.transAxes)
    pos_txt = ("POS- planted brackets recovered: " + ", ".join(f"{r['cell'].split(' ')[0]} {float(r['recovered_fraction']):.2f}" for r in pos)) if pos else "POS- control: see L28_control_POS_cells"
    fig.suptitle("Duplication brackets (node names, not dates) - TEST TREES, NOT THE RUN OF RECORD\n" + f"{ens_name}; segments = bracket, arrows = one-sided", fontsize=12, y=0.985)
    fig.text(0.14, 0.085, pos_txt.replace("recovered: ", "recovered:\n"), fontsize=11, color="#333333", va="center")
    out = os.path.join(RES, f"L28_FIG_duplication_landscape_{a.tag}_{a.ensemble}")
    fig.savefig(out + ".png", dpi=500); fig.savefig(out + ".pdf")
    L.write_tsv(out + "_source_data.tsv", src, f"Source data of {os.path.basename(out)}.png: one row per mark (landscape) or per bar segment (profile). TEST TREES, NOT THE RUN OF RECORD unless the tag says otherwise.",
                ["family", "root_ensemble", "node_id", "lane", "state", "older_bound", "younger_bound", "x_older", "x_younger", "y", "profile_group", "org_class", "rows", "total", "fraction"])
    print(out)


if __name__ == "__main__":
    main()

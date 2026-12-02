# -*- coding: utf-8 -*-
"""L88 fix round b (2026-12-02, after the verifier): the same trees, groups and values as l88_family_trees.py (no tree is rerun, no value
recomputed); FIGURE changes only:
  - page 7.2 in wide (183 mm), tips 6.0 pt, every other label >= 5.6 pt, row 0.104 in;
  - no page taller than 9.7 in: a tall tree is cut into parts at a row boundary that no group span crosses (dashed residual spans included);
    part 1 carries the header and the key, later parts a short header, the column heads, the clipped backbone and "continued";
  - key: species names italic, source of the cluster column, wording for the support of one-copy groups, mark definitions;
  - "edge eA-B of the tree as serialised by gfcgraph (B4_figure_nodes)"; family-total line on the first page of a family;
  - mark column and LG15 column only on a page that has such a tip;
  - NLR: "Not covered" line on every page, totals at the Gar-Mac level, cluster key naming the L21 label clusters.
Outputs carry the suffix _b. Reads the same stored tables as l88_family_trees.py and reuses its tree code.

usage: python -B -X utf8 l88_family_trees_b.py --family TRIM --b4 <run folder> [--loci <locus_membership.tsv>] --out <RESULTS>
        --run-label "run of record, gfcgraph 0.7.1" --stem SuppFig_tree_TRIM [--only TRIM_S06] [--not-of-record]
"""
import argparse, csv, json, os, re, sys, collections, textwrap

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import l88_family_trees as A            # Tree, annotate, read_tsv, colours, tip_row (figure code of the first round; nothing is run on import)
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle, Polygon

NAVY, GAR, MAC, FUSC, TEAL, TEAL_L, ORANGE, GREYD, GREYM, GREYL, PURPLE, RED = A.NAVY, A.GAR, A.MAC, A.FUSC, A.TEAL, A.TEAL_L, A.ORANGE, A.GREYD, A.GREYM, A.GREYL, A.PURPLE, A.RED
ABBR, CLARIID, FAMILY_NAME = A.ABBR, A.CLARIID, A.FAMILY_NAME
W = 7.2; RH0 = 0.104; RH_MIN = 0.097; FOOT = 0.44; MAXH = 9.7      # row height 0.104 in; a tree may go down to 0.097 in when that keeps it on one page or on the verifier's cuts (tips stay 6.0 pt = 0.083 in)
FS = 6.0; FS2 = 5.6            # tips; every other label of the row area
X0, X1 = 0.14, 2.42            # tree
XL = 2.50                      # tip label column
XG = 3.93; XGL = XG + 0.12     # group strip, group label
XC = 5.50; XCL = XC + 0.11     # cluster strip, cluster label
XM = 6.72; XM2 = 6.98          # marks (only when the page has such a tip)
# cuts of the verifier (v8_split.out.txt): rows after which a new part starts; used when every part fits, else the same rule is applied to the heights of this layout
CUTS = {"TRIM_S01": [47, 132, 217], "CTL_S01": [65, 150], "TRIM_S02": [56], "TRIM_S03": [61]}
MARKS = {"TRIM": ("T16", A.TRIM16,
                  "T16 (star): tip inside the TRIM16-like locus of record (cluster table of the 500-kb rule, labels GFC007 / GFC008 / GFC009: Gar LG02 3.77-5.57 Mb, Mac LG08 40.86-42.05 Mb; "
                  "44 Gar and 40 Mac copies in the locus); {n_fam} of these copies ({n_gar} Gar, {n_mac} Mac) are tips of the trees of this family, {n} on this page. "
                  "The cluster column uses the HOGweave inclusive view, whose LG02 cluster starts at 3.52 Mb (58 copies)."),
         "NLR": ("A18", A.A18, "A18 (star): Gar copy inside candidate poly-INV A18 (LG12:0.72-11.67 Mb); {n} on this page, {n_fam} in the 9 trees drawn. The star marks only copies of the trees drawn.")}
CLUSTER_SRC = {"TRIM": "Cluster column: clusters of the HOGweave inclusive view (500-kb rule, at least 3 copies); id = haplotype LG:start in Mb (copies in the cluster).",
               "CTL": "Cluster column: clusters of the HOGweave inclusive view (500-kb rule, at least 3 copies); id = haplotype LG:start in Mb (copies in the cluster).",
               "NLR": "Cluster column: L21 clusters of labels GFC012 / GFC015 (500-kb rule, at least 3 members; a copy is placed by its coordinates); 'not in a cluster' = outside these label clusters."}
NLR_NOT_COVERED = ("Not covered: NLR_S01 (the LG12 / A18 cluster orthogroups OG0000412 + OG0000177) and NLR_S02 (Galaxy jobs, not submitted), NLR_S09 (no tree possible: 5 sequences); "
                   "23 priority-2 subsets not planned.")
SPECIES_KEY = [("Clarias_gariepinus", "Gar, ", "C. gariepinus", " haplotype of the F1 assembly"), ("Clarias_macrocephalus", "Mac, ", "C. macrocephalus", " haplotype of the F1 assembly"),
               ("Clarias_fuscus", "Cfu, ", "C. fuscus", ""), ("Channallabes_apus", "Chap, ", "Ch. apus", ""), ("Clarias_dussumieri", "Cdu, ", "C. dussumieri", ""),
               ("Trichomycterus_rosablanca", "Tro, ", "T. rosablanca", ", outgroup species")]


def rich(ax, fig, x, y, parts, fontsize, color):
    """one line made of (string, italic?) pieces; the italic pieces are set through mathtext (Arial italic), so the line is ONE text object and keeps its spaces"""
    line = "".join(("$\\mathit{" + s_.replace(" ", "\\ ") + "}$") if it else s_.replace("$", "\\$") for s_, it in parts if s_)
    ax.text(x, y, line, fontsize=fontsize, color=color, va="center", ha="left")


def free_boundaries(nrow, spans):
    """row counts k (1..nrow-1) after which a cut crosses no group span (spans = (first, last) 0-based rows of a group, dashed spans included)"""
    blocked = set()
    for a, b in spans:
        for k in range(a + 1, b + 1): blocked.add(k)
    return [k for k in range(1, nrow) if k not in blocked]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--family", required=True); ap.add_argument("--b4", required=True); ap.add_argument("--loci", default="")
    ap.add_argument("--out", required=True); ap.add_argument("--run-label", required=True); ap.add_argument("--stem", required=True)
    ap.add_argument("--only", default=""); ap.add_argument("--dpi", type=int, default=560); ap.add_argument("--date", default="2026-12-02")
    ap.add_argument("--not-of-record", action="store_true"); ap.add_argument("--suffix", default="_b")
    ap.add_argument("--pages-dir-tag", default="", help="added to the name of the PNG folder")
    ap.add_argument("--cluster-intervals", default=""); ap.add_argument("--cluster-family-ids", default="")
    a = ap.parse_args()
    fam = a.family; b4 = a.b4; SUF = a.suffix
    pages_dir = os.path.join(a.out, f"{a.stem}_pages_{a.date}{SUF}{a.pages_dir_tag}"); os.makedirs(pages_dir, exist_ok=True)
    rt = A.read_tsv
    leaves = rt(os.path.join(b4, f"B4_figure_leaves_{fam}.tsv")); nodes = rt(os.path.join(b4, f"B4_figure_nodes_{fam}.tsv"))
    copies = {r["leaf"]: r for r in rt(os.path.join(b4, f"B4_copies_{fam}.tsv"))}
    n_other_level = 0
    for r in copies.values():
        r["group_as_stored"] = r["group"]
        if r["group"] and r.get("assignment_state", "") not in ("assigned_root_stable_group", "in_residual_group", ""):
            r["group"] = ""; n_other_level += 1
    prov = rt(os.path.join(b4, f"B4_group_provenance_{fam}.tsv"))
    trees = [r for r in rt(os.path.join(b4, f"B4_trees_{fam}.tsv")) if r["tree_file"]]
    e2e = {r["copy_id"]: r for r in rt(os.path.join(b4, f"B4_end_to_end_{fam}.tsv"))}
    info = json.load(open(os.path.join(b4, f"B4_run_info_{fam}.json"), encoding="utf8"))
    loci = {}
    if a.loci:
        for r in rt(a.loci):
            if r["view"] == "inclusive_gap500kb_min3": loci[r["copy_id"]] = r
    locus_n = collections.Counter(r["R4_locus"] for r in loci.values() if r["R4_locus_kind"] == "cluster")
    if a.cluster_intervals:
        ivs = [r for r in rt(a.cluster_intervals) if r["family_id"] in a.cluster_family_ids.split(",")]
        ivs.sort(key=lambda r: (r["counted_once"] != "True", -int(r["n_members"])))
        for r in leaves:
            if not r["copy_id"] or not r["start"]: continue
            hit = next((v for v in ivs if v["hap"] == r["hap"] and v["chrom"] == r["chrom"] and int(r["start"]) <= int(float(v["end"])) and int(r["end"]) >= int(float(v["start"]))), None)
            if hit:
                lid = f"LC|L21_500kb|{hit['family_id']}|{hit['hap']}|{hit['chrom']}:{int(float(hit['start']))}-{int(float(hit['end']))}"
                loci[r["copy_id"]] = {"R4_locus_kind": "cluster", "R4_locus": lid}; locus_n[lid] = int(hit["n_members"])
            else: loci[r["copy_id"]] = {"R4_locus_kind": "outside the clusters of the label", "R4_locus": ""}

    def locus_short(lid):
        hap, co = lid.split("|")[3], lid.split("|")[4]; ch, se = co.split(":")
        return f"{hap} {ch.split('_')[-1]}:{int(se.split('-')[0]) / 1e6:.2f}"

    MK_NAME, MK_IV, MK_TEXT = MARKS.get(fam, ("", {}, ""))
    def marked(r): return bool(r["hap"] in MK_IV and r["chrom"] == MK_IV[r["hap"]][0] and r["start"] and int(r["start"]) <= MK_IV[r["hap"]][2] and int(r["end"]) >= MK_IV[r["hap"]][1])
    leaf_by_tree = collections.defaultdict(list); nodes_by_tree = collections.defaultdict(list); prov_by_tree = collections.defaultdict(list)
    for r in leaves: leaf_by_tree[r["tree_id"]].append(r)
    for r in nodes: nodes_by_tree[r["tree_id"]].append(r)
    for r in prov: prov_by_tree[r["tree_id"]].append(r)
    # ---- family totals (stored tables; Gar-Mac level)
    fam_leaves = [r for r in leaves if r["tree_id"] in {t["subset_id"] for t in trees}]
    F = {"trees": len(trees), "seq": len(fam_leaves), "gm": sum(1 for r in fam_leaves if r["hap"]), "counted": sum(1 for r in fam_leaves if r["leaf_label"] in copies),
         "groups": len({(c["subset_id"], c["group"]) for c in copies.values() if c["group"]}), "in_groups": sum(1 for c in copies.values() if c["group"]),
         "res_groups": len({(c["subset_id"], c["group"]) for c in copies.values() if c["group"] and c["group_kind"] == "residual"}),
         "in_res": sum(1 for c in copies.values() if c["group"] and c["group_kind"] == "residual"),
         "unres_root": sum(1 for c in copies.values() if not c["group"] and "not_assessable" not in c.get("assignment_cause", "")),
         "not_assess": sum(1 for c in copies.values() if not c["group"] and "not_assessable" in c.get("assignment_cause", "")),
         "no_tree": info.get("copies_by_assignment_state", {}).get("analysis_not_completed", ""),
         "mark": sum(1 for r in fam_leaves if marked(r)), "mark_gar": sum(1 for r in fam_leaves if marked(r) and r["hap"] == "Gar"), "mark_mac": sum(1 for r in fam_leaves if marked(r) and r["hap"] == "Mac"),
         "lg15": sum(1 for r in fam_leaves if "LG15" in r["chrom"])}
    unres_by_tree = collections.Counter(c["subset_id"] for c in copies.values() if not c["group"])
    fam_line = (f"{FAMILY_NAME.get(fam, fam)}, all {F['trees']} trees{' drawn' if fam == 'NLR' else ''}: {F['seq']:,} sequences; {F['counted']} counted copies in trees = {F['in_groups']} in {F['groups']} tree groups "
                f"({F['in_res']} in {F['res_groups']} residual groups) + {F['unres_root'] + F['not_assess']} without a group ("
                + "; ".join(f"{k} {v}" for k, v in sorted(unres_by_tree.items())) + (": unresolved by root" if not F["not_assess"] else ": Gar-Mac level not assessable" if not F["unres_root"] else "")
                + f"); {F['gm'] - F['counted']} Gar / Mac sequence{'s' if F['gm'] - F['counted'] != 1 else ''} of the trees {'are' if F['gm'] - F['counted'] != 1 else 'is'} not {'counted copies' if F['gm'] - F['counted'] != 1 else 'a counted copy'}; {F['no_tree']} copies with tree input but no tree. "
                + (f"{F['lg15']} tip{'s' if F['lg15'] != 1 else ''} on LG15." if F["lg15"] else "No tip on LG15."))
    if fam == "NLR": fam_line += " Totals are at the Gar-Mac level (the stored totals of the run also count the group of the older level of NLR_S10)."

    tip_rows = []; index_rows = []
    pdf_path = os.path.join(a.out, f"{a.stem}_{a.date}{SUF}.pdf"); pdf = PdfPages(pdf_path)
    todo = [t for t in trees if not a.only or t["subset_id"] in a.only.split(",")]
    plan = []          # (tree record, parts) after the dry pass
    pdf_page = 0
    for tno, tr in enumerate(todo, 1):
        tid = tr["subset_id"]; L = {r["leaf_label"]: r for r in leaf_by_tree[tid]}
        RH = RH0
        T = A.Tree(nodes_by_tree[tid]); assert set(T.leaf.values()) == set(L), tid
        allp = prov_by_tree[tid]; P = [r for r in allp if r["level_is_primary"] == "yes"]; pinfo = {r["group"]: r for r in P}
        redge = None; nroots = tr.get("roots_run", ""); nla = ""
        for r in allp:
            m = re.search(r"min_dup_min_loss#1of(\d+):e(\d+)-(\d+)", r["roots_with_group"])
            if m: redge = (int(m.group(2)), int(m.group(3))); nla = m.group(1); break
        if redge:
            where = f"edge e{redge[0]}-{redge[1]} of the tree as serialised by gfcgraph (B4_figure_nodes)"
            rootnote = (f"Display root: root 1 of the {nla} tied roots with the fewest duplications, then the fewest losses ({where}; {nroots} roots in the stored set); every root was kept in the run and no root is chosen by it."
                        if nla != "1" else f"Display root: the one root with the fewest duplications, then the fewest losses ({where}; {nroots} root(s) in the stored set).")
            root_kind = f"loss-aware root 1 of {nla} (e{redge[0]}-{redge[1]}, node indices of B4_figure_nodes)"
        else:
            redge = T.midpoint_edge(); root_kind = "midpoint (no stored group names a root)"
            rootnote = "Display root: midpoint (no stored group of this tree names a root); the run kept every tied root and chose none."
        root = T.root_on(*redge); order = A.annotate(root)
        for x in order:
            if x["ch"]: x["ch"].sort(key=lambda c: (len(c["leaves"]), c["leaves"][0]))
        order = A.annotate(root)
        def is_f1(lbl): return L[lbl]["species"] in ("Clarias_gariepinus", "Clarias_macrocephalus")
        rows = []
        st = [root]
        while st:
            x = st.pop()
            if "leaf" in x: x["y"] = len(rows); rows.append({"kind": "tip", "node": x}); continue
            if x is not root and not any(is_f1(l) for l in x["leaves"]): x["y"] = len(rows); x["collapsed"] = True; rows.append({"kind": "clade", "node": x}); continue
            for c in reversed(x["ch"]): st.append(c)
        for x in reversed(order):
            if "y" not in x and x["ch"] and all("y" in c for c in x["ch"]): x["y"] = (min(c["y"] for c in x["ch"]) + max(c["y"] for c in x["ch"])) / 2
        nrow = len(rows); leaf_row = {}
        for i, rw in enumerate(rows):
            for l in rw["node"]["leaves"]: leaf_row[l] = i
        ncl = 0
        for rw in rows:
            if rw["kind"] == "clade": ncl += 1; rw["node"]["cid"] = f"{tid}.c{ncl:03d}"; rw["node"]["cno"] = ncl
        groups = collections.defaultdict(list)
        for lbl in L:
            c = copies.get(lbl)
            if c and c["group"]: groups[c["group"]].append(lbl)
        ginfo = {}
        for g, mem in groups.items():
            ys = sorted(leaf_row[m] for m in mem); pr = pinfo.get(g, {})
            other = [y for y in range(ys[0], ys[-1] + 1) if y not in set(ys) and rows[y]["kind"] == "tip" and rows[y]["node"]["leaf"] in copies]
            ginfo[g] = {"rows": ys, "kind": copies[mem[0]]["group_kind"], "n_gar": sum(L[m]["hap"] == "Gar" for m in mem), "n_mac": sum(L[m]["hap"] == "Mac" for m in mem),
                        "sh": pr.get("SH_aLRT", ""), "uf": pr.get("UFBoot", ""), "above": pr.get("branch_above_node", ""), "other": other}
        maxd = max(x["depth"] for x in order if "leaf" in x) or 1.0; sx = (X1 - X0) / maxd
        root_depth = {x["leaf"]: x["depth"] for x in order if "leaf" in x}
        def xx(d): return X0 + d * sx
        def yy(r): return (r + 0.5) * RH
        page_marks = sum(1 for r in L.values() if marked(r)); page_lg15 = sum(1 for r in L.values() if "LG15" in r["chrom"])
        page_lg15_masked = sum(1 for r in L.values() if "LG15" in r["chrom"] and r["copy_id"] and e2e.get(r["copy_id"], {}).get("excluded_interval") == "True")
        show_mark = page_marks > 0; show_lg15 = page_lg15 > 0

        def draw_rows(tx, collect, r0=0, r1=10 ** 9):
            """all rows of the tree in row coordinates (inches); the axes limits of a part clip them"""
            cnt = collections.Counter()
            kw = {"clip_on": True}
            st = [root]
            while st:
                x = st.pop()
                if x.get("collapsed"):
                    far = max(xx(root_depth[l]) for l in x["leaves"]) if len(x["leaves"]) > 1 else xx(x["depth"])
                    xa = xx(x["depth"] - x["len"]); xb = xx(x["depth"]); yv = yy(x["y"])
                    tx.plot([xa, xb], [yv, yv], color=NAVY, lw=0.45, solid_capstyle="butt", zorder=2)
                    if r0 <= x["y"] < r1: tx.add_patch(Polygon([[xb, yv], [max(far, xb + 0.10), yv - RH * 0.36], [max(far, xb + 0.10), yv + RH * 0.36]], closed=True, fc=GREYL, ec=GREYM, lw=0.3, zorder=2))
                    x["xtip"] = max(far, xb + 0.10); continue
                if "leaf" in x:
                    xa = xx(x["depth"] - x["len"]); xb = xx(x["depth"]); yv = yy(x["y"])
                    tx.plot([xa, xb], [yv, yv], color=NAVY, lw=0.45, solid_capstyle="butt", zorder=2); x["xtip"] = xb; continue
                yv = yy(x["y"]); xb = xx(x["depth"])
                if x is not root: tx.plot([xx(x["depth"] - x["len"]), xb], [yv, yv], color=NAVY, lw=0.45, solid_capstyle="butt", zorder=2)
                tx.plot([xb, xb], [yy(min(c["y"] for c in x["ch"])), yy(max(c["y"] for c in x["ch"]))], color=NAVY, lw=0.45, zorder=2)
                if x is not root and x["sh"] is not None and x["uf"] is not None:
                    if x["sh"] >= 80 and x["uf"] >= 95: tx.plot([xb], [yv], "o", ms=1.9, mfc=NAVY, mec=NAVY, mew=0.3, zorder=4); cnt["filled"] += 1
                    elif x["uf"] >= 70: tx.plot([xb], [yv], "o", ms=1.9, mfc="white", mec=NAVY, mew=0.35, zorder=4); cnt["open"] += 1
                for c in x["ch"]: st.append(c)
            for i, rw in enumerate(rows):
                x = rw["node"]; yv = yy(i)
                if not (r0 <= i < r1): continue          # labels, strips and marks of the rows of this part only (the tree lines are clipped by the axes)
                if rw["kind"] == "clade":
                    spc = collections.Counter(L[l]["species"] for l in x["leaves"])
                    parts = [f"{ABBR[s]} {n}" for s, n in sorted(spc.items(), key=lambda kv: (kv[0] not in CLARIID, -kv[1], kv[0]))]
                    txt = ", ".join(parts) if len(parts) <= 3 else f"{len(x['leaves'])} tips of {len(spc)} species"
                    tx.plot([x["xtip"] + 0.02, XL - 0.03], [yv, yv], color=GREYL, lw=0.25, ls=(0, (1, 2)), zorder=1)
                    tx.text(XL, yv, f"c{x['cno']:03d}: {txt}", fontsize=FS2, color=GREYD, va="center", ha="left", style="italic", **kw)
                    if collect:
                        for l in x["leaves"]: tip_rows.append((i, A.tip_row(a, fam, 0, tid, i + 1, "collapsed clade " + x["cid"], L[l], copies.get(l), e2e, loci, locus_short, locus_n, pinfo, "__none__")))
                    continue
                lbl = x["leaf"]; r = L[lbl]; sp = r["species"]; col = A.sp_colour(sp); c = copies.get(lbl)
                tx.plot([x["xtip"]], [yv], "o", ms=1.7, mfc=col, mec=col, mew=0, zorder=3)
                tx.plot([x["xtip"] + 0.03, XL - 0.03], [yv, yv], color=GREYL, lw=0.25, ls=(0, (1, 2)), zorder=1)
                f1 = sp in ("Clarias_gariepinus", "Clarias_macrocephalus")
                if f1 and r["copy_id"]:
                    gid = r["copy_id"].split(":", 1)[1]
                    if gid.startswith("wl06") or len(gid) > 16: gid = "cand. " + r["chrom"].split("_")[-1] + ":" + f"{int(r['start']) / 1e6:.2f}"
                    tx.text(XL, yv, f"{ABBR[sp]} {gid}", fontsize=FS, color=col, va="center", ha="left", fontweight="bold", **kw)
                elif f1: tx.text(XL, yv, f"{ABBR[sp]} {r['seq_id']} (not counted)", fontsize=FS2, color=col, va="center", ha="left", **kw); cnt["notcat"] += 1
                else: tx.text(XL, yv, f"{ABBR[sp]} {r['seq_id']}", fontsize=FS, color=col, va="center", ha="left", **kw)
                if c and c["group"]:
                    g = c["group"]; k = c["group_kind"]; gr_ = ginfo[g]["rows"]; t_ = 0.011 if i == gr_[0] else 0.0; b_ = 0.011 if i == gr_[-1] else 0.0
                    if k == "residual":
                        tx.add_patch(Rectangle((XG, yv - RH / 2 + t_), 0.075, RH - t_ - b_, fc=ORANGE, ec="none", zorder=2)); tx.add_patch(Rectangle((XG, yv - RH / 2 + t_), 0.075, RH - t_ - b_, fc="none", ec="white", hatch="////", lw=0, zorder=3))
                    elif k == "singleton": tx.add_patch(Rectangle((XG, yv - RH / 2 + 0.008), 0.075, RH - 0.016, fc=TEAL_L, ec=TEAL, lw=0.3, zorder=2))
                    else: tx.add_patch(Rectangle((XG, yv - RH / 2 + t_), 0.075, RH - t_ - b_, fc=TEAL, ec="none", zorder=2))
                elif c:
                    tx.add_patch(Rectangle((XG, yv - RH / 2 + 0.008), 0.075, RH - 0.016, fc="white", ec=GREYD, lw=0.3, zorder=2))
                    why = "level not assessable" if "not_assessable" in c.get("assignment_cause", "") else "unresolved by root"
                    tx.text(XGL, yv, f"no group: {why}", fontsize=FS2, color=GREYD, va="center", ha="left", style="italic", **kw)
                lm = loci.get(r["copy_id"]) if r["copy_id"] else None
                if lm:
                    if lm["R4_locus_kind"] == "cluster":
                        hc = GAR if r["hap"] == "Gar" else MAC
                        tx.add_patch(Rectangle((XC, yv - RH / 2), 0.075, RH, fc=hc, ec="white", lw=0.2, zorder=2))
                        tx.text(XCL, yv, f"{locus_short(lm['R4_locus'])} ({locus_n[lm['R4_locus']]})", fontsize=FS2, color=hc, va="center", ha="left", **kw)
                    else: tx.text(XCL, yv, "not in a cluster", fontsize=FS2, color=GREYM, va="center", ha="left", style="italic", **kw)
                if marked(r): tx.plot([XM], [yv], marker="*", ms=4.8, mfc="#111111", mec="#111111", mew=0, zorder=4)
                if "LG15" in r["chrom"]:
                    masked = bool(r["copy_id"]) and e2e.get(r["copy_id"], {}).get("excluded_interval") == "True"
                    tx.plot([XM2], [yv], marker="s", ms=3.0, mfc=RED if masked else "white", mec=RED, mew=0.5, zorder=4)
                if collect: tip_rows.append((i, A.tip_row(a, fam, 0, tid, i + 1, "tip", r, c, e2e, loci, locus_short, locus_n, pinfo, "__none__")))
            for g, gi in sorted(ginfo.items(), key=lambda kv: kv[1]["rows"][0]):
                if not (r0 <= gi["rows"][0] < r1): continue
                ys = gi["rows"]; ya, yb = yy(ys[0]) - RH / 2, yy(ys[-1]) + RH / 2; col = ORANGE if gi["kind"] == "residual" else TEAL; mrows = set(ys)
                if not gi["other"]: tx.plot([XG + 0.088, XG + 0.088], [ya + 0.011, yb - 0.011], color=col, lw=0.7, zorder=3, solid_capstyle="butt")
                else:
                    run = [ys[0]]
                    for y in range(ys[0] + 1, ys[-1] + 2):
                        if (y > ys[-1]) or (y in gi["other"]):
                            if run:
                                last_m = max(m for m in ys if run[0] <= m < y)
                                tx.plot([XG + 0.088, XG + 0.088], [yy(run[0]) - RH / 2 + 0.011, yy(last_m) + RH / 2 - 0.011], color=col, lw=0.7, zorder=3, solid_capstyle="butt"); run = []
                        elif not run and y in mrows: run = [y]
                    tx.plot([XG - 0.035, XG - 0.035], [ya + 0.011, yb - 0.011], color=col, lw=0.6, ls=(0, (2.2, 1.4)), zorder=3)
                    for y in (ys[0], ys[-1]): tx.plot([XG - 0.035, XG], [yy(y), yy(y)], color=col, lw=0.6, zorder=3)
                    cnt["nested"] += 1
                sid = g.split(".", 1)[1] if "." in g else g
                sup = f"{float(gi['sh']):.0f}/{float(gi['uf']):.0f}" if gi["sh"] not in ("", None) and gi["uf"] not in ("", None) else ("whole" if "whole tree" in gi["above"] else "tip")
                lab = f"{sid}  {'residual  ' if gi['kind'] == 'residual' else ''}{gi['n_gar']}G+{gi['n_mac']}M  {sup}"
                tx.text(XGL + 0.02, yy(ys[0]), lab, fontsize=FS2, color="#9a5b00" if gi["kind"] == "residual" else "#12665c", va="center", ha="left",
                        fontweight="bold" if gi["kind"] == "residual" else "normal", **kw)
            return cnt

        # ---- dry pass: counts and the tip table
        fig0 = plt.figure(figsize=(W, 2)); t0 = fig0.add_axes([0, 0, 1, 1]); cnt = draw_rows(t0, True); plt.close(fig0)
        # ---- numbers of the tree
        ngar = sum(r["hap"] == "Gar" for r in L.values()); nmac = sum(r["hap"] == "Mac" for r in L.values()); ncat = sum(1 for l in L if l in copies)
        nres = sum(1 for g in ginfo.values() if g["kind"] == "residual"); cres = sum(len(g["rows"]) for g in ginfo.values() if g["kind"] == "residual"); cgrp = sum(len(g["rows"]) for g in ginfo.values())
        nun = sum(1 for l in L if l in copies and not copies[l]["group"]); nna = sum(1 for l in L if l in copies and not copies[l]["group"] and "not_assessable" in copies[l].get("assignment_cause", ""))
        sp_count = collections.Counter(r["species"] for r in L.values()); ogs = collections.Counter(r["original_orthogroup"] for r in L.values() if r["original_orthogroup"])
        model = next((r["substitution_model"] for r in allp if r.get("substitution_model")), "not recorded")
        ogtxt = ", ".join(f"{k} ({v})" for k, v in ogs.most_common(4)) + (f" and {len(ogs) - 4} more" if len(ogs) > 4 else "")
        lines = []
        if tno == 1 and not a.only: lines.append((fam_line, True))
        lines.append((f"This tree: {len(L)} sequences: {ngar} Gar and {nmac} Mac haplotype sequences ({ncat} counted copies) and {len(L) - ngar - nmac} of 15 other catfish proteomes. "
                      f"Tree groups at the common ancestor of the two species: {len(ginfo)} ({cgrp} copies), of them {nres} residual ({cres} copies); {nun} copies without a group"
                      + (" (Gar-Mac level not assessable in this tree)." if nna and nna == nun else " (unresolved by root)." if nun else "."), False))
        lines.append((f"Maximum-likelihood tree, {model}; orthogroups (sequences): {ogtxt}. Tips of Gar and Mac are drawn one by one; "
                      + (f"clades without a Gar or Mac sequence are collapsed ({ncl} clade{'s' if ncl != 1 else ''}, ids c001...)." if ncl else "no clade collapsed.")
                      + ("" if show_lg15 else " No tip of this tree on LG15."), False))
        lines.append((rootnote, False))
        if fam == "NLR": lines.append((NLR_NOT_COVERED, True))
        WR = 152
        hl = [(ln, b) for para, b in lines for ln in textwrap.wrap(para, WR)]
        keyfull = ["Support after a group id = SH-aLRT / UFBoot of the branch above the group (stored value); a duplication was cut when SH-aLRT >= 80 and UFBoot >= 95, so a value below 80 / 95 is the "
                   "group's own branch and the cut was made at the supported duplication above it. For a group of one copy, the value is that of the branch above the copy together with its "
                   "other-species neighbours; 'tip' = no such branch; 'whole' = the group is the whole tree. G + M = Gar and Mac copies of the group.",
                   CLUSTER_SRC.get(fam, "")]
        if show_mark: keyfull.append(MK_TEXT.format(n=page_marks, n_fam=F["mark"], n_gar=F["mark_gar"], n_mac=F["mark_mac"]))
        if show_lg15: keyfull.append(f"LG15 (square): record on LG15; filled = masked in assembly v1.0.2 ({page_lg15_masked}), open = not masked ({page_lg15 - page_lg15_masked}).")
        src = os.path.basename(b4.rstrip("/")); long_src = len(src) > 45
        if long_src: keyfull.append(f"Source: {src}.")
        kf = [ln for para in keyfull for ln in textwrap.wrap(para, 158)]
        KSTEP = 0.098
        key_h = 0.14 + 6 * KSTEP + 0.02 + len(kf) * 0.09 + 0.01
        HEAD1 = 0.34 + len(hl) * 0.098 + 0.06 + key_h + 0.24
        HEADC = 0.46
        # ---- parts
        spans = [(g["rows"][0], g["rows"][-1]) for g in ginfo.values()]
        freeb = free_boundaries(nrow, spans)
        PADC = 0.045; SLACK = 0.035
        def rh_fit(cuts):
            """largest row height at which every part of these cuts is at most MAXH tall"""
            b = [0] + cuts + [nrow]
            return min((MAXH - (HEAD1 if i == 0 else HEADC + PADC) - FOOT - SLACK) / (b[i + 1] - b[i]) for i in range(len(b) - 1))
        want = CUTS.get(tid, [])
        assert all(k in freeb for k in want), (tid, want)
        cuts = []; cut_rule = "one page"
        if rh_fit([]) >= RH_MIN and not want: RH = min(RH0, rh_fit([]))
        elif want and rh_fit(want) >= RH_MIN: cuts = want; RH = min(RH0, rh_fit(want)); cut_rule = "cuts of the verifier (v8_split)"
        else:
            cap1 = int((MAXH - HEAD1 - FOOT - SLACK) / RH); capc = int((MAXH - HEADC - PADC - FOOT - SLACK) / RH); pos = 0; cap = cap1
            while nrow - pos > cap:
                k = max(b for b in freeb if pos < b <= pos + cap); cuts.append(k); pos = k; cap = capc
            cut_rule = "last free row boundary before the page limit (rule of the verifier; heights of this layout)"
        RH = round(RH - 0.00005, 4)
        bounds = [0] + cuts + [nrow]; nparts = len(bounds) - 1
        for pi in range(nparts):
            r0, r1 = bounds[pi], bounds[pi + 1]; pdf_page += 1
            HEAD = HEAD1 if pi == 0 else HEADC; padtop = 0.0 if pi == 0 else PADC
            rows_h = (r1 - r0) * RH + padtop + 0.03
            H = HEAD + rows_h + FOOT
            fig = plt.figure(figsize=(W, H)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.axis("off")
            tx = fig.add_axes([0, FOOT / H, 1, rows_h / H]); tx.set_xlim(0, W); tx.set_ylim(r1 * RH + 0.03, r0 * RH - padtop); tx.axis("off")
            draw_rows(tx, False, r0, r1)
            # ---- header
            part_txt = "" if nparts == 1 else f", part {pi + 1} of {nparts} (rows {r0 + 1}-{r1} of {nrow})"
            ax.text(0.14, 0.16, f"{FAMILY_NAME.get(fam, fam)}: subset tree {tid}{part_txt}" + (", continued" if pi else ""), fontsize=8.6, fontweight="bold", color=NAVY, va="center", ha="left")
            ax.text(W - 0.14, 0.16, a.run_label, fontsize=6.8, color=RED if a.not_of_record else NAVY, va="center", ha="right", fontweight="bold")
            if pi == 0:
                y = 0.36
                for ln, b in hl:
                    ax.text(0.14, y, ln, fontsize=6.0, color=(RED if (b and fam == "NLR" and ln in textwrap.wrap(NLR_NOT_COVERED, WR)) else NAVY), va="center", ha="left", fontweight="bold" if b else "normal"); y += 0.098
                ky = y + 0.04; kx = 0.14
                ax.add_patch(Rectangle((kx - 0.03, ky - 0.05), W - 0.22, key_h, fc="white", ec=GREYM, lw=0.4, zorder=0))
                def kt(x, y_, s, **kw_): ax.text(x, y_, s, fontsize=5.8, va="center", ha="left", **({"color": NAVY} | kw_))
                kt(kx, ky + 0.03, "Key: one row = one sequence (tip) or one collapsed clade; numbers in brackets = this tree", fontweight="bold")
                yk = ky + 0.14
                other_n = sum(v for k, v in sp_count.items() if k not in CLARIID and k not in ("Clarias_gariepinus", "Clarias_macrocephalus", "Trichomycterus_rosablanca"))
                for sp, pre, itn, post in SPECIES_KEY[:3]:
                    col = A.sp_colour(sp); ax.plot([kx + 0.04], [yk], "o", ms=2.6, mfc=col, mec=col); rich(ax, fig, kx + 0.12, yk, [(pre, False), (itn, True), (f"{post} ({sp_count[sp]})", False)], 5.8, col); yk += KSTEP
                ax.plot([kx + 0.04], [yk], "o", ms=2.6, mfc=GREYD, mec=GREYD)
                rich(ax, fig, kx + 0.12, yk, [("Chap, ", False), ("Ch. apus", True), (f" ({sp_count['Channallabes_apus']}); Cdu, ", False), ("C. dussumieri", True), (f" ({sp_count['Clarias_dussumieri']})", False)], 5.8, GREYD); yk += KSTEP
                ax.plot([kx + 0.04], [yk], "o", ms=2.6, mfc=GREYM, mec=GREYM); kt(kx + 0.12, yk, f"other catfish, 3-letter species code ({other_n})", color=GREYM); yk += KSTEP
                ax.plot([kx + 0.04], [yk], "o", ms=2.6, mfc=PURPLE, mec=PURPLE); rich(ax, fig, kx + 0.12, yk, [("Tro, ", False), ("T. rosablanca", True), (f", outgroup species ({sp_count['Trichomycterus_rosablanca']})", False)], 5.8, PURPLE)
                c2 = kx + 2.72; yk = ky + 0.14
                ax.plot([c2 + 0.04], [yk], "o", ms=2.6, mfc=NAVY, mec=NAVY); kt(c2 + 0.12, yk, f"branch, SH-aLRT >= 80 and UFBoot >= 95 ({cnt['filled']})"); yk += KSTEP
                ax.plot([c2 + 0.04], [yk], "o", ms=2.6, mfc="white", mec=NAVY, mew=0.4); kt(c2 + 0.12, yk, f"other branch with UFBoot >= 70 ({cnt['open']})"); yk += KSTEP
                ax.add_patch(Polygon([[c2, yk], [c2 + 0.09, yk - 0.03], [c2 + 0.09, yk + 0.03]], closed=True, fc=GREYL, ec=GREYM, lw=0.3)); kt(c2 + 0.12, yk, f"collapsed clade, no Gar / Mac sequence ({ncl})"); yk += KSTEP
                kt(c2 + 0.12, yk, "c001: species code and tips of the clade", color=GREYD); yk += KSTEP
                ax.add_patch(Rectangle((c2, yk - 0.033), 0.04, 0.066, fc=GAR, ec="none")); ax.add_patch(Rectangle((c2 + 0.04, yk - 0.033), 0.04, 0.066, fc=MAC, ec="none"))
                kt(c2 + 0.12, yk, "copy in a cluster (Gar / Mac); source below"); yk += KSTEP
                if cnt["nested"]: ax.plot([c2 + 0.04, c2 + 0.04], [yk - 0.035, yk + 0.035], color=ORANGE, lw=0.6, ls=(0, (2.2, 1.4))); kt(c2 + 0.12, yk, f"dashed: one group around groups cut out of its clade ({cnt['nested']})")
                c3 = kx + 5.02; yk = ky + 0.14
                ax.add_patch(Rectangle((c3, yk - 0.033), 0.08, 0.066, fc=TEAL, ec="none")); kt(c3 + 0.12, yk, f"tree group ({sum(1 for g in ginfo.values() if g['kind'] == 'hog')})"); yk += KSTEP
                ax.add_patch(Rectangle((c3, yk - 0.033), 0.08, 0.066, fc=TEAL_L, ec=TEAL, lw=0.3)); kt(c3 + 0.12, yk, f"tree group of one copy ({sum(1 for g in ginfo.values() if g['kind'] == 'singleton')})"); yk += KSTEP
                ax.add_patch(Rectangle((c3, yk - 0.033), 0.08, 0.066, fc=ORANGE, ec="none")); ax.add_patch(Rectangle((c3, yk - 0.033), 0.08, 0.066, fc="none", ec="white", hatch="////", lw=0))
                kt(c3 + 0.12, yk, f"residual group ({nres}): may hold"); yk += KSTEP; kt(c3 + 0.12, yk, "more than one ancestral gene"); yk += KSTEP
                ax.add_patch(Rectangle((c3, yk - 0.033), 0.08, 0.066, fc="white", ec=GREYD, lw=0.3)); kt(c3 + 0.12, yk, f"copy without a group ({nun})")
                yk = ky + 0.14 + 6 * KSTEP + 0.02
                for ln in kf: ax.text(kx, yk, ln, fontsize=5.6, color=GREYD, va="center", ha="left"); yk += 0.09
            else:
                ax.text(X0, HEAD - 0.075, f"continued from part {pi} (backbone lines enter from above)", fontsize=5.6, color=GREYD, va="bottom", ha="left", style="italic")
            yh = HEAD - 0.075
            heads = [(XL, "tip (species, gene id)"), (XG, "tree group (id, G+M, support)"), (XC, "physical cluster (copies)")]
            if show_mark: heads.append((XM - 0.08, MK_NAME))
            if show_lg15: heads.append((XM2 - 0.11, "LG15"))
            for xh, t in heads: ax.text(xh, yh, t, fontsize=6.0, color=NAVY, va="bottom", ha="left", fontweight="bold")
            ax.plot([X0, W - 0.12], [HEAD - 0.05, HEAD - 0.05], color=NAVY, lw=0.4)
            # ---- footer
            yb = HEAD + rows_h + 0.13; sb = A.nice_scale(maxd)
            ax.plot([X0, X0 + sb * sx], [yb, yb], color=NAVY, lw=1.0, solid_capstyle="butt")
            ax.text(X0 + sb * sx + 0.06, yb, f"{sb:g} substitutions per site" + (f"   (continues on part {pi + 2})" if pi + 1 < nparts else ""), fontsize=6.0, color=NAVY, va="center", ha="left")
            stamp = "DRAFT, not placed" + ("  |  check run, gfcgraph 0.7.5, not of record" if a.not_of_record else "")
            ax.text(W - 0.14, yb + 0.17, stamp, fontsize=7.6, color=RED, va="center", ha="right", fontweight="bold")
            ax.text(X0, yb + 0.17, f"L88 {a.stem}{SUF} {a.date}, page {pdf_page}: {tid}" + (f" part {pi + 1}/{nparts}" if nparts > 1 else "") + ("" if long_src else f". Source: {src}"), fontsize=5.6, color=GREYD, va="center", ha="left")
            pname = f"{a.stem}_p{pdf_page:02d}_{tid}" + (f"_part{pi + 1}of{nparts}" if nparts > 1 else "") + f"_{a.date}{SUF}.png"
            png = os.path.join(pages_dir, pname)
            assert H <= MAXH + 1e-6, (tid, pi, H)
            fig.savefig(png, dpi=a.dpi); pdf.savefig(fig); plt.close(fig)
            index_rows.append({"pdf_page": pdf_page, "family": fam, "subset_tree": tid, "part": pi + 1, "parts": nparts, "rows_from": r0 + 1, "rows_to": r1, "rows_of_the_tree": nrow, "cut_rule": cut_rule,
                               "key_on_this_page": "yes" if pi == 0 else "no (part 1)", "run": a.run_label, "tree_file": tr["tree_file"], "tree_file_md5": next((r["tree_file_md5"] for r in allp), ""),
                               "substitution_model": model, "display_root": root_kind, "roots_in_stored_set": nroots, "sequences": len(L), "Gar_sequences": ngar, "Mac_sequences": nmac,
                               "counted_copies_in_tree": ncat, "Gar_Mac_sequences_not_counted": cnt["notcat"], "other_species_sequences": len(L) - ngar - nmac,
                               "tree_groups": len(ginfo), "copies_in_tree_groups": cgrp, "residual_groups": nres, "copies_in_residual_groups": cres, "copies_without_a_group": nun,
                               "of_them_level_not_assessable": nna, "groups_with_other_counted_copies_between_their_rows": cnt["nested"], "collapsed_clades": ncl,
                               "copies_in_a_cluster": sum(1 for l in L if L[l]["copy_id"] and loci.get(L[l]["copy_id"], {}).get("R4_locus_kind") == "cluster"),
                               "marked_locus": MK_NAME, "marked_locus_copies_in_tree": page_marks if MK_NAME else "", "mark_column_drawn": "yes" if show_mark else "no",
                               "LG15_tips": page_lg15, "LG15_masked_tips": page_lg15_masked, "LG15_column_drawn": "yes" if show_lg15 else "no",
                               "branches_filled_circle": cnt["filled"], "branches_open_circle": cnt["open"],
                               "page_inches": f"{W:.2f} x {H:.2f}", "png_dpi": a.dpi, "png_pixels": f"{int(W * a.dpi)} x {int(H * a.dpi)}", "min_font_pt": 5.6, "tip_font_pt": FS, "row_height_in": RH, "png": os.path.relpath(png, a.out)})
            print(f"pdf page {pdf_page} {tid} part {pi + 1}/{nparts}: rows {r0 + 1}-{r1}, H {H:.2f} in", flush=True)
        # page / part of every tip row of this tree
        b_of = lambda i: next(k for k in range(nparts) if bounds[k] <= i < bounds[k + 1])
        first_page = pdf_page - nparts + 1
        for j in range(len(tip_rows)):
            if isinstance(tip_rows[j], tuple):
                i, d = tip_rows[j]; k = b_of(i)
                d2 = {"pdf_page": first_page + k, "part": k + 1, "parts": nparts}; d.pop("page", None); d2.update(d)
                key_old = "marked_locus (TRIM: TRIM16-like locus; NLR: inversion A18)"
                d2[key_old] = ("yes" if A_marked(d2, MK_IV) else ("no" if d2["haplotype"] in MK_IV else "")) if MK_IV else ""
                tip_rows[j] = d2
    pdf.close()

    def write(path, rows_, head=None):
        with open(path, "w", encoding="utf8", newline="") as fh:
            if head: fh.write(head)
            w = csv.DictWriter(fh, fieldnames=list(rows_[0].keys()), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows_)
    seen = set(); per_tree = [r for r in index_rows if not (r["subset_tree"] in seen or seen.add(r["subset_tree"]))]
    tot = {k: sum(int(r[k]) for r in per_tree) for k in ("tree_groups", "copies_in_tree_groups", "residual_groups", "copies_in_residual_groups", "copies_without_a_group", "counted_copies_in_tree", "sequences")}
    pt = info.get("primary_level_totals", {})
    head = (f"# L88 {a.stem}{SUF} {a.date} (fix round b: figure changes only, same trees / groups / values as the first round): {FAMILY_NAME.get(fam, fam)}, {a.run_label}. One row per PDF page; a tall tree is cut into parts (columns part, parts, rows_from, rows_to); the per-tree columns repeat on every part. DRAFT, not placed.\n"
            f"# B4 run folder: {b4}; gfcgraph_version {info.get('gfcgraph_version')}; root set: {info.get('root_set')}; residual scope {info.get('residual_scope')}\n"
            f"# family totals (per tree, parts counted once), Gar-Mac level: {tot['sequences']} sequences, {tot['counted_copies_in_tree']} counted copies in trees, {tot['tree_groups']} tree groups ({tot['copies_in_tree_groups']} copies), "
            f"{tot['residual_groups']} residual groups ({tot['copies_in_residual_groups']} copies), {tot['copies_without_a_group']} copies without a group ({F['unres_root']} unresolved by root, {F['not_assess']} level not assessable); "
            f"copies with tree input but no tree: {F['no_tree']}\n"
            f"# stored B4_run_info primary_level_totals: groups {pt.get('core_groups_root_stable')}, copies {pt.get('core_copies_in_groups')}, residual groups {pt.get('core_groups_residual')} ({pt.get('core_copies_in_residual_groups')} copies), unresolved by root {pt.get('core_copies_unresolved_by_root')}"
            + (f"; the stored totals count the group of the older level (N0) of NLR_S10 (3 copies) as a group; at the Gar-Mac level: {tot['tree_groups']} / {tot['copies_in_tree_groups']} / {tot['residual_groups']} / {tot['copies_in_residual_groups']} / {tot['copies_without_a_group']} not assessable" if n_other_level else "; equal to the drawn totals: " + str((tot['tree_groups'], tot['copies_in_tree_groups'], tot['residual_groups'], tot['copies_in_residual_groups'], tot['copies_without_a_group']) == (pt.get('core_groups_root_stable'), pt.get('core_copies_in_groups'), pt.get('core_groups_residual'), pt.get('core_copies_in_residual_groups'), pt.get('core_copies_unresolved_by_root')))) + "\n"
            + (f"# {NLR_NOT_COVERED} The A18 star marks only Gar copies of the 9 trees drawn.\n" if fam == "NLR" else ""))
    suffix = "" if not a.only else "_ONLY_" + a.only.replace(",", "_")
    write(os.path.join(a.out, f"{a.stem}_INDEX{suffix}_{a.date}{SUF}.tsv"), index_rows, head)
    write(os.path.join(a.out, f"{a.stem}_VALUES_SHOWN_tips{suffix}_{a.date}{SUF}.tsv"), tip_rows, head.split("\n")[0] + " One row per sequence of every tree (tips drawn one by one and tips inside collapsed clades).\n" + (head.split("\n")[-2] + "\n" if fam == "NLR" else ""))
    print("totals", tot, "| stored", {k: pt.get(k) for k in ("core_groups_root_stable", "core_copies_in_groups", "core_groups_residual", "core_copies_in_residual_groups", "core_copies_unresolved_by_root")})
    print("family line:", fam_line)
    print(pdf_path, "pages", pdf_page)


def A_marked(d, iv):
    if d["haplotype"] not in iv or not d["start"]: return False
    ch, s, e = iv[d["haplotype"]]; return d["chrom"] == ch and int(d["start"]) <= e and int(d["end"]) >= s


if __name__ == "__main__":
    main()

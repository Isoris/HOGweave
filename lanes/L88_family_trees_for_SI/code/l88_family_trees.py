# -*- coding: utf-8 -*-
"""L88 (WL12): Supplementary gene-tree pages of one family, one page per subset tree (trees inferred separately are never joined).

Reads ONLY stored tables of a B4 run folder (gfcgraph): B4_figure_nodes (tree as serialised, branch lengths, SH-aLRT / UFBoot),
B4_figure_leaves, B4_copies, B4_group_provenance, B4_trees, B4_end_to_end, B4_run_info; and, when given, the HOGweave table
locus_membership (view inclusive_gap500kb_min3) for the physical cluster of each copy. Nothing is recomputed: groups, kinds,
supports and states are the stored ones. The drawing roots each tree for DISPLAY on root 1 of the stored loss-aware root set.

Model figures (style): Extended Data Fig. R-AER panel B (aerolysin; u8_aerolysin_panels.py) and the interferon ligand tree
(family_tree_figures_v1b.py): species-coloured tips, filled / open support circles, collapsed clades without the focal
species as grey triangles, scale bar, key inside the page.

usage: python -B -X utf8 l88_family_trees.py --family TRIM --b4 <run folder> [--loci <locus_membership.tsv>] --out <RESULTS>
        --run-label "run of record, gfcgraph 0.7.1" --stem SuppFig_tree_TRIM [--only TRIM_S06] [--dpi 560]
"""
import argparse, csv, hashlib, json, os, re, sys, collections, datetime

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle, Polygon

csv.field_size_limit(10 ** 9)
plt.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
                     "hatch.linewidth": 0.5, "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic"})

NAVY = "#17252D"; GAR = "#2f7fc1"; MAC = "#d9482f"; GAR_L = "#cfe1f1"; MAC_L = "#f6d3cb"; FUSC = "#8c5a2b"
TEAL = "#2a9d8f"; TEAL_L = "#9fd3cc"; ORANGE = "#e8a33a"; GREYD = "#5d6770"; GREYM = "#9aa3ab"; GREYL = "#c9cfd4"; PURPLE = "#7b55b5"
RED = "#c00000"

ABBR = {"Clarias_gariepinus": "Gar", "Clarias_macrocephalus": "Mac", "Clarias_fuscus": "Cfu", "Channallabes_apus": "Chap",
        "Clarias_dussumieri": "Cdu", "Ictalurus_furcatus": "Ifu", "Ictalurus_punctatus": "Ipu", "Ameiurus_melas": "Ame",
        "Tachysurus_fulvidraco": "Tfu", "Tachysurus_vachellii": "Tva", "Neoarius_graeffei": "Ngr", "Plotosus_lineatus": "Pli",
        "Pangasianodon_hypophthalmus": "Phy", "Silurus_aristotelis": "Sar", "Silurus_meridionalis": "Sme",
        "Trichomycterus_rosablanca": "Tro", "Hemibagrus_wyckioides": "Hwy"}
CLARIID = {"Clarias_fuscus", "Channallabes_apus", "Clarias_dussumieri"}
FAMILY_NAME = {"TRIM": "TRIM family", "CTL": "C-type lectin family", "NLR": "NLR family"}
# TRIM16-like locus of Fig. 3C (SI text, 'TRIM-16 gene family cluster'): intervals of the union of the three labels
TRIM16 = {"Gar": ("C_gar_LG02", 3769897, 5565938), "Mac": ("C_mac_LG08", 40859076, 42048471)}
# NLR: candidate poly-INV A18 of the Gar haplotype (MS text: LG12:0.72-11.67 Mb; two-decimal coordinates of the text)
A18 = {"Gar": ("C_gar_LG12", 720000, 11670000)}
MARK = {"TRIM": ("T16", TRIM16, "T16: copy inside the TRIM16-like locus of Fig. 3C"), "NLR": ("A18", A18, "A18: Gar copy inside candidate poly-INV A18 (LG12:0.72-11.67 Mb)")}


def read_tsv(path):
    with open(path, encoding="utf8", newline="") as fh:
        rows = [r for r in csv.reader((l for l in fh if not l.startswith("#")), delimiter="\t")]
    h = rows[0]
    return [dict(zip(h, r + [""] * (len(h) - len(r)))) for r in rows[1:]]


def md5(path):
    m = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""): m.update(b)
    return m.hexdigest()


def sp_colour(sp):
    if sp == "Clarias_gariepinus": return GAR
    if sp == "Clarias_macrocephalus": return MAC
    if sp == "Clarias_fuscus": return FUSC
    if sp in CLARIID: return GREYD
    if sp == "Trichomycterus_rosablanca": return PURPLE
    return GREYM


class Tree:
    """Unrooted tree from B4_figure_nodes; rooted for display on one edge (parent index, child index)."""
    def __init__(self, nodes):
        self.adj = collections.defaultdict(dict)   # u -> {v: edge key}
        self.edge = {}                              # child index as serialised -> (length, shalrt, ufboot)
        self.leaf = {}
        self.ser_parent = {}
        for r in nodes:
            i = int(r["node_index"])
            if r["is_leaf"] == "True": self.leaf[i] = r["label_as_given"]
            if r["parent_index"] == "": self.ser_root = i; continue
            p = int(r["parent_index"]); self.ser_parent[i] = p
            L = float(r["branch_length"]) if r["branch_length"] else 0.0
            s1 = float(r["support_1"]) if r["support_1"] else None; s2 = float(r["support_2"]) if r["support_2"] else None
            self.edge[i] = (L, s1, s2); self.adj[p][i] = i; self.adj[i][p] = i

    def root_on(self, p, c):
        """root in the middle of the edge between p and c; returns nested dict nodes"""
        if self.ser_parent.get(c) == p: key = c
        elif self.ser_parent.get(p) == c: key = p
        else: raise ValueError(f"edge {p}-{c} is not an edge of the tree as serialised")
        L, s1, s2 = self.edge[key]
        root = {"id": "root", "len": 0.0, "sh": None, "uf": None, "ch": [], "root_edge": (p, c)}
        stack = [(root, p, c, L / 2, s1, s2), (root, c, p, L / 2, s1, s2)]
        while stack:
            par, u, came, ln, sh, uf = stack.pop()
            # pass through nodes of degree 2 (the root of a rooted file)
            while u not in self.leaf and len(self.adj[u]) == 2:
                nxt = [v for v in self.adj[u] if v != came][0]
                l2, sh2, uf2 = self.edge[self.adj[u][nxt]]
                ln += l2; sh = sh if sh is not None else sh2; uf = uf if uf is not None else uf2
                came, u = u, nxt
            n = {"id": u, "len": ln, "sh": sh, "uf": uf, "ch": []}
            par["ch"].append(n)
            if u in self.leaf: n["leaf"] = self.leaf[u]; continue
            for v, k in self.adj[u].items():
                if v == came: continue
                l2, sh2, uf2 = self.edge[k]
                stack.append((n, v, u, l2, sh2, uf2))
        return root

    def midpoint_edge(self):
        # farthest pair by two sweeps, then the edge holding the midpoint (fallback only)
        def far(s):
            dist = {s: 0.0}; prev = {s: None}; st = [s]
            while st:
                u = st.pop()
                for v, k in self.adj[u].items():
                    if v not in dist: dist[v] = dist[u] + self.edge[k][0]; prev[v] = u; st.append(v)
            e = max((x for x in dist if x in self.leaf), key=lambda x: dist[x]); return e, dist, prev
        a, _, _ = far(next(iter(self.leaf))); b, dist, prev = far(a)
        half = dist[b] / 2; u = b
        while prev[u] is not None and dist[prev[u]] > half: u = prev[u]
        return (prev[u], u) if prev[u] is not None else (u, next(iter(self.adj[u])))


def annotate(n, depth=0.0):
    """iterative post-order: leaves list, depth, n leaves"""
    order = []; st = [(n, 0.0)]
    while st:
        x, d = st.pop(); x["depth"] = d + x["len"]; order.append(x)
        for c in x["ch"]: st.append((c, x["depth"]))
    for x in reversed(order):
        if "leaf" in x: x["leaves"] = [x["leaf"]]
        else:
            x["leaves"] = [l for c in x["ch"] for l in c["leaves"]]
    return order


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--family", required=True); ap.add_argument("--b4", required=True); ap.add_argument("--loci", default="")
    ap.add_argument("--out", required=True); ap.add_argument("--run-label", required=True); ap.add_argument("--stem", required=True)
    ap.add_argument("--only", default=""); ap.add_argument("--dpi", type=int, default=560); ap.add_argument("--date", default="2026-12-02")
    ap.add_argument("--not-of-record", action="store_true", help="adds the check-run banner to every page and file")
    ap.add_argument("--tables-only", action="store_true", help="rewrite the index and tip tables without rendering (same layout code, no image written)")
    ap.add_argument("--cluster-intervals", default=""); ap.add_argument("--cluster-family-ids", default="")
    a = ap.parse_args()
    fam = a.family; b4 = a.b4; os.makedirs(a.out, exist_ok=True)
    pages_dir = os.path.join(a.out, f"{a.stem}_pages_{a.date}"); os.makedirs(pages_dir, exist_ok=True)

    leaves = read_tsv(os.path.join(b4, f"B4_figure_leaves_{fam}.tsv"))
    nodes = read_tsv(os.path.join(b4, f"B4_figure_nodes_{fam}.tsv"))
    copies = {r["leaf"]: r for r in read_tsv(os.path.join(b4, f"B4_copies_{fam}.tsv"))}
    n_other_level = 0
    for r in copies.values():
        r["group_as_stored"] = r["group"]
        if r["group"] and r.get("assignment_state", "") not in ("assigned_root_stable_group", "in_residual_group", ""):
            # e.g. a subset without a Gar or a Mac copy: the Gar-Mac level is not assessable and the stored id is a group of another level (N0)
            r["group"] = ""; n_other_level += 1
    prov = [r for r in read_tsv(os.path.join(b4, f"B4_group_provenance_{fam}.tsv"))]
    trees = [r for r in read_tsv(os.path.join(b4, f"B4_trees_{fam}.tsv")) if r["tree_file"]]
    e2e = {r["copy_id"]: r for r in read_tsv(os.path.join(b4, f"B4_end_to_end_{fam}.tsv"))}
    info = json.load(open(os.path.join(b4, f"B4_run_info_{fam}.json"), encoding="utf8"))
    primary = None
    loci = {}
    if a.loci:
        for r in read_tsv(a.loci):
            if r["view"] == "inclusive_gap500kb_min3": loci[r["copy_id"]] = r
    locus_n = collections.Counter(r["R4_locus"] for r in loci.values() if r["R4_locus_kind"] == "cluster")
    if a.cluster_intervals:
        # clusters of the 500-kb cluster table (L21 cluster_pattern_flags.tsv) of the given family labels; a copy is placed by its coordinates
        ivs = [r for r in read_tsv(a.cluster_intervals) if r["family_id"] in a.cluster_family_ids.split(",")]
        ivs.sort(key=lambda r: (r["counted_once"] != "True", -int(r["n_members"])))
        for r in leaves:
            if not r["copy_id"] or not r["start"]: continue
            hit = next((v for v in ivs if v["hap"] == r["hap"] and v["chrom"] == r["chrom"] and int(r["start"]) <= int(float(v["end"])) and int(r["end"]) >= int(float(v["start"]))), None)
            if hit:
                lid = f"LC|L21_500kb|{hit['family_id']}|{hit['hap']}|{hit['chrom']}:{int(float(hit['start']))}-{int(float(hit['end']))}"
                loci[r["copy_id"]] = {"R4_locus_kind": "cluster", "R4_locus": lid}; locus_n[lid] = int(hit["n_members"])
            else: loci[r["copy_id"]] = {"R4_locus_kind": "outside the clusters of the label", "R4_locus": ""}

    def locus_short(lid):
        hap, co = lid.split("|")[3], lid.split("|")[4]
        ch, se = co.split(":"); return f"{hap} {ch.split('_')[-1]}:{int(se.split('-')[0]) / 1e6:.2f}"

    leaf_by_tree = collections.defaultdict(list)
    for r in leaves: leaf_by_tree[r["tree_id"]].append(r)
    nodes_by_tree = collections.defaultdict(list)
    for r in nodes: nodes_by_tree[r["tree_id"]].append(r)
    prov_by_tree = collections.defaultdict(list)
    for r in prov:
        if r["level_is_primary"] == "yes": prov_by_tree[r["tree_id"]].append(r)

    tip_rows = []; index_rows = []
    pdf_path = os.path.join(a.out, f"{a.stem}_{a.date}.pdf")
    pdf = None if a.tables_only else PdfPages(pdf_path)
    todo = [t for t in trees if not a.only or t["subset_id"] in a.only.split(",")]
    for pno, tr in enumerate(todo, 1):
        tid = tr["subset_id"]
        L = {r["leaf_label"]: r for r in leaf_by_tree[tid]}
        T = Tree(nodes_by_tree[tid])
        assert set(T.leaf.values()) == set(L), tid
        P = prov_by_tree[tid]
        # ---- display root: root 1 of the stored loss-aware root set
        rootnote = ""; redge = None; nroots = tr.get("roots_run", "")
        allp = [r for r in read_cache_prov(prov, tid)]
        for r in allp:
            m = re.search(r"min_dup_min_loss#1of(\d+):e(\d+)-(\d+)", r["roots_with_group"])
            if m: redge = (int(m.group(2)), int(m.group(3))); nroots_la = m.group(1); break
        if redge:
            rootnote = (f"Display root: root 1 of the {nroots_la} tied roots with the fewest duplications, then the fewest losses (edge e{redge[0]}-{redge[1]} of the tree file; {nroots} roots in the stored set); every root was kept in the run and no root is chosen by it."
                        if nroots_la != "1" else f"Display root: the one root with the fewest duplications, then the fewest losses (edge e{redge[0]}-{redge[1]} of the tree file; {nroots} root(s) in the stored set).")
            root_kind = f"loss-aware root 1 of {nroots_la} (e{redge[0]}-{redge[1]})"
        else:
            redge = T.midpoint_edge(); root_kind = "midpoint (no stored group names a root)"
            rootnote = "Display root: midpoint (no stored group of this tree names a root); the run kept every tied root and chose none."
        root = T.root_on(*redge); order = annotate(root)
        # ladderize
        for x in order:
            if x["ch"]: x["ch"].sort(key=lambda c: (len(c["leaves"]), c["leaves"][0]))
        order = annotate(root)

        def is_f1(lbl): return L[lbl]["species"] in ("Clarias_gariepinus", "Clarias_macrocephalus")
        # ---- rows: tips, and collapsed clades without a Gar / Mac leaf
        rows = []   # dict(kind tip|clade, node, y)
        def lay(n):
            st = [n]
            while st:
                x = st.pop()
                if "leaf" in x: x["y"] = len(rows); rows.append({"kind": "tip", "node": x}); continue
                if x is not root and not any(is_f1(l) for l in x["leaves"]):
                    x["y"] = len(rows); x["collapsed"] = True; rows.append({"kind": "clade", "node": x}); continue
                for c in reversed(x["ch"]): st.append(c)
        lay(root)
        for x in reversed(order):
            if "y" not in x and x["ch"] and all("y" in c for c in x["ch"]): x["y"] = (min(c["y"] for c in x["ch"]) + max(c["y"] for c in x["ch"])) / 2
        # nodes under a collapsed clade never get y: fine
        nrow = len(rows)
        leaf_row = {}
        for i, rw in enumerate(rows):
            for l in rw["node"]["leaves"]: leaf_row[l] = i
        # ---- groups (stored)
        groups = collections.defaultdict(list)
        for lbl, r in L.items():
            c = copies.get(lbl)
            if c and c["group"]: groups[c["group"]].append(lbl)
        pinfo = {r["group"]: r for r in P}
        ginfo = {}
        for g, mem in groups.items():
            ys = sorted(leaf_row[m] for m in mem)
            # smallest displayed clade holding the members; are other grouped / catalogue copies inside it?
            memset = set(mem); best = None
            for x in order:
                if memset <= set(x["leaves"]) and (best is None or len(x["leaves"]) < len(best["leaves"])): best = x
            others = [l for l in best["leaves"] if l not in memset and l in copies]
            kind = copies[mem[0]]["group_kind"]
            pr = pinfo.get(g, {})
            ginfo[g] = {"rows": ys, "kind": kind, "n_gar": sum(L[m]["hap"] == "Gar" for m in mem), "n_mac": sum(L[m]["hap"] == "Mac" for m in mem),
                        "sh": pr.get("SH_aLRT", ""), "uf": pr.get("UFBoot", ""), "above": pr.get("branch_above_node", ""), "hc": pr.get("meets_high_confidence", ""), "clade": best,
                        "other_catalogue_copies_in_clade": len(others), "contiguous": ys[-1] - ys[0] + 1 == len(set(ys)) or all(
                            (rows[y]["kind"] == "clade" or not is_f1(rows[y]["node"]["leaf"]) or rows[y]["node"]["leaf"] in memset) for y in range(ys[0], ys[-1] + 1))}

        # ---- geometry (inches)
        W = 7.5; RH = 0.098; HEAD = 2.08; FOOT = 0.62
        H = HEAD + FOOT + nrow * RH + 0.12
        fig = plt.figure(figsize=(W, H)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.axis("off")
        X0, X1 = 0.16, 2.72            # tree
        XL = 2.80                      # tip label column
        XG = 4.12; XGL = XG + 0.11     # group strip, group label
        XC = 5.72; XCL = XC + 0.11     # cluster strip, cluster label
        XM = 7.05; XM2 = 7.26          # marks
        y0 = HEAD
        def yy(r): return y0 + (r + 0.5) * RH
        maxd = max(x["depth"] for x in order if "leaf" in x) or 1.0
        sx = (X1 - X0) / maxd
        def xx(d): return X0 + d * sx
        FS = 5.6
        # alternating light bands under the tree groups for reading across
        # ---- tree
        def draw(n):
            st = [n]
            while st:
                x = st.pop()
                if x.get("collapsed"):
                    far = max(xx(root_depth[l]) for l in x["leaves"]) if len(x["leaves"]) > 1 else xx(x["depth"])
                    xa = xx(x["depth"] - x["len"]); xb = xx(x["depth"])
                    yv = yy(x["y"])
                    ax.plot([xa, xb], [yv, yv], color=NAVY, lw=0.45, solid_capstyle="butt", zorder=2)
                    ax.add_patch(Polygon([[xb, yv], [max(far, xb + 0.10), yv - RH * 0.36], [max(far, xb + 0.10), yv + RH * 0.36]], closed=True, fc=GREYL, ec=GREYM, lw=0.3, zorder=2))
                    x["xtip"] = max(far, xb + 0.10); continue
                if "leaf" in x:
                    xa = xx(x["depth"] - x["len"]); xb = xx(x["depth"]); yv = yy(x["y"])
                    ax.plot([xa, xb], [yv, yv], color=NAVY, lw=0.45, solid_capstyle="butt", zorder=2); x["xtip"] = xb; continue
                yv = yy(x["y"]); xb = xx(x["depth"])
                if x is not root:
                    ax.plot([xx(x["depth"] - x["len"]), xb], [yv, yv], color=NAVY, lw=0.45, solid_capstyle="butt", zorder=2)
                ax.plot([xb, xb], [yy(min(c["y"] for c in x["ch"])), yy(max(c["y"] for c in x["ch"]))], color=NAVY, lw=0.45, zorder=2)
                if x is not root and x["sh"] is not None and x["uf"] is not None:
                    if x["sh"] >= 80 and x["uf"] >= 95: ax.plot([xb], [yv], "o", ms=1.9, mfc=NAVY, mec=NAVY, mew=0.3, zorder=4); cnt["filled"] += 1
                    elif x["uf"] >= 70: ax.plot([xb], [yv], "o", ms=1.9, mfc="white", mec=NAVY, mew=0.35, zorder=4); cnt["open"] += 1
                for c in x["ch"]: st.append(c)
        root_depth = {}
        for x in order:
            if "leaf" in x: root_depth[x["leaf"]] = x["depth"]
        cnt = collections.Counter()
        draw(root)
        # root edge supports are those of one edge drawn on both sides: mark once
        # ---- tip labels and strips
        ncl = 0; sp_count = collections.Counter(r["species"] for r in L.values())
        n_trim16 = 0; n_lg15 = 0; n_lg15_masked = 0; n_notcat = 0
        prev_locus = None
        for i, rw in enumerate(rows):
            x = rw["node"]; yv = yy(i)
            if rw["kind"] == "clade":
                ncl += 1; cid = f"{tid}.c{ncl:03d}"; x["cid"] = cid
                spc = collections.Counter(L[l]["species"] for l in x["leaves"])
                parts = [f"{ABBR[s]} {n}" for s, n in sorted(spc.items(), key=lambda kv: (kv[0] not in CLARIID, -kv[1], kv[0]))]
                txt = ", ".join(parts) if len(parts) <= 3 else f"{len(x['leaves'])} tips of {len(spc)} species"
                ax.plot([x["xtip"] + 0.02, XL - 0.03], [yv, yv], color=GREYL, lw=0.25, ls=(0, (1, 2)), zorder=1)
                ax.text(XL, yv, f"c{ncl:03d}: {txt}", fontsize=FS - 0.2, color=GREYD, va="center", ha="left", style="italic")
                for l in x["leaves"]:
                    tip_rows.append(tip_row(a, fam, pno, tid, i + 1, "collapsed clade " + cid, L[l], copies.get(l), e2e, loci, locus_short, locus_n, pinfo, fam))
                prev_locus = None
                continue
            lbl = x["leaf"]; r = L[lbl]; sp = r["species"]; col = sp_colour(sp); c = copies.get(lbl)
            ax.plot([x["xtip"]], [yv], "o", ms=1.7, mfc=col, mec=col, mew=0, zorder=3)
            ax.plot([x["xtip"] + 0.03, XL - 0.03], [yv, yv], color=GREYL, lw=0.25, ls=(0, (1, 2)), zorder=1)
            f1 = sp in ("Clarias_gariepinus", "Clarias_macrocephalus")
            if f1 and r["copy_id"]:
                gid = r["copy_id"].split(":", 1)[1]
                if gid.startswith("wl06") or len(gid) > 16: gid = "cand. " + r["chrom"].split("_")[-1] + ":" + f"{int(r['start']) / 1e6:.2f}"
                name = f"{ABBR[sp]} {gid}"
            elif f1:
                name = f"{ABBR[sp]} {r['seq_id']} (not counted)"; n_notcat += 1
            else: name = f"{ABBR[sp]} {r['seq_id']}"
            ax.text(XL, yv, name, fontsize=FS, color=col, va="center", ha="left", fontweight="bold" if f1 else "normal")
            # group strip
            if c and c["group"]:
                g = c["group"]; k = c["group_kind"]
                gr_ = ginfo[g]["rows"]; t_ = 0.011 if i == gr_[0] else 0.0; b_ = 0.011 if i == gr_[-1] else 0.0
                if k == "residual": ax.add_patch(Rectangle((XG, yv - RH / 2 + t_), 0.075, RH - t_ - b_, fc=ORANGE, ec="none", zorder=2)); ax.add_patch(Rectangle((XG, yv - RH / 2 + t_), 0.075, RH - t_ - b_, fc="none", ec="white", hatch="////", lw=0, zorder=3))
                elif k == "singleton": ax.add_patch(Rectangle((XG, yv - RH / 2 + 0.008), 0.075, RH - 0.016, fc=TEAL_L, ec=TEAL, lw=0.3, zorder=2))
                else: ax.add_patch(Rectangle((XG, yv - RH / 2 + t_), 0.075, RH - t_ - b_, fc=TEAL, ec="none", zorder=2))
            elif c:
                ax.add_patch(Rectangle((XG, yv - RH / 2 + 0.008), 0.075, RH - 0.016, fc="white", ec=GREYD, lw=0.3, zorder=2))
                why = "level not assessable in this tree" if "not_assessable" in c.get("assignment_cause", "") else "unresolved by root"
                ax.text(XGL, yv, f"no group: {why}", fontsize=FS - 0.4, color=GREYD, va="center", ha="left", style="italic")
            # cluster strip
            lm = loci.get(r["copy_id"]) if r["copy_id"] else None
            if lm:
                if lm["R4_locus_kind"] == "cluster":
                    hc = GAR if r["hap"] == "Gar" else MAC
                    ax.add_patch(Rectangle((XC, yv - RH / 2), 0.075, RH, fc=hc, ec="white", lw=0.2, zorder=2))
                    ax.text(XCL, yv, f"{locus_short(lm['R4_locus'])} ({locus_n[lm['R4_locus']]})", fontsize=FS - 0.2, color=hc, va="center", ha="left")
                else:
                    ax.text(XCL, yv, "not in a cluster", fontsize=FS - 0.6, color=GREYM, va="center", ha="left", style="italic")
            # marks
            MK = MARK.get(fam, ("", {}, ""))[1]
            if r["hap"] in MK and r["chrom"] == MK[r["hap"]][0] and r["start"] and int(r["start"]) <= MK[r["hap"]][2] and int(r["end"]) >= MK[r["hap"]][1]:
                ax.plot([XM], [yv], marker="*", ms=4.6, mfc="#111111", mec="#111111", mew=0, zorder=4); n_trim16 += 1
            if "LG15" in r["chrom"]:
                n_lg15 += 1
                masked = bool(r["copy_id"]) and e2e.get(r["copy_id"], {}).get("excluded_interval") == "True"
                if masked: n_lg15_masked += 1
                ax.plot([XM2], [yv], marker="s", ms=2.9, mfc=RED if masked else "white", mec=RED, mew=0.5, zorder=4)
            tip_rows.append(tip_row(a, fam, pno, tid, i + 1, "tip", r, c, e2e, loci, locus_short, locus_n, pinfo, fam))
        # ---- group brackets and labels (one label per group, at its first member row)
        gshort = {}
        n_nonmono = 0; n_nested = 0
        for g, gi in sorted(ginfo.items(), key=lambda kv: kv[1]["rows"][0]):
            ys = gi["rows"]; ya, yb = yy(ys[0]) - RH / 2, yy(ys[-1]) + RH / 2
            col = ORANGE if gi["kind"] == "residual" else TEAL
            mrows = set(ys); other = [y for y in range(ys[0], ys[-1] + 1) if y not in mrows and rows[y]["kind"] == "tip" and rows[y]["node"]["leaf"] in copies]
            gi["nested_rows"] = len(other)
            if not other:
                ax.plot([XG + 0.088, XG + 0.088], [ya + 0.011, yb - 0.011], color=col, lw=0.7, zorder=3, solid_capstyle="butt")
            else:
                # rows of other counted copies lie between the members (groups cut out of the same clade): line on the member runs only, dashed connector at the left
                run = [ys[0]]
                for y in list(range(ys[0] + 1, ys[-1] + 2)):
                    blocked = (y > ys[-1]) or (y in other)
                    if blocked:
                        if run:
                            last_m = max(m for m in ys if run[0] <= m < y)
                            ax.plot([XG + 0.088, XG + 0.088], [yy(run[0]) - RH / 2 + 0.011, yy(last_m) + RH / 2 - 0.011], color=col, lw=0.7, zorder=3, solid_capstyle="butt"); run = []
                    elif not run and y in mrows: run = [y]
                ax.plot([XG - 0.035, XG - 0.035], [ya + 0.011, yb - 0.011], color=col, lw=0.6, ls=(0, (2.2, 1.4)), zorder=3)
                for y in (ys[0], ys[-1]): ax.plot([XG - 0.035, XG], [yy(y), yy(y)], color=col, lw=0.6, zorder=3)
                n_nested += 1
            sid = g.split(".", 1)[1] if "." in g else g
            sup = f"{float(gi['sh']):.0f}/{float(gi['uf']):.0f}" if gi["sh"] not in ("", None) and gi["uf"] not in ("", None) else ("whole tree" if "whole tree" in gi["above"] else "tip")
            lab = f"{sid}  {gi['n_gar']}G+{gi['n_mac']}M  {sup}"
            if gi["kind"] == "residual": lab = f"{sid}  residual  {gi['n_gar']}G+{gi['n_mac']}M  {sup}"
            # the label sits on the first member row; a row of a counted copy is never shared by two groups
            ax.text(XGL + 0.02, yy(ys[0]), lab, fontsize=FS - 0.2, color="#9a5b00" if gi["kind"] == "residual" else "#12665c", va="center", ha="left",
                    fontweight="bold" if gi["kind"] == "residual" else "normal")
            if gi["other_catalogue_copies_in_clade"]: n_nonmono += 1
        # ---- column heads
        yh = HEAD - 0.07
        for xh, t in ((XL, "tip (species, gene id)"), (XG, "tree group (id, G+M, support)"), (XC, "physical cluster (copies)"), (XM - 0.06, MARK.get(fam, ("T16",))[0]), (XM2 - 0.08, "LG15")):
            ax.text(xh, yh, t, fontsize=FS + 0.2, color=NAVY, va="bottom", ha="left", fontweight="bold")
        ax.plot([X0, W - 0.12], [HEAD - 0.045, HEAD - 0.045], color=NAVY, lw=0.4)
        # ---- header: title, numbers, key (inside the page, above the tree)
        ngar = sum(r["hap"] == "Gar" for r in L.values()); nmac = sum(r["hap"] == "Mac" for r in L.values())
        ncat = sum(1 for l in L if l in copies); nres = sum(1 for g in ginfo.values() if g["kind"] == "residual")
        cres = sum(len(g["rows"]) for g in ginfo.values() if g["kind"] == "residual"); cgrp = sum(len(g["rows"]) for g in ginfo.values())
        nun = sum(1 for l in L if l in copies and not copies[l]["group"])
        ogs = collections.Counter(r["original_orthogroup"] for r in L.values() if r["original_orthogroup"])
        model = next((r["substitution_model"] for r in allp if r.get("substitution_model")), "not recorded")
        title = f"{FAMILY_NAME.get(fam, fam)}: subset tree {tid} (page {pno} of {len(todo)})"
        ax.text(0.14, 0.17, title, fontsize=9.2, fontweight="bold", color=NAVY, va="center", ha="left")
        ax.text(W - 0.14, 0.17, a.run_label, fontsize=7.2, color=RED if a.not_of_record else NAVY, va="center", ha="right", fontweight="bold")
        ogtxt = ", ".join(f"{k} ({v})" for k, v in ogs.most_common(4)) + (f" and {len(ogs) - 4} more" if len(ogs) > 4 else "")
        l1 = (f"{len(L)} sequences: {ngar} Gar and {nmac} Mac haplotype sequences ({ncat} counted copies) and {len(L) - ngar - nmac} of 15 other catfish proteomes. "
              f"Tree groups at the common ancestor of the two species: {len(ginfo)} ({cgrp} copies), of them {nres} residual ({cres} copies); {nun} copies without a group (unresolved by root, or level not assessable).")
        l2 = (f"Maximum-likelihood tree, {model}; orthogroups (sequences): {ogtxt}. Tips of Gar and Mac are drawn one by one; clades without a Gar or Mac sequence are collapsed ({ncl} clade{'s' if ncl != 1 else ''}, ids c001...).")
        l3 = rootnote
        import textwrap
        ytxt = 0.36
        for para in (l1, l2, l3):
            for ln in textwrap.wrap(para, 168):
                ax.text(0.14, ytxt, ln, fontsize=5.9, color=NAVY, va="center", ha="left"); ytxt += 0.098
            ytxt += 0.012
        # key box
        ky = max(ytxt + 0.05, 1.02); kx = 0.14
        ax.add_patch(Rectangle((kx - 0.03, ky - 0.06), W - 0.22, 0.90, fc="white", ec=GREYM, lw=0.4, zorder=0))
        def kt(x, y, s, **kw): ax.text(x, y, s, fontsize=5.8, va="center", ha="left", **({"color": NAVY} | kw))
        kt(kx, ky + 0.02, "Key: one row = one sequence (tip) or one collapsed clade", fontweight="bold")
        # column 1: tips
        c1 = kx; yk = ky + 0.14
        for col, t in ((GAR, f"Gar, C. gariepinus haplotype of the F1 assembly ({ngar})"), (MAC, f"Mac, C. macrocephalus haplotype of the F1 assembly ({nmac})"),
                       (FUSC, f"Cfu, C. fuscus ({sp_count['Clarias_fuscus']})"), (GREYD, f"Chap / Cdu, Ch. apus / C. dussumieri ({sp_count['Channallabes_apus']} / {sp_count['Clarias_dussumieri']})"),
                       (GREYM, f"other catfish, 3-letter code ({sum(v for k, v in sp_count.items() if k not in CLARIID and not k.startswith('Clarias_g') and not k.startswith('Clarias_m') and k != 'Trichomycterus_rosablanca')})"),
                       (PURPLE, f"Tro, T. rosablanca, outgroup species ({sp_count['Trichomycterus_rosablanca']})")):
            ax.plot([c1 + 0.04], [yk], "o", ms=2.6, mfc=col, mec=col); kt(c1 + 0.12, yk, t, color=col); yk += 0.105
        # column 2: tree symbols
        c2 = kx + 2.50; yk = ky + 0.14
        ax.plot([c2 + 0.04], [yk], "o", ms=2.6, mfc=NAVY, mec=NAVY); kt(c2 + 0.12, yk, f"branch with SH-aLRT >= 80 and UFBoot >= 95 ({cnt['filled']})"); yk += 0.105
        ax.plot([c2 + 0.04], [yk], "o", ms=2.6, mfc="white", mec=NAVY, mew=0.4); kt(c2 + 0.12, yk, f"other branch with UFBoot >= 70 ({cnt['open']})"); yk += 0.105
        ax.add_patch(Polygon([[c2, yk], [c2 + 0.09, yk - 0.03], [c2 + 0.09, yk + 0.03]], closed=True, fc=GREYL, ec=GREYM, lw=0.3)); kt(c2 + 0.12, yk, f"collapsed clade without Gar / Mac ({ncl}): species code, tips"); yk += 0.105
        ax.plot([c2 + 0.04], [yk], marker="*", ms=5, mfc="#111111", mec="#111111", mew=0); kt(c2 + 0.12, yk, f"{MARK[fam][2]} ({n_trim16})" if fam in MARK else "T16: not used for this family"); yk += 0.105
        ax.plot([c2 + 0.04], [yk], marker="s", ms=3, mfc=RED, mec=RED); ax.plot([c2 + 0.115], [yk], marker="s", ms=3, mfc="white", mec=RED, mew=0.5)
        kt(c2 + 0.19, yk, f"LG15 record: masked in assembly v1.0.2 ({n_lg15_masked}) / not masked ({n_lg15 - n_lg15_masked})"); yk += 0.105
        kt(c2, yk, "G + M: Gar, Mac copies; tip / whole tree: no support value", color=GREYD)
        # column 3: strips
        c3 = kx + 5.40; yk = ky + 0.14
        ax.add_patch(Rectangle((c3, yk - 0.035), 0.08, 0.07, fc=TEAL, ec="none")); kt(c3 + 0.12, yk, f"tree group ({sum(1 for g in ginfo.values() if g['kind'] == 'hog')})"); yk += 0.105
        ax.add_patch(Rectangle((c3, yk - 0.035), 0.08, 0.07, fc=TEAL_L, ec=TEAL, lw=0.3)); kt(c3 + 0.12, yk, f"tree group of one copy ({sum(1 for g in ginfo.values() if g['kind'] == 'singleton')})"); yk += 0.105
        ax.add_patch(Rectangle((c3, yk - 0.035), 0.08, 0.07, fc=ORANGE, ec="none")); ax.add_patch(Rectangle((c3, yk - 0.035), 0.08, 0.07, fc="none", ec="white", hatch="////", lw=0))
        kt(c3 + 0.12, yk, f"residual group ({nres}): may hold"); yk += 0.09; kt(c3 + 0.12, yk, "more than one ancestral gene"); yk += 0.105
        ax.add_patch(Rectangle((c3, yk - 0.035), 0.08, 0.07, fc="white", ec=GREYD, lw=0.3)); kt(c3 + 0.12, yk, f"copy without a group ({nun})"); yk += 0.105
        ax.add_patch(Rectangle((c3, yk - 0.035), 0.04, 0.07, fc=GAR, ec="none")); ax.add_patch(Rectangle((c3 + 0.04, yk - 0.035), 0.04, 0.07, fc=MAC, ec="none"))
        kt(c3 + 0.12, yk, "cluster (500 kb, >= 3 copies):"); yk += 0.09; kt(c3 + 0.12, yk, "haplotype LG:start Mb (copies)")
        if n_nested: ax.plot([c2 + 0.04, c2 + 0.04], [ky + 0.72, ky + 0.79], color=ORANGE, lw=0.6, ls=(0, (2.2, 1.4))); kt(c2 + 0.12, ky + 0.755, f"dashed: one group around other groups cut out of its clade ({n_nested})", color=GREYD)
        # ---- footer: scale bar, draft stamp
        yb = y0 + nrow * RH + 0.20
        sb = nice_scale(maxd)
        ax.plot([X0, X0 + sb * sx], [yb, yb], color=NAVY, lw=1.0, solid_capstyle="butt")
        ax.text(X0 + sb * sx + 0.06, yb, f"{sb:g} substitutions per site", fontsize=6.2, color=NAVY, va="center", ha="left")
        src = os.path.basename(b4.rstrip("/"))
        if len(src) <= 45:
            ax.text(X0, yb + 0.16, f"Support on a group line: SH-aLRT / UFBoot of the branch above the group (stored value); a duplication was cut when SH-aLRT >= 80 and UFBoot >= 95. Source: {src}.",
                    fontsize=5.6, color=GREYD, va="center", ha="left")
        else:   # a long folder name goes on its own line
            ax.text(X0, yb + 0.12, "Support on a group line: SH-aLRT / UFBoot of the branch above the group (stored value); a duplication was cut when SH-aLRT >= 80 and UFBoot >= 95.",
                    fontsize=5.6, color=GREYD, va="center", ha="left")
            ax.text(X0, yb + 0.215, f"Source: {src}.", fontsize=5.6, color=GREYD, va="center", ha="left")
        stamp = "DRAFT, not placed" + ("  |  check run, gfcgraph 0.7.5, not of record" if a.not_of_record else "")
        ax.text(W - 0.14, yb + 0.32, stamp, fontsize=8, color=RED, va="center", ha="right", fontweight="bold")
        ax.text(X0, yb + 0.32, f"L88 {a.stem} {a.date}, page {pno}: {tid}", fontsize=5.6, color=GREYD, va="center", ha="left")
        png = os.path.join(pages_dir, f"{a.stem}_p{pno:02d}_{tid}_{a.date}.png")
        dpi = a.dpi
        if H * dpi > 60000: dpi = int(60000 / H)
        if not a.tables_only: fig.savefig(png, dpi=dpi); pdf.savefig(fig)
        plt.close(fig)
        index_rows.append({"page": pno, "family": fam, "subset_tree": tid, "run": a.run_label, "tree_file": tr["tree_file"], "tree_file_md5": next((r["tree_file_md5"] for r in allp), ""),
                           "substitution_model": model, "display_root": root_kind, "roots_in_stored_set": nroots, "sequences": len(L), "Gar_sequences": ngar, "Mac_sequences": nmac,
                           "counted_copies_in_tree": ncat, "Gar_Mac_sequences_not_counted": n_notcat, "other_species_sequences": len(L) - ngar - nmac,
                           "tree_groups": len(ginfo), "copies_in_tree_groups": cgrp, "residual_groups": nres, "copies_in_residual_groups": cres, "copies_unresolved_by_root": nun, "of_them_level_not_assessable": sum(1 for l in L if l in copies and not copies[l]["group"] and "not_assessable" in copies[l].get("assignment_cause", "")),
                           "groups_with_other_counted_copies_between_their_rows": n_nested, "groups_whose_smallest_display_clade_holds_other_counted_copies": n_nonmono, "collapsed_clades": ncl, "rows_drawn": nrow,
                           "copies_in_a_cluster": sum(1 for l in L if L[l]["copy_id"] and loci.get(L[l]["copy_id"], {}).get("R4_locus_kind") == "cluster"),
                           "marked_locus": MARK.get(fam, ("",))[0], "marked_locus_copies": n_trim16 if fam in MARK else "", "LG15_tips": n_lg15, "LG15_masked_tips": n_lg15_masked,
                           "branches_filled_circle": cnt["filled"], "branches_open_circle": cnt["open"],
                           "page_inches": f"{W:.2f} x {H:.2f}", "png_dpi": dpi, "png_pixels": f"{int(W * dpi)} x {int(H * dpi)}", "png": os.path.relpath(png, a.out)})
        print(f"page {pno} {tid}: rows {nrow}, groups {len(ginfo)} (res {nres}), H {H:.1f} in, dpi {dpi}", flush=True)
    if pdf: pdf.close()
    # ---- tables
    def write(path, rows, head=None):
        if not rows: return
        with open(path, "w", encoding="utf8", newline="") as fh:
            if head: fh.write(head)
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
    tot = {k: sum(int(r[k]) for r in index_rows) for k in ("tree_groups", "copies_in_tree_groups", "residual_groups", "copies_in_residual_groups", "copies_unresolved_by_root", "counted_copies_in_tree", "sequences")}
    plt_tot = info.get("primary_level_totals", {})
    chk = {"groups": (tot["tree_groups"], plt_tot.get("core_groups_root_stable")), "copies": (tot["copies_in_tree_groups"], plt_tot.get("core_copies_in_groups")),
           "residual groups": (tot["residual_groups"], plt_tot.get("core_groups_residual")), "copies in residual groups": (tot["copies_in_residual_groups"], plt_tot.get("core_copies_in_residual_groups")),
           "unresolved by root": (tot["copies_unresolved_by_root"], plt_tot.get("core_copies_unresolved_by_root"))}
    head = (f"# L88 {a.stem} {a.date}: {FAMILY_NAME.get(fam, fam)}, {a.run_label}. One row per page = one subset tree (trees inferred separately; never joined). DRAFT, not placed.\n"
            f"# B4 run folder: {b4}; gfcgraph_version {info.get('gfcgraph_version')}; root set: {info.get('root_set')}; residual scope {info.get('residual_scope')}\n"
            f"# copies by assignment_state in B4_run_info: {info.get('copies_by_assignment_state')}; copies whose stored group id is of another level and is not drawn as a group: {n_other_level}\n"
            f"# totals drawn vs B4_run_info primary_level_totals (drawn, stored): " + "; ".join(f"{k} {v[0]}, {v[1]}" for k, v in chk.items()) + ("" if a.only else "; all equal: " + str(all(v[0] == v[1] for v in chk.values()))) + "\n")
    suffix = "" if not a.only else "_ONLY_" + a.only.replace(",", "_")
    write(os.path.join(a.out, f"{a.stem}_INDEX{suffix}_{a.date}.tsv"), index_rows, head)
    write(os.path.join(a.out, f"{a.stem}_VALUES_SHOWN_tips{suffix}_{a.date}.tsv"), tip_rows,
          head.split("\n")[0] + " One row per sequence of every tree (tips drawn one by one and tips inside collapsed clades).\n")
    print("totals", tot, "| stored", plt_tot)
    print("check", chk)
    print(pdf_path)


_PROV_CACHE = {}
def read_cache_prov(prov, tid):
    if tid not in _PROV_CACHE: _PROV_CACHE[tid] = [r for r in prov if r["tree_id"] == tid]
    return _PROV_CACHE[tid]


def nice_scale(maxd):
    for s in (2, 1, 0.5, 0.2, 0.1, 0.05, 0.02, 0.01):
        if s <= maxd * 0.22: return s
    return 0.01


def tip_row(a, fam, pno, tid, row, drawn, r, c, e2e, loci, locus_short, locus_n, pinfo, family):
    e = e2e.get(r["copy_id"], {}) if r["copy_id"] else {}
    lm = loci.get(r["copy_id"], {}) if r["copy_id"] else {}
    g = c["group"] if c else ""
    pr = pinfo.get(g, {})
    t16 = ""; MK = MARK.get(family, ("", {}, ""))[1]
    if r["hap"] in MK and r["start"]:
        ch, s, e_ = MK[r["hap"]]; t16 = "yes" if (r["chrom"] == ch and int(r["start"]) <= e_ and int(r["end"]) >= s) else "no"
    return {"page": pno, "subset_tree": tid, "row_on_page": row, "drawn_as": drawn, "leaf_label": r["leaf_label"], "species": r["species"].replace("_", " "),
            "species_code": ABBR[r["species"]], "haplotype": r["hap"], "copy_id": r["copy_id"], "sequence_id": r["seq_id"], "gene_id": e.get("gene_id", ""),
            "description": e.get("description", ""), "chrom": r["chrom"], "start": r["start"], "end": r["end"], "orthogroup": r["original_orthogroup"],
            "counted_copy": "yes" if c else ("no" if r["hap"] else ""), "state": r["state_with_kind"],
            "tree_group": g, "group_id_as_stored": (c.get("group_as_stored", "") if c else ""), "assignment_state": (c.get("assignment_state", "") if c else ""), "group_kind": (c["group_kind"] if c and g else ""), "residual_group_note": ("may hold more than one ancestral gene" if c and g and c["group_kind"] == "residual" else ""),
            "group_branch_SH_aLRT": pr.get("SH_aLRT", ""), "group_branch_UFBoot": pr.get("UFBoot", ""), "group_branch_meets_80_95": pr.get("meets_high_confidence", ""),
            "cluster_id_shown": (f"{locus_short(lm['R4_locus'])} ({locus_n[lm['R4_locus']]})" if lm.get("R4_locus_kind") == "cluster" else ""),
            "cluster_locus_id": lm.get("R4_locus", "") if lm.get("R4_locus_kind") == "cluster" else "", "locus_kind": lm.get("R4_locus_kind", ""),
            "marked_locus (TRIM: TRIM16-like locus; NLR: inversion A18)": t16, "LG15": "yes" if "LG15" in r["chrom"] else "", "LG15_masked_v1.0.2": ("yes" if "LG15" in r["chrom"] and e.get("excluded_interval") == "True" else ("no" if "LG15" in r["chrom"] else "")),
            "run": a.run_label}


if __name__ == "__main__":
    main()

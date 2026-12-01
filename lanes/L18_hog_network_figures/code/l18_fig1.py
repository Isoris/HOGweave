"""l18_fig1.py (lane L18, 2026-11-30): figure 1, orthogroup-level network.
Page 1: circular layout (own numpy code, no force layout): orthogroups placed on one circle in the order of the L08 coherent
phylogenetic subsets, then by size; arcs outside = the subsets. A first try with networkx spring_layout + overlap removal gave an
unreadable hairball with colliding labels (and took ~4 min): replaced. Page 2: all orthogroup pairs as a matrix + the table panel."""
import textwrap
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge, Circle, Rectangle, Arc
from matplotlib.colors import ListedColormap
from l18_common import *

ARCH_STYLE = {"full": ("#000000", "-"), "other": ("#7570B3", "-"), "nofam": ("#000000", "--"), "nopos": ("#9A9A9A", ":")}


def arch_class(F, a):
    if not isinstance(a, str) or not a:
        return "nopos"
    if F == "TRIM":
        if a == "RING-Bbox-PRY-SPRY":
            return "full"
        return "other" if any(x in a for x in ("RING", "Bbox", "PRY", "SPRY")) else "nofam"
    if a == "CTLD":
        return "full"
    return "other" if "CTLD" in a else "nofam"


def arch_labels(F):
    if F == "TRIM":
        return {"full": "RING-B-box-PRY-SPRY", "other": "other TRIM-domain combination",
                "nofam": "no TRIM domain (other Pfam)", "nopos": "no domain positions"}
    return {"full": "single CTLD (lectin domain)", "other": "CTLD repeated / other domains",
            "nofam": "no CTLD (other Pfam)", "nopos": "no domain positions"}


def layers_of(k):
    k = set(str(k).split(";"))
    L = []
    if "multik" in k or "coverage" in k:
        L.append("cov" if "coverage" in k else "sim")
    for a, b in (("domain", "dom"), ("position", "pos"), ("evolution", "evo")):
        if a in k:
            L.append(b)
    return L


def subset_of_og(d):
    """orthogroup -> subset: first through the subset's revised groups (an orthogroup id or 'A+B' for a merge), then, for an
    orthogroup that is no revised group anywhere, through original_orthogroups (which also lists the source orthogroups of moved members)."""
    m = {}; order = {}
    for _, r in d["st"].iterrows():
        sid = r.subset_id if r.subset_id != "(none)" else "network only"
        order.setdefault(sid, len(order))
        for g in str(r.revised_groups).split(";"):
            for og in g.split("+"):
                if og and og != "nan":
                    m.setdefault(og, sid)
    for _, r in d["st"].iterrows():
        sid = r.subset_id if r.subset_id != "(none)" else "network only"
        for og in str(r.original_orthogroups).split(";"):
            if og and og != "nan":
                m.setdefault(og, sid)
    return m, order


def og_tables(F, d):
    no, ns, pp, sp, mm = d["no"], d["ns"], d["pp"], d["sp"], d["mm"]
    ns = ns.copy(); ns["g"] = ns.species.map(spgroup)
    comp = ns[ns.orthogroup.notna()].groupby(["orthogroup", "g"]).size().unstack(fill_value=0)
    for k in SPCOL:
        if k not in comp:
            comp[k] = 0
    T = no[["orthogroup", "n_sequences", "dominant_architecture", "og_class", "n_supported"]].copy()
    T["n_sequences"] = T.n_sequences.astype(int)
    T = T.merge(comp[list(SPCOL)].reset_index(), on="orthogroup", how="left").fillna({k: 0 for k in SPCOL})
    for k in SPCOL:
        T[k] = T[k].astype(int)
    T["n_in_node_table"] = T[list(SPCOL)].sum(axis=1).astype(int)
    T["arch_class"] = [arch_class(F, a) for a in T.dominant_architecture]
    T["split_flag"] = T.orthogroup.isin(set(sp.orthogroup))
    pm = mm[mm.state == "proposed_member"]
    T["recovered_proposed"] = T.orthogroup.map(pm.orthogroup.value_counts()).fillna(0).astype(int)
    dl = pp[pp.proposal == "domain_level_only"]
    T["domain_only_partners"] = T.orthogroup.map(pd.concat([dl.og_a, dl.og_b]).value_counts()).fillna(0).astype(int)
    s_of, order = subset_of_og(d)
    T["subset"] = T.orthogroup.map(lambda o: s_of.get(o, "not in a subset"))
    T["so"] = T.subset.map(lambda s: order.get(s, 9999))
    T = T.sort_values(["so", "n_sequences", "orthogroup"], ascending=[True, False, True]).reset_index(drop=True)
    return T


def fig1_network(F, d):
    T = og_tables(F, d); pp = d["pp"].copy()
    pp["layers"] = pp.kinds_present.map(layers_of)
    rel = pp[pp.proposal != "domain_level_only"]; dl = pp[pp.proposal == "domain_level_only"]
    faint = rel[rel.layers.map(lambda L: set(L) <= {"sim", "dom"})]; full = rel.drop(faint.index)
    n = len(T); R = max(2.55, n * 0.172 / (2 * np.pi))
    FIGH = 11.69; AXB = 2.06; AXH = 8.74
    fig = plt.figure(figsize=(10, FIGH))
    ax = fig.add_axes([0.0, AXB / FIGH, 1.0, AXH / FIGH]); ax.set_aspect("equal"); ax.axis("off")
    ax.set_xlim(-5.0, 5.0); ax.set_ylim(-AXH / 2, AXH / 2)
    ang = np.pi / 2 - 2 * np.pi * (np.arange(n) + 0.5) / n
    xy = {o: np.array([R * np.cos(a), R * np.sin(a)]) for o, a in zip(T.orthogroup, ang)}
    A = dict(zip(T.orthogroup, ang))
    nmax = T.n_sequences.max(); rad = {o: 0.028 + 0.092 * np.sqrt(v / nmax) for o, v in zip(T.orthogroup, T.n_sequences)}
    case_ogs, case_all = case_study_ogs(F, d)
    T["case_study_supported_copies"] = T.orthogroup.map(case_all).fillna(0).astype(int)

    def strands(a, b, L, alpha, lw, z):
        p, q = xy[a], xy[b]; v = q - p; nrm = np.array([-v[1], v[0]]) / max(np.hypot(*v), 1e-9)
        for i, l in enumerate(L):
            o = nrm * (i - (len(L) - 1) / 2) * 0.022
            ax.plot([p[0] + o[0], q[0] + o[0]], [p[1] + o[1], q[1] + o[1]], color=LAYER[l][0], lw=lw, alpha=alpha, solid_capstyle="butt", zorder=z)
    for a, b, L in zip(faint.og_a, faint.og_b, faint.layers):
        strands(a, b, L, 0.13, 0.5, 1)
    for a, b, L in zip(full.og_a, full.og_b, full.layers):
        strands(a, b, L, 1.0, 1.1, 2)
    props = pp[pp.proposal.isin(["merge", "candidate_merge"])]
    for a, b, p in zip(props.og_a, props.og_b, props.proposal):
        ax.plot([xy[a][0], xy[b][0]], [xy[a][1], xy[b][1]], color="#000000" if p == "merge" else "#777777", lw=2.0, ls=(0, (3.5, 2.2)), zorder=3)
    for _, r in T.iterrows():
        o = r.orthogroup; x, y = xy[o]; rr = rad[o]; tot = sum(r[k] for k in SPCOL); a0 = 90.0
        for k in SPCOL:
            if r[k] > 0:
                da = 360.0 * r[k] / tot; ax.add_patch(Wedge((x, y), rr, a0, a0 + da, fc=SPCOL[k], ec="none", zorder=4)); a0 += da
        ec, ls = ARCH_STYLE[r.arch_class]
        ax.add_patch(Circle((x, y), rr, fill=False, ec=ec, ls=ls, lw=1.3, zorder=5))
        if r.split_flag:
            ax.add_patch(Circle((x, y), rr + 0.04, fill=False, ec="#000000", ls=(0, (1.6, 1.2)), lw=0.9, zorder=5))
        a = A[o]; lr = R + 0.17 + (0.04 if r.split_flag else 0)
        deg = np.degrees(a); flip = np.cos(a) < 0
        lab = short_og(o) + (" *" if r.recovered_proposed > 0 else "") + (" ◆" if o in case_ogs else "")
        ax.text(lr * np.cos(a), lr * np.sin(a), lab, rotation=deg + 180 if flip else deg, rotation_mode="anchor",
                ha="right" if flip else "left", va="center", fontsize=11, zorder=7,
                fontweight="bold" if r.og_class.startswith("associated") else "normal")
    # subset arcs + names (subsets with >= 3 orthogroups named)
    RA = R + 1.1
    named = 0
    for s, g in T.groupby("subset", sort=False):
        i0, i1 = g.index.min(), g.index.max()
        a1 = np.degrees(ang[i0]) + 180.0 / n * 0.8; a0_ = np.degrees(ang[i1]) - 180.0 / n * 0.8
        ax.add_patch(Arc((0, 0), 2 * RA, 2 * RA, theta1=a0_, theta2=a1, lw=1.6, color="#555555"))
        if len(g) >= 3:
            am = np.radians((a0_ + a1) / 2); deg = np.degrees(am) - 90
            if np.sin(am) < 0:
                deg += 180
            ax.text((RA + 0.2) * np.cos(am), (RA + 0.2) * np.sin(am), f"{disp_subset(s)} ({len(g)})", rotation=deg, rotation_mode="anchor",
                    ha="center", va="center", fontsize=11, color="#333333"); named += 1
    nm = int((props.proposal == "merge").sum()); nc = int((props.proposal == "candidate_merge").sum())
    fam = FAMNAME[F]
    fig.text(0.02, 0.991, f"{fam}: orthogroup evidence network", fontsize=13, weight="bold", va="top")
    fig.text(0.02, 0.966, f"{n} orthogroups ({T.n_sequences.sum():,} member sequences) on one circle; arcs = coherent phylogenetic subsets "
             f"(number of orthogroups).\nLines: {len(rel):,} related pairs ({len(full)} strong: coverage, position or evolution; "
             f"{len(faint):,} pale: similarity / domain only).\nNot drawn: {len(dl):,} pairs sharing only a Pfam domain (page 2). "
             f"OG3 = OG0000003. Counts provisional.",
             fontsize=11, va="top", linespacing=1.3)
    # key: three columns
    k = fig.add_axes([0.01, 0.005, 0.98, (AXB - 0.05) / FIGH]); k.axis("off"); k.set_xlim(0, 10); k.set_ylim(0, AXB - 0.05)
    k.add_patch(Rectangle((0, 0), 10, AXB - 0.05, fill=False, lw=0.6, ec="#777777"))
    top = AXB - 0.12; dy = 0.205
    k.text(0.1, top, "Circle area = members; pie = species:", fontsize=11, va="top")
    for i, (g, c, short, lbl) in enumerate(SPG):
        yy = top - 0.24 - i * 0.19
        k.add_patch(Rectangle((0.12, yy - 0.15), 0.16, 0.13, fc=c, ec="none"))
        k.text(0.35, yy, lbl.replace(" haplotype", ""), fontsize=11, va="top")
    al = arch_labels(F)
    k.text(3.45, top, "Ring = dominant architecture:", fontsize=11, va="top")
    for i, c in enumerate(["full", "other", "nofam", "nopos"]):
        yy = top - 0.24 - i * dy; ec, ls = ARCH_STYLE[c]
        k.add_patch(Circle((3.55, yy - 0.08), 0.07, fill=False, ec=ec, ls=ls, lw=1.4))
        k.text(3.7, yy, al[c], fontsize=11, va="top")
    yy = top - 0.24 - 4 * dy
    k.add_patch(Circle((3.55, yy - 0.08), 0.07, fill=False, ec="black", ls=(0, (1.6, 1.2)), lw=0.9))
    k.text(3.7, yy, "outer dashed: architecture variation", fontsize=11, va="top")
    k.text(3.45, yy - dy, "Bold id: holds a supported candidate;\n* : gains a proposed missing member", fontsize=11, va="top", linespacing=1.1)
    k.text(6.75, top, "Strands = evidence; dashed = merge:", fontsize=11, va="top")
    for i, (l, lbl) in enumerate((("sim", "k-mer similarity"), ("cov", "+ reciprocal coverage >= 0.5"), ("dom", "shared Pfam domain class"),
                                  ("pos", "position (locus / synteny)"), ("evo", "evolutionary evidence"))):
        yy = top - 0.24 - i * dy
        k.plot([6.8, 7.15], [yy - 0.08, yy - 0.08], color=LAYER[l][0], lw=2.2); k.text(7.25, yy, lbl, fontsize=11, va="top")
    pl = props[props.proposal == "merge"]; pc = props[props.proposal == "candidate_merge"]
    for i, (col, sub, nn) in enumerate((("#000000", pl, nm), ("#777777", pc, nc))):
        yy = top - 0.24 - (5 + i) * dy
        word = "proposed merge" if i == 0 else "candidate merge"
        names = f": {short_og(sub.og_a.iloc[0])} + {short_og(sub.og_b.iloc[0])}" if nn == 1 else f"s ({nn} pairs)"
        word = word if nn != 1 else ("proposed" if i == 0 else "candidate")
        k.plot([6.8, 7.15], [yy - 0.08, yy - 0.08], color=col, lw=2.0, ls=(0, (3.5, 2.2))); k.text(7.25, yy, word + names, fontsize=11, va="top")
    cname = CASE[F][0]
    k.text(0.1, top - 0.24 - 5 * 0.19 - 0.02, f"◆ = holds >= {CASE_MIN} copies of the\n{cname} in the Results\n({len(case_ogs)} orthogroups)",
           fontsize=11, va="top", linespacing=1.1)
    src = T.copy(); src["angle_deg"] = np.degrees([A[o] for o in T.orthogroup]).round(2)
    E = pp[["og_a", "og_b", "proposal", "kinds_present", "domain_level_only", "applied_in_revised_layer"]].copy()
    E["layers_drawn"] = pp.layers.map(lambda L: ";".join(L))
    E["drawn_as"] = np.where(pp.proposal == "domain_level_only", "not drawn on page 1 (page 2 matrix)",
                             np.where(pp.layers.map(lambda L: set(L) <= {"sim", "dom"}), "pale strands", "full strands"))
    E.loc[pp.proposal == "merge", "drawn_as"] += " + black dashed (proposed merge)"
    E.loc[pp.proposal == "candidate_merge", "drawn_as"] += " + grey dashed (candidate merge)"
    return fig, T, src, E, dict(nodes=n, rel=len(rel), full=len(full), faint=len(faint), domain_only=len(dl), merge=nm, cand=nc,
                               split_flags=int(T.split_flag.sum()), recovered=int(T.recovered_proposed.sum()), named_subsets=named,
                               member_sequences=int(T.n_sequences.sum()))


def fig1_matrix(F, d, T):
    pp = d["pp"].copy(); pp["layers"] = pp.kinds_present.map(layers_of)
    idx = {o: i for i, o in enumerate(T.orthogroup)}; n = len(T)
    M = np.zeros((n, n), int)
    CAT = [(0, "#FFFFFF", "no relation"), (1, "#E3D3EE", "shared Pfam domain class only"),
           (2, "#8C8C8C", "sequence evidence (similarity / coverage, with or without domain)"), (3, "#E69F00", "+ position"),
           (4, "#56B4E9", "+ evolutionary evidence"), (5, "#000000", "+ position and evolution")]
    for a, b, L, p in zip(pp.og_a, pp.og_b, pp.layers, pp.proposal):
        L = set(L)
        c = 1 if p == "domain_level_only" else (5 if {"pos", "evo"} <= L else 4 if "evo" in L else 3 if "pos" in L else 2)
        M[idx[a], idx[b]] = M[idx[b], idx[a]] = c
    FIGH = 11.4; S = 6.2; X0 = 1.75; Y0 = 3.55
    fig = plt.figure(figsize=(10, FIGH))
    ax = fig.add_axes([X0 / 10, Y0 / FIGH, S / 10, S / FIGH])
    ax.imshow(M, cmap=ListedColormap([c for _, c, _ in CAT]), vmin=-0.5, vmax=5.5, interpolation="none", aspect="equal")
    for a, b, p in zip(pp.og_a, pp.og_b, pp.proposal):
        if p in ("merge", "candidate_merge"):
            for i, j in ((idx[a], idx[b]), (idx[b], idx[a])):
                ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec="#7570B3", ls="-" if p == "merge" else (0, (1.5, 1)), lw=1.6))
    ax.set_xticks([]); ax.set_yticks([])
    blocks = [(s, g.index.min(), g.index.max()) for s, g in T.groupby("subset", sort=False)]
    for s, i0, i1 in blocks:
        ax.add_patch(Rectangle((i0 - 0.5, i0 - 0.5), i1 - i0 + 1, i1 - i0 + 1, fill=False, ec="#333333", lw=0.7))
        if i1 - i0 + 1 >= 3:
            ax.text(-1.2, (i0 + i1) / 2, f"{disp_subset(s)} ({i1 - i0 + 1})".replace("not used for trees", "not used\nfor trees"),
                    ha="right", va="center", fontsize=11, linespacing=1.0)
    ntree = sum(1 for s, _, _ in blocks if s not in ("network only", "not in a subset"))
    fam = FAMNAME[F]
    fig.text(0.02, 0.988, f"{fam}: every orthogroup pair, by evidence layer", fontsize=13, weight="bold", va="top")
    fig.text(0.02, 0.962, f"{n} x {n} orthogroups in the order of page 1 (subset, then size). Squares on the diagonal: {ntree} subsets with a tree input\n"
             f"+ the network-only groups; label = subset (number of orthogroups), subsets with < 3 orthogroups unlabelled.",
             fontsize=11, va="top", linespacing=1.3)
    lx = fig.add_axes([(X0 + S + 0.2) / 10, Y0 / FIGH, (10 - X0 - S - 0.25) / 10, S / FIGH]); lx.axis("off"); lx.set_xlim(0, 1); lx.set_ylim(0, 1)
    counts = {c: int((np.triu(M, 1) == c).sum()) for c, _, _ in CAT}
    y = 1.0; lx.text(0, y, "Cell colour", fontsize=12, weight="bold", va="top"); y -= 0.065
    for c, col, lbl in CAT[1:]:
        lx.add_patch(Rectangle((0, y - 0.04), 0.1, 0.035, fc=col, ec="#555555", lw=0.5))
        wr = textwrap.fill(lbl, 17)
        lx.text(0.14, y, wr + f"\n{counts[c]:,} pairs", fontsize=11, va="top", linespacing=1.05); y -= 0.043 * (wr.count("\n") + 2) + 0.02
    for ls_, lbl, p in (("-", "proposed merge", "merge"), ((0, (1.5, 1)), "candidate merge", "candidate_merge")):
        lx.add_patch(Rectangle((0, y - 0.04), 0.1, 0.035, fill=False, ec="#7570B3", ls=ls_, lw=1.6))
        lx.text(0.14, y, f"{lbl}\n{int((pp.proposal == p).sum())} pairs", fontsize=11, va="top", linespacing=1.05); y -= 0.1
    # table panel
    t = fig.add_axes([0.02, 0.01, 0.96, 3.0 / FIGH]); t.axis("off"); t.set_xlim(0, 10); t.set_ylim(0, 3.0)
    t.add_patch(Rectangle((0, 0), 10, 3.0, fill=False, lw=0.6, ec="#777777"))
    t.text(0.15, 2.9, "Orthogroups gaining a proposed missing member (original orthogroups are kept)", fontsize=12, weight="bold", va="top")
    rows = T[T.recovered_proposed > 0].sort_values("n_sequences", ascending=False)
    cols = [0.15, 1.75, 3.0, 4.35]; hdr = ["Orthogroup", "members", "Gar + Mac", "gains"]
    half = int(np.ceil(len(rows) / 2)) if len(rows) > 5 else len(rows)
    for blk in range(2 if len(rows) > 5 else 1):
        off = blk * 5.0; y = 2.5
        for c, h in zip(cols, hdr):
            t.text(c + off, y, h, fontsize=11, weight="bold", va="top")
        y -= 0.24
        for _, r in rows.iloc[blk * half:(blk + 1) * half].iterrows():
            for c, v in zip(cols, [short_og(r.orthogroup), f"{r.n_sequences}", f"{int(r.Gar + r.Mac)}", f"{r.recovered_proposed}"]):
                t.text(c + off, y, v, fontsize=11, va="top")
            y -= 0.22
    yb = 2.5 - 0.24 - 0.22 * half - 0.08
    t.plot([0.15, 9.85], [yb, yb], color="#777777", lw=0.6)
    noog = int(d["ns"].orthogroup.isna().sum())
    t.text(0.15, yb - 0.06, f"All {n} orthogroups: {int(T.n_sequences.sum()):,} member sequences ({int((T.Gar + T.Mac).sum()):,} Gar + Mac); "
           f"{int(T.recovered_proposed.sum())} proposed missing members.\n{noog:,} further network sequences belong to no orthogroup (candidates without a protein, unassigned ...).",
           fontsize=11, va="top", linespacing=1.15)
    return fig, counts, ntree

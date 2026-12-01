"""l18_fig2.py (lane L18, 2026-11-30): figure 2, sequence-level network.
Page 1: whole-family pair matrix (sequences ordered by subset, revised group, species; pooled into bins when > 700 rows,
colour = union of the layers inside the bin). Then one matrix page per priority-1 subset with > 150 network sequences,
then node-link pages for the other priority-1 subsets (networkx spring_layout, seed 20261130). Priority-2 subsets and
network-only groups appear on page 1 only (listed in the source data)."""
import textwrap
import numpy as np
import pandas as pd
import networkx as nx
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch
from matplotlib.lines import Line2D
from l18_common import *

STATUS = [  # key, marker, label, strip colour (3-class strip)
    ("T1", "o", "tree input", "#000000"),
    ("reduced", "o", "left out as a redundant distant-species sequence (rule in Methods)", "#9A9A9A"),
    ("fragment", "^", "network only: fragment", "#E6E6E6"),
    ("outlier", "s", "network only: length outlier (long multi-domain or fused)", "#E6E6E6"),
    ("uncertain", "D", "network only: uncertain candidate group", "#E6E6E6"),
    ("few", "p", "network only: group with < 4 tree inputs", "#E6E6E6"),
    ("noprot", "X", "network only: no protein sequence", "#E6E6E6"),
    ("unassigned", "v", "network only: in no orthogroup", "#E6E6E6"),
    ("excluded", "P", "network only: in a masked duplicate region", "#E6E6E6")]
SMK = {k: m for k, m, _, _ in STATUS}
MAXN_NODELINK = 150


def reason_class(r):
    r = str(r)
    for key, pat in (("excluded", "excluded assembly interval"), ("noprot", "no protein"), ("fragment", "fragment"),
                     ("outlier", "length outlier"), ("unassigned", "in no revised group"),
                     ("uncertain", "no supported candidate and no family domain"), ("few", "fewer than 4")):
        if pat in r:
            return key
    return "other"


def seq_table(F, d):
    ns, rv, st = d["ns"], d["rv"], d["st"]
    S = ns[["seq_id", "copy_id", "species", "orthogroup", "membership_state"]].merge(rv[["seq_id", "revised_group", "change"]], on="seq_id", how="left")
    S["g"] = S.species.map(spgroup)
    g2s = {}; sorder = {}
    for i, r in st.iterrows():
        sid = r.subset_id if r.subset_id != "(none)" else "network-only groups"
        sorder.setdefault(sid, len(sorder))
        for g in str(r.revised_groups).split(";"):
            g2s[g] = sid
    sorder["in no orthogroup"] = len(sorder)
    S["subset"] = [g2s.get(g, "in no orthogroup") if isinstance(g, str) and g else "in no orthogroup" for g in S.revised_group]
    pr = dict(zip(st.subset_id, st.priority.fillna("").str[:1]))
    S["priority"] = S.subset.map(pr).fillna("")
    lm = set(d["lm"].seq_id); red = set(d["red"].seq_id); nt = dict(zip(d["nt"].seq_id, d["nt"].reasons))
    S["status"] = ["T1" if s in lm else "reduced" if s in red else reason_class(nt.get(s, "")) for s in S.seq_id]
    S["reasons"] = S.seq_id.map(nt).fillna("")
    S["proposed_member"] = S.seq_id.isin(set(d["mm"][d["mm"].state == "proposed_member"].seq_id))
    S["so"] = S.subset.map(sorder)
    gs = S.groupby("revised_group").size(); S["gsize"] = S.revised_group.map(gs).fillna(0)
    S["sp_o"] = S.g.map(SPORDER)
    S = S.sort_values(["so", "gsize", "revised_group", "sp_o", "seq_id"], ascending=[True, False, True, True, True]).reset_index(drop=True)
    return S


def edge_sets(d):
    E = {}
    E["sim"] = d["e_mk"][["seq_a", "seq_b"]]
    dm = d["e_dm"]; E["dom"] = dm[dm.domain_level_only == "True"][["seq_a", "seq_b"]]
    E["pos"] = d["e_po"][["seq_a", "seq_b"]]
    E["evo"] = d["e_ev"][["seq_a", "seq_b"]]
    return E


def bit_matrices(order, E):
    idx = {s: i for i, s in enumerate(order)}; n = len(order)
    U = np.zeros((n, n), np.uint8); L = np.zeros((n, n), np.uint8)
    for key, bit, M in (("sim", 1, U), ("dom", 2, U), ("pos", 1, L), ("evo", 2, L)):
        a = E[key].seq_a.map(idx); b = E[key].seq_b.map(idx); ok = a.notna() & b.notna()
        a = a[ok].astype(int).values; b = b[ok].astype(int).values
        i = np.minimum(a, b) if M is U else np.maximum(a, b); j = np.maximum(a, b) if M is U else np.minimum(a, b)
        keep = i != j
        M[i[keep], j[keep]] |= bit
    return U, L


def pool(M, k):
    if k == 1:
        return M
    n = M.shape[0]; edges = np.arange(0, n, k)
    A = np.bitwise_or.reduceat(M, edges, axis=0); return np.bitwise_or.reduceat(A, edges, axis=1)


MCOL = {"sim": "#6E6E6E", "dom": "#D9C3EA", "pos": "#E69F00", "evo": "#56B4E9", "both": "#000000"}


def rgb(h):
    h = h.lstrip("#"); return [int(h[i:i + 2], 16) for i in (0, 2, 4)]


def matrix_page(F, S, E, title, sub, group_col, label_min_frac, fam_page=False):
    order = list(S.seq_id); n = len(order)
    U, L = bit_matrices(order, E)
    counts = {"sim": int((U & 1).astype(bool).sum()), "dom": int((U & 2).astype(bool).sum()),
              "pos": int((L & 1).astype(bool).sum()), "evo": int((L & 2).astype(bool).sum())}
    k = int(np.ceil(n / 700)); Up, Lp = pool(U, k), pool(L, k); m = Up.shape[0]
    img = np.full((m, m, 3), 255, np.uint8)
    img[(Up & 2) > 0] = rgb(MCOL["dom"]); img[(Up & 1) > 0] = rgb(MCOL["sim"])
    img[(Lp & 1) > 0] = rgb(MCOL["pos"]); img[(Lp & 2) > 0] = rgb(MCOL["evo"]); img[(Lp & 3) == 3] = rgb(MCOL["both"])
    FIGH = 8.85; Sz = 5.95; x0 = 2.0; y0 = 1.35
    fig = plt.figure(figsize=(10, FIGH))
    ax = fig.add_axes([x0 / 10, y0 / FIGH, Sz / 10, Sz / FIGH])
    ax.imshow(img, interpolation="none", aspect="equal", extent=(0, n, n, 0)); ax.set_xticks([]); ax.set_yticks([])
    ax.plot([0, n], [0, n], color="#BBBBBB", lw=0.5)
    sa = fig.add_axes([(x0 - 0.38) / 10, y0 / FIGH, 0.14 / 10, Sz / FIGH]); sb = fig.add_axes([(x0 - 0.19) / 10, y0 / FIGH, 0.14 / 10, Sz / FIGH])
    spc = np.array([rgb(SPCOL[g]) for g in S.g], np.uint8)[:, None, :]
    stc = np.array([rgb(dict((a, c) for a, _, _, c in STATUS).get(s, "#E6E6E6")) for s in S.status], np.uint8)[:, None, :]
    for a_, im, nm_ in ((sa, spc, "species"), (sb, stc, "tree")):
        a_.imshow(im, aspect="auto", interpolation="nearest", extent=(0, 1, n, 0)); a_.set_xticks([]); a_.set_yticks([])
        a_.text(0.5, -0.01, nm_, transform=a_.transAxes, rotation=90, rotation_mode="anchor", ha="right", va="center", fontsize=11)
    pm = np.where(S.proposed_member.values)[0]
    if len(pm):
        sa.plot(np.full(len(pm), -0.55), pm + 0.5, ls="none", marker=">", ms=6, color="black", clip_on=False)
        sa.set_xlim(0, 1)
    blocks = []
    pos0 = 0
    for g, grp in S.groupby(group_col, sort=False):
        blocks.append((g, pos0, pos0 + len(grp))); pos0 += len(grp)
    lab_ax = fig.add_axes([0.02, y0 / FIGH, (x0 - 0.78) / 10, Sz / FIGH]); lab_ax.set_xlim(0, 1); lab_ax.set_ylim(n, 0); lab_ax.axis("off")
    last = -1e9; nlab = 0
    for g, a, b in blocks:
        ax.add_patch(Rectangle((a, a), b - a, b - a, fill=False, ec="#333333", lw=0.6))
        if (b - a) >= label_min_frac * n:
            yc = (a + b) / 2
            if yc - last < 0.06 * n:
                continue
            parts = str(g).split("+")
            lab = disp_subset(g) if fam_page else ("+".join(short_og(x) for x in parts) if len(parts) <= 2 else f"{short_og(parts[0])} +\n{len(parts) - 1} merged")
            lab = lab.replace("not used for trees", "not used\nfor trees").replace("in no orthogroup", "in no\northogroup")
            lab_ax.plot([0.97, 0.97], [a + 0.002 * n, b - 0.002 * n], color="#333333", lw=1.0)
            lab_ax.text(0.92, yc, f"{lab}\n({b - a:,})", ha="right", va="center", fontsize=11, linespacing=1.0); last = yc; nlab += 1
    fig.text(0.02, 0.985, title, fontsize=13, weight="bold", va="top")
    fig.text(0.02, 0.945, sub + (f" Each cell = a bin of {k} x {k} sequences;\ncolour = every layer present in the bin." if k > 1 else " One cell per sequence pair."),
             fontsize=11, va="top", linespacing=1.3)
    lx = fig.add_axes([(x0 + Sz + 0.12) / 10, y0 / FIGH, (10 - x0 - Sz - 0.15) / 10, Sz / FIGH]); lx.axis("off"); lx.set_xlim(0, 1); lx.set_ylim(0, 1)
    y = 1.0; dyl = 0.047
    lx.text(0, y, "Upper half", fontsize=12, weight="bold", va="top"); y -= 0.055
    for key, lbl in (("sim", "k-mer similarity"), ("dom", "shared Pfam\ndomain only")):
        lx.add_patch(Rectangle((0, y - 0.035), 0.1, 0.03, fc=MCOL[key], ec="#555555", lw=0.4))
        lx.text(0.14, y, f"{lbl}\n{counts[key]:,} pairs", fontsize=11, va="top", linespacing=1.1); y -= dyl * (lbl.count("\n") + 2) + 0.015
    lx.text(0, y, "Lower half", fontsize=12, weight="bold", va="top"); y -= 0.055
    both = int(((L & 3) == 3).sum())
    for key, lbl, c in (("pos", "position", counts["pos"]), ("evo", "evolutionary\nevidence", counts["evo"]), ("both", "both", both)):
        lx.add_patch(Rectangle((0, y - 0.035), 0.1, 0.03, fc=MCOL[key], ec="#555555", lw=0.4))
        lx.text(0.14, y, f"{lbl}\n{c:,} pairs", fontsize=11, va="top", linespacing=1.1); y -= dyl * (lbl.count("\n") + 2) + 0.015
    lx.text(0, y, "Species strip", fontsize=12, weight="bold", va="top"); y -= 0.055
    for g, c, short, _ in SPG:
        lx.add_patch(Rectangle((0, y - 0.035), 0.1, 0.03, fc=c, ec="none", clip_on=False))
        lab = {"apu": "Ch. apus /\nC. dussumieri", "oth": "other species"}.get(g, short)
        lx.text(0.14, y, lab, fontsize=11, va="top", style="italic" if g in ("fus", "apu") else "normal", linespacing=1.05); y -= dyl * (lab.count("\n") + 1)
    fig.text(0.15 / 10, 0.1 / FIGH, "Tree strip: black = tree input; grey = left out as redundant distant-species sequence (rule in Methods);\n"
             f"light grey = network only. Black arrowhead left of the strips = proposed missing member ({len(pm)} on this page).",
             fontsize=11, va="bottom", linespacing=1.2)
    return fig, dict(n=n, bin=k, labelled=nlab, blocks=len(blocks), **counts, both=both)


def nodelink_pages(F, S, E, subsets, page_cap=240):
    pages = []; cur = []; tot = 0
    for sid in subsets:
        nn = int((S.subset == sid).sum())
        if cur and (tot + nn > page_cap or len(cur) == 4):
            pages.append(cur); cur = []; tot = 0
        cur.append(sid); tot += nn
    if cur:
        pages.append(cur)
    out = []
    for pi, sids in enumerate(pages):
        fig = plt.figure(figsize=(10, 11.4))
        ncell = len(sids); nc = 1 if ncell == 1 else 2; nr = int(np.ceil(ncell / nc))
        PW, PH = 9.7, 7.6; px0, py0 = 0.15, 2.75
        cw, ch = PW / nc, PH / nr
        rows = []; pagecount = {}
        for ci, sid in enumerate(sids):
            c, r = ci % nc, ci // nc
            ax = fig.add_axes([(px0 + c * cw + 0.05) / 10, (py0 + (nr - 1 - r) * ch + 0.05) / 11.4, (cw - 0.1) / 10, (ch - 0.1) / 11.4])
            ax.set_xticks([]); ax.set_yticks([])
            for s_ in ax.spines.values():
                s_.set_linewidth(0.7); s_.set_color("#555555")
            sub = S[S.subset == sid]; ids = set(sub.seq_id)
            G = nx.Graph(); G.add_nodes_from(sub.seq_id)
            ecnt = {}; inside = {}
            for key in ("sim", "pos", "evo", "dom"):
                e = E[key]; m_in = e.seq_a.isin(ids) & e.seq_b.isin(ids); m_any = e.seq_a.isin(ids) ^ e.seq_b.isin(ids)
                inside[key] = e[m_in & (e.seq_a != e.seq_b)].drop_duplicates(); ecnt[key] = len(inside[key]); ecnt[key + "_leaving"] = int(m_any.sum())
                if key != "dom":
                    for a, b in zip(inside[key].seq_a, inside[key].seq_b):
                        w = G.get_edge_data(a, b, {"weight": 0})["weight"]; G.add_edge(a, b, weight=w + (1 if key == "sim" else 2))
            pos = nx.spring_layout(G, weight="weight", seed=20261130, k=1.6 / np.sqrt(max(len(G), 1)), iterations=200)
            P = np.array([pos[s] for s in sub.seq_id]); P = (P - P.min(0)) / np.maximum(P.max(0) - P.min(0), 1e-9)
            P[:, 1] = P[:, 1] * 0.78; xy = dict(zip(sub.seq_id, P))
            ax.set_xlim(-0.06, 1.06); ax.set_ylim(-0.06, 1.0)
            for key, col, lw, ls, al in (("dom", "#BFA6D6", 0.5, ":", 0.6), ("sim", "#8C8C8C", 0.6, "-", 0.5), ("pos", "#E69F00", 0.9, "-", 0.9), ("evo", "#56B4E9", 1.1, "-", 0.95)):
                for a, b in zip(inside[key].seq_a, inside[key].seq_b):
                    ax.plot([xy[a][0], xy[b][0]], [xy[a][1], xy[b][1]], color=col, lw=lw, ls=ls, alpha=al, zorder=1)
            ms = 7 if len(sub) <= 60 else 5.5
            for _, rr in sub.iterrows():
                x, y = xy[rr.seq_id]; mk = SMK.get(rr.status, "o"); col = SPCOL[rr.g]
                face = "white" if rr.status == "reduced" else col
                ax.plot([x], [y], marker=mk, ms=ms, mfc=face, mec=col if rr.status == "reduced" else "#222222", mew=0.9 if rr.status == "reduced" else 0.4, zorder=3)
                if rr.proposed_member:
                    ax.plot([x], [y], marker="o", ms=ms + 6, mfc="none", mec="black", mew=1.6, zorder=4)
                rows.append(dict(page=pi + 1, subset=sid, seq_id=rr.seq_id, x=round(x, 4), y=round(y, 4), status=rr.status, species_group=rr.g, proposed_member=rr.proposed_member))
            ng, nm = int((sub.g == "Gar").sum()), int((sub.g == "Mac").sum())
            ax.text(0.015, 0.985, f"{disp_subset(sid).capitalize()}: {len(sub)} sequences (Gar {ng}, Mac {nm})", transform=ax.transAxes, fontsize=11, weight="bold", va="top")
            ax.text(0.015, 0.92, f"edges: {ecnt['sim']:,} similarity, {ecnt['pos']:,} position,\n{ecnt['evo']:,} evolution, {ecnt['dom']:,} domain only",
                    transform=ax.transAxes, fontsize=11, va="top", linespacing=1.05)
            pagecount[sid] = dict(nodes=len(sub), **ecnt)
        fam = FAMNAME[F]
        fig.text(0.02, 0.988, f"{fam}: sequence network, subsets with a Gar or Mac duplication (page {pi + 1} of {len(pages)})", fontsize=13, weight="bold", va="top")
        fig.text(0.02, 0.962, "Each box is one coherent phylogenetic subset. Only edges with both ends in the subset are drawn;\n"
                 "edges to other subsets are counted in the source data.", fontsize=11, va="top", linespacing=1.3)
        k = fig.add_axes([0.015, 0.005, 0.97, 2.62 / 11.4]); k.axis("off"); k.set_xlim(0, 1); k.set_ylim(0, 1)
        k.add_patch(Rectangle((0, 0), 1, 1, fill=False, lw=0.6, ec="#777777"))
        k.text(0.01, 0.96, "How to read: colour = species; shape = tree status; black ring = proposed missing member.", fontsize=11, weight="bold", va="top")
        y = 0.80
        for i, (g, c, _, lbl) in enumerate(SPG):
            k.plot([0.02], [y - 0.06 - i * 0.135], marker="o", ms=8, mfc=c, mec="#222222", mew=0.4)
            k.text(0.035, y - 0.02 - i * 0.135, lbl, fontsize=11, va="top")
        for i, (key, mk, lbl, _) in enumerate(STATUS):
            col, row = (0, i) if i < 5 else (1, i - 5)
            xx = 0.36 + col * 0.0; yy = y - 0.06 - row * 0.135
            if i >= 5:
                xx = 0.36 + 0.0
            k.plot([0.36 if i < 5 else 0.70], [yy if i < 5 else y - 0.06 - (i - 5) * 0.135], marker=mk, ms=8, mfc="white" if key == "reduced" else "#888888", mec="#222222", mew=0.6)
            k.text(0.375 if i < 5 else 0.715, (yy if i < 5 else y - 0.06 - (i - 5) * 0.135) + 0.04, textwrap.fill(lbl, 36 if i < 5 else 34), fontsize=11, va="top", linespacing=1.0)
        yy = y - 0.06 - 4 * 0.135
        k.plot([0.70, 0.73], [yy, yy], color="#8C8C8C", lw=1.2); k.text(0.735, yy + 0.04, "similarity", fontsize=11, va="top")
        k.plot([0.84, 0.87], [yy, yy], color="#E69F00", lw=1.4); k.text(0.875, yy + 0.04, "position", fontsize=11, va="top")
        yy -= 0.135
        k.plot([0.70, 0.73], [yy, yy], color="#56B4E9", lw=1.6); k.text(0.735, yy + 0.04, "evolution", fontsize=11, va="top")
        k.plot([0.84, 0.87], [yy, yy], color="#BFA6D6", lw=1.2, ls=":"); k.text(0.875, yy + 0.04, "domain only", fontsize=11, va="top")
        out.append((fig, rows, pagecount))
    return out

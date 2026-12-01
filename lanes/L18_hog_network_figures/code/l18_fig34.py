"""l18_fig34.py (lane L18, 2026-11-30): figure 3 (layer comparison, alluvial on one shared-copy universe) and
figure 4 (one-page method schematic with the numbers read from the files)."""
import os, glob, datetime
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, PathPatch, FancyBboxPatch, FancyArrowPatch
from matplotlib.path import Path
from l18_common import *

CHG = {"same": ("#CFCFCF", "keeps its group"), "joined": ("#7570B3", "joins a group made mostly of another old group"),
       "separated": ("#A6761D", "splits off: its old group mostly went elsewhere"), "rearranged": ("#000000", "moves: both of the above")}


def change_class(A, B):
    """Majority rule on one universe (A, B: pd.Series of group labels indexed by copy). For each new group the old group holding most
    of its copies is its majority origin (ties: smallest label); for each old group the new group holding most of its copies is its
    majority destination. A copy 'joins' when its old group is not the majority origin of its new group, 'splits off' when its new
    group is not the majority destination of its old group, 'moves' when both; otherwise it keeps its group."""
    ct = pd.crosstab(A, B)
    origin = {b: ct[b].sort_index().idxmax() for b in ct.columns}
    dest = {a: ct.loc[a].sort_index().idxmax() for a in ct.index}
    c1 = pd.Series([A[c] != origin[B[c]] for c in A.index], index=A.index)
    c2 = pd.Series([B[c] != dest[A[c]] for c in A.index], index=A.index)
    return pd.Series(np.where(c1 & c2, "rearranged", np.where(c1, "joined", np.where(c2, "separated", "same"))), index=A.index)


def tree_layer_state():
    """Look for per-family tree-based HOG assignment tables from L14 / L08 B4; return (found files, note)."""
    pats = [B4DIR + r"\**\*assign*.tsv", B4DIR + r"\**\*hog*.tsv", ROOT + r"\L14_tree_rebuild_TRIM_CTL\RESULTS\*assign*.tsv",
            ROOT + r"\L14_tree_rebuild_TRIM_CTL\RESULTS\*HOG*.tsv"]
    hits = []
    for p in pats:
        hits += [h for h in glob.glob(p, recursive=True) if "TEST_on_historical" not in h]
    return sorted(set(hits))


def fig3_layers(F, d):
    ns = d["ns"].merge(d["rv"][["seq_id", "revised_group"]], on="seq_id", how="left")
    ns["g"] = ns.species.map(spgroup)
    U = ns[ns.g.isin(["Gar", "Mac"]) & ns.orthogroup.notna() & ns.revised_group.notna() & ns.hog_7sp_N2.notna()].set_index("seq_id")
    layers = [("orthogroup", "Original\northogroups"), ("revised_group", "Revised\northogroup layer"), ("hog_7sp_N2", "HOGs of the\n7-species run")]
    cls = [change_class(U[layers[i][0]], U[layers[i + 1][0]]) for i in range(2)]
    # whole-network universe for OG -> revised
    W = ns[ns.orthogroup.notna() & ns.revised_group.notna()].set_index("seq_id")
    clsW = change_class(W.orthogroup, W.revised_group)
    n = len(U)
    # ordering
    order = []
    sz0 = U.groupby("orthogroup").size().sort_values(ascending=False)
    order.append(list(sz0.index))
    pos = {}
    U = U.copy()
    U["o0"] = U.orthogroup.map({g: i for i, g in enumerate(order[0])})
    for li in (1, 2):
        col = layers[li][0]; prev = "o%d" % (li - 1)
        bary = U.groupby(col)[prev].mean().sort_values()
        order.append(list(bary.index)); U["o%d" % li] = U[col].map({g: i for i, g in enumerate(order[li])})
    FIGH = 10.6
    fig = plt.figure(figsize=(10, FIGH))
    ax = fig.add_axes([0.0, 2.25 / FIGH, 1.0, 7.0 / FIGH]); ax.set_xlim(0, 10); ax.set_ylim(0, 7.0); ax.axis("off")
    X = [1.55, 4.35, 7.15]; CW = 0.22; top = 6.35; bot = 0.15; gapf = 0.25
    blocks = []
    for li, (col, nm) in enumerate(layers):
        ng = len(order[li]); gap = min(0.05, gapf / max(ng - 1, 1)); unit = (top - bot - gap * (ng - 1)) / n
        y = top; B = {}
        for g in order[li]:
            c = int((U[col] == g).sum()); B[g] = (y - c * unit, y); y -= c * unit + gap
        blocks.append((B, unit))
        for g, (y0, y1) in B.items():
            ax.add_patch(Rectangle((X[li] - CW / 2, y0), CW, y1 - y0, fc="#4D4D4D", ec="white", lw=0.3, zorder=3))
        ax.text(X[li], top + 0.12, f"{nm}\n{ng} groups", ha="center", va="bottom", fontsize=11, weight="bold", linespacing=1.1)
    # ribbons: copies sorted inside each block by the other side
    for li in range(2):
        a, b = layers[li][0], layers[li + 1][0]; Ba, ua = blocks[li]; Bb, ub = blocks[li + 1]
        fl = U.groupby([a, b]).size().reset_index(name="c")
        fl["oa"] = fl[a].map({g: i for i, g in enumerate(order[li])}); fl["ob"] = fl[b].map({g: i for i, g in enumerate(order[li + 1])})
        cur_a = {g: Ba[g][1] for g in Ba}; cur_b = {g: Bb[g][1] for g in Bb}
        fla = fl.sort_values(["oa", "ob"]); ya = {}
        for _, r in fla.iterrows():
            ya[(r[a], r[b])] = (cur_a[r[a]] - r.c * ua, cur_a[r[a]]); cur_a[r[a]] -= r.c * ua
        flb = fl.sort_values(["ob", "oa"]); yb = {}
        for _, r in flb.iterrows():
            yb[(r[a], r[b])] = (cur_b[r[b]] - r.c * ub, cur_b[r[b]]); cur_b[r[b]] -= r.c * ub
        x0, x1 = X[li] + CW / 2, X[li + 1] - CW / 2; xm = (x0 + x1) / 2
        cc = cls[li]
        for _, r in fl.iterrows():
            key = (r[a], r[b]); (a0, a1), (b0, b1) = ya[key], yb[key]
            cid = U[(U[a] == r[a]) & (U[b] == r[b])].index[0]; kind = cc[cid]
            verts = [(x0, a1), (xm, a1), (xm, b1), (x1, b1), (x1, b0), (xm, b0), (xm, a0), (x0, a0), (x0, a1)]
            codes = [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.LINETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.CLOSEPOLY]
            ax.add_patch(PathPatch(Path(verts, codes), fc=CHG[kind][0], ec="none", alpha=0.85 if kind != "same" else 0.7, zorder=2))
    # labels of large blocks (col 0 left, col 2 right)
    for li, side in ((0, -1), (2, 1)):
        B, _ = blocks[li]; last = 1e9
        for g, (y0, y1) in sorted(B.items(), key=lambda kv: -kv[1][1]):
            if (y1 - y0) >= 0.03 * (top - bot) and last - (y0 + y1) / 2 >= 0.22:
                lab = short_og(g) if li == 0 else g.replace("N2.", "")
                ax.text(X[li] + side * (CW / 2 + 0.08), (y0 + y1) / 2, f"{lab} ({int((U[layers[li][0]] == g).sum())})", ha="right" if side < 0 else "left",
                        va="center", fontsize=11); last = (y0 + y1) / 2
    # pending tree layer
    hits = tree_layer_state()
    ax.add_patch(Rectangle((9.05, bot), 0.4, top - bot, fill=False, ec="#777777", ls="--", lw=1.0, hatch="///", zorder=1))
    ax.text(9.25, (top + bot) / 2, "Groups from the reconciled trees (Gar-Mac ancestor): pending", rotation=90, ha="center", va="center", fontsize=11,
            bbox=dict(fc="white", ec="none", pad=1.5))
    # change counts between columns
    for li in range(2):
        vc = cls[li].value_counts()
        txt = "\n".join(f"{w}: {int(vc.get(k, 0))}" for k, w in (("same", "keep"), ("joined", "join"), ("separated", "split off"), ("rearranged", "move")))
        ax.text((X[li] + X[li + 1]) / 2, -0.02, txt, ha="center", va="top", fontsize=11, linespacing=1.1, transform=ax.transData)
    fam = FAMNAME[F]
    fig.text(0.02, 0.988, f"{fam}: how the same copies are grouped by each layer", fontsize=13, weight="bold", va="top")
    fig.text(0.02, 0.958, f"The same {n} Gar + Mac copies in every column: those with an original orthogroup, a revised group and a HOG of the\n"
             f"7-species OrthoFinder run (which holds Gar and Mac only). Ribbons join the groups of one copy in adjacent columns.",
             fontsize=11, va="top", linespacing=1.3)
    k = fig.add_axes([0.015, 0.005, 0.97, 1.42 / FIGH]); k.axis("off"); k.set_xlim(0, 10); k.set_ylim(0, 1.42)
    k.add_patch(Rectangle((0, 0), 10, 1.42, fill=False, lw=0.6, ec="#777777"))
    k.text(0.1, 1.36, "Ribbon colour = what happens to the copy between two layers (majority rule; definition in the report):", fontsize=11, va="top")
    for i, (kk, (c, lbl)) in enumerate(CHG.items()):
        xx = 0.15 + (i % 2) * 4.6; yy = 1.0 - (i // 2) * 0.27
        k.add_patch(Rectangle((xx, yy - 0.17), 0.3, 0.15, fc=c, ec="none")); k.text(xx + 0.4, yy, lbl, fontsize=11, va="top")
    vw = clsW.value_counts()
    k.text(0.1, 0.42, f"Whole network ({len(W):,} sequences with an orthogroup, all species), original -> revised: keep {int(vw.get('same', 0)):,}, "
           f"join {int(vw.get('joined', 0))},\nsplit off {int(vw.get('separated', 0))}, move {int(vw.get('rearranged', 0))}. "
           f"Hatched column: groups from the reconciled trees not finished yet.", fontsize=11, va="top", linespacing=1.15)
    src = U[[c for c, _ in layers]].copy(); src["species_group"] = U.g
    src["orig_to_revised"] = cls[0]; src["revised_to_N2"] = cls[1]; src["tree_based_HOG"] = "pending (no table)"
    counts = dict(universe=n, groups=[len(o) for o in order], c01=cls[0].value_counts().to_dict(), c12=cls[1].value_counts().to_dict(),
                  whole_universe=len(W), whole=vw.to_dict(), tree_tables=hits)
    return fig, src.reset_index(), counts


def _b4fail():
    p = ROOT + r"\L14_tree_rebuild_TRIM_CTL\RESULTS\B4_per_subset_diagnostic_2026-11-29.tsv"
    try:
        t = pd.read_csv(p, sep="\t", dtype=str); t = t[t.b4_exit_code != "0"]
        return {F: ", ".join(t[t.subset_id.str.startswith(F + "_")].subset_id) for F in ("TRIM", "CTL")}
    except Exception:
        return {}


B4FAIL = _b4fail()


def plain_jobs(F, jobs):
    """tree job ids -> reader words, e.g. TRIM_S01_17taxa_T2 -> 'subset 1 (17 species, second model)'; the largest subset named"""
    import re as _re
    out = []
    for j in jobs:
        m = _re.match(r"^(TRIM|CTL)_S0*(\d+)_(\d+)taxa_T(\d)$", j)
        if not m:
            out.append("one more tree"); continue
        k, tx, t = m.group(2), m.group(3), m.group(4)
        nm = "the largest subset" if k == "1" else f"subset {k}"
        out.append(f"{nm} ({tx} species" + (", second model)" if t == "2" else ")"))
    return "; ".join(out)


def fig4_schematic(F, d):
    man = d["man"]; T = d["no"]; ns = d["ns"]; st = d["st"]; s2 = d["s2"]
    s2f = s2[s2.subset.str.startswith(F + "_")]
    fin = s2f[s2f.state == "finished"]; notf = s2f[s2f.state != "finished"]
    occ = T.og_class.value_counts()
    nseq = len(ns); nprot = man["nodes"]["with_protein"]; nog = len(T)
    ncat = int((ns.catalogue == "True").sum()); npanel = nseq - ncat
    mmc = d["mm"].state.value_counts()
    e = man["edges"]; pp = man["pair_proposals"]
    tree_sub = st[st.tree_state == "tree_input"]; p1 = tree_sub.priority.str.startswith("1").sum(); p2 = tree_sub.priority.str.startswith("2").sum()
    nonly = (st.subset_id == "(none)").sum()
    nlm, nred, nnt = len(d["lm"]), len(d["red"]), len(d["nt"])
    gm_t1 = int(d["lm"].species.isin(["Clarias_gariepinus", "Clarias_macrocephalus"]).sum())
    rows = []

    def R(stage, item, val, src):
        rows.append(dict(stage=stage, item=item, value=val, source=src))
        return val
    S1 = [f"{R(1, 'network sequences', nseq, 'nodes_sequences.tsv rows'):,} sequences ({R(1, 'with a protein', nprot, 'manifest nodes.with_protein'):,} with a protein) from "
          f"{R(1, 'orthogroups', nog, 'nodes_orthogroups.tsv rows')} orthogroups",
          f"({R(1, 'orthogroups holding a supported candidate', int(occ.get('associated (holds a supported candidate)', 0)), 'nodes_orthogroups og_class')} with a supported candidate, "
          f"{R(1, 'candidate-only orthogroups', int(occ.get('candidate only', 0)), 'nodes_orthogroups og_class')} candidate only); "
          f"{R(1, 'catalogue copies', ncat, 'nodes_sequences catalogue=True'):,} Gar / Mac catalogue copies + {npanel:,} proteins of other catfish",
          f"Recovered members: {R(1, 'proposed_member', int(mmc.get('proposed_member', 0)), 'missing_members.tsv state')} proposed, "
          f"{R(1, 'candidate (kept, not forced)', int(mmc.get('candidate', 0)), 'missing_members.tsv state'):,} kept as candidates, "
          f"{R(1, 'rejected', int(mmc.get('rejected', 0)), 'missing_members.tsv state'):,} rejected"]
    S2 = [f"Sequence pairs per layer: similarity {R(2, 'similarity pairs', e['sequence_pairs_multik'], 'manifest edges'):,}; shared domain "
          f"{R(2, 'domain pairs', e['sequence_pairs_domain'], 'manifest edges'):,} ({R(2, 'domain-level-only pairs', e['sequence_pairs_domain_level_only'], 'manifest edges'):,} domain only);",
          f"position {R(2, 'position pairs', e['sequence_pairs_position'], 'manifest edges'):,}; evolution {R(2, 'evolution pairs', e['sequence_pairs_evolution'], 'manifest edges'):,} (table rows)",
          f"Orthogroup pairs: {R(2, 'related_distinct', pp['related_distinct'], 'manifest pair_proposals'):,} related, {R(2, 'domain_level_only OG pairs', pp['domain_level_only'], 'manifest pair_proposals'):,} domain only;",
          f"proposed merges {R(2, 'merge', pp['merge'], 'manifest')}, candidate merges {R(2, 'candidate_merge', pp['candidate_merge'], 'manifest')}; "
          f"orthogroups with architecture variation {R(2, 'architecture_variation', man['split_proposals'].get('architecture_variation', 0), 'manifest')}"]
    S3 = [f"{R(3, 'subsets with a tree input', len(tree_sub), 'subsets.tsv tree_state')} subsets with a tree input"
          f"({R(3, 'priority 1', int(p1), 'subsets.tsv priority')} with a Gar or Mac duplication, {R(3, 'priority 2', int(p2), 'subsets.tsv priority')} without) + "
          f"{R(3, 'network-only groups', int(nonly), 'subsets.tsv (none)')} network-only groups",
          f"Tree inputs (17-species set): {R(3, 'T1 leaves', nlm, 'subset_leaf_map.tsv rows'):,} ({R(3, 'T1 Gar + Mac', gm_t1, 'subset_leaf_map species'):,} Gar + Mac)",
          f"Left out as redundant distant-species sequences (rule in Methods): {R(3, 'reduced', nred, 'reduced.tsv rows'):,}",
          f"Network only: {R(3, 'network only', nnt, 'not_in_any_tree.tsv rows'):,} (no protein, fragment, length outlier, uncertain group ...)"]
    fj = fin.copy()
    S4 = [f"Trees: {R(4, 'trees finished', len(fin), 'STAGE2_TREES state=finished')} of {R(4, 'trees planned', len(s2f), 'STAGE2_TREES rows')} finished "
          f"(each subset with 13 and 17 species; a second model for the largest subset).",
          ("Still running: " + plain_jobs(F, notf.job.tolist()) + ".") if len(notf) else "All planned trees are finished."]
    S5 = ["Pending: the groups from the reconciled trees at the Gar-Mac ancestor are being computed on all finished trees.",
          "Copies whose group depends on the root will be shown as unresolved, never forced into a group.",
          "The revised hierarchical assignments and the filter back to the network follow."]
    stages = [("1  Broad merge", S1, False), ("2  Multilayer network", S2, False), ("3  Evidence-based selection", S3, False),
              ("4  Phylogenetic assignment (trees)", S4, len(notf) > 0), ("5  Filter back (revised HOGs)", S5, True)]
    FIGH = 11.4
    fig = plt.figure(figsize=(10, FIGH)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 10); ax.set_ylim(0, FIGH); ax.axis("off")
    fam = FAMNAME[F]
    ax.text(0.2, FIGH - 0.15, f"{fam}: from orthogroups to HOGs, the five steps with their numbers", fontsize=13, weight="bold", va="top")
    ax.text(0.2, FIGH - 0.5, "Orthogroups are starting evidence, not fixed boundaries. Network membership is not tree eligibility.\n"
            "Every number is read from the analysis tables (source data file). Dashed box = step not finished.", fontsize=11, va="top", linespacing=1.3)
    y = FIGH - 1.35; bh = 1.72; gap = 0.33
    for i, (nm, lines, pend) in enumerate(stages):
        y0 = y - bh
        ax.add_patch(FancyBboxPatch((0.25, y0), 9.5, bh, boxstyle="round,pad=0.02,rounding_size=0.08", fc="#F4F4F4" if not pend else "white",
                                    ec="#333333", lw=1.0, ls="-" if not pend else "--"))
        ax.text(0.45, y - 0.12, nm + ("  (pending)" if pend else ""), fontsize=12, weight="bold", va="top")
        for j, l in enumerate(lines):
            ax.text(0.45, y - 0.46 - j * 0.32, l, fontsize=11, va="top")
        if i < len(stages) - 1:
            ax.add_patch(FancyArrowPatch((5.0, y0 - 0.02), (5.0, y0 - gap + 0.02), arrowstyle="-|>", mutation_scale=14, lw=1.2, color="#333333"))
        y = y0 - gap
    return fig, pd.DataFrame(rows), dict(jobs=len(s2f), finished=len(fin), not_finished=notf.job.tolist())

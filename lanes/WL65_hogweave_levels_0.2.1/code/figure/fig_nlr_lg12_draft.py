"""DRAFT Extended Data figure of the NLR LG12 row (phase 7 of the NLR follow-up, 2026-12-07). CHECK run: not for the manuscript.
    python -B -X utf8 fig_nlr_lg12_draft.py <RESULTS_followup folder> <levels_per_copy table (0.2.1)> <out folder> [dpi]
Every drawn value is read from the phase 1-6 tables at render time; a ledger row is written for every printed number.
Nothing is drawn as resolved: residual, unresolved, 'not assessed' and 'tree pending' are their own states.
One panel = one draw function (left, top, width, height in inches); main() places them."""
import collections, os, statistics, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "followup"))
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
from matplotlib.patches import Rectangle
from matplotlib.colors import Normalize
import p1_tree_evidence as P1

matplotlib.rcParams.update({"font.family": "Arial", "font.size": 6, "pdf.fonttype": 42, "svg.fonttype": "none", "hatch.linewidth": 0.3, "axes.linewidth": 0.5,
                            "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold",
                            "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2, "ytick.major.size": 2})
FID = "CHECK_DRAFT_EDF_NLR_LG12_2026-12-08"
W, H = 7.2, 10.36
GAR, MAC = "#2f7fc1", "#d9482f"
INK, GREY = "#000000", "#5b6770"
C_STABLE, C_UNRES, C_NOTREE, C_NA = "#2a9d8f", "#111111", "#9aa5ad", "#e9edf0"
C_RESID = ["#e8a33a", "#c06a14", "#f6d79b", "#7d4e12"]
C_OG = ["#7b5ea7", "#e08bb5", "#8c9a3a", "#56b4c9", "#1f3a5f", "#c5d86d"]
C_YES = "#3d4f5c"
SP = {"Gar": r"$\it{C.\ gariepinus}$", "Mac": r"$\it{C.\ macrocephalus}$"}
CM_ID, CM_COV, CM_CO = plt.get_cmap("viridis"), plt.get_cmap("cividis"), plt.get_cmap("magma_r")
N_ID, N_01 = Normalize(0.3, 1.0), Normalize(0.0, 1.0)
LEDGER, SRC = [], collections.OrderedDict()


def led(panel, item, value, source, rule=""):
    LEDGER.append(dict(panel=panel, item=item, value=value, source_file=source, column_or_rule=rule)); return value


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


class Data:
    def __init__(s, R, levp):
        s.R, s.levp = R, levp
        f = lambda *a: os.path.join(R, *a)
        s.f_p1, s.f_sum = f("P1", "P1_LG12_per_record_causes_2026-12-07.tsv"), f("P1", "P1_LG12_cause_summary_2026-12-07.tsv")
        s.f_dom, s.f_aln = f("P5", "P5_domains_per_copy_2026-12-07.tsv"), f("P5", "P5_domain_alignment_unscanned_proteins_2026-12-07.tsv")
        s.f_str, s.f_strip, s.f_dpair = f("P5", "P5b_gene_structure_per_copy_2026-12-07.tsv"), f("P5", "P5_domain_identity_strip_LG12_2026-12-07.tsv"), f("P5", "P5_domain_identity_pairs_LG12_2026-12-07.tsv")
        s.f_dsum = f("P5", "P5_domain_identity_summary_2026-12-07.tsv")
        s.f_co, s.f_dir, s.f_hog = f("P3", "P3_coassignment_pairs_LG12_2026-12-07.tsv"), f("P3", "P3_direct_alignment_pairs_LG12_2026-12-07.tsv"), f("P4", "P4_HOG_layers_per_copy_2026-12-07.tsv")
        p1 = P1.rd(s.f_p1)
        s.rec = sorted(p1, key=lambda r: (r["hap"], int(r["start"]))); s.ids = [r["copy_id"] for r in s.rec]; idset = set(s.ids)
        assert len(s.ids) == len(idset)
        s.n = {h: sum(1 for r in s.rec if r["hap"] == h) for h in ("Gar", "Mac")}
        pick = lambda p: {r["copy_id"]: r for r in P1.rd(p) if r["copy_id"] in idset}
        s.dom, s.stru, s.hog, s.strip = pick(s.f_dom), pick(s.f_str), pick(s.f_hog), pick(s.f_strip)
        s.aln = {(r["copy_id"], r["domain_class"]): r["state"] for r in P1.rd(s.f_aln) if r["copy_id"] in idset}
        assert set(s.dom) == idset and set(s.stru) == idset and set(s.hog) == idset
        s.short = {}
        for r in s.rec:
            g = r["gene_id"]; assert g.startswith("LOC"), g
            b, _, suf = g[3:].partition("_"); s.short[r["copy_id"]] = b[-5:] + ("_" + suf if suf else "")
        for h in ("Gar", "Mac"):
            x = [s.short[r["copy_id"]] for r in s.rec if r["hap"] == h]; assert len(x) == len(set(x)), "short ids collide"
        # tree state per record
        res = collections.Counter(r["tree_group_any_node"] for r in s.rec if r["state_class"].startswith("residual group"))
        s.res_rank = {g: i for i, (g, _) in enumerate(sorted(res.items(), key=lambda kv: (-kv[1], kv[0])))}; s.res_n = res
        assert len(res) <= len(C_RESID)
        s.summ = P1.rd(s.f_sum); s.lev = P1.rd(levp)

    def tree_state(s, r):
        c = r["state_class"]
        if c.startswith("root-stable"):
            return "stable"
        if c.startswith("residual group"):
            return "residual%d" % s.res_rank[r["tree_group_any_node"]]
        if c.startswith("unresolved"):
            return "unresolved"
        if c.startswith("not assessed: not a tree input"):
            return "not_input"
        if c.startswith("not assessed: no tree"):
            return "no_tree"
        raise ValueError(c)


STATE_FACE = {"stable": C_STABLE, "unresolved": C_UNRES, "no_tree": C_NOTREE, "not_input": C_NA, "pending": "#ffffff", **{"residual%d" % i: c for i, c in enumerate(C_RESID)}}
STATE_HATCH = {"not_input": "//////", "pending": "......"}


def cell(ax, x, y, w=1.0, h=1.0, face="#ffffff", hatch=None, edge="#b9c2c8", lw=0.25):
    ax.add_patch(Rectangle((x, y), w, h, facecolor=face, edgecolor="#7d8890" if hatch else edge, hatch=hatch, linewidth=lw))


def axin(fig, l, t, w, h):
    return fig.add_axes([l / W, 1 - (t + h) / H, w / W, h / H])


def ftext(fig, x, y, s, **kw):
    kw.setdefault("va", "top"); kw.setdefault("ha", "left"); kw.setdefault("color", INK)
    return fig.text(x / W, 1 - y / H, s, **kw)


def banner(fig, y, n, s):
    ftext(fig, 0.1, y, f"{n}   {s}", fontsize=7.5, fontweight="bold")
    fig.add_artist(matplotlib.lines.Line2D([0.1 / W, 1 - 0.1 / W], [1 - (y + 0.155) / H] * 2, color=INK, linewidth=0.5))


def title(fig, x, y, letter, t, sub):
    ftext(fig, x, y, letter, fontsize=8, fontweight="bold"); ftext(fig, x + 0.17, y + 0.01, t, fontsize=7, fontweight="bold")
    ftext(fig, x + 0.17, y + 0.135, sub, fontsize=5.6, color=GREY, linespacing=1.15)


# ------------------------------------------------------------------------------------------------ panel A
def panel_A(fig, D, l, t, w, h):
    title(fig, 0.1, t, "A", "Gene records of the NLR row on LG12", f"one box per gene record ({len(D.rec)}) at its position; both haplotypes on one scale; colour = tree group at the Gar-Mac ancestor (key under panel B)")
    span = {}
    for hap in ("Gar", "Mac"):
        rr = [r for r in D.rec if r["hap"] == hap]; span[hap] = (min(int(r["start"]) for r in rr) / 1e6, max(int(r["end"]) for r in rr) / 1e6)
    gapw = 0.42; tot = sum(b - a for a, b in span.values()); sc = (w - gapw) / (tot * 1.02); x = l
    for hap in ("Gar", "Mac"):
        a, b = span[hap]; pad = (b - a) * 0.01; wd = (b - a) * 1.02 * sc; rr = [r for r in D.rec if r["hap"] == hap]; minw = 0.012 / sc
        ax = axin(fig, x, t + 0.50, wd, h - 0.50 - 0.38)
        for r in rr:
            st = D.tree_state(r); x0, x1 = int(r["start"]) / 1e6, int(r["end"]) / 1e6
            ax.add_patch(Rectangle((x0, 0.06), max(x1 - x0, minw), 0.88, facecolor=STATE_FACE[st], hatch=STATE_HATCH.get(st), edgecolor="#4d5960" if st in STATE_HATCH else "white", linewidth=0.2))
        ax.set_xlim(a - pad, b + pad); ax.set_ylim(0, 1); ax.set_yticks([])
        for sp in ("top", "right", "left"):
            ax.spines[sp].set_visible(False)
        ax.xaxis.set_major_locator(matplotlib.ticker.MultipleLocator(0.5)); ax.tick_params(axis="x", labelsize=5.6, pad=1); ax.set_xlabel(f"position on LG12, {hap} haplotype (Mb)", fontsize=5.8, labelpad=1)
        n = led("A", f"records on the row, {hap}", len(rr), D.f_p1, "rows with hap")
        led("A", f"row span start, {hap} (Mb)", round(a, 3), D.f_p1, "min start"); led("A", f"row span end, {hap} (Mb)", round(b, 3), D.f_p1, "max end")
        led("A", f"row span length, {hap} (Mb)", round(b - a, 2), D.f_p1, "max end - min start")
        ftext(fig, x, t + 0.335, f"{SP[hap]} haplotype ({hap}) · {n} records · {b - a:.2f} Mb", fontsize=5.8)
        x += wd + gapw


# ------------------------------------------------------------------------------------------------ panel B
def panel_B(fig, D, l, t, w, h_rows):
    """classification, domain, structure and identity strips; returns the y (inches) of the bottom of the record labels"""
    title(fig, 0.1, t, "B", "One column per gene record, in genomic order",
          "rows = separate layers (never merged); scan = domain scan; alignment = a different method, only for proteins left out of the scan; identity = to the nearest record of the other haplotype")
    gap = 1.3; ng, nm = D.n["Gar"], D.n["Mac"]; xs = {c: i + (gap if i >= ng else 0) for i, c in enumerate(D.ids)}; ncol = ng + nm + gap
    og_rank = [k for k, _ in collections.Counter(r["OG"] for r in D.rec if r["OG"].startswith("OG")).most_common()]
    assert len(og_rank) <= len(C_OG)
    og_of = {r["copy_id"]: r["OG"] for r in D.rec}
    # the three layers coincide on this row only if the mapping is one to one: checked here, stated in the key from the data
    m17, m7 = collections.defaultdict(set), collections.defaultdict(set)
    for c in D.ids:
        if og_of[c].startswith("OG"):
            m17[og_of[c]].add(D.hog[c]["reconstructed_17sp_HOG_N8"]); m7[og_of[c]].add(D.hog[c]["original_7sp_HOG_N2"])
    D.one_to_one = all(len(v) == 1 for v in m17.values()) and all(len(v) == 1 for v in m7.values()) and len({next(iter(v)) for v in m17.values()}) == len(m17) and len({next(iter(v)) for v in m7.values()}) == len(m7)
    D.og_rank, D.m17, D.m7 = og_rank, m17, m7
    h17 = {next(iter(v)): k for k, v in m17.items()} if D.one_to_one else {}; h7 = {next(iter(v)): k for k, v in m7.items()} if D.one_to_one else {}
    assert D.one_to_one, "orthogroup / HOG layers are not one to one on the row: the key of panel B must be redrawn"

    def og_cell(v, lut):
        k = lut.get(v)
        return (C_OG[og_rank.index(k)], None) if k else (C_NA, "//////")

    def yn(v):
        return (C_YES, None) if v == "yes" else ("#ffffff", None) if v in ("no row", "no") else (C_NA, "//////")

    def aln(c, cl):
        v = D.aln.get((c, cl))
        if v is None:
            return ("#ffffff", None, "na")
        return (C_YES, None, "") if v.startswith("segment found") else ("#ffffff", None, "") if v.startswith("no segment") else (C_NA, "//////", "")

    def cont(c, key, cmap, norm):
        r = D.strip.get(c)
        if r is None:
            return (C_NA, "//////")
        v = fnum(r[key]); return (cmap(norm(v)), None) if v is not None else ("#ffffff", None)
    rows = [
        ("orthogroup (17-species run)", "cat", lambda c: og_cell(og_of[c], {k: k for k in og_rank})),
        ("reconstructed 17-species HOG", "cat", lambda c: og_cell(D.hog[c]["reconstructed_17sp_HOG_N8"], h17)),
        ("original 7-species HOG", "cat", lambda c: og_cell(D.hog[c]["original_7sp_HOG_N2"], h7)),
        ("tree group, Gar-Mac ancestor", "cat", None),
        ("supported Gar-Mac sister pair", "cat", None),
        None,
        ("NACHT row (scan)", "cat", lambda c: yn(D.dom[c]["NACHT__any_member_database"])),
        ("FISNA row (scan)", "cat", lambda c: yn(D.dom[c]["FISNA__any_member_database"])),
        ("LRR row (scan)", "cat", lambda c: yn(D.dom[c]["LRR__any_member_database"])),
        ("NACHT segment (alignment)", "aln", "NACHT"),
        ("LRR segment (alignment)", "aln", "LRR"),
        None,
        ("coding exons (bar, 1 to %d)", "exon", None),
        None,
        ("NACHT identity", "cat", lambda c: cont(c, "NACHT__identity", CM_ID, N_ID)),
        ("NBD-region identity", "cat", lambda c: cont(c, "NBD_region__identity", CM_ID, N_ID)),
        ("FISNA identity", "cat", lambda c: cont(c, "FISNA__identity", CM_ID, N_ID)),
        ("LRR identity, local", "cat", lambda c: cont(c, "LRR__identity", CM_ID, N_ID)),
        ("LRR identity, end-to-end", "cat", lambda c: cont(c, "LRR__global_identity", CM_ID, N_ID)),
        ("LRR coverage, local", "cat", lambda c: cont(c, "LRR__lower_segment_coverage", CM_COV, N_01)),
    ]
    units = sum(0.35 if r is None else 2.0 if r[1] == "exon" else 1.0 for r in rows); u = h_rows / units
    top = t + 0.33 + 0.15
    ax = axin(fig, l, top, w, h_rows); ax.set_xlim(0, ncol); ax.set_ylim(units, 0); ax.axis("off")
    # haplotype headers
    for hap, x0, n, col in (("Gar", 0, ng, GAR), ("Mac", ng + gap, nm, MAC)):
        ax.add_patch(Rectangle((x0, -0.42), n, 0.28, facecolor=col, edgecolor="none", clip_on=False))
        ax.text(x0 + n / 2, -0.55, f"{SP[hap]} haplotype ({hap}) · {n} records", ha="center", va="bottom", fontsize=5.8, clip_on=False)
    mx_exon = max(int(D.stru[c]["n_coding_exons"]) for c in D.ids if D.stru[c]["n_coding_exons"].isdigit())
    y = 0.0; srcrows = {c: collections.OrderedDict(copy_id=c, label_in_the_figure=D.short[c], hap=c[:3], start=r["start"], end=r["end"]) for c, r in zip(D.ids, D.rec)}
    for r in rows:
        if r is None:
            y += 0.35; continue
        name, kind, fn = r; hh = 2.0 if kind == "exon" else 1.0
        ax.text(-0.6, y + hh / 2, name % mx_exon if kind == "exon" else name, ha="right", va="center", fontsize=5.6, clip_on=False)
        for c, rec in zip(D.ids, D.rec):
            x = xs[c]
            if name.startswith("tree group"):
                st = D.tree_state(rec); cell(ax, x, y, face=STATE_FACE[st], hatch=STATE_HATCH.get(st)); srcrows[c][name] = rec["state_class"] + " | " + rec["tree_group_any_node"]
            elif name.startswith("supported"):
                v = rec["root_independent__sister_pair_supported"]; cell(ax, x, y, face=C_YES if v == "yes" else "#ffffff")
                if v == "no":
                    ax.plot([x + 0.5], [y + 0.5], marker="o", ms=1.6, color=C_YES, mew=0)
                srcrows[c][name] = {"yes": "pair, supported", "no": "pair, below the support rule", "no pair": "no pair"}[v]
            elif kind == "aln":
                f_, h_, na = aln(c, fn); cell(ax, x, y, face=f_, hatch=h_)
                if na:
                    ax.plot([x + 0.5], [y + 0.5], marker="_", ms=2.2, color="#9aa5ad", mew=0.4)
                srcrows[c][name] = D.aln.get((c, fn), "not applicable: scanned protein")
            elif kind == "exon":
                v = D.stru[c]["n_coding_exons"]
                if v.isdigit():
                    bh = hh * int(v) / mx_exon; ax.add_patch(Rectangle((x + 0.12, y + hh - bh), 0.76, bh, facecolor=GAR if c.startswith("Gar") else MAC, edgecolor="none"))
                else:
                    cell(ax, x, y, h=hh, face=C_NA, hatch="//////")
                srcrows[c]["coding exons"] = v
            else:
                f_, h_ = fn(c); cell(ax, x, y, face=f_, hatch=h_)
        if kind == "exon":
            for x0, n in ((0, ng), (ng + gap, nm)):
                ax.plot([x0, x0 + n], [y + hh, y + hh], color=INK, lw=0.4)
        y += hh
    led("B", "largest number of coding exons (bar scale)", mx_exon, D.f_str, "max n_coding_exons on the row")
    for c in D.ids:
        ax.text(xs[c] + 0.5, units + 0.25, D.short[c], rotation=90, ha="center", va="top", fontsize=5.5, clip_on=False)
        s_ = srcrows[c]; d = D.dom[c]; st = D.strip.get(c, {})
        s_.update(orthogroup=og_of[c], reconstructed_17_species_HOG=D.hog[c]["reconstructed_17sp_HOG_N8"], original_7_species_HOG=D.hog[c]["original_7sp_HOG_N2"],
                  NACHT_row=d["NACHT__any_member_database"], FISNA_row=d["FISNA__any_member_database"], LRR_row=d["LRR__any_member_database"],
                  nearest_record_of_the_other_haplotype=st.get("other_haplotype_record_with_the_highest_NBD_region_score", "not assessed: no scanned protein"),
                  **{k: st.get(k, "not assessed: no scanned protein") for k in ("NACHT__identity", "NBD_region__identity", "FISNA__identity", "LRR__identity", "LRR__global_identity", "LRR__lower_segment_coverage")})
    SRC["B_records"] = list(srcrows.values())
    return top + h_rows + 0.42, u


def key_block(fig, D, t):
    """one key for panels A and B (FR058): swatches with counts, and the two colour scales of the identity rows"""
    cnt = collections.Counter(D.tree_state(r) for r in D.rec); src = D.f_p1
    ogc = collections.Counter(r["OG"] for r in D.rec if r["OG"].startswith("OG")); nog_na = sum(1 for r in D.rec if not r["OG"].startswith("OG"))
    dom = lambda k, v: sum(1 for c in D.ids if D.dom[c][k] == v)
    cols = [
        ("Tree group at the Gar-Mac ancestor (A, B)", [(STATE_FACE["stable"], None, f"root-stable group ({led('B key', 'root-stable tree group', cnt['stable'], src, 'state_class')})")] +
         [(C_RESID[i], None, f"residual group {i + 1} ({led('B key', f'residual group {i + 1} ({g})', n, src, 'tree_group_any_node')})") for g, i in sorted(D.res_rank.items(), key=lambda kv: kv[1]) for n in [D.res_n[g]]] +
         [(C_UNRES, None, f"unresolved: no group ({led('B key', 'unresolved', cnt['unresolved'], src, 'state_class')})"), (C_NOTREE, None, f"no tree for its subset ({led('B key', 'no tree for its subset', cnt['no_tree'], src, 'state_class')})"),
          (C_NA, "//////", f"not a tree input ({led('B key', 'not a tree input', cnt['not_input'], src, 'state_class')})")]),
        ("Orthogroup = reconstructed HOG = 7-species HOG", [(C_OG[i], None, f"{k} ({led('B key', 'records in ' + k, ogc[k], src, 'OG')})") for i, k in enumerate(D.og_rank)] +
         [(C_NA, "//////", f"not assessed ({led('B key', 'records without an orthogroup', nog_na, src, 'OG')})")]),
        ("Domain rows, segments, sister pair", [(C_YES, None, "found: row, segment or supported pair"), ("#ffffff", None, "not found in the table"), (C_NA, "//////", "not assessed"),
                                               ("dot", None, "sister pair below the support rule"), ("dash", None, "not applicable: protein was scanned"),
                                               ("label", None, "record label = last five digits"), ("label2", None, "of the gene id (+ placement suffix)")]),
    ]
    x = 0.1; widths = (1.62, 2.02, 1.82)
    for (head, items), wd in zip(cols, widths):
        ftext(fig, x, t, head, fontsize=5.8, fontweight="bold")
        for i, (face, hatch, lab) in enumerate(items):
            yy = t + 0.14 + i * 0.1
            ax = axin(fig, x, yy, 0.12, 0.08); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
            if face.startswith("label"):
                ax.remove(); ftext(fig, x, yy - 0.005, lab, fontsize=5.6); continue
            if face == "dot":
                cell(ax, 0, 0); ax.plot([0.5], [0.5], marker="o", ms=1.6, color=C_YES, mew=0)
            elif face == "dash":
                cell(ax, 0, 0); ax.plot([0.5], [0.5], marker="_", ms=2.2, color="#9aa5ad", mew=0.4)
            else:
                cell(ax, 0, 0, face=face, hatch=hatch)
            ftext(fig, x + 0.16, yy - 0.005, lab, fontsize=5.6)
        x += wd
    ftext(fig, x, t, "Identity and coverage rows (B)", fontsize=5.8, fontweight="bold")
    for i, (cm, nm, lab) in enumerate(((CM_ID, N_ID, "identity of the domain segment (0.3 to 1)"), (CM_COV, N_01, "LRR coverage: share of the segment\nin the local alignment (0 to 1)"))):
        cax = axin(fig, x + 0.05, t + 0.17 + i * 0.36, 1.5, 0.07); cb = matplotlib.colorbar.ColorbarBase(cax, cmap=cm, norm=nm, orientation="horizontal")
        cb.outline.set_linewidth(0.3); cb.ax.tick_params(labelsize=5.5, pad=1, length=1.5); cb.set_label(lab, fontsize=5.6, labelpad=1)
    led("B key", "layers one to one on the row (orthogroup, reconstructed HOG, 7-species HOG)", "yes" if D.one_to_one else "no", D.f_hog, "one value of each HOG layer per orthogroup and the reverse")
    for k_, v in (("NACHT__any_member_database", "yes"), ("NACHT__any_member_database", "no row"), ("NACHT__any_member_database", "not assessed")):
        led("B", f"records with {k_} = {v}", dom(k_, v), D.f_dom, k_)


# ------------------------------------------------------------------------------------------------ panels C-E
def matrices(fig, D, t, size):
    co = {frozenset((r["copy_a"], r["copy_b"])): r for r in P1.rd(D.f_co)}; di = {frozenset((r["copy_a"], r["copy_b"])): r for r in P1.rd(D.f_dir)}
    dp = collections.defaultdict(dict)
    for r in P1.rd(D.f_dpair):
        if r["state"] == "assessed":
            dp[r["domain_class"]][frozenset((r["copy_a"], r["copy_b"]))] = r
    D.dpairs = dp
    nodes = {c for k in co for c in k}; ids = [c for c in D.ids if c in nodes]; n = len(ids); ng = sum(1 for c in ids if c.startswith("Gar"))
    led("C", "records with a protein in the similarity network (rows of each matrix)", n, D.f_co, "distinct copy ids"); led("C", "of these, Gar", ng, D.f_co); led("C", "of these, Mac", n - ng, D.f_co)
    D.n_matrix, D.ng_matrix = n, ng
    get = lambda tab, col, f=float: (lambda a, b: (f(tab[frozenset((a, b))][col]) if frozenset((a, b)) in tab else np.nan))
    cov = lambda a, b: min(float(di[frozenset((a, b))]["coverage_a"]), float(di[frozenset((a, b))]["coverage_b"])) if frozenset((a, b)) in di else np.nan
    spec = [
        ("C", "Shared community and full-protein identity", f"{n} records with a protein, in the order of panel B;\nlocal = over locally aligned columns",
         ("shared-community share", get(co, "co_assignment_share"), CM_CO, N_01), ("protein identity, local", get(di, "identity_over_aligned_columns"), CM_ID, N_ID)),
        ("D", "Alignment coverage and NACHT identity", "coverage = lower of the two proteins; grey = not\nassessable (no NACHT row, or protein not scanned)",
         ("protein coverage", cov, CM_COV, N_01), ("NACHT identity, local", get(dp["NACHT"], "identity_over_aligned_columns"), CM_ID, N_ID)),
        ("E", "LRR identity, two alignment readings", "end-to-end = whole segments aligned; grey = not\nassessable (no LRR row, or protein not scanned)",
         ("LRR identity, local", get(dp["LRR"], "identity_over_aligned_columns"), CM_ID, N_ID), ("LRR identity, end-to-end", get(dp["LRR"], "global_identity_over_all_columns_of_the_end_to_end_alignment"), CM_ID, N_ID)),
    ]
    pitch = (W - 0.2 - 0.14) / 3; long = []
    for k, (letter, ttl, sub, up, lo) in enumerate(spec):
        x0 = 0.1 + k * pitch; title(fig, x0, t, letter, ttl, sub)
        ax = axin(fig, x0 + 0.14, t + 0.42, size, size)
        U = np.full((n, n), np.nan); Lm = np.full((n, n), np.nan)
        for i, a in enumerate(ids):
            for j, b in enumerate(ids):
                if j > i:
                    U[i, j] = up[1](a, b)
                elif j < i:
                    Lm[i, j] = lo[1](a, b)
                if i != j:
                    long.append(dict(panel=letter, triangle="above the diagonal" if j > i else "below the diagonal", quantity=(up if j > i else lo)[0], record_row=a, record_column=b,
                                     value=(U if j > i else Lm)[i, j] if not np.isnan((U if j > i else Lm)[i, j]) else "not assessable"))
        ax.add_patch(Rectangle((0, 0), n, n, facecolor="#cfd6db", edgecolor="none", zorder=0))
        iu = np.triu_indices(n, 1); il = np.tril_indices(n, -1)
        for M, (lab, _, cm, nm), idx in ((U, up, iu), (Lm, lo, il)):
            ax.imshow(np.ma.masked_invalid(M), cmap=cm, norm=nm, interpolation="nearest", aspect="equal", extent=(0, n, n, 0), zorder=1)
            v = M[idx]; v = v[~np.isnan(v)]
            led(letter, f"pairs drawn: {lab}", int(v.size), {"C": D.f_co if M is U else D.f_dir, "D": D.f_dir if M is U else D.f_dpair, "E": D.f_dpair}[letter], "assessed pairs")
        ax.add_patch(Rectangle((0, 0), n, n, fill=False, edgecolor=INK, linewidth=0.4)); ax.fill([0, 1, n, n, n - 1, 0], [0, 0, n - 1, n, n, 1], color="#cfd6db", zorder=2, lw=0)
        ax.plot([ng, ng], [0, n], color="white", lw=0.6); ax.plot([0, n], [ng, ng], color="white", lw=0.6)
        ax.set_xlim(-4.2, n); ax.set_ylim(n, -4.2); ax.axis("off")
        for a, b, col, lab in ((0, ng, GAR, "Gar"), (ng, n, MAC, "Mac")):
            ax.add_patch(Rectangle((a, -4.0), b - a, 3.4, facecolor=col, edgecolor="none")); ax.add_patch(Rectangle((-4.0, a), 3.4, b - a, facecolor=col, edgecolor="none"))
            ax.text((a + b) / 2, -2.4, lab, ha="center", va="center", fontsize=5.5, color="white", fontweight="bold")
            ax.text(-2.4, (a + b) / 2, lab, ha="center", va="center", fontsize=5.5, color="white", fontweight="bold", rotation=90)
        for i, (where, (lab, _, cm, nm)) in enumerate((("below diagonal", lo), ("above diagonal", up))):
            cw = (size - 0.16) / 2 - 0.08; cax = axin(fig, x0 + 0.14 + 0.16 + i * (cw + 0.16), t + 0.42 + size + 0.06, cw, 0.06)
            cb = matplotlib.colorbar.ColorbarBase(cax, cmap=cm, norm=nm, orientation="horizontal"); cb.outline.set_linewidth(0.3); cb.ax.tick_params(labelsize=5.5, pad=1, length=1.5)
            cb.set_ticks([nm.vmin, (nm.vmin + nm.vmax) / 2, nm.vmax]); cb.set_label(f"{where}:\n{lab}", fontsize=5.5, labelpad=1)
    SRC["C_D_E_pairs"] = long
    # medians of the co-assignment share, by pair class (printed in the caption)
    og = {r["copy_id"]: r["OG"] for r in D.rec}; cls = collections.defaultdict(list)
    for k, r in co.items():
        a, b = sorted(k); x = {og[a], og[b]}
        cls["OG0000412 x OG0000177" if x == set(P1.PAIR) else "within OG0000412" if x == {P1.PAIR[0]} else "within OG0000177" if x == {P1.PAIR[1]} else "other pairs"].append(float(r["co_assignment_share"]))
    D.co_med = {k: (len(v), round(statistics.median(v), 3)) for k, v in cls.items()}
    for k, (n_, m_) in D.co_med.items():
        led("C (caption)", f"co-assignment share, {k}: pairs", n_, D.f_co); led("C (caption)", f"co-assignment share, {k}: median", m_, D.f_co, "median of co_assignment_share")
    return t + 0.42 + size + 0.06 + 0.44


# ------------------------------------------------------------------------------------------------ panel F
def panel_F(fig, D, l, t, w, h):
    title(fig, 0.1, t, "F", "Domain identity within and between haplotypes", "violin = all record pairs with the domain row in both\nproteins; line and number = median")
    ax = axin(fig, l, t + 0.50, w, h - 0.50 - 0.3)
    groups = [("NACHT", "identity_over_aligned_columns", "NACHT\nlocal"), ("NBD_region", "identity_over_aligned_columns", "NBD region\nlocal"), ("FISNA", "identity_over_aligned_columns", "FISNA\nlocal"),
              ("LRR", "identity_over_aligned_columns", "LRR\nlocal"), ("LRR", "global_identity_over_all_columns_of_the_end_to_end_alignment", "LRR\nend-to-end")]
    hap = {r["copy_id"]: r["hap"] for r in D.rec}; pcs = (("Gar x Gar", GAR), ("Mac x Mac", MAC), ("Gar x Mac", "#6b6b6b"))
    summ = {(r["domain_class"], r["pair_class"]): r for r in P1.rd(D.f_dsum)}; rows = []
    for gi, (cl, col, lab) in enumerate(groups):
        for pi, (pc, colr) in enumerate(pcs):
            v = [float(r[col]) for k, r in D.dpairs[cl].items() for a, b in [sorted(k)] if (hap[a] + " x " + hap[b] if hap[a] == hap[b] else "Gar x Mac") == pc]
            x = gi * 4 + pi; med = statistics.median(v)
            ref = summ[(cl, pc)]["identity_median" if col == "identity_over_aligned_columns" else "global_identity_median"]
            assert abs(round(med, 4) - float(ref)) < 1e-4, (cl, pc, med, ref)
            vp = ax.violinplot([v], positions=[x], widths=0.86, showextrema=False)
            for b_ in vp["bodies"]:
                b_.set_facecolor(colr); b_.set_alpha(0.45); b_.set_edgecolor(colr); b_.set_linewidth(0.4)
            ax.plot([x - 0.3, x + 0.3], [med, med], color=INK, lw=0.7)
            ax.text(x, 1.012, f"{med:.2f}", ha="center", va="bottom", fontsize=5.5, color=INK, rotation=90)
            led("F", f"median identity, {lab.replace(chr(10), ' ')}, {pc}", round(med, 4), D.f_dpair, col); led("F", f"pairs, {lab.replace(chr(10), ' ')}, {pc}", len(v), D.f_dpair, "assessed pairs")
            rows.append(dict(domain_class=cl, reading=lab.replace("\n", " "), pair_class=pc, n_pairs=len(v), median=round(med, 4), minimum=min(v), maximum=max(v)))
    ax.set_xticks([gi * 4 + 1 for gi in range(len(groups))]); ax.set_xticklabels([g[2] for g in groups], fontsize=5.8)
    ax.set_xlim(-0.8, len(groups) * 4 - 1.2); ax.set_ylim(0, 1.14); ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0]); ax.tick_params(axis="y", labelsize=5.6, pad=1); ax.tick_params(axis="x", length=0, pad=2)
    ax.set_ylabel("identity of the domain segment (0 to 1)", fontsize=5.8, labelpad=2)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    hs = [Rectangle((0, 0), 1, 1, facecolor=c, alpha=0.45, edgecolor=c, linewidth=0.4) for _, c in pcs]
    ax.legend(hs, ["both records Gar", "both records Mac", "one Gar, one Mac"], title="pairs of records", fontsize=5.6, title_fontsize=5.6, loc="lower left", frameon=True, framealpha=1, edgecolor="#b9c2c8",
              handlelength=1.0, handleheight=0.7, borderpad=0.35, labelspacing=0.2, borderaxespad=0.25).get_frame().set_linewidth(0.3)
    SRC["F_domain_identity"] = rows
    inside = []
    for cl, col, lab in groups:
        m = {r["pair_class"]: r["median"] for r in rows if r["domain_class"] == cl and r["reading"] == lab.replace(chr(10), " ")}
        inside.append(min(m["Gar x Gar"], m["Mac x Mac"]) <= m["Gar x Mac"] <= max(m["Gar x Gar"], m["Mac x Mac"]))
    led("F", "domain readings in which the Gar x Mac median lies between the two same-haplotype medians", f"{sum(inside)} of {len(inside)}", D.f_dpair, "medians of this panel")
    assert all(inside), "banner 2 and the caption state that the between-haplotype median lies between the two within-haplotype medians"
    D.between = "lies between (or on one of)"


# ------------------------------------------------------------------------------------------------ panels G, H
def hbar(ax, y, segs, total, hh=0.62):
    x = 0
    for n, face, hatch, txtcol in segs:
        if n:
            ax.add_patch(Rectangle((x, y - hh / 2), n, hh, facecolor=face, hatch=hatch, edgecolor="#4d5960", linewidth=0.3))
            if n / total > 0.035:
                ax.text(x + n / 2, y, str(n), ha="center", va="center", fontsize=5.6, fontweight="bold", color=txtcol,
                        bbox=dict(boxstyle="square,pad=0.08", facecolor="white", edgecolor="none") if hatch else None)
        x += n
    assert x == total, (x, total)


def keyrow(fig, x, y, items, per_row=3, colw=0.98):
    for i, (face, hatch, lab) in enumerate(items):
        xx, yy = x + (i % per_row) * colw, y + (i // per_row) * 0.105
        a = axin(fig, xx, yy, 0.12, 0.08); a.set_xlim(0, 1); a.set_ylim(0, 1); a.axis("off"); cell(a, 0, 0, face=face, hatch=hatch, edge="#4d5960")
        ftext(fig, xx + 0.15, yy - 0.005, lab, fontsize=5.5)


def panel_G(fig, D, l, t, w):
    g = {(r["table"], r["item"]): int(r["n"]) for r in D.summ if r["table"].startswith("UNEXPLAINED-30")}
    main = "UNEXPLAINED-30 (residual records; share"; strict = "UNEXPLAINED-30, strict reading (a missing"
    find = lambda tab, start: next(v for (t_, i_), v in g.items() if t_.startswith(tab) and i_.startswith(start))
    rc, ms, none = find(main, "of the records with a discriminating cause: root"), find(main, "of the records with a discriminating cause: only"), find(main, "none beyond")
    found, s_rc, s_none = find(main, "discriminating cause found"), find(strict, "root or alignment"), find(strict, "none beyond")
    tot = found + none; assert rc + ms == found and s_rc + s_none == tot
    for k, v in (("residual records", tot), ("with a root or alignment-coverage cause", rc), ("with only a missing domain assessment", ms), ("with a cause, main reading", found), ("without a cause, main reading", none), ("without a cause, strict reading", s_none)):
        led("G", k, v, D.f_sum, "rows UNEXPLAINED-30")
    p_main, p_strict = 100 * none / tot, 100 * s_none / tot; led("G", "share without a cause, main reading (%)", round(p_main, 1), D.f_sum, "n / residual records"); led("G", "share without a cause, strict reading (%)", round(p_strict, 1), D.f_sum)
    D.gate = dict(tot=tot, rc=rc, ms=ms, found=found, none=none, s_none=s_none, p_main=p_main, p_strict=p_strict)
    title(fig, l, t, "G", "Residual records unexplained", f"{tot} records in residual groups; a cause is needed\nfor 70 % or more before any is treated as resolved")
    ax = axin(fig, l + 0.05, t + 0.50, w - 0.1, 0.60); ax.set_xlim(0, tot); ax.set_ylim(2.3, -0.62)
    hbar(ax, 0, [(rc, C_YES, None, "white"), (ms, C_NA, "//////", INK), (none, "#ffffff", None, INK)], tot, hh=0.56)
    hbar(ax, 1.7, [(s_rc, C_YES, None, "white"), (s_none, "#ffffff", None, INK)], tot, hh=0.56)
    ax.text(0, -0.36, "a missing domain assessment counted as an item", ha="left", va="bottom", fontsize=5.5); ax.text(0, 1.34, "strict: a missing assessment is not a cause", ha="left", va="bottom", fontsize=5.5)
    lim = 0.7 * tot
    for yb_ in (0, 1.7):
        ax.plot([lim, lim], [yb_ - 0.4, yb_ + 0.4], color=INK, lw=0.7, ls=(0, (2, 1.5)))
    ax.set_yticks([]); ax.set_xticks([0, 10, 20, 30, lim, tot]); ax.set_xticklabels(["0", "10", "20", "30", "70 %", str(tot)]); ax.tick_params(axis="x", labelsize=5.5, pad=1); ax.set_xlabel("residual records on the row (number)", fontsize=5.6, labelpad=1)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    yk = t + 0.50 + 0.60 + 0.28
    ftext(fig, l + 0.05, yk, f"None resolved: {none} of {tot} · {p_main:.1f} % lack a cause\n(strict reading {s_none} of {tot} · {p_strict:.1f} %)", fontsize=5.8, fontweight="bold", linespacing=1.15)
    keyrow(fig, l + 0.05, yk + 0.26, [(C_YES, None, "root or alignment-coverage cause"), (C_NA, "//////", "only a missing domain assessment"), ("#ffffff", None, "no cause found")], per_row=1)
    SRC["G_gate"] = [dict(reading="missing assessment counted as an item", root_or_alignment_coverage_cause=rc, only_a_missing_domain_assessment=ms, no_cause_found=none, residual_records=tot),
                     dict(reading="strict", root_or_alignment_coverage_cause=s_rc, only_a_missing_domain_assessment="counted as no cause", no_cause_found=s_none, residual_records=tot)]


def s02_state(D):
    """(pending, copies): S02 is pending while its count-eligible copies carry assignment_state analysis_not_completed (no tree in the B4 run)."""
    rows = [r for r in D.lev if r["subset"] == "NLR_S02" and r["count_eligible"] == "yes"]
    return any(r["assignment_state"] == "analysis_not_completed" for r in rows), len(rows)


def panel_H(fig, D, l, t, w):
    pending, D.s02_n = s02_state(D); D.s02_pending = pending

    def st(r):
        if pending and r["subset"] == "NLR_S02":
            return "pending"
        return {"assigned_root_stable_group": "stable", "in_residual_group": "residual0", "unresolved_after_analysis": "unresolved", "analysis_not_completed": "no_tree", "not_in_tree": "not_input"}[r["assignment_state"]]
    order = [k for k in ("stable", "residual0", "unresolved", "pending", "no_tree", "not_input") if k != "pending" or pending]
    names = {"stable": "root-stable group", "residual0": "residual group", "unresolved": "unresolved", "pending": "not assessed (tree pending)", "no_tree": "no tree for its subset", "not_input": "not a tree input"}
    cnt = {h: collections.Counter(st(r) for r in D.lev if r["hap"] == h and r["count_eligible"] == "yes") for h in ("Gar", "Mac")}
    tot = {h: sum(cnt[h].values()) for h in cnt}; mx = max(tot.values()); D.fam = cnt; D.fam_tot = tot
    title(fig, l, t, "H", "Tree state of all family copies", f"{tot['Gar'] + tot['Mac']} family copies of the two haplotypes, genome-\nwide; the family definition is an open proposal")
    ax = axin(fig, l + 0.05, t + 0.50, w - 0.1, 0.60); ax.set_xlim(0, mx); ax.set_ylim(2.3, -0.62)
    for y, h in ((0, "Gar"), (1.7, "Mac")):
        hbar(ax, y, [(cnt[h][k], STATE_FACE[k], STATE_HATCH.get(k), "white" if k in ("stable", "unresolved") else INK) for k in order], tot[h], hh=0.56)
        ax.text(0, y - 0.36, f"{SP[h]} haplotype ({h}) · {tot[h]} copies", ha="left", va="bottom", fontsize=5.5)
        for k in order:
            led("H", f"{names[k]}, {h}", cnt[h][k], D.levp, "count-eligible copies; subset NLR_S02 = tree pending, else assignment_state" if pending else "count-eligible copies; assignment_state (B4 run with 11 trees, NLR_S02 included)")
        led("H", f"count-eligible copies, {h}", tot[h], D.levp)
    ax.set_yticks([]); ax.tick_params(axis="x", labelsize=5.5, pad=1); ax.set_xlabel("family copies (number)", fontsize=5.6, labelpad=1)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    yk = t + 0.50 + 0.60 + 0.30
    keyrow(fig, l + 0.05, yk, [(STATE_FACE[k], STATE_HATCH.get(k), names[k]) for k in order[:3]], per_row=1)
    keyrow(fig, l + 0.05 + 0.82, yk, [(STATE_FACE[k], STATE_HATCH.get(k), names[k]) for k in order[3:]], per_row=1)
    if not pending:
        led("H", "count-eligible copies of subset NLR_S02 (tree included)", D.s02_n, D.levp)
    SRC["H_family_tree_state"] = [dict(haplotype=h, **{names[k]: cnt[h][k] for k in order}, count_eligible_copies=tot[h]) for h in ("Gar", "Mac")]


# ------------------------------------------------------------------------------------------------ captions, ledger, source data
def captions(D, out):
    g = D.gate; c = D.co_med; f = D.fam; n = len(D.rec); pend = f["Gar"]["pending"] + f["Mac"]["pending"]
    cnt = collections.Counter(D.tree_state(r) for r in D.rec); resid = sum(v for k, v in cnt.items() if k.startswith("residual"))
    og = "; ".join(f"{k} = {next(iter(D.m17[k]))} = {next(iter(D.m7[k]))}" for k in D.og_rank)
    nscan = len(D.strip); nal = sum(1 for (c_, cl), v in D.aln.items() if cl == "NACHT")
    nacht = sum(1 for (c_, cl), v in D.aln.items() if cl == "NACHT" and v.startswith("segment found")); lrr = sum(1 for (c_, cl), v in D.aln.items() if cl == "LRR" and v.startswith("segment found"))
    for k, v in (("records with a scanned protein", nscan), ("records assessed by alignment only", nal), ("NACHT segment found by alignment", nacht), ("LRR segment found by alignment", lrr), ("records in residual groups", resid), ("copies with a pending tree", pend)):
        led("caption", k, v, D.f_aln if "alignment" in k else D.f_p1 if "residual" in k else D.levp if "pending" in k else D.f_strip)
    co = lambda k: f"{c[k][1]:.2f} ({c[k][0]} pairs)" if k in c else "not assessed"
    h_pend = (f'"Not assessed (tree pending)" = {pend} copies ({f["Gar"]["pending"]} Gar, {f["Mac"]["pending"]} Mac) of one phylogenetic subset whose tree is still being computed; none of them is on the LG12 row.' if pend else
              f"The gene tree of subset NLR_S02 ({D.s02_n} count-eligible copies, none on the LG12 row) is included; every phylogenetic subset with a tree is counted.")
    short = (f"## Short\n\n**Extended Data Fig. X (NLR) | NLR gene records on LG12: classification layers, domains and sequence identity. DRAFT, check run.**\n"
             f"Of {n} gene records on the row, {resid} lie in residual tree groups and {cnt['stable']} in root-stable groups. Copies of the two large orthogroups share network communities in most settings, and the median domain identity between haplotypes "
             f"{D.between} the two within-haplotype medians. {g['none']} of the {g['tot']} residual records have no cause identified, so none is treated as resolved{'; the tree of ' + str(pend) + ' family copies is pending' if pend else ''}.\n")
    long = f"""## Long

**Extended Data Fig. X (NLR) | NLR gene records on LG12 of the two haplotypes. DRAFT from a check run; numbers are provisional.**
The NLR family definition used here (two family units joined) is an open author proposal. Gar = *C. gariepinus* haplotype, Mac = *C. macrocephalus* haplotype. The same record order (genomic order, Gar then Mac) and the same record labels are used in panels B to E. Panels A and B describe the same records (nested: B details A); C to F compare their sequences (parallel readings); G and H state what remains open.

**A, Where are the records?** One box per gene record at its position on LG12 ({D.n['Gar']} Gar, {D.n['Mac']} Mac). Colour = tree group at the Gar-Mac ancestor of the species tree, as in the key under panel B.

**B, How does each record read in each layer?** One column per record; record label = last five digits of the gene id (with the placement suffix where a gene has several placements). Rows from top:
- Orthogroup of the 17-species OrthoFinder run; reconstructed 17-species HOG (a rule-based approximation of OrthoFinder HOGs, not OrthoFinder output); original 7-species OrthoFinder HOG. The three layers are separate analyses. On this row they map one to one ({og}), so one colour set serves all three.
- Tree group at the Gar-Mac ancestor: root-stable group ({cnt['stable']}); residual groups ({resid}; a residual group may hold more than one ancestral gene); unresolved, no group ({cnt['unresolved']}); no tree for its subset ({cnt['no_tree']}); not a tree input ({cnt['not_input']}).
- Supported Gar-Mac sister pair in the gene tree (SH-aLRT >= 80 and UFBoot >= 95), a reading that does not depend on the root.
- NACHT, FISNA and LRR rows of the domain scan (InterProScan 5.78-109.0, any member database) in the model protein. {nscan} records have a scanned protein; {nal} have none because every protein of the gene record was excluded from the scan input (hatched).
- For those {nal} records only, NACHT and LRR segments by alignment to the domain segments of scanned family proteins. This is a different method and is never added to the scan rows (NACHT segment found in {nacht}, LRR in {lrr}). FISNA, PYD and CARD by alignment are not assessed, because the alignment rule fails its calibration for these classes.
- Coding exons of the gene model (bar height). Splice sites and transcript evidence are not assessed here.
- Identity of each domain segment to the record of the other haplotype with the highest alignment score over the NBD region (a nearest record by similarity is not an orthologue call). Identity is given over locally aligned Smith-Waterman columns; for the LRR region the end-to-end (Needleman-Wunsch) identity and the share of the segment inside the local alignment are also shown, because the local alignment covers the LRR region in part only.
White = not found in the table (a statement about the table, not about the genome); hatched = not assessed.

**C, Do the records share network communities, and how similar are whole proteins?** {D.n_matrix} records with a protein ({D.ng_matrix} Gar, {D.n_matrix - D.ng_matrix} Mac). Above the diagonal: share of 360 community-detection runs (k-mer size 3 to 8, three edge thresholds, four resolutions, five seeds) in which the two records fall in one community. Median share: OG0000412 x OG0000177 {co('OG0000412 x OG0000177')}; within OG0000412 {co('within OG0000412')}; within OG0000177 {co('within OG0000177')}. No single partition is used as a classification. Below the diagonal: full-protein identity over locally aligned columns.

**D, Is the whole protein aligned, and how similar is the NACHT domain?** Above: the lower of the two protein coverages of the full-protein alignment. Below: NACHT identity over locally aligned columns. Grey = not assessable.

**E, How similar is the LRR region under two readings?** Above: identity over locally aligned columns. Below: identity over the end-to-end alignment of the two whole segments. Grey = not assessable.

**F, Does identity differ within and between haplotypes?** Violins of the pairwise identity of each domain segment, for pairs of two Gar records, two Mac records, and one of each; line and number = median. The between-haplotype median {D.between} the two within-haplotype medians; no test of equality was made.

**G, Can the residual records be explained?** {g['tot']} records in residual groups. A discriminating cause was found for {g['found']} ({g['rc']} root or alignment coverage; {g['ms']} only a missing domain assessment, which is not a mechanism). {g['none']} · {g['p_main']:.1f} % have none; under the strict reading {g['s_none']} · {g['p_strict']:.1f} %. Both are above the 30 % limit, so no residual record is treated as resolved.

**H, What is the tree state of the whole family?** Family copies counted genome-wide ({D.fam_tot['Gar']} Gar, {D.fam_tot['Mac']} Mac). {h_pend}

No gain or loss of a gene is inferred anywhere in this figure. Data: hogweave 0.2.1 check run on the 17-species panel; IQ-TREE 2.4.0; parasail 1.3.4 (BLOSUM62, gap open 11, extend 1). Source tables and one row per printed number: `{FID}_ledger.tsv`, `{FID}_source_data.xlsx`.
"""
    open(os.path.join(out, FID + "_CAPTION.md"), "w", encoding="utf-8", newline="\n").write(f"# {FID}: caption\n\n" + short + "\n" + long)


def package(D, out):
    P1.wr(os.path.join(out, FID + "_ledger.tsv"), LEDGER, ["one row per number printed in the figure or its caption; values read from the source file at render time", "figure: " + FID + " (DRAFT, check run)"])
    import openpyxl
    from openpyxl.styles import Font
    wb = openpyxl.Workbook(); wb.remove(wb.active)
    for name, rows in SRC.items():
        ws = wb.create_sheet(name[:31]); cols = list(collections.OrderedDict((k, 1) for r in rows for k in r))
        ws.append(cols)
        for c in ws[1]:
            c.font = Font(name="Arial", bold=True)
        for r in rows:
            ws.append([r.get(k, "") if not isinstance(r.get(k, ""), (np.floating,)) else float(r[k]) for k in cols])
        ws.freeze_panes = "A2"
    wb.save(os.path.join(out, FID + "_source_data.xlsx"))
    src = sorted({r["source_file"] for r in LEDGER})
    open(os.path.join(out, "SOURCES.md"), "w", encoding="utf-8", newline="\n").write(
        f"# {FID}: sources\n\nDRAFT figure from a check run; not for the manuscript.\n\nScript: `E:\\_WL_NLR_HOGweave_EDF_2026-12-07\\code_0.2.1\\figure\\fig_nlr_lg12_draft.py` (2026-12-08: S02 state read from the levels table)\n\nTables read at render time:\n\n" + "\n".join(f"- `{s}`" for s in src) +
        "\n\nSampling: no sample is drawn for this figure. Every record of the LG12 row and every assessed record pair is shown.\n")


def main():
    R, levp, out = sys.argv[1:4]; dpi = int(sys.argv[4]) if len(sys.argv) > 4 else 1200; os.makedirs(out, exist_ok=True)
    D = Data(R, levp); fig = plt.figure(figsize=(W, H))
    cnt = collections.Counter(D.tree_state(r) for r in D.rec); resid = sum(v for k, v in cnt.items() if k.startswith("residual"))
    banner(fig, 0.08, 1, f"{led('banner 1', 'records in residual tree groups', resid, D.f_p1, 'state_class')} of {led('banner 1', 'records on the row', len(D.rec), D.f_p1)} LG12 records sit in residual tree groups; orthogroup and HOG layers coincide here")
    panel_A(fig, D, 0.1, 0.30, W - 0.2, 1.22)
    yb, u = panel_B(fig, D, 1.52, 1.50, W - 1.62, 1.80)
    key_block(fig, D, yb + 0.02)
    y2 = yb + 0.02 + 0.96
    banner(fig, y2, 2, "The two large orthogroups share network communities; between-haplotype identity lies inside the within-haplotype range")
    ym = matrices(fig, D, y2 + 0.22, 1.82)
    y3 = ym + 0.02
    banner(fig, y3, 3, "Assignment stays open: most residual records lack an identified cause" + (" and one gene tree is pending" if s02_state(D)[0] else ""))
    panel_F(fig, D, 0.50, y3 + 0.22, 2.55, H - (y3 + 0.22) - 0.06)
    panel_G(fig, D, 3.28, y3 + 0.22, 1.9)
    panel_H(fig, D, 5.2, y3 + 0.22, 1.9)
    captions(D, out); package(D, out)
    base = os.path.join(out, FID)
    fig.savefig(base + "_preview.png", dpi=200)
    if dpi > 200:
        fig.savefig(base + ".pdf"); fig.savefig(base + ".svg"); fig.savefig(base + ".png", dpi=dpi)
    print("written", base, "ledger rows", len(LEDGER), "y end of strips", round(yb, 2), "matrices end", round(ym, 2), "banner 3", round(y3, 2), "H", H)


if __name__ == "__main__":
    main()

"""alluvial: members in genomic order against their tree groups (lane WL121, 9 Dec 2026).

Learned from Supplementary Fig. S-R3 (round 3, 3 Nov 2026, "alluvials of orthologue groups at the divergence"), the redesign
of S-R9. One thin line per member from its rank in genomic order (outer strips, C. gariepinus left, C. macrocephalus right)
to a slot of its group (paired middle bars, one slot per copy on a scale shared by the two sides). Group colour = copy-number
state of the group: equal (teal), more copies in C. gariepinus (Gar blue), more in C. macrocephalus (Mac red), in one cluster
only (orange); members outside the trees grey, without a line. The house species colours are used: S-R3 and S-R9 drew
"more in C. gariepinus" red, which collides with FIGURE_RULES FR028 / FR029.

Input = a member table, one row per member copy: haplotype (Gar / Mac), rank (order along the cluster; or start0, ranked
here), group (tree group id; empty or a state text starting 'not ' / 'none' / 'no ' = outside the trees). The group is the
membership written by the tree step (HOGweave tree groups / HOGs); nothing is matched by gene name or identifier here.
Display decision computed here: when reverse='auto', the C. macrocephalus order is drawn reversed if the Spearman correlation
of the mean group positions is negative (the two assemblies written in opposite directions); the value is returned."""
from . import figstyle as S

NAME = "alluvial"
VERSION = "0.1.0.dev0"
EQ, ONE, OUT = S.TEAL, S.ORANGE, S.GREY_OUT
STATE_COLOUR = {"equal": EQ, "gar": S.GAR, "mac": S.MAC, "one": ONE, "notree": OUT}
STATE_KEY = {"equal": "equal copy number", "gar": "more copies in " + S.SPECIES_TEXT["Gar"], "mac": "more copies in " + S.SPECIES_TEXT["Mac"],
             "one": "group in one cluster only", "notree": "member outside the trees (no line)"}
STRIP, BARW, TICKMAX, SLOTMAX, HEAD = 0.7, 0.75, 0.55, 0.6, 12.4
LW_LINE, A_LINE = 0.35, 0.6


def _in_tree(g):
    g = (g or "").strip()
    return bool(g) and not g.lower().startswith(("not ", "none", "no ", "unresolved"))


def _rank(rows):
    """rows of one haplotype -> sorted by rank (or start0), ranks 1..n"""
    key = "rank" if rows and rows[0].get("rank", "") != "" else "start0"
    rows = sorted(rows, key=lambda r: float(r[key]))
    return [dict(r, _rank=i + 1) for i, r in enumerate(rows)]


def _spearman(x, y):
    import numpy as np
    if len(x) < 3:
        return float("nan")
    return float(np.corrcoef(_avg_ranks(x), _avg_ranks(y))[0, 1])


def _avg_ranks(v):
    """ranks 1..n with ties given their mean rank (as scipy.stats.rankdata, method 'average')"""
    order = sorted(range(len(v)), key=lambda i: v[i])
    r = [0.0] * len(v)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
            j += 1
        for k in range(i, j + 1):
            r[order[k]] = (i + j) / 2.0 + 1
        i = j + 1
    return r


def counts(members):
    """group state counts of one cluster pair: equal / gar / mac / one / notree (members) / groups"""
    ga = [r for r in members if r["haplotype"] == "Gar"]
    ma = [r for r in members if r["haplotype"] == "Mac"]
    groups = sorted({r["group"] for r in members if _in_tree(r["group"])})
    n = dict(equal=0, gar=0, mac=0, one=0)
    state = {}
    for o in groups:
        a = sum(r["group"] == o for r in ga)
        b = sum(r["group"] == o for r in ma)
        s = "one" if (a == 0 or b == 0) else "equal" if a == b else "gar" if a > b else "mac"
        n[s] += 1
        state[o] = (s, a, b)
    n["notree"] = sum(not _in_tree(r["group"]) for r in members)
    n["groups"] = len(groups)
    return n, state


def draw_alluvial(fig, left, top, width, height, members, title, header=None, letter=None, reverse="auto"):
    """one alluvial panel; top = top of the header block (5 lines), the drawing starts HEAD mm below it.
    header: dict(Gar=(chromosome, span_Mb), Mac=(...)) for the locus and span lines (from the cluster table; optional).
    Returns dict(n, pct_equal, spearman, reversed, slot_mm, shown)."""
    import numpy as np
    from matplotlib.patches import PathPatch, Rectangle
    from matplotlib.path import Path
    ga = _rank([r for r in members if r["haplotype"] == "Gar"])
    ma = _rank([r for r in members if r["haplotype"] == "Mac"])
    NG, NM = len(ga), len(ma)
    n, state = counts(members)
    ogs = sorted(state)
    pg = {o: np.mean([r["_rank"] for r in ga if r["group"] == o]) for o in ogs if any(r["group"] == o for r in ga)}
    pm = {o: np.mean([r["_rank"] for r in ma if r["group"] == o]) for o in ogs if any(r["group"] == o for r in ma)}
    both = sorted(set(pg) & set(pm))
    rho = _spearman([pg[o] for o in both], [pm[o] for o in both])
    rev = (rho < 0) if reverse == "auto" else bool(reverse)
    if rev:
        ma = [dict(r, _rank=NM + 1 - r["_rank"]) for r in ma]
        ma.sort(key=lambda r: r["_rank"])
    pos = {o: np.mean([r["_rank"] / NG for r in ga if r["group"] == o] + [r["_rank"] / NM for r in ma if r["group"] == o]) for o in ogs}
    order = sorted(ogs, key=lambda o: (pos[o], o))
    tot = sum(max(state[o][1], state[o][2]) for o in order)
    K = 0.8
    u = min(height / max(tot + K * (len(order) - 1), 1), SLOTMAX / 0.8)
    gap = K * u
    y = (height - (tot * u + gap * max(len(order) - 1, 0))) / 2
    ax = S.ax_mm(fig, left, top + HEAD, width, height)
    ax.set_xlim(0, width)
    ax.set_ylim(height, 0)
    ax.axis("off")
    if letter:
        S.letter(fig, left - 3.2, top, letter)
    cx = width / 2
    slot = {"Gar": {}, "Mac": {}}
    for o in order:
        s, a, b = state[o]
        bh = max(a, b) * u
        c = STATE_COLOUR[s]
        for n_, hp, x_ in ((a, "Gar", cx - BARW - 0.04), (b, "Mac", cx + 0.04)):
            y0 = y + (bh - n_ * u) / 2
            slot[hp][o] = [y0 + (k + 0.5) * u for k in range(n_)]
            for yc in slot[hp][o]:
                ax.add_patch(Rectangle((x_, yc - 0.4 * u), BARW, 0.8 * u, fc=c, ec="none", lw=0))
        y += bh + gap

    def curve(x0, y0, x1, y1, c):
        xm = (x0 + x1) / 2
        ax.add_patch(PathPatch(Path([(x0, y0), (xm, y0), (xm, y1), (x1, y1)], [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4]), fc="none", ec=c,
                               lw=LW_LINE, alpha=A_LINE, capstyle="butt"))
    shown = []
    for rows, N, hp, x_, x_end in ((ga, NG, "Gar", 0.0, cx - BARW - 0.04), (ma, NM, "Mac", width - STRIP, cx + BARW + 0.04)):
        hs = height / max(N, 1)
        tk = min(0.8 * hs, TICKMAX)
        used = {o: 0 for o in ogs}
        for i, r in enumerate(rows):
            yc = (i + 0.5) * hs
            intree = _in_tree(r["group"])
            c = STATE_COLOUR[state[r["group"]][0]] if intree else OUT
            ax.add_patch(Rectangle((x_, yc - tk / 2), STRIP, tk, fc=c, ec="none", lw=0))
            if intree:
                yb = slot[hp][r["group"]][used[r["group"]]]
                used[r["group"]] += 1
                if hp == "Gar":
                    curve(STRIP, yc, x_end, yb, c)
                else:
                    curve(x_end, yb, x_, yc, c)
            shown.append(dict(haplotype=hp, member=r.get("copy_id", r.get("gene_id", "")), rank_drawn=i + 1, group=r["group"],
                              state=state[r["group"]][0] if intree else "notree"))
    pct = 100.0 * n["equal"] / n["groups"] if n["groups"] else float("nan")
    ln = 2.4
    S.text_mm(fig, left, top, title, fontsize=S.FS, fontweight="bold")
    S.text_mm(fig, left, top + ln, "%d of %d groups equal (%.0f%%)" % (n["equal"], n["groups"], pct), fontsize=S.FS)
    S.text_mm(fig, left, top + 2 * ln, S.SPECIES_TEXT["Gar"], fontsize=S.FS)
    S.text_mm(fig, left + width, top + 2 * ln, S.SPECIES_TEXT["Mac"], fontsize=S.FS, ha="right")
    S.text_mm(fig, left, top + 3 * ln, "n = %d" % NG, fontsize=S.FS)
    S.text_mm(fig, left + width, top + 3 * ln, ("n = %d, reversed" if rev else "n = %d") % NM, fontsize=S.FS, ha="right")
    if header:
        if header.get("Gar"):
            S.text_mm(fig, left, top + 4 * ln, "%s, %.2f Mb" % tuple(header["Gar"]), fontsize=S.FS)
        if header.get("Mac"):
            S.text_mm(fig, left + width, top + 4 * ln, "%s, %.2f Mb" % tuple(header["Mac"]), fontsize=S.FS, ha="right")
    slot_w = min(width / 5, 11.0)
    for i, k in enumerate(("equal", "gar", "mac", "one", "notree")):
        S.swatch(fig, left + i * slot_w, top + HEAD + height + 0.9, STATE_COLOUR[k], str(n[k]), dx=1.3)
    return dict(n=n, pct_equal=pct, spearman=rho, n_shared_for_rho=len(both), reversed=rev, slot_mm=u, members_Gar=NG, members_Mac=NM, shown=shown)


def draw_key(fig, x, y, line_mm=None):
    """the colour key of the alluvials: one line, or one entry per line when line_mm (line spacing) is given;
    returns the x (one line) or the y (stacked) after it"""
    for k in ("equal", "gar", "mac", "one", "notree"):
        if line_mm:
            S.swatch(fig, x, y, STATE_COLOUR[k], STATE_KEY[k], dx=1.5)
            y += line_mm
        else:
            x = S.swatch(fig, x, y, STATE_COLOUR[k], STATE_KEY[k], dx=1.5)
    return y if line_mm else x

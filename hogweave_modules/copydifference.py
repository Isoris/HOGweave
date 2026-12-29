"""copydifference: where the copy-number differences of gene families between two genomes lie (29 Dec 2026, port of Fig. 2 of MS2B).

Every family has four counts: copies inside its matched cluster and elsewhere, in genome a and in genome b. The command decides nothing about clusters.

A  difference inside against difference elsewhere, one point per family
B  families with the largest summed difference, ranked: inside, elsewhere, total
C  imbalance of the totals against the difference in allocation
D  copies of the largest numbered families, inside and elsewhere
E  (--split COLUMN) imbalance of the totals in families without and with something counted, for example copies in a segmental duplication
F  (--compare COLUMN) imbalance of the totals against a number per family, for example the variation of the counts in other species

  difference             a - b
  summed difference      |difference inside| + |difference elsewhere|
  imbalance of the totals  |total a - total b| / (total a + total b)
  difference in allocation |inside a / total a - inside b / total b|; not defined when a genome has no copy
A family with an empty count was not counted: it is left out and told, never read as 0. Correlations describe; families are not independent draws."""
import math

from . import familycard as FC

NAME, VERSION = "copydifference", "0.1.0.dev0"
INK, MID, DOT, OPP, AXIS = "#17252D", "#6b7680", "#b4bdc4", "#8e6bbf", "#c5ccd2"
PAL = ["#0072B2", "#CC79A7", "#E69F00", "#117733", "#b8860b", "#7f4a2a", "#5c6bc0", "#148f77", "#c0392b", "#8e44ad", "#8d9b3a", "#4a7fd6", "#ad1457", "#5d6d7e", "#d35400", "#1f6f5c", "#6c3483", "#a98a00", "#3c94c9", "#7a3e9d"]
MOST_PINS, MOST_ROWS, MOST_BARS, LINEAR, DECADE = 45, 36, 18, 5.0, 4.1            # the axes are linear up to 5 copies, then by powers of ten
NEED = ["family", "inside_a", "inside_b", "elsewhere_a", "elsewhere_b"]
COLS = ["number", "family", "label", "inside_a", "inside_b", "elsewhere_a", "elsewhere_b", "difference_inside", "difference_elsewhere", "difference_total", "summed_difference", "opposite_signs",
        "imbalance_of_totals", "difference_in_allocation", "split_value", "compare_value", "panels"]
TESTCOLS = ["panel", "test", "value", "P", "families", "note"]


class DifferenceError(ValueError):
    pass


def count(v, where):
    if v.strip() == "":
        return None
    try:
        x = float(v)
    except ValueError:
        raise DifferenceError("%s: %r is not a number" % (where, v))
    if not math.isfinite(x) or x < 0 or x != int(x):
        raise DifferenceError("%s: %r is not a count" % (where, v))
    return int(x)


def number(v, where):
    if v.strip() == "":
        return None
    try:
        x = float(v)
    except ValueError:
        raise DifferenceError("%s: %r is not a number" % (where, v))
    if not math.isfinite(x):
        raise DifferenceError("%s: %r is not a number" % (where, v))
    return x


def read(path, split="", compare=""):
    """-> families (list of dict with every derived value), families left out"""
    from matplotlib.colors import is_color_like
    cols, rows = FC._rows(path)
    miss = [c for c in NEED + [c for c in (split, compare) if c] if c not in cols]
    if miss:
        raise DifferenceError("families: no column %s" % ", ".join(miss))
    out, left, seen = [], [], set()
    for r in rows:
        f = r["family"].strip()
        if not f or f in seen:
            raise DifferenceError("families: %s" % ("%s stands twice" % f if f else "a row has no family"))
        seen.add(f)
        n = [count(r[c], "families %s %s" % (f, c)) for c in NEED[1:]]
        if None in n:
            left.append((f, "a count is empty"))
            continue
        if not sum(n):
            left.append((f, "no copy"))
            continue
        ia, ib, ea, eb = n
        ta, tb = ia + ea, ib + eb
        c = (r.get("colour") or "").strip()
        if c and not is_color_like(c):
            raise DifferenceError("families: %s has a colour that is none: %s" % (f, c))
        s = count(r[split], "families %s %s" % (f, split)) if split else None
        out.append(dict(family=f, label=(r.get("label") or "").strip(), colour=c, chosen=(r.get("numbered") or "").strip().lower() not in ("", "no", "false", "0"), given=(r.get("numbered") or "").strip(), inside_a=ia, inside_b=ib, elsewhere_a=ea, elsewhere_b=eb,
                        difference_inside=ia - ib, difference_elsewhere=ea - eb, difference_total=ta - tb, summed_difference=abs(ia - ib) + abs(ea - eb), opposite=(ia - ib) * (ea - eb) < 0, total=ta + tb,
                        imbalance=abs(ta - tb) / (ta + tb), allocation=abs(ia / ta - ib / tb) if ta and tb else None, split=s, compare=number(r[compare], "families %s %s" % (f, compare)) if compare else None, panels=[]))
    if len(out) < 2:
        raise DifferenceError("families: at least two families with copies are needed, %d given" % len(out))
    return out, left


def choose(D, least):
    """numbered families: the ones marked in the table, or all with a summed difference of `least` or more, then the largest, up to the limit; ranked by the summed difference"""
    order = lambda d: (-d["summed_difference"], -d["total"], d["family"])
    P = [d for d in D if d["chosen"]]
    if len(P) > MOST_PINS:
        raise DifferenceError("families: %d are marked in column numbered, a page holds %d" % (len(P), MOST_PINS))
    auto = not P
    if auto:
        P = sorted((d for d in D if d["summed_difference"] >= least), key=order)[:MOST_PINS]
        P += sorted((d for d in D if d not in P), key=lambda d: (-d["total"], d["family"]))[:min(12, MOST_PINS - len(P))]
    P.sort(key=order)
    whole = not auto and all(d["given"].isascii() and d["given"].isdigit() for d in P)                 # whole numbers in the table are the numbers of a published figure: kept
    if not auto and not whole and any(d["given"].lower() not in ("yes", "true", "1") for d in P):
        raise DifferenceError("families: column numbered takes yes, or a whole number in every marked row")
    if whole and len({int(d["given"]) for d in P}) < len(P) and {d["given"] for d in P} != {"1"}:
        raise DifferenceError("families: a number stands twice in column numbered")
    own = whole and len({d["given"] for d in P}) == len(P)
    for i, d in enumerate(P):
        d["number"], d["colour"] = int(d["given"]) if own else i + 1, d["colour"] or PAL[i % len(PAL)]
    return P, auto


def spearman(x, y):
    from scipy.stats import spearmanr
    if len(x) < 10 or len(set(x)) < 2 or len(set(y)) < 2:
        return None, None
    r = spearmanr(x, y)
    return float(r.statistic), float(r.pvalue)


def bend(v):
    """linear up to LINEAR, then by powers of ten"""
    a = abs(v)
    return math.copysign(a if a <= LINEAR else LINEAR + DECADE * math.log10(a / LINEAR), v)


def spread(P, box, rad=2.05):
    """places of the pins (mm): at their points, or the nearest free place around them"""
    x0, y0, x1, y1 = box
    T = []
    for x, y in P:
        got = None
        for k in range(0, 160):
            r = .35 * k
            m = max(1, int(6 * r / rad))
            for a in range(m):
                t = .6 + 2 * math.pi * a / m
                q = (x + r * math.cos(t), y + r * math.sin(t))
                if x0 <= q[0] <= x1 and y0 <= q[1] <= y1 and all(math.hypot(q[0] - u, q[1] - v) > 2 * rad + .15 for u, v in T):
                    got = q
                    break
            if got:
                break
        T.append(got or (x, y))
    return T


def ticks(lo, hi, most=6):
    raw = (hi - lo) / most
    e = 10 ** math.floor(math.log10(raw))
    s = next(m * e for m in (1, 2, 5, 10) if m * e >= raw * .999)
    return [round(k * s, 10) for k in range(math.ceil(lo / s - 1e-9), math.floor(hi / s + 1e-9) + 1)]


def page(D, P, auto, left, w):
    import random
    rng = random.Random(1)
    a, b = w["groups"]
    least, small, fam = w["least"], w["min_copies"], w["family_word"]
    fams = w["families_word"]
    B = [d for d in P if d["summed_difference"] >= least][:MOST_ROWS]
    big = [d for d in D if d["summed_difference"] >= least]
    C = [d for d in D if d["total"] >= small and d["inside_a"] + d["inside_b"] > 0 and d["allocation"] is not None]
    bars = sorted((d for d in P if d["inside_a"] + d["inside_b"] > 0), key=lambda d: (-d["total"], d["family"]))
    rb, rd_, W = 3.05, 4.1, 183.0
    yB = 14.0
    eB = yB + rb * max(1, len(B)) + 1
    yD = eB + 23.5
    rows = 9 if len(P) > 24 else max(1, math.ceil(len(P) / 5))
    bars = bars[:min(MOST_BARS, int((247 - yD - 1 - 15 - 3.0 * rows - 6) / rd_))]                    # a long panel B leaves less room
    eD = yD + rd_ * max(1, len(bars)) + 1
    yC, hC = 104.0, 42.0
    yE, hE = 168.5, 29.5
    low = yE + hE + 8.5 if w["split"] or w["compare"] else yC + hC + 12
    yk = max(low, eD + 11) + 4
    H = yk + 3.0 * rows + 3 + (3 if left else 0)
    p = FC.Page(W, H)
    audit, tests = [], []

    def fit(s, room, fs, what):
        t, c = p.fit(s, room, fs)
        if c:
            audit.append(dict(check="text shortened", item=what, value=t))
        return t

    def head(l, x, y, t, s, r="", room=80):
        p.text(x, y, l, 10, fontweight="bold")
        p.text(x + 4.8, y, fit(t, room, 8, "title"), 8, fontweight="bold")
        p.text(x + 4.8, y + 3.6, fit(s, room, 6, "note"), 6, MID)
        if r:
            p.text(x + 4.8, y + 7.0, fit(r, room, 6, "reading line"), 6)
    name = lambda d: d["label"] or d["family"]
    many = lambda n: "%d %s" % (n, fam if n == 1 else fams)

    def pin(d, x, y, fs=5.5):
        p.pin(x, y, str(d["number"]), d["colour"], fs)

    def pins(L, xy, box):
        for d, q, t in zip(L, xy, spread(xy, box)):
            if math.hypot(q[0] - t[0], q[1] - t[1]) > .1:
                p.line([q[0], t[0]], [q[1], t[1]], MID, .4, 4)
                p.ax.plot(*q, marker="o", ms=2.2, mfc=d["colour"], mec="white", mew=.25, zorder=5)
            pin(d, *t)

    def dots(xy, c, s=2.3, alpha=.7, z=2):
        if xy:
            p.ax.scatter(*zip(*xy), s=s * s, color=c, alpha=alpha, lw=0, zorder=z)

    def frame(x0, y0, x1, y1, X, Y, tx, ty, lx, ly):
        p.line([x0, x0, x1], [y0, y1, y1], INK, .5)
        for v in tx:
            p.line([X(v)] * 2, [y1, y1 + .8], INK, .5)
            p.text(X(v), y1 + 2.4, ("%g" % v).replace("-", "\u2212"), 5.8, ha="center")
        for v in ty:
            p.line([x0 - .8, x0], [Y(v)] * 2, INK, .5)
            p.text(x0 - 1.3, Y(v), ("%g" % v).replace("-", "\u2212"), 5.8, ha="right")
        p.text((x0 + x1) / 2, y1 + 5.4, fit(lx, x1 - x0 + 16, 6, "axis text"), 6, ha="center")
        p.text(x0 - 8, y0 - 2.4, fit(ly, x1 - x0 + 8, 6, "axis text"), 6)              # above the axis: no turned text
    # one scale of differences for A and B
    top = max(6, max(max(abs(d["difference_inside"]), abs(d["difference_elsewhere"]), abs(d["difference_total"])) for d in D))
    lim = bend(top) + 1.2
    steps = [v for v in (1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000) if v <= top and (v != 1 or top < 6)]
    steps = [-v for v in steps[::-1]] + [0] + steps
    # A
    x0, y0, x1, y1 = 14.0, 17.5, 80.0, 79.0
    opp = [d for d in D if d["opposite"]]
    head("A", 1.2, 3, w["title"] or "Where the copy differences lie", "one point per %s (%d)" % (fam, len(D)), "%d of %d differ in opposite directions inside and elsewhere (purple)." % (len(opp), len(D)))
    X, Y = (lambda v: (x0 + x1) / 2 + bend(v) / lim * (x1 - x0) / 2), (lambda v: (y0 + y1) / 2 - bend(v) / lim * (y1 - y0) / 2)
    few = steps if len(steps) <= 11 else [v for v in steps if abs(v) not in (1, 2, 20, 200, 2000)]
    frame(x0, y0, x1, y1, X, Y, few, few, "difference inside matched clusters, %s \u2212 %s" % (a[0], b[0]), "difference elsewhere, %s \u2212 %s" % (a[0], b[0]))
    p.line([x0, x1], [Y(0)] * 2, AXIS, .5, 1)
    p.line([X(0)] * 2, [y0, y1], AXIS, .5, 1)
    t = [-top + 2 * top * k / 200 for k in range(201)]
    p.line([X(v) for v in t], [Y(-v) for v in t], "#7d8a93", .6, 1, ls=(0, (4, 3)))
    p.text(x1 - .5, y0 + 1.6, "dashed: equal totals", 5.5, MID, ha="right")
    jit = lambda: rng.uniform(-.28, .28)
    for c, L in ((DOT, [d for d in D if ("number" not in d or not d["summed_difference"]) and not d["opposite"]]), (OPP, [d for d in opp if "number" not in d])):
        dots([(X(d["difference_inside"] + jit()), Y(d["difference_elsewhere"] + jit())) for d in L], c)
    L = [d for d in P if d["summed_difference"]]
    for d in L:
        if d["opposite"]:
            p.ax.plot(X(d["difference_inside"]), Y(d["difference_elsewhere"]), marker="o", ms=2.3, mfc=OPP, mew=0, zorder=2)
    same = len(P) - len(L)
    if same:                                                      # they would all lie on one point: plain dots, and the page says it
        p.text(x1 - .5, y0 + 4.2, "%d numbered %s lie at 0" % (same, fam if same == 1 else fams), 5.5, MID, ha="right")
    pins(L, [(X(d["difference_inside"]), Y(d["difference_elsewhere"])) for d in L], (x0 + 2, y0 + (7.6 if same else 3.5), x1, y1 - 2))
    for d in D:
        d["panels"].append("A")
    # B
    xa, xb = 126.0, 181.0
    head("B", 87, 3, "The largest differences" if len(B) == len(big) or {d["family"] for d in B} == {d["family"] for d in sorted(big, key=lambda d: -d["summed_difference"])[:len(B)]} else "Numbered %s with large differences" % fams, "%s with a summed difference of %d copies or more" % (fams, least),
         "%s%s." % ("%d of the %d are shown, the others are listed in _AUDIT" % (len(B), len(big)) if len(B) < len(big) else "All %d are shown" % len(big) if big else "None", ""), 88)
    X = lambda v: (xa + xb) / 2 + bend(v) / lim * (xb - xa) / 2
    p.line([X(0)] * 2, [yB, eB], AXIS, .5, 1)
    for i, d in enumerate(B):
        y = yB + rb * (i + .5)
        u, v = X(d["difference_inside"]), X(d["difference_elsewhere"])
        p.line([u, v], [y, y], d["colour"], .9, 3)
        p.ax.plot(u, y, marker="o", ms=3.4, mfc=d["colour"], mec=d["colour"], mew=.6, zorder=4)
        p.ax.plot(v, y, marker="o", ms=3.4 if u != v else 2, mfc="white", mec=d["colour"], mew=.8, zorder=5)
        p.line([X(d["difference_total"])] * 2, [y - 1.15, y + 1.15], INK, 1, 6)
        pin(d, xa - 4.0, y, 5.2 if rb < 3.4 else 5.5)
        p.text(xa - 6.6, y, fit(name(d), 32, 5.8, "name of " + d["family"]), 5.8, ha="right")
        d["panels"].append("B")
    p.line([xa, xb], [eB, eB], INK, .5)
    for v in few:
        p.line([X(v)] * 2, [eB, eB + .8], INK, .5)
        p.text(X(v), eB + 2.4, ("%d" % v).replace("-", "\u2212"), 5.8, ha="center")
    p.text((xa + xb) / 2, eB + 5.4, fit("copies, %s \u2212 %s" % (a[0], b[0]), xb - xa + 2, 6, "axis text"), 6, ha="center")
    x = xa - 20
    for k, s in (("full", "inside"), ("open", "elsewhere"), ("bar", "total of both")):
        if k == "bar":
            p.line([x] * 2, [eB + 7.9, eB + 10.1], INK, 1)
        else:
            p.ax.plot(x, eB + 9, marker="o", ms=3.4, mfc=INK if k == "full" else "white", mec=INK, mew=.7)
        q = p.text(x + 1.8, eB + 9, s, 5.8)
        x += 1.8 + p.width(q) + 4
    # C
    cx = [d["imbalance"] for d in C]
    cy = [d["allocation"] for d in C]
    r, P1 = spearman(cx, cy)
    tests.append(dict(panel="C", test="Spearman, imbalance of the totals and difference in allocation", value="" if r is None else "%.6g" % r, P="" if P1 is None else "%.3g" % P1, families=len(C), note="" if r is not None else "NOT_ASSESSED {fewer than 10 %s or one single value}" % fams))
    say = ("Spearman \u03c1 = %s, %s." % (("%.2f" % r).replace("-", "\u2212"), many(len(C)))) if r is not None else "%s: too few for a correlation." % many(len(C))
    head("C", 1.2, yC - 14.5, "Totals against allocation", "present in both genomes, a copy in a matched cluster, %d copies or more" % small, say)
    x0, y0, x1, y1 = 14.0, yC, 80.0, yC + hC
    if C:
        mx, my = max(.1, max(cx)) * 1.05, max(.1, max(cy)) * 1.08
        X, Y = (lambda v: x0 + 7 + v / mx * (x1 - x0 - 7)), (lambda v: y1 - 6.5 - v / my * (y1 - y0 - 6.5))         # room for pins around 0
        frame(x0, y0, x1, y1, X, Y, ticks(0, mx), ticks(0, my, 5), "imbalance of the totals", "difference in allocation")
        dots([(X(d["imbalance"]), Y(d["allocation"])) for d in C if "number" not in d], DOT)
        L = [d for d in P if d in C]
        pins(L, [(X(d["imbalance"]), Y(d["allocation"])) for d in L], (x0 + 2.3, y0 + .5, x1, y1 - 2.3))
        for d in C:
            d["panels"].append("C")
    # D
    head("D", 87, yD - 10.5, "Copies inside and elsewhere", "the largest numbered %s with a copy in a matched cluster" % fams, "", 88)
    key = ((a[1], a[1], a[0] + ", inside"), (b[1], b[1], b[0] + ", inside"), (INK, "white", "open, elsewhere"))
    x = min(xa - 12, W - 1 - sum(p.measure(s, 5.8) + 7.6 for *_, s in key) + 4)
    if x < 88:
        raise DifferenceError("--a / --b: the names of the genomes are too long for the page")
    for c, fc, s in key:
        p.rect(x, yD - 4.1, 2.8, 1.8, fc, c, .5)
        q = p.text(x + 3.6, yD - 3.2, s, 5.8)
        x += 3.6 + p.width(q) + 4
    hi = max([max(d["inside_a"] + d["elsewhere_a"], d["inside_b"] + d["elsewhere_b"]) for d in bars] or [1])
    X = lambda v: xa + v / hi * (xb - xa - 9)
    for i, d in enumerate(bars):
        y = yD + rd_ * i + .3
        for k, (n, m, c) in enumerate(((d["inside_a"], d["elsewhere_a"], a[1]), (d["inside_b"], d["elsewhere_b"], b[1]))):
            q = y + k * 1.85
            if n:
                p.rect(xa, q, X(n) - xa, 1.65, c)
            if m:
                p.rect(X(n), q + .1, X(n + m) - X(n), 1.45, "white", c, .5, 3)
            p.text(X(n + m) + .8, q + .85, "%d + %d" % (n, m) if m else "%d" % n, 5.5)
        pin(d, xa - 4.0, y + 1.8)
        p.text(xa - 6.6, y + 1.8, fit(name(d), 32, 5.8, "name of " + d["family"]), 5.8, ha="right")
        d["panels"].append("D")
    p.line([xa, xa, xb], [yD, eD, eD], INK, .5)
    for v in ticks(0, hi, 6):
        if v == int(v):
            p.line([X(v)] * 2, [eD, eD + .8], INK, .5)
            p.text(X(v), eD + 2.4, "%d" % v, 5.8, ha="center")
    p.text((xa + xb) / 2, eD + 5.4, "copies", 6, ha="center")
    # E
    if w["split"]:
        from scipy.stats import mannwhitneyu
        S = [[d["imbalance"] for d in D if d["split"] == 0], [d["imbalance"] for d in D if d["split"]]]
        none = sum(d["split"] is None for d in D)
        md = [sorted(s)[len(s) // 2] if len(s) % 2 else sum(sorted(s)[len(s) // 2 - 1:len(s) // 2 + 1]) / 2 if s else None for s in S]
        P2 = float(mannwhitneyu(*S).pvalue) if min(map(len, S)) >= 5 else None
        tests.append(dict(panel="E", test="Mann-Whitney U, imbalance of the totals without and with %s" % w["split_text"], value="; ".join("" if m is None else "%.6g" % m for m in md), P="" if P2 is None else "%.3g" % P2, families="%d; %d" % tuple(map(len, S)),
                          note="value = the two medians" + ("; %d %s without a count left out" % (none, fams) if none else "") + ("" if P2 is not None else "; NOT_ASSESSED {fewer than 5 %s on one side}" % fams)))
        head("E", 1.2, yE - 11.5, w["split_title"] or "Split", "medians " + " and ".join("\u2013" if m is None else "%.2f" % m for m in md) + ("; P = %.2g" % P2 if P2 is not None else ""), "", 40)
        x0, y0, x1, y1 = 14.0, yE, 42.0, yE + hE
        Y = lambda v: y1 - 1.5 - v * (y1 - y0 - 1.5)
        frame(x0, y0, x1, y1, lambda v: v, Y, [], (0, .2, .4, .6, .8, 1), "", "imbalance of the totals")
        for i, s in enumerate(S):
            m = x0 + (x1 - x0) * (.27 + .46 * i)
            bw = .05
            dens = [sum(math.exp(-.5 * ((k / 60 - v) / bw) ** 2) for v in s) for k in range(61)] if len(s) >= 5 else []
            if dens:
                u = [5.4 * v / max(dens) for v in dens]
                ks = [k for k in range(61) if min(s) <= k / 60 <= max(s)]
                if len(ks) > 1:
                    p.ax.fill([m - u[k] for k in ks] + [m + u[k] for k in ks[::-1]], [Y(k / 60) for k in ks] + [Y(k / 60) for k in ks[::-1]], color=("#cfd5da", "#f0c98c")[i], lw=0, zorder=1)
            dots([(m + rng.uniform(-2.6, 2.6), Y(v)) for v in s], ("#7a858e", "#a8691a")[i], 1.6, .6)
            if s:
                p.line([m - 4, m + 4], [Y(md[i])] * 2, INK, 1, 5)
            p.text(m, y1 + 2.4, ("none (%d)", "\u2265 1 (%d)")[i] % len(s), 5.8, ha="center")
        p.text((x0 + x1) / 2, y1 + 5.4, fit(w["split_text"], 38, 6, "axis text"), 6, ha="center")
        for d in D:
            if d["split"] is not None:
                d["panels"].append("E")
    # F
    if w["compare"]:
        G = [d for d in D if d["compare"] is not None]
        gx, gy = [d["imbalance"] for d in G], [d["compare"] for d in G]
        r, P3 = spearman(gx, gy)
        tests.append(dict(panel="F", test="Spearman, imbalance of the totals and %s" % w["compare_text"], value="" if r is None else "%.6g" % r, P="" if P3 is None else "%.3g" % P3, families=len(G), note="" if r is not None else "NOT_ASSESSED {fewer than 10 %s or one single value}" % fams))
        head("F", 46, yE - 11.5, w["compare_title"] or "Comparison", ("\u03c1 = %s, " % ("%.2f" % r).replace("-", "\u2212") if r is not None else "") + many(len(G)), "", 34)
        x0, y0, x1, y1 = 56.0, yE, 80.0, yE + hE
        if G:
            mx, a0, a1 = max(.1, max(gx)) * 1.05, min(gy), max(gy)
            a0 = 0 if 0 <= a0 < .5 * a1 else a0 - .05 * ((a1 - a0) or 1)
            a1 += .05 * ((a1 - a0) or 1)
            X, Y = (lambda v: x0 + 1.5 + v / mx * (x1 - x0 - 1.5)), (lambda v: y1 - 1.5 - (v - a0) / (a1 - a0) * (y1 - y0 - 1.5))
            frame(x0, y0, x1, y1, X, Y, ticks(0, mx, 3), ticks(a0, a1, 5), "imbalance of the totals", w["compare_text"])
            dots([(X(d["imbalance"]), Y(d["compare"])) for d in G if "number" not in d], DOT, 1.9)
            for d in G:
                if "number" in d:
                    p.ax.plot(X(d["imbalance"]), Y(d["compare"]), marker="o", ms=3, mfc=d["colour"], mec=INK, mew=.3, zorder=4)
                d["panels"].append("F")
    # key
    p.text(1.2, yk - .5, "Numbered %s" % fams + (", by summed difference" if len(P) > 1 and [d["number"] for d in P] == list(range(1, len(P) + 1)) else "") + ("" if not auto else "; chosen by the size of the difference or of the family"), 6.2, fontweight="bold")
    for i, d in enumerate(sorted(P, key=lambda d: d["number"])):
        c, l = divmod(i, rows)
        x, y = 3.6 + c * 36, yk + 3.2 + 3.0 * l
        pin(d, x, y, 5.2)
        p.text(x + 2.6, y, fit(name(d), 31.5, 5.8, "name of " + d["family"]), 5.8)
    if left:
        p.text(1.2, H - 2, "%s left out: %s" % (many(len(left)), "; ".join(sorted({r for _, r in left}))), 5.8, MID)
    if H > 247:
        raise DifferenceError("the page would be %.0f mm high: raise --least, or mark fewer families in column numbered" % H)
    return p, tests, audit


def run(a):
    import os

    from . import locusmap as LM
    G = []
    from matplotlib.colors import is_color_like
    for x, c in ((a.a, "#2f7fc1"), (a.b, "#d9482f")):
        n, _, k = x.partition("=")
        if not n or k and not is_color_like(k):
            raise DifferenceError("--a / --b: NAME or NAME=COLOUR expected, not %r" % x)
        G.append((n, k or c))
    from matplotlib.colors import to_rgba
    if to_rgba(G[0][1]) == to_rgba(G[1][1]) or not (to_rgba(G[0][1])[3] and to_rgba(G[1][1])[3]):
        raise DifferenceError("--a / --b: two different visible colours are needed")
    if G[0][0] == G[1][0]:
        raise DifferenceError("--a and --b have the same name")
    if a.least < 1 or a.min_copies < 1:
        raise DifferenceError("--least and --min-copies must be 1 or more")
    split, _, st = a.split.partition("=")
    comp, _, ct = a.compare.partition("=")
    D, left = read(a.families, split, comp)
    P, auto = choose(D, a.least)
    w = dict(groups=G, least=a.least, min_copies=a.min_copies, title=a.title, split=split, split_text=st or split, split_title=a.split_title, compare=comp, compare_text=ct or comp, compare_title=a.compare_title,
             family_word=a.family_word, families_word=a.families_word)
    p, tests, audit = page(D, P, auto, left, w)
    audit += [dict(check=k, item=t, value=u) for k, t, u in p.check()] + [dict(check="left out", item=f, value=r) for f, r in left]
    off = [x for x in audit if x["check"] == "outside the page"]
    if off:
        raise DifferenceError("a text leaves the page, give a shorter one: %s" % off[0]["item"])
    big = [d for d in D if d["summed_difference"] >= a.least and "B" not in d["panels"]]
    audit += [dict(check="summed difference of --least or more, but not in panel B", item=d["family"], value=d["summed_difference"]) for d in big]
    kinds = [f.strip() for f in a.formats.split(",") if f.strip()]
    wrong = [f for f in kinds if f not in p.fig.canvas.get_supported_filetypes()]
    if wrong or not kinds:
        raise DifferenceError("--formats: %s cannot be written" % (wrong[0] if wrong else "nothing"))
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    files = ["%s.%s" % (a.out, f) for f in kinds]
    for f in files:
        p.fig.savefig(f, dpi=a.dpi)
    f6 = lambda v: "" if v is None else "%.6g" % v
    T = [dict(d, number=d.get("number", ""), opposite_signs="yes" if d["opposite"] else "no", imbalance_of_totals=f6(d["imbalance"]), difference_in_allocation="not_defined" if d["allocation"] is None else f6(d["allocation"]),
              split_value="" if d["split"] is None else d["split"], compare_value=f6(d["compare"]), panels="".join(sorted(set(d["panels"])))) for d in sorted(D, key=lambda d: (-d["summed_difference"], -d["total"], d["family"]))]
    com = ["hogweave plot copydifference %s [EXPERIMENTAL]" % VERSION, "families %s md5 %s" % (os.path.basename(a.families), LM._md5(a.families)), "a = %s, b = %s; difference = a - b" % (G[0][0], G[1][0]),
           "summed difference = |inside| + |elsewhere|; imbalance = |total a - total b| / all copies; allocation = |inside a / total a - inside b / total b|", "an empty count is not 0: the family is left out (see _AUDIT)"]
    for s, rows, cols in (("FAMILIES", T, COLS), ("TESTS", tests, TESTCOLS), ("AUDIT", audit, ["check", "item", "value"])):
        files.append("%s_%s.tsv" % (a.out, s))
        LM.write_table(files[-1], [{k: r.get(k, "") for k in cols} for r in rows], cols, comments=com)
    return files, D, P, tests, audit

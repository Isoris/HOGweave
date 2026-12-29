"""clusterlayers: many measurements ("layers") of many gene clusters on one page (29 Dec 2026, port of Extended Data Fig. 2 of MS2B).

A  per group of clusters, the share in each class of each layer (stacked bars; grey = not measurable)
B  which layers go together: Spearman rank correlation over the clusters measured in both; Benjamini-Hochberg over all pairs of layers
C  the clusters that rank highest, and clusters chosen by hand, with every value
D  optional: how many calls behind a layer were confirmed by a second look, with the share that the same look confirms in a control

The layers are data, not code: a table names each layer, its class limits, colours and format. The command measures nothing and joins by unit_id only.
States: a value that is missing is 'not measurable', never 0. A value whose state is not in --certain keeps its value and gets a corner mark; panel B is computed
again without such values and the pairs that change their sign are counted. A correlation over clusters is a description: clusters of one family are not independent."""
import math

from . import familycard as FC

NAME, VERSION = "clusterlayers", "0.1.0.dev0"
INK, MID, NAG = "#17252D", "#6b7680", "#d3d8dc"
GROUP_COLOURS = ["#2f7fc1", "#1f4e8c", "#2a7f78", "#8a5a1f", "#6b4c9a", "#8c3b4a"]
RAMPS = [("#c9ebe6", "#0d4a43"), ("#e2d5ef", "#472a7a"), ("#fcecd0", "#8f4d00"), ("#d9ecf7", "#123d63"), ("#f9ddd0", "#7f2f12"), ("#f6d6e4", "#691a41"),
         ("#dfe3f3", "#2b3678"), ("#e9e2cc", "#5e4a08"), ("#d6eeec", "#0f5150")]
DIVERGING = ["#7b3294", "#c2a5cf", "#ffffff", "#f7b267", "#c8500a"]
LAYER_COLS = ["layer", "code", "words", "group", "type", "limits", "labels", "colours", "decimals", "in_rows", "short"]
CLASS_COLS = ["group", "layer", "code", "class", "clusters", "clusters_in_group"]
COR_COLS = ["layer_1", "layer_2", "clusters", "rho", "P", "q", "rho_certain_only", "clusters_certain", "same_sign", "state"]
ROW_COLS = ["section", "rank", "unit_id", "label", "note", "layer", "code", "value", "class", "state", "mark"]
CHECK_COLS = ["code", "words", "confirmed", "calls", "share", "control"]
MOST_LAYERS, MOST_GROUPS, MOST_ROWS, MIN_PAIRS, MOST_CHECKS = 20, 18, 45, 10, 12
NOTHING = ("", "na", "nan", "none", "null")
UNMEASURED = ("not measurable", "not_measurable", "not measured", "not_measured", "not assessed", "not_assessed", "missing") + NOTHING[1:]
RESERVED = ("*", "all")                                   # the row of all clusters


class LayerError(ValueError):
    pass


def num(v, where):
    if str(v).strip().lower() in NOTHING:
        return None
    try:
        x = float(v)
    except ValueError:
        raise LayerError("%s: %r is not a number" % (where, v))
    if math.isinf(x):
        raise LayerError("%s: infinite value" % where)
    return x


def g(x):
    return ("%g" % x).replace("-", "\u2212")


def auto_labels(cuts, whole_values=True):
    """whole values: 3-4; otherwise 3-<5, because 4.9 belongs to this class too"""
    whole = whole_values and all(c == int(c) for c in cuts)
    out = ["< " + g(cuts[0])]
    for a, b in zip(cuts, cuts[1:]):
        out.append((g(a) if b - a == 1 else g(a) + "\u2013" + g(b - 1)) if whole else g(a) + "\u2013<" + g(b))
    return out + ["\u2265 " + g(cuts[-1])]


def ramp(i, n):
    from matplotlib.colors import to_hex, to_rgb
    a, b = (to_rgb(c) for c in RAMPS[i % len(RAMPS)])
    return [to_hex([x + (y - x) * (k / max(1, n - 1)) for x, y in zip(a, b)]) for k in range(n)]


def read_layers(path):
    from matplotlib.colors import is_color_like
    out, seen, codes = [], set(), set()
    for i, r in enumerate(_read(path)):
        k = (r.get("layer") or "").strip()
        if not k or k in seen:
            raise LayerError("layers: row %d has %s" % (i + 1, "a layer named twice: " + k if k else "no layer"))
        seen.add(k)
        L = dict(layer=k, code=r.get("code") or k, words=r.get("words") or "", group=r.get("group") or "", type=(r.get("type") or "number").strip(), index=i)
        if L["code"] in codes:
            raise LayerError("layers: code %s stands twice" % L["code"])
        codes.add(L["code"])
        lim = [x.strip() for x in (r.get("limits") or "").split("|") if x.strip()]
        if L["type"] == "number":
            L["limits"] = [num(x, "layers %s limits" % k) for x in lim]
            if not lim or None in L["limits"] or any(b <= a for a, b in zip(L["limits"], L["limits"][1:])):
                raise LayerError("layers: %s needs class limits that increase, separated by |" % k)
            n = len(lim) + 1
        elif L["type"] in ("category", "ordered"):
            if not lim or len(set(lim)) < len(lim):
                raise LayerError("layers: %s needs its different categories in limits, separated by |" % k)
            if L["type"] == "ordered" and len(lim) < 2:
                raise LayerError("layers: %s is ordered and needs two classes at least, lowest first" % k)
            L["limits"], n = lim, len(lim)
        else:
            raise LayerError("layers: %s has type %s; number, category or ordered expected" % (k, L["type"]))
        lab = [x.strip() for x in (r.get("labels") or "").split("|") if x.strip()]
        col = [x.strip() for x in (r.get("colours") or "").split("|") if x.strip()]
        sho = [x.strip() for x in (r.get("short") or "").split("|") if x.strip()]
        for what, v in (("labels", lab), ("colours", col), ("short texts", sho)):
            if v and len(v) != n:
                raise LayerError("layers: %s has %d %s for %d classes" % (k, len(v), what, n))
        if [c for c in col if not is_color_like(c)]:
            raise LayerError("layers: %s has a colour that is none" % k)
        L["own_labels"], L["own_short"], L["own_decimals"] = bool(lab), bool(sho), (r.get("decimals") or "").strip().isdigit()
        L["labels"] = lab or (auto_labels(L["limits"]) if L["type"] == "number" else list(lim))
        L["colours"] = col or ramp(i, n)
        L["short"] = sho or L["labels"]
        d = (r.get("decimals") or "").strip()
        L["decimals"] = int(d) if d.isdigit() else 0 if L["type"] != "number" or not d and all(c == int(c) for c in L["limits"]) else 2
        L["in_rows"] = (r.get("in_rows") or "yes").strip().lower() not in ("no", "false", "0")
        out.append(L)
    if not 1 <= len(out) <= MOST_LAYERS:
        raise LayerError("a page holds 1 to %d layers, given %d" % (MOST_LAYERS, len(out)))
    gr = [L["group"] for L in out]
    if len([1 for i, x in enumerate(gr) if i == 0 or gr[i - 1] != x]) > len(set(gr)):
        raise LayerError("layers: the layers of one group must stand together")
    return out


def settle(units, layers):
    """class texts and decimals that the layer table leaves open follow the values: fractions need them"""
    for L in layers:
        if L["type"] != "number":
            continue
        v = [d["v"][L["layer"]] for d in units.values() if d["v"][L["layer"]] is not None]
        whole = all(x == int(x) for x in v)
        if not L["own_labels"]:
            L["labels"] = auto_labels(L["limits"], whole)
            if not L["own_short"]:
                L["short"] = L["labels"]
        if not L["own_decimals"]:
            L["decimals"] = 0 if whole else 2


def _read(path):
    return FC._rows(path)[1]


def klass(L, v):
    """class number of a value, None when missing"""
    if v is None:
        return None
    if L["type"] != "number":
        return L["limits"].index(v)
    return sum(v >= c for c in L["limits"])


def read_values(path, layers, group_col, certain):
    rows = _read(path)
    if not rows:
        raise LayerError("values: no rows")
    miss = [c for c in ["unit_id"] + [L["layer"] for L in layers] + ([group_col] if group_col else []) if c not in rows[0]]
    if miss:
        raise LayerError("values: no column %s" % ", ".join(miss))
    out = {}
    for r in rows:
        u = r["unit_id"]
        if not u or u in out:
            raise LayerError("values: %s" % ("unit_id %s stands twice" % u if u else "a row has no unit_id"))
        d = dict(unit_id=u, group=(r[group_col] or "no group") if group_col else "", v={}, k={}, s={}, sure={})
        for L in layers:
            x = r[L["layer"]]
            if L["type"] == "number":
                v = num(x, "values %s %s" % (u, L["layer"]))
            else:
                v = x.strip() if x.strip() in L["limits"] else None if x.strip().lower() in NOTHING else x.strip()      # a declared category "none" is a category
                if v is not None and v not in L["limits"]:
                    raise LayerError("values: %s has %s = %s, not one of its categories" % (u, L["layer"], v))
            st = (r.get(L["layer"] + "_state") or "").strip()
            if v is not None and st.lower() in UNMEASURED or v is None and st in certain:
                raise LayerError("values: %s, %s: %s but its state is %s" % (u, L["layer"], "no value" if v is None else "value " + x.strip(), st))
            d["v"][L["layer"]], d["k"][L["layer"]] = v, klass(L, v)
            d["s"][L["layer"]] = st or ("measured" if v is not None else "not measurable")
            d["sure"][L["layer"]] = v is not None and (not st or st in certain)
        if d["group"].strip().lower() in RESERVED:
            raise LayerError("values: a group is called %s, the name of the row of all clusters; rename it" % d["group"])
        out[u] = d
    if group_col and any(not r[group_col] for r in rows) and any(r[group_col] == "no group" for r in rows):
        raise LayerError("values: a group is called no group, the name of the row of clusters without one; rename it")
    settle(out, layers)
    return out


def classes(units, layers, last=()):
    """panel A: -> groups in drawing order, {(group, layer, class or None): clusters}"""
    n = {}
    for d in units.values():
        n[d["group"]] = n.get(d["group"], 0) + 1
    order = sorted(n, key=lambda t: (t in last, -n[t], t))
    if order == [""]:
        order = []
    if len(order) > MOST_GROUPS:
        raise LayerError("%d groups of clusters; a page holds %d" % (len(order), MOST_GROUPS))
    c = {}
    for d in units.values():
        for t in ("*", d["group"]):
            for L in layers:
                q = (t, L["layer"], d["k"][L["layer"]])
                c[q] = c.get(q, 0) + 1
    n["*"] = len(units)
    return ["*"] + order, n, c


def correlations(units, layers):
    import numpy as np
    from scipy.stats import rankdata, t as T
    N = [L for L in layers if L["type"] != "category"]
    of = {L["layer"]: "k" if L["type"] == "ordered" else "v" for L in N}      # an ordered class counts by its place in the order

    def rho(a, b, sure):
        z = [(d[of[a]][a], d[of[b]][b]) for d in units.values() if d["v"][a] is not None and d["v"][b] is not None and (not sure or d["sure"][a] and d["sure"][b])]
        if len(z) < MIN_PAIRS or len({x for x, _ in z}) < 2 or len({y for _, y in z}) < 2:
            return len(z), None
        x, y = (rankdata(v) for v in zip(*z))
        return len(z), float(np.corrcoef(x, y)[0, 1])
    out = []
    for i in range(len(N)):
        for j in range(i):
            a, b = N[i]["layer"], N[j]["layer"]
            n, r = rho(a, b, False)
            m, s = rho(a, b, True)
            P = None
            if r is not None:
                P = 0.0 if abs(r) >= 1 else float(2 * T.sf(abs(r) * math.sqrt((n - 2) / (1 - r * r)), n - 2))
            out.append(dict(layer_1=N[i]["code"], layer_2=N[j]["code"], i=i, j=j, clusters=n, rho=r, P=P, rho_certain_only=s, clusters_certain=m,
                            same_sign="" if r is None or s is None else "yes" if r * s > 1e-12 else "no",
                            state="ASSESSED" if r is not None else "NOT_ASSESSED {%s}" % ("fewer than %d clusters measured in both" % MIN_PAIRS if n < MIN_PAIRS else "one of the layers has a single value")))
    ok = sorted((r["P"], k) for k, r in enumerate(out) if r["P"] is not None)
    best = 1.0
    for r in out:
        r["q"] = None
    for k in range(len(ok), 0, -1):
        best = min(best, ok[k - 1][0] * len(ok) / k)
        out[ok[k - 1][1]]["q"] = best
    return N, out


def top(units, rank, at_least, n):
    """the clusters with the largest values of the first layer of `rank`, ties by the next, then unit_id; clusters without a value in a rank layer are left out"""
    c = [d for d in units.values() if all(d["v"][k] is not None for k in rank) and all(d["v"][k] is not None and d["v"][k] >= x for k, x in at_least)]
    return sorted(c, key=lambda d: ([-d["v"][k] for k in rank], d["unit_id"]))[:n], len(c)


def show(L, v):
    if L["type"] != "number":
        return L["short"][L["limits"].index(v)]
    dec = L["decimals"]
    if v == 0:
        return "0"
    if abs(v) < .5 * 10 ** -dec:
        return ("<" if v > 0 else ">\u2212") + ("%.*f" % (dec, 10 ** -dec)).lstrip("0")
    s = "%.*f" % (dec, v)
    s = s[1:] if s.startswith("0.") else "\u2212" + s[2:] if s.startswith("-0.") else s
    return s.replace("-", "\u2212")


def dark(c):
    from matplotlib.colors import to_rgb
    return sum(a * b for a, b in zip((.2126, .7152, .0722), to_rgb(c))) < .52


def read_checks(path, layers):
    """calls confirmed by a second look: code, words, confirmed, calls [, control = share confirmed in a control, 0 to 1]"""
    out, by = [], {L["code"]: L for L in layers}
    for i, r in enumerate(_read(path)):
        at = "checks row %d" % (i + 1)
        c = (r.get("code") or "").strip()
        if c not in by:
            raise LayerError("%s: %s is no code of a layer" % (at, c or "an empty text"))
        a, b, s = num(r.get("confirmed", ""), at), num(r.get("calls", ""), at), num(r.get("control") or "", at)
        if a is None or b is None or b <= 0 or not 0 <= a <= b or a != int(a) or b != int(b):
            raise LayerError("%s: confirmed and calls must be whole numbers, 0 <= confirmed <= calls, calls above 0" % at)
        if s is not None and not 0 <= s <= 1:
            raise LayerError("%s: control is a share between 0 and 1" % at)
        out.append(dict(code=c, words=(r.get("words") or "").strip(), confirmed=int(a), calls=int(b), share=a / b, control=s, colour=by[c]["colours"][-1]))
    if not 1 <= len(out) <= MOST_CHECKS:
        raise LayerError("checks: 1 to %d rows, given %d" % (MOST_CHECKS, len(out)))
    return out


def page(units, layers, labels, rank, at_least, n_top, chosen, w, last=(), checks=()):
    """w: words (dict unit, units, title, chosen_title, rename). -> Page, rows of the three tables, audit"""
    order, n, cnt = classes(units, layers, last)
    N, cor = correlations(units, layers)
    if len(N) < 2:
        raise LayerError("two number or ordered layers at least are needed for panel B")
    miss = [u for u in chosen if u not in units]
    if miss or len(set(chosen)) < len(chosen):
        raise LayerError("chosen clusters: %s" % ("not in the values table: " + miss[0] if miss else "one stands twice"))
    best, pool = top(units, rank, at_least, n_top)
    if not best:
        raise LayerError("no cluster has a value in every layer of the ranking")
    R = [L for L in layers if L["in_rows"]]
    us, one = w["units"], w["unit"]
    W, X0, RH, ncol = 183.0, 34.0, 4.6, 9 if len(layers) <= 18 else 10
    kmax = [max(len(L["labels"]) for L in layers[i:i + ncol]) for i in range(0, len(layers), ncol)]
    yA = 19.5
    yk = yA + RH * len(order) + 1.3 + 5.5
    yB = yk + sum(5.6 + 2.0 * k + 2.2 for k in kmax) + 4
    cs, rh = min(4.1, 58.0 / (len(N) - 1)), 3.4
    notes = [labels[d["unit_id"]]["note"] for d in best + [units[u] for u in chosen] if labels.get(d["unit_id"], {}).get("note")]
    notes = list(dict.fromkeys(notes))
    yC = yB + 17.5
    yD = yB + 19 + cs * (len(N) - 1) + 4
    H = max(yD + (12 + 2.8 * len(checks) + 1 if checks else 0), yC + rh * (len(best) + len(chosen)) + (6 if chosen else 0) + 7 + 2.7 * len(notes))
    if H > 247:
        raise LayerError("the page would be %.0f mm high; show fewer clusters (--top) or groups" % H)
    p = FC.Page(W, H)
    audit, Tc, Tr = [], [], []

    def head(l, x, y, t, s, r):
        p.text(x, y, l, 10, fontweight="bold")
        p.text(x + 4.8, y, t, 8, fontweight="bold")
        p.text(x + 4.8, y + 3.6, s, 6, MID)
        p.text(x + 4.8, y + 7.0, r, 6)

    def fit(s, room, fs, what):
        t, c = p.fit(s, room, fs)
        if c:
            audit.append(dict(check="text shortened", item=what, value=t, detail=s))
        return t
    # A
    gs = list(dict.fromkeys(L["group"] for L in layers))
    gc = {k: GROUP_COLOURS[i % len(GROUP_COLOURS)] for i, k in enumerate(gs)}
    step = (W - X0 - 1 - 2.2 * (len(gs) - 1)) / len(layers)
    step = min(step, 14.0)
    bw = step - .8
    xs, x = [], X0
    for i, L in enumerate(layers):
        if i and layers[i - 1]["group"] != L["group"]:
            x += 2.2
        xs.append(x)
        x += step
    meas = [sum(d["k"][L["layer"]] is not None for d in units.values()) for L in layers]
    head("A", 1.2, 3, w["title"] or "What each group of %s looks like" % us, "share of the %s in each class of a layer; grey, not measurable; %d %s" % (us, len(units), us),
         "The layers were measured in %s of the %d %s." % (("%d to %d" % (min(meas), max(meas))) if min(meas) < max(meas) else "%d" % min(meas), len(units), us))
    for k in gs:
        i = [j for j, L in enumerate(layers) if L["group"] == k]
        a, b = xs[i[0]], xs[i[-1]] + bw
        if k:
            p.line([a, a, b, b], [15.3, 14.4, 14.4, 15.3], gc[k], .8)
            p.text((a + b) / 2, 12.9, fit(k, b - a + 1.6, 6.2, "group of layers"), 6.2, gc[k], ha="center", fontweight="bold")
    for xx, L in zip(xs, layers):
        p.text(xx + bw / 2, 17.4, fit(L["code"], step + .5, 6, "code"), 6, ha="center", fontweight="bold")
    y = yA
    for t in order:
        name = "all " + us if t == "*" else w["rename"].get(t, t)
        tail = " (%d)" % n[t]
        p.text(X0 - 1.2, y + RH / 2 - .4, fit("All " + us if t == "*" else name, X0 - 2.5 - p.measure(tail, 6), 6, "group") + tail, 6, ha="right", fontweight="bold" if t == "*" else "normal")
        for xx, L in zip(xs, layers):
            q = xx
            for i, c in enumerate(L["colours"]):
                m = cnt.get((t, L["layer"], i), 0)
                if m:
                    p.rect(q, y, bw * m / n[t], RH - .9, c)
                q += bw * m / n[t]
                Tc.append(dict(group="all" if t == "*" else t, layer=L["layer"], code=L["code"], clusters=m, clusters_in_group=n[t], **{"class": L["labels"][i]}))
            m = cnt.get((t, L["layer"], None), 0)
            if m:
                p.rect(q, y, xx + bw - q, RH - .9, NAG)
            Tc.append(dict(group="all" if t == "*" else t, layer=L["layer"], code=L["code"], clusters=m, clusters_in_group=n[t], **{"class": "not measurable"}))
        y += RH + (1.3 if t == "*" else 0)
    p.text(X0 - 1.2, y + 1, "%s measured" % us, 5.5, MID, ha="right")
    for xx, m in zip(xs, meas):
        p.text(xx + bw / 2, y + 1, "%d" % m, 5.5, MID, ha="center")
    y, kw = yk, (W - 3) / ncol
    for q in range(0, len(layers), ncol):
        for j, L in enumerate(layers[q:q + ncol]):
            a = 2 + j * kw
            p.text(a, y, fit(L["code"], kw - 1, 6.2, "key"), 6.2, gc[L["group"]], fontweight="bold")
            p.text(a, y + 2.5, fit(L["words"], kw - .8, 5.5, "words of a layer"), 5.5)
            for i, (c, s) in enumerate(zip(L["colours"], L["labels"])):
                p.rect(a, y + 4.0 + i * 2.0, 2.6, 1.6, c)
                p.text(a + 3.3, y + 4.85 + i * 2.0, fit(s, kw - 4, 5.5, "class"), 5.5)
        y += 5.6 + 2.0 * kmax[q // ncol] + 2.2
    # B
    from matplotlib.colors import LinearSegmentedColormap
    cm = LinearSegmentedColormap.from_list("", DIVERGING)
    ass = [r for r in cor if r["rho"] is not None]
    sig = [r for r in ass if r["q"] < .05]
    st = max(ass, key=lambda r: abs(r["rho"])) if ass else None
    both = [r for r in sig if r["same_sign"]]
    head("B", 1.2, yB, "Which layers go together", "Spearman \u03c1; %s measured in both layers" % us,
         "%d of %d pairs have q < 0.05." % (len(sig), len(ass)))
    if st:
        p.text(6, yB + 10.4, "Strongest: %s and %s, \u03c1 = %s." % (st["layer_1"], st["layer_2"], ("%.2f" % st["rho"]).replace("-", "\u2212")), 6)
    if both and any(not all(d["sure"][L["layer"]] or d["v"][L["layer"]] is None for L in N) for d in units.values()):
        k = sum(r["same_sign"] == "yes" for r in both)
        p.text(6, yB + 13.8, "Without the less certain values %s keep the sign%s." % ("all" if k == len(both) else "%d of %d" % (k, len(both)), "" if len(both) == len(sig) else "; %d not testable" % (len(sig) - len(both))), 6)
    elif sig and not both:
        p.text(6, yB + 13.8, "Without the less certain values no pair can be tested.", 6)
    bx, by = 11.0, yB + 19
    for r in cor:
        X, Y = bx + r["j"] * cs, by + (r["i"] - 1) * cs
        if r["rho"] is None:
            p.rect(X, Y, cs - .25, cs - .25, NAG)
        elif r["q"] < .05:
            p.rect(X, Y, cs - .25, cs - .25, cm((max(-.8, min(.8, r["rho"])) + .8) / 1.6))
        else:
            p.rect(X, Y, cs - .25, cs - .25, "white", "#c9d0d5", .3)
    for i, L in enumerate(N):
        if i:
            p.text(bx - 1, by + (i - .5) * cs, fit(L["code"], bx - 1.5, 5.5, "code"), 5.5, ha="right")
        if i < len(N) - 1:                                        # the name of a column stands on top of it: no slanted text
            p.text(bx + i * cs + .2, by + (i - .5) * cs, L["code"], 5.5, MID)
    kx, ky = bx + 40, by + 3
    for i in range(60):
        p.rect(kx + i * .3, ky, .32, 1.8, cm(i / 59))
    for v, s in ((0, "\u22120.8"), (9, "0"), (18, "0.8")):
        p.text(kx + v, ky + 3.4, s, 5.5, MID, ha="center")
    p.rect(kx, ky + 5.6, 2.5, 1.8, "white", "#c9d0d5", .3)
    p.text(kx + 3.3, ky + 6.5, "q \u2265 0.05", 5.5, MID)
    if len(ass) < len(cor):
        p.rect(kx, ky + 8.4, 2.5, 1.8, NAG)
        p.text(kx + 3.3, ky + 9.3, "not assessed", 5.5, MID)
    # D
    if checks:
        k = sum(2 * r["confirmed"] >= r["calls"] for r in checks)
        head("D", 1.2, yD, "How well the calls are confirmed", "share of the calls that a second look confirms; black line, control",
             "%d of %d checks confirm%s half of the calls or more." % (k, len(checks), "s" if k == 1 else ""))
        xb, wb = 33.0, 17.0
        for i, r in enumerate(checks):
            y = yD + 11.6 + 2.8 * i
            p.text(1.6, y, fit(r["code"], 6, 5.5, "check"), 5.5, r["colour"] if dark(r["colour"]) else INK, fontweight="bold")
            p.text(8.2, y, fit(r["words"], xb - 9, 5.5, "check"), 5.5)
            p.rect(xb, y - .95, wb, 1.9, "#eef1f3")
            p.rect(xb, y - .95, wb * r["share"], 1.9, r["colour"])
            if r["control"] is not None:
                p.line([xb + wb * r["control"]] * 2, [y - 1.25, y + 1.25], INK, .9)
            s = "%d %%" % ((200 * int(r["confirmed"]) + int(r["calls"])) // (2 * int(r["calls"])))          # whole numbers: no rounding error at a half
            s = "< 50 %" if s == "50 %" and 2 * r["confirmed"] < r["calls"] else s
            s = "< 1 %" if s == "0 %" and r["confirmed"] else "> 99 %" if s == "100 %" and r["confirmed"] < r["calls"] else s
            p.text(xb + wb + 1.2, y, "%s of %s%s" % (s, format(r["calls"], ","), "" if r["control"] is not None else "; no control"), 5.5, MID)
    # C
    code = {L["layer"]: L["code"] for L in layers}
    cx = 79.0
    cw = min(6.0, (W - 1 - cx - (41 if len(R) <= 14 else 35)) / max(1, len(R)))
    tx = W - 1 - cw * len(R)
    lim = "; ".join("%s \u2265 %s" % (code[k], g(v)) for k, v in at_least)
    head("C", cx, yB, w["rows_title"] or "The %s that rank highest" % us, "ranked by %s%s; every value shown" % (", then ".join(code[k] for k in rank), " (%s)" % lim if lim else ""),
         "The first %d of %d %s that could be ranked." % (len(best), pool, us) if len(best) < pool else "All %d %s that could be ranked." % (pool, us))
    for j, L in enumerate(R):
        fs = 5.5 if cw > 4.6 else 5
        while fs > 4.4 and p.measure(L["code"], fs) * 1.08 > cw - .1:          # bold is a little wider
            fs -= .2
        p.text(tx + (j + .5) * cw - .15, yC - 1.6, fit(L["code"], cw + .9, fs, "code of a column"), fs, ha="center", fontweight="bold")
    from matplotlib.patches import Polygon
    any_mark = any_na = False

    def row(sec, i, d, y):
        nonlocal any_mark, any_na
        u = d["unit_id"]
        q = labels.get(u, {})
        name, place = q.get("label") or u, q.get("place", "")
        if q.get("pin"):
            p.pin(cx + 2.4, y + rh / 2, q["pin"], q.get("colour") or "#7b8791", 4.6)
        a = cx + 5
        pw = p.measure(place, 5.2) if place else 0
        p.text(a, y + rh / 2, fit(name, tx - a - pw - 2, 5.6, "name of " + u), 5.6)
        if place:
            p.text(tx - .8, y + rh / 2, place, 5.2, MID, ha="right")
        for j, L in enumerate(R):
            k = L["layer"]
            v, c = d["v"][k], d["k"][k]
            fc = NAG if c is None else L["colours"][c]
            X = tx + j * cw
            p.rect(X, y + .15, cw - .3, rh - .35, fc)
            mk = v is not None and not d["sure"][k]
            if v is None:
                any_na = True
            else:
                s = show(L, v)
                fs = 5.0
                while fs > 4 and p.measure(s, fs) > cw - .3:
                    fs -= .25
                if fs <= 4:
                    audit.append(dict(check="value small", item=u, value=s, detail=k))
                p.text(X + (cw - .3) / 2, y + rh / 2, s, fs, "white" if dark(fc) else INK, ha="center")
            if mk:
                any_mark = True
                p.ax.add_patch(Polygon([(X + cw - .3, y + .15), (X + cw - 1.4, y + .15), (X + cw - .3, y + 1.25)], fc="white", ec=INK, lw=.25, zorder=4))
            Tr.append(dict(section=sec, rank=i, unit_id=u, label=name, note=q.get("note", ""), layer=k, code=L["code"], value="" if v is None else v,
                           state=d["s"][k], mark="less certain" if mk else "", **{"class": "not measurable" if c is None else L["labels"][c]}))
    y = yC
    for i, d in enumerate(best):
        row("ranked", i + 1, d, y)
        y += rh
    if chosen:
        p.text(cx + .6, y + 3.4, w["chosen_title"], 6, fontweight="bold")
        y += 6
        for i, u in enumerate(chosen):
            row("chosen", i + 1, units[u], y)
            y += rh
    y += 2.4
    X = cx + 2
    if any_mark:
        p.ax.add_patch(Polygon([(X + 1.3, y - .7), (X, y - .7), (X + 1.3, y + .6)], fc="white", ec=INK, lw=.3))
        t = p.text(X + 2.2, y, w["mark_words"], 5.5, MID)
        X += 2.2 + p.width(t) + 5
    if any_na:
        p.rect(X, y - .9, 2.5, 1.8, NAG)
        p.text(X + 3.3, y, "not measurable", 5.5, MID)
    for t in notes:
        y += 2.7
        p.text(cx + 2, y, fit(t, W - cx - 3, 5.5, "note"), 5.5, MID)
    return p, Tc, cor, Tr, audit


def rounded(v, n=6):
    return "" if v is None else "%.*g" % (n, v) if isinstance(v, float) else v


def run(a):
    import os

    from . import locusmap as LM
    layers = read_layers(a.layers)
    units = read_values(a.values, layers, a.group_column, {x.strip() for x in a.certain.split(",")})
    names = {L["layer"]: L for L in layers}
    rank = [x.strip() for x in a.rank.split(",") if x.strip()]
    at = []
    for x in a.at_least:
        k, _, v = x.partition("=")
        at.append((k.strip(), num(v, "--at-least " + k)))
    for k in rank + [k for k, _ in at]:
        if k not in names or names[k]["type"] != "number":
            raise LayerError("%s is not a number layer" % k)
    if not rank or any(v is None for _, v in at):
        raise LayerError("--rank needs a layer, --at-least LAYER=NUMBER")
    lab = {}
    if a.labels:
        for r in _read(a.labels):
            if r.get("unit_id") in lab or not r.get("unit_id"):
                raise LayerError("labels: a unit_id is missing or stands twice: %s" % r.get("unit_id"))
            lab[r["unit_id"]] = {k: (r.get(k) or "").strip() for k in ("label", "place", "pin", "colour", "note")}
    ren, have = dict(x.split("=", 1) for x in a.rename if "=" in x), {d["group"] for d in units.values()}
    lost = [x for x in a.rename if "=" not in x] + [k for k in ren if k not in have] + [x for x in a.last_group.split("|") if x and x not in have]
    if lost:
        raise LayerError("--rename / --last-group: %s is no group of the values table" % lost[0])
    chosen = [x.strip() for x in a.chosen.split(",") if x.strip()]
    if not 1 <= a.top <= MOST_ROWS or a.top + len(chosen) > MOST_ROWS:
        raise LayerError("a page holds up to %d clusters in panel C" % MOST_ROWS)
    w = dict(unit=a.unit_word, units=a.units_word, title=a.title, rows_title=a.rows_title, chosen_title=a.chosen_title, rename=ren, mark_words=a.mark_words)
    checks = read_checks(a.checks, layers) if a.checks else []
    p, Tc, cor, Tr, audit = page(units, layers, lab, rank, at, a.top, chosen, w, [x for x in a.last_group.split("|") if x], checks)
    bad = p.check()
    kinds = [f.strip() for f in a.formats.split(",") if f.strip()]
    wrong = [f for f in kinds if f not in p.fig.canvas.get_supported_filetypes()]
    if wrong or not kinds:
        raise LayerError("--formats: %s cannot be written" % (wrong[0] if wrong else "nothing"))
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    files = []
    for f in kinds:
        files.append("%s.%s" % (a.out, f))
        p.fig.savefig(files[-1], dpi=a.dpi)
    for c in cor:
        for k in ("rho", "P", "q", "rho_certain_only"):
            c[k] = rounded(c[k])
    audit += [dict(check=k, item=t, value=u, detail="") for k, t, u in bad]
    audit += [dict(check="label of a cluster that is not in the values table", item=k, value="", detail="") for k in lab if k not in units]
    com = ["hogweave plot clusterlayers %s [EXPERIMENTAL]" % VERSION] + ["%s %s md5 %s" % (k, os.path.basename(getattr(a, k)), LM._md5(getattr(a, k))) for k in ("values", "layers", "labels", "checks") if getattr(a, k)]
    com.append("rank %s; at least %s; an empty value is not measurable, never 0" % (a.rank, " ".join(a.at_least) or "none"))
    for s, rows, cols in (("CLASSES", Tc, CLASS_COLS), ("CORRELATIONS", cor, COR_COLS), ("CLUSTERS", Tr, ROW_COLS), ("AUDIT", audit, ["check", "item", "value", "detail"])):
        files.append("%s_%s.tsv" % (a.out, s))
        LM.write_table(files[-1], rows, cols, comments=com)
    if checks:
        files.append(a.out + "_CHECKS.tsv")
        LM.write_table(files[-1], [dict(r, share=rounded(r["share"]), control=rounded(r["control"])) for r in checks], CHECK_COLS, comments=com)
    return files, units, layers, audit


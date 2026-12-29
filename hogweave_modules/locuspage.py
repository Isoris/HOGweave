"""locuspage: one gene-family locus in two genomes at true scale, with what is known of every copy (29 Dec 2026, port of Fig. 4A of MS2B).

Two tracks on one scale. A box = one copy or gene at its place; above the line = + strand, below = - strand (turned when the track is reversed).
Outside each track one column per copy, in the order of the locus: strips with the given categories and the group; a fine line leads from the gene to its column,
so no copy hides another one. Labels = groups with copies on both tracks. Between the tracks: links; on the outer side: links inside one genome.

COPIES AND LINKS ARE JOINED BY copy_id ONLY. Groups, links, categories and clusters are given; the page decides nothing about them.

SPEC (JSON; paths relative to the spec)
  title, family_word (key of a copy)
  tracks       two of {key, text, contig, start0, end, colour [, italic, reversed]}
  copies       TSV: copy_id, track, start0, end, strand [, class, group, one column per strip]
  classes      optional {class: {text, fill: full | open | hatch}}
  strips       up to 5 of {column, text, values: [{key, text, colour [, pattern: hatch | open]}]}; a value that is not in the list is refused, an empty one is white and in the key as "not given"
  links        optional TSV: copy_a, copy_b, style; the same pair twice is one link
  link_styles  [{key, text [, width, dashed]}]
  groups       optional TSV: group [, label, colour]; without it groups on both tracks become H1, H2 ... in the order of the first track
  genes        optional TSV: track, start0, end, strand, class; gene_classes {class: {text, colour}}
  pairs        optional TSV: start0_a, end_a, start0_b, end_b (neighbour genes with one partner each): two or more in a row = a band. block_gap (bp, default 350000)
  outlines     optional TSV: track, start0, end; outline_text      marks  optional TSV: track, start0, end; mark_text
  width_mm
Coordinates 0-based half-open. A copy that is partly outside the window is cut, one that is outside is refused."""
import json
import math
import os

from . import familycard as FC
from . import locusmap as LM

NAME, VERSION = "locuspage", "0.1.0.dev0"
INK, MID, HAIR, BODY, BAND = "#17252D", "#6b7680", "#c3cbd1", "#2a9d8f", "#8e6bbf"
PAL = ["#d95f02", "#1f78b4", "#e7298a", "#66a61e", "#7b4fb5", "#c9a200", "#a50f2d", "#1b9e77", "#8c510a", "#fb6a4a", "#5c9fd0", "#006d3c", "#9e2f7f", "#7f9a1e", "#3b5fa8", "#f08a24", "#00a5a5", "#b2607a", "#4d4d4d", "#d6336c", "#2b8a3e", "#a37b2c", "#6a51a3", "#e4572e", "#0b7fab", "#93a800", "#c2185b", "#7a5c3e", "#4aa38c", "#8e44ad"]
ONE_SIDE = "#aeb7be"
HT, SH, SG, LEAD, PILL, INNER, LEAST = 2.6, 1.9, .35, 2.6, 3.3, 17.0, .4       # mm: half a track, strip, gap, leader, row of labels, room for the links, smallest box
COPYCOLS = ["copy_id", "track", "contig", "start0", "end", "strand", "class", "group", "label", "colour_hex", "links_between", "links_within", "x_gene_mm", "x_column_mm"]
# colours are written without the leading #: many readers take # as a comment
LINKCOLS = ["copy_a", "copy_b", "style", "where", "group", "label", "colour_hex"]


class LocusError(ValueError):
    pass


def whole(v, what):
    try:
        x = float(v)
    except (TypeError, ValueError):
        x = math.nan
    if not math.isfinite(x) or x != int(x) or x < 0:
        raise LocusError("%s: %r is no position" % (what, v))
    return int(x)


def real(v, what, lo, hi):
    try:
        x = float(v)
    except (TypeError, ValueError):
        x = math.nan
    if not lo <= x <= hi:
        raise LocusError("%s: a number from %g to %g is needed, not %r" % (what, lo, hi, v))
    return x


def yes(v):
    return str(v).strip().lower() in ("yes", "true", "1")


def colour(c, what):
    from matplotlib.colors import is_color_like, to_hex, to_rgba
    if not is_color_like(c) or not to_rgba(c)[3]:
        raise LocusError("%s: %r is no colour" % (what, c))
    return to_hex(c)


def spread(xs, need, lo, hi):
    """places nearest to xs (least squares), order kept, at least need[i] between i and i + 1, inside lo..hi"""
    if not xs:
        return []
    off = [0.0]
    for d in need:
        off.append(off[-1] + d)
    if off[-1] > hi - lo + 1e-9:
        raise LocusError("%d columns or labels need %.0f mm, the page has %.0f: show a smaller window" % (len(xs), off[-1], hi - lo))
    z = []
    for x, o in zip(xs, off):
        z.append([x - o, 1])
        while len(z) > 1 and z[-2][0] > z[-1][0]:
            b, a = z.pop(), z.pop()
            z.append([(a[0] * a[1] + b[0] * b[1]) / (a[1] + b[1]), a[1] + b[1]])
    y = [v for v, k in z for _ in range(k)]
    return [min(max(v, lo), hi - off[-1]) + o for v, o in zip(y, off)]


def bands(pairs, gap):
    """runs of neighbour pairs that follow each other on both tracks in one direction, never more than gap apart -> list of lists"""
    out, cur = [], []
    for p in sorted(pairs):
        if cur:
            da, db = p[0] - cur[-1][0], p[1] - cur[-1][1]
            if da <= gap and abs(db) <= gap and (len(cur) < 2 or (db >= 0) == (cur[-1][1] >= cur[-2][1])):
                cur.append(p)
                continue
            out.append(cur)
        cur = [p]
    return out + ([cur] if cur else [])


def turned(b, T):
    """a block whose order on the second track runs against the first one, as the two tracks are drawn"""
    return len(b) > 1 and ((b[-1][1] < b[0][1]) != (T[0]["rev"] != T[1]["rev"]))


def position(v, span):
    """text of a position; the unit follows the window, so that its two ends never read the same"""
    return "%.2f Mb" % (v / 1e6) if span >= 1e5 else "%s kb" % format(v / 1e3, ",.1f") if span >= 1e3 else "%s bp" % format(v, ",")


def load(path):
    base = os.path.dirname(os.path.abspath(path))
    try:
        with open(path, encoding="utf-8-sig") as fh:
            S = json.load(fh)
    except (OSError, ValueError) as e:
        raise LocusError("spec: cannot be read (%s)" % e)
    if not isinstance(S, dict):
        raise LocusError("spec: not a set of fields")
    inputs = []

    def table(k, need):
        if not S.get(k):
            return []
        f = os.path.join(base, S[k])
        if not os.path.isfile(f):
            raise LocusError("%s: file %s is not there" % (k, S[k]))
        inputs.append("%s %s md5 %s" % (k, os.path.basename(f), LM._md5(f)))
        cols, rows = FC._rows(f)
        miss = [c for c in need if c not in cols]
        if miss:
            raise LocusError("%s: column %s is missing" % (k, miss[0]))
        return rows
    T = S.get("tracks")
    if not isinstance(T, list) or len(T) != 2 or not all(isinstance(t, dict) for t in T):
        raise LocusError("spec: tracks must name two tracks")
    for t in T:
        for k in ("key", "text", "contig", "colour"):
            if not t.get(k):
                raise LocusError("spec: a track has no %s" % k)
        t["start0"], t["end"], t["colour"] = whole(t.get("start0"), "start0 of " + t["key"]), whole(t.get("end"), "end of " + t["key"]), colour(t["colour"], "track " + t["key"])
        t["rev"] = yes(t.get("reversed", ""))
        if t["end"] <= t["start0"]:
            raise LocusError("track %s: start0 must lie before end" % t["key"])
    by = {t["key"]: t for t in T}
    if len(by) < 2:
        raise LocusError("spec: both tracks have the same key")
    if T[0]["colour"] == T[1]["colour"]:
        raise LocusError("spec: both tracks have the same colour")

    def place(r, what, must=True):
        if r["track"] not in by:
            raise LocusError("%s: unknown track %r" % (what, r["track"]))
        r["start0"], r["end"] = whole(r["start0"], what), whole(r["end"], what)
        t = by[r["track"]]
        if r["end"] <= r["start0"]:
            raise LocusError("%s: start0 must lie before end" % what)
        inside = r["start0"] < t["end"] and r["end"] > t["start0"]
        if must and not inside:
            raise LocusError("%s lies outside the window of %s" % (what, t["key"]))
        return inside
    CL = S.get("classes") or {}
    for k, c in CL.items():
        if c.get("fill", "full") not in ("full", "open", "hatch"):
            raise LocusError("classes %s: fill must be full, open or hatch" % k)
    ST = S.get("strips") or []

    def apart(D, used, sign, what):
        look = {}
        for k, c in D.items():
            if k in used and look.setdefault(sign(c), c.get("text") or k) != (c.get("text") or k):
                raise LocusError("%s: %s and %s look the same" % (what, look[sign(c)], c.get("text") or k))
    if len(ST) > 5:
        raise LocusError("spec: up to 5 strips, given %d" % len(ST))
    for s in ST:
        s["map"] = {}
        for v in s.get("values") or []:
            if str(v["key"]) in s["map"]:
                raise LocusError("strip %s: value %s stands twice" % (s["column"], v["key"]))
            s["map"][str(v["key"])] = dict(v, colour=colour(v.get("colour", "white"), "strip " + s["column"]))
        look = {}
        for k, v in s["map"].items():
            q = v.get("pattern") if v.get("pattern") in ("hatch", "open") else v["colour"]
            if look.setdefault(q, v.get("text") or k) != (v.get("text") or k):
                raise LocusError("strip %s: %s and %s look the same" % (s["column"], look[q], v.get("text") or k))
    C = table("copies", ["copy_id", "track", "start0", "end", "strand"] + [s["column"] for s in ST])
    if not C:
        raise LocusError("copies: none")
    ids = {}
    for r in C:
        if not r["copy_id"] or r["copy_id"] in ids:
            raise LocusError("copies: %r is empty or stands twice" % r["copy_id"])
        ids[r["copy_id"]] = r
        place(r, "copy " + r["copy_id"])
        if r.get("contig") and r["contig"] != by[r["track"]]["contig"]:
            raise LocusError("copy %s lies on %s, its track shows %s" % (r["copy_id"], r["contig"], by[r["track"]]["contig"]))
        if r["strand"] not in ("+", "-", "", "."):
            raise LocusError("copy %s: strand %r" % (r["copy_id"], r["strand"]))
        r["group"], r["class"] = r.get("group") or "", r.get("class") or ""
        if CL and r["class"] not in CL:
            raise LocusError("copy %s: class %r is not in the spec" % (r["copy_id"], r["class"]))
        for s in ST:
            if r[s["column"]] and r[s["column"]] not in s["map"]:
                raise LocusError("copy %s: %s %r is not in the spec" % (r["copy_id"], s["column"], r[s["column"]]))
    apart(CL, {r["class"] for r in C}, lambda c: c.get("fill", "full"), "classes")
    C.sort(key=lambda r: (r["start0"], r["end"], r["copy_id"]))
    LS = {str(q["key"]): dict(q) for q in S.get("link_styles") or []}
    for k, q in LS.items():
        q["width"] = real(q.get("width", .6), "width of link style " + k, .1, 4)
    links, seen, other = [], {}, 0
    for r in table("links", ["copy_a", "copy_b", "style"]):
        a, b = r["copy_a"], r["copy_b"]
        if r["style"] not in LS:
            raise LocusError("links: style %r of %s is not in link_styles" % (r["style"], a))
        if a == b:
            raise LocusError("links: %s is linked to itself" % a)
        if a not in ids or b not in ids:
            other += 1
            continue
        k = tuple(sorted((a, b)))
        if k in seen:
            if seen[k] != r["style"]:
                raise LocusError("links: %s and %s are linked with two styles, %s and %s" % (*k, seen[k], r["style"]))
            continue
        seen[k] = r["style"]
        if ids[a]["track"] != T[0]["key"]:
            a, b = b, a
        links.append(dict(copy_a=a, copy_b=b, style=r["style"], where="between" if ids[a]["track"] != ids[b]["track"] else "within"))
    on = {}
    for r in C:
        if r["group"]:
            on.setdefault(r["group"], []).append(r["track"])
    first = [r["group"] for r in sorted((r for r in C if r["track"] == T[0]["key"]), key=lambda r: -r["end"] if T[0]["rev"] else r["start0"])]
    both = [g for g in dict.fromkeys(first) if g and len(set(on[g])) == 2]
    G = {}
    given = {}
    for r in table("groups", ["group"]):
        if not r["group"] or r["group"] in given:
            raise LocusError("groups: %r is empty or stands twice" % r["group"])
        given[r["group"]] = r
    for i, g in enumerate(both):
        r = given.get(g, {})
        G[g] = (r.get("label") or "H%d" % (i + 1), colour(r.get("colour") or PAL[i % len(PAL)], "group " + g))
    if len({v[0] for v in G.values()}) < len(G):
        raise LocusError("groups: two groups on both tracks have the same label")
    GC, genes, cut = S.get("gene_classes") or {}, [], 0
    for r in table("genes", ["track", "start0", "end", "strand", "class"]):
        if r["class"] not in GC:
            raise LocusError("genes: class %r is not in gene_classes" % r["class"])
        if r["strand"] not in ("+", "-", "", "."):
            raise LocusError("genes: strand %r" % r["strand"])
        if r.get("contig") and r["track"] in by and r["contig"] != by[r["track"]]["contig"]:
            raise LocusError("genes: a gene of track %s lies on %s, the track shows %s" % (r["track"], r["contig"], by[r["track"]]["contig"]))
        if place(r, "gene at " + str(r["start0"]), False):
            genes.append(r)
        else:
            cut += 1
    apart(GC, {r["class"] for r in genes}, lambda c: colour(c.get("colour", "#cfd5da"), "gene class"), "gene_classes")
    pairs, cutp = [], 0
    for r in table("pairs", ["start0_a", "end_a", "start0_b", "end_b"]):
        for k in "ab":
            if whole(r["start0_" + k], "pairs") >= whole(r["end_" + k], "pairs"):
                raise LocusError("pairs: start0 must lie before end (%s to %s)" % (r["start0_" + k], r["end_" + k]))
        a, b = ((whole(r["start0_" + k], "pairs") + whole(r["end_" + k], "pairs")) / 2 for k in "ab")
        if T[0]["start0"] <= a <= T[0]["end"] and T[1]["start0"] <= b <= T[1]["end"]:
            pairs.append((a, b))
        else:
            cutp += 1
    iv, told = {}, {"links with a copy that is not on the page": other, "genes outside the window": cut, "neighbour pairs outside the window": cutp}
    for k in ("outlines", "marks"):
        rows = table(k, ["track", "start0", "end"])
        iv[k] = [r for r in rows if place(r, k, False)]
        told[k + " outside the window"] = len(rows) - len(iv[k])
    blocks = []
    for b in bands(pairs, whole(S.get("block_gap", 350000), "block_gap")):
        if len(b) > 1 and (b[0][0] == b[-1][0] or b[0][1] == b[-1][1]):            # all at one place of a track: neither same nor turned order
            blocks += [[q] for q in b]
            told["neighbour pairs at one place of a track, drawn singly because they have no order"] = told.get("neighbour pairs at one place of a track, drawn singly because they have no order", 0) + len(b)
        else:
            blocks.append(b)
    seen = {}
    for g, (_, c) in G.items():
        seen.setdefault(c, []).append(g)
    told["groups that share their colour with another one, told apart by the label"] = sum(len(v) for v in seen.values() if len(v) > 1)
    return dict(S=S, T=T, C=C, ids=ids, CL=CL, ST=ST, LS=LS, links=links, G=G, on=on, GC=GC, genes=genes, blocks=blocks, told=told, inputs=inputs, **iv)


def page(d):
    from matplotlib.patches import FancyBboxPatch, PathPatch
    from matplotlib.path import Path
    S, T, ST = d["S"], d["T"], d["ST"]
    W = real(S.get("width_mm", 183), "width_mm", 120, 260)
    x0, x1 = 22.0, W - 1.5
    scale = (x1 - x0) / max(t["end"] - t["start0"] for t in T)
    per, audit = {t["key"]: [r for r in d["C"] if r["track"] == t["key"]] for t in T}, []
    for t in T:
        w = (t["end"] - t["start0"]) * scale
        t["x"] = x0 + (x1 - x0 - w) / 2
        t["X"] = (lambda v, t=t, w=w: t["x"] + (w - (v - t["start0"]) * scale if t["rev"] else (v - t["start0"]) * scale))
    word = S.get("family_word") or "copy of the family"
    n_strip = len(ST) + 1
    hs = n_strip * SH + (n_strip - 1) * SG
    # ---- columns, labels and brackets need room before the height is known
    for t in T:
        L = sorted(per[t["key"]], key=lambda r: t["X"]((r["start0"] + r["end"]) / 2))
        for r in L:
            r["x"] = t["X"]((min(r["end"], t["end"]) + max(r["start0"], t["start0"])) / 2)
        t["cw"] = min(1.55, (x1 - x0) / max(len(L), 1))
        if t["cw"] < .5:
            raise LocusError("track %s: %d copies are too many for one column each" % (t["key"], len(L)))
        for r, x in zip(L, spread([r["x"] for r in L], [t["cw"]] * (len(L) - 1), x0 + t["cw"] / 2, x1 - t["cw"] / 2)):
            r["xc"] = x
        runs = []
        for r in L:                                                        # copies of one group in a row, others without a label between them allowed
            if r["group"] in d["G"]:
                if runs and runs[-1][0] == r["group"]:
                    runs[-1][1].append(r)
                else:
                    runs.append((r["group"], [r]))
        t["runs"] = runs
        lev = []
        t["own"] = sorted((dict(l, x=sorted((d["ids"][l["copy_a"]]["x"], d["ids"][l["copy_b"]]["x"]))) for l in d["links"] if l["where"] == "within" and d["ids"][l["copy_a"]]["track"] == t["key"]), key=lambda l: l["x"][1] - l["x"][0])
        for l in t["own"]:
            k = next((i for i, q in enumerate(lev) if all(l["x"][1] + .5 < a or l["x"][0] - .5 > b for a, b in q)), None)
            if k is None:
                lev.append([])
                k = len(lev) - 1
            lev[k].append(l["x"])
            l["level"] = k
        t["hb"] = 1.2 + .8 * len(lev) if lev else .8
    p = FC.Page(W, 240)
    for t in T:
        t["words"] = [d["G"][g][0] + ("\u00d7%d" % len(q) if len(q) > 1 else "") for g, q in t["runs"]]
        w = [p.measure(s, 5.6) + 1.5 for s in t["words"]]
        t["ww"] = w
        for tiers in (1, 2, 3, 4):
            need = [max(a, b) / tiers + .5 for a, b in zip(w, w[1:])]
            if sum(need) <= x1 - x0 - (max(w) if w else 0):
                break
        t["tiers"], m = tiers, (max(w) / 2 if w else 0)
        t["lx"] = spread([sum(r["xc"] for r in q) / len(q) for _, q in t["runs"]], need, x0 + m, x1 - m)
    # ---- heights
    top = 11.5
    ya = {}
    ya["pill"] = top + PILL * T[0]["tiers"] if d["G"] else top
    ya["strip"] = ya["pill"] + (LEAD if d["G"] else 0)
    ya["track"] = ya["strip"] + hs + LEAD + T[0]["hb"] + HT                 # line of the first track
    yb = {"track": ya["track"] + 2 * HT + INNER}
    yb["strip"] = yb["track"] + HT + T[1]["hb"] + LEAD
    yb["pill"] = yb["strip"] + hs + (LEAD if d["G"] else 0)
    end = yb["pill"] + (PILL * T[1]["tiers"] if d["G"] else 0)

    def path(pts, c, lw, ls="-", z=3.2):
        p.ax.add_patch(PathPatch(Path(pts), fc="none", ec=c, lw=lw, ls=ls, zorder=z, joinstyle="miter", capstyle="butt"))

    def common(l):
        """group of a link: only when both copies belong to it"""
        a, b = (d["ids"][l[k]]["group"] for k in ("copy_a", "copy_b"))
        return a if a == b else ""

    def cell(x, y, w, v):
        if v is None:
            p.rect(x, y, w, SH, "white", "#aab4bc", .25, 3)
        elif v.get("pattern") == "hatch":
            p.rect(x, y, w, SH, "white", "#7f8a90", .25, 3, hatch="////////")
        elif v.get("pattern") == "open":
            p.rect(x, y, w, SH, "white", INK, .35, 3)
        else:
            p.rect(x, y, w, SH, v["colour"], "none", 0, 3)
    p.text(1, 3.4, "A" if S.get("letter") == "A" else S.get("letter") or "", 9, fontweight="bold")
    s, short = p.fit(S.get("title") or "One locus in two genomes", W - 8, 7.6)
    p.text(5.2 if S.get("letter") else 1, 3.4, s, 7.2, fontweight="bold")
    if short:
        audit.append(dict(check="text shortened", item="title", value=S["title"]))
    nb, nw = (sum(l["where"] == k for l in d["links"]) for k in ("between", "within"))
    linked = {t["key"]: len({c for l in d["links"] if l["where"] == "between" for c in (l["copy_a"], l["copy_b"]) if d["ids"][c]["track"] == t["key"]}) for t in T}
    say = "%d group%s ha%s copies in both." % (len(d["G"]), "" if len(d["G"]) == 1 else "s", "s" if len(d["G"]) == 1 else "ve") if d["on"] else "No groups are given."
    if d["links"]:
        say += " %d link%s between the two (%s), %d inside one." % (nb, "" if nb == 1 else "s", ", ".join("%d of %d copies in %s" % (linked[t["key"]], len(per[t["key"]]), t["text"]) for t in T), nw)
    p.text(5.2 if S.get("letter") else 1, 7.2, say, 5.8)
    for k, (t, y) in enumerate(zip(T, (ya, yb))):
        up, yl, sg = k == 0, y["track"], -1 if k == 0 else 1
        L = per[t["key"]]
        # track
        p.line([t["X"](t["start0"]), t["X"](t["end"])], [yl, yl], t["colour"], .6, 2)
        for o in d["outlines"]:
            if o["track"] == t["key"]:
                a, b = sorted(t["X"](min(max(v, t["start0"]), t["end"])) for v in (o["start0"], o["end"]))
                p.line([a, b], [yl, yl], t["colour"], 1.8, 4)

        def box(r, h, fc, ec="none", lw=0, z=3, hatch=None):
            a, b = sorted(t["X"](min(max(v, t["start0"]), t["end"])) for v in (r["start0"], r["end"]))
            if b - a < LEAST:
                a, b = (a + b) / 2 - LEAST / 2, (a + b) / 2 + LEAST / 2
            plus = (r["strand"] != "-") != t["rev"]
            both = r["strand"] in ("", ".")
            p.rect(a, yl - h if plus or both else yl, b - a, 2 * h if both else h, fc, ec, lw, z, **(dict(hatch=hatch) if hatch else {}))
        for r in d["genes"]:
            if r["track"] == t["key"]:
                box(r, HT * .72, colour(d["GC"][r["class"]].get("colour", "#cfd5da"), "gene class"), z=2.4)
        for r in L:
            f = (d["CL"].get(r["class"]) or {}).get("fill", "full")
            box(r, HT, BODY if f == "full" else "white", BODY, .35 if f != "full" else .15, 3.4, "////////" if f == "hatch" else None)
        for r in d["marks"]:
            if r["track"] == t["key"]:
                a, b = sorted(t["X"](min(max(v, t["start0"]), t["end"])) for v in (r["start0"], r["end"]))
                p.rect(a, yl + (HT + .5 if up else -HT - 1.0), max(b - a, .35), .5, INK, z=3)
        x = 1.0
        yt = yl - 3.1 if up else yl - 3.1
        name = t["text"]
        fs = 6.4 if p.measure(name, 6.4, fontweight="bold") <= x0 - 2 else 5.6
        if p.measure(name, fs, fontweight="bold") > x0 - 1.2:
            raise LocusError("track %s: its text is too long for the left margin; give a shorter one" % t["key"])
        p.text(x, yt, name, fs, t["colour"], fontweight="bold", **(dict(fontstyle="italic") if yes(t.get("italic", "")) else {}))
        p.text(x, yt + 2.9, "%s%s" % (FC.short_contigs([t["contig"]])[t["contig"]], ", reversed" if t["rev"] else ""), 5.8, t["colour"])
        p.text(x, yt + 5.7, "%d copies" % len(L), 5.8, t["colour"])
        yy = yl + (HT + 2.6 if up else -HT - 2.6)
        for v, ha in ((t["start0"], "left"), (t["end"], "right")):
            xx = t["X"](v)
            ha = "left" if xx < (x0 + x1) / 2 else "right"
            p.text(xx, yy, position(v, t["end"] - t["start0"]), 5.5, MID, ha=ha, zorder=7, bbox=dict(fc="white", ec="none", pad=.6))
        # columns: order from the track outwards
        near = y["strip"] + hs if up else y["strip"]                        # edge of the strips towards the track
        rows = ST + [None]
        for i, s in enumerate(rows):
            ys = near + sg * (i * (SH + SG)) - (SH if up else 0)
            sn, short = p.fit(s["text"], x0 - 2.2, 5.6) if s else ("group", False)
            if short and up:
                audit.append(dict(check="text shortened", item="strip", value=s["text"]))
            p.text(x0 - 1.2, ys + SH / 2, sn, 5.6, MID, ha="right")
            for r in L:
                xl = r["xc"] - t["cw"] * .44
                if s:
                    cell(xl, ys, t["cw"] * .88, s["map"].get(r[s["column"]]))
                else:
                    cell(xl, ys, t["cw"] * .88, dict(colour=d["G"][r["group"]][1]) if r["group"] in d["G"] else dict(colour=ONE_SIDE) if r["group"] else None)
        for r in L:
            r["x_gene_mm"], r["x_column_mm"] = "%.2f" % r["x"], "%.2f" % r["xc"]
            r["links_between"] = r["links_within"] = 0
            p.line([r["x"], r["x"], r["xc"], r["xc"]], [yl + sg * HT, yl + sg * (HT + t["hb"]), near - sg * .5, near - sg * .1], HAIR, .28, 1.4)
        for l in t["own"]:
            q = d["LS"][l["style"]]
            c = d["G"].get(common(l), ("", MID))[1]
            e, h = yl + sg * (HT + .15), yl + sg * (HT + .9 + .8 * l["level"])
            path([(l["x"][0], e), (l["x"][0], h), (l["x"][1], h), (l["x"][1], e)], c, .55, (0, (3.4, 1.7)) if yes(q.get("dashed", "")) else "-", 5)
        # labels
        far = y["pill"]
        for i, ((g, q), xl, w, sw) in enumerate(zip(t["runs"], t["lx"], t["ww"], t["words"])):
            c = d["G"][g][1]
            yp = far + sg * PILL * (i % t["tiers"] + .5)
            out = near + sg * hs
            xm = sum(r["xc"] for r in q) / len(q)
            if len(q) > 1:
                p.line([q[0]["xc"] - t["cw"] / 2, q[-1]["xc"] + t["cw"] / 2], [out + sg * .4] * 2, c, .7, 4)
            path([(xm, out + sg * .4), (xm, out + sg * .8), (xl, far - sg * .3), (xl, yp)], c, .35, z=2.5)
            p.ax.add_patch(FancyBboxPatch((xl - w / 2 + .5, yp - .95), w - 1.0, 1.9, boxstyle="round,pad=0.35,rounding_size=0.9", fc=c, ec="none", zorder=5))
            from matplotlib.colors import to_rgb
            r_, g_, b_ = to_rgb(c)
            p.text(xl, yp + .05, sw, 5.6, INK if .3 * r_ + .59 * g_ + .11 * b_ > .62 else "white", ha="center", zorder=6)
    # ---- between the tracks
    e0, e1 = ya["track"] + HT + 1.4, yb["track"] - HT - 1.4
    XA, XB = T[0]["X"], T[1]["X"]
    for b in d["blocks"]:
        if len(b) < 2:
            x, y = XA(b[0][0]), XB(b[0][1])
            path([(x, e0), (x, e0 + .8), (y, e1 - .8), (y, e1)], BAND, .3, z=1.4)
            continue
        a, c = [XA(q[0]) for q in b], [XB(q[1]) for q in b]
        turn = turned(b, T)
        a0, a1, b0, b1, ym = min(a) - .4, max(a) + .4, min(c) - .4, max(c) + .4, (e0 + e1) / 2
        M, Ln, C4 = Path.MOVETO, Path.LINETO, Path.CURVE4
        if turn:                                                   # the two edges cross
            b0, b1 = b1, b0
        p.ax.add_patch(PathPatch(Path([(a0, e0), (a1, e0), (a1, ym), (b1, ym), (b1, e1), (b0, e1), (b0, ym), (a0, ym), (a0, e0)], [M, Ln, C4, C4, C4, Ln, C4, C4, C4]), fc=BAND, ec="none", alpha=.16, zorder=1.1))
    out = []
    for l in d["links"]:
        a, b = d["ids"][l["copy_a"]], d["ids"][l["copy_b"]]
        ga = common(l)
        c = d["G"].get(ga, ("", MID))[1]
        out.append(dict(l, group=ga, label=d["G"].get(ga, ("",))[0], colour_hex=c.lstrip("#")))
        for r in (a, b):
            r["links_" + l["where"]] += 1
        if l["where"] == "between":
            q = d["LS"][l["style"]]
            path([(a["x"], e0 - 1.2), (a["x"], e0), (b["x"], e1), (b["x"], e1 + 1.2)], c, q["width"], (0, (4.2, 2.0)) if yes(q.get("dashed", "")) else "-")
    # ---- scale and key
    y = end + 4.0
    span = max(t["end"] - t["start0"] for t in T)
    e = 10 ** math.floor(math.log10(span / 4))
    bar = max(k * e for k in (1, 2, 5) if k * e <= span / 4)
    unit = "%g Mb" % (bar / 1e6) if bar >= 1e6 else "%g kb" % (bar / 1e3) if bar >= 1e3 else "%g bp" % bar
    p.line([x1 - bar * scale, x1], [y, y], INK, .8)
    kw = p.measure(unit + ", both tracks", 5.8) + 2
    p.text(x1 - bar * scale - 1, y, unit + ", both tracks", 5.8, ha="right")
    st = dict(x=1.0, y=y, right=x1 - bar * scale - kw - 3)

    def entry(draw, w, t, bold=False):
        tw = p.measure(t, 5.7, **(dict(fontweight="bold") if bold else {}))
        if st["x"] > 1 and st["x"] + w + tw > st["right"]:
            st.update(x=1.0, y=st["y"] + 3.1, right=x1)
        if draw:
            draw(st["x"], st["y"])
        p.text(st["x"] + w, st["y"], t, 5.7, fontweight="bold" if bold else "normal")
        st["x"] += w + tw + (1.6 if bold else 3.0)

    def sw(fc, ec="none", lw=0, hatch=None):
        return lambda x, y: p.rect(x, y - .85, 2.4, 1.7, fc, ec, lw, **(dict(hatch=hatch) if hatch else {}))

    def val(v):
        return sw("white", "#7f8a90", .25, "////////") if v.get("pattern") == "hatch" else sw("white", INK, .35) if v.get("pattern") == "open" else sw(v["colour"])
    used = {r["class"] for r in d["C"]}
    if d["CL"]:
        for k, c in d["CL"].items():
            if k in used:
                f = c.get("fill", "full")
                entry(sw(BODY if f == "full" else "white", BODY, .4, "////////" if f == "hatch" else None), 3.2, c.get("text") or k)
    else:
        entry(sw(BODY), 3.2, word)
    entry(None, 0, "(above the line + strand, below \u2212 strand%s%s)" % ("" if not any(t["rev"] for t in T) else "; reversed tracks the other way round" if all(t["rev"] for t in T) else "; %s, reversed, the other way round" % next(t["text"] for t in T if t["rev"]), ", both sides: strand not given" if any(r["strand"] in ("", ".") for r in d["C"] + d["genes"]) else ""))
    for k, c in d["GC"].items():
        if any(r["class"] == k for r in d["genes"]):
            entry(sw(colour(c.get("colour", "#cfd5da"), "gene class")), 3.2, c.get("text") or k)
    if any(len(b) > 1 and not turned(b, T) for b in d["blocks"]):
        entry(sw("#e6dff1"), 3.2, "block of neighbours in the same order")
    if any(turned(b, T) for b in d["blocks"]):
        from matplotlib.patches import Polygon
        entry(lambda x, y: p.ax.add_patch(Polygon([(x, y - .9), (x + 2.6, y - .9), (x, y + .9), (x + 2.6, y + .9)], fc="#cbbde3", ec="none")), 3.4, "crossed: block in turned order")
    if any(len(b) == 1 for b in d["blocks"]):
        entry(lambda x, y: p.line([x, x + 3.6], [y, y], BAND, .4), 4.4, "single neighbour pair")
    if d["marks"]:
        entry(lambda x, y: p.rect(x, y - .25, 2.4, .5, INK), 3.2, S.get("mark_text") or "marked interval")
    if d["outlines"]:
        entry(lambda x, y: p.line([x, x + 3.6], [y, y], T[0]["colour"], 1.8), 4.4, S.get("outline_text") or "cluster")
    if d["on"]:
        entry(None, 0, "Group:", True)
        entry(None, 0, "coloured and labelled, copies in both genomes")
        if any(g not in d["G"] for g in d["on"]):
            entry(sw(ONE_SIDE), 3.2, "in one only")
        entry(sw("white", "#aab4bc", .25), 3.2, "none")
    if d["links"]:
        entry(None, 0, "Links, colour of the group:", True)
        for k, q in d["LS"].items():
            if any(l["style"] == k and l["where"] == "between" for l in d["links"]):
                entry(lambda x, y, q=q: p.line([x, x + 5], [y, y], INK, q["width"], ls=(0, (4.2, 2.0)) if yes(q.get("dashed", "")) else "-"), 5.8, q.get("text") or k)
        within = {l["style"] for l in d["links"] if l["where"] == "within"}
        across = {l["style"] for l in d["links"] if l["where"] == "between"}
        lined = {yes(d["LS"][k].get("dashed", "")) for k in across}
        br = lambda dash: (lambda x, y: path([(x, y + .8), (x, y - .6), (x + 3.4, y - .6), (x + 3.4, y + .8)], INK, .5, (0, (3.4, 1.7)) if dash else "-"))
        alike = set()
        for dash in (False, True):                                  # brackets have one width: styles that would look the same are named together
            ks = [k for k in d["LS"] if k in within and yes(d["LS"][k].get("dashed", "")) == dash]
            names = list(dict.fromkeys(d["LS"][k].get("text") or k for k in ks))
            if len(names) > 1 and set(ks) - across:
                alike |= set(ks)
                entry(br(dash), 4.2, "inside one genome: " + " or ".join(names))
        for k in d["LS"]:                                          # a style that only stands inside: its own sign, unless a line between explains it
            q = d["LS"][k]
            if k in within - across - alike and (q.get("text") or yes(q.get("dashed", "")) not in lined):
                entry(lambda x, y, q=q: path([(x, y + .8), (x, y - .6), (x + 3.4, y - .6), (x + 3.4, y + .8)], INK, .5, (0, (3.4, 1.7)) if yes(q.get("dashed", "")) else "-"), 4.2, q.get("text") or k)
        if within - alike:
            entry(lambda x, y: path([(x, y + .8), (x, y - .6), (x + 3.4, y - .6), (x + 3.4, y + .8)], INK, .5), 4.2, "outer bracket: inside one genome" + (", dashed as between" if any(yes(d["LS"][k].get("dashed", "")) and (k in across or not d["LS"][k].get("text")) for k in within - alike) and True in lined else ""))
    for s in ST:
        entry(None, 0, "%s:" % (s["text"][:1].upper() + s["text"][1:]), True)
        for k, v in s["map"].items():
            if any(r[s["column"]] == k for r in d["C"]):
                entry(val(v), 3.2, v.get("text") or k)
        if any(not r[s["column"]] for r in d["C"]):
            entry(sw("white", "#aab4bc", .25), 3.2, "not given")
    H = st["y"] + 3.0
    if H > 247:
        raise LocusError("the page would be %.0f mm high" % H)
    small = sum((min(r["end"], t["end"]) - max(r["start0"], t["start0"])) * scale < LEAST for t in T for r in per[t["key"]])
    audit += [dict(check="copies narrower than %.1f mm, drawn at that width" % LEAST, item="copies", value=small)] if small else []
    audit += [dict(check="copies cut at the edge of the window", item=r["copy_id"], value=r["track"]) for t in T for r in per[t["key"]] if r["start0"] < t["start0"] or r["end"] > t["end"]]
    audit += [dict(check=k, item="", value=v) for k, v in d["told"].items() if v]
    p.fig.set_size_inches(W / 25.4, H / 25.4)
    p.ax.set_ylim(H, 0)
    p.ax.set_position([0, 0, 1, 1])
    p.h = H
    return p, out, audit


def run(a):
    try:
        d = load(a.spec)
        p, links, audit = page(d)
    except (TypeError, AttributeError, KeyError) as e:
        raise LocusError("spec: a field does not have the form told at the top of locuspage.py (%s: %s)" % (type(e).__name__, e))
    audit += [dict(check=k, item=t, value=u) for k, t, u in p.check()]
    off = [x for x in audit if x["check"] == "outside the page"]
    if off:
        raise LocusError("a text leaves the page, give a shorter one: %s" % off[0]["item"])
    kinds = [f.strip() for f in a.formats.split(",") if f.strip()]
    wrong = [f for f in kinds if f not in p.fig.canvas.get_supported_filetypes()]
    if wrong or not kinds:
        raise LocusError("--formats: %s cannot be written" % (wrong[0] if wrong else "nothing"))
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    files = ["%s.%s" % (a.out, f) for f in kinds]
    for f in files:
        p.fig.savefig(f, dpi=a.dpi)
    con = {t["key"]: t["contig"] for t in d["T"]}
    st = [s["column"] for s in d["ST"]]
    C = [dict(r, contig=con[r["track"]], label=d["G"].get(r["group"], ("", ""))[0], colour_hex=d["G"].get(r["group"], ("", ""))[1].lstrip("#")) for t in d["T"] for r in d["C"] if r["track"] == t["key"]]
    com = ["hogweave plot locuspage %s [EXPERIMENTAL]" % VERSION] + d["inputs"] + ["copies and links are joined by copy_id; groups, links and categories are given, not decided here"]
    for s, rows, cols in (("COPIES", C, COPYCOLS + st), ("LINKS", links, LINKCOLS), ("AUDIT", audit, ["check", "item", "value"])):
        files.append("%s_%s.tsv" % (a.out, s))
        LM.write_table(files[-1], [{k: r.get(k, "") for k in cols} for r in rows], cols, comments=com)
    return files, d, C, links, audit

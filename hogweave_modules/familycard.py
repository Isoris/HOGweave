"""familycard: family locus cards (port of Extended Data Fig. 8 of MS2B, 28 Dec 2026; read, not imported; lane WL142 MS25).

One card per family: the copies of one, two or more haplotypes at their true positions, strand arrows spread so that they never overlap,
arrow colour = ancestral group inside the card, links between haplotypes (solid = supported, dashed = not), relative dosage of a cohort as
squares, the domains of the longest protein to scale. Tables in, figure and companion tables out; nothing biological is computed here.

COPIES AND LINKS ARE JOINED BY copy_id ONLY. No name, symbol or description places or joins anything; the description is printed text.

copies   copy_id, family, haplotype, contig, start0, end, strand [, group, cluster, description, reading, dosage_median, n_low, n_samples; other columns
         are carried to the companion table]. 0-based half-open. group blank = no group (white arrow). cluster blank = not in a cluster.
         reading: readable | unreadable | not_assessed (blank = not_assessed). A copy that is not_assessed gets NO square; an unreadable one a
         hatched square; a missing number is never drawn as 0.
links    copy_a, copy_b, support (supported | unsupported | contradicted) [, grade, ...]
         contradicted = the evidence speaks against the link: it is drawn dotted and never makes two clusters "matched"
domains  copy_id, protein_length, accession, start, end (residues, 1-based inclusive) [, name]
styles   accession, name [, colour]: common name and colour of domains (several accessions may share one name)
cards    family [, title, explanation, mark (short text beside the id, such as a mobile element), pin, colour, section, section_explanation]: order, titles and sections of a page; the family id stays beside a title

What is drawn as one panel: a cluster of the first haplotype with the clusters of the other haplotypes that share most links with it; clusters
without links stand side by side by size, and the card then says 'cluster', not 'matched'. A haplotype without a cluster in the panel
shows its largest run of copies (neighbours within --run-gap) as a dashed track. Every other copy of the family is counted at the right and
listed in the companion table: no copy is left out silently."""
import collections
import itertools
import math
import os
import re
import urllib.parse

from . import figstyle as S

NAME = "familycard"
VERSION = "0.1.0.dev0"
INK, MID, HAIR, LOW, LOW_TEXT, ONE, EDGE = "#17252D", "#6b7680", "#c9d0d5", "#f28e1c", "#c25e00", "#9aa5ae", "#54636c"
HAP_COLOURS = ["#2f7fc1", "#d9482f", "#7a6a2f", "#6b479c", "#148f77", "#8c510a"]
GROUPS = ["#1b9e77", "#7b4fb5", "#5a9e1f", "#d81b78", "#8c510a", "#3b3b3b", "#2ba3cf", "#b5a100"]
DOMAINS = ["#148f77", "#b8860b", "#d98cb8", "#b5563c", "#4a7fd6", "#4a4a8a", "#7a6a2f", "#8e44ad", "#5d7a3a", "#a04a6a", "#3b8ea5", "#8a6d3b"]
OTHER_DOMAIN = "#b9c1c7"
DOSE = ([0.25, 0.5, 1, 1.5, 2], ["#cfe1f2", "#94c0e2", "#3f86c4", "#1c5796", "#0c2d57"])
READINGS = ("readable", "unreadable", "not_assessed")
SUPPORT = ("supported", "unsupported", "contradicted")
LINE = dict(supported=("solid", "-", 0.95), unsupported=("dashed", (0, (2.2, 1.3)), 0.7), contradicted=("dotted", (0, (0.7, 1.5)), 0.6))
MIN_ARROW, GAP, FS, FS_S = 1.9, 0.28, 5.8, 5.5
AA_MM = 0.022
COMPANION = ["family", "panel", "copy_id", "haplotype", "contig", "start0", "end", "strand", "group", "group_colour_hex", "cluster", "drawn_as", "track_reversed", "arrow_points", "x_arrow_mm", "x_position_mm",
             "y_arrow_mm", "reading", "dosage_median", "n_low", "n_samples", "square", "links_drawn"]
LINKCOLS = ["family", "panel", "copy_a", "copy_b", "support", "grade", "line", "colour_hex"]        # written without the leading #: many readers take # as a comment
AUDITCOLS = ["family", "check", "item", "value", "detail"]


class CardError(ValueError):
    pass


# ------------------------------------------------------------------------------------------------------------------ tables
def _rows(path):
    import csv
    with open(path, encoding="utf-8-sig", newline="") as fh:
        top = next((x for x in fh if not x.startswith("#")), None)          # comment lines stand above the header; below it a # is data
        rd = csv.DictReader(itertools.chain([top] if top else [], fh), delimiter="\t", quoting=csv.QUOTE_NONE)
        out = list(rd)
    if rd.fieldnames is None:
        raise CardError("%s: no header" % path)
    if any(None in r or None in r.values() for r in out):
        raise CardError("%s: a row does not have as many fields as the header" % path)
    return rd.fieldnames, out


def _need(cols, names, what):
    m = [c for c in names if c not in cols]
    if m:
        raise CardError("%s: column(s) %s missing" % (what, ", ".join(m)))


def _num(v, what, cid):
    if v is None or str(v).strip() == "":
        return None
    try:
        x = float(v)
    except ValueError:
        x = float("nan")
    if not math.isfinite(x) or x < 0:
        raise CardError("%s of %s is not a number >= 0: %r" % (what, cid, v))
    return x


def _int(v, what, cid):
    x = _num(v, what, cid)
    if x is None or x != int(x):
        raise CardError("%s of %s is not a whole number: %r" % (what, cid, v))
    return int(x)


def read_copies(path):
    cols, rows = _rows(path)
    _need(cols, ["copy_id", "family", "haplotype", "contig", "start0", "end", "strand"], "copies")
    out = {}
    for r in rows:
        c = r["copy_id"]
        if not c or not r["family"] or not r["haplotype"] or not r["contig"]:
            raise CardError("copies: a row without copy_id, family, haplotype or contig (copy_id %r)" % c)
        if c in out:
            raise CardError("copies: copy_id %s occurs twice" % c)
        r["start0"], r["end"] = _int(r["start0"], "copies: start0", c), _int(r["end"], "copies: end", c)
        if not 0 <= r["start0"] < r["end"]:
            raise CardError("copies: %s has start0 %d, end %d" % (c, r["start0"], r["end"]))
        if r["strand"] not in ("+", "-"):
            raise CardError("copies: strand of %s is %r (+ or -)" % (c, r["strand"]))
        for k in ("group", "cluster", "description"):
            r[k] = (r.get(k) or "").strip()
        r["reading"] = (r.get("reading") or "").strip() or "not_assessed"
        if r["reading"] not in READINGS:
            raise CardError("copies: reading of %s is %r (%s)" % (c, r["reading"], " | ".join(READINGS)))
        for k in ("dosage_median", "n_low", "n_samples"):
            r[k] = _num(r.get(k), k, c)
            if k != "dosage_median" and r[k] is not None:
                r[k] = _int(r[k], "copies: " + k, c)
        if r["reading"] == "readable":
            if None in (r["dosage_median"], r["n_low"], r["n_samples"]) or not r["n_samples"]:
                raise CardError("copies: %s is readable but dosage_median, n_low or n_samples is missing" % c)
            if r["n_low"] > r["n_samples"]:
                raise CardError("copies: %s has n_low above n_samples" % c)
        out[c] = r
    if not out:
        raise CardError("copies: no row")
    cl = {}
    for r in out.values():
        if r["cluster"] and cl.setdefault(r["cluster"], (r["family"], r["haplotype"], r["contig"])) != (r["family"], r["haplotype"], r["contig"]):
            raise CardError("copies: cluster %s holds copies of two families, haplotypes or contigs" % r["cluster"])
    return out


def read_links(path, copies):
    cols, rows = _rows(path)
    _need(cols, ["copy_a", "copy_b", "support"], "links")
    seen, out, left = set(), [], collections.Counter()
    for r in rows:
        a, b = copies.get(r["copy_a"]), copies.get(r["copy_b"])
        if r["support"] not in SUPPORT:
            raise CardError("links: support is %r (%s)" % (r["support"], " | ".join(SUPPORT)))
        if a is None or b is None:
            left["a copy of the link is not in the copies table"] += 1
        elif a["family"] != b["family"]:
            left["the two copies are in different families"] += 1
        elif a["haplotype"] == b["haplotype"]:
            left["the two copies are in one haplotype"] += 1
        else:
            k = frozenset((r["copy_a"], r["copy_b"]))
            if k in seen:
                raise CardError("links: %s and %s are linked twice" % (r["copy_a"], r["copy_b"]))
            seen.add(k)
            out.append(r)
    return out, left


def read_domains(path, copies):
    cols, rows = _rows(path)
    _need(cols, ["copy_id", "protein_length", "accession", "start", "end"], "domains")
    out = collections.defaultdict(list)
    for r in rows:
        if r["copy_id"] in copies:
            n, a, b = (_int(r[k], "domains: " + k, r["copy_id"]) for k in ("protein_length", "start", "end"))
            if not 1 <= a <= b <= n:
                raise CardError("domains: %s %s has %d-%d in a protein of %d" % (r["copy_id"], r["accession"], a, b, n))
            out[r["copy_id"]].append((n, r["accession"], a, b, r.get("name") or ""))
    return out


def read_styles(path):
    cols, rows = _rows(path)
    _need(cols, ["accession", "name"], "styles")
    return {r["accession"]: (r["name"], r.get("colour") or "") for r in rows}


def read_cards(path, families):
    cols, rows = _rows(path)
    _need(cols, ["family"], "cards")
    for r in rows:
        if r["family"] not in families:
            raise CardError("cards: family %s is not in the copies table" % r["family"])
    d = [f for f, n in collections.Counter(r["family"] for r in rows).items() if n > 1]
    if d:
        raise CardError("cards: family %s occurs twice" % d[0])
    return rows


# --------------------------------------------------------------------------------------------------------------- panels
def common_name(copies):
    """plain explanation from the descriptions of the copies (printed text only, never a key)"""
    d = [urllib.parse.unquote(c["description"]) for c in copies if c["description"]]
    if not d:
        return "no description given"
    un = [x for x in d if re.match(r"(?i)uncharacteri[sz]ed|hypothetical", x)]
    if len(un) * 2 > len(d):
        return "mostly unnamed"
    n = collections.Counter(x for x in d if x not in un).most_common()
    top = sorted((x for x, k in n if k == n[0][1]))[0]
    return top if n[0][1] * 2 >= len(d) else "names differ, most often " + top


def runs(cs, gap):
    """copies of one contig whose neighbours are within gap -> list of runs"""
    out = []
    for c in sorted(cs, key=lambda c: (c["contig"], c["start0"], c["end"], c["copy_id"])):
        if out and out[-1][-1]["contig"] == c["contig"] and c["start0"] - max(x["end"] for x in out[-1]) <= gap:
            out[-1].append(c)
        else:
            out.append([c])
    return out


def panels(copies, links, haps, run_gap=500000):
    """copies and links of ONE family -> list of dict(tracks {hap: [copies]}, clustered {hap: bool}, matched, other {hap: [copies]}, links)"""
    by = {c["copy_id"]: c for c in copies}
    cl = {h: collections.OrderedDict() for h in haps}
    for c in sorted(copies, key=lambda c: (c["contig"], c["start0"], c["copy_id"])):
        if c["cluster"]:
            cl[c["haplotype"]].setdefault(c["cluster"], []).append(c)
    for h in haps:
        cl[h] = collections.OrderedDict(sorted(cl[h].items(), key=lambda k: (-len(k[1]), k[0])))
    n = collections.Counter()
    for r in links:
        a, b = by[r["copy_a"]], by[r["copy_b"]]
        if a["cluster"] and b["cluster"] and r["support"] != "contradicted":
            n[a["cluster"], b["cluster"]] += 1
            n[b["cluster"], a["cluster"]] += 1
    out, used = [], set()
    order = [(h, k) for h in haps for k in cl[h]]
    for h, k in order:                                             # linked clusters first, largest cluster of the first haplotype first
        if k in used:
            continue
        p = {h: k}
        for g in haps:
            if g == h:
                continue
            best = sorted(((-sum(n[x, y] for x in p.values()), y) for y in cl[g] if y not in used), key=lambda t: t)
            if best and best[0][0] < 0:
                p[g] = best[0][1]
        if len(p) > 1:
            used |= set(p.values())
            out.append((p, True))
    rest = {h: [k for k in cl[h] if k not in used] for h in haps}
    while any(rest.values()):                                      # clusters without a link that counts: shown side by side, never called matched
        p = {h: rest[h].pop(0) for h in haps if rest[h]}
        out.append((p, False))
    if not out:
        out = [({}, False)]
    shown, res = set(), []
    for p, m in out:
        t = {h: list(cl[h][k]) for h, k in p.items()}
        shown |= {c["copy_id"] for x in t.values() for c in x}
        res.append(dict(tracks=t, clustered={h: h in p for h in haps}, clusters=dict(p), matched=m))
    linked = {x for r in links if r["support"] != "contradicted" for x in (r["copy_a"], r["copy_b"])}
    for h in haps:                                                 # a haplotype without a cluster in the FIRST panel: its largest run, dashed
        if h not in res[0]["tracks"]:
            fr = [c for c in copies if c["haplotype"] == h and c["copy_id"] not in shown]
            if fr:
                r = sorted(runs(fr, run_gap), key=lambda r: (-len(r), -sum(c["copy_id"] in linked for c in r), r[0]["contig"], r[0]["start0"]))[0]
                res[0]["tracks"][h] = r
                shown |= {c["copy_id"] for c in r}
    for i, p in enumerate(res):
        p["other"] = {h: [c for c in sorted(copies, key=lambda c: (c["contig"], c["start0"])) if c["haplotype"] == h and c["copy_id"] not in shown] if i == 0 else [] for h in haps}
        ids = {c["copy_id"] for x in p["tracks"].values() for c in x}
        p["links"] = [r for r in links if r["copy_a"] in ids and r["copy_b"] in ids]
        p["index"], p["of"] = i + 1, len(res)
    return res


def group_colours(copies, haps):
    """ancestral group -> colour, in genomic order of the haplotypes; a group with one copy is grey; more groups than colours -> the smallest are grey-edged"""
    n = collections.Counter(c["group"] for c in copies if c["group"])
    first = {}
    for c in sorted(copies, key=lambda c: (haps.index(c["haplotype"]), c["contig"], c["start0"], c["copy_id"])):
        if c["group"]:
            first.setdefault(c["group"], len(first))
    several = sorted((g for g in n if n[g] > 1), key=lambda g: (-n[g], first[g]))
    keep = sorted(several[:len(GROUPS)], key=lambda g: first[g])
    col = {g: GROUPS[i] for i, g in enumerate(keep)}
    more = several[len(GROUPS):]
    for g in n:
        col.setdefault(g, ONE)
    return col, more


def spread(centre, width, lo, hi, gap=GAP):
    """least movement so that intervals do not overlap (pool adjacent violators), inside [lo, hi]; order is kept"""
    import numpy as np
    c, w = np.asarray(centre, float), np.asarray(width, float)
    if w.sum() + gap * (len(w) - 1) > hi - lo + 1e-9:
        raise CardError("%d arrows do not fit in %.1f mm" % (len(w), hi - lo))
    off = np.concatenate([[0], np.cumsum((w[:-1] + w[1:]) / 2 + gap)])
    bl = []
    for k in c - off:
        bl.append([k, 1])
        while len(bl) > 1 and bl[-2][0] > bl[-1][0]:
            b, a = bl.pop(), bl.pop()
            bl.append([(a[0] * a[1] + b[0] * b[1]) / (a[1] + b[1]), a[1] + b[1]])
    v = np.concatenate([[a] * n for a, n in bl])
    return np.clip(v, lo + w[0] / 2, hi - w[-1] / 2 - off[-1]) + off


def arrow_widths(true, room, gap=GAP, least=MIN_ARROW):
    """true widths with a minimum; when they do not fit, first the minimum, then the long arrows give way"""
    import numpy as np
    t = np.asarray(true, float)
    free = room - gap * (len(t) - 1)
    m = min(least, free / len(t) * 0.999)
    if m <= 0.25:
        raise CardError("%d copies do not fit in %.0f mm; give the card more width" % (len(t), room))
    w = np.maximum(t, m)
    if w.sum() > free:
        x = w - m
        w = m + x * max(0.0, (free - m * len(t)) / x.sum()) * 0.999
    return w


def crossings(links, xa, xb):
    n, L = 0, [(xa[a], xb[b]) for a, b in links]
    for i, (a, b) in enumerate(L):
        n += sum((a - c) * (b - d) < 0 for c, d in L[i + 1:])
    return n


def orientation(panel, haps):
    """hap -> reversed?; the first track is as stored, every later one is turned when that gives fewer crossing links to the tracks above"""
    mid = {c["copy_id"]: (c["start0"] + c["end"]) / 2 for t in panel["tracks"].values() for c in t}
    hap = {c["copy_id"]: h for h, t in panel["tracks"].items() for c in t}
    rev, done = {}, []
    for h in haps:
        if h not in panel["tracks"]:
            continue
        k = [0, 0]
        for g in done:
            l = [(r["copy_a"], r["copy_b"]) if hap[r["copy_a"]] == g else (r["copy_b"], r["copy_a"]) for r in panel["links"] if r["support"] != "contradicted" and {hap[r["copy_a"]], hap[r["copy_b"]]} == {g, h}]
            sg = -1 if rev[g] else 1
            for s in (0, 1):
                k[s] += crossings(l, {x: sg * mid[x] for x, _ in l}, {y: (-mid[y] if s else mid[y]) for _, y in l})
        rev[h] = k[1] < k[0]
        done.append(h)
    return rev


# --------------------------------------------------------------------------------------------------------------- drawing
def dose_colour(d):
    import numpy as np
    from matplotlib.colors import to_hex, to_rgb
    rgb = [to_rgb(c) for c in DOSE[1]]
    return to_hex([float(np.interp(d, DOSE[0], [c[i] for c in rgb])) for i in range(3)])


class Page:
    """drawing surface in mm from the top left; keeps every text for the overlap check"""

    def __init__(self, w, h):
        S.setup()
        self.fig = S.new_figure(w, h)
        self.fig.set_dpi(300)
        import matplotlib
        matplotlib.rcParams["hatch.linewidth"] = 0.35
        self.w, self.h = w, h
        self.ax = S.canvas_mm(self.fig, 0, 0, w, h)
        self.r = self.fig.canvas.get_renderer()
        self.texts = []

    def text(self, x, y, s, fs=FS, c=INK, ha="left", va="center", **k):
        k.setdefault("parse_math", False)                                 # a $ in a name is a $
        t = self.ax.text(x, y, s, fontsize=fs, color=c, ha=ha, va=va, **k)
        self.texts.append(t)
        return t

    def width(self, t):
        return t.get_window_extent(self.r).width / self.fig.dpi * 25.4

    def measure(self, s, fs=FS, **k):
        k.setdefault("parse_math", False)
        t = self.ax.text(0, 0, s, fontsize=fs, **k)
        w = self.width(t)
        t.remove()
        return w

    def rect(self, x, y, w, h, fc, ec="none", lw=0, z=2, **k):
        from matplotlib.patches import Rectangle
        self.ax.add_patch(Rectangle((x, y), w, h, fc=fc, ec=ec, lw=lw, zorder=z, **k))

    def line(self, x, y, c=INK, lw=0.5, z=3, **k):
        self.ax.plot(x, y, color=c, lw=lw, zorder=z, solid_capstyle="butt", **k)

    def hatch(self, x, y, w, h):
        self.rect(x, y, w, h, "white", "#7f8a90", 0.3, hatch="///////")

    def arrow(self, x, y, w, h, right, fc, ec):
        from matplotlib.patches import Polygon
        hd = min(w * 0.5, 0.9)
        a, b = (x, x + w) if right else (x + w, x)
        s = 1 if right else -1
        self.ax.add_patch(Polygon([(a, y), (b - s * hd, y), (b, y + h / 2), (b - s * hd, y + h), (a, y + h)], fc=fc, ec=ec, lw=0.5, zorder=5, joinstyle="miter"))

    def row(self, x, y, parts, fs=FS, sp=1.0, ha="left"):
        t = [self.text(x, y, s, fs, c, fontweight=w) for s, c, w in parts]
        ws = [self.width(k) for k in t]
        x0 = x if ha == "left" else x - sum(ws) - sp * (len(t) - 1)
        for k, w in zip(t, ws):
            k.set_x(x0)
            x0 += w + sp
        return x0 - sp

    def fit(self, s, room, fs=FS):
        """text cut to the room, with an ellipsis"""
        if self.measure(s, fs) <= room:
            return s, False
        while s and self.measure(s + "…", fs) > room:
            s = s[:-1]
        return s.rstrip(" ,;-") + "…", True

    def pin(self, x, y, t, c, fs=5.6):
        self.texts.append(self.ax.annotate(t, (x, y), xytext=(0, -0.15), textcoords="offset points", ha="center", va="center", fontsize=fs, fontweight="bold", color="white", zorder=6, annotation_clip=False,
                                           bbox=dict(boxstyle="circle,pad=.18" if len(t) < 2 else "circle,pad=.1", fc=c, ec=INK, lw=0.4)))

    def check(self):
        """text outside the page or two texts over each other -> list of (kind, text, text)"""
        self.fig.canvas.draw()
        q = [(t, t.get_window_extent(self.r)) for t in self.texts if t.get_text().strip()]
        fb, k, out = self.fig.bbox, self.fig.dpi / 100.0, []
        for i, (t, b) in enumerate(q):
            if b.x0 < fb.x0 - k or b.x1 > fb.x1 + k or b.y0 < fb.y0 - k or b.y1 > fb.y1 + k:
                out.append(("outside the page", t.get_text(), ""))
            for u, d in q[i + 1:]:
                if min(b.x1, d.x1) - max(b.x0, d.x0) > 0.4 * k and min(b.y1, d.y1) - max(b.y0, d.y0) > 0.6 * k:
                    out.append(("overlap", t.get_text(), u.get_text()))
        return out


def short_contigs(names):
    """names of the contigs without their shared prefix up to the last '_' (display only); the full name is in the companion table"""
    s = {n: n.split("_")[-1] for n in names}
    return s


def natural_width(card, page_w):
    n = max([len(t) for p in card["panels"] for t in p["tracks"].values()] + [1])
    return min(page_w, max(44.0, 22.0 + 5.6 * n))


def label_tiers(xs, half, tiers=2):
    """tier (0, 1, ...) per label so that labels of one tier do not touch; None = no room"""
    last, out = [-1e9] * tiers, []
    for x in xs:
        k = next((i for i in range(tiers) if x - half >= last[i]), None)
        if k is not None:
            last[k] = x + half
        out.append(k)
    return out


class Drawer:
    def __init__(self, page, haps, hap_colour, dom, styles, contig_name, run_gap):
        self.p, self.haps, self.hc, self.dom, self.styles, self.cn = page, haps, hap_colour, dom, styles, contig_name
        self.rec, self.links, self.audit = [], [], []
        self.domcol = collections.OrderedDict()
        self.used = collections.Counter()

    def dstyle(self, acc, name):
        nm, col = self.styles.get(acc, (name or acc, ""))
        if nm not in self.domcol:
            free = [c for c in DOMAINS if c not in self.domcol.values()]
            self.domcol[nm] = col or (free[0] if free else OTHER_DOMAIN)
        return self.domcol[nm]

    def layout(self, card, pn, w):
        """geometry that needs the width: arrow widths and places per track, height of the panel"""
        haps = [h for h in self.haps if h in pn["tracks"]]
        side = 0.0
        for h in haps:
            o = pn["other"][h]
            if len(o) == 1:
                side = max(side, 3.4 + self.p.measure(self.cn[o[0]["contig"]], FS_S))
            elif o:
                side = max(side, 1.2 + self.p.measure("+%d elsewhere" % len(o), FS_S))
        lab = max([6.4] + [self.p.measure(h, FS, fontweight="bold") + 4.4 for h in haps] + [self.p.measure(self.cn[pn["tracks"][h][0]["contig"]], FS_S) + 1.6 for h in haps])
        x0, x1 = lab + 0.4, w - (side + 0.6 if side else 0)
        span = {h: max(c["end"] for c in pn["tracks"][h]) - min(c["start0"] for c in pn["tracks"][h]) for h in haps}
        sc = (x1 - x0 - 0.6) / max(span.values())
        rev, g = orientation(pn, haps), {}
        for i, h in enumerate(haps):
            t = pn["tracks"][h]
            o, wd = min(c["start0"] for c in t), span[h] * sc
            s0 = x0 + (x1 - x0 - wd) / 2
            X = (lambda b, o=o, s0=s0, L=span[h]: s0 + (o + L - b) * sc) if rev[h] else (lambda b, o=o, s0=s0: s0 + (b - o) * sc)
            t = sorted(t, key=lambda c: (X((c["start0"] + c["end"]) / 2), c["copy_id"]))
            ce = [X((c["start0"] + c["end"]) / 2) for c in t]
            aw = arrow_widths([(c["end"] - c["start0"]) * sc for c in t], x1 - x0 + 0.6)
            nx = spread(ce, aw, x0 - 0.4, x1 + 0.2)
            low = [k for k, c in enumerate(t) if c["reading"] == "readable" and c["n_low"]]
            txt = {k: "%d/%d" % (t[k]["n_low"], t[k]["n_samples"]) for k in low}
            tw = max([self.p.measure(s, FS_S, fontweight="bold") for s in txt.values()] or [0])
            flat = label_tiers([nx[k] for k in low], tw / 2 + 0.25, 2)
            tiers = flat
            if None in flat:                                     # dense: the number alone (the key says 'of n'), on up to five lines; never upright text
                n_ = {t[k]["n_samples"] for k in low}
                if len(n_) == 1:
                    txt = {k: "%d" % t[k]["n_low"] for k in low}
                    tw = max(self.p.measure(s, FS_S, fontweight="bold") for s in txt.values())
                tiers = label_tiers([nx[k] for k in low], tw / 2 + 0.2, 5)
            g[h] = dict(t=t, ce=ce, aw=aw, nx=nx, s0=s0, wd=wd, rev=rev[h], X=X, txt=txt, tw=tw, tier=dict(zip(low, tiers)), above=(i == 0 or i < len(haps) - 1),
                        dose=any(c["reading"] != "not_assessed" for c in t + pn["other"][h]))
        y = 7.0
        for h in haps:
            q = g[h]
            q["lab_h"] = (max([k for k in q["tier"].values() if k is not None] or [0]) + 1) * 1.95 if q["txt"] else 0
            if q["above"]:
                y += (q["lab_h"] + 2.5 if q["dose"] else 0) + 3.1
                q["y"] = y
                y += 4.6 if len(haps) == 2 else 3.4
            else:
                q["y"] = y
                y += 3.0 + (2.5 + q["lab_h"] if q["dose"] else 0)
        if len(haps) == 1:
            y -= 1.8
        return dict(haps=haps, g=g, side=side, x0=x0, x1=x1, sc=sc, h=y + 1.6)

    def tile(self, c, x, w, y, q, k):
        """square of the dosage at y (top); returns the state drawn"""
        p = self.p
        if c["reading"] == "not_assessed":
            return "none: not assessed"
        if c["reading"] == "unreadable":
            p.hatch(x, y, w, 1.9)
            return "hatched: not readable"
        p.rect(x, y, w, 1.9, dose_colour(c["dosage_median"]))
        p.rect(x, y, w, 1.9 * c["n_low"] / c["n_samples"], LOW, z=3)
        p.rect(x, y, w, 1.9, "none", EDGE, 0.3, z=4)
        if c["n_low"]:
            s = (q or {}).get("txt", {}).get(k) or "%d/%d" % (c["n_low"], c["n_samples"])
            t = q["tier"].get(k, 0) if q else 0
            if t is None:
                self.audit.append(dict(family=c["family"], check="label not printed", item=c["copy_id"], value=s, detail="no room; the number is in the companion table"))
            else:
                off = 1.15 + 1.95 * t
                p.text(x + w / 2, y - off if (q is None or q["above"]) else y + 1.9 + off, s, FS_S, LOW_TEXT, ha="center", fontweight="bold")
        return "dosage"

    def panel(self, card, pn, x, y, w, L=None):
        p, fam = self.p, card["family"]
        L = L or self.layout(card, pn, w)
        cs, col = card["copies"], card["colours"]
        T = lambda c: col.get(c["group"]) if c["group"] else None
        # header: id, explanation, counts, domains of the longest protein
        dx = 0.4
        if card.get("pin"):
            p.pin(x + 1.5, y, card["pin"], card.get("colour") or MID)
            dx = 3.7
        head, cut = card.get("label") or card.get("title") or fam, False
        if head != fam:
            more = (1.4 + p.measure(fam, FS_S) if not card.get("label") else 0) + (1.4 + p.measure("cluster set %d of %d" % (pn["index"], pn["of"]), FS_S) if pn["of"] > 1 else 0)
            more += 1.4 + p.measure(card["mark"], FS_S) if card.get("mark") else 0
            head, cut = p.fit(head, max(6.0, 0.9 * (w - dx - more) - (6.0 if pn["index"] == 1 and any(c in self.dom for c in card["by"]) else 1.0)), 6)          # 0.9: bold text is wider than its measure
        t = p.text(x + dx, y, head, 6, fontweight="bold")
        hx = x + dx + p.width(t)
        if cut:
            self.audit.append(dict(family=fam, check="title shortened", item=card.get("label") or card["title"], value=head, detail=""))
        if card.get("title") and not card.get("label"):                      # a title never replaces the family id
            t = p.text(hx + 1.2, y, fam, FS_S, MID)
            hx += 1.2 + p.width(t)
        if card.get("mark"):
            t = p.text(hx + 1.2, y, card["mark"], FS_S, LOW_TEXT)
            hx += 1.2 + p.width(t)
        if pn["of"] > 1:
            t = p.text(hx + 1.2, y, "cluster set %d of %d" % (pn["index"], pn["of"]), FS_S, MID)
            hx += 1.2 + p.width(t)
        bar_w = self.cartoon(card, x, y, w, hx) if pn["index"] == 1 else 0
        s, cut = p.fit(card["explanation"], w - bar_w - 1.6, FS)
        p.text(x + dx if dx < 1 else x + 0.4, y + 2.75, s, FS, MID)
        if cut:
            self.audit.append(dict(family=fam, check="explanation shortened", item=card["explanation"], value=s, detail=""))
        parts = []
        inside = [(h, len(pn["tracks"].get(h, [])) if pn["clustered"][h] else 0) for h in self.haps]
        parts += [("matched" if pn["matched"] else "cluster" if any(pn["clustered"].values()) else "no cluster", MID, "normal")] + self.counts(inside)
        # copies outside the clusters of this panel: dashed tracks and the count at the right (first panel), or the other panels
        rest = [(h, sum(c["haplotype"] == h for c in cs) - dict(inside)[h]) for h in self.haps]
        if any(n for _, n in rest):
            parts += [("elsewhere", MID, "normal")] + self.counts(rest)
        cx = p.row(x + 0.4, y + 5.4, parts)
        u = next((k * 10 ** e for e in range(9, -1, -1) for k in (5, 2, 1) if k * 10 ** e * L["sc"] < min(12, (L["x1"] - L["x0"]) * 0.34)), 1)
        name = ("%g Mb" % (u / 1e6)) if u >= 1e6 else ("%g kb" % (u / 1e3)) if u >= 1000 else "%d bp" % u
        bx = x + w
        need = u * L["sc"] + 1.6 + p.measure(name, FS_S)
        yb = 5.75 if bx - need > cx + 0.5 else None
        if yb is None:
            self.audit.append(dict(family=fam, check="scale bar below the tracks", item="panel %d" % pn["index"], value=name, detail="no room beside the counts"))
            yb = L["h"] - 0.4
        p.line([bx - u * L["sc"], bx], [y + yb] * 2, INK, 0.8)
        p.text(bx - u * L["sc"] - 0.8, y + yb - 0.2, name, FS_S, MID, ha="right")
        place = {}
        for h in L["haps"]:
            q, c0 = L["g"][h], self.hc[h]
            yy, t = y + q["y"], q["t"]
            solid = pn["clustered"][h]
            a, b = (x + q["s0"], x + q["s0"] + q["wd"]) if len(t) > 1 else (x + q["s0"] - 1.5, x + q["s0"] + q["wd"] + 1.5)
            p.line([a, b], [yy, yy], c0, 0.8, ls="-" if solid else (0, (2, 1.2)))
            up = q["above"]
            tn = p.text(x + 0.4, yy + (-1.6 if up else -0.2), h, FS, c0, fontweight="bold")
            p.text(x + 0.4, yy + (0.6 if up else 2.0), self.cn[t[0]["contig"]], FS_S, c0)
            if q["rev"]:
                p.text(x + 1.0 + p.width(tn), yy + (-1.6 if up else -0.2), "\u2190", FS, MID)
            for k, c in enumerate(t):
                g, ya = T(c), yy - 2.9 if up else yy + 0.9
                right = (c["strand"] == "+") != q["rev"]
                xa, xb = sorted((x + q["X"](c["start0"]), x + q["X"](c["end"])))
                p.rect(xa, yy - 0.28, max(xb - xa, 0.12), 0.56, INK, z=4)
                nx, ce, aw = x + q["nx"][k], x + q["ce"][k], q["aw"][k]
                p.line([ce, nx], [yy, ya + 2 if up else ya], "#7f8a90", 0.35, z=3)
                p.arrow(nx - aw / 2, ya, aw, 2.0, right, g or "white", g or EDGE)
                st = self.tile(c, nx - aw / 2, aw, ya - 2.4 if up else ya + 2.5, q, k)
                place[c["copy_id"]] = (h, ce, nx)
                self.note(card, pn, c, "track" if solid else "dashed track", q["rev"], right, nx, ce, ya + 1, st, g)
            o = pn["other"][h]
            ya = yy - 2.9 if up else yy + 0.9
            xx = x + L["x1"] + 0.9
            if len(o) == 1:
                c = o[0]
                g, right = T(c), c["strand"] == "+"
                p.line([xx, xx + 2.1], [yy] * 2, c0, 0.8)
                p.arrow(xx + 0.1, ya, 1.9, 2.0, right, g or "white", g or EDGE)
                p.text(xx + 2.8, ya + 1, self.cn[c["contig"]], FS_S, c0)
                st = self.tile(c, xx + 0.1, 1.9, ya - 2.4 if up else ya + 2.5, dict(tier={0: 0}, above=up), 0)
                self.note(card, pn, c, "elsewhere, drawn", False, right, xx + 1.05, xx + 1.05, ya + 1, st, g)
            elif o:
                p.text(xx, ya + 1, "+%d elsewhere" % len(o), FS_S, c0)
                for c in o:
                    self.note(card, pn, c, "elsewhere, counted", False, None, None, None, None, "none: counted only", T(c))
        for h in self.haps:                                       # a haplotype without any track in the first panel
            if pn["index"] == 1 and h not in L["haps"]:
                self.audit.append(dict(family=fam, check="haplotype without a copy", item=h, value=0, detail="no track; the counts say 0"))
        for r in pn["links"]:
            a, b = place[r["copy_a"]], place[r["copy_b"]]
            (ha, xa, na), (hb, xb, nb) = sorted((a, b), key=lambda t: L["haps"].index(t[0]))
            qa, qb = L["g"][ha], L["g"][hb]
            ca, cb = card["by"][r["copy_a"]], card["by"][r["copy_b"]]
            g = T(ca) if ca["group"] and ca["group"] == cb["group"] else None
            c = g if g and g != ONE else MID
            name, ls, lw = LINE[r["support"]]
            down = qb["above"]
            p.line([xa, nb if down else xb], [y + qa["y"] + 0.45, y + qb["y"] - (3.05 if down else 0.45)], c, lw, z=2, ls=ls)
            self.links.append(dict(family=fam, panel=pn["index"], copy_a=r["copy_a"], copy_b=r["copy_b"], support=r["support"], grade=r.get("grade", ""), line=name, colour_hex=c.lstrip("#")))
        if pn["index"] == 1:                                      # links whose two copies do not stand on one panel: listed, never lost
            drawn = {id(r) for q in card["panels"] for r in q["links"]}
            left = [r for r in card["links"] if id(r) not in drawn]
            for r in left:
                self.links.append(dict(family=fam, panel="", copy_a=r["copy_a"], copy_b=r["copy_b"], support=r["support"], grade=r.get("grade", ""), line="not drawn", colour_hex=""))
            if left:
                self.audit.append(dict(family=fam, check="links not drawn", item=", ".join("%d %s" % (sum(r["support"] == s for r in left), s) for s in SUPPORT if any(r["support"] == s for r in left)), value=len(left),
                                       detail="the two copies stand in different cluster sets, or one is only counted as elsewhere; listed in the links table"))
        return L["h"]

    def counts(self, pairs):
        out = []
        for i, (h, n) in enumerate(pairs):
            out += ([("|", MID, "normal")] if i else []) + [(str(n), self.hc[h], "bold")]
        return out

    def cartoon(self, card, x, y, w, hx):
        """longest protein of the family that has a domain hit, residues to one scale; returns the width used"""
        p, best = self.p, None
        for c in sorted(card["by"]):
            for r in self.dom.get(c, []):
                k = (-r[0], c)
                if best is None or k < best[0]:
                    best = (k, c)
        if best is None:
            return 0.0
        rows, ln = self.dom[best[1]], -best[0][0]
        room = x + w - hx - 1.5
        aa = min(AA_MM, room / ln)
        if aa < AA_MM:
            self.audit.append(dict(family=card["family"], check="domain scale changed", item=best[1], value="%.4f mm per residue" % aa, detail="protein longer than the room; length printed"))
        if room < 4:
            self.audit.append(dict(family=card["family"], check="domains not drawn", item=best[1], value=ln, detail="no room"))
            return 0.0
        bx = x + w - ln * aa
        p.line([bx, x + w], [y, y], "#8d9aa2", 0.8, z=2)
        for n, acc, a, b, name in rows:
            if n == ln:
                p.rect(bx + (a - 1) * aa, y - 0.85, (b - a + 1) * aa, 1.7, self.dstyle(acc, name), z=4)
        self.used[best[1]] += 1
        t = p.text(x + w, y + 2.75, "{:,} aa".format(ln) + ("*" if aa < AA_MM else ""), FS_S, MID, ha="right")
        self.audit.append(dict(family=card["family"], check="protein drawn", item=best[1], value=ln, detail="longest protein of the family with a domain hit"))
        return p.width(t) + 1.0

    def note(self, card, pn, c, how, rev, right, nx, ce, ya, st, g):
        f = lambda v: "" if v is None else round(float(v), 2)
        r = dict(c, family=card["family"], panel=pn["index"], group_colour_hex=(g or "open").lstrip("#"), drawn_as=how, track_reversed=rev, arrow_points="" if right is None else "right" if right else "left",
                 x_arrow_mm=f(nx), x_position_mm=f(ce), y_arrow_mm=f(ya), square=st)
        for k in ("dosage_median", "n_low", "n_samples"):
            r[k] = "" if c[k] is None else ("%g" % c[k])
        self.rec.append(r)

    def key(self, x, y, w):
        """one or two key lines; returns the height"""
        p, y0, x0 = self.p, y, x
        ns = sorted({int(r["n_samples"]) for r in self.rec if r["reading"] == "readable"})
        E, dose, unread = [], bool(ns), any(r["reading"] == "unreadable" for r in self.rec)
        A = lambda *c: (lambda x, y: [p.arrow(x + 2.2 * i, y - 1, 1.9, 2, True, f, e) for i, (f, e) in enumerate(c)])
        cols = {r["group_colour_hex"] for r in self.rec}
        if cols & {g[1:] for g in GROUPS}:
            E.append((A((GROUPS[0], GROUPS[0]), (GROUPS[1], GROUPS[1])), 4.9, "ancestral group"))
        if ONE[1:] in cols:
            E.append((A((ONE, ONE)), 2.6, "group with one copy" + (", or beyond the %d colours" % len(GROUPS) if any(x["check"].startswith("groups without") for x in self.audit) else "")))
        if "open" in cols:
            E.append((A(("white", EDGE)), 2.6, "no group"))
        for s, (n_, ls, lw) in LINE.items():
            if any(l["line"] == n_ for l in self.links):
                E.append((lambda x, y, ls=ls, lw=lw: p.line([x, x + 6], [y] * 2, GROUPS[0], lw, ls=ls), 7.0, "link, " + s))
        if dose:
            E.append((lambda x, y: [p.rect(x + k * 2, y - 0.95, 2, 1.9, dose_colour(v), EDGE, 0.3) for k, v in enumerate((0.5, 1, 1.5))], 6.7, "median dosage 0.5, 1, 1.5"))
            E.append((lambda x, y: (p.rect(x, y - 0.95, 1.9, 1.9, dose_colour(1), EDGE, 0.3), p.rect(x, y - 0.95, 1.9, 0.8, LOW, z=3)), 2.6, "low call, samples of %s" % ", ".join(map(str, ns))))
        if unread:
            E.append((lambda x, y: p.hatch(x, y - 0.95, 1.9, 1.9), 2.6, "not readable"))
        if any(r["drawn_as"] == "dashed track" for r in self.rec):
            E.append((lambda x, y: p.line([x, x + 5], [y] * 2, MID, 0.8, ls=(0, (2, 1.2))), 5.7, "copies outside a cluster"))
        for n, c in self.domcol.items():
            E.append((lambda x, y, c=c: p.rect(x, y - 0.85, 3, 1.7, c), 3.7, n))
        if self.domcol:
            E.append((lambda x, y: p.line([x, x + 200 * AA_MM], [y] * 2, "#8d9aa2", 0.8), 200 * AA_MM + 0.8, "200 amino acids"))
        for draw, wd, s in E:
            tw = p.measure(s, FS)
            if x + wd + tw > x0 + w and x > x0:
                x, y = x0, y + 3.4
            draw(x, y)
            p.text(x + wd, y, s, FS)
            x += wd + tw + 3.2
        return y - y0 + 2.4


def build_cards(copies, links, haps, families=None, cards=None, run_gap=500000):
    """list of cards in drawing order"""
    fam = collections.OrderedDict()
    for c in copies.values():
        fam.setdefault(c["family"], []).append(c)
    L = collections.defaultdict(list)
    for r in links:
        L[copies[r["copy_a"]]["family"]].append(r)
    meta = {r["family"]: r for r in cards or []}
    names = [r["family"] for r in cards] if cards else sorted(fam)
    if families:
        miss = [f for f in families if f not in fam]
        if miss:
            raise CardError("family %s is not in the copies table" % miss[0])
        names = [f for f in families]
    out = []
    for f in names:
        cs = fam[f]
        m = meta.get(f, {})
        col, more = group_colours(cs, haps)
        out.append(dict(family=f, copies=cs, by={c["copy_id"]: c for c in cs}, colours=col, more_groups=more, links=L[f], panels=panels(cs, L[f], haps, run_gap), title=m.get("title", ""), explanation=m.get("explanation") or common_name(cs),
                        pin=m.get("pin", ""), colour=m.get("colour", ""), section=m.get("section", ""), section_explanation=m.get("section_explanation", ""), label=m.get("label", ""), mark=m.get("mark", "")))
    return out


def shelves(widths, page_w, gap=3.0):
    """greedy lines in the given order -> [[index, ...], ...]"""
    out, x = [], None
    for i, w in enumerate(widths):
        if x is None or x + gap + w > page_w + 1e-6:
            out.append([])
            x = -gap
        out[-1].append(i)
        x += gap + w
    return out


def draw_page(cards, haps, hap_colour, dom, styles, page_w=183.0, max_h=247.0, run_gap=500000, key=True, margin=1.5):
    """cards packed on as many pages as needed -> list of (Page, Drawer)"""
    cn = short_contigs({c["contig"] for k in cards for c in k["copies"]})
    probe = Drawer(Page(page_w, 40), haps, hap_colour, dom, styles, cn, run_gap)
    inner = page_w - 2 * margin
    sect, blocks = None, []
    for c in cards:                                              # a section = consecutive cards with one section title
        if c["section"] != sect or not blocks:
            blocks.append([])
            sect = c["section"]
        blocks[-1].append(c)
    def natural(c, p, room):
        h = c.get("label") or c["family"]
        head = probe.p.measure(h, 6, fontweight="bold") + (4.2 if c["pin"] else 0.9) + (18 if p["of"] > 1 else 0) + 12
        return min(room, max(natural_width(dict(panels=[p]), room), head))

    def fill(items, W, room):
        k = min(1.6, (room - 3.0 * (len(W) - 1)) / sum(W))
        row = [(c, p, w * k) for (c, p), w in zip(items, W)]
        return [(c, p, w, probe.layout(c, p, w)) for c, p, w in row]

    lines, open_ = [], []                                        # line = (groups, height); group = (section card or None, x, width, indent, row)

    def close():
        """sections of one line each share a line; the free room goes to them by their width"""
        if not open_:
            return
        free = inner - 5.0 * (len(open_) - 1) - sum(n for *_, n in open_)
        x, gr = 0.0, []
        tot = sum(n for *_, n in open_)
        for b, items, W, ind, n in open_:
            w = n + max(0.0, free) * n / tot
            gr.append((b[0] if b[0]["section"] else None, x, w, ind, fill(items, W, w - ind)))
            x += w + 5.0
        lines.append((gr, max(r[3]["h"] for g in gr for r in g[4]) + (5.1 if any(g[0] for g in gr) else 0)))
        open_.clear()
    for b in blocks:
        ind = 4.5 if b[0]["section"] else 0.0
        items = [(c, p) for c in b for p in c["panels"]]
        W = [natural(c, p, inner - ind) for c, p in items]
        sh = shelves(W, inner - ind)
        if b[0]["section"] and len(sh) == 1:
            n = max(sum(W) + 3.0 * (len(W) - 1) + ind, min(inner, ind + 4 + probe.p.measure(b[0]["section"], 8, fontweight="bold")))
            if open_ and sum(o[4] for o in open_) + 5.0 * len(open_) + n > inner:
                close()
            open_.append((b, items, W, ind, n))
            continue
        close()
        for s in sh:
            row = fill([items[i] for i in s], [W[i] for i in s], inner - ind)
            sec = b[0] if s[0] == 0 and b[0]["section"] else None
            lines.append(([(sec, 0.0, inner, ind, row)], max(r[3]["h"] for r in row) + (5.1 if sec else 0)))
    close()
    plt_close(probe.p)
    key_h = 9.5 if key else 0.0
    pages, cur, h = [], [], margin + 1.6
    for l in lines:
        if cur and h + l[1] + key_h > max_h:
            pages.append((cur, h))
            cur, h = [], margin + 1.6
        cur.append(l)
        h += l[1] + 1.8
    pages.append((cur, h))
    out, nsec = [], 0
    for ls, h in pages:
        on = {c["family"]: c for l in ls for g in l[0] for c, *_ in g[4]}
        n_dom = len({r[1] for c in on.values() for x in c["by"] for r in dom.get(x, [])})
        kh = 0.0 if not key else 6.5 + 3.4 * min(4, 1 + n_dom // 5)
        pg = Page(page_w, h + kh)
        d = Drawer(pg, haps, hap_colour, dom, styles, cn, run_gap)
        y = margin + 1.6
        for groups, lh in ls:
            has = any(g[0] for g in groups)
            for sec, gx, gw, ind, row in groups:
                x = margin + gx
                if sec:
                    pg.text(x, y, letter(nsec), 10, fontweight="bold")
                    nsec += 1
                    t = pg.text(x + 4.5, y, sec["section"], 8, fontweight="bold")
                    room = gw - 7.5 - pg.width(t)
                    if sec["section_explanation"] and room > 8:
                        pg.text(x + 6.5 + pg.width(t), y + 0.1, pg.fit(sec["section_explanation"], room, 6.2)[0], 6.2, MID)
                    pg.line([x + 4.5, x + gw], [y + 2.4] * 2, HAIR, 0.4)
                x += ind
                for c, p, w, L in row:
                    d.panel(c, p, x, y + (5.1 if has else 0), w, L)
                    x += w + 3.0
            y += lh + 1.8
        for c in on.values():
            if c["more_groups"]:
                d.audit.append(dict(family=c["family"], check="groups without their own colour", item=len(c["more_groups"]), value=", ".join(c["more_groups"]), detail="more groups with several copies than colours: drawn grey"))
        if key:
            used = d.key(margin + 0.5, y + 1.6, inner - 1)
            crop(pg, y + 1.6 + used)
        else:
            crop(pg, y)
        out.append((pg, d))
    return out


def crop(pg, h):
    """cut the page below h mm (positions in mm from the top stay as they are)"""
    pg.fig.set_size_inches(pg.w * S.MM, h * S.MM)
    pg.ax.set_position([0, 0, 1, 1])
    pg.ax.set_ylim(h, 0)
    pg.h = h
    pg.r = pg.fig.canvas.get_renderer()


def letter(i):
    s = ""
    i += 1
    while i:
        i, r = divmod(i - 1, 26)
        s = chr(65 + r) + s
    return s


def plt_close(pg):
    import matplotlib.pyplot as plt
    plt.close(pg.fig)


def write(path, rows, cols, comment=()):
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        for c in comment:
            fh.write("# %s\n" % c)
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(re.sub(r"[\t\r\n]", " ", str("" if r.get(c) is None else r.get(c, ""))) for c in cols) + "\n")
    return path


def finish(pages, out_base, dpi=600, formats=("png", "pdf"), comment=()):
    """save pages and tables; returns dict(files, problems, copies, links, audit)"""
    files, rec, lk, au, prob = [], [], [], [], []
    for i, (pg, d) in enumerate(pages):
        base = out_base if len(pages) == 1 else "%s_p%d" % (out_base, i + 1)
        for k, a, b in pg.check():
            prob.append(dict(family="", check="text " + k, item=a, value=b, detail=os.path.basename(base)))
        files += S.save(pg.fig, base, dpi=dpi, formats=formats)
        for x in d.rec:
            x["page"] = i + 1
        rec += d.rec
        lk += d.links
        au += d.audit
        plt_close(pg)
    n = collections.defaultdict(list)
    for r in (r for r in lk if r["line"] != "not drawn"):
        n[r["copy_a"]].append("%s (%s)" % (r["copy_b"], r["line"]))
        n[r["copy_b"]].append("%s (%s)" % (r["copy_a"], r["line"]))
    for r in rec:
        r["links_drawn"] = "; ".join(n[r["copy_id"]])
    extra = [c for c in (list(rec[0]) if rec else []) if c not in COMPANION]
    files.append(write(out_base + "_COPIES.tsv", rec, COMPANION + extra, comment))
    files.append(write(out_base + "_LINKS.tsv", lk, LINKCOLS, comment))
    files.append(write(out_base + "_AUDIT.tsv", au + prob, AUDITCOLS, comment))
    return dict(files=files, problems=prob, copies=rec, links=lk, audit=au)

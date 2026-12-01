"""Order F-C10, MANUSCRIPT mode (2026-12-01) and the two layouts of the Fig. 3C draft (author decision AD247 open).

layout 'pair'      two chromosome tracks at the SAME physical scale (bp per mm), links between them, optional magnified inset
                   of the densest stretch of copies per track, one glyph per copy, orthogroup strip, orientation runs.
layout 'fragments' intervals (for example the rank-rule fragments of a locus) as rows at one common scale, no links.

What differs from the diagnostic renderer (render.py, kept for the supplement): supported neighbouring anchors purple and every
other gene pale grey (no orange; a neighbour is highlighted only when the table flags it as rearrangement evidence); larger
labels and boxes; local group labels (numbered along the page, crosswalk written beside the figure); compact key with the
recorded reason and discovery codes; a provenance footer. Everything drawn comes from the plot tables; nothing is inferred."""
import os, math
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.text as mtext
from matplotlib.patches import Circle, Polygon
from . import config as C, data as D
from .render import (Page, pill, spread, place_glyphs, _wrap, _ov, mark_code, AuditError, GAR, MAC, TEAL, TEAL_L, PURPLE, INK, GREYT, HOLLOW, HAPTXT, HAPCOL, CG, CM, MMIN)

FS = 7.0; SMALL = 6.5
CONTEXT = "#d3d9de"; REARR = "#e8a33a"; SDC = "#111111"; RUNC = "#3D4650"
HTR = 4.6; OGH = 1.25; OGG = 0.45; PILL = 3.3; TPm = 3.95; MARKm = 2.5; STEMm = 1.0; LEAD = 2.8
L0 = 9.6; R0 = 1.2; PAGE_W = 183.0
# V12: no purple (anchor genes, links) and no teal / blue-green (family boxes) among the group colours
GROUP_PALETTE = ["#d95f02", "#1f78b4", "#e7298a", "#66a61e", "#e6ab02", "#b2182b", "#4d4d4d", "#a6761d", "#fb8072", "#80b1d3", "#b3de69", "#8c510a",
                 "#d6604d", "#4393c3", "#878787", "#f46d43", "#74add1", "#c51b7d", "#fdae61", "#313695", "#a50026", "#7f7f00", "#000000", "#e08214"]
OG_PALETTE = ["#5b6770", "#c2a36b", "#9db8cf", "#cdaecb", "#a9c39a", "#e3c3a0", "#8f8f62", "#c7c7c7"]
OG_SINGLE = "#ececec"


def gw(label):
    return (1.5 + 1.9 + 1.5 * (len(label) - 1)) if label else MARKm


def cw(code):
    return (0.4 + 1.22 * len(code)) if code else 0.0


def X(seg, pos):
    f = (pos - seg["lo"]) / (seg["hi"] - seg["lo"]); f = 1 - f if seg["rev"] else f
    return seg["x0"] + f * (seg["x1"] - seg["x0"])


def clip(seg, d, hap="haplotype", ch="chromosome"):
    return d[(d[hap] == seg["hap"]) & (d[ch] == seg["chrom"]) & (d.end > seg["lo"]) & (d.start < seg["hi"])] if len(d) else d


def local_labels(inw, prefix, order_segs=None):
    """group id -> (label, colour): numbered in the order of first appearance (C. gariepinus by position, then C. macrocephalus)"""
    g = inw[inw.assignment_status.isin(C.GROUPED)].copy(); g["k"] = (g.haplotype != "Gar").astype(int)
    out = {}
    for gid in g.sort_values(["k", "chromosome", "start"]).group_id:
        if gid not in out:
            i = len(out); out[gid] = (f"{prefix}{i + 1}", GROUP_PALETTE[i] if i < len(GROUP_PALETTE) else D._colour(i + 40))
    return out


def og_colours(inw):
    v = inw[inw.orthogroup != ""].orthogroup.value_counts(); multi = [k for k in v.index if v[k] >= 2]
    col = {k: OG_PALETTE[i] for i, k in enumerate(multi[:len(OG_PALETTE)])}
    for k in v.index:
        col.setdefault(k, OG_SINGLE)
    return col, multi[:len(OG_PALETTE)]


def plan_glyphs(seg, cp, lab, xlo, xhi, tmax=3, codes_on=True):
    xs = [X(seg, (a + b) / 2) for a, b in zip(cp.start, cp.end)]
    labs = [lab[g][0] if st in C.GROUPED else "" for g, st in zip(cp.group_id, cp.assignment_status)]
    nest = list(cp.nested_in.astype(str)) if "nested_in" in cp.columns else [""] * len(cp)
    labs = ["" if n else l for l, n in zip(labs, nest)]
    codes = ["" if (st in C.GROUPED or not codes_on or n) else mark_code(r) for r, st, n in zip(cp.itertuples(), cp.assignment_status, nest)]
    ws = [gw(l) + cw(c) for l, c in zip(labs, codes)]
    gx, tier, mode, nt = place_glyphs(xs, ws, xlo, xhi, tmax, gap=0.9)
    gx = np.array([min(max(g, w / 2 + 0.4), PAGE_W - w / 2 - 0.4) for g, w in zip(gx, ws)])          # a wide mark + code never leaves the page
    return dict(idx=list(cp.index), xs=xs, gx=gx, tier=tier, mode=mode, nt=int(nt), labs=labs, codes=codes, ws=ws)


def zone_h(plan):
    return (plan["nt"] * TPm + (STEMm if plan["mode"] == "stagger" else LEAD) + OGG + OGH + 0.3) if plan["nt"] else (OGG + OGH + 0.3)


class Ctx:
    def __init__(self, P, tabs, lab, ogc, min_w):
        self.P = P; self.tabs = tabs; self.lab = lab; self.ogc = ogc; self.min_w = min_w; self.used = set(); self.inner_codes = False
        self.run_words = "run of consecutive copies on one strand"; self.detail = "diagnostic"; self.rule_line = ""; self.widened = (0, 0)


def draw_track(K, seg, yt, up, cp, show_disc=True):
    """one chromosome segment: line, gene boxes (above the line + strand, below - strand), SD bars, assembly gaps, orthogroup strip,
    orientation runs and discovery codes. `up` = the glyph side is above the track. Returns nothing; records items on the page."""
    P = K.P; t = K.tabs; h = seg["hap"]; yc = yt + HTR / 2; xa0, xb0 = seg["x0"], seg["x1"]
    P.line([xa0, xb0], [yc, yc], color=HAPCOL[h], lw=0.5, zorder=3)
    def box(start, end, strand, tall):
        a, b = sorted((X(seg, max(start, seg["lo"])), X(seg, min(end, seg["hi"])))); w = b - a; mw = K.min_w * (1.0 if tall else 0.6)
        if w < mw:
            m = (a + b) / 2; a, b = m - mw / 2, m + mw / 2
        hh = (0.46 if tall else 0.30) * HTR; g = 0.05 * HTR
        y0 = yc - g - hh if strand == "+" else (yc + g if strand == "-" else yc - hh / 2)
        return a, y0, b - a, hh, w
    nb = clip(seg, t["neighbours"])
    for r in nb.itertuples():
        a, y0, w, hh, tw = box(r.start, r.end, r.strand, False)
        flag = bool(getattr(r, "rearrangement_evidence", False))
        col = REARR if flag else (PURPLE if r.neighbour_class == "supported one-to-one partner in the window" else CONTEXT)
        P.rect(a, y0, w, hh, fc=col, zorder=4 if col != CONTEXT else 3.5)
        K.used.add("nb:rearrangement" if flag else ("nb:anchor" if col == PURPLE else "nb:context"))
        P.items.append(dict(kind="box", sub="neighbour", id=r.gene_id, hap=h, strand=r.strand, y_above=y0 + hh <= yc, w=w, true_w=tw, seg=seg["name"]))
    for r in cp.itertuples():
        a, y0, w, hh, tw = box(r.start, r.end, r.strand, True); named = getattr(r, "in_named_universe", True)
        if r.copy_status == "annotated" and named:
            kw = dict(fc=TEAL); key = "box:annotated"
        elif r.copy_status == "annotated":
            kw = dict(fc=TEAL_L, ec=TEAL, lw=0.35); key = "box:annotated_other_label"
        elif r.copy_status == "disrupted":
            kw = dict(fc="#ffffff", ec=TEAL, lw=0.35, hatch="//////"); key = "box:disrupted"
        else:
            kw = dict(fc="#ffffff", ec=TEAL, lw=0.55); key = "box:unannotated"
        P.rect(a, y0, w, hh, zorder=5, **kw); K.used.add(key)
        P.items.append(dict(kind="box", sub="family", id=r.copy_id, hap=h, strand=r.strand, y_above=y0 + hh <= yc, w=w, true_w=tw, seg=seg["name"], key=key))
    inner = 1 if up else -1; edge = yt + HTR if up else yt
    for r in clip(seg, t["sd"]).itertuples():
        a, b = sorted((X(seg, max(r.start, seg["lo"])), X(seg, min(r.end, seg["hi"]))))
        P.rect(a, edge + inner * 0.6 - 0.25, max(b - a, 0.3), 0.5, fc=SDC, zorder=6); K.used.add("sd"); P.items.append(dict(kind="sd", hap=h, id=r.sd_copy_id, seg=seg["name"]))
    for r in clip(seg, t.get("gaps", pd.DataFrame(columns=["haplotype", "chromosome", "start", "end"]))).itertuples():
        a, b = sorted((X(seg, r.start), X(seg, r.end))); w = max(b - a, 0.6); m = (a + b) / 2
        P.rect(m - w / 2, yc - 1.0, w, 2.0, fc="#ffffff", ec=INK, lw=0.5, zorder=6.5); K.used.add("gap"); P.items.append(dict(kind="gap", hap=h, id=f"{r.chromosome}:{r.start}-{r.end}", seg=seg["name"]))
    # orthogroup strip (outer side), independent of the group glyphs
    yog = (yt - OGG - OGH) if up else (yt + HTR + OGG)
    for r in cp.itertuples():
        if r.orthogroup and K.detail == "diagnostic":
            a, b = sorted((X(seg, r.start), X(seg, r.end))); w = max(b - a, 0.8); m = (a + b) / 2; col = K.ogc.get(r.orthogroup, OG_SINGLE)
            P.rect(m - w / 2, yog, w, OGH, fc=col, ec="#7d858c" if col == OG_SINGLE else "none", lw=0.25, zorder=5.2)
            K.used.add("og:" + (r.orthogroup if col != OG_SINGLE else "single")); P.items.append(dict(kind="og", id=r.copy_id, og=r.orthogroup, seg=seg["name"]))
    # orientation runs (inner side)
    yar = edge + inner * 4.5
    rc = cp[cp.in_named_universe.astype(bool)] if "in_named_universe" in cp.columns else cp
    if len(rc):
        for r in orientation_runs(rc).itertuples():
            a, b = X(seg, r.start), X(seg, r.end); fwd = (r.strand == "+") != seg["rev"]
            lo_, hi_ = min(a, b), max(a, b); tip = hi_ if fwd else lo_; d = 1 if fwd else -1
            if r.strand in "+-":
                if hi_ - lo_ > 1.0:
                    P.line([lo_, hi_], [yar, yar], color=RUNC, lw=0.5, zorder=5)
                tip = max(tip, lo_ + 0.5) if fwd else min(tip, hi_ - 0.5)
                P.ov.add_patch(Polygon([(tip + d * 0.55, yar), (tip - d * 0.55, yar - 0.55), (tip - d * 0.55, yar + 0.55)], closed=True, fc=RUNC, ec="none", zorder=5.1))
                K.used.add("run"); P.items.append(dict(kind="run", hap=h, n=int(r.n), strand=r.strand, seg=seg["name"]))
    # discovery route of unannotated candidates (inner side): how the copy was found, never how it was assigned
    if show_disc and K.detail == "diagnostic":
        dc = cp[(cp.copy_status == "unannotated") & (cp.discovery_source != "")]
        if len(dc):
            xs = sorted((X(seg, (a + b) / 2), s.replace(";", "")) for a, b, s in zip(dc.start, dc.end, dc.discovery_source))
            ws = max(cw(s) for _, s in xs) + 0.3; fit = spread([x for x, _ in xs], ws, seg["x0"] - 2, seg["x1"] + 2)
            for (x, s), xf in zip(xs, fit):
                P.t(xf, edge + inner * 2.35, s, ha="center", fontsize=SMALL, color=GREYT, kind="discovery"); K.inner_codes = True
                for ch in s:
                    K.used.add("disc:" + ch)
            P.items.append(dict(kind="discovery_row", hap=h, n=len(dc), seg=seg["name"]))


def orientation_runs(cp):
    d = cp.sort_values("start"); out = []
    for r in d.itertuples():
        if out and out[-1]["strand"] == r.strand:
            out[-1]["end"] = max(out[-1]["end"], int(r.end)); out[-1]["n"] += 1
        else:
            out.append(dict(start=int(r.start), end=int(r.end), strand=r.strand, n=1))
    return pd.DataFrame(out, columns=["start", "end", "strand", "n"])


def draw_mark(P, st, x, yc, code="", size=MARKm, owner=""):
    """hollow grey mark of a copy without a group (+ recorded code at its right); returns the bounding box"""
    w = cw(code); xm = x - w / 2; s = P.s
    if st == "assignment_pending":
        P.ov.add_patch(Circle((xm, yc), size / 2, fc="white", ec=HOLLOW, lw=0.6 * s, ls=(0, (1.6, 1.3)), zorder=7))
    else:
        mk = {"residual_singleton": "D", "not_tree_eligible": "v", "not_in_a_tree": "v", "excluded_interval": "X", "not_in_catalogue": "s", "state_not_in_vocabulary": "*", "excluded_from_assignment": "p", "nested_record": ">"}.get(st, "o")
        P.marker(xm, yc, mk, size * (0.86 if mk == "D" else 1.0), mfc="white", mec=HOLLOW, mew=0.6 * s)
    if code:
        tc = P.t(xm + size / 2 + 0.3, yc + 0.05, code, fontsize=SMALL, color=GREYT, kind="code", zorder=7.3, bbox=dict(fc="white", ec="none", pad=0.12)); tc._fc10_owner = owner; tc._fc10_boxed_ok = True
    return (x - (size + w) / 2, yc - size / 2, x + (size + w) / 2, yc + size / 2)


def draw_glyphs(K, seg, yt, up, cp, plan):
    P = K.P; sgn = -1 if up else 1; edge = yt if up else yt + HTR; base = edge + sgn * (OGG + OGH + 0.3); off = STEMm if plan["mode"] == "stagger" else LEAD
    for j, ix in enumerate(plan["idx"]):
        r = cp.loc[ix]; x0 = plan["xs"][j]; gx = plan["gx"][j]; yc = base + sgn * (off + TPm * (plan["tier"][j] + 0.5)); st = r.assignment_status
        lab, col = K.lab.get(r.group_id, ("", "")) if st in C.GROUPED else ("", ""); ec = col or HOLLOW
        if plan["mode"] == "stagger":
            P.line([x0, x0], [edge, yc], color=ec, lw=0.4, zorder=5.5)
        else:
            P.line([x0, x0, gx, gx], [edge, base + sgn * 0.3, base + sgn * (off - 0.3), yc], color=ec, lw=0.35, zorder=5.5)
        nested_rec = bool(str(r.get("nested_in", "")))
        if nested_rec:
            bb = draw_mark(P, "nested_record", gx, yc, ""); K.used.add("glyph:nested_record")
        elif st in C.GROUPED:
            w = gw(lab); pill(P, gx, yc, w, col, lab, residual=(st == "assigned_residual"), h=PILL, fontsize=FS); bb = (gx - w / 2, yc - PILL / 2, gx + w / 2, yc + PILL / 2)
            K.used.add("glyph:" + st)
        else:
            bb = draw_mark(P, st, gx, yc, plan["codes"][j], owner=r.copy_id); K.used.add("glyph:" + C.STATE_CLASS.get(st, st))
            for c in plan["codes"][j].split("+"):
                if c:
                    K.used.add("code:" + c)
        P.items.append(dict(kind="glyph", id=r.copy_id, hap=seg["hap"], status=st, group_id=r.group_id if st in C.GROUPED else "", colour=col, label=lab, code=plan["codes"][j],
                            x_gene=x0, x_glyph=gx, bbox=bb, mode=plan["mode"], seg=seg["name"], nested=nested_rec))


def choose_inset(seg, cp, WD, xlo, xhi):
    """PROPOSAL (display rule, no biology): the stretch with the most copies whose neighbouring copies are closer than a glyph can
    stand apart; tried at 3.0, 2.0 and 1.2 mm; needs >= 4 copies within 30 % of the page width. Magnification = what fits in 62 %
    of the width, at most 12x, at least 2x. Returns the inset segment (page x not yet centred) or None."""
    if len(cp) < 4:
        return None
    d = cp.sort_values("start"); xs = np.array([X(seg, (a + b) / 2) for a, b in zip(d.start, d.end)]); o = np.argsort(xs); xs = xs[o]; d = d.iloc[o]
    for thr in (3.0, 2.0, 1.2):
        best = None; i = 0
        while i < len(xs):
            j = i
            while j + 1 < len(xs) and xs[j + 1] - xs[j] < thr:
                j += 1
            if j - i + 1 >= 4 and xs[j] - xs[i] <= 0.30 * WD and (best is None or j - i > best[1] - best[0]):
                best = (i, j)
            i = j + 1
        if best:
            sub = d.iloc[best[0]:best[1] + 1]; lo = int(sub.start.min()); hi = int(sub.end.max()); pad = max(2000, int(0.06 * (hi - lo))); lo -= pad; hi += pad
            lo = max(lo, seg["lo"]); hi = min(hi, seg["hi"]); src = abs(X(seg, hi) - X(seg, lo)); mag = min(12.0, 0.62 * WD / src)
            if mag < 2.0:
                continue
            w = src * mag; mid = (X(seg, lo) + X(seg, hi)) / 2; x0 = min(max(mid - w / 2, xlo), xhi - w)
            return dict(name=seg["name"] + "_inset", hap=seg["hap"], chrom=seg["chrom"], lo=lo, hi=hi, x0=x0, x1=x0 + w, rev=seg["rev"], mag=mag, n=len(sub), thr=thr, parent=seg["name"])
    return None


def nice_bar(bp_per_mm, target_mm=22.0):
    raw = bp_per_mm * target_mm; e = 10 ** math.floor(math.log10(raw)); v = min((1, 2, 5, 10), key=lambda k: abs(k * e - raw)) * e
    return v, (f"{v / 1e6:g} Mb" if v >= 1e6 else f"{v / 1e3:g} kb")


def scale_bar(P, x_right, y, bp_per_mm, words, target=22.0):
    v, lab = nice_bar(bp_per_mm, target); L = v / bp_per_mm
    P.line([x_right - L, x_right], [y, y], color=INK, lw=0.8, zorder=6); P.line([x_right - L, x_right - L], [y - 0.6, y + 0.6], color=INK, lw=0.5); P.line([x_right, x_right], [y - 0.6, y + 0.6], color=INK, lw=0.5)
    P.t(x_right - L - 0.8, y, f"{lab}{words}", ha="right", kind="scale"); P.items.append(dict(kind="scale_bar", bp=v, mm=L, bp_per_mm=bp_per_mm))


class Flow:
    """compact key: entries flow from the left and wrap"""
    def __init__(self, P, y, W):
        self.P = P; self.x = 0.3; self.y = y; self.W = W; self.keys = set()
    def newline(self, force=False):
        if self.x > 0.4 or force:
            self.x = 0.3; self.y += 3.35
    def entry(self, draw, w_sw, label, key, **kw):
        t_ = self.P.t(0, 0, label, kind="legend", **kw); wl = self.P.wmm(t_)
        if draw is None and wl > self.W - 0.8:                   # a sentence longer than the page: wrapped at its '; '
            t_.remove(); cut = "; " if "; " in label else " "
            self.text([x + (";" if (cut == "; " and i < label.count("; ")) else "") for i, x in enumerate(label.split(cut))], sep=" ", key=[key] if isinstance(key, str) else key, **kw); return
        if self.x + w_sw + 0.8 + wl > self.W - 0.3 and self.x > 0.4:
            self.newline()
        if draw:
            draw(self.x, self.y)
        t_.set_position((self.x + w_sw + (0.8 if w_sw > 0 else 0), self.y)); self.x += w_sw + 0.8 + wl + 2.8
        for k in ([key] if isinstance(key, str) else key):
            self.keys.add(k)
    def text(self, parts, sep="; ", key=None, kind="legend", **kw):
        self.newline()
        for ln in _wrap(self.P, parts, self.W - 0.8, sep=sep, fontsize=kw.get("fontsize", FS)):
            self.newline(); self.P.t(0.3, self.y, ln, kind=kind, **kw); self.x = self.W
        for k in (key or []):
            self.keys.add(k)


def legend(K, y, W, inw, meta, links_drawn, insets, bar_words, family_words="family gene"):
    P = K.P; F = Flow(P, y, W); u = K.used; pre = meta.get("label_prefix", "C")
    def sw(fc, **kw):
        return lambda x, y_: P.rect(x, y_ - 0.95, 2.8, 1.9, fc=fc, **kw)
    if "box:annotated" in u:
        F.entry(sw(TEAL), 2.8, family_words, "box:annotated")
    if "box:annotated_other_label" in u:
        F.entry(sw(TEAL_L, ec=TEAL, lw=0.35), 2.8, "catalogue copy under another family label", "box:annotated_other_label")
    if "box:disrupted" in u:
        F.entry(sw("#ffffff", ec=TEAL, lw=0.35, hatch="//////"), 2.8, "pseudogene record", "box:disrupted")
    if "box:unannotated" in u:
        F.entry(sw("#ffffff", ec=TEAL, lw=0.55), 2.8, "unannotated candidate", "box:unannotated")
    if "nb:anchor" in u:
        F.entry(sw(PURPLE), 2.8, "neighbour with a supported one-to-one partner", "nb:anchor")
    if "nb:context" in u:
        F.entry(sw(CONTEXT), 2.8, "other gene", "nb:context")
    if "nb:rearrangement" in u:
        F.entry(sw(REARR), 2.8, "neighbour flagged as rearrangement evidence", "nb:rearrangement")
    if "sd" in u:
        F.entry(lambda x, y_: P.rect(x, y_ - 0.25, 2.8, 0.5, fc=SDC), 2.8, "segmental duplication", "sd")
    if "gap" in u:
        F.entry(lambda x, y_: P.rect(x + 0.9, y_ - 1.0, 0.9, 2.0, fc="#ffffff", ec=INK, lw=0.5), 2.8, "assembly gap", "gap")
    if "run" in u:
        def ar(x, y_):
            P.line([x, x + 3.2], [y_, y_], color=RUNC, lw=0.5); P.ov.add_patch(Polygon([(x + 3.9, y_), (x + 2.8, y_ - 0.55), (x + 2.8, y_ + 0.55)], closed=True, fc=RUNC, ec="none", zorder=6))
        F.entry(ar, 3.9, K.run_words, "run")
    F.entry(None, 0, "boxes above the line, + strand; below, − strand", "strand")
    if K.widened[0]:
        F.entry(None, 0, f"box width = gene length, but boxes narrower than {K.min_w:g} mm are drawn {K.min_w:g} mm wide ({K.widened[0]} of {K.widened[1]} copy boxes)", "widened")
    if "anchor_names" in u:
        F.entry(None, 0, "names on the links: neighbouring genes with a supported one-to-one partner", "anchor_names")
    if K.rule_line:
        F.newline(); F.entry(None, 0, K.rule_line, "rule")
    F.newline()
    asg = inw[inw.assignment_status.isin(C.GROUPED)]
    lev = f"ancestor of {CG} and {CM}"
    if "glyph:assigned" in u:
        ex = asg[asg.assignment_status == "assigned"].iloc[0]; l_, c_ = K.lab[ex.group_id]
        what = "H, hierarchical orthologous group" if pre == "H" else "C, clade of the gene tree"
        F.entry(lambda x, y_: pill(P, x + gw(l_) / 2, y_, gw(l_), c_, l_, h=PILL, fontsize=FS), gw(l_), f"{what} at the {lev}; same label and colour, same group", "glyph:assigned")
    if "glyph:assigned_residual" in u:
        ex = asg[asg.assignment_status == "assigned_residual"].iloc[0]; l2, c2 = K.lab[ex.group_id]
        F.entry(lambda x, y_: pill(P, x + gw(l2) / 2, y_, gw(l2), c2, l2, residual=True, h=PILL, fontsize=FS), gw(l2), "outlined: residual group, may contain more than one ancestral gene", "glyph:assigned_residual")
    for cls, st in (("single copy at this level", "residual_singleton"), ("unresolved after analysis", "unresolved"), ("analysis not yet completed", "assignment_pending"),
                    ("not in a tree", "not_tree_eligible"), ("on a masked assembly interval", "excluded_interval"), ("excluded from the assignment", "excluded_from_assignment"), ("not among the catalogue copies", "not_in_catalogue"),
                    ("state not in the vocabulary", "state_not_in_vocabulary")):
        if "glyph:" + cls in u:
            words = {"not in a tree": "not in a tree (code: recorded reason)", "unresolved after analysis": "unresolved after analysis (code: recorded state)",
                     "not among the catalogue copies": "named copy not among the supported or candidate catalogue copies"}.get(cls, cls)
            if K.detail != "diagnostic":
                words = words.split(" (code")[0]
            F.entry(lambda x, y_, st=st: draw_mark(P, st, x + MARKm / 2, y_), MARKm, words, "glyph:" + cls)
    if "glyph:nested_record" in u:
        F.entry(lambda x, y_: draw_mark(P, "nested_record", x + MARKm / 2, y_), MARKm, "second record overlapping a drawn copy on the same strand (not counted as a copy)", "glyph:nested_record")
    codes = sorted(k[5:] for k in u if k.startswith("code:"))
    if codes:
        words = dict(C.REASON_CODES); words.update({v[0]: v[1] for v in C.UNRESOLVED_CODES.values()})
        F.newline(); F.entry(None, 0, "Codes at a mark (recorded by the pipeline): " + "; ".join(f"{c}, {words.get(c, 'code not in the vocabulary')}" for c in codes) + ".", ["code:" + c for c in codes])
    disc = sorted(k[5:] for k in u if k.startswith("disc:"))
    if disc:
        F.entry(None, 0, "Letters at unannotated candidates (how the copy was found): " + "; ".join(f"{c}, {C.DISCOVERY_CODES.get(c, '?')}" for c in disc) + ".", ["disc:" + c for c in disc])
    ogs = sorted(k[3:] for k in u if k.startswith("og:"))
    if ogs:
        F.newline(); F.entry(None, 0, "Strip beside each track, orthogroup of the copy (independent of the group label):", "og:title")
        for k in [k for k in K.ogc if k in ogs and K.ogc[k] != OG_SINGLE]:
            F.entry(sw(K.ogc[k]), 2.8, k, "og:" + k)
        if "single" in ogs:
            F.entry(sw(OG_SINGLE, ec="#7d858c", lw=0.25), 2.8, "another orthogroup (id in the size table)", "og:single")
        F.entry(None, 0, "no strip, none recorded", "og:none")
    F.newline()
    for lt in links_drawn:
        words, _, style = C.LINKS[lt]
        F.entry(lambda x, y_, st=style: P.line([x, x + 4.2], [y_, y_], **st), 4.2, C.LINKS_SHORT[lt], "link:" + lt)
    for s in insets:
        F.entry(None, 0, f"inset: {HAPTXT[s['hap']]} {s['lo'] / 1e6:.3f}–{s['hi'] / 1e6:.3f} Mb magnified {s['mag']:.1f} times", "inset")
    F.entry(None, 0, f"{CG}, $\\mathit{{C.\\ gariepinus}}$ haplotype; {CM}, $\\mathit{{C.\\ macrocephalus}}$ haplotype", "hap")
    # provenance footer
    runs = meta.get("assignment_runs", []); rtxt = "; ".join(runs[:2]) + (f" and {len(runs) - 2} more" if len(runs) > 2 else "")
    foot = [f"Group labels: {'H, run of record' if meta.get('of_record') else 'C, groups not from the run of record'}", f"run {rtxt or 'none'}", f"labels numbered along this page (crosswalk file beside the figure)",
            f"states and reasons of copies outside the trees: {meta.get('reason_source', 'catalogue text (fallback)')}", f"catalogue {meta.get('catalogue_version', '')}", f"{C.ASSEMBLY}", f"{C.VERSION}"]
    F.text(foot, sep="; ", fontsize=SMALL, color="#6f7880", kind="provenance")
    return F


def _finish(K, P, W, Hfin, tabs, info, outbase, formats, dpi, strict, audit_rows):
    fig = P.fig; P.H = Hfin; fig.set_size_inches(W * MMIN, Hfin * MMIN); P.ov.set_ylim(Hfin, 0); fig.canvas.draw(); P.R = fig.canvas.get_renderer()
    info.update(width_mm=W, height_mm=Hfin)
    rows = audit(K, tabs, info, audit_rows)
    if outbase:
        os.makedirs(os.path.dirname(outbase), exist_ok=True)
        with open(outbase + "_AUDIT.tsv", "w", encoding="utf-8", newline="") as fh:
            fh.write(f"# Audit of {os.path.basename(outbase)} written by the renderer ({C.VERSION}, manuscript mode). FAIL in a counting or tracing check stops the export.\n"); rows.to_csv(fh, sep="\t", index=False)
        info["audit_file"] = outbase + "_AUDIT.tsv"
    fails = rows[rows.status == "FAIL"]
    if len(fails) and strict:
        plt.close(fig); raise AuditError("figure audit failed: " + " | ".join(f"{r.check}: {r.detail}" for r in fails.itertuples()))
    if outbase:
        for f in formats:
            fig.savefig(f"{outbase}.{f}", **({"dpi": dpi} if f == "png" else {}))
        info["files"] = [f"{outbase}.{f}" for f in formats]
    info["fig"] = fig
    return rows, info


def _head(P, W, title_parts, subtitle, stamp, letter):
    tx0 = 4.6 if letter else 0.3; y = 2.4
    if letter:
        P.t(0.0, y, letter, fontsize=10.0, fontweight="bold", kind="letter")
    wst = 0.0
    if stamp:
        t_ = P.t(W - 0.4, y, stamp, ha="right", color="#c0392b", fontweight="bold", kind="stamp"); wst = P.wmm(t_) + 3
    lines = _wrap(P, title_parts, W - tx0 - 0.5 - wst, sep=" ", fontsize=FS + 1)
    for i, l in enumerate(lines):
        P.t(tx0, y + 3.8 * i, l, fontsize=FS + 1, fontweight="bold", kind="title")
    y += 3.8 * len(lines) - 0.6
    for l in _wrap(P, subtitle or [], W - tx0 - 0.5, sep="  ·  "):
        P.t(tx0, y + 1.6, l, color="#6f7880", kind="integration"); y += 3.2
    return y + 1.2


def mark_nested(inw):
    """V07: column nested_in = id of another drawn copy on the same strand that overlaps this record over at least half of the shorter of the two. The record that
    stays the copy is the one named in the text, else the annotated one, else the longer one. Nothing is merged: the nested record
    keeps its row, is listed in the audit, is not counted as a copy, and is drawn only in the diagnostic version (own mark)."""
    d = inw.copy(); d["nested_in"] = ""; named = d.in_named_universe.astype(bool) if "in_named_universe" in d.columns else pd.Series(False, index=d.index)
    rank = named.astype(int) * 4 + (d.copy_status == "annotated").astype(int) * 2
    for (h, ch, sd), g in d.groupby(["haplotype", "chromosome", "strand"]):
        g = g.sort_values("start"); idx = list(g.index)
        for i in idx:
            for j in idx:
                if i == j or d.at[j, "nested_in"]:
                    continue
                ov = min(d.at[i, "end"], d.at[j, "end"]) - max(d.at[i, "start"], d.at[j, "start"]); li = d.at[i, "end"] - d.at[i, "start"]; lj = d.at[j, "end"] - d.at[j, "start"]
                if ov >= 0.5 * min(li, lj) and (rank[j], lj) > (rank[i], li) and not (named[i] and named[j]):
                    d.at[i, "nested_in"] = d.at[j, "copy_id"]; break
    return d


def render_pair(tabs, outbase=None, title_parts=None, subtitle=None, stamp=None, letter=None, W=183.0, dpi=1200, formats=("png", "pdf"), inset=True, strict=True, min_w=0.4, tmax=3,
                family_words="family gene", audit_rows=None, run_words=None, detail="main", max_names=12, title_family=None):
    """two tracks at the same physical scale. detail 'main' = manuscript facet: only the copies of the text (column in_named_universe when the
    table has it), no nested records, no orthogroup strip, no discovery letters, no codes; detail 'diagnostic' = everything (supplement)."""
    stamp = stamp or (None if tabs["meta"].get("of_record") else "DRAFT: groups not from the run of record")          # V01: never absent on a page that is not of record
    meta = tabs["meta"]; win = meta["windows"]; cp = tabs["copies"]; inw_all = mark_nested(cp[cp.role == "in the plotted neighbourhood"].reset_index(drop=True)); links = tabs["links"]
    tabs = dict(tabs); rest = cp[cp.role != "in the plotted neighbourhood"].copy(); rest["nested_in"] = ""; tabs["copies"] = pd.concat([inw_all, rest], ignore_index=True)
    has_named = "in_named_universe" in inw_all.columns; nested = inw_all.nested_in != ""
    other = (~inw_all.in_named_universe.astype(bool)) if has_named else pd.Series(False, index=inw_all.index)
    inw = inw_all[~nested & ~other] if detail == "main" else inw_all
    left = inw_all[~inw_all.index.isin(inw.index)]
    WD = W - L0 - R0; rev = {"Gar": False, "Mac": bool(meta["reversed"])}; span = {h: win[h][2] - win[h][1] for h in win}; bpmm = max(span.values()) / WD
    lab = local_labels(inw, meta.get("label_prefix", "C")); ogc, og_multi = og_colours(inw)
    segs = {}
    for h in ("Gar", "Mac"):
        w = span[h] / bpmm; x0 = L0 + (WD - w) / 2; segs[h] = dict(name=h, hap=h, chrom=win[h][0], lo=win[h][1], hi=win[h][2], x0=x0, x1=x0 + w, rev=rev[h])
    cps = {h: inw[inw.haplotype == h] for h in segs}; ins = {}; plans = {}; iplans = {}; codes_on = detail == "diagnostic"; tm = tmax if detail == "main" else max(tmax, 4)
    for h in segs:
        s = choose_inset(segs[h], cps[h], WD, L0, L0 + WD) if inset else None
        if s:
            inside = (cps[h].end > s["lo"]) & (cps[h].start < s["hi"]); ins[h] = s; iplans[h] = plan_glyphs(s, cps[h][inside], lab, s["x0"] - 3, s["x1"] + 3, tm, codes_on)
            plans[h] = plan_glyphs(segs[h], cps[h][~inside], lab, L0, L0 + WD, tm, codes_on)
        else:
            plans[h] = plan_glyphs(segs[h], cps[h], lab, L0, L0 + WD, tm, codes_on)
    P = Page(W, 500, 1.0); K = Ctx(P, tabs, lab, ogc, min_w); K.run_words = run_words or K.run_words; K.detail = detail
    cnt = {h: int((cps[h].nested_in == "").sum()) for h in segs}
    title_parts = title_parts or [f"{title_family or C.FAMILY_NAME.get(meta['family'], meta['family_name'])}: {cnt['Gar']} and {cnt['Mac']} copies", f"on {CG} LG{win['Gar'][0][-2:]} and {CM} LG{win['Mac'][0][-2:]}"]
    y = _head(P, W, title_parts, subtitle, stamp, letter)
    # ---- links to draw and the anchor names written on them (D4): supported one-to-one pairs of neighbours; gene-based pairs of copies with one partner each
    drawn_ids = set(inw.copy_id); LK = []; omitted = {}
    for lt in ("one_to_one_supported", "gene_based_pair", "one_to_one_not_supported", "ambiguous_many"):
        d = links[(links.link_type == lt) & links.drawable] if len(links) else links
        if lt in ("one_to_one_not_supported", "ambiguous_many"):
            omitted[lt] = len(d); P.items += [dict(kind="link_omitted", id=r.link_id, link_type=lt) for r in d.itertuples()]; continue
        for r in d.itertuples():
            if (r.gar_kind == "copy" and r.gar_id not in drawn_ids) or (r.mac_kind == "copy" and r.mac_id not in drawn_ids):
                omitted["link to a record not drawn here"] = omitted.get("link to a record not drawn here", 0) + 1; continue
            LK.append(dict(id=r.link_id, lt=lt, xg=X(segs["Gar"], r.gar_mid), xm=X(segs["Mac"], r.mac_mid), gar_kind=r.gar_kind, gar_id=r.gar_id, mid=r.gar_mid, name=""))
    nbg = tabs["neighbours"]; nbg = nbg[nbg.haplotype == "Gar"].drop_duplicates("gene_id").set_index("gene_id"); cm = ((cps["Gar"].start + cps["Gar"].end) / 2).to_numpy()
    cand = [l for l in LK if l["lt"] == "one_to_one_supported" and l["gar_kind"] == "neighbour" and l["gar_id"] in nbg.index and bool(nbg.label_is_symbol[l["gar_id"]])]
    cand.sort(key=lambda l: float(np.abs(cm - l["mid"]).min()) if len(cm) else 0.0)
    for l in cand[:max_names]:
        l["name"] = str(nbg.label[l["gar_id"]])
    LK.sort(key=lambda l: l["xg"]); hn = 0.0
    for l in LK:
        if l["name"]:
            t_ = P.t(0, 0, l["name"], fontstyle="italic"); hn = max(hn, P.wmm(t_)); t_.remove()
    if hn:
        for l, xl in zip(LK, spread([l["xg"] for l in LK], 2.75, L0 + 1.0, L0 + WD - 1.0)):
            l["xl"] = float(xl)
    else:
        for l in LK:
            l["xl"] = l["xg"]
    IN = 6.3; ING = IN + (hn + 2.2 if hn else 0.0); WEDGE = 3.2; GAPL = 9.0
    yt_in = {}
    if "Gar" in ins:
        y += zone_h(iplans["Gar"]); yt_in["Gar"] = y; y += HTR + IN + WEDGE
    y += zone_h(plans["Gar"]); tG = y; y += HTR + ING + GAPL + IN; tM = y; y += HTR + zone_h(plans["Mac"])
    if "Mac" in ins:
        y += WEDGE + IN; yt_in["Mac"] = y; y += HTR + zone_h(iplans["Mac"])
    tops = {"Gar": tG, "Mac": tM}; up = {"Gar": True, "Mac": False}
    for h in segs:
        s = segs[h]; inside = ((cps[h].end > ins[h]["lo"]) & (cps[h].start < ins[h]["hi"])) if h in ins else pd.Series(False, index=cps[h].index)
        draw_track(K, s, tops[h], up[h], cps[h], show_disc=True); draw_glyphs(K, s, tops[h], up[h], cps[h][~inside], plans[h])
        P.t(0.0, tops[h] + HTR / 2, f"{HAPTXT[h]}\nLG{s['chrom'][-2:]}", color=HAPCOL[h], linespacing=1.0, kind="track_label")
        if h in ins:
            i_ = ins[h]; yi = yt_in[h]; draw_track(K, i_, yi, up[h], cps[h][inside], show_disc=True); draw_glyphs(K, i_, yi, up[h], cps[h][inside], iplans[h])
            a, b = sorted((X(s, i_["lo"]), X(s, i_["hi"]))); e_main = tops[h] if up[h] else tops[h] + HTR; e_in = yi + HTR + IN - 0.6 if up[h] else yi - IN + 0.6
            P.rect(a, tops[h] - 0.25, b - a, HTR + 0.5, fc="none", ec="#7d858c", lw=0.5, zorder=6.2)
            for xm_, xi in ((a, i_["x0"]), (b, i_["x1"])):
                P.line([xm_, xi], [e_main - (0.25 if up[h] else -0.25), e_in], color="#9aa3aa", lw=0.4, zorder=1.5)
            P.line([i_["x0"], i_["x1"]], [e_in, e_in], color="#9aa3aa", lw=0.4, zorder=1.5)
            scale_bar(P, i_["x1"], e_in + (1.7 if up[h] else -1.7), bpmm / i_["mag"], "", target=12.0)
            P.items.append(dict(kind="inset", hap=h, n=i_["n"], mag=i_["mag"], lo=i_["lo"], hi=i_["hi"]))
    eg = tG + HTR; ya = eg + ING; yb = tM - IN; drawn = []; n_named = 0
    for l in LK:
        style = C.LINKS[l["lt"]][2]
        P.line([l["xg"], l["xg"], l["xl"], l["xl"], l["xm"], l["xm"]], [eg, eg + 5.3, eg + IN, ya, yb, tM], zorder=2, alpha=0.9, **style); P.items.append(dict(kind="link", id=l["id"], link_type=l["lt"]))
        if l["name"]:
            tx = P.t(l["xl"], eg + IN + 0.9 + hn / 2, l["name"], rotation=90, ha="center", va="center", fontstyle="italic", kind="gene_name", zorder=6, bbox=dict(fc="white", ec="none", pad=0.6)); tx._fc10_boxed_ok = True; n_named += 1
        if l["lt"] not in drawn:
            drawn.append(l["lt"])
    if n_named:
        K.used.add("anchor_names")
    # ---- scale bar, window ends (one line: no label sits among the links)
    y += 2.6; revs = [h for h in rev if rev[h]]
    scale_bar(P, L0 + WD, y, bpmm, " (both tracks, same scale)"); y += 3.6
    def wtxt(h):
        s = segs[h]; a, b = (s["hi"], s["lo"]) if s["rev"] else (s["lo"], s["hi"])
        return f"{HAPTXT[h]} LG{s['chrom'][-2:]} {a / 1e6:.2f}\u2013{b / 1e6:.2f} Mb" + (", drawn right to left (strands as annotated)" if s["rev"] else "")
    P.t(0.3, y, "Drawn, left to right: " + "; ".join(wtxt(h) for h in segs), color=GREYT, kind="axis_note"); y += 4.0
    lo_cat = {h: int(((left.haplotype == h) & (left.assignment_status != "not_in_catalogue")).sum()) for h in segs}
    if len(left):
        nn = int((left.nested_in != "").sum())
        K.rule_line = (f"Drawn: {cnt['Gar']} and {cnt['Mac']} copies" + (" (those counted in the text)" if has_named else "") + f". Not drawn here (supplementary version): {int((left.haplotype == 'Gar').sum())} {CG} and {int((left.haplotype == 'Mac').sum())} {CM} "
                       f"further catalogue records of the interval" + (f", {nn} of them second records overlapping a copy" if nn else "") + ".")
    fam_boxes = [b for b in P.items if b["kind"] == "box" and b.get("sub") == "family"]; nwide = sum(1 for b in fam_boxes if b["w"] > b["true_w"] + 1e-9)
    K.widened = (nwide, len(fam_boxes))
    F = legend(K, y, W, inw, meta, drawn, list(ins.values()), "", family_words)
    Hfin = F.y + 2.6
    info = dict(layout="pair", detail=detail, reversed=revs, bp_per_mm={h: span[h] / (segs[h]["x1"] - segs[h]["x0"]) for h in segs}, glyph_mode={h: plans[h]["mode"] for h in plans}, glyph_tiers={h: plans[h]["nt"] for h in plans},
                insets={h: dict(lo=ins[h]["lo"], hi=ins[h]["hi"], magnification=round(ins[h]["mag"], 2), copies=ins[h]["n"]) for h in ins}, legend_keys=sorted(F.keys), links_omitted=omitted,
                labels={k: v[0] for k, v in lab.items()}, label_of_copy={r.copy_id: lab[r.group_id][0] for r in inw.itertuples() if r.assignment_status in C.GROUPED},
                gene_slot_mm={h: round((segs[h]["x1"] - segs[h]["x0"]) / max(len(cps[h]) + len(clip(segs[h], tabs["neighbours"])), 1), 2) for h in segs},
                median_copy_box_mm={h: round(float(np.median([b["w"] for b in fam_boxes if b["hap"] == h and b["seg"] == h] or [0])), 2) for h in segs},
                expected_ids=list(inw.copy_id), left_out_catalogue=lo_cat, anchors_named=n_named, widened=K.widened, copies_counted=cnt,
                nested=[f"{r.copy_id} ({r.chromosome}:{r.start}-{r.end}, {r.copy_class}) inside {r.nested_in}" for r in inw_all[nested].itertuples()],
                not_drawn=[f"{r.copy_id} ({r.chromosome}:{r.start}-{r.end}; {r.copy_class}; " + (f"second record overlapping {r.nested_in}" if r.nested_in else "catalogue record outside the copies counted in the text") + ")" for r in left.itertuples()])
    return _finish(K, P, W, Hfin, tabs, info, outbase, formats, dpi, strict, audit_rows)


def render_fragments(tabs, fragments, outbase=None, title_parts=None, subtitle=None, stamp=None, letter=None, W=183.0, dpi=1200, formats=("png", "pdf"), strict=True, min_w=0.4, tmax=3,
                     family_words="family gene", pad_frac=0.03, gap_mm=7.0, audit_rows=None, rule_words="", run_words=None):
    """intervals as rows at ONE common scale; no links. fragments: DataFrame haplotype, chromosome, start, end (not overlapping within a haplotype)."""
    stamp = stamp or (None if tabs["meta"].get("of_record") else "DRAFT: groups not from the run of record")
    meta = tabs["meta"]; cp = tabs["copies"]; inw = cp[cp.role == "in the plotted neighbourhood"].reset_index(drop=True)
    WD = W - L0 - R0; fr = fragments.sort_values(["haplotype", "start"]).reset_index(drop=True).copy()
    pad = (pad_frac * (fr.end - fr.start)).clip(lower=1500).astype(int); fr["lo"] = fr.start - pad; fr["hi"] = fr.end + pad
    bpmm = float((fr.hi - fr.lo).max()) / WD
    lab = local_labels(inw, meta.get("label_prefix", "C")); ogc, _ = og_colours(inw)
    rows = []                                                           # rows of segments, packed in genomic order per haplotype
    for h in ("Gar", "Mac"):
        cur = []; x = L0
        for r in fr[fr.haplotype == h].itertuples():
            w = (r.hi - r.lo) / bpmm
            if cur and x + w > L0 + WD + 1e-6:
                rows.append((h, cur)); cur = []; x = L0
            cur.append(dict(name=f"{h}:{r.start}-{r.end}", hap=h, chrom=r.chromosome, lo=int(r.lo), hi=int(r.hi), x0=x, x1=x + w, rev=False, start=int(r.start), end=int(r.end))); x += w + gap_mm
        if cur:
            rows.append((h, cur))
    P = Page(W, 600, 1.0); K = Ctx(P, tabs, lab, ogc, min_w); K.run_words = run_words or K.run_words
    y = _head(P, W, title_parts or ["Fragments"], subtitle, stamp, letter); drawn_ids = []; first = {"Gar": True, "Mac": True}; plans_all = []
    for h, sg in rows:
        pl = []
        for s in sg:
            c = clip(s, inw); pl.append((s, c, plan_glyphs(s, c, lab, s["x0"] - 2.5, s["x1"] + 2.5, tmax)))
        # a glyph row of one segment must not run into the next segment: check the extents, add tiers by re-planning with leaders inside the row if they collide
        y += max(zone_h(p_) for _, _, p_ in pl); yt = y
        for s, c, p_ in pl:
            draw_track(K, s, yt, True, c, show_disc=True); draw_glyphs(K, s, yt, True, c, p_); drawn_ids += list(c.copy_id)
            nxt = [q["x0"] for q, _, _ in pl if q["x0"] > s["x0"]]; room = (min(nxt) if nxt else W) - s["x0"] - 1.0; rng = f"{s['start'] / 1e6:.2f}–{s['end'] / 1e6:.2f}"
            for txt in (f"LG{s['chrom'][-2:]} {rng} Mb", f"{rng} Mb", rng, rng):
                t_ = P.t(s["x0"], yt + HTR + 7.2, txt, ha="left", fontsize=SMALL, color=GREYT, kind="coord")
                if P.wmm(t_) <= room or txt is rng:
                    break
                t_.remove()
            plans_all.append(p_)
        P.t(0.0, yt + HTR / 2, f"{HAPTXT[h]}\nLG{sg[0]['chrom'][-2:]}" if first[h] else f"{HAPTXT[h]}", color=HAPCOL[h], linespacing=1.0, kind="track_label"); first[h] = False
        y += HTR + 10.2
    y += 0.6
    scale_bar(P, L0 + WD, y, bpmm, " (all rows, same scale)"); y += 3.6
    nd = inw[~inw.copy_id.isin(set(drawn_ids))]
    msg = f"Not in a fragment{rule_words}: {int((nd.haplotype == 'Gar').sum())} {CG} and {int((nd.haplotype == 'Mac').sum())} {CM} copies of the locus (listed in the audit file)"
    P.t(0.3, y, msg, color=GREYT, kind="axis_note"); y += 4.0
    drawn = inw[inw.copy_id.isin(set(drawn_ids))]
    F = legend(K, y, W, drawn, meta, [], [], "", family_words)
    Hfin = F.y + 2.6
    info = dict(layout="fragments", reversed=[], bp_per_mm={s["name"]: (s["hi"] - s["lo"]) / (s["x1"] - s["x0"]) for _, sg in rows for s in sg}, glyph_mode={"all": ",".join(sorted({p_["mode"] for p_ in plans_all}))},
                glyph_tiers={"max": max([p_["nt"] for p_ in plans_all] or [0])}, insets={}, legend_keys=sorted(F.keys), links_omitted={}, labels={k: v[0] for k, v in lab.items()},
                label_of_copy={r.copy_id: lab[r.group_id][0] for r in drawn.itertuples() if r.assignment_status in C.GROUPED}, n_rows=len(rows), n_fragments=len(fr),
                gene_slot_mm={h: round(sum(s["x1"] - s["x0"] for hh, sg in rows for s in sg if hh == h) / max(sum(len(clip(s, inw)) + len(clip(s, tabs["neighbours"])) for hh, sg in rows for s in sg if hh == h), 1), 2) for h in ("Gar", "Mac")},
                median_copy_box_mm={h: round(float(np.median([b["w"] for b in P.items if b["kind"] == "box" and b.get("sub") == "family" and b["hap"] == h] or [0])), 2) for h in ("Gar", "Mac")},
                expected_ids=list(drawn.copy_id), not_drawn=[f"{r.copy_id} ({r.chromosome}:{r.start}-{r.end}; outside every fragment of this rule)" for r in nd.itertuples()])
    return _finish(K, P, W, Hfin, tabs, info, outbase, formats, dpi, strict, audit_rows)


# ------------------------------------------------------------------ audit of a manuscript-mode page
def audit(K, tabs, info, extra_rows=None):
    P = K.P; meta = tabs["meta"]; cp = tabs["copies"]; inw = cp[cp.role == "in the plotted neighbourhood"]; rows = []
    def add(check, ok, value, expected, detail="", warn=False):
        rows.append(dict(check=check, status="PASS" if ok else ("WARN" if warn else "FAIL"), value=value, expected=expected, detail=detail))
    G = [i for i in P.items if i["kind"] == "glyph"]; ids = [g["id"] for g in G]; exp = info["expected_ids"]; cix = inw.drop_duplicates("copy_id").set_index("copy_id")
    add("one_glyph_per_copy_drawn", sorted(ids) == sorted(exp) and len(set(ids)) == len(ids), len(ids), len(exp), "each glyph id is one row of the plot table; no copy has two glyphs (a copy in an inset has its glyph at the inset only)")
    fam_boxes = {}
    for b in P.items:
        if b["kind"] == "box" and b.get("sub") == "family":
            fam_boxes.setdefault(b["id"], []).append(b["seg"])
    add("every_copy_has_a_gene_box", set(fam_boxes) == set(exp), len(fam_boxes), len(set(exp)), "copies with a box in an inset as well: " + str(sum(1 for v in fam_boxes.values() if len(v) > 1)))
    if info["layout"] == "pair":
        e = {}
        try:
            cat = D.read_tsv(meta["catalogue"]); cat = cat[cat.membership_state.isin(["supported", "candidate"])]
            for h in ("Gar", "Mac"):
                ch, lo, hi = meta["windows"][h]; e[h] = int(((cat.hap == h) & (cat.chrom == ch) & (cat.end > lo) & (cat.start < hi)).sum())
        except Exception as ex:
            e = {"error": str(ex)}
        got = {h: sum(1 for g in G if g["hap"] == h and cix.assignment_status.get(g["id"], "") != "not_in_catalogue") + info.get("left_out_catalogue", {}).get(h, 0) for h in ("Gar", "Mac")}
        add("copies_drawn_equal_catalogue_interval", got == e, str(got), str(e), "glyphs of catalogue copies per haplotype against supported + candidate catalogue copies in the two windows (file read again)")
    nu = meta.get("named_universe")
    if nu:
        gotn = {h: int(((inw.haplotype == h) & inw.in_named_universe).sum()) for h in ("Gar", "Mac")}
        drawn_n = {h: sum(1 for g in G if g["hap"] == h and bool(cix.in_named_universe.get(g["id"], False))) for h in ("Gar", "Mac")}
        add("named_copies_in_the_plot_table_equal_the_record_table", gotn == nu["expected"], str(gotn), str(nu["expected"]), nu.get("detail", ""))
        if info["layout"] == "pair":
            add("named_copies_drawn", drawn_n == nu["expected"], str(drawn_n), str(nu["expected"]), "copies of the named universe with a glyph on this page")
        else:
            add("named_copies_drawn", True, str(drawn_n), "<= " + str(nu["expected"]), "fragments layout: copies outside every fragment are listed under not_drawn")
    stc = {}; cls = {}
    for g in G:
        stc[g["status"]] = stc.get(g["status"], 0) + 1; c_ = C.STATE_CLASS.get(g["status"], g["status"]); cls[c_] = cls.get(c_, 0) + 1
    add("glyphs_by_state", True, "; ".join(f"{k}={v}" for k, v in sorted(stc.items())), len(G), "by final class: " + "; ".join(f"{k}={v}" for k, v in sorted(cls.items())))
    for h in ("Gar", "Mac"):
        hs = {}
        for g in G:
            if g["hap"] == h:
                c_ = C.STATE_CLASS.get(g["status"], g["status"]); hs[c_] = hs.get(c_, 0) + 1
        add(f"glyphs_by_state_{h}", True, "; ".join(f"{k}={v}" for k, v in sorted(hs.items())), sum(hs.values()), "")
    bad = []
    for g in G:
        r = cix.loc[g["id"]]
        if g["status"] != r.assignment_status:
            bad.append(f"{g['id']}: drawn {g['status']}, table {r.assignment_status}")
        elif g["status"] in C.GROUPED and (not r.group_id or not str(r.assignment_file) or not os.path.exists(str(r.assignment_file)) or K.lab.get(r.group_id, ("", ""))[0] != g["label"] or K.lab[r.group_id][1] != g["colour"]):
            bad.append(f"{g['id']}: group glyph without a group id, an assignment file on disk or the label of the lookup")
        elif g["status"] not in C.GROUPED and (g["group_id"] or g["colour"]):
            bad.append(f"{g['id']}: status {g['status']} drawn with a group")
    add("glyph_state_group_and_label_from_the_plot_table", not bad, len(bad), 0, "; ".join(bad[:6]))
    wrong = [g["id"] for g in G if (cix.group_residual[g["id"]] == "yes") != (g["status"] == "assigned_residual")]
    add("residual_groups_carry_the_residual_mark", not wrong, len(wrong), 0, f"copies in residual groups: {int((inw.group_residual == 'yes').sum())} in the plot table; residual kind not recorded: {int((inw.group_residual == 'not_recorded').sum())}")
    badc = [g["id"] for g in G if K.detail == "diagnostic" and not g.get("nested") and g["status"] in ("not_tree_eligible", "not_in_a_tree", "excluded_from_assignment") and g["code"] != str(cix.reason_code[g["id"]])]
    add("reason_codes_equal_the_plot_table", not badc, len(badc), 0, "codes drawn: " + ", ".join(sorted({g['code'] for g in G if g['code']})))
    labs = {}
    for g in G:
        if g["label"]:
            labs.setdefault(g["label"], set()).add((g["group_id"], g["colour"]))
    cols = [v[1] for v in K.lab.values()]
    add("one_label_one_colour_per_group", all(len(v) == 1 for v in labs.values()) and len(set(cols)) == len(cols), len(labs), len(labs), f"{len(K.lab)} groups on the page; palette of {len(GROUP_PALETTE)} hand-picked colours" + ("; more groups than hand-picked colours" if len(K.lab) > len(GROUP_PALETTE) else ""))
    bp = list(info["bp_per_mm"].values()); eq = max(bp) - min(bp) <= 1e-6 * max(bp)
    add("identical_physical_scale_bp_per_mm", eq, f"{min(bp):.3f}-{max(bp):.3f}", "equal", "bp per mm of every track or row (insets carry their own scale bar): " + "; ".join(f"{k} {v:.1f}" for k, v in list(info["bp_per_mm"].items())[:6]))
    sb = [i for i in P.items if i["kind"] == "scale_bar"]
    add("scale_bar_drawn", len(sb) >= 1 and all(abs(i["bp"] / i["mm"] - i["bp_per_mm"]) < 1e-6 * i["bp_per_mm"] for i in sb), len(sb), ">= 1", "; ".join(f"{i['bp']:.0f} bp = {i['mm']:.2f} mm" for i in sb))
    B = [i for i in P.items if i["kind"] == "box"]
    bs = [b["id"] for b in B if (b["strand"] == "+") != b["y_above"] and b["strand"] in "+-"]
    add("strand_above_below_as_annotated", not bs, len(bs), 0, "; ".join(map(str, bs[:5])))
    bw = [b["id"] for b in B if b["w"] + 1e-9 < b["true_w"]]
    add("box_width_from_coordinates_only", not bw, len(bw), 0, f"width = gene length at the track scale, never below it; drawing minimum {K.min_w} mm for family copies: {sum(1 for b in B if b.get('sub') == 'family' and b['w'] > b['true_w'] + 1e-9)} family boxes widened to the minimum")
    miss = sorted(k for k in K.used if k not in info["legend_keys"])
    add("every_colour_and_mark_in_the_key", not miss, len(miss), 0, "; ".join(miss) or "every drawn class has a key entry")
    gb = [(g["id"], g["bbox"]) for g in G]; gcol = [f"{gb[i][0]} x {gb[j][0]}" for i in range(len(gb)) for j in range(i + 1, len(gb)) if _ov(gb[i][1], gb[j][1])]
    add("glyph_glyph_overlap", not gcol, len(gcol), 0, "; ".join(gcol[:5]))
    texts = [t for t in P.fig.findobj(mtext.Text) if t.get_visible() and t.get_text().strip()]
    tb = [(t, P.bbox_mm(t)) for t in texts if getattr(t, "_fc10_kind", "") not in ("glyph_label",)]
    tt = [f"'{tb[i][0].get_text()[:16]}' x '{tb[j][0].get_text()[:16]}'" for i in range(len(tb)) for j in range(i + 1, len(tb)) if _ov(tb[i][1], tb[j][1], 0.15)]
    add("text_text_overlap", not tt, len(tt), 0, "labels, codes, names and key texts against each other (V09: a collision stops the export): " + "; ".join(tt[:6]))
    gt = [f"{g[0]} x '{t.get_text()[:16]}'" for g in gb for t, b in tb if _ov(g[1], b, 0.1) and getattr(t, "_fc10_owner", None) != g[0]]
    add("glyph_text_overlap", not gt, len(gt), 0, "every text, codes included, against the glyphs of OTHER copies (V09: a collision stops the export): " + "; ".join(gt[:6]))
    grp = {}
    for g in G:
        if g["label"]:
            grp.setdefault(g["label"], set()).add(g["status"])
    mixed = sorted(k for k, v in grp.items() if len(v) > 1)
    add("one_residual_kind_per_group", not mixed, len(mixed), 0, "V03: every copy of a group label is drawn with the same kind (plain or residual): " + ", ".join(mixed))
    if meta.get("of_record"):
        fb_ = sorted({x for v in inw.fallbacks.astype(str) for x in v.split("; ") if x}); nr_ = int((inw.group_residual == "not_recorded").sum())
        add("run_of_record_without_fallback", not fb_ and not nr_, len(fb_) + nr_, 0, "V01: a page declared of record fails on any fallback or any residual kind not recorded: " + "; ".join(fb_[:4]) + (f"; residual kind not recorded for {nr_} copies" if nr_ else ""))
    add("stamp_present_unless_of_record", bool(meta.get("of_record")) or any(getattr(t, "_fc10_kind", "") == "stamp" for t in texts), "", "", "V01: a page that is not of record always carries its stamp")
    add("nested_records", True, len(info.get("nested", [])), "", "V07: second records overlapping another drawn copy on the same strand over >= half of the shorter one (kept copy: named in the text, else annotated, else longer); not counted as copies; drawn only in the diagnostic version: " + "; ".join(info.get("nested", [])) if info.get("nested") else "none")
    add("boxes_widened_to_the_drawing_minimum", True, f"{info.get('widened', ('', ''))[0]} of {info.get('widened', ('', ''))[1]}", "", f"V08: stated in the key of the page; minimum {K.min_w} mm")
    add("anchor_names_written", True, info.get("anchors_named", 0), "", "D4: gene symbols of neighbours with a supported one-to-one partner, nearest to the copies first")
    outp = [t.get_text()[:20] for t, b in [(t, P.bbox_mm(t)) for t in texts] if b[0] < -0.3 or b[1] < -0.3 or b[2] > P.W + 0.3 or b[3] > P.H + 0.3]
    add("text_inside_page", not outp, len(outp), 0, "; ".join(outp[:5]), warn=True)
    gout = [g["id"] for g in G if g["bbox"][0] < -0.2 or g["bbox"][2] > P.W + 0.2]
    add("glyphs_inside_page", not gout, len(gout), 0, "; ".join(gout[:5]))
    fs = min(t.get_fontsize() for t in texts)
    add("smallest_text_pt_at_printed_width", fs >= 6.49, round(fs, 2), ">= 6.5", f"page {info['width_mm']:.0f} mm wide; fonts are in pt at that width", warn=True)
    add("page_height_mm", info["height_mm"] <= 229, round(info["height_mm"], 1), "<= 229 mm (A4 with the caption on the page)", f"width {info['width_mm']:.1f} mm", warn=True)
    add("links", True, sum(1 for i in P.items if i["kind"] == "link"), "", "drawn: supported one-to-one pairs of neighbours and gene-based pairs with one partner each; not drawn in manuscript mode: " + "; ".join(f"{k} {v}" for k, v in info.get("links_omitted", {}).items()))
    add("insets", True, len(info.get("insets", {})), "", "; ".join(f"{h}: {v}" for h, v in info.get("insets", {}).items()) or "none")
    nd = info.get("not_drawn", [])
    add("not_drawn_or_dropped", True, len(nd), "", "; ".join(nd) or "nothing dropped: every copy of the plot table in the interval is drawn")
    fbs = sorted({x.split(":")[0] for v in inw.fallbacks.astype(str) for x in v.split("; ") if x})
    add("fallbacks_used_because_columns_absent", True, len(fbs), "0 when the upstream columns exist", "; ".join(sorted({x for v in inw.fallbacks.astype(str) for x in v.split('; ') if x})) or "none")
    add("gene_slot_and_box_width_mm", True, str(info.get("gene_slot_mm")), "", f"track width / (copies + other genes) per haplotype; median width of a family-copy box: {info.get('median_copy_box_mm')}")
    for r in (extra_rows or []):
        rows.append(r)
    return pd.DataFrame(rows)


def crosswalk(tabs, info, path):
    """local label -> group id of the assignment file, with the residual kind and the copies on the page"""
    cp = tabs["copies"]; inw = cp[(cp.role == "in the plotted neighbourhood") & cp.assignment_status.isin(C.GROUPED)]; rows = []
    for gid, lab in info["labels"].items():
        d = inw[inw.group_id == gid]
        rows.append(dict(figure_label=lab, group_id=gid, residual_group=";".join(sorted(set(d.group_residual))), copies_Gar=int((d.haplotype == "Gar").sum()), copies_Mac=int((d.haplotype == "Mac").sum()),
                         subset_tree=";".join(sorted(set(d.subset_id))), taxonomic_level=";".join(sorted(set(d.taxonomic_level))), assignment_run=";".join(sorted(set(d.assignment_run))),
                         node_support=";".join(sorted(set(d.node_cut_support)))[:300], copies=";".join(d.copy_id)))
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as f:
        f.write("# Crosswalk of the labels on this figure (numbered along the page) to the group ids of the assignment files. Labels are local to the figure; the group id is the stable id.\n")
        pd.DataFrame(rows).to_csv(f, sep="\t", index=False)
    return path

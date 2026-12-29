"""treeprofile: a gene tree with the substitutions of every protein below its leaf and the variants of a cohort on them (29 Dec 2026, port of Fig. 8A of MS2B).

One column per leaf. Above: the tree, a sign per node (duplication, speciation; open = support below the limits of the caller). Below: the alignment in windows,
colour = share of the residues that differ from the consensus of the drawn proteins; grey = fewer than half of the window has a residue; points = variants of the cohort.
Left: the domains, one box per occurrence, at the median place over the proteins that have it there (places in under a tenth of its proteins are only listed). The tree, its root, the events and the scores are given.

SPEC (JSON; paths relative to the spec)
  title, pin {text, colour}
  nodes      TSV: node, parent (empty = root), length [, tip (leaf id), event (duplication | speciation | empty = not assessed), support_ok (yes | no | empty)]
             leaves are drawn in the order of their rows
  tips       TSV: tip, group [, label (up to 3 characters), copy_id, no_variants (reason why the cohort says nothing about it)]
  groups     [{key, text, colour [, italic]}]
  alignment  FASTA with the leaf ids, one length
  proteins   optional FASTA with the full proteins (needed for variants and domains)
  variants   optional TSV: tip, position (1-based residue of the full protein), ref_aa, score; variant_limit: a point is drawn at score <= limit
  domains    optional TSV: tip, start, end (1-based inclusive), name; domain_colours {name: colour}: only these are drawn
  window (columns, default 6), scale_text (unit of the scale bar), support_text, variant_text, note (sentence below), width_mm
A leaf without a measured cohort (no_variants) is no leaf without variants: the page says so below the profile.
A residue is brought to its alignment column through the protein itself: the aligned residues must be found in the full protein in their order; otherwise its variants are counted as not placed."""
import json
import math
import os

import numpy as np

from . import familycard as FC
from . import locusmap as LM

NAME, VERSION = "treeprofile", "0.1.0.dev0"
INK, MID, SPE, POINT, NODATA = "#17252D", "#6b7680", "#6b9a1f", "#f0440e", "#d9dde0"
BLUES = ["#f3f7fb", "#bcd6ea", "#5f9fcf", "#23669f", "#0d2f55"]
HT, HP, HL = 25.0, 34.0, 4.8                                                        # mm: tree, profile, row of leaf labels
TIPCOLS = ["place", "tip", "group", "label", "copy_id", "protein_length", "aligned_residues", "share_different_from_consensus", "domains", "variants", "variants_at_or_below_limit", "variants_placed", "variants_not_placed", "no_variants"]
VARCOLS = ["tip", "place", "position", "ref_aa", "score", "column", "at_or_below_limit", "state", "other_column_possible"]
NODECOLS = ["node", "parent", "tip", "event", "support_ok", "distance_from_root", "leaves"]
WINCOLS = ["window", "first_column", "end_column", "tip", "residues", "different", "share_different"]


class ProfileError(ValueError):
    pass


def fasta(path, what):
    d, k = {}, None
    if not os.path.isfile(path):
        raise ProfileError("%s: file %s is not there" % (what, os.path.basename(path)))
    with open(path, encoding="utf-8-sig") as fh:
        for l in fh:
            if l.startswith(">"):
                k = (l[1:].split() or [""])[0]
                if not k or k in d:
                    raise ProfileError("%s: id %r is empty or stands twice" % (what, k))
                d[k] = []
            elif l.strip():
                if k is None:
                    raise ProfileError("%s: no FASTA file" % what)
                d[k].append(l.strip().upper())
    return {k: "".join(v) for k, v in d.items()}


def embed(part, full):
    """place in `full` of every letter of `part`, letters kept in order, with as many neighbours kept together as possible; None = part is not contained in full"""
    n, m = len(part), len(full)
    if not n or n > m:
        return None
    P, F = np.frombuffer(part.encode("ascii", "replace"), np.uint8), np.frombuffer(full.encode("ascii", "replace"), np.uint8)
    NO = -10 ** 6
    M = np.where(F == P[0], 0, NO).astype(np.int32)
    back = np.zeros((n, m), np.int32)
    for i in range(1, n):
        best = np.maximum.accumulate(M)
        first = np.where(M == best, np.arange(m), 0)
        first = np.maximum.accumulate(np.where(np.r_[True, best[1:] > best[:-1]], first, 0))   # first place that reaches the best so far
        far = np.r_[NO, best[:-1]]
        step = np.r_[NO, M[:-1] + 1]
        take = step >= far
        back[i] = np.where(take, np.arange(m) - 1, np.r_[0, first[:-1]])
        M = np.where((F == P[i]) & (np.maximum(step, far) >= 0), np.maximum(step, far), NO).astype(np.int32)
    j = int(M.argmax())
    if M[j] < 0:
        return None
    out = [j]
    for i in range(n - 1, 0, -1):
        j = int(back[i, j])
        out.append(j)
    return out[::-1]


def doubtful(part, full):
    """places in `part` whose letter could stand at more than one place of `full` with the same number of neighbours kept together"""
    return choices(part, full)[0]


def choices(part, full):
    """-> (places in `part` with more than one equally good place in `full`, places in `full` that at least one of the equally good ways uses)"""
    def run(P, F):
        n, m, NO = len(P), len(F), -10 ** 6
        M = np.full((n, m), NO, np.int32)
        M[0] = np.where(F == P[0], 0, NO)
        for i in range(1, n):
            far = np.r_[NO, np.maximum.accumulate(M[i - 1])[:-1]]
            v = np.maximum(np.r_[NO, M[i - 1][:-1] + 1], far)
            M[i] = np.where((F == P[i]) & (v >= 0), v, NO)
        return M
    P, F = (np.frombuffer(x.encode("ascii", "replace"), np.uint8) for x in (part, full))
    T = run(P, F) + run(P[::-1], F[::-1])[::-1, ::-1]
    best = T == T.max(axis=1, keepdims=True)
    return {int(i) for i in np.flatnonzero(best.sum(axis=1) > 1)}, {int(i) for i in np.flatnonzero(best.any(axis=0))}


def number(v, what):
    try:
        x = float(v)
    except (TypeError, ValueError):
        x = math.nan
    if not math.isfinite(x):
        raise ProfileError("%s: %r is no number" % (what, v))
    return x


def colour(c, what):
    from matplotlib.colors import is_color_like, to_hex, to_rgba
    if not is_color_like(c) or not to_rgba(c)[3]:
        raise ProfileError("%s: %r is no colour" % (what, c))
    return to_hex(c)


def load(path):
    base = os.path.dirname(os.path.abspath(path))
    try:
        with open(path, encoding="utf-8-sig") as fh:
            S = json.load(fh)
    except (OSError, ValueError) as e:
        raise ProfileError("spec: cannot be read (%s)" % e)
    if not isinstance(S, dict):
        raise ProfileError("spec: not a set of fields")
    inputs = []

    def file(k):
        f = os.path.join(base, S[k])
        if not os.path.isfile(f):
            raise ProfileError("%s: file %s is not there" % (k, S[k]))
        inputs.append("%s %s md5 %s" % (k, os.path.basename(f), LM._md5(f)))
        return f

    def table(k, need):
        if not S.get(k):
            return None
        cols, rows = FC._rows(file(k))
        miss = [c for c in need if c not in cols]
        if miss:
            raise ProfileError("%s: column %s is missing" % (k, miss[0]))
        return rows
    for k in ("nodes", "tips", "alignment", "groups"):
        if not S.get(k):
            raise ProfileError("spec: %s is missing" % k)
    G = {}
    for g in S["groups"]:
        if not g.get("key") or g["key"] in G:
            raise ProfileError("groups: a key is empty or stands twice")
        G[g["key"]] = dict(g, colour=colour(g.get("colour"), "group " + g["key"]))
    look = {}
    for g in G.values():
        if look.setdefault(g["colour"], g.get("text") or g["key"]) != (g.get("text") or g["key"]):
            raise ProfileError("groups: %s and %s have the same colour" % (look[g["colour"]], g.get("text") or g["key"]))
    # ---- tree
    N = {}
    for r in table("nodes", ["node", "parent", "length"]):
        if not r["node"] or r["node"] in N:
            raise ProfileError("nodes: %r is empty or stands twice" % r["node"])
        r["length"] = number(r["length"] if r["length"] or r["parent"] else 0, "length of " + r["node"])                 # only the root may have none
        r["kids"], r["tip"] = [], r.get("tip") or ""
        r["event"], r["support_ok"] = (r.get("event") or "").lower(), (r.get("support_ok") or "").lower()
        if r["length"] < 0 or r["event"] not in ("", "duplication", "speciation") or r["support_ok"] not in ("", "yes", "no"):
            raise ProfileError("nodes: length, event or support_ok of %s cannot be used" % r["node"])
        N[r["node"]] = r
    roots = [r for r in N.values() if not r["parent"]]
    if len(roots) != 1:
        raise ProfileError("nodes: exactly one node without a parent is the root, found %d" % len(roots))
    for r in N.values():
        if r["parent"]:
            if r["parent"] not in N:
                raise ProfileError("nodes: parent %s of %s is not in the table" % (r["parent"], r["node"]))
            N[r["parent"]]["kids"].append(r)
    root = roots[0]
    root["dist"], order, todo, seen = 0.0, [], [root], 0
    while todo:
        r = todo.pop()
        seen += 1
        for k in r["kids"]:
            k["dist"] = r["dist"] + k["length"]
        todo += r["kids"][::-1]
        if not r["kids"]:
            if not r["tip"]:
                raise ProfileError("nodes: leaf %s has no tip" % r["node"])
            order.append(r)
        elif r["tip"]:
            raise ProfileError("nodes: %s has a tip and children" % r["node"])
    if seen != len(N):
        raise ProfileError("nodes: %d nodes do not hang on the root" % (len(N) - seen))
    ids = [r["tip"] for r in order]
    if len(set(ids)) < len(ids):
        raise ProfileError("nodes: a tip stands at two leaves")
    if not 2 <= len(ids) <= 160:
        raise ProfileError("the tree has %d leaves; 2 to 160 fit on the page" % len(ids))
    T = {}
    for r in table("tips", ["tip", "group"]):
        if not r["tip"] or r["tip"] in T:
            raise ProfileError("tips: %r is empty or stands twice" % r["tip"])
        T[r["tip"]] = r
    for t in ids:
        if t not in T:
            raise ProfileError("tips: leaf %s is missing" % t)
        if T[t]["group"] not in G:
            raise ProfileError("tips: group %r of %s is not in the spec" % (T[t]["group"], t))
        if len(T[t].get("label") or "") > 3:
            raise ProfileError("tips: label %s of %s is longer than 3 characters" % (T[t]["label"], t))
    # ---- alignment
    A = fasta(file("alignment"), "alignment")
    miss = [t for t in ids if t not in A]
    if miss:
        raise ProfileError("alignment: leaf %s is missing" % miss[0])
    if len({len(A[t]) for t in ids}) != 1:
        raise ProfileError("alignment: the sequences do not have one length")
    M = np.array([list(A[t].replace(".", "-")) for t in ids])
    gap = np.isin(M, ["-", "X", "?", "*"])                                                # X is no known residue
    wn = int(number(S.get("window", 6), "window"))
    if not 1 <= wn <= M.shape[1]:
        raise ProfileError("window must lie between 1 and the length of the alignment")
    cons, ties = [], 0
    for c, g in zip(M.T, gap.T):
        v, k = np.unique(c[~g], return_counts=True)
        ties += bool(len(v)) and int((k == k.max()).sum() > 1)
        cons.append(v[k.argmax()] if len(v) else "-")                                # a tie goes to the first letter of the alphabet
    dif = (M != np.array(cons)) & ~gap
    nw = math.ceil(M.shape[1] / wn)
    res = np.array([(~gap[:, i * wn:(i + 1) * wn]).sum(1) for i in range(nw)])
    dd = np.array([dif[:, i * wn:(i + 1) * wn].sum(1) for i in range(nw)])
    need = np.array([min(wn, M.shape[1] - i * wn) / 2 for i in range(nw)])[:, None]
    share = np.where(res >= need, dd / np.maximum(res, 1), np.nan)
    # ---- residues to columns
    F = fasta(file("proteins"), "proteins") if S.get("proteins") else {}
    F = {k: v.rstrip("*") for k, v in F.items()}
    V, D = table("variants", ["tip", "position", "ref_aa", "score"]), table("domains", ["tip", "start", "end", "name"])
    if (V or D) and not F:
        raise ProfileError("spec: variants and domains need the full proteins")
    col, vague, open_ = {}, {}, {}
    want = {r["tip"] for r in (V or []) + (D or [])}
    for i, t in enumerate(ids):
        if t in F and t in want:
            c = np.flatnonzero(~np.isin(M[i], ["-", "*"]))                          # the sign of a stop is no residue
            e = embed("".join(M[i][c]), F[t])
            two, used = (set(), set()) if e is None else choices("".join(M[i][c]), F[t])
            vague[t], open_[t] = {e[q] + 1 for q in two} if two else set(), {q + 1 for q in used}
            col[t] = None if e is None else {q + 1: int(k) for q, k in zip(e, c)}
    lim = number(S.get("variant_limit", 0), "variant_limit") if V is not None else None
    place, vs, other = {t: i for i, t in enumerate(ids)}, [], 0
    for r in V or []:
        t = r["tip"]
        if t not in place:
            other += 1
            continue
        if T[t].get("no_variants"):
            raise ProfileError("variants: %s has variants, but the tip table says there are none to see (%s)" % (t, T[t]["no_variants"]))
        k, s = number(r["position"], "variant position of " + t), number(r["score"], "variant score of " + t)
        if k != int(k) or k < 1:
            raise ProfileError("variants: position %r of %s" % (r["position"], t))
        k = int(k)
        st = "no full protein" if t not in F else "beyond the protein" if k > len(F[t]) else "other residue in the protein" if F[t][k - 1] != r["ref_aa"].upper() else "alignment and protein differ" if col[t] is None else "column not in the alignment" if k not in col[t] else "placed"
        vs.append(dict(tip=t, place=place[t], position=k, ref_aa=r["ref_aa"], score=s, column=col[t][k] if st == "placed" else "", at_or_below_limit="yes" if s <= lim else "no", state=st, other_column_possible="yes" if st == "placed" and k in vague[t] or st == "column not in the alignment" and k in open_[t] else "no" if st in ("placed", "column not in the alignment") else ""))
    arch, doms, dc, plain, rare, lostd = [], {}, S.get("domain_colours") or {}, {}, [], {}

    def lose(why, n):
        lostd[why, n] = lostd.get((why, n), 0) + 1
    for r in D or []:
        if r["tip"] not in place:
            lose("the protein is not in the tree", r["name"])
        if r["tip"] in place and r["name"] not in dc:
            plain[r["name"]] = plain.get(r["name"], 0) + 1
        if r["tip"] in place and r["name"] in dc:
            a, b = number(r["start"], "domains"), number(r["end"], "domains")
            if not 1 <= a <= b or a != int(a) or b != int(b):
                raise ProfileError("domains: %s to %s of %s" % (r["start"], r["end"], r["tip"]))
            h = (int(a), int(b), r["name"])
            if h in doms.setdefault(r["tip"], []):
                raise ProfileError("domains: %s, %d to %d of %s stands twice" % (r["name"], *h[:2], r["tip"]))
            doms[r["tip"]].append(h)
    for n, c in dc.items():
        q = []
        for t, L in doms.items():
            for a, b, m in L:
                if m != n:
                    continue
                k = [col[t][i] for i in range(a, b + 1) if i in col[t]] if col.get(t) else []
                if k:
                    q.append((k[0], k[-1] + 1, t))
                    if b > len(F[t]):
                        lose("the end lies beyond the protein, drawn up to its end", n)
                else:
                    lose("no full protein" if t not in F else "alignment and protein differ" if not col.get(t) else "beyond the protein" if a > len(F[t]) else "no residue of it is in the alignment", n)
        sets = []                                                                    # a domain can occur more than once in a protein: one box per occurrence
        per = {}
        for x in q:
            per.setdefault(x[2], []).append(x)
        for t in sorted(per, key=lambda t: (-len(per[t]), place[t])):                # proteins with most occurrences first; every occurrence joins the box it overlaps best
            mid, fit = [(np.median([x[0] for x in g]), np.median([x[1] for x in g])) for g in sets], []
            for i, (a, b, _) in enumerate(per[t]):
                for j, (u, v) in enumerate(mid):
                    both = min(b, v) - max(a, u)
                    if both >= .5 * min(b - a, v - u):
                        fit.append((-both / (max(b, v) - min(a, u)), i, j))
            done, full = set(), set()
            for _, i, j in sorted(fit):
                if i not in done and j not in full:
                    sets[j].append(per[t][i])
                    done.add(i)
                    full.add(j)
            sets += [[x] for i, x in enumerate(per[t]) if i not in done]
        have = len(per)
        sets.sort(key=lambda g: -len(g))
        big, kept = [], []
        for g in sets:                                                               # a piece of a box that more proteins have is no second occurrence
            u, v = np.median([x[0] for x in g]), np.median([x[1] for x in g])
            if any(k > len(g) and min(v, y) - max(u, x) >= .8 * (v - u) for x, y, k in big):
                for _ in g:
                    lose("a piece inside a box that more proteins have", n)
                continue
            big.append((u, v, len(g)))
            kept.append(g)
        sets = sorted(kept, key=lambda g: np.median([x[0] + x[1] for x in g]))
        for g in sets:
            (arch if len(g) >= .1 * have else rare).append((n, colour(c, "domain " + n), float(np.median([x[0] for x in g])), float(np.median([x[1] for x in g])), len(g)))
    return dict(S=S, G=G, N=N, root=root, order=order, ids=ids, T=T, M=M, gap=gap, dif=dif, share=share, res=res, dd=dd, wn=wn, F=F, V=V, vs=vs, lim=lim, other=other, arch=arch, plain=plain, rare=rare, lostd=lostd, ties=ties, doms=doms, inputs=inputs)


def page(d):
    from matplotlib.collections import LineCollection, PolyCollection
    from matplotlib.colors import LinearSegmentedColormap
    S, ids, N = d["S"], d["ids"], d["N"]
    W = number(S.get("width_mm", 183), "width_mm")
    if not 120 <= W <= 260:
        raise ProfileError("width_mm must lie between 120 and 260")
    n, nc, x0, x1, audit = len(ids), d["M"].shape[1], 14.5, W - 1.5, []
    cw = (x1 - x0) / n
    if cw > 6:
        cw = 6.0
        x1 = x0 + cw * n
    p = FC.Page(W, 120)
    t, short = p.fit(S.get("title") or "Gene tree and substitution profile", W - 20, 7.7)
    q = p.text(5.2 if S.get("letter") else 1, 3.4, t, 7.2, fontweight="bold")
    if S.get("letter"):
        p.text(1, 3.4, S["letter"], 9, fontweight="bold")
    if short:
        audit.append(dict(check="text shortened", item="title", value=S["title"]))
    if S.get("pin"):
        p.pin((5.2 if S.get("letter") else 1) + p.width(q) + 3, 3.4, str(S["pin"]["text"])[:3], colour(S["pin"].get("colour", INK), "pin"))
    vt = S.get("variant_text") or "variants of the cohort with a score of %g or less" % (d["lim"] or 0)
    p.text(5.2 if S.get("letter") else 1, 7.0, "%d proteins; blue, substitutions against their consensus%s" % (n, "; red points, " + vt if d["V"] is not None else ""), 5.8, MID)
    shown = [v for v in d["vs"] if v["state"] == "placed" and v["at_or_below_limit"] == "yes"]
    y = 10.4
    if d["V"] is not None:
        can = [t for t in ids if not d["T"][t].get("no_variants")]
        low = {v["tip"] for v in d["vs"] if v["at_or_below_limit"] == "yes"}
        lost = sum(v["at_or_below_limit"] == "yes" for v in d["vs"]) - len(shown)
        spots = len({(v["place"], v["column"]) for v in shown})
        p.text(5.2 if S.get("letter") else 1, 10.2, "%d of %d proteins with variant data carry such a variant (%d variants, %d on the profile%s%s)." % (len(low), len(can), len(shown) + lost, len(shown), " at %d places" % spots if spots < len(shown) else "", ", %d could not be placed" % lost if lost else ""), 5.8)
        y = 13.6
    # ---- tree
    top, deep = y + 1.6, max(r["dist"] for r in d["order"]) or 1
    X = {r["node"]: x0 + cw * (i + .5) for i, r in enumerate(d["order"])}
    Y = lambda v: top + v / deep * HT
    post, todo = [], [d["root"]]
    while todo:
        r = todo.pop()
        post.append(r)
        todo += r["kids"]
    seg = []
    for r in post[::-1]:
        if r["kids"]:
            X[r["node"]] = sum(X[k["node"]] for k in r["kids"]) / len(r["kids"])
            r["leaves"] = sum(k["leaves"] for k in r["kids"])
            seg += [[(X[k["node"]], Y(r["dist"])), (X[k["node"]], Y(k["dist"]))] for k in r["kids"]]
            seg.append([(min(X[k["node"]] for k in r["kids"]), Y(r["dist"])), (max(X[k["node"]] for k in r["kids"]), Y(r["dist"]))])
        else:
            r["leaves"] = 1
    yl = top + HT + 1.6
    p.ax.add_collection(LineCollection([[(X[r["node"]], Y(r["dist"])), (X[r["node"]], yl)] for r in d["order"]], colors="#cfd6db", linewidths=.35, zorder=1))
    p.ax.add_collection(LineCollection(seg, colors="#36424c", linewidths=.6, zorder=2, capstyle="projecting"))
    ms = 2.9 if n <= 90 else 2.0
    kinds = set()
    for r in post:
        if r["kids"]:
            k = (r["event"], r["support_ok"])
            kinds.add(k)
            c = {"duplication": INK, "speciation": SPE}.get(r["event"], MID)
            m = {"duplication": "s", "speciation": "o"}.get(r["event"], "D")
            p.ax.plot([X[r["node"]]], [Y(r["dist"])], marker=m, ms=ms if m != "D" else ms * .7, mfc=c if r["support_ok"] == "yes" else "white" if r["support_ok"] == "no" else "#c9d0d5", mec=c, mew=.55, zorder=4)
        else:
            p.ax.plot([X[r["node"]]], [Y(r["dist"])], marker="o", ms=2.4, mfc=d["G"][d["T"][r["tip"]]["group"]]["colour"], mec="none", zorder=4)
    e = 10 ** math.floor(math.log10(deep / 2))
    bar = max(k * e for k in (1, 2, 5) if k * e <= deep / 2)
    yb = top + HT * .62
    p.line([x0 - 1.2] * 2, [yb, yb + bar / deep * HT], INK, .9)
    p.text(x0 - 2, yb + bar / deep * HT / 2, "%g" % bar, 5.6, ha="right")
    # ---- labels of the leaves
    lab = [str(d["T"][t].get("label") or "") for t in ids]
    fs = 5.5
    fits = max([p.measure(s, fs, fontweight="bold") for s in lab] + [0]) <= cw * 1.02
    if any(lab) and not fits:
        audit.append(dict(check="labels of the leaves not printed, no room", item="see _TIPS", value=n))
    for i, t in enumerate(ids):
        g = d["G"][d["T"][t]["group"]]
        p.rect(x0 + i * cw + cw * .04, yl, cw * .92, HL - 1.2, g["colour"], z=2)
        if fits and lab[i]:
            p.text(x0 + (i + .5) * cw, yl + (HL - 1.2) / 2 + .05, lab[i], fs, "white", ha="center", fontweight="bold", zorder=5, **(dict(fontstyle="italic") if str(g.get("italic", "")).lower() in ("yes", "true", "1") else {}))
    p.text(x0 - 2, yl + (HL - 1.2) / 2, S.get("label_word") or "copy", 5.8, ha="right")
    # ---- profile
    y0 = yl + HL
    cm = LinearSegmentedColormap.from_list("s", BLUES)
    sh, box, fc = d["share"], [], []
    C = lambda c: y0 + c / nc * HP
    for i in range(sh.shape[0]):
        a, b = C(i * d["wn"]), C(min((i + 1) * d["wn"], nc))
        for j in range(n):
            u, v = x0 + j * cw + cw * .04, x0 + (j + 1) * cw - cw * .04
            box.append([(u, a), (v, a), (v, b), (u, b)])
            fc.append(NODATA if np.isnan(sh[i, j]) else cm(float(sh[i, j])))
    p.ax.add_collection(PolyCollection(box, facecolors=fc, edgecolors=fc, linewidths=.05, zorder=1.5))
    if shown:
        p.ax.scatter([x0 + (v["place"] + .5) * cw for v in shown], [C(v["column"] + .5) for v in shown], s=3.2 if n <= 90 else 1.8, c=POINT, ec="white", lw=.2, zorder=5)
    # ---- domains
    if d["arch"]:
        xm = x0 - 3.6
        p.line([xm + 1.1] * 2, [y0, y0 + HP], "#8b969f", .8)
        ys = sorted(((C((a + b) / 2), nm) for nm, c, a, b, k in d["arch"]))
        from .locuspage import spread
        if 2.5 * (len(ys) - 1) > HP - 2:
            raise ProfileError("domains: %d boxes are too many for the page; name fewer in domain_colours" % len(ys))
        for (_, nm), yy in zip(ys, spread([v for v, _ in ys], [2.5] * (len(ys) - 1), y0 + 1, y0 + HP - 1)):
            s, short = p.fit(nm, xm - 1.6, 5.8)
            p.text(xm - .6, yy, s, 5.8, ha="right")
            if short:
                audit.append(dict(check="text shortened", item="domain", value=nm))
        for nm, c, a, b, k in d["arch"]:
            p.rect(xm, C(a), 2.2, max(C(b) - C(a), .3), c, z=4)
            audit.append(dict(check="median place of a domain, columns", item=nm, value="%g to %g, %d protein%s" % (a, b, k, "" if k == 1 else "s")))
    # ---- key
    st = dict(x=x0, y=y0 + HP + 3.0)

    def entry(w, t, draw, **k):
        t, cut = p.fit(t, W - 1.5 - x0 - w, 5.7)
        if cut:
            audit.append(dict(check="text shortened", item="key", value=t))
        tw = p.measure(t, 5.7)
        if st["x"] > x0 and st["x"] + w + tw > W - 1:
            st.update(x=x0, y=st["y"] + 3.1)
        draw(st["x"], st["y"])
        p.text(st["x"] + w, st["y"], t, 5.7, **k)
        st["x"] += w + tw + 3.2
    mk = lambda m, c, f: (lambda x, y: p.ax.plot([x + .8], [y], marker=m, ms=2.9 if m != "D" else 2.1, mfc=f, mec=c, mew=.55, ls=""))
    if any(k[0] == "duplication" for k in kinds):
        entry(2.2, "duplication", mk("s", INK, INK))
    if any(k[0] == "speciation" for k in kinds):
        entry(2.2, "speciation", mk("o", SPE, SPE))
    if any(k[0] == "" for k in kinds):
        entry(2.2, "event not given", mk("D", MID, "#c9d0d5"))
    if any(k[1] == "no" for k in kinds):
        entry(2.2, "open, %s" % (S.get("support_text") or "support below the limits"), mk("s", INK, "white"))
    if any(k[0] and k[1] == "" for k in kinds):
        entry(2.2, "grey, support not given", mk("s", INK, "#c9d0d5"))
    for k, g in d["G"].items():
        if any(d["T"][t]["group"] == k for t in ids):
            entry(2.6, g.get("text") or k, lambda x, y, g=g: p.rect(x, y - .85, 1.9, 1.7, g["colour"]), **(dict(fontstyle="italic") if str(g.get("italic", "")).lower() in ("yes", "true", "1") else {}))

    def ramp(x, y):
        for i in range(20):
            p.rect(x + i * .5, y - .7, .52, 1.4, cm(i / 19))
    entry(10.8, "0 to 100%% of the residues differ, windows of %d columns%s" % (d["wn"], "; %d of %d columns have no single most frequent residue" % (d["ties"], nc) if d["ties"] else ""), ramp)
    if np.isnan(sh).any():
        entry(2.6, "under half of the window aligned", lambda x, y: p.rect(x, y - .85, 1.9, 1.7, NODATA))
    entry(2.0, S.get("scale_text") or "bar, branch length", lambda x, y: p.line([x + .7] * 2, [y - 1, y + 1], INK, .9))
    why = {}
    for t in ids:
        if d["T"][t].get("no_variants"):
            why.setdefault(d["T"][t]["no_variants"], []).append(t)
    y = st["y"] + 3.4
    for s in ([S["note"]] if S.get("note") else []) + (["No variant data, so no points are possible: %s." % "; ".join("%d proteins (%s)" % (len(v), k) for k, v in why.items())] if why and d["V"] is not None else []):
        s, short = p.fit(s, W - x0 - 1, 5.8)
        p.text(x0, y, s, 5.8)
        if short:
            audit.append(dict(check="text shortened", item="note", value=""))
        y += 3.1
    H = y
    p.fig.set_size_inches(W / 25.4, H / 25.4)
    p.ax.set_ylim(H, 0)
    p.h = H
    audit += [dict(check="columns with a tie, the first letter of the alphabet is taken as consensus", item="", value=d["ties"])] if d["ties"] else []
    audit += [dict(check="domain not in domain_colours, not drawn", item=k, value=v) for k, v in d["plain"].items()]
    audit += [dict(check="place of a domain in under a tenth of its proteins, not drawn", item=n, value="%g to %g, %d protein%s" % (a, b, k, "" if k == 1 else "s")) for n, _, a, b, k in d["rare"]]
    audit += [dict(check="domain: " + w, item=n, value=v) for (w, n), v in sorted(d["lostd"].items())]
    for st, what in (("placed", "variants placed, but another column is as good"), ("column not in the alignment", "variants not placed, but one of the equally good placements has a column for them")):
        k = sum(v["other_column_possible"] == "yes" and v["state"] == st for v in d["vs"])
        audit += [dict(check=what, item="", value=k)] if k else []
    if d["other"]:
        audit.append(dict(check="variants of proteins that are not in the tree", item="", value=d["other"]))
    for k in sorted({v["state"] for v in d["vs"]} - {"placed"}):
        audit.append(dict(check="variants not placed: " + k, item="", value=sum(v["state"] == k for v in d["vs"])))
    return p, audit


def run(a):
    try:
        d = load(a.spec)
        p, audit = page(d)
    except (TypeError, AttributeError, KeyError) as e:
        raise ProfileError("spec: a field does not have the form told at the top of treeprofile.py (%s: %s)" % (type(e).__name__, e))
    audit += [dict(check=k, item=t, value=u) for k, t, u in p.check()]
    off = [x for x in audit if x["check"] == "outside the page"]
    if off:
        raise ProfileError("a text leaves the page, give a shorter one: %s" % off[0]["item"])
    kinds = [f.strip() for f in a.formats.split(",") if f.strip()]
    wrong = [f for f in kinds if f not in p.fig.canvas.get_supported_filetypes()]
    if wrong or not kinds:
        raise ProfileError("--formats: %s cannot be written" % (wrong[0] if wrong else "nothing"))
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    files = ["%s.%s" % (a.out, f) for f in kinds]
    for f in files:
        p.fig.savefig(f, dpi=a.dpi)
    tips = []
    for i, t in enumerate(d["ids"]):
        v = [x for x in d["vs"] if x["tip"] == t]
        no = d["T"][t].get("no_variants") or ("" if d["V"] is not None else "no variant table")
        n = int((~d["gap"][i]).sum())
        tips.append(dict(place=i + 1, tip=t, group=d["T"][t]["group"], label=d["T"][t].get("label", ""), copy_id=d["T"][t].get("copy_id", ""), protein_length=len(d["F"][t]) if t in d["F"] else "", aligned_residues=n,
                         share_different_from_consensus="%.6g" % (d["dif"][i].sum() / n) if n else "not_defined", domains=" > ".join(m for _, _, m in sorted(d["doms"].get(t, []))), no_variants=no,
                         **{k: "" if no else sum(f(x) for x in v) for k, f in (("variants", lambda x: True), ("variants_at_or_below_limit", lambda x: x["at_or_below_limit"] == "yes"), ("variants_placed", lambda x: x["state"] == "placed"), ("variants_not_placed", lambda x: x["state"] != "placed"))}))
    nodes = [dict(r, distance_from_root="%.6g" % r["dist"]) for r in d["N"].values()]
    nc = d["M"].shape[1]
    win = [dict(window=i + 1, first_column=i * d["wn"], end_column=min((i + 1) * d["wn"], nc), tip=t, residues=int(d["res"][i, j]), different=int(d["dd"][i, j]), share_different="" if np.isnan(d["share"][i, j]) else "%.4g" % d["share"][i, j]) for i in range(d["share"].shape[0]) for j, t in enumerate(d["ids"])]
    com = ["hogweave plot treeprofile %s [EXPERIMENTAL]" % VERSION] + d["inputs"] + ["columns 0-based half-open; position 1-based residue; consensus = most frequent residue of the drawn proteins; X and ? count as unknown; a tie goes to the first letter of the alphabet", "tree, root, events, support and scores are given"]
    for s, rows, cols in (("TIPS", tips, TIPCOLS), ("NODES", nodes, NODECOLS), ("VARIANTS", [dict(v, place=v["place"] + 1) for v in d["vs"]], VARCOLS), ("WINDOWS", win, WINCOLS), ("AUDIT", audit, ["check", "item", "value"])):
        files.append("%s_%s.tsv" % (a.out, s))
        LM.write_table(files[-1], [{k: r.get(k, "") for k in cols} for r in rows], cols, comments=com)
    return files, d, tips, audit

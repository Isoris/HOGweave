"""archcompare: sequence classes of the copies of each unit and the architecture comparison of two homologous clusters (port of the
L1 class step and the section-5 comparison of lane WL12 / L21 F-C09, package gfcarch: seqclass.classes, paths.revcomp, homolog.compare_paths;
lane WL142 MS25).

    python -B hogweave_cli.py family arch-classes --catalogue RUN/catalogue.tsv --similarity PAIRS.tsv --identity 0.5,0.7,0.9 --coverage 0.5 --out AC
    python -B hogweave_cli.py family arch-compare --clusters RUN/clusters.tsv --catalogue RUN/catalogue.tsv --classes AC/arch_classes.tsv \
        --identity 0.7 --pairs CORR/correspondence_pairs.tsv --pair-filter "class=concordant counterpart" --out AX

arch-classes (gfcarch seqclass.classes, unchanged rule): within one unit (copies of every genome pooled), two copies pass when identity >=
  cut-off AND coverage >= cut-off; COMPLETE linkage: a class holds only copies whose every pair passes. Class letters by decreasing size
  (ties: the first copy id). A copy without a similarity row to itself is its own flagged class (u...). Chaining audit: how many single-
  linkage classes would hold a failing pair. Every cut-off of the grid is written side by side; none is the default.
  Similarity table: copy_a, copy_b, identity, coverage (symmetric pairs may be given once; the self row copy_a = copy_b says the copy has a
  protein). The alignments themselves are made elsewhere (any local aligner); the source is declared with --similarity-source.
arch-compare (gfcarch homolog.compare_paths, unchanged): signed class path of a cluster = class label + strand of every member in genomic
  order; d = Levenshtein / max length, minimised over whole-locus reversal with sign inversion; additive split copy_number +
  class_turnover + reordering + orientation; co-optimal alignments counted (unique / alternates / unresolved); retained copies, neighbours
  and relative orientation kept. Which clusters are homologous comes from a DECLARED pair table (e.g. `family correspondence`); the
  architecture distance never decides it.
Reviewer-proof defaults (PORT_RULES 11): scope line, cut-offs side by side, unresolved (no-protein copies, unresolved correspondence of
copies) counted. Units are the catalogue's unit_ids; nothing assumes a unit is a family. Coordinates 0-based half-open."""
import collections
import itertools

from . import contract as K
from . import portcommon as PC

__version__ = "0.1.0 (gfcarch seqclass / paths / homolog, L21 F-C09)"


# --------------------------------------------------------------------------------------------- classes (seqclass.classes)
def letters(k):
    s, k = "", k + 1
    while k:
        k, r = divmod(k - 1, 26)
        s = chr(65 + r) + s
    return s


NOT_COMPARED = "not assessed: "


def classes(ids, ident, cov, has_protein, identity_min, coverage_min, absent_is_no_hit=False, blank=frozenset()):
    """ids: copy ids of one unit; ident / cov: {(a, b): value} symmetric; -> labels {id: label}, rows, audit.
    Complete linkage with distance D = 1 - identity for passing pairs and 1 otherwise, cut at 1 - identity_min (as scipy fcluster).
    A pair without a value was not compared: a copy that stays alone while one of its pairs was not compared has no class (state text), unless
    absent_is_no_hit (declared: the search was all against all, an absent pair is a pair below detection). blank: pairs whose row is there without
    a value, {(a, b)} both ways: never compared, whatever is declared for absent pairs. Two classes are told apart only by a compared pair that
    fails; classes without one, and with a pair that was not compared, are listed in classes_not_told_apart of both."""
    ok = [g for g in ids if g in has_protein]
    n = len(ok)
    t = 1.0 - identity_min + 1e-9

    def D(a, b):
        i, c = ident.get((a, b)), cov.get((a, b))
        if i is None or c is None:
            return 1.0
        return 1.0 - i if (i >= identity_min and c >= coverage_min) else 1.0

    def passes(a, b):
        i, c = ident.get((a, b)), cov.get((a, b))
        return i is not None and c is not None and i >= identity_min and c >= coverage_min

    def not_compared(a, b):
        return ident.get((a, b)) is None and (not absent_is_no_hit or (a, b) in blank)
    clusters = [[g] for g in ok]
    dist = {}
    for x in range(n):
        for y in range(x + 1, n):
            dist[(x, y)] = D(ok[x], ok[y])
    alive = set(range(n))
    while True:
        best = None
        for (x, y), d in dist.items():
            if x in alive and y in alive and d <= t and (best is None or d < best[0] or (d == best[0] and (x, y) < best[1])):
                best = (d, (x, y))
        if best is None:
            break
        x, y = best[1]
        clusters[x] += clusters[y]
        alive.discard(y)
        for z in alive:
            if z == x:
                continue
            a, b = (min(x, z), max(x, z)), (min(y, z), max(y, z))
            dist[a] = max(dist.get(a, 1.0), dist.get(b, 1.0))
        dist = {k: v for k, v in dist.items() if y not in k}
    fc = [sorted(clusters[x]) for x in alive]
    # single linkage over passing pairs (chaining audit)
    par = {g: g for g in ok}

    def f(g):
        while par[g] != g:
            par[g] = par[par[g]]
            g = par[g]
        return g
    for x in range(n):
        for y in range(x + 1, n):
            if passes(ok[x], ok[y]):
                par[f(ok[x])] = f(ok[y])
    sl = collections.defaultdict(list)
    for g in ok:
        sl[f(g)].append(g)
    fail = sum(1 for m in sl.values() if len(m) > 1 and not all(passes(a, b) for i, a in enumerate(m) for b in m[i + 1:]))
    order = sorted(fc, key=lambda c: (-len(c), min(c)))
    labels = {}
    nc = {g: sum(1 for h in ok if h != g and not_compared(g, h)) for g in ok}
    open_ = {c[0] for c in order if len(c) == 1 and nc[c[0]]}
    order = [c for c in order if c[0] not in open_ or len(c) > 1]
    for g in open_:
        labels[g] = NOT_COMPARED + "%d of %d pairs of this copy in its unit were not compared" % (nc[g], n - 1)
    for r, c in enumerate(order):
        for g in c:
            labels[g] = letters(r)
    extra = 0
    for g in ids:
        if g not in labels:
            labels[g] = "u" + letters(extra)
            extra += 1
    by = collections.defaultdict(list)
    for g in ok:
        if g not in open_:
            by[labels[g]].append(g)
    apart = collections.defaultdict(list)                    # class -> classes that no compared pair tells apart from it
    for p, q in itertools.combinations(sorted(by), 2):
        prs = [(g, h) for g in by[p] for h in by[q]]
        if any(not_compared(g, h) for g, h in prs) and all(passes(g, h) or not_compared(g, h) for g, h in prs):
            apart[p].append(q)
            apart[q].append(p)
    rows = []
    for g in ids:
        row = dict(copy_id=g, class_label=labels[g], identity_cutoff=identity_min, coverage_cutoff=coverage_min, class_size=1, mean_identity_within="",
                   best_other_class="", mean_identity_best_other="", margin="", n_outside_pairs_passing=0, pairs_not_compared=nc.get(g, ""), classes_not_told_apart="", flags="")
        if g not in has_protein:
            row["flags"] = "no_protein:own_class"
            rows.append(row)
            continue
        if g in open_:
            row.update(class_size="", n_outside_pairs_passing="", flags="not_compared:no_class")
            rows.append(row)
            continue
        mine = by[labels[g]]
        row["class_size"] = len(mine)
        row["classes_not_told_apart"] = ";".join(apart[labels[g]])
        oth = [h for h in mine if h != g]
        vals = [ident.get((g, h)) for h in oth if ident.get((g, h)) is not None]
        if vals:
            row["mean_identity_within"] = round(sum(vals) / len(vals), 4)
        best, bl = None, ""
        for lab, m2 in sorted(by.items()):
            if lab == labels[g]:
                continue
            v = [ident.get((g, h)) for h in m2 if ident.get((g, h)) is not None]
            if v and (best is None or sum(v) / len(v) > best):
                best, bl = sum(v) / len(v), lab
        if best is not None:
            row["best_other_class"], row["mean_identity_best_other"] = bl, round(best, 4)
            if vals:
                row["margin"] = round(row["mean_identity_within"] - best, 4)
        row["n_outside_pairs_passing"] = sum(1 for h in ok if h not in mine and passes(g, h))
        fl = (["singleton_class"] if not oth else []) + (["passes_cutoff_with_copies_of_another_class"] if row["n_outside_pairs_passing"] else []) + (["pairs_not_compared"] if nc[g] else []) + (["class_not_told_apart"] if apart[labels[g]] else [])
        row["flags"] = ";".join(fl)
        rows.append(row)
    audit = dict(n_copies=len(ids), n_with_protein=n, n_classes_complete=len(order), n_copies_not_compared=len(open_), n_class_pairs_not_told_apart=sum(map(len, apart.values())) // 2, n_classes_single_linkage=len(sl), single_linkage_classes_with_failing_pair=fail,
                 n_copies_ambiguous=sum(1 for r in rows if "another_class" in r["flags"]))
    return labels, rows, audit


def _grid(text, what):
    try:
        v = [float(x) for x in str(text).split(",") if x.strip()]
    except ValueError:
        raise PC.PortError("%s: not a comma list of numbers: %r" % (what, text))
    if not v or any(x < 0 or x > 1 for x in v):
        raise PC.PortError("%s: values in [0, 1]" % what)
    return v


def cmd_arch_classes(a):
    from . import family as F
    try:
        cat, _ = F.read_catalogue(a.catalogue)
        ids_grid, cov_grid = _grid(a.identity, "--identity"), _grid(a.coverage, "--coverage")
        rows, cols, _, _ = K.read_tsv(a.similarity, with_meta=True)
        miss = [c for c in ("copy_a", "copy_b", "identity", "coverage") if c not in cols]
        if miss:
            raise PC.PortError("%s: similarity table without %s" % (a.similarity, ", ".join(miss)))
        PC.need_rows(cat, a.catalogue, "catalogue")
        PC.need_rows(rows, a.similarity, "similarity table")
        PC.unique([(r["copy_a"], r["copy_b"]) for r in rows], a.similarity, "pair")
        ident, cov, prot, blank = {}, {}, set(), set()
        self_rows = any(r["copy_a"] == r["copy_b"] for r in rows)
        ids_cat = {c["copy_id"] for c in cat}
        drop = PC.Dropped()
        for r in rows:
            x, y = r["copy_a"], r["copy_b"]
            if x not in ids_cat or y not in ids_cat:
                drop.add("similarity table", "%s / %s" % (x, y), "copy not in the catalogue")
                continue
            i = PC.number(r["identity"], "identity of %s / %s" % (x, y), 0, 1)
            c = PC.number(r["coverage"], "coverage of %s / %s" % (x, y), 0, 1)
            prot.add(x)
            prot.add(y)
            if x == y:
                continue
            if i is None or c is None:
                drop.add("similarity table", "%s / %s" % (x, y), "not assessed: identity or coverage is blank")
                blank |= {(x, y), (y, x)}
                continue
            for k in ((x, y), (y, x)):
                if k in ident and (ident[k], cov[k]) != (i, c):
                    raise PC.PortError("pair %s / %s given twice with different values" % (x, y))
                ident[k], cov[k] = i, c
        if not prot:
            raise PC.PortError("%s: no pair of two catalogue copies" % a.similarity)
        by = collections.defaultdict(list)
        for c in cat:
            for u in PC.units_of(c, drop):
                by[u].append(c["copy_id"])
        if not by:
            raise PC.PortError("%s: no copy has a unit" % a.catalogue)
    except (PC.PortError, F.FamilyError, OSError, ValueError, KeyError) as e:
        return F._fail(e)
    out, aud = [], []
    for u in sorted(by):
        ids = sorted(set(by[u]))
        for im in ids_grid:
            for cm in cov_grid:
                _, rr, au = classes(ids, ident, cov, prot, im, cm, a.absent_pairs == "no-hit", blank)
                if not self_rows:                                # without self rows 'no protein' and 'protein without a hit' cannot be told apart
                    rr = [dict(r, class_label="not assessed: no row in the similarity table (no protein, or a protein without a hit)", class_size="", flags="no_row:no_class")
                          if r["flags"].startswith("no_protein") else r for r in rr]
                out += [dict(r, unit_id=u) for r in rr]
                aud.append(dict(unit_id=u, identity_cutoff=im, coverage_cutoff=cm, **au))
    params = dict(identity=ids_grid, coverage=cov_grid, similarity_source=a.similarity_source, absent_pairs=a.absent_pairs, version=__version__)
    S = F.Step(a.out, "arch-classes", a.guard_config, False, [a.catalogue, a.similarity] + ([a.sampling] if a.sampling else []), params)
    S.ask(sorted({g for u in by for g in by[u]}))
    haps = {c["haplotype"] for c in cat}
    head = PC.standard_header(haps, a, [], [
        "classes within each unit, copies of every genome pooled; complete linkage (every pair of a class passes identity AND coverage); every cut-off side by side, none is the default",
        "similarity source (declared): %s; a copy without a self row and without pairs is 'no protein' (own flagged label u..., not a class), never merged" % (a.similarity_source or "not declared"),
        ("a pair absent from the table counts as no hit (declared: --absent-pairs no-hit)" if a.absent_pairs == "no-hit" else
         "a pair absent from the table was not compared: a copy left alone with such a pair has no class ('not assessed: ...'); declare --absent-pairs no-hit when the search was all against all"),
        "a row that is there with a blank identity or coverage was not compared, whatever is declared for absent pairs; it is counted in pairs_not_compared",
        "two classes are told apart by a compared pair that fails; classes without such a pair and with a pair that was not compared are named in classes_not_told_apart (arch-compare then gives no distance)",
        drop.line(),
        "chaining audit: single-linkage classes that would hold a failing pair are counted per unit and cut-off"])
    S.write("arch_classes.tsv", out, ["unit_id", "copy_id", "class_label", "identity_cutoff", "coverage_cutoff", "class_size", "mean_identity_within", "best_other_class",
                                     "mean_identity_best_other", "margin", "n_outside_pairs_passing", "pairs_not_compared", "classes_not_told_apart", "flags"], head)
    S.write("arch_classes_audit.tsv", aud, ["unit_id", "identity_cutoff", "coverage_cutoff", "n_copies", "n_with_protein", "n_copies_not_compared", "n_class_pairs_not_told_apart", "n_classes_complete", "n_classes_single_linkage",
                                           "single_linkage_classes_with_failing_pair", "n_copies_ambiguous"], head)
    drop.write(S, "arch_classes", head)
    S.finish()
    print("arch-classes: %d units x %d cut-offs" % (len(by), len(ids_grid) * len(cov_grid)))
    return 0


# --------------------------------------------------------------------------------------------- comparison (homolog.compare_paths)
def flip(tok):
    return tok[:-1] + ("-" if tok[-1] == "+" else "+" if tok[-1] == "-" else tok[-1])


def revcomp(tokens):
    return [flip(t) for t in reversed(tokens)]


def unsigned(tokens):
    return [t[:-1] for t in tokens]


def levenshtein(a, b):
    n, m = len(a), len(b)
    D = [[0] * (m + 1) for _ in range(n + 1)]
    C = [[0.0] * (m + 1) for _ in range(n + 1)]
    for i in range(n + 1):
        D[i][0], C[i][0] = i, 1.0
    for j in range(m + 1):
        D[0][j], C[0][j] = j, 1.0
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            s = D[i - 1][j - 1] + (0 if a[i - 1] == b[j - 1] else 1)
            u, l = D[i - 1][j] + 1, D[i][j - 1] + 1
            d = min(s, u, l)
            D[i][j] = d
            C[i][j] = (C[i - 1][j - 1] if s == d else 0.0) + (C[i - 1][j] if u == d else 0.0) + (C[i][j - 1] if l == d else 0.0)
    i, j, al = n, m, []
    while i > 0 or j > 0:
        if i > 0 and j > 0 and D[i][j] == D[i - 1][j - 1] + (0 if a[i - 1] == b[j - 1] else 1):
            al.append((i - 1, j - 1))
            i, j = i - 1, j - 1
        elif i > 0 and D[i][j] == D[i - 1][j] + 1:
            al.append((i - 1, None))
            i -= 1
        else:
            al.append((None, j - 1))
            j -= 1
    return D[n][m], C[n][m], al[::-1]


STRAND_FIELDS = ("edit_distance", "d_signed", "orientation_used", "orientation_tie", "d_as_given", "d_reversed", "part_orientation", "retained_same_strand_share",
                 "relative_orientation_kept_share")


def compare_paths(A, B, max_alternates=1000):
    """two paths of tokens <class><strand>. A path without members is not compared; a copy without a strand ('?') leaves every field that
    needs the strand 'not assessed' and the classes are aligned without strand."""
    nA, nB = len(A), len(B)
    mx = max(nA, nB)
    if min(nA, nB) == 0:
        return dict(n_a=nA, n_b=nB, correspondence_state="not assessed: cluster without members")
    n_un = sum(1 for t in list(A) + list(B) if t[-1] not in "+-")
    if n_un:
        out = compare_paths([t[:-1] + "." for t in A], [t[:-1] + "." for t in B], max_alternates) if not all(t[-1] == "." for t in list(A) + list(B)) else None
        if out is not None:
            out.update({k: "not assessed: %d copies without a strand" % n_un for k in STRAND_FIELDS})
            return out
    Br = revcomp(B)
    df, cf, alf = levenshtein(A, B)
    dr, cr, alr = levenshtein(A, Br)
    d, c, al, Bu, orient = (dr, cr, alr, Br, "reversed") if dr < df else (df, cf, alf, B, "as given")
    du = min(levenshtein(unsigned(A), unsigned(B))[0], levenshtein(unsigned(A), unsigned(Br))[0])
    ca, cb = collections.Counter(unsigned(A)), collections.Counter(unsigned(B))
    shared = sum(min(ca[k], cb[k]) for k in ca)
    comp, cn = (mx - shared) / mx, abs(nA - nB) / mx
    out = dict(n_a=nA, n_b=nB, edit_distance=d, d_signed=d / mx, d_unsigned=du / mx, orientation_used=orient, orientation_tie=df == dr, d_as_given=df / mx,
               d_reversed=dr / mx, part_copy_number=cn, part_class_turnover=comp - cn, part_reordering=du / mx - comp, part_orientation=(d - du) / mx,
               shared_class_copies=shared, classes_a=len(ca), classes_b=len(cb), classes_shared=len(set(ca) & set(cb)),
               class_jaccard=len(set(ca) & set(cb)) / len(set(ca) | set(cb)), n_cooptimal_alignments=c if c <= max_alternates else "more than %d" % max_alternates)
    out["correspondence_state"] = ("unique" if c == 1 else "alternates (%d co-optimal alignments)" % int(c) if c <= max_alternates
                                   else "unresolved (more than %d co-optimal alignments)" % max_alternates)
    ret = [(i, j) for i, j in al if i is not None and j is not None and A[i][:-1] == Bu[j][:-1]]
    out["retained_copies"] = len(ret)
    out["retained_share_of_smaller"] = len(ret) / min(nA, nB) if min(nA, nB) else "not assessed: empty path"
    out["retained_same_strand_share"] = (sum(A[i][-1] == Bu[j][-1] for i, j in ret) / len(ret)) if ret else "not assessed: no retained copy"
    adj = [(p, q) for p, q in zip(ret, ret[1:]) if q[0] == p[0] + 1]
    out["retained_neighbours_in_a"] = len(adj)
    out["neighbours_kept_share"] = (sum(q[1] == p[1] + 1 for p, q in adj) / len(adj)) if adj else "not assessed: no retained neighbours"
    rel = [((A[p[0]][-1] == A[q[0]][-1]), (Bu[p[1]][-1] == Bu[q[1]][-1])) for p, q in zip(ret, ret[1:])]
    out["relative_orientation_kept_share"] = (sum(x == y for x, y in rel) / len(rel)) if rel else "not assessed: fewer than two retained copies"
    out["alignment"] = " ".join("%s|%s" % (A[i] if i is not None else "-", Bu[j] if j is not None else "-") for i, j in al)
    return out


COMPARE_COLS = ["cluster_A", "cluster_B", "unit_id", "path_A", "path_B", "n_a", "n_b", "edit_distance", "d_signed", "d_unsigned", "orientation_used", "orientation_tie",
                "d_as_given", "d_reversed", "part_copy_number", "part_class_turnover", "part_reordering", "part_orientation", "shared_class_copies", "classes_a",
                "classes_b", "classes_shared", "class_jaccard", "n_cooptimal_alignments", "correspondence_state", "retained_copies", "retained_share_of_smaller",
                "retained_same_strand_share", "retained_neighbours_in_a", "neighbours_kept_share", "relative_orientation_kept_share", "alignment"]


def cmd_arch_compare(a):
    from . import family as F
    try:
        cat, _ = F.read_catalogue(a.catalogue)
        cpos = {c["copy_id"]: c for c in cat}
        crow, ccols, _, _ = K.read_tsv(a.clusters, with_meta=True)
        if not {"cluster_id", "members"} <= set(ccols):
            raise PC.PortError("%s: cluster table needs cluster_id, members" % a.clusters)
        PC.need_rows(crow, a.clusters, "cluster table")
        PC.unique([r["cluster_id"] for r in crow], a.clusters, "cluster id")
        clusters = {r["cluster_id"]: r for r in crow}
        for cid, r in clusters.items():
            PC.unique([m for m in r["members"].split(";") if m], a.clusters, "member of cluster %s" % cid)
        lab, apart, no_col = {}, collections.defaultdict(set), set()
        for r in PC.need_rows(K.read_tsv(a.classes), a.classes, "class table"):
            if abs(float(r["identity_cutoff"]) - a.identity) < 1e-9 and abs(float(r["coverage_cutoff"]) - a.coverage) < 1e-9:
                k = (r["unit_id"], r["copy_id"])
                if k in lab:
                    raise PC.PortError("%s: copy %s of unit %s has two class rows at this cut-off" % (a.classes, k[1], k[0]))
                lab[k] = "not assessed: no protein" if r.get("flags", "").startswith("no_protein") else r["class_label"]
                apart[(r["unit_id"], r["class_label"])] |= {x for x in (r.get("classes_not_told_apart") or "").split(";") if x}
                if "classes_not_told_apart" not in r and "pairs_not_compared" in (r.get("flags") or ""):
                    no_col.add(k)
        if not lab:
            raise PC.PortError("%s: no class at identity %g / coverage %g" % (a.classes, a.identity, a.coverage))
        prow, pcols, _, _ = K.read_tsv(a.pairs, with_meta=True)
        for f in a.pair_filter or []:
            k, _, v = f.partition("=")
            if k not in pcols:
                raise PC.PortError("--pair-filter column %s not in %s" % (k, a.pairs))
            prow = [r for r in prow if r[k] == v]
        if not {a.col_a, a.col_b} <= set(pcols):
            raise PC.PortError("%s: pair table needs %s and %s" % (a.pairs, a.col_a, a.col_b))
        PC.need_rows(prow, a.pairs, "pair table%s" % (" after --pair-filter" if a.pair_filter else ""))
        PC.unique([(r[a.col_a], r[a.col_b]) for r in prow], a.pairs, "cluster pair (one setting per run: --pair-filter setting=...)")
    except (PC.PortError, F.FamilyError, OSError, ValueError, KeyError) as e:
        return F._fail(e)

    def path(cid):
        r = clusters.get(cid)
        if r is None:
            return None, None, "cluster not in --clusters"
        unit = r.get("unit_id", "")
        mem = [cpos[m] for m in r["members"].split(";") if m in cpos]
        if len(mem) != len([m for m in r["members"].split(";") if m]):
            return None, unit, "member not in the catalogue (%s)" % PC.short_list([m for m in r["members"].split(";") if m and m not in cpos])
        if not mem:
            return None, unit, "cluster %s has no member" % cid
        if len({(c["haplotype"], c["contig"]) for c in mem}) > 1:
            return None, unit, "members of cluster %s lie on %d contigs: no single order" % (cid, len({(c["haplotype"], c["contig"]) for c in mem}))
        if PC.no_group(unit):
            return None, unit, "cluster %s has no unit" % cid
        mem.sort(key=lambda c: (c["contig"], int(c["start0"]), int(c["end"]), c["copy_id"]))
        toks = []
        for c in mem:
            lb = lab.get((unit, c["copy_id"]))
            if lb is None:
                return None, unit, "copy %s without a class at this cut-off" % c["copy_id"]
            if PC.no_group(lb):
                return None, unit, "copy %s: %s" % (c["copy_id"], lb)
            toks.append(lb + (c.get("strand") if c.get("strand") in ("+", "-") else "?"))
        return toks, unit, ""

    def open_classes(unit, toks):
        """pairs of classes of the two paths that were not told apart"""
        here = sorted({t[:-1] for t in toks})
        return ["%s / %s" % (p, q) for p, q in itertools.combinations(here, 2) if q in apart[(unit, p)] or p in apart[(unit, q)]]
    out = []
    for r in prow:
        x, y = r[a.col_a], r[a.col_b]
        A, ua, wa = path(x)
        B, ub, wb = path(y)
        row = dict(cluster_A=x, cluster_B=y, unit_id=ua or ub or "")
        if A is None or B is None:
            row["correspondence_state"] = "not assessed: " + (wa or wb)
        elif ua == ub and open_classes(ua, A + B):
            row.update(path_A=" ".join(A), path_B=" ".join(B), n_a=len(A), n_b=len(B),
                       correspondence_state="not assessed: classes %s: no compared pair tells them apart, and pairs between them were not compared" % PC.short_list(open_classes(ua, A + B)))
        elif any((u, m) in no_col for u, cid in ((ua, x), (ub, y)) for m in clusters[cid]["members"].split(";")):
            row.update(path_A=" ".join(A), path_B=" ".join(B), n_a=len(A), n_b=len(B),
                       correspondence_state="not assessed: the class table flags pairs that were not compared but has no column classes_not_told_apart (rerun arch-classes)")
        else:
            row.update(compare_paths(A, B), path_A=" ".join(A), path_B=" ".join(B))
            if ua != ub:
                row = dict(cluster_A=x, cluster_B=y, unit_id="%s / %s" % (ua, ub), path_A=" ".join(A), path_B=" ".join(B))
                row["correspondence_state"] = "not assessed: clusters of two units (%s / %s): class labels are not shared" % (ua, ub)
        out.append(row)
    params = dict(identity=a.identity, coverage=a.coverage, pair_filter=a.pair_filter, version=__version__)
    S = F.Step(a.out, "arch-compare", a.guard_config, False, [a.clusters, a.catalogue, a.classes, a.pairs] + ([a.sampling] if a.sampling else []), params)
    S.ask(sorted({m for r in clusters.values() for m in r["members"].split(";") if m}))
    haps = {c["haplotype"] for c in cat}
    head = PC.standard_header(haps, a, [], [
        "homologous pairs are DECLARED (%s%s); the architecture distance never decides homology" % (a.pairs, "; filter " + ", ".join(a.pair_filter) if a.pair_filter else ""),
        "classes at identity %g / coverage %g (one cut-off per call: run once per cut-off of arch-classes to see the sensitivity)" % (a.identity, a.coverage),
        "d = edit distance / longer path, minimised over reversal with sign inversion; parts copy_number + class_turnover + reordering + orientation = d_signed",
        "pairs not assessed (cluster missing or empty, copy without a protein or class, classes not told apart because pairs were not compared, two contigs, two units): %d of %d; a copy without a strand leaves the orientation fields not assessed" % (sum(1 for r in out if str(r.get("correspondence_state", "")).startswith("not assessed")), len(out))])
    S.write("arch_compare.tsv", out, COMPARE_COLS, head)
    S.finish()
    print("arch-compare: %d pairs" % len(out))
    return 0


def add_commands(sub, common):
    s = common(sub.add_parser("arch-classes", help="sequence classes per unit by complete linkage over a grid of identity / coverage cut-offs (port of L21 gfcarch seqclass)"))
    s.add_argument("--catalogue", required=True)
    s.add_argument("--similarity", required=True, help="copy_a, copy_b, identity, coverage (pairs once or both ways; self rows mark copies with a protein)")
    s.add_argument("--similarity-source", default="", help="how the similarity was computed (aligner, version, parameters)")
    s.add_argument("--identity", default="0.5,0.7,0.9", help="identity cut-off grid")
    s.add_argument("--coverage", default="0.5", help="coverage cut-off grid")
    s.add_argument("--absent-pairs", choices=["not-compared", "no-hit"], default="not-compared",
                   help="what a pair missing from the similarity table means: not-compared (default; a copy left alone then has no class) or no-hit (all-against-all search, as in the lane)")
    s.add_argument("--scope", default="")
    s.add_argument("--sampling", default="")
    s.set_defaults(func=cmd_arch_classes, guarded_by_step=True)
    c = common(sub.add_parser("arch-compare", help="architecture comparison of declared homologous cluster pairs on signed class paths (port of L21 gfcarch homolog)"))
    c.add_argument("--clusters", required=True, help="cluster table with cluster_id, unit_id, members")
    c.add_argument("--catalogue", required=True)
    c.add_argument("--classes", required=True, help="arch_classes.tsv")
    c.add_argument("--identity", type=float, required=True, help="the cut-off of arch_classes.tsv used")
    c.add_argument("--coverage", type=float, default=0.5)
    c.add_argument("--pairs", required=True, help="declared homologous pairs (e.g. correspondence_pairs.tsv)")
    c.add_argument("--col-a", default="cluster_A")
    c.add_argument("--col-b", default="cluster_B")
    c.add_argument("--pair-filter", action="append", help="COL=VALUE on the pair table (e.g. class=concordant counterpart)")
    c.add_argument("--scope", default="")
    c.add_argument("--sampling", default="")
    c.set_defaults(func=cmd_arch_compare, guarded_by_step=True)
    return [s, c]

"""Physical-copy builder: evidence records -> source loci -> physical copies (R6).

Rules (thresholds in settings.py, all proposals or inherited baselines):
 a. isoforms of one gene of one source = one source locus; alignment fragments of one target protein that continue each
    other on the protein = one source locus (flag chained_fragments); alignments that cover the same part of the protein
    stay separate loci (adjacent paralogues).
 b. two source loci on compatible strands with reciprocal overlap >= threshold = one copy, EXCEPT two loci of the same
    source and of an "exclusive" kind (the source itself says: two genes).
 c. a merged component that still holds two loci of one exclusive source is split around them (flag merge_split_ambiguous).
 d. a fragment-only copy mostly inside a modelled copy becomes linked evidence of it (contained_fragment);
    a copy that covers >= 2 disjoint copies is not a copy: its records are linked to each of them as alternative_model
    and those copies are flagged merge_split_ambiguous (they are never fused).
 e. everything else that overlaps stays as separate copies with a flag. Nothing is deleted: every record ends as core
    evidence or linked evidence of at least one copy.
 f. (2026-12-01, item HOG.FC03.I065; author value in settings.long_spliced_alignment_max_span_bp) an alignment or candidate
    record (kind not in exclusive_kinds) whose span is longer than the setting is a long spliced alignment (a chimera), not a
    copy. It is taken out BEFORE rules a-e: it is not chained, not merged, it bridges nothing and it flags no other copy
    (so the copies under it no longer get spanned_by_long_alignment and stay in the conservative view). It is kept as its
    own row of the copy table: excluded = True, flag long_spliced_alignment, exclusion_names "rule:long_spliced_alignment
    (span <n> bp > <setting>)", one row in the exclusion ledger (with the copies it covers) and in the merge ledger. Gene
    models, de novo models and pseudogene records are never touched by this rule. Setting None / 0 = rule off.
 g. (2026-12-01, gfcgraph 0.7.4, lane L64; SWITCH settings['canonical_model_anchor'], an optional setting: absent / False = rules a-f
    exactly as before, which is the state of the TRIM / CTL record.) With the switch ON a gene model of the canonical annotation
    (kind gene_model of the first source of id_anchor_order: LiftOn) is ALWAYS a copy row of its own and the anchor of that row.
    Without the switch, rule d dissolves a provisional copy that covers >= 2 disjoint copies, also when it holds a canonical gene
    model (a long gene over two short de novo models; a gene with alignment windows in its introns; a gene chained through
    overlapping candidate windows into one long component): the gene then has no row and cannot be a tree input. With the switch:
      g1 such a provisional copy is rebuilt as the canonical gene model + the loci that overlap IT reciprocally >= the merge
         threshold AND lie inside its span (0.7.5: the kept copy has the coordinates of the gene model; in 0.7.4 a fused de novo
         model made Gar LOC128534118, 1,722 bp, a row of 263,285 bp); the other loci of the component are released and grouped
         among themselves (rule b), then rules d-e run again. A released group that overlaps the model >= the threshold but
         reaches beyond it is linked to the kept copy afterwards (alternative_model for a de novo model, extends_beyond_model
         for an alignment / candidate window) unless rule d already made it the alternative model of the copies it spans;
      g2 the kept copy is never dissolved (flag canonical_model_kept). A copy it covers (rule d test) stays a row when it holds a
         gene model or a pseudogene record of its own; a de novo-only copy becomes linked evidence of the kept copy with the role
         alternative_model (listed in merge_alt_ids); an alignment / candidate-only copy becomes contained_fragment when it touches
         the coding blocks of the kept model, and stays a row of its own (flag overlaps_other_copy) when it lies in an intron;
      g3 a kept copy row longer than long_spliced_alignment_max_span_bp carries the flag long_model_over_<n>kb
         ("long model: > 30 kb"): a gene model is never excluded by rule f, and with the switch it no longer disappears by rule d.
         The flag does NOT take the row out of the tree input; eligibility rule exclude_flag_prefixes can (default: rows stay).
    Rule f is not changed: a long alignment or candidate record (the chimera case) is excluded before any of this.
"""
from .model import norm_id


def merge_iv(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1] + 1:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


def iv_len(iv):
    return sum(e - s + 1 for s, e in iv)


def iv_ov(a, b):
    i = j = t = 0
    while i < len(a) and j < len(b):
        s, e = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if s <= e:
            t += e - s + 1
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return t


def strands_ok(a, b):
    return a == "." or b == "." or a == b


class Locus:
    """source locus, or (reused) a provisional copy: span + optional coding blocks"""
    def __init__(self, key, source, kind, hap, chrom, strand, recs):
        self.key, self.source, self.kind, self.hap, self.chrom, self.strand = key, source, kind, hap, chrom, strand
        self.recs = recs
        self.start = min(r.start for r in recs); self.end = max(r.end for r in recs)
        self.blocks = merge_iv([b for r in recs for b in r.blocks]) if all(r.blocks for r in recs) else []
        self.flags = set()

    def sortkey(self):
        return (self.hap, self.chrom, self.start, self.end, self.source, self.key)


def overlap(a, b):
    """-> (overlap bp, fraction of a, fraction of b, basis)"""
    if min(a.end, b.end) < max(a.start, b.start):
        return 0, 0.0, 0.0, "none"
    if a.blocks and b.blocks:
        ia, ib, basis = a.blocks, b.blocks, "cds"
    else:
        ia, ib, basis = [(a.start, a.end)], [(b.start, b.end)], "span"
    o = iv_ov(ia, ib)
    return o, o / iv_len(ia), o / iv_len(ib), basis


def _overlapping_pairs(items):
    """items sorted by (hap, chrom, start): yield index pairs whose spans overlap on the same hap + chrom"""
    active = []
    for j, b in enumerate(items):
        active = [i for i in active if items[i].hap == b.hap and items[i].chrom == b.chrom and items[i].end >= b.start]
        for i in active:
            yield i, j
        active.append(j)


class _UF:
    def __init__(self, n): self.p = list(range(n))
    def find(self, x):
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]; x = self.p[x]
        return x
    def union(self, a, b):
        a, b = self.find(a), self.find(b)
        if a != b:
            self.p[max(a, b)] = min(a, b)


def source_loci(records, S):
    recs = sorted(records, key=lambda r: (r.hap, r.chrom, r.start, r.end, r.source, r.source_id))
    loci, groups, chains = [], {}, {}
    for r in recs:
        if r.kind == "protein_alignment" and r.target:
            chains.setdefault((r.source, r.hap, r.chrom, r.strand, r.target), []).append(r)
        elif r.parent:
            groups.setdefault((r.source, r.hap, r.parent, r.chrom, r.strand), []).append(r)
        else:
            loci.append(Locus(f"{r.source}|{r.source_id}", r.source, r.kind, r.hap, r.chrom, r.strand, [r]))
    for (src, hap, par, chrom, strand), rs in sorted(groups.items()):
        parts, cur, cur_end = [], [], None                 # isoforms of one gene; a parent id reused elsewhere is split
        for r in rs:
            if cur and r.start > cur_end:
                parts.append(cur); cur = []
            cur.append(r); cur_end = max(cur_end, r.end) if len(cur) > 1 else r.end
        parts.append(cur)
        for n, p in enumerate(parts):
            L = Locus(f"{src}|{par}" + (f"|{chrom}:{p[0].start}" if len(parts) > 1 else ""), src, p[0].kind, hap, chrom, strand, p)
            L.parent = par
            if len(parts) > 1:
                L.flags.add("parent_multi_location")
            loci.append(L)
    gap, back = S["fragment_max_gap_bp"], S["fragment_max_target_backstep_aa"]
    for (src, hap, chrom, strand, tg), rs in sorted(chains.items()):
        cur = [rs[0]]; out = []
        for b in rs[1:]:
            a = cur[-1]
            genomic = b.start > a.end and b.start - a.end - 1 <= gap
            if strand == "+":
                colinear = b.tstart >= a.tend - back
            elif strand == "-":
                colinear = a.tstart >= b.tend - back
            else:
                colinear = False
            if genomic and colinear:
                cur.append(b)
            else:
                out.append(cur); cur = [b]
        out.append(cur)
        for p in out:
            L = Locus(f"{src}|{p[0].source_id}", src, "protein_alignment", hap, chrom, strand, p)
            if len(p) > 1:
                L.flags.add("chained_fragments")
            loci.append(L)
    for L in loci:
        if not hasattr(L, "parent"):
            L.parent = ""
    loci.sort(key=Locus.sortkey)
    return loci


def _split_component(members, loci, recip, excl):
    """members: locus indices of one merged component. Split it while one exclusive source has >= 2 loci in it."""
    count = {}
    for i in members:
        if loci[i].kind in excl:
            count.setdefault(loci[i].source, []).append(i)
    multi = sorted((-len(v), s) for s, v in count.items() if len(v) >= 2)
    if not multi:
        return [members], False
    seeds = sorted(count[multi[0][1]]); groups = {s: [s] for s in seeds}; owner = {s: s for s in seeds}
    rest = sorted(set(members) - set(seeds)); changed = True
    # a locus that overlaps two seeds is a possible fused model: it stays alone here and is handled as bridging evidence
    def disjoint_seeds(i):
        hit = sorted((loci[s].start, loci[s].end) for s in seeds if recip.get((min(i, s), max(i, s)), 0.0) > 0)
        return any(b[0] > a[1] for a, b in zip(hit, hit[1:]))
    alone = [i for i in rest if disjoint_seeds(i)]
    rest = [i for i in rest if i not in alone]
    while rest and changed:
        changed = False
        for i in list(rest):
            best = max(((recip.get((min(i, j), max(i, j)), 0.0), -j) for j in sorted(owner)), default=(0.0, 0))
            if best[0] > 0:
                o = owner[-best[1]]; groups[o].append(i); owner[i] = o; rest.remove(i); changed = True
    out = [[i] for i in rest + alone]
    for s in seeds:
        sub, _ = _split_component(sorted(groups[s]), loci, recip, excl)
        out.extend(sub)
    return out, True


class _Prov:
    """provisional copy = loci merged by reciprocal overlap"""
    def __init__(self, idx, loci):
        self.idx = idx; self.loci = [loci[i] for i in idx]
        L = self.loci[0]; self.hap, self.chrom = L.hap, L.chrom
        self.start = min(l.start for l in self.loci); self.end = max(l.end for l in self.loci)
        st = sorted({l.strand for l in self.loci if l.strand != "."}); self.strand = st[0] if len(st) == 1 else ("." if not st else "?")
        bl = [b for l in self.loci for b in l.blocks]; self.blocks = merge_iv(bl) if bl else []
        self.flags = set().union(*[l.flags for l in self.loci]); self.linked = []; self.alive = True; self.merge_alt = []
        self.own_flags = set(); self.keep = False        # rule g: flags of the provisional copy itself (kept over a new round); keep = canonical model kept

    def reset(self):
        """state before rules d-e (rule g runs them again after releasing a canonical gene model)"""
        self.flags = set().union(*[l.flags for l in self.loci]) | set(self.own_flags); self.linked = []; self.alive = True; self.merge_alt = []
        if hasattr(self, "_into"):
            del self._into

    def sortkey(self):
        return (self.hap, self.chrom, self.start, self.end, self.loci[0].key)


def build_copies(graph, records, exclusion=None):
    """Add copy + evidence nodes, provenance edges, alias map and the merge / exclusion ledgers to `graph`."""
    S = graph.settings; theta = S["merge_min_reciprocal_overlap"]; excl = set(S["exclusive_kinds"])
    # rule f: long spliced alignments leave the record list before anything else is decided (never chained, merged or bridging)
    long_max = S.get("long_spliced_alignment_max_span_bp"); long_recs = []
    if long_max:
        long_recs = [r for r in records if is_long_spliced_alignment(r, S)]; gone = {id(r) for r in long_recs}
        records = [r for r in records if id(r) not in gone]
    loci = source_loci(records, S)
    uf = _UF(len(loci)); recip = {}
    for i, j in _overlapping_pairs(loci):
        a, b = loci[i], loci[j]
        if not strands_ok(a.strand, b.strand):
            continue
        o, fa, fb, basis = overlap(a, b)
        if o <= 0:
            continue
        recip[(i, j)] = min(fa, fb)
        if min(fa, fb) >= theta:
            if a.source == b.source and a.kind in excl and b.kind in excl:
                a.flags.add("same_source_overlap"); b.flags.add("same_source_overlap")
            else:
                uf.union(i, j)
    comps = {}
    for i in range(len(loci)):
        comps.setdefault(uf.find(i), []).append(i)
    prov = []
    for root in sorted(comps):
        parts, was_split = _split_component(comps[root], loci, recip, excl)
        for p in parts:
            P = _Prov(sorted(p), loci)
            if was_split:
                P.flags.add("merge_split_ambiguous"); P.own_flags.add("merge_split_ambiguous")
            prov.append(P)
    prov.sort(key=_Prov.sortkey)
    canon = bool(S.get("canonical_model_anchor")); canon_src = (S.get("id_anchor_order") or [None])[0]; rounds = 0; kept_loci = []
    is_canon = lambda l: l.kind == "gene_model" and l.source == canon_src
    while True:
        rounds += 1
        lost = _resolve_overlaps(prov, S, excl, theta, canon, is_canon, long_max)
        if not canon or not lost:
            break                                       # switch off: ONE pass, the rules a-f as before
        if rounds > len(loci) + 2:
            raise RuntimeError("canonical_model_anchor: the release of canonical gene models did not converge")
        prov = _release_canonical(prov, lost, loci, recip, theta, excl, is_canon); kept_loci += [l.key for P in lost for l in P.loci if is_canon(l)]
        for P in prov:
            P.reset()
        prov.sort(key=_Prov.sortkey)
    if canon:
        graph.meta["canonical_model_anchor"] = dict(switch="on", canonical_source=canon_src, rounds=rounds, canonical_gene_models_released_and_kept=sorted(kept_loci),
                                                    rule="copies.py rule g (gfcgraph 0.7.4): a gene model of the canonical annotation is always a copy row of its own and its anchor")
    _finalize(graph, prov, exclusion or [], _long_alignment_rows(long_recs, long_max, theta))
    return graph


def _release_canonical(prov, lost, loci, recip, theta, excl, is_canon):
    """rule g1. lost: provisional copies that rule d dissolved although they hold a canonical gene model. Each is replaced by
    (i) one kept copy per canonical gene model = the model + the loci of the component that overlap it reciprocally >= theta
    (a locus goes to the model it overlaps most), and (ii) the other loci, grouped among themselves by rule b."""
    gone = {id(P) for P in lost}; out = [P for P in prov if id(P) not in gone]
    for X in lost:
        cs = [i for i in X.idx if is_canon(loci[i])]; groups = {c: [c] for c in cs}; rest = []; beyond = {}; kept = {}
        for i in X.idx:
            if i in groups:
                continue
            best = max(((recip.get((min(i, c), max(i, c)), 0.0), -c) for c in cs), default=(0.0, 0)); c = -best[1]
            # 0.7.5 (fix round after the verifier, F1): a locus is CORE evidence of the kept copy only when it lies inside the span of
            # the gene model. A locus that overlaps the model reciprocally >= theta but reaches beyond it (a de novo model fused over
            # neighbouring genes; a window longer than the gene) is released with the others and remembered (`beyond`): rules d-e
            # then treat it as any other copy (a model over >= 2 copies becomes their alternative model), and when it is still a
            # copy afterwards it is linked to the kept copy, never merged into it. The kept copy has the coordinates of the model.
            if best[0] >= theta and loci[c].start <= loci[i].start and loci[i].end <= loci[c].end:
                groups[c].append(i)
            else:
                rest.append(i)
                if best[0] >= theta:
                    beyond[i] = c
        uf = {i: i for i in rest}
        def find(x):
            while uf[x] != x:
                uf[x] = uf[uf[x]]; x = uf[x]
            return x
        for a_ in rest:
            for b_ in rest:
                if a_ < b_ and recip.get((a_, b_), 0.0) >= theta and not (loci[a_].source == loci[b_].source and loci[a_].kind in excl and loci[b_].kind in excl):
                    ra, rb = find(a_), find(b_)
                    if ra != rb:
                        uf[max(ra, rb)] = min(ra, rb)
        parts = {}
        for i in rest:
            parts.setdefault(find(i), []).append(i)
        for c in cs:
            K = _Prov(sorted(groups[c]), loci); K.keep = True; K.canon_span = loci[c].end - loci[c].start + 1; K.own_flags = set(X.own_flags) | {"canonical_model_kept"}; out.append(K); kept[c] = K
        for root in sorted(parts):
            R = _Prov(sorted(parts[root]), loci); R.own_flags = set(X.own_flags); out.append(R)
            b = sorted(beyond[i] for i in parts[root] if i in beyond)
            if b:
                R.beyond_of = kept[b[0]]             # the kept copy this group reaches beyond (the first one when it overlaps several models)
    return out


def _resolve_overlaps(prov, S, excl, theta, canon=False, is_canon=None, long_max=None):
    """rules d-e on the provisional copies (sorted). -> the provisional copies dissolved by rule d that hold a canonical gene
    model (always [] of interest when the switch canonical_model_anchor is off: the caller then stops after this one pass)."""
    lost = []
    pairs = list(_overlapping_pairs(prov))
    has_excl = [any(l.kind in excl for l in P.loci) for P in prov]
    # pass 1: fragment-only copies mostly inside a modelled copy -> linked evidence
    for i, j in pairs:
        for f, y in ((i, j), (j, i)):
            F, Y = prov[f], prov[y]
            if has_excl[f] or not has_excl[y] or not strands_ok(F.strand, Y.strand):
                continue
            span_in = (min(F.end, Y.end) - max(F.start, Y.start) + 1) / (F.end - F.start + 1)
            touches_coding = (not Y.blocks) or iv_ov(F.blocks or [(F.start, F.end)], Y.blocks) > 0
            if span_in >= theta and touches_coding:
                cand = getattr(F, "_into", None); o = iv_ov([(F.start, F.end)], [(Y.start, Y.end)])
                if cand is None or (o, -y) > (cand[0], -cand[1]):
                    F._into = (o, y, span_in)
    for f, F in enumerate(prov):
        if getattr(F, "_into", None):
            Y = prov[F._into[1]]; F.alive = False
            Y.linked.append((F, "contained_fragment", round(F._into[2], 4)))
    # pass 2: a copy covering >= 2 disjoint copies is a bridging / fused model -> linked to each, never merged
    cover = {}
    for i, j in pairs:
        for x, y in ((i, j), (j, i)):
            X, Y = prov[x], prov[y]
            if not (X.alive and Y.alive) or not strands_ok(X.strand, Y.strand):
                continue
            o, fx, fy, basis = overlap(X, Y)
            if fy >= S["bridge_min_cover_of_copy"] and fy > fx:
                cover.setdefault(x, []).append((y, round(fy, 4)))
    bridging = set()
    for x, ys in cover.items():
        n, last = 0, None
        for y, _ in sorted(ys, key=lambda t: prov[t[0]].start):
            if last is None or prov[y].start > last:
                n += 1; last = prov[y].end
        if n >= 2:
            bridging.add(x)
    if canon:                                        # rule g2 / g3: a kept canonical model is never dissolved; what it covers is linked to it or stays a row
        for x in sorted(x for x in bridging if prov[x].keep):
            X = prov[x]
            for y, f in sorted(cover[x]):
                Y = prov[y]
                if y in bridging or not Y.alive or {l.kind for l in Y.loci} & {"gene_model", "pseudogene_record"}:
                    continue                             # an annotated copy inside the model keeps its row (both are rows, flag overlaps_other_copy)
                if has_excl[y]:
                    role = "alternative_model"
                else:
                    role = "contained_fragment" if (not X.blocks or iv_ov(Y.blocks or [(Y.start, Y.end)], X.blocks) > 0) else None
                if role:
                    Y.alive = False; X.linked.append((Y, role, f)); X.linked.extend(Y.linked); Y.linked = []
                    if role == "alternative_model":
                        X.merge_alt.append(Y.loci[0].key)
            bridging.discard(x)
        for P in prov:                               # 0.7.5 (F1): the flag is computed on the span of the copy ROW (= the span of the model since 0.7.5)
            if P.keep and long_max and P.end - P.start + 1 > long_max:
                P.flags.add(long_model_flag(long_max))
    for x in sorted(bridging):
        targets = [(y, f) for y, f in cover[x] if y not in bridging and (not canon or prov[y].alive)]
        if len(targets) < 2:
            prov[x].flags.add("bridging_unresolved"); continue
        X = prov[x]; X.alive = False
        if canon and any(is_canon(l) for l in X.loci):
            lost.append(X)
        is_model = has_excl[x]       # a gene model over two copies = possible split / fusion; an alignment or candidate row = long (chimeric) hit
        for y, f in targets:
            prov[y].linked.append((X, "alternative_model" if is_model else "spanning_alignment", f))
            prov[y].flags.add("merge_split_ambiguous" if is_model else "spanned_by_long_alignment")
            if is_model:
                prov[y].merge_alt.append(X.loci[0].key)
    if canon:                                        # 0.7.5 (F1): evidence that reaches beyond a kept model and is still a copy of its own here
        for R in prov:                               # becomes linked evidence of the kept copy (never core): a de novo model = alternative_model,
            K = getattr(R, "beyond_of", None)        # an alignment / candidate window = extends_beyond_model. An annotated copy keeps its row.
            if K is None or not R.alive or not K.alive or {l.kind for l in R.loci} & {"gene_model", "pseudogene_record"}:
                continue
            model = any(l.kind in excl for l in R.loci); o, fr, fk, basis = overlap(R, K)
            R.alive = False; K.linked.append((R, "alternative_model" if model else "extends_beyond_model", round(fk, 4))); K.linked.extend(R.linked); R.linked = []
            if model:
                K.merge_alt.append(R.loci[0].key)
    for i, j in pairs:
        A, B = prov[i], prov[j]
        if A.alive and B.alive:
            fl = "overlaps_other_copy" if strands_ok(A.strand, B.strand) else "antisense_overlap"
            A.flags.add(fl); B.flags.add(fl)
    return lost


LONG_FLAG = "long_spliced_alignment"         # flag of a row excluded by rule f: excluded by a RULE, not by an assembly interval
KEPT_FLAG = "canonical_model_kept"           # rule g: canonical gene model that rule d would have dissolved; kept as a copy row of its own


def long_model_flag(long_max):
    """rule g3: flag of a kept canonical model longer than the long-alignment limit ('long model: > 30 kb' -> long_model_over_30kb)"""
    return f"long_model_over_{int(long_max) // 1000}kb" if int(long_max) % 1000 == 0 else f"long_model_over_{int(long_max)}bp"


def is_long_spliced_alignment(record, settings):
    """rule f on one evidence record: kind not in exclusive_kinds (an alignment or a candidate row, never a gene model) and
    span (end - start + 1) > settings.long_spliced_alignment_max_span_bp. Setting None / 0 -> always False."""
    mx = settings.get("long_spliced_alignment_max_span_bp")
    return bool(mx) and record.kind not in set(settings["exclusive_kinds"]) and record.end - record.start + 1 > mx


def _long_alignment_rows(recs, long_max, theta):
    """long records -> rows of the copy table (long records of compatible strand with reciprocal overlap >= theta are one
    row, as rule b). Each row carries long_reason = 'span <n> bp > <setting>' (n = its longest record)."""
    loci = [Locus(f"{r.source}|{r.source_id}", r.source, r.kind, r.hap, r.chrom, r.strand, [r]) for r in recs]
    for L in loci:
        L.parent = ""; L.flags.add(LONG_FLAG)
    loci.sort(key=Locus.sortkey); uf = _UF(len(loci))
    for i, j in _overlapping_pairs(loci):
        if strands_ok(loci[i].strand, loci[j].strand):
            o, fa, fb, _ = overlap(loci[i], loci[j])
            if o > 0 and min(fa, fb) >= theta:
                uf.union(i, j)
    comps = {}
    for i in range(len(loci)):
        comps.setdefault(uf.find(i), []).append(i)
    out = []
    for root in sorted(comps):
        P = _Prov(sorted(comps[root]), loci); n = max(l.end - l.start + 1 for l in P.loci)
        P.long_reason = f"span {n} bp > {long_max}" + (f" (longest of {len(P.loci)} records)" if len(P.loci) > 1 else ""); out.append(P)
    out.sort(key=_Prov.sortkey)
    return out


def _copy_id(P, order):
    def rank(l):
        return (order.index(l.source) if l.source in order else len(order), l.source, l.start, l.end, l.key)
    a = min(P.loci, key=rank)
    if order and a.source == order[0] and a.parent:
        return f"{P.hap}:{a.parent}", a
    return f"{P.hap}:{a.source}:{P.chrom}:{a.start}-{a.end}:{a.strand}", a


def _finalize(graph, prov, exclusion, long_rows=()):
    S = graph.settings; order = S["id_anchor_order"]; used = {}
    ex_by_chrom = {}
    for c, s, e, name in exclusion:
        ex_by_chrom.setdefault(c, []).append((s, e, name))
    ev_seen = {}

    def ev_node(r, locus):
        nid = f"EV|{r.hap}|{r.source}|{r.source_id}"
        if nid in ev_seen and ev_seen[nid] is not r:
            raise ValueError(f"duplicate evidence id {nid}: source ids must be unique per source and haplotype")
        ev_seen[nid] = r
        graph.add_node(nid, "evidence", source=r.source, source_id=r.source_id, hap=r.hap, chrom=r.chrom, start=r.start, end=r.end,
                       strand=r.strand, kind=r.kind, parent=r.parent, target=r.target, tstart=r.tstart, tend=r.tend,
                       cds_bp=iv_len(merge_iv(r.blocks)) if r.blocks else 0, source_locus=locus.key, src_attrs=dict(sorted(r.attrs.items())),
                       labels=[list(x) for x in r.labels])
        return nid

    alive = [P for P in prov if P.alive] + list(long_rows)        # rule f rows are rows of the copy table (excluded), never dissolved
    for P in alive:
        cid, anchor = _copy_id(P, order)
        if cid in used:
            cid = f"{cid}@{P.chrom}:{P.start}"
        if cid in used:
            raise ValueError(f"copy id collision: {cid}")
        used[cid] = P; P.cid = cid; P.anchor = anchor
    under = {}                                   # rule f: the copies a long row covers (>= bridge_min_cover_of_copy of the copy span); written in the ledger only
    if long_rows:
        by = {}
        for Q in alive:
            if not getattr(Q, "long_reason", ""):
                by.setdefault((Q.hap, Q.chrom), []).append(Q)
        for P in long_rows:
            under[id(P)] = sorted(Q.cid for Q in by.get((P.hap, P.chrom), []) if Q.end >= P.start and Q.start <= P.end and strands_ok(P.strand, Q.strand)
                                  and (min(P.end, Q.end) - max(P.start, Q.start) + 1) / (Q.end - Q.start + 1) >= S["bridge_min_cover_of_copy"])
    for P in alive:
        kinds = {l.kind for l in P.loci}; srcs = sorted({l.source for l in P.loci}); long_reason = getattr(P, "long_reason", "")
        bio = sorted({r.attrs.get("gene_biotype", "") for l in P.loci if l.kind == "gene_model" for r in l.recs} - {""})
        if "gene_model" in kinds:
            cls = "annotated protein-coding" if (not bio or "protein_coding" in bio) else "annotated " + "+".join(bio)
        elif "pseudogene_record" in kinds:
            cls = "pseudogene record"
        elif "de_novo_model" in kinds:
            cls = "de novo model only"
        else:
            cls = "unannotated candidate"
        T = bool(kinds & {"gene_model", "pseudogene_record"}); D = "de_novo_model" in kinds
        agree = "concordant" if T and D else "transfer_only" if T else "de_novo_only" if D else "alignment_or_candidate_only"
        integ = sorted({r.attrs["integrity"] for l in P.loci for r in l.recs if r.attrs.get("integrity")})
        prior = sorted({r.attrs["prior_id"] for l in P.loci for r in l.recs if r.attrs.get("prior_id")})
        genes = sorted({l.parent for l in P.loci if l.parent and l.kind in ("gene_model", "pseudogene_record")})
        ex = [(name, min(P.end, e) - max(P.start, s) + 1) for s, e, name in ex_by_chrom.get(P.chrom, []) if min(P.end, e) >= max(P.start, s)]
        flags = set(P.flags)
        if P.strand == "?":
            flags.add("strand_conflict")
        linked_src = sorted({l.source for X, _, _ in P.linked for l in X.loci})
        graph.add_node(P.cid, "copy", hap=P.hap, chrom=P.chrom, start=P.start, end=P.end, strand=P.strand, copy_class=cls,
                       sources=srcs, n_sources=len(srcs), linked_sources=linked_src, agreement_class=agree,
                       integrity="; ".join(integ) if integ else "unchecked", gene_ids=genes, prior_ids=prior,
                       anchor_source=P.anchor.source, merge_alt_ids=sorted(set(P.merge_alt)), flags=sorted(flags),
                       excluded=bool(ex) or bool(long_reason), exclusion_names=[n for n, _ in ex] + ([f"rule:{LONG_FLAG} ({long_reason})"] if long_reason else []),
                       exclusion_overlap_frac=round(sum(o for _, o in ex) / (P.end - P.start + 1), 4) if ex else 0.0)
        for n, o in ex:
            graph.ledger("exclusion").append(dict(copy_id=P.cid, hap=P.hap, chrom=P.chrom, start=P.start, end=P.end, interval=n,
                                                  overlap_bp=o, overlap_frac=round(o / (P.end - P.start + 1), 4), copy_class=cls,
                                                  gene_ids=";".join(genes), sources=";".join(srcs), action="flagged excluded, kept in master, absent from views"))
        if long_reason:
            graph.ledger("exclusion").append(dict(copy_id=P.cid, hap=P.hap, chrom=P.chrom, start=P.start, end=P.end, interval=f"rule:{LONG_FLAG}", overlap_bp=0, overlap_frac=0.0, copy_class=cls,
                                                  gene_ids=";".join(genes), sources=";".join(srcs),
                                                  action=f"not a copy: long spliced alignment, {long_reason} (settings.long_spliced_alignment_max_span_bp); flagged excluded, kept in master, absent from views; "
                                                         f"no other copy is merged or flagged because of it; copies under it ({len(under[id(P)])}): " + (";".join(under[id(P)]) or "none")))
        for l in P.loci:
            for r in l.recs:
                nid = ev_node(r, l)
                graph.add_edge("evidence_of", nid, P.cid, evidence_source=r.source, role="core")
                for a in {norm_id(r.source_id), l.parent} - {""}:
                    _alias(graph, P.hap, a, P.cid)
            graph.ledger("merge").append(_ledger_row(l, "core_of_excluded_long_spliced_alignment" if long_reason else "core", [P.cid], P.flags))
        for a in prior:
            _alias(graph, P.hap, a, P.cid)
        _alias(graph, P.hap, P.cid, P.cid)
    dissolved = {}
    for P in alive:
        for X, role, frac in P.linked:
            for l in X.loci:
                for r in l.recs:
                    nid = ev_node(r, l) if f"EV|{r.hap}|{r.source}|{r.source_id}" not in graph.nodes else f"EV|{r.hap}|{r.source}|{r.source_id}"
                    graph.add_edge("alt_model_of", nid, P.cid, evidence_source=r.source, role=role, metric="span_fraction", value=frac)
                dissolved.setdefault(id(l), (l, role, []))[2].append(P.cid)
    for l, role, cids in sorted(dissolved.values(), key=lambda t: t[0].sortkey()):
        graph.ledger("merge").append(_ledger_row(l, role, sorted(cids), l.flags))
    graph.ledger("merge").sort(key=lambda r: (r["hap"], r["chrom"], r["start"], r["end"], r["source_locus"]))
    graph.ledger("exclusion").sort(key=lambda r: (r["hap"], r["chrom"], r["start"], r["copy_id"], r["interval"]))
    graph.meta["exclusion_intervals"] = [list(x) for x in exclusion]


def _alias(graph, hap, a, cid):
    cur = graph.alias.setdefault((hap, a), cid)
    if cur != cid:
        graph.ledger("alias_conflicts").append(dict(hap=hap, source_id=a, kept=cur, other=cid))


def _ledger_row(l, decision, cids, flags):
    return dict(source_locus=l.key, source=l.source, kind=l.kind, hap=l.hap, chrom=l.chrom, start=l.start, end=l.end, strand=l.strand,
                n_records=len(l.recs), record_ids=";".join(r.source_id for r in l.recs), decision=decision, copy_ids=";".join(cids),
                flags=";".join(sorted(flags)))

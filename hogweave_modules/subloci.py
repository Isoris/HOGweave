"""subloci: array-resolution sub-loci of miniprot loci with candidate classes and record reconciliation, and locus classes from flanking
anchor genes (port of lane WL55 w04_reconcile.py and w14_anchor_locus_class.py, 6 Dec 2026; lane WL142 MS25).

    python -B hogweave_cli.py comparative miniprot-subloci --gff G1=G1.gff --queries QUERIES.tsv --genome-species G1=Species_one --out SUB
    python -B hogweave_cli.py comparative anchor-loci --loci SUB/miniprot_subloci.tsv --anchor-gff G1=ANCHORS_G1.gff --anchors ANCHORS.tsv --out ANC

miniprot-subloci (rules of the lane, fixed before its runs):
  counted hit   coverage >= --min-cov and identity >= best identity of that query in that genome - --identity-drop (as miniprot-loci)
  sub-locus     hits on one target whose overlap is >= --link-overlap of the LONGER interval are linked (single linkage); a resulting group
                that overlaps another group more than --span-factor times shorter is 'spanning' and dissolved into the group it overlaps
                most (hits of one copy stay together; a hit covering two copies creates or merges nothing); the displayed extent comes
                from the copy's own (non-attached) hits
  class         intact = >= 1 counted hit with coverage >= --intact-cov, no frameshift, no stop; pseudogenic = not intact and >= 2
                queries from >= 2 species give full-length hits that ALL carry a frameshift or stop; partial = not intact, best coverage
                below --intact-cov, no disruption in any counted hit; unresolved = every other not-intact case
  records       own-species proteins (identity >= --own-identity, coverage >= --own-cov) matched one-to-one to sub-loci (maximum
                bipartite matching); records without a sub-locus and duplicate-record candidates (more records than sub-loci) listed
  verdict       sub-loci vs annotated records minus duplicate candidates: agrees / annotation undercount / annotation overcount
  controls      queries of role posctl / negctl (if present): proteins with a locus, exactly one locus, extra loci, intact, full length
                with frameshift or stop, partial only
anchor-loci: per declared locus class (anchor table: query, locus_class), the best Rank=1 hit of each anchor (identity >= --anchor-identity);
  a sub-locus belongs to a class when >= --min-anchors anchors of that class hit the same sequence within --window bp of its midpoint;
  two classes qualifying with the same count = ambiguous; none = unassigned; a genome without an anchor search = anchors_not_searched.
Standard library only; PAF / GFF target coordinates are kept as written by miniprot (PAF 0-based half-open)."""
import collections

from . import contract as K
from . import portcommon as PC

__version__ = "0.1.0 (WL55 w04 + w14, 6 Dec 2026)"


class _UF:
    def __init__(self, n):
        self.p = list(range(n))

    def f(self, i):
        while self.p[i] != i:
            self.p[i] = self.p[self.p[i]]
            i = self.p[i]
        return i


def split_subloci(hits, link=0.5, span_factor=2.0):
    """hits (dicts with target, ts, te) -> same list with 'sublocus' (0..) and 'attached' (spanning hit moved into a copy)"""
    h = sorted(hits, key=lambda x: (x["target"], x["ts"], x["te"]))
    n = len(h)
    uf = _UF(n)
    by_t = collections.defaultdict(list)
    for i, x in enumerate(h):
        by_t[x["target"]].append(i)
    for t, idx in by_t.items():
        for ai, a in enumerate(idx):
            for b in idx[ai + 1:]:
                if h[b]["ts"] > h[a]["te"]:
                    break
                ov = min(h[a]["te"], h[b]["te"]) - max(h[a]["ts"], h[b]["ts"])
                if ov >= link * max(h[a]["te"] - h[a]["ts"], h[b]["te"] - h[b]["ts"]):
                    uf.p[uf.f(a)] = uf.f(b)
    grp = [uf.f(i) for i in range(n)]
    G = {}
    for i, g in enumerate(grp):
        t, s, e = h[i]["target"], h[i]["ts"], h[i]["te"]
        if g in G:
            G[g] = (t, min(G[g][1], s), max(G[g][2], e))
        else:
            G[g] = (t, s, e)
    spanning = {}
    for gid in sorted(G):
        t, s, e = G[gid]
        best, bo = None, None
        for oid in sorted(G):
            ot, os_, oe = G[oid]
            if oid == gid or ot != t or not (os_ < e and oe > s) or (oe - os_) * span_factor >= (e - s):
                continue
            ov = min(oe, e) - max(os_, s)
            if bo is None or ov > bo:
                best, bo = oid, ov
        if best is not None:
            spanning[gid] = best
    for i in range(n):
        h[i]["attached"] = False
    for gid in sorted(spanning):
        tgt, seen = spanning[gid], {gid}
        while tgt in spanning and tgt not in seen:
            seen.add(tgt)
            tgt = spanning[tgt]
        for i in range(n):
            if grp[i] == gid:
                h[i]["attached"] = True
                grp[i] = tgt
    num = {}
    for i in range(n):
        num.setdefault(grp[i], len(num))
        h[i]["sublocus"] = num[grp[i]]
    return h


def candidate_class(hs, intact_cov):
    if any(x["intact"] for x in hs):
        return "intact"
    full = [x for x in hs if x["cov"] >= intact_cov]
    if full and all(x["fs"] > 0 or x["st"] > 0 for x in full) and len({x["qid"] for x in full}) >= 2 and len({x["qsp"] for x in full}) >= 2:
        return "pseudogenic"
    if max(x["cov"] for x in hs) < intact_cov and not any(x["fs"] > 0 or x["st"] > 0 for x in hs):
        return "partial"
    return "unresolved"


def _counted(H, a):
    best = collections.defaultdict(float)
    for h in H:
        if h["identity"] is not None:
            best[h["query"]] = max(best[h["query"]], h["identity"])
    C = [h for h in H if h["cov"] >= a.min_cov and h["identity"] is not None and h["identity"] >= best[h["query"]] - a.identity_drop]
    for h in C:
        h["intact"] = h["cov"] >= a.intact_cov and h["fs"] == 0 and h["st"] == 0
    return C


def cmd_miniprot_subloci(a):
    from . import comparative as CP
    from . import family as F
    try:
        gffs, species, qr, Q = CP._miniprot_inputs(a)
        PC.option_range(a, ["link_overlap"], 0, 1)
        drop = PC.Dropped()
        recs, rec_genomes = collections.defaultdict(set), set()
        if a.annotated_records:
            ar = PC.need_rows(K.read_tsv(a.annotated_records), a.annotated_records, "annotated-record table")
            PC.unique([(r["genome"], r["protein_id"]) for r in ar], a.annotated_records, "genome / protein")
            for r in ar:
                rec_genomes.add(r["genome"])
                recs[(r["genome"], r["orthogroup"])].add(r["protein_id"])
        hits_of, unknown = {}, collections.Counter()
        for g in sorted(gffs):
            hits_of[g], unknown[g] = CP._read_declared(g, gffs[g], Q, a.allow_undeclared_queries, drop)
        all_og = sorted({r["orthogroup"] for r in qr if not a.role or (r.get("role") or "member") == a.role})
    except (PC.PortError, OSError, ValueError, KeyError) as e:
        return F._fail(e)
    sub_rows, rec_rows, ctl_rows = [], [], []
    for g in sorted(gffs):
        H = []
        for h in hits_of[g]:
            q = Q[h["query"]]
            h.update(og=q["orthogroup"], qsp=q["query_species"], qid=q["protein_id"], role=q.get("role", "member") or "member")
            h["cov"] = (h["qe"] - h["qs"]) / h["qlen"] if h["qlen"] else 0.0
            H.append(h)
        sp = species.get(g, "")
        for role in ("posctl", "negctl"):
            proteins = sorted({q["protein_id"] for q in qr if (q.get("role") or "member") == role})
            if not proteins:
                continue
            if not hits_of[g]:
                na = CP.NO_HITS
                ctl_rows.append(dict(genome=g, role=role, proteins=len(proteins), with_locus=na, exactly_one_locus=na, extra_loci=na, intact_proteins=na,
                                     full_length_but_frameshift_or_stop=na, partial_only=na))
                continue
            c = CP.merge_loci(_counted([h for h in H if h["role"] == role], a))
            nper = collections.Counter()
            for qid in {h["qid"] for h in c}:
                nper[qid] = len({h["locus"] for h in c if h["qid"] == qid})
            intact = len({h["qid"] for h in c if h["intact"]})
            full = collections.defaultdict(list)
            for h in c:
                if h["cov"] >= a.intact_cov:
                    full[h["qid"]].append(h)
            disrupted = sum(1 for q, xs in full.items() if all(x["fs"] > 0 or x["st"] > 0 for x in xs))
            ctl_rows.append(dict(genome=g, role=role, proteins=len(proteins), with_locus=len(nper), exactly_one_locus=sum(1 for v in nper.values() if v == 1),
                                 extra_loci=sum(v - 1 for v in nper.values()), intact_proteins=intact, full_length_but_frameshift_or_stop=disrupted,
                                 partial_only=len(nper) - intact - disrupted))
        M = [h for h in H if h["role"] == (a.role or h["role"])]
        C = _counted(M, a)
        has_rec = (g in rec_genomes) if a.annotated_records else bool(sp)
        no_rec = "not assessed: genome not in --annotated-records" if a.annotated_records else "not assessed: no species of the genome"
        for o in all_og:
            c = split_subloci(CP.merge_loci([h for h in C if h["og"] == o]), a.link_overlap, a.span_factor)
            ann = sorted(recs[(g, o)]) if a.annotated_records else sorted({q["protein_id"] for q in qr if q["orthogroup"] == o and sp and q["query_species"] == sp})
            by = collections.defaultdict(list)
            for h in c:
                by[h["sublocus"]].append(h)
            cand = collections.defaultdict(set)
            for h in c:
                if sp and h["qsp"] == sp and h["identity"] >= a.own_identity and h["cov"] >= a.own_cov:
                    cand[h["qid"]].add(h["sublocus"])
            match = CP._match_own(cand)
            matched = set(match.values())
            dup = sorted(q for q in cand if q not in matched)
            not_found = sorted(q for q in ann if q not in cand)
            S = []
            for sl in sorted(by):
                hs = sorted(by[sl], key=lambda x: -x["AS"])
                core = [x for x in hs if not x["attached"]] or hs
                S.append(dict(genome=g, orthogroup=o, sublocus=sl, target=hs[0]["target"], start0=min(x["ts"] for x in core), end=max(x["te"] for x in core),
                              strand=hs[0]["strand"], merged_locus=hs[0]["locus"], best_query=hs[0]["query"], best_identity=max(x["identity"] for x in hs),
                              best_cov=round(max(x["cov"] for x in hs), 4), intact=any(x["intact"] for x in hs), n_queries=len({x["qid"] for x in hs}),
                              spanning_hits_attached=sum(1 for x in hs if x["attached"]), candidate_class=candidate_class(hs, a.intact_cov),
                              annotated_record=match.get(sl, ""), record_candidates=";".join(sorted(q for q in cand if sl in cand[q]))))
            sub_rows += S
            nsub, nint = len(S), sum(1 for r in S if r["intact"])
            expected = len(ann) - len(dup)
            cls = collections.Counter(r["candidate_class"] for r in S)
            rec_rows.append(dict(genome=g, species=sp or "not declared", orthogroup=o, annotated_records=len(ann) if has_rec else no_rec,
                                 matched_records=len(match), duplicate_record_candidates=len(dup), records_not_recovered=len(not_found),
                                 merged_loci=len({h["locus"] for h in c}), subloci=nsub, subloci_intact=nint, subloci_not_intact=nsub - nint,
                                 subloci_without_record=nsub - len(match), subloci_without_record_intact=sum(1 for r in S if r["intact"] and not r["annotated_record"]),
                                 subloci_best_identity_lt_cut=sum(1 for r in S if r["best_identity"] < a.identity_report),
                                 class_intact=cls["intact"], class_partial=cls["partial"], class_pseudogenic=cls["pseudogenic"], class_unresolved=cls["unresolved"],
                                 search_state=("hits read" if any(h["og"] == o for h in M) else "searched: no hit of this orthogroup") if hits_of[g] else CP.NO_HITS,
                                 verdict=("not assessed: no records" if not has_rec else "not assessed: no hit of this orthogroup" if not any(h["og"] == o for h in M) else
                                          "agrees" if nsub == expected else "annotation undercount" if nsub > expected else "annotation overcount"),
                                 reconciled_primary=max(nsub, len(match)), reconciled_intact=nint,
                                 duplicate_records=";".join(dup), records_not_recovered_ids=";".join(not_found)))
            if not has_rec:                                     # nothing that rests on the records is assessed without them
                for k in ("matched_records", "duplicate_record_candidates", "records_not_recovered", "subloci_without_record", "subloci_without_record_intact",
                          "duplicate_records", "records_not_recovered_ids"):
                    rec_rows[-1][k] = no_rec
                for r in S:
                    r["annotated_record"] = r["record_candidates"] = no_rec
            if not hits_of[g]:
                for k in rec_rows[-1]:
                    if k not in ("search_state", "genome", "species", "orthogroup", "annotated_records", "verdict"):
                        rec_rows[-1][k] = "not assessed: no hit in the file"
                rec_rows[-1]["verdict"] = CP.NO_HITS
    params = {k: getattr(a, k) for k in ("min_cov", "identity_drop", "intact_cov", "own_identity", "own_cov", "link_overlap", "span_factor", "identity_report", "role", "allow_undeclared_queries")}
    params["version"] = __version__
    S_ = F.Step(a.out, "miniprot-subloci", a.guard_config, False, [a.queries] + list(gffs.values()) + [x for x in (a.annotated_records, a.sampling) if x], params, module="comparative")
    S_.ask([])
    head = ["coordinates: 0-based half-open (PAF target coordinates)", PC.sampling_line(a.sampling),
            "counted hit: coverage >= %g and identity >= best of the query in the genome - %g; merged locus = overlapping counted hits (as miniprot-loci)" % (a.min_cov, a.identity_drop),
            "sub-locus: hits linked when the overlap is >= %g of the longer interval; a group > %g x longer than a group it overlaps is spanning and attached to it" % (a.link_overlap, a.span_factor),
            "class: intact (cov >= %g, no frameshift / stop) / pseudogenic (>= 2 queries from >= 2 species, all full-length hits disrupted) / partial / unresolved; every class counted, none dropped" % a.intact_cov,
            "records: own-species proteins with identity >= %g and coverage >= %g matched one-to-one; a sub-locus is a candidate copy, not a gene; 'not found' is never 'absent'" % (a.own_identity, a.own_cov),
            "reconciled_intact = intact sub-loci only (no minimum-1 floor); reconciled_primary = max(sub-loci, matched records); without records of the genome it is the sub-loci alone and every record column is not assessed",
            "every genome x orthogroup has a row; search_state says whether anything was read: a genome without any hit is not assessed",
            "hits of queries not in the query table: %s%s" % (", ".join("%s %d" % kv for kv in sorted(unknown.items()) if kv[1]) or "none", " (left out: --allow-undeclared-queries was given)" if a.allow_undeclared_queries else ""), drop.line()]
    S_.write("miniprot_reconciled_counts.tsv", rec_rows, [k for k in rec_rows[0] if k != "search_state"] + ["search_state"], head)
    drop.write(S_, "miniprot_subloci", head)
    S_.write("miniprot_subloci.tsv", sub_rows, ["genome", "orthogroup", "sublocus", "target", "start0", "end", "strand", "merged_locus", "best_query", "best_identity", "best_cov",
                                                "intact", "n_queries", "spanning_hits_attached", "candidate_class", "annotated_record", "record_candidates"], head)
    if ctl_rows:
        S_.write("miniprot_controls.tsv", ctl_rows, list(ctl_rows[0].keys()), head + ["POS = proteins expected once per genome; NEG = proteins not expected; read before the counts"])
    S_.finish()
    print("miniprot-subloci: %d genome x orthogroup rows; %d sub-loci; %d control rows" % (len(rec_rows), len(sub_rows), len(ctl_rows)))
    return 0


def best_anchor_hits(path, min_identity):
    """miniprot GFF mRNA lines: per query the top-scoring Rank=1 hit with identity >= min_identity -> {query: (score, seq, start0, end, identity)}"""
    best = {}
    with open(path, encoding="utf-8") as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "mRNA":
                continue
            at = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
            if at.get("Rank") != "1" or float(at.get("Identity", 0)) < min_identity:
                continue
            q = at["Target"].split(" ")[0]
            sc = float(f[5]) if f[5] != "." else 0.0
            hit = (sc, f[0], int(f[3]) - 1, int(f[4]), float(at["Identity"]))
            if q not in best or (-sc, -hit[4]) + hit[1:4] < (-best[q][0], -best[q][4]) + best[q][1:4]:      # equal score: identity, then place; never the line order
                best[q] = hit
    return best


def cmd_anchor_loci(a):
    from . import family as F
    try:
        rows, cols, prov, com = K.read_tsv(a.loci, with_meta=True)
        base = F.stated_base(a.loci, prov, com, a.coordinates)
        need = {"genome", "target", "end"}
        if not need <= set(cols) or not ({"start0", "start"} & set(cols)):
            raise PC.PortError("%s: locus table needs genome, target, start0|start, end" % a.loci)
        PC.need_rows(rows, a.loci, "locus table")
        PC.option_range(a, ["anchor_identity"], 0, 1)
        PC.option_range(a, ["min_anchors"], 1)
        PC.option_range(a, ["window"], 0)
        arows = PC.need_rows(K.read_tsv(a.anchors), a.anchors, "anchor table")
        PC.unique([r["query"] for r in arows], a.anchors, "anchor query (one class per anchor)")
        anc = {}
        for r in arows:
            if PC.no_group(r["locus_class"]):
                raise PC.PortError("%s: anchor %s: class %r is a state text" % (a.anchors, r["query"], r["locus_class"]))
            anc[r["query"]] = r["locus_class"]
        classes = sorted(set(anc.values()))
        gffs = PC.parse_hap_paths(a.anchor_gff, "--anchor-gff")
        PC.known(gffs, {r["genome"] for r in rows}, "genome of --anchor-gff", "the locus table")
        drop = PC.Dropped()
        hits, found = {}, {}
        for g, p in sorted(gffs.items()):
            h = best_anchor_hits(p, a.anchor_identity)
            other = sorted(set(h) - set(anc))
            if other and not a.allow_undeclared_queries:
                raise PC.PortError("unknown query in the anchor file of genome %s: %s (not in the anchor table); --allow-undeclared-queries leaves them out, counted and listed" % (g, PC.short_list(other)))
            for q in other:
                drop.add("anchor file %s" % g, q, "query not in the anchor table")
            hits[g] = {q: v for q, v in h.items() if q in anc}
            found[g] = collections.Counter(anc[q] for q in hits[g])
    except (PC.PortError, F.FamilyError, OSError, ValueError, KeyError) as e:
        return F._fail(e)
    out = []
    for r in rows:
        s0, e = F.to_half_open(base, r.get("start0", r.get("start")), r["end"])
        mid = (s0 + e) // 2
        g = r["genome"]
        n = {c: [] for c in classes}
        if g in hits:
            for q, (sc, seq, hs, he, idn) in sorted(hits[g].items()):
                if q in anc and seq == r["target"] and abs((hs + he) // 2 - mid) <= a.window:
                    n[anc[q]].append(q)
            ok = {c: len(v) for c, v in n.items() if len(v) >= a.min_anchors}
            short = [c for c in classes if found[g][c] < a.min_anchors]
            if not ok and short:
                cls = "not assessed: fewer than %d anchors found in this genome for %s" % (a.min_anchors, ", ".join("%s (%d)" % (c, found[g][c]) for c in short))
            elif not ok:
                cls = "unassigned"
            else:
                top = max(ok.values())
                win = [c for c, v in ok.items() if v == top]
                cls = win[0] if len(win) == 1 else "ambiguous"
        else:
            cls = "anchors_not_searched"
        row = {k: r[k] for k in cols}
        row.update({"n_anchors_" + c: len(n[c]) for c in classes})
        row.update({"anchors_" + c: ",".join(n[c]) for c in classes})
        row["locus_class"] = cls
        out.append(row)
    params = dict(window=a.window, min_anchors=a.min_anchors, anchor_identity=a.anchor_identity, classes=classes, allow_undeclared_queries=a.allow_undeclared_queries, version=__version__)
    S = F.Step(a.out, "anchor-loci", a.guard_config, False, [a.loci, a.anchors] + list(gffs.values()) + [x for x in (a.sampling,) if x], params, module="comparative")
    S.ask([])
    cnt = collections.Counter(r["locus_class"] for r in out)
    head = [PC.sampling_line(a.sampling),
            "anchor = best Rank=1 miniprot hit per anchor query with identity >= %g; class when >= %d anchors of that class hit the same sequence within %d bp of the locus midpoint" % (a.anchor_identity, a.min_anchors, a.window),
            "anchor classes are declared in the anchor table (never read from names); ties = ambiguous; none near although every class has >= %d anchors somewhere in the genome = unassigned; else not assessed; genome without anchor search = anchors_not_searched" % a.min_anchors,
            "anchors found per genome and class: %s" % ("; ".join("%s %s" % (g, " ".join("%s %d" % (c, found[g][c]) for c in classes)) for g in sorted(found)) or "no genome searched"),
            "anchor hits of queries not in the anchor table: %s" % ("left out, counted and listed: --allow-undeclared-queries was given" if a.allow_undeclared_queries else "none (they stop the run; --allow-undeclared-queries not given)"), drop.line(),
            "counts: %s" % ", ".join("%s %d" % kv for kv in sorted(cnt.items()))]
    S.write("anchor_locus_classes.tsv", out, list(cols) + ["n_anchors_" + c for c in classes] + ["anchors_" + c for c in classes] + ["locus_class"], head)
    drop.write(S, "anchor_loci", head)
    S.finish()
    print("anchor-loci: %d loci; %s" % (len(out), dict(cnt)))
    return 0


def add_comparative(sub, common):
    m = common(sub.add_parser("miniprot-subloci", help="sub-loci (array resolution), candidate classes, one-to-one record reconciliation and controls from miniprot alignments (port of WL55 w04)"))
    m.add_argument("--gff", action="append", help="GENOME=miniprot GFF (with ##PAF lines) (repeat)")
    m.add_argument("--queries", required=True, help="table query, orthogroup, query_species, protein_id [, role member|posctl|negctl]")
    m.add_argument("--role", default="member", help="role of the counted queries")
    m.add_argument("--genome-species", action="append", help="GENOME=SPECIES: own species of a genome (records)")
    m.add_argument("--allow-undeclared-queries", action="store_true", help="hits of queries outside the query table are left out, counted and listed (default: the run stops and names them)")
    m.add_argument("--annotated-records", default="", help="table genome, orthogroup, protein_id (default: own-species queries)")
    m.add_argument("--min-cov", type=float, default=0.50)
    m.add_argument("--identity-drop", type=float, default=0.10)
    m.add_argument("--intact-cov", type=float, default=0.80)
    m.add_argument("--own-identity", type=float, default=0.98)
    m.add_argument("--own-cov", type=float, default=0.90)
    m.add_argument("--link-overlap", type=float, default=0.50)
    m.add_argument("--span-factor", type=float, default=2.0)
    m.add_argument("--identity-report", type=float, default=0.70)
    m.set_defaults(func=cmd_miniprot_subloci)
    c = common(sub.add_parser("anchor-loci", help="locus class of each locus from declared flanking anchor genes searched with miniprot (port of WL55 w14)"))
    c.add_argument("--loci", required=True, help="table genome, target, start0|start, end (stated base), e.g. miniprot_subloci.tsv")
    c.add_argument("--coordinates", default="", help="coordinate base of --loci when the table does not state it")
    c.add_argument("--anchors", required=True, help="table query, locus_class")
    c.add_argument("--anchor-gff", action="append", help="GENOME=miniprot GFF of the anchor queries (repeat)")
    c.add_argument("--allow-undeclared-queries", action="store_true", help="hits of queries outside the anchor table are left out, counted and listed (default: the run stops and names them)")
    c.add_argument("--window", type=int, default=3_000_000)
    c.add_argument("--min-anchors", type=int, default=2)
    c.add_argument("--anchor-identity", type=float, default=0.50)
    c.set_defaults(func=cmd_anchor_loci)

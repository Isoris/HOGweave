"""dupmodes: DupGen_finder-style duplication modes of the paralog pairs and genes of one genome, with an MCScanX-style collinearity
caller, outgroup polarisation of transposed copies, parameter sweeps and a collinearity null (port of lane WL05 night lane D1:
collinear.py, s04_self_collinearity_pairs.py, s04b_collinearity_null.py, s03 block step, s06_classify_modes.py; 10-11 Nov 2026;
lane WL142 MS25).

    python -B hogweave_cli.py family dup-modes --genes GENES.tsv --pairs PAIRS.tsv --outgroup OG1=OG1_PAIRS.tsv \\
        --outgroup-genes OG1=OG1_GENES.tsv --out MODES

Precedence (DupGen_finder 'unique'): collinear > tandem > proximal > transposed > dispersed.
  collinear   the pair is an anchor of a self-collinear block (dynamic programming over gene order: 50 per anchor, -1 per skipped gene,
              --max-gap genes, >= --min-anchors anchors, both orientations, tandem runs collapsed, same-contig points closer than
              --min-offset genes excluded). Sub-class by the block's median pair dS: 'old collinear' (median >= --old-ds or > 50 % of
              the anchors without dS) vs 'young collinear'. The lane called these 'WGD' / '3R'; no whole-genome event is assumed here.
  tandem      same contig, no gene between.     proximal  same contig, <= --prox genes between (or <= --prox-bp bp if given).
  transposed  one gene at an ancestral position (anchor of a focal-vs-outgroup collinear block in >= --og-min outgroups), the other
              not; the other one is the transposed copy. Retro sub-class: transposed copy without intron, parent >= --retro-k introns,
              CDS length ratio 0.5-2 (needs the introns / cds_len columns, else 'not assessed').
  dispersed   everything else.
Gene mode = the highest-precedence mode among its pairs. Age (only with --split-ds, a declared reference dS): younger / around / older
than the reference (0.75x / 1.25x); dS missing = saturated or undefined. Polarity (only with --counterparts, an id table to a second
genome): both genes with a counterpart = before the split; else this branch when young, else unpolarised.
Sweeps: one factor at a time from the default (--sweep). NEG: gene positions shuffled across the genome (contig sizes kept, homology
kept), caller re-run (--null-reps, seeded): anchor pairs in shuffled genomes / real = false-discovery proxy.
Standard library only (pandas / numpy removed). Genes are joined by id only."""
import collections
import random
import statistics

from . import contract as K
from . import portcommon as PC

__version__ = "0.1.0 (WL05 D1 collinear + s04 + s04b + s06, 10-11 Nov 2026)"
RANK = {"collinear": 0, "tandem": 1, "proximal": 2, "transposed": 3, "dispersed": 4, "not assessed: dispersed or transposed (no outgroup)": 4}
NO_OUTGROUP = "not assessed: dispersed or transposed (no outgroup)"
SINGLE = "single-copy (no paralog pair)"
SATURATED_TEXT = {"saturated", "inf", "infinity", "undefined (saturated)"}


# ------------------------------------------------------------------------------------------------ collinear.py (unchanged logic)
def _chains(points, max_gap, min_anchors, sign):
    pts = sorted(((x, sign * y, p, w) for x, y, p, w in points), key=lambda t: (t[0], t[1]))
    alive = [True] * len(pts)
    out = []
    while True:
        n = len(pts)
        score, prev = [0.0] * n, [-1] * n
        idx = [i for i in range(n) if alive[i]]
        for jj, j in enumerate(idx):
            xj, yj = pts[j][0], pts[j][1]
            best, bp = 50.0, -1
            for ii in range(jj - 1, -1, -1):
                i = idx[ii]
                dx = xj - pts[i][0]
                if dx > max_gap + 1:
                    break
                if dx == 0:
                    continue
                dy = yj - pts[i][1]
                if dy <= 0 or dy > max_gap + 1:
                    continue
                s = score[i] + 50 - (max(dx, dy) - 1)
                if s > best:
                    best, bp = s, i
            score[j], prev[j] = best, bp
        order = sorted(idx, key=lambda j: -score[j])
        used, found = set(), False
        for j in order:
            if j in used:
                continue
            ch, k, ok = [], j, True
            while k != -1:
                if k in used:
                    ok = False
                    break
                ch.append(k)
                k = prev[k]
            if not ok or len(ch) < min_anchors:
                continue
            used.update(ch)
            found = True
            out.append([(pts[k][0], sign * pts[k][1], pts[k][2]) for k in reversed(ch)])
        if not found:
            break
        for k in used:
            alive[k] = False
    return out


def collapse_tandem(points):
    best = {}
    for x, y, p, w in points:
        if (x, y) not in best or w > best[(x, y)][1]:
            best[(x, y)] = (p, w)
    pts = [(x, y, p, w) for (x, y), (p, w) in sorted(best.items(), key=lambda kv: (kv[0], str(kv[1][0])))]
    for axis in (0, 1):
        by = collections.defaultdict(list)
        for t in pts:
            by[t[1 - axis]].append(t)
        keep = []
        for k in sorted(by):
            lst = sorted(by[k], key=lambda t: t[axis])
            run = [lst[0]]
            for t in lst[1:]:
                if t[axis] - run[-1][axis] <= 1:
                    run.append(t)
                else:
                    keep.append(max(run, key=lambda u: u[3]))
                    run = [t]
            keep.append(max(run, key=lambda u: u[3]))
        pts = keep
    return pts


def blocks(pairs, posA, posB, max_gap=25, min_anchors=5, self_cmp=False, min_offset=10):
    """pairs: (geneA, geneB, weight); pos: gene -> (contig, order) -> blocks dict(chromA, chromB, orient, anchors, startA, endA, startB, endB)"""
    by = collections.defaultdict(list)
    for a, b, w in pairs:
        if a not in posA or b not in posB:
            continue
        ca, xa = posA[a]
        cb, xb = posB[b]
        if self_cmp:
            if (ca, xa) > (cb, xb):
                a, b, ca, xa, cb, xb = b, a, cb, xb, ca, xa
            if ca == cb and abs(xa - xb) <= min_offset:
                continue
        by[(ca, cb)].append((xa, xb, (a, b), w))
    res = []
    for (ca, cb) in sorted(by):
        pts = collapse_tandem(by[(ca, cb)])
        if len(pts) < min_anchors:
            continue
        for sign, o in ((1, "+"), (-1, "-")):
            for ch in _chains(pts, max_gap, min_anchors, sign):
                res.append(dict(chromA=ca, chromB=cb, orient=o, anchors=[c[2] for c in ch], startA=ch[0][0], endA=ch[-1][0],
                                startB=min(ch[0][1], ch[-1][1]), endB=max(ch[0][1], ch[-1][1])))
    res.sort(key=lambda b: -len(b["anchors"]))
    seen, final = set(), []
    for b in res:
        an = [x for x in b["anchors"] if x not in seen]
        if len(an) >= min_anchors:
            b["anchors"] = an
            seen.update(an)
            final.append(b)
    return final


# ------------------------------------------------------------------------------------------------ inputs
def read_genes(path, exclude=None):
    from . import family as F
    rows, cols, prov, com = K.read_tsv(path, with_meta=True)
    base = F.stated_base(path, prov, com)
    if not {"gene_id", "contig", "end"} <= set(cols):
        raise PC.PortError("%s: gene table needs gene_id, contig, start0|start, end" % path)
    PC.real_ids([r["gene_id"] for r in rows], path, "gene_id")
    G, excluded = {}, set()
    for r in rows:
        if r["gene_id"] in G:
            raise PC.PortError("%s: gene %s twice" % (path, r["gene_id"]))
        s0, e = F.to_half_open(base, r.get("start0", r.get("start")), r["end"])
        if exclude and any(s0 < xe and xs < e for xs, xe in exclude.get(r["contig"], [])):
            excluded.add(r["gene_id"])
            continue
        G[r["gene_id"]] = dict(contig=r["contig"], start0=s0, end=e, introns=_int(r.get("introns")), cds_len=_int(r.get("cds_len")))
    by = collections.defaultdict(list)
    for g, d in G.items():
        by[d["contig"]].append((d["start0"], d["end"], g))
    for c in by:
        for k, (_, _, g) in enumerate(sorted(by[c])):
            G[g]["order"] = k
    return G, excluded


def _int(v):
    try:
        return int(v)
    except (TypeError, ValueError):
        return None


def _weight(r, what):
    if "weight" not in r:
        return 1.0
    w = PC.number(r["weight"], "weight of " + what, 0)
    if w is None:
        raise PC.PortError("weight of %s is blank; leave the column out when there is none" % what)
    return w


def read_pairs(path, genes, excluded=(), drop=None, blank_ds="not-assessed"):
    """-> {(gene, gene): dict(weight, dS, dS_state)}, n left out, {gene: pairs lost because the partner is not in the gene table}.
    dS_state: value | saturated (text 'saturated' / 'inf', or a blank when blank_ds = saturated) | not assessed"""
    rows = K.read_tsv(path)
    PC.need_rows(rows, path, "pair table")
    if not {"gene_a", "gene_b"} <= set(rows[0]):
        raise PC.PortError("%s: pair table needs gene_a, gene_b [, weight, dS]" % path)
    if blank_ds == "saturated" and "dS" not in rows[0]:
        raise PC.PortError("%s: --blank-ds saturated declares what a blank dS means, but the pair table has no column dS; nothing was computed, so nothing is saturated" % path)
    PC.unique([(min(r["gene_a"], r["gene_b"]), max(r["gene_a"], r["gene_b"])) for r in rows], path, "gene pair (in either order)")
    P, skipped, lost = {}, 0, collections.Counter()
    drop = drop if drop is not None else PC.Dropped()
    for r in rows:
        a, b = r["gene_a"], r["gene_b"]
        name = "%s / %s" % (a, b)
        if a == b:
            drop.add("pair table", name, "a gene with itself")
            continue
        out = [g for g in (a, b) if g not in genes]
        if out:
            skipped += 1
            unknown = [g for g in out if g not in excluded]
            drop.add("pair table", name, "gene not in the gene table" if unknown else "gene in an excluded region")
            if unknown:
                for g in (a, b):
                    if g in genes:
                        lost[g] += 1
            continue
        s = str(r.get("dS") or "").strip().lower()
        if s in SATURATED_TEXT or s.startswith(">"):
            d, st = None, "saturated"
        else:
            d = PC.number(s, "dS of " + name, 0)
            st = "value" if d is not None else ("saturated" if blank_ds == "saturated" else "not assessed")
        P[(min(a, b), max(a, b))] = dict(weight=_weight(r, name), dS=d, dS_state=st)
    if not P:
        raise PC.PortError("%s: no pair of two genes of the gene table" % path)
    return P, skipped, lost


# ------------------------------------------------------------------------------------------------ classification
def classify(G, P, self_blocks, ancestral, cfg, split_ds, counterparts, outgroups=True):
    """-> pair rows, gene modes {gene: (mode, sub, is transposed copy, (block, sub, median dS, anchors, dS values, saturated) or None)}"""
    anchor_of = {}
    for bi, b in enumerate(self_blocks):
        ps = [P[(min(x, y), max(x, y))] for x, y in b["anchors"] if (min(x, y), max(x, y)) in P]
        known = [q["dS"] for q in ps if q["dS"] is not None]
        med = statistics.median(known) if known else None
        nsat = sum(1 for q in ps if q["dS_state"] == "saturated")
        if 2 * (len(known) + nsat) < len(ps) or not ps:
            sub = "collinear, age not assessed (dS of %d of %d anchors)" % (len(known) + nsat, len(ps))
        else:
            sub = "old collinear" if ((med is not None and med >= cfg["old_ds"]) or nsat > 0.5 * len(ps)) else "young collinear"
        for x, y in b["anchors"]:
            anchor_of[(min(x, y), max(x, y))] = (bi, sub, med, len(ps), len(known), nsat)
    rows, gl = [], collections.defaultdict(list)
    for (a, b) in sorted(P):
        ga, gb = G[a], G[b]
        same = ga["contig"] == gb["contig"]
        gd = abs(ga["order"] - gb["order"]) - 1 if same else None
        bd = max(0, max(ga["start0"], gb["start0"]) - min(ga["end"], gb["end"])) if same else None
        near = same and ((gd <= cfg["prox"]) if cfg["prox_bp"] is None else (bd <= cfg["prox_bp"]))
        na, nb = ancestral.get(a, 0), ancestral.get(b, 0)
        anc_a, anc_b = na >= cfg["og_min"], nb >= cfg["og_min"]
        blk = anchor_of.get((a, b))
        if blk:
            mode, sub = "collinear", blk[1]
        elif same and gd == 0:
            mode, sub = "tandem", ""
        elif near:
            mode, sub = "proximal", ""
        elif ancestral and anc_a != anc_b:
            mode = "transposed"
            child, parent = (b, a) if anc_a else (a, b)
            ci, pi_ = G[child]["introns"], G[parent]["introns"]
            cc, pc = G[child]["cds_len"], G[parent]["cds_len"]
            if None in (ci, pi_, cc, pc) or not pc:
                sub = "retro not assessed (no introns / cds_len)"
            elif ci == 0 and pi_ >= cfg["retro_k"] and 0.5 <= cc / pc <= 2:
                sub = "retro (intronless copy)"
            else:
                sub = "DNA-level / other"
        else:
            mode, sub = ("dispersed" if outgroups else NO_OUTGROUP), ""
        ds = P[(a, b)]["dS"]
        if split_ds is None:
            age = "not assessed (no reference dS declared)"
        elif ds is None:
            age = "saturated/undefined" if P[(a, b)]["dS_state"] == "saturated" else "not assessed (no dS)"
        else:
            age = "younger than reference" if ds < 0.75 * split_ds else ("older than reference" if ds > 1.25 * split_ds else "around reference")
        if counterparts is None:
            pol = "not assessed (no counterpart table)"
        elif a in counterparts and b in counterparts and counterparts[a] != counterparts[b]:
            pol = "before split (both genes have a counterpart)"
        elif age == "younger than reference":
            pol = "this branch (a gene without counterpart, young)"
        elif age.startswith("not assessed"):
            pol = "not assessed (a gene without counterpart; age not assessed)"
        else:
            pol = "unpolarised (a gene without counterpart, not young)"
        r = dict(gene_a=a, gene_b=b, contig_a=ga["contig"], contig_b=gb["contig"], genes_between="" if gd is None else gd, bp_between="" if bd is None else bd,
                 weight=P[(a, b)]["weight"], dS="" if ds is None else ds, mode=mode, sub_mode=sub, block="" if not blk else blk[0],
                 block_median_dS="" if not blk or blk[2] is None else round(blk[2], 4), outgroups_a=na, outgroups_b=nb,
                 transposed_copy=(b if anc_a else a) if mode == "transposed" else "", age=age, polarity=pol)
        rows.append(r)
        gl[a].append((RANK[mode], mode, sub, r["transposed_copy"] == a, blk))
        gl[b].append((RANK[mode], mode, sub, r["transposed_copy"] == b, blk))
    gm = {}
    for g, lst in gl.items():
        lst.sort(key=lambda t: (t[0], t[2]))
        top = lst[0]
        gm[g] = (top[1], top[2], top[1] == "transposed" and any(t[3] for t in lst if t[1] == "transposed"), top[4])
    return rows, gm


def run_setting(G, P, out_pos, cfg, split_ds, counterparts):
    pos = {g: (d["contig"], d["order"]) for g, d in G.items()}
    hits = [(a, b, P[(a, b)]["weight"]) for (a, b) in sorted(P)]
    sb = blocks(hits, pos, pos, cfg["max_gap"], cfg["min_anchors"], True, cfg["min_offset"])
    ancestral = collections.Counter()
    for name, (op, opos) in sorted(out_pos.items()):
        ob = blocks(op, pos, opos, cfg["og_max_gap"], cfg["og_min_anchors"])
        for g in {x for b in ob for x, _ in b["anchors"]}:
            ancestral[g] += 1
    rows, gm = classify(G, P, sb, ancestral if out_pos else {}, cfg, split_ds, counterparts, bool(out_pos))
    return sb, rows, gm


def parse_sweep(text):
    out = []
    for part in [p for p in (text or "").split(";") if p.strip()]:
        k, v = part.split("=", 1)
        k = k.strip().replace("-", "_")
        for x in v.split(","):
            x = x.strip()
            out.append((k, None if x.lower() == "none" else (float(x) if "." in x else int(x))))
    return out


def cmd_dup_modes(a):
    from . import family as F
    try:
        excl = PC.read_bed_intervals(a.exclude_bed) if a.exclude_bed else None
        G, excluded = read_genes(a.genes, excl)
        PC.need_rows(G, a.genes, "gene table (after the exclusion BED)")
        PC.option_range(a, ["null_reps", "old_ds", "split_ds", "max_gap", "min_offset", "prox", "prox_bp"], 0)
        PC.option_range(a, ["min_anchors", "og_min_anchors", "og_min"], 1)
        drop = PC.Dropped()
        P, skipped, lost = read_pairs(a.pairs, G, excluded, drop, a.blank_ds)
        ogp = PC.parse_hap_paths(a.outgroup or [], "--outgroup")
        ogg = PC.parse_hap_paths(a.outgroup_genes or [], "--outgroup-genes")
        if set(ogp) != set(ogg):
            raise PC.PortError("every --outgroup NAME=PAIRS needs --outgroup-genes NAME=GENES (and the reverse)")
        out_pos = {}
        for n in sorted(ogp):
            OG, _ = read_genes(ogg[n])
            rows = PC.need_rows(K.read_tsv(ogp[n]), ogp[n], "outgroup pair table")
            PC.unique([(r["gene_a"], r["gene_b"]) for r in rows], ogp[n], "outgroup pair")
            use = []
            for r in rows:
                name = "%s / %s" % (r["gene_a"], r["gene_b"])
                if r["gene_a"] not in G or r["gene_b"] not in OG:
                    drop.add("outgroup %s" % n, name, "gene in an excluded region" if r["gene_a"] in excluded else "gene not in the gene table")
                    continue
                use.append((r["gene_a"], r["gene_b"], _weight(r, name)))
            if not use:
                raise PC.PortError("%s: no pair of a gene of --genes with a gene of %s" % (ogp[n], ogg[n]))
            out_pos[n] = (use, {g: (d["contig"], d["order"]) for g, d in OG.items()})
        counterparts = None
        if a.counterparts:
            crows = PC.need_rows(K.read_tsv(a.counterparts), a.counterparts, "counterpart table")
            PC.unique([r["gene_id"] for r in crows], a.counterparts, "gene")
            counterparts = {r["gene_id"]: r["counterpart_id"] for r in crows if not PC.no_group(r.get("counterpart_id"))}
        cfg = dict(max_gap=a.max_gap, min_anchors=a.min_anchors, min_offset=a.min_offset, prox=a.prox, prox_bp=a.prox_bp, old_ds=a.old_ds, og_min=a.og_min,
                   og_max_gap=a.og_max_gap, og_min_anchors=a.og_min_anchors, retro_k=a.retro_k)
        sweep = parse_sweep(a.sweep)
        bad = [k for k, _ in sweep if k not in cfg]
        if bad:
            raise PC.PortError("--sweep: unknown factor(s) %s (known: %s)" % (", ".join(bad), ", ".join(sorted(cfg))))
    except (PC.PortError, F.FamilyError, OSError, ValueError, KeyError) as e:
        return F._fail(e)
    sb, rows, gm = run_setting(G, P, out_pos, cfg, a.split_ds, counterparts)
    genes_rows = []
    for g in sorted(G):
        m = gm.get(g) or (("not assessed: partner not in the gene table", "", False, None) if lost[g] else (SINGLE, "", False, None))
        blk = m[3] or ("",) * 6
        genes_rows.append(dict(gene_id=g, contig=G[g]["contig"], start0=G[g]["start0"], end=G[g]["end"], mode=m[0], sub_mode=m[1], is_transposed_copy=m[2],
                               n_partners=sum(1 for r in rows if g in (r["gene_a"], r["gene_b"])), pairs_lost_unknown_partner=lost[g],
                               block=blk[0], block_anchors=blk[3], block_dS_values=blk[4], block_dS_saturated=blk[5]))
    brows = [dict(block=i, contig_a=b["chromA"], contig_b=b["chromB"], orient=b["orient"], n_anchors=len(b["anchors"]), start_order_a=b["startA"], end_order_a=b["endA"],
                  start_order_b=b["startB"], end_order_b=b["endB"], anchors=";".join("%s|%s" % x for x in b["anchors"])) for i, b in enumerate(sb)]
    modes = list(RANK) + [SINGLE]
    sw = []
    for lab, kw in [("DEFAULT", {})] + [("%s=%s" % (k, v), {k: v}) for k, v in sweep]:
        if kw:
            _, r2, g2 = run_setting(G, P, out_pos, dict(cfg, **kw), a.split_ds, counterparts)
        else:
            r2, g2 = rows, gm
        cnt = collections.Counter(m[0] for m in g2.values())
        row = dict(setting=lab, pairs=len(r2), genes_in_pairs=len(g2))
        for m in modes[:-1]:
            row["genes_" + m] = cnt[m]
            row["pairs_" + m] = sum(1 for r in r2 if r["mode"] == m)
        row["genes_old_collinear"] = sum(1 for m in g2.values() if m[1] == "old collinear")
        row["genes_young_collinear"] = sum(1 for m in g2.values() if m[1] == "young collinear")
        row["genes_collinear_age_not_assessed"] = sum(1 for m in g2.values() if m[1].startswith("collinear, age not assessed"))
        row["genes_retro"] = sum(1 for m in g2.values() if m[1] == "retro (intronless copy)")
        row["transposed_copies"] = sum(1 for m in g2.values() if m[2])
        sw.append(row)
    null = []
    if a.null_reps:
        rng = random.Random(a.seed)
        genes = sorted(G)
        slots = [(G[g]["contig"], G[g]["order"]) for g in genes]
        hits = [(x, y, P[(x, y)]["weight"]) for (x, y) in sorted(P)]
        real = sum(len(b["anchors"]) for b in sb)
        na = []
        for _ in range(a.null_reps):
            sh = slots[:]
            rng.shuffle(sh)
            nb = blocks(hits, dict(zip(genes, sh)), dict(zip(genes, sh)), cfg["max_gap"], cfg["min_anchors"], True, cfg["min_offset"])
            na.append(sum(len(b["anchors"]) for b in nb))
        null.append(dict(control="NEG- gene positions shuffled across the genome (contig sizes and homology kept)", replicates=a.null_reps, seed=a.seed,
                         real_blocks=len(sb), real_anchor_pairs=real, null_anchor_pairs_mean=round(sum(na) / len(na), 3), null_anchor_pairs_max=max(na),
                         fdr_proxy=round(sum(na) / len(na) / real, 4) if real else "not defined (no real anchor)"))
    params = dict(cfg, split_ds=a.split_ds, blank_ds=a.blank_ds, sweep=a.sweep, null_reps=a.null_reps, seed=a.seed, outgroups=sorted(ogp), version=__version__)
    S = F.Step(a.out, "dup-modes", a.guard_config, False, [a.genes, a.pairs] + list(ogp.values()) + list(ogg.values()) +
               [x for x in (a.counterparts, a.exclude_bed, a.sampling) if x], params)
    S.ask([])
    head = PC.standard_header(set(), a, [], [
        "one genome; pairs = the declared paralog pair table (pair universe chosen outside this command: state it in --sampling); joined by gene id only",
        "precedence collinear > tandem > proximal > transposed > dispersed; default max_gap %d, min_anchors %d, min_offset %d, prox %s, old_ds %g, og_min %d"
        % (cfg["max_gap"], cfg["min_anchors"], cfg["min_offset"], cfg["prox"] if cfg["prox_bp"] is None else "%s bp" % cfg["prox_bp"], cfg["old_ds"], cfg["og_min"]),
        "transposed: %s" % ("outgroups %s" % ", ".join(sorted(ogp)) if ogp else "not assessed (no outgroup declared): a pair that is not collinear, tandem or proximal is '%s'" % NO_OUTGROUP),
        "dS: %d pairs with a value, %d saturated, %d not assessed (a blank dS is %s)" % (tuple(sum(1 for q in P.values() if q["dS_state"] == s) for s in ("value", "saturated", "not assessed"))
                                                                                          + ("declared saturated" if a.blank_ds == "saturated" else "not assessed",)),
        drop.line(),
        "genes removed by the exclusion BED: %d (they leave the denominator); pairs with a gene not in the gene table: %d" % (len(excluded), skipped),
        "sweeps one factor at a time from the default (dup_mode_sweep.tsv); collinearity null in dup_mode_null.tsv (seed %d)" % a.seed,
        "'collinear' is not a claim of a whole-genome duplication; old / young by the block median dS against --old-ds"])
    S.write("dup_mode_pairs.tsv", rows, ["gene_a", "gene_b", "contig_a", "contig_b", "genes_between", "bp_between", "weight", "dS", "mode", "sub_mode", "block", "block_median_dS",
                                         "outgroups_a", "outgroups_b", "transposed_copy", "age", "polarity"], head)
    S.write("dup_mode_genes.tsv", genes_rows, ["gene_id", "contig", "start0", "end", "mode", "sub_mode", "is_transposed_copy", "n_partners", "pairs_lost_unknown_partner", "block", "block_anchors", "block_dS_values", "block_dS_saturated"],
            head + ["coordinates: 0-based half-open", "a collinear gene: sub_mode rests on block_dS_values anchors with a dS value and block_dS_saturated saturated ones, of block_anchors anchors of that block"])
    S.write("dup_mode_blocks.tsv", brows, ["block", "contig_a", "contig_b", "orient", "n_anchors", "start_order_a", "end_order_a", "start_order_b", "end_order_b", "anchors"], head)
    S.write("dup_mode_sweep.tsv", sw, list(sw[0].keys()), head)
    if null:
        S.write("dup_mode_null.tsv", null, list(null[0].keys()), head)
    drop.write(S, "dup_mode", head)
    S.finish()
    c = sw[0]
    print("dup-modes: %d pairs, %d genes in pairs; genes collinear %d, tandem %d, proximal %d, transposed %d, dispersed %d" % (
        c["pairs"], c["genes_in_pairs"], c["genes_collinear"], c["genes_tandem"], c["genes_proximal"], c["genes_transposed"], c["genes_dispersed"]))
    return 0


def add_commands(sub, common):
    s = common(sub.add_parser("dup-modes", help="DupGen_finder-style duplication modes per pair and gene, self / outgroup collinearity, sweeps, collinearity null (port of WL05 D1)"))
    s.add_argument("--genes", required=True, help="gene table gene_id, contig, start0|start, end [, introns, cds_len] (stated base)")
    s.add_argument("--pairs", required=True, help="paralog pairs gene_a, gene_b [, weight, dS] within this genome")
    s.add_argument("--outgroup", action="append", help="NAME=PAIRS: homology pairs gene_a (this genome), gene_b (outgroup) [, weight] (repeat)")
    s.add_argument("--outgroup-genes", action="append", help="NAME=GENES: gene table of that outgroup (repeat)")
    s.add_argument("--counterparts", default="", help="table gene_id, counterpart_id in a second genome (polarity)")
    s.add_argument("--exclude-bed", default="", help="BED of regions whose genes are removed (e.g. known assembly duplicates)")
    s.add_argument("--split-ds", type=float, default=None, help="reference dS of a declared split (age classes); none = age not assessed")
    s.add_argument("--blank-ds", choices=["not-assessed", "saturated"], default="not-assessed",
                   help="what a blank dS means: not assessed (default) or saturated (declared: every pair was computed and a blank is a saturated estimate, as in the lane)")
    s.add_argument("--max-gap", type=int, default=25)
    s.add_argument("--min-anchors", type=int, default=5)
    s.add_argument("--min-offset", type=int, default=10)
    s.add_argument("--og-max-gap", type=int, default=25)
    s.add_argument("--og-min-anchors", type=int, default=5)
    s.add_argument("--og-min", type=int, default=1, help="outgroups in which a gene must be collinear to be ancestral")
    s.add_argument("--prox", type=int, default=10, help="proximal: at most this many genes between")
    s.add_argument("--prox-bp", type=int, default=None, help="proximal by bp instead of genes")
    s.add_argument("--old-ds", type=float, default=1.0, help="block median dS for 'old collinear'")
    s.add_argument("--retro-k", type=int, default=1)
    s.add_argument("--sweep", default="prox=1,5,20,50;min_anchors=3,8;max_gap=15,40;old_ds=0.5,1.5;og_min=2,3",
                   help="factor=v1,v2;factor=... one factor at a time from the default ('' = none)")
    s.add_argument("--null-reps", type=int, default=3)
    s.add_argument("--seed", type=int, default=0)
    s.add_argument("--sampling", default="", help="declared sampling table (what, value): pair universe, panel")
    s.add_argument("--scope", default="")
    s.set_defaults(func=cmd_dup_modes)

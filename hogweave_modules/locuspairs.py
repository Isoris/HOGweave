"""locuspairs: corresponding locus windows of two genomes for the regions of each declared unit, found from the supported one-to-one
pairs of the NEIGHBOURS of a region (never from the unit's own copies, never from group membership). Port of the data layer of lane WL12 /
L22 F-C10 (fc10/data.py regions, _partner_window, locus_pairs; lane WL142 MS25). The page itself is drawn by `plot locusmap` from tables.

    python -B hogweave_cli.py family locus-pairs --catalogue RUN/catalogue.tsv --haplotypes Gar,Mac --pairs ONE_TO_ONE.tsv --out LP

Method (fc10 0.3.x, unchanged in its rules, every constant an option):
  regions   copies of one unit on one genome and contig joined while the next start is at most --region-gap from the running end;
            a region with >= --region-min copies leads a search (largest first, genome A first, then B; a region already covered is skipped)
  window    the supported one-to-one pairs whose end on the lead genome lies within --reach of the region; their dominant contig on the other
            genome (ties: the first contig name); the pairs within --inner of the region if >= --min-neighbours, else all; pairs whose
            partner start lies further than (region span + 2 Mb) from the median partner start are dropped; >= --min-neighbours left ->
            window = their partner span, reversed when the rank correlation (Spearman) of lead and partner starts is negative
  widen     the window grows to cover regions of the same unit on the other genome within --merge-margin, unless that makes it wider than
            3 x region span + --cap-extra; both windows are padded by max(--pad-min, --pad-frac x span)
A region without a window is kept with the state 'no corresponding locus found from one-to-one neighbours' (not 'absent').
Reviewer-proof defaults (PORT_RULES 11): scope line, found / not found counted per unit, locus confounders of the lead region with the
state raw and stratified. Coordinates 0-based half-open."""
import collections
import statistics

from . import contract as K
from . import portcommon as PC
from .correspondence import spearman

__version__ = "0.1.0 (fc10 0.3.x data layer, L22 F-C10)"
FOUND = "corresponding locus found from one-to-one neighbours"
NOT_FOUND = "no corresponding locus found from one-to-one neighbours"
PAIR_COLS = ["a_copy", "b_copy", "a_contig", "a_start0", "a_end", "b_contig", "b_start0", "b_end", "supported"]


def regions(copies, gap):
    """copies: dicts haplotype, contig, start0, end -> regions per (haplotype, contig): haplotype, contig, start0, end, copies"""
    by = collections.defaultdict(list)
    for c in copies:
        by[(c["haplotype"], c["contig"])].append(c)
    out = []
    for (h, ch) in sorted(by):
        cur = None
        for c in sorted(by[(h, ch)], key=lambda c: (int(c["start0"]), int(c["end"]))):
            s, e = int(c["start0"]), int(c["end"])
            if cur is None or s - cur["end"] > gap:
                if cur:
                    out.append(cur)
                cur = dict(haplotype=h, contig=ch, start0=s, end=e, copies=0)
            cur["end"] = max(cur["end"], e)
            cur["copies"] += 1
        out.append(cur)
    return out


def partner_window(pairs, a, b, ch, lo, hi, o):
    """pairs: supported one-to-one rows with <x>_contig, <x>_start0, <x>_end for x in (a, b)"""
    n = [p for p in pairs if p[a + "_contig"] == ch and p[a + "_end"] > lo - o.reach and p[a + "_start0"] < hi + o.reach]
    if len(n) < o.min_neighbours:
        return None
    cnt = collections.Counter(p[b + "_contig"] for p in n)
    top = max(cnt.values())
    bch = sorted(k for k, v in cnt.items() if v == top)[0]
    n = [p for p in n if p[b + "_contig"] == bch]
    inner = [p for p in n if p[a + "_end"] > lo - o.inner and p[a + "_start0"] < hi + o.inner]
    use = inner if len(inner) >= o.min_neighbours else n
    if not use:
        return None
    med = statistics.median(p[b + "_start0"] for p in use)
    use = [p for p in use if abs(p[b + "_start0"] - med) <= (hi - lo) + 2_000_000]
    if len(use) < o.min_neighbours:
        return None
    if len({p[b + "_start0"] for p in use}) > 1:
        rho = spearman([p[a + "_start0"] for p in use], [p[b + "_start0"] for p in use])
    else:
        rho = 1.0
    return dict(contig=bch, start0=min(p[b + "_start0"] for p in use), end=max(p[b + "_end"] for p in use), reversed=bool(rho == rho and rho < 0),
                n_neighbour_pairs=len(use), rho=round(rho, 4) if rho == rho else "")


def _pad(lo, hi, o):
    return max(o.pad_min, int(o.pad_frac * (hi - lo)))


def locus_pairs(unit, copies, pairs, haps, o):
    """-> rows: one per lead region with >= region_min copies (the windows of genome A and B, state)"""
    side = {haps[0]: "a", haps[1]: "b"}
    reg = regions(copies, o.region_gap)
    big = sorted([r for r in reg if r["copies"] >= o.region_min], key=lambda r: (-r["copies"], r["haplotype"], r["contig"], r["start0"]))
    covered = {h: [] for h in haps}
    rows = []
    for lead in haps:
        other = haps[1] if lead == haps[0] else haps[0]
        for r in [x for x in big if x["haplotype"] == lead]:
            if any(ch == r["contig"] and s < r["end"] and e > r["start0"] for ch, s, e in covered[lead]):
                continue
            w = partner_window(pairs, side[lead], side[other], r["contig"], r["start0"], r["end"], o)
            pa = _pad(r["start0"], r["end"], o)
            la = (r["contig"], max(0, r["start0"] - pa), r["end"] + pa)
            row = dict(unit_id=unit, lead=lead, lead_region="%s:%d-%d" % (r["contig"], r["start0"], r["end"]), lead_region_copies=r["copies"])
            row.update({lead + "_contig": la[0], lead + "_start0": la[1], lead + "_end": la[2]})
            if w is None:
                row.update({other + "_contig": "", other + "_start0": "", other + "_end": ""}, reversed="", n_neighbour_pairs=0, rho="", state=NOT_FOUND)
                covered[lead].append(la)
                rows.append(row)
                continue
            m = [x for x in reg if x["haplotype"] == other and x["contig"] == w["contig"] and x["start0"] < w["end"] + o.merge_margin and x["end"] > w["start0"] - o.merge_margin]
            lo, hi = min([w["start0"]] + [x["start0"] for x in m]), max([w["end"]] + [x["end"] for x in m])
            if hi - lo > 3 * (r["end"] - r["start0"]) + o.cap_extra:
                lo, hi = w["start0"], w["end"]
            pb = _pad(lo, hi, o)
            lb = (w["contig"], max(0, lo - pb), hi + pb)
            row.update({other + "_contig": lb[0], other + "_start0": lb[1], other + "_end": lb[2]}, reversed=w["reversed"], n_neighbour_pairs=w["n_neighbour_pairs"],
                       rho=w["rho"], state=FOUND)
            covered[lead].append(la)
            covered[other].append(lb)
            rows.append(row)
    for row in rows:
        for h in haps:
            if row.get(h + "_contig"):
                row[h + "_copies"] = sum(1 for c in copies if c["haplotype"] == h and c["contig"] == row[h + "_contig"] and int(c["end"]) > row[h + "_start0"] and int(c["start0"]) < row[h + "_end"])
            else:
                row[h + "_copies"] = "not assessed: no window"
    rows.sort(key=lambda r: tuple(-(r[h + "_copies"] if isinstance(r[h + "_copies"], int) else -1) for h in haps))
    for i, r in enumerate(rows, 1):
        r["locus_pair_id"] = "%s_P%02d" % (unit, i)
    return rows


def read_pairs(path, haps):
    rows, cols, prov, com = K.read_tsv(path, with_meta=True)
    from . import family as F
    base = F.stated_base(path, prov, com)
    miss = [c for c in PAIR_COLS if c not in cols]
    if miss:
        raise PC.PortError("%s: one-to-one table without %s (a_ = genome %s, b_ = genome %s)" % (path, ", ".join(miss), haps[0], haps[1]))
    out, nsup = [], 0
    for r in rows:
        if str(r["supported"]).strip().lower() not in ("yes", "true", "1", "supported"):
            continue
        nsup += 1
        a0, a1 = F.to_half_open(base, r["a_start0"], r["a_end"])
        b0, b1 = F.to_half_open(base, r["b_start0"], r["b_end"])
        out.append(dict(a_copy=r["a_copy"], b_copy=r["b_copy"], a_contig=r["a_contig"], a_start0=a0, a_end=a1, b_contig=r["b_contig"], b_start0=b0, b_end=b1))
    return out, len(rows)


def cmd_locus_pairs(a):
    from . import family as F
    try:
        haps = tuple(x.strip() for x in a.haplotypes.split(",") if x.strip())
        if len(haps) != 2 or haps[0] == haps[1]:
            raise PC.PortError("--haplotypes needs two different genome names A,B (a_ columns of the pair table = A)")
        cat, _ = F.read_catalogue(a.catalogue)
        pairs, n_all = read_pairs(a.pairs, haps)
        units = None
        if a.units:
            units = {r["unit_id"] for r in K.read_tsv(a.units)}
        declared, dcols = PC.declared_confounders(a.confounders)
    except (PC.PortError, F.FamilyError, OSError, ValueError, KeyError) as e:
        return F._fail(e)
    by = collections.defaultdict(list)
    for c in cat:
        if c["haplotype"] not in haps:
            continue
        for u in c["unit_ids"].split(";"):
            if u and (units is None or u in units):
                by[u].append(dict(copy_id=c["copy_id"], haplotype=c["haplotype"], contig=c["contig"], start0=int(c["start0"]), end=int(c["end"])))
    rows = []
    for u in sorted(by):
        rows += locus_pairs(u, by[u], pairs, haps, a)
    per_unit = []
    for u in sorted(by):
        rs = [r for r in rows if r["unit_id"] == u]
        per_unit.append(dict(unit_id=u, lead_regions=len(rs), found=sum(1 for r in rs if r["state"] == FOUND), not_found=sum(1 for r in rs if r["state"] != FOUND),
                             copies=len(by[u]), copies_in_regions_below_minimum=sum(x["copies"] for x in regions(by[u], a.region_gap) if x["copies"] < a.region_min)))
    crow = []
    for r in rows:
        lead = r["lead"]
        crow.append(dict(locus_pair_id=r["locus_pair_id"], haplotype=lead, contig=r[lead + "_contig"], start0=r[lead + "_start0"], end=r[lead + "_end"], state=r["state"],
                         copy_id="", lead_region_copies=r["lead_region_copies"]))
    conf = PC.attach_confounders(crow, PC.context_from_args(a, crow), declared, dcols) if crow else []
    strat = PC.raw_and_stratified(crow, "haplotype", "state", conf + ["lead_region_copies"], a.confounder_bins, resolved=lambda r: True) if crow else []
    params = {k: getattr(a, k) for k in ("region_gap", "region_min", "reach", "inner", "min_neighbours", "pad_min", "pad_frac", "merge_margin", "cap_extra")}
    params.update(haplotypes=haps, version=__version__)
    S = F.Step(a.out, "locus-pairs", a.guard_config, False, [a.catalogue, a.pairs] + [x for x in (a.units, a.confounders, a.sampling) if x], params)
    S.ask(sorted({c["copy_id"] for u in by for c in by[u]}))
    head = PC.standard_header(set(haps), a, dcols, [
        "windows from the supported one-to-one pairs of the NEIGHBOURS of each region (%d supported of %d rows of %s); never from the unit's own copies or group membership" % (len(pairs), n_all, a.pairs),
        "a region without a window keeps the state '%s' (not 'absent'); regions below --region-min are counted per unit, not searched" % NOT_FOUND,
        "rules: region gap %d bp, minimum %d copies, reach %d bp, inner %d bp, >= %d neighbour pairs, pad max(%d, %g x span), merge margin %d, cap 3 x span + %d" % (
            a.region_gap, a.region_min, a.reach, a.inner, a.min_neighbours, a.pad_min, a.pad_frac, a.merge_margin, a.cap_extra)])
    cols = ["locus_pair_id", "unit_id", "lead", "lead_region", "lead_region_copies"] + ["%s_%s" % (h, k) for h in haps for k in ("contig", "start0", "end", "copies")] + \
        ["reversed", "n_neighbour_pairs", "rho", "state"]
    S.write("locus_pairs.tsv", rows, cols, head)
    S.write("locus_pairs_units.tsv", per_unit, ["unit_id", "lead_regions", "found", "not_found", "copies", "copies_in_regions_below_minimum"], head)
    S.write("locus_pairs_stratified.tsv", strat, PC.RS_COLS, head + ["state per lead region, raw and within every stratum of every confounder of the lead window"])
    S.finish()
    print("locus-pairs: %d units; %d lead regions; %d with a window" % (len(by), len(rows), sum(1 for r in rows if r["state"] == FOUND)))
    return 0


def add_commands(sub, common):
    s = common(sub.add_parser("locus-pairs", help="corresponding locus windows of two genomes per unit region, from one-to-one neighbour pairs (port of L22 data layer)"))
    s.add_argument("--catalogue", required=True)
    s.add_argument("--units", default="", help="table with unit_id: only these units (default every unit of the catalogue)")
    s.add_argument("--haplotypes", required=True, help="A,B: the a_ and b_ genomes of the pair table")
    s.add_argument("--pairs", required=True, help="one-to-one pairs: a_copy, b_copy, a_contig, a_start0, a_end, b_contig, b_start0, b_end, supported (stated base)")
    s.add_argument("--region-gap", type=int, default=500_000)
    s.add_argument("--region-min", type=int, default=3)
    s.add_argument("--reach", type=int, default=1_000_000)
    s.add_argument("--inner", type=int, default=300_000)
    s.add_argument("--min-neighbours", type=int, default=3)
    s.add_argument("--pad-min", type=int, default=150_000)
    s.add_argument("--pad-frac", type=float, default=0.12)
    s.add_argument("--merge-margin", type=int, default=200_000)
    s.add_argument("--cap-extra", type=int, default=1_500_000)
    PC.add_context_args(s)
    s.set_defaults(func=cmd_locus_pairs, guarded_by_step=True)
    return [s]

"""imbalance: net and gross copy-number imbalance of each declared unit between two haplotypes, decomposed by evolutionary group,
by spatial category and by group x category (port of lane WL62, family_imbalance.py 0.1.0 + build_family_matrix.py; lane WL142 MS25).

    python -B hogweave_cli.py family imbalance --units U.tsv --copies COPIES.tsv --haplotypes Gar,Mac --group-col group \
        --group-kind-col group_kind --category-col spatial_category --category-kind-col spatial_kind --focal-col largest --out IMB

Measures (unchanged from WL62; d_hc = n_A - n_B of group h in spatial category c, A and B as declared by --haplotypes):
    N   net          sum_h sum_c d_hc
    G1  focal        sum_h | sum_{c focal} d_hc |   (the focal copies, e.g. the largest cluster of each haplotype, as ONE category)
    G2  evo          sum_h | sum_c d_hc |
    G3  spatial      sum_c | sum_h d_hc |
    G4  combined     sum_h sum_c | d_hc |
Copies without a group are never imputed: *_resolved leaves them out, the plain column keeps them as ONE explicit category (a lower
bound for those copies). Counts only: no value is a gain or a loss.

Two declared variants are written side by side and neither is chosen (the author's choice is pending, WL62 v10):
    v10A  scope A = the focal copies; G1 and A_net on the scope's own denominator (A_*_norm_own) and on the unit denominator;
    v10B  scope B = the complete repertoire of the unit; G2-G4 and B_net on the unit-wide denominator; the group column may mix
          grouping systems (tree group > HOG > orthogroup): every --group-system is reported beside the mixed value.
Reviewer-proof defaults (PORT_RULES 11): controls = haplotype labels shuffled among the copies of a unit (cells and totals kept),
median and 95 % range beside every G; counts raw and per stratum of the annotation source and every declared / computed confounder;
the unresolved count beside every resolved count; the scope line; sampling statement."""
import collections
import random
import re
import statistics

from . import contract as K
from . import portcommon as PC

__version__ = "0.1.0 (WL62 family_imbalance 0.1.0)"
UNRESOLVED = "no group"


# --------------------------------------------------------------------------------------------- the measures (WL62 family_imbalance.py, unchanged)
def cells_of(rows):
    """rows: iterable of (group, category, n_a, n_b) -> {(group, category): [n_a, n_b]}; repeated cells are summed"""
    cells = collections.defaultdict(lambda: [0, 0])
    for group, category, n_a, n_b in rows:
        if n_a < 0 or n_b < 0 or int(n_a) != n_a or int(n_b) != n_b:
            raise PC.PortError("counts must be non-negative integers: %r" % ((group, category, n_a, n_b),))
        if group in (None, "") or category in (None, ""):
            raise PC.PortError("empty group or category label (an ungrouped copy carries the unresolved label): %r" % ((group, category, n_a, n_b),))
        c = cells[(group, category)]
        c[0] += int(n_a)
        c[1] += int(n_b)
    return cells


def check_unique(copies):
    """copies: iterable of (copy key, group, category); a copy in two cells is refused"""
    seen = {}
    for cid, group, category in copies:
        if cid in seen and seen[cid] != (group, category):
            raise PC.PortError("copy %s is in two cells: %r and %r" % (cid, seen[cid], (group, category)))
        seen[cid] = (group, category)
    return len(seen)


def _measures(cells, unresolved):
    by_g, by_c, by_cu = collections.defaultdict(int), collections.defaultdict(int), collections.defaultdict(int)
    net = net_res = comb = na = nb = ua = ub = 0
    for (g, c), (a, b) in cells.items():
        d = a - b
        net += d
        na += a
        nb += b
        by_c[c] += d
        if g in unresolved:
            by_cu[c] += d
            ua += a
            ub += b
        else:
            by_g[g] += d
            net_res += d
            comb += abs(d)
    d_unres = sum(by_cu.values())
    evo = sum(abs(v) for v in by_g.values())
    return dict(copies_a=na, copies_b=nb, copies_unresolved_a=ua, copies_unresolved_b=ub, n_groups=len(by_g), n_categories=len(by_c),
                net=net, net_resolved=net_res, net_unresolved=d_unres, G_evo_resolved=evo, G_evo_explicit=evo + abs(d_unres),
                G_spatial=sum(abs(v) for v in by_c.values()), G_combined_resolved=comb, G_combined_explicit=comb + sum(abs(v) for v in by_cu.values()))


def decompose(rows, focal=(), unresolved=(UNRESOLVED,), denominator=None, n_min=10):
    """measures of one unit (WL62 decompose, unchanged): raw, normalised (_norm), cancellation (G - |N|), eligibility"""
    cells = cells_of(rows)
    unresolved, focal = set(unresolved), set(focal)
    full = _measures(cells, unresolved)
    foc = _measures({k: v for k, v in cells.items() if k[1] in focal}, unresolved)
    out = dict(full)
    out.update(net_focal=foc["net"], copies_focal_a=foc["copies_a"], copies_focal_b=foc["copies_b"], n_groups_focal=foc["n_groups"],
               G_focal_resolved=foc["G_evo_resolved"], G_focal_explicit=foc["G_evo_explicit"],
               copies_focal_unresolved_a=foc["copies_unresolved_a"], copies_focal_unresolved_b=foc["copies_unresolved_b"])
    out["cancellation_focal"] = out["G_focal_explicit"] - abs(out["net_focal"])
    out["cancellation_evo"] = out["G_evo_explicit"] - abs(out["net"])
    out["cancellation_spatial"] = out["G_spatial"] - abs(out["net"])
    out["cancellation_combined"] = out["G_combined_explicit"] - abs(out["net"])
    den = (full["copies_a"] + full["copies_b"]) if denominator is None else denominator
    den_f = foc["copies_a"] + foc["copies_b"]
    out["denominator"], out["denominator_focal_scope"] = den, den_f
    for k in ("net", "net_resolved", "net_unresolved", "G_evo_resolved", "G_evo_explicit", "G_spatial", "G_combined_resolved", "G_combined_explicit", "net_focal",
              "G_focal_resolved", "G_focal_explicit", "cancellation_focal", "cancellation_evo", "cancellation_spatial", "cancellation_combined"):
        out[k + "_norm"] = (out[k] / den) if den else None
    for k in ("net_focal", "G_focal_resolved", "G_focal_explicit", "cancellation_focal"):
        out[k + "_norm_own"] = (out[k] / den_f) if den_f else None
    out["eligible"] = bool(den >= n_min and full["n_groups"] >= 1)
    out["eligible_focal"] = bool(den_f >= n_min and foc["n_groups"] >= 1)
    out["n_min"] = n_min
    return out


# --------------------------------------------------------------------------------------------- per unit
def _cells(copies, hA, gcol="group", one_cat=None):
    c = collections.Counter((r[gcol], one_cat or r["category"], r["haplotype"]) for r in copies)
    keys = sorted({(g, k) for g, k, _ in c})
    return [(g, k, c[(g, k, hA[0])], c[(g, k, hA[1])]) for g, k in keys]


def _one_hap(copies, hA, unresolved):
    c = collections.Counter((r["group"], r["haplotype"]) for r in copies if r["group"] not in unresolved)
    gs = sorted({g for g, _ in c})
    one = [g for g in gs if c[(g, hA[0])] == 0 or c[(g, hA[1])] == 0]
    return sum(abs(c[(g, hA[0])] - c[(g, hA[1])]) for g in one), len(one)


def unit_row(uid, copies, hA, a, systems, only_kinds, kinds):
    """the WL62 row of one unit, with both declared variants (columns A_* = v10A, B_* = v10B)"""
    un = set(a.unresolved_label)
    A, B = hA
    foc_c = [r for r in copies if r["focal"]]
    full = decompose(_cells(copies, hA), unresolved=un, n_min=a.n_min)
    foc = decompose(_cells(foc_c, hA, one_cat="focal scope"), unresolved=un, n_min=a.n_min)
    den, dA = full["denominator"], foc["denominator"]
    oA, oB = _one_hap(foc_c, hA, un), _one_hap(copies, hA, un)
    r = dict(unit_id=uid, **{"copies_%s" % A: full["copies_a"], "copies_%s" % B: full["copies_b"]}, denominator_unit_copies=den,
             **{"A_copies_%s" % A: foc["copies_a"], "A_copies_%s" % B: foc["copies_b"], "A_no_group_%s" % A: foc["copies_unresolved_a"],
                "A_no_group_%s" % B: foc["copies_unresolved_b"]},
             A_groups=foc["n_groups"], A_net_raw=foc["net"], G1_raw=foc["G_evo_explicit"], G1_resolved_raw=foc["G_evo_resolved"],
             A_cancellation_raw=foc["G_evo_explicit"] - abs(foc["net"]), G1_groups_in_one_haplotype=oA[1], G1_from_groups_in_one_haplotype_raw=oA[0],
             B_groups=full["n_groups"], B_spatial_categories=full["n_categories"],
             **{"B_no_group_%s" % A: full["copies_unresolved_a"], "B_no_group_%s" % B: full["copies_unresolved_b"]},
             B_net_raw=full["net"], B_net_resolved_raw=full["net_resolved"], B_net_no_group_raw=full["net_unresolved"],
             G2_raw=full["G_evo_explicit"], G2_resolved_raw=full["G_evo_resolved"], G2_groups_in_one_haplotype=oB[1], G2_from_groups_in_one_haplotype_raw=oB[0],
             G3_raw=full["G_spatial"], G4_raw=full["G_combined_explicit"], G4_resolved_raw=full["G_combined_resolved"],
             cancellation_G2_raw=full["cancellation_evo"], cancellation_G3_raw=full["cancellation_spatial"], cancellation_G4_raw=full["cancellation_combined"])
    norm = ["A_net", "G1", "G1_resolved", "A_cancellation", "B_net", "G2", "G2_resolved", "G3", "G4", "G4_resolved", "cancellation_G2", "cancellation_G3", "cancellation_G4"]
    for name, col in systems:
        og = decompose(_cells(copies, hA, col), unresolved=un, n_min=a.n_min)
        ogf = decompose(_cells(foc_c, hA, col, "focal scope"), unresolved=un, n_min=a.n_min)
        r.update({"G1_%s_raw" % name: ogf["G_evo_explicit"], "G2_%s_raw" % name: og["G_evo_explicit"], "G4_%s_raw" % name: og["G_combined_explicit"]})
        norm += ["G1_%s" % name, "G2_%s" % name, "G4_%s" % name]
    for name, kind in only_kinds:
        sub = [x for x in copies if x["group_kind"] == kind]
        r["G2_%s_raw" % name] = decompose(_cells(sub, hA), unresolved=un, n_min=a.n_min)["G_evo_resolved"] if sub else "not assessed: no copy of group kind %s" % kind
    d = collections.Counter()
    for x in copies:
        d[(x["category_kind"], x["category"])] += 1 if x["haplotype"] == A else -1
    for name, kind in kinds:
        r["G3_%s_raw" % name] = sum(abs(v) for (k, _), v in d.items() if k == kind)
        norm.append("G3_%s" % name)
    for k in norm:
        r[k + "_norm"] = round(r[k + "_raw"] / den, 6) if den else "not assessed: denominator 0"
    r.update(A_denominator_own=dA, A_net_norm_own=round(foc["net"] / dA, 6) if dA else "not assessed: no focal copy",
             G1_norm_own=round(foc["G_evo_explicit"] / dA, 6) if dA else "not assessed: no focal copy",
             A_cancellation_norm_own=round((foc["G_evo_explicit"] - abs(foc["net"])) / dA, 6) if dA else "not assessed: no focal copy",
             N_min=a.n_min, eligible_A=bool(dA >= a.n_min and foc["n_groups"] >= 1), eligible_B=bool(den >= a.n_min and full["n_groups"] >= 1),
             G4_supported=bool(full["n_categories"] >= 2 and full["n_groups"] >= 1), move_net_raw=full["net"] - foc["net"],
             move_gross_raw=full["G_evo_explicit"] - foc["G_evo_explicit"],
             group_systems_mixed=";".join(sorted({x["group_kind"] for x in copies if x["group"] not in un})) or "none")
    return r


def controls(copies, hA, a, rng):
    """haplotype labels shuffled among the copies of the unit (cells and haplotype totals kept): median and 95 % range of G1-G4"""
    if a.controls <= 0:
        return {}
    un = set(a.unresolved_label)
    labs = [x["haplotype"] for x in copies]
    acc = collections.defaultdict(list)
    for _ in range(a.controls):
        rng.shuffle(labs)
        cp = [dict(x, haplotype=h) for x, h in zip(copies, labs)]
        full = decompose(_cells(cp, hA), unresolved=un, n_min=a.n_min)
        foc = decompose(_cells([x for x in cp if x["focal"]], hA, one_cat="focal scope"), unresolved=un, n_min=a.n_min)
        acc["G1"].append(foc["G_evo_explicit"])
        acc["G2"].append(full["G_evo_explicit"])
        acc["G3"].append(full["G_spatial"])
        acc["G4"].append(full["G_combined_explicit"])
        acc["B_net"].append(full["net"])
    out = {}
    for k, v in acc.items():
        v = sorted(v)
        lo, hi = v[int(0.025 * (len(v) - 1))], v[int(round(0.975 * (len(v) - 1)))]
        out["%s_control_median" % k] = statistics.median(v)
        out["%s_control_95range" % k] = "%s - %s" % (lo, hi)
    return out


# --------------------------------------------------------------------------------------------- command
def _pairs(items, what):
    out = []
    for x in items or []:
        k, sep, v = x.partition("=")
        if not sep or not k:
            raise PC.PortError("%s %r is not NAME=VALUE" % (what, x))
        out.append((k, v))
    return out


def _slug(v):
    return re.sub(r"[^A-Za-z0-9]+", "_", v).strip("_") or "empty"


def read_copies(a, units):
    rows, cols, _, _ = K.read_tsv(a.copies, with_meta=True)
    need = [c for c in re.findall(r"{([^}]+)}", a.copy_key)] + [a.hap_col, a.group_col, a.category_col]
    miss = [c for c in need if c and c not in cols]
    if miss:
        raise PC.PortError("%s: copy table without the column(s) %s" % (a.copies, ", ".join(miss)))
    filt = _pairs(a.filter, "--filter")
    hA = [x.strip() for x in a.haplotypes.split(",") if x.strip()]
    if len(hA) != 2 or hA[0] == hA[1]:
        raise PC.PortError("--haplotypes needs two different names, A,B (delta = A minus B)")
    uc = collections.defaultdict(set)
    for u in units:
        uc[u["copy_id"]].add(u["unit_id"])
    focal_true = {x.strip().lower() for x in a.focal_value.split(",")}
    by_unit, seen, outside = collections.defaultdict(list), {}, 0
    for r in rows:
        if any(r.get(c, "") != v for c, v in filt):
            continue
        cid = a.copy_key.format(**r)
        h = r[a.hap_col]
        if h not in hA:
            continue
        units_of = uc.get(cid, set())
        if a.unit_col:
            units_of = units_of & {r.get(a.unit_col, "")}
        if not units_of:
            outside += 1
            continue
        g = r[a.group_col].strip() or a.unresolved_label[0]
        rec = dict(copy_id=cid, haplotype=h, group=g, category=r[a.category_col], group_kind=r.get(a.group_kind_col, "") if a.group_kind_col else "",
                   category_kind=r.get(a.category_kind_col, "") if a.category_kind_col else "",
                   focal=bool(a.focal_col) and str(r.get(a.focal_col, "")).strip().lower() in focal_true,
                   source=r.get(a.source_col, "") if a.source_col else "", **{"sys:" + col: (r.get(col, "").strip() or a.unresolved_label[0]) for _, col in _pairs(a.group_system, "--group-system")},
                   **{"strat:" + col: r.get(col, "") for col in (a.stratify_col or [])})
        if not rec["category"]:
            raise PC.PortError("copy %s has no spatial category (column %s); give every copy one (e.g. 'dispersed')" % (cid, a.category_col))
        for u in sorted(units_of):
            key = (u, cid)
            if key in seen:
                raise PC.PortError("copy %s of unit %s is listed twice in the copy table; one row per copy and unit" % (cid, u))
            seen[key] = 1
            by_unit[u].append(dict(rec, unit_id=u))
    for u, cps in by_unit.items():
        check_unique(("%s|%s" % (u, x["copy_id"]), x["group"], x["category"]) for x in cps)
    return by_unit, hA, outside


def cmd_imbalance(a):
    from . import family as F
    try:
        units, seeded = F.read_units(a.units, F._allow(a))
        by_unit, hA, outside = read_copies(a, units)
        systems = _pairs(a.group_system, "--group-system")
        only_kinds = _pairs(a.only_kind, "--only-kind")
        kinds = _pairs(a.category_kind, "--category-kind")
        if not kinds and a.category_kind_col:
            kinds = [(_slug(k), k) for k in sorted({x["category_kind"] for cps in by_unit.values() for x in cps})]
        declared, dcols = PC.declared_confounders(a.confounders)
        cat = F.read_catalogue(a.catalogue)[0] if a.catalogue else []
    except (PC.PortError, F.FamilyError, OSError, ValueError, KeyError) as e:
        return F._fail(e)
    if not by_unit:
        return F._fail(PC.PortError("no copy of a declared unit in the copy table (after --filter and --haplotypes)"))
    rng = random.Random(a.seed)
    allc = [x for u in sorted(by_unit) for x in by_unit[u]]
    for x in allc:                                                         # systems as their own group column for _cells
        for name, col in systems:
            x[name] = x["sys:" + col]
    systems_cols = [(name, name) for name, _ in systems]
    rows, cells_long, recov = [], [], []
    for u in sorted(by_unit):
        cps = by_unit[u]
        r = unit_row(u, cps, hA, a, systems_cols, only_kinds, kinds)
        r.update(controls(cps, hA, a, rng))
        rows.append(r)
        c = collections.Counter((x["category"], x["category_kind"], x["group"], x["group_kind"], x["haplotype"]) for x in cps)
        foc = collections.defaultdict(set)
        for x in cps:
            if x["focal"]:
                foc[x["category"]].add(x["haplotype"])
        for k in sorted({k[:4] for k in c}):
            na, nb = c[k + (hA[0],)], c[k + (hA[1],)]
            cells_long.append(dict(unit_id=u, category=k[0], category_kind=k[1], group=k[2], group_kind=k[3], **{"n_%s" % hA[0]: na, "n_%s" % hA[1]: nb},
                                   delta=na - nb, holds_focal_copies_of="+".join(sorted(foc.get(k[0], ())))))
        gk = collections.Counter((x["group_kind"] if x["group"] not in a.unresolved_label else "no group", x["haplotype"]) for x in cps)
        ck = collections.Counter((x["category_kind"], x["haplotype"]) for x in cps)
        den = len(cps)
        rv = dict(unit_id=u, **{"copies_%s" % h: sum(1 for x in cps if x["haplotype"] == h) for h in hA},
                  share_with_a_group=round(1 - (gk[("no group", hA[0])] + gk[("no group", hA[1])]) / den, 4))
        for (k, h), n in sorted(gk.items()):
            rv["group_kind:%s:%s" % (k or "undeclared", h)] = n
        for (k, h), n in sorted(ck.items()):
            rv["category_kind:%s:%s" % (k or "undeclared", h)] = n
        recov.append(rv)
    # strata: annotation source + declared stratify columns + declared and computed confounders (copies joined to the catalogue by copy_id)
    conf = []
    if cat or declared:
        cbyid = {c["copy_id"]: c for c in cat}
        for x in allc:
            c = cbyid.get(x["copy_id"], {})
            x.update(contig=c.get("contig", ""), start0=c.get("start0", ""), end=c.get("end", ""), source=x["source"] or c.get("model_source") or c.get("source", ""))
        conf = PC.attach_confounders(allc, PC.context_from_args(a, allc), declared, dcols)
    strat_cols = (["source"] if a.source_col or cat else []) + ["strat:" + c for c in (a.stratify_col or [])] + [c for c in conf if c != "annotation_source"]
    strat = []
    for col in strat_cols:
        lab = PC.strata(allc, col, a.confounder_bins)
        for u in sorted(by_unit):
            idx = [i for i, x in enumerate(allc) if x["unit_id"] == u]
            groups = collections.defaultdict(list)
            for i in idx:
                groups[lab[i]].append(allc[i])
            for s in sorted(groups):
                m = decompose(_cells(groups[s], hA), unresolved=set(a.unresolved_label), n_min=a.n_min)
                strat.append(dict(unit_id=u, confounder=col.replace("strat:", "declared column:"), stratum=s, **{"copies_%s" % hA[0]: m["copies_a"], "copies_%s" % hA[1]: m["copies_b"]},
                                  no_group=m["copies_unresolved_a"] + m["copies_unresolved_b"], net=m["net"], G2=m["G_evo_explicit"], G3=m["G_spatial"], G4=m["G_combined_explicit"]))
    variants = []
    for r in rows:
        variants.append(dict(unit_id=r["unit_id"], variant="v10A", scope="focal copies (e.g. the largest cluster of each haplotype)", measure="G1", raw=r["G1_raw"],
                             normalised=r["G1_norm_own"], denominator="own scope: %s copies" % r["A_denominator_own"], net_raw=r["A_net_raw"], eligible=r["eligible_A"],
                             caveat="scope depends on the focal rule"))
        variants.append(dict(unit_id=r["unit_id"], variant="v10B", scope="complete repertoire of the unit", measure="G2", raw=r["G2_raw"], normalised=r["G2_norm"],
                             denominator="unit-wide: %s copies" % r["denominator_unit_copies"], net_raw=r["B_net_raw"], eligible=r["eligible_B"],
                             caveat="group systems mixed: %s; G2 under every declared system stands beside it" % r["group_systems_mixed"]))
    params = dict(haplotypes=hA, group_col=a.group_col, group_kind_col=a.group_kind_col, category_col=a.category_col, category_kind_col=a.category_kind_col,
                  focal_col=a.focal_col, focal_value=a.focal_value, unresolved_label=a.unresolved_label, group_system=a.group_system, only_kind=a.only_kind,
                  category_kind=[list(k) for k in kinds], filter=a.filter, n_min=a.n_min, controls=a.controls, seed=a.seed, copy_key=a.copy_key, unit_col=a.unit_col,
                  version=__version__)
    inputs = [a.units, a.copies] + [x for x in (a.catalogue, a.confounders, a.sampling) if x]
    S = F.Step(a.out, "imbalance", a.guard_config, seeded, inputs, params)
    S.ask(sorted({x["copy_id"] for x in allc}))
    head = PC.standard_header(set(hA), a, dcols, [
        "delta = %s minus %s; counts only: no value is a gain or a loss; a copy without a group is never imputed (kept as one explicit category, a lower bound; *_resolved leaves it out)" % tuple(hA),
        "two declared variants side by side, neither chosen (author decision pending): v10A = focal scope (A_*, G1) on its own denominator (A_*_norm_own) and on the unit "
        "denominator; v10B = complete repertoire (B_*, G2-G4) on the unit-wide denominator, with mixed group systems (G2 under every declared system beside it)",
        "eligible: at least N_min = %d copies in the scope and at least one group; G4_supported: at least two spatial categories and one group" % a.n_min,
        ("controls: haplotype labels shuffled among the copies of each unit (cells and haplotype totals kept), %d data sets, seed %d; median and 95 %% range beside G1-G4; about 5 %% of the units (%.3g of %d) lie outside that range by chance, less with few copies" % (a.controls, a.seed, .05 * len(rows), len(rows)))
        if a.controls else "controls: none (--controls 0)",
        "copies of the copy table outside every declared unit: %d (not counted)" % outside])
    cols = list(rows[0].keys())
    for r in rows[1:]:
        cols += [k for k in r if k not in cols]
    S.write("imbalance_units.tsv", rows, cols, head)
    S.write("imbalance_variants.tsv", variants, ["unit_id", "variant", "scope", "measure", "raw", "normalised", "denominator", "net_raw", "eligible", "caveat"], head)
    S.write("imbalance_cells.tsv", cells_long, ["unit_id", "category", "category_kind", "group", "group_kind", "n_%s" % hA[0], "n_%s" % hA[1], "delta", "holds_focal_copies_of"], head)
    rcols = []
    for r in recov:
        rcols += [k for k in r if k not in rcols]
    S.write("imbalance_recovery.tsv", recov, rcols, head)
    S.write("imbalance_stratified.tsv", strat, ["unit_id", "confounder", "stratum", "copies_%s" % hA[0], "copies_%s" % hA[1], "no_group", "net", "G2", "G3", "G4"],
            head + ["raw values: imbalance_units.tsv; here the same measures within each stratum of every confounder (annotation source first)" if strat_cols else
                    "no stratum: give --source-col, --stratify-col, --catalogue or --confounders"])
    S.finish()
    print("imbalance: %d units; %d eligible under v10A, %d under v10B" % (len(rows), sum(1 for r in rows if r["eligible_A"]), sum(1 for r in rows if r["eligible_B"])))
    return 0


def add_commands(sub, common):
    s = common(sub.add_parser("imbalance", help="net and gross copy-number imbalance per unit: N, G1-G4, variants v10A and v10B side by side (port of WL62)"))
    s.add_argument("--units", required=True)
    s.add_argument("--copies", required=True, help="one row per copy (and unit with --unit-col): haplotype, group, spatial category, focal flag")
    s.add_argument("--copy-key", default="{copy_id}", help="copy id from the columns of the copy table, e.g. '{hap}:{gene_id}' (default {copy_id})")
    s.add_argument("--unit-col", default="", help="unit column of the copy table (rows per copy and unit); default: every unit of the copy")
    s.add_argument("--haplotypes", required=True, help="A,B: delta = A minus B")
    s.add_argument("--hap-col", default="haplotype")
    s.add_argument("--group-col", required=True, help="evolutionary group of the copy (empty = the unresolved label)")
    s.add_argument("--group-kind-col", default="", help="grouping system of the group (e.g. tree group / HOG / orthogroup)")
    s.add_argument("--group-system", action="append", help="NAME=COL: another grouping system; G1, G2, G4 under it beside the main value")
    s.add_argument("--only-kind", action="append", help="NAME=KIND: G2 (resolved) on the copies of one group kind only")
    s.add_argument("--unresolved-label", action="append", default=None, help="group label(s) meaning 'no group' (default 'no group')")
    s.add_argument("--category-col", required=True, help="spatial category (matched component, cluster without counterpart, dispersed, ...)")
    s.add_argument("--category-kind-col", default="")
    s.add_argument("--category-kind", action="append", help="NAME=KIND: G3 within one kind of category (default: every kind, name from its text)")
    s.add_argument("--focal-col", default="", help="column flagging the focal copies (scope A, e.g. the largest cluster of each haplotype)")
    s.add_argument("--focal-value", default="true,yes,1", help="values of --focal-col that mean focal (case ignored)")
    s.add_argument("--filter", action="append", help="COL=VALUE: keep only these rows of the copy table")
    s.add_argument("--source-col", default="", help="annotation source of the model of each copy (the first stratum)")
    s.add_argument("--stratify-col", action="append", help="further declared column of the copy table to stratify by")
    s.add_argument("--catalogue", default="", help="catalogue.tsv: intervals of the copies for the computed confounders")
    s.add_argument("--n-min", type=int, default=10)
    s.add_argument("--controls", type=int, default=99, help="haplotype-label shuffles per unit (0 = none)")
    s.add_argument("--seed", type=int, default=20261207)
    PC.add_context_args(s)
    s.set_defaults(func=cmd_imbalance, guarded_by_step=True, unresolved_label=None)

    def fix(a):
        a.unresolved_label = a.unresolved_label or [UNRESOLVED]
        return cmd_imbalance(a)
    s.set_defaults(func=fix)
    return [s]

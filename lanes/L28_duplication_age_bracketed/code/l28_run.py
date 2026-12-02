"""L28 one command: speciation-bracketed duplication nodes, three ages per locus, organization profiles, permutation tests
and the NEG- control, for TRIM16-like (TRIM) and C-type lectin (CTL).

    python -B l28_run.py                                  # test trees on disk (default), label TEST
    python -B l28_run.py --trees-dir DIR --b4 NAME --record --date YYYY-MM-DD   # run of record (when L14 has it)

--trees-dir: folder with <subset>*_17taxa_T1.treefile (default D:\\_WL_tree_rebuild_TRIM_CTL_2026-11-29\\b4_trees)
--b4: L08 B4 output folder name under RESULTS\\rebuilt_trees_TRIM_CTL_2026-11-29 (copy coordinates, pangene partners, groups)
Every output file starts with the label line (TEST TREES, NOT THE RUN OF RECORD unless --record).
"""
import os, sys, json, time, math, argparse, random
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import l28_lib as L

LANE = os.path.dirname(HERE); RES = os.path.join(LANE, "RESULTS"); CLUSTER_RULE = "500kb"
STABLE = ("BRACKETED", "ONE_SIDED_TIP", "ONE_SIDED_ROOT")
AGE3 = ("before the Gar-Mac split", "after the split, Gar lineage", "after the split, Mac lineage")
ORG_ORDER = ("tandem neighbours (no locus between the closest pair)", "same 500-kb region", "same chromosome, other region", "different chromosomes")


def depth_full(st_full, M):
    if not M:
        return None
    return st_full.depth.get(M)


def organise(ctx, rec, ens):
    """organization of the cross-child same-haplotype pairs of one node (per haplotype)"""
    out = {}; ch = rec["children"] or []
    cc = [[ctx.copy_of_label.get(x) for x in c] for c in ch]
    cc = [[x for x in c if x and x in ctx.copies] for c in cc]
    for h in ("Gar", "Mac"):
        sides = [[x for x in c if ctx.copies[x]["hap"] == h] for c in cc]
        pairs = [(a, b) for i in range(len(sides)) for j in range(i + 1, len(sides)) for a in sides[i] for b in sides[j]]
        d = dict(n_pairs=len(pairs))
        if pairs:
            best = None
            for a, b in pairs:
                ra, rb = ctx.copies[a], ctx.copies[b]
                if ra["chrom"] == rb["chrom"]:
                    s1, e1, s2, e2 = int(ra["start"]), int(ra["end"]), int(rb["start"]), int(rb["end"])
                    bp = max(0, max(s1, s2) - min(e1, e2)) if not (s1 <= e2 and s2 <= e1) else 0
                    if best is None or bp < best[0]:
                        best = (bp, a, b)
            regs = [set(ctx.region_of.get(x) for x in s) - {None} for s in sides]
            same_region = any(regs[i] & regs[j] for i in range(len(regs)) for j in range(i + 1, len(regs)))
            sdg = [set().union(*[ctx.sd_groups_of.get(x, set()) for x in s]) if s else set() for s in sides]
            sd_same = any(sdg[i] & sdg[j] for i in range(len(sdg)) for j in range(i + 1, len(sdg)))
            sd_any = any(ctx.sd_groups_of.get(x) for s in sides for x in s)
            allr = set().union(*regs) if regs else set()
            d.update(region_size_max=max((ctx.regions[r]["n_copies"] for r in allr), default=""), regions=";".join(sorted(allr)),
                     sd_same_group=sd_same, sd_any=sd_any)
            if best is not None:
                bt = ctx.between(best[1], best[2])
                d.update(min_bp=best[0], closest_pair=f"{best[1]}|{best[2]}", intervening_loci=bt["intervening_loci"], intervening_family=bt["intervening_family"],
                         intervening_other=bt["intervening_other"], tandem=bt["intervening_loci"] == 0)
                d["org_class"] = ORG_ORDER[0] if bt["intervening_loci"] == 0 else ORG_ORDER[1] if same_region else ORG_ORDER[2]
            else:
                d.update(min_bp="", tandem=False); d["org_class"] = ORG_ORDER[1] if same_region else ORG_ORDER[3]
            ds = [v for v in (ctx.pair_dS(a, b) for a, b in pairs[:4000]) if v is not None]
            d.update(dS_median=round(float(np.median(ds)), 4) if ds else "", dS_pairs=len(ds))
            d["primary_region"] = ctx.region_of.get(best[1]) if best else (sorted(allr)[0] if allr else "")
        out[h] = d
    # local amplification: every leaf is a copy of one haplotype, all in one region
    leaves = [ctx.copy_of_label.get(x) for x in rec["leaves"]]
    if all(leaves) and all(x in ctx.copies for x in leaves):
        hs = {ctx.copies[x]["hap"] for x in leaves}; rs = {ctx.region_of.get(x) for x in leaves}
        out["local_amplification"] = (len(hs) == 1 and len(rs) == 1 and None not in rs)
        out["local_region"] = next(iter(rs)) if out["local_amplification"] else ""
    else:
        out["local_amplification"] = False; out["local_region"] = ""
    # conversion trap: two leaves, same haplotype, same region, each with positional partners, partners disjoint
    conv = ""
    if len(rec["leaves"]) == 2 and all(leaves) and all(x in ctx.copies for x in leaves):
        a, b = leaves
        if ctx.copies[a]["hap"] == ctx.copies[b]["hap"] and ctx.region_of.get(a) and ctx.region_of.get(a) == ctx.region_of.get(b):
            pa, pb = ctx.partners.get(a, set()), ctx.partners.get(b, set())
            if pa and pb and not (pa & pb):
                conv = "tree sisters within one haplotype, same region, positional partners in the other haplotype differ (" + ";".join(sorted(pa)) + " / " + ";".join(sorted(pb)) + ")"
            elif pa and pb:
                conv = "no: positional partners shared"
            else:
                conv = "not assessable: a positional partner is missing"
    out["conversion_flag"] = conv
    return out


def run_family(fam, trees_dir, b4_dir, label, st_full, gar_side, mac_side, ks_orth):
    ctx = L.Context(fam, b4_dir, CLUSTER_RULE)
    lm = ctx.leafmap; subsets = [r["subset_id"] for r in L.read_tsv(os.path.join(L.sub_dir(fam), f"{fam}_subsets.tsv")) if r["tree_state"] == "tree_input"]
    nodes = []; trees = []; spec_n12 = {}; ens_info = {}
    for sid in subsets:
        files = sorted(L.glob.glob(os.path.join(trees_dir, sid + "_17taxa_T1.treefile"))) or sorted(L.glob.glob(os.path.join(trees_dir, sid + "_*.treefile")))
        if not files:
            trees.append(dict(family=fam, subset_id=sid, state="no tree file in the trees folder")); continue
        lab = {r["leaf_id"]: f"{r['species']}|{r['leaf_id']}|{sid}" for r in lm if r["subset_id"] == sid}
        with open(files[0], encoding="utf-8") as f:
            nwk = L.relabel(f.read(), lab)
        t0 = time.time(); ens = L.reconcile_ensemble(nwk, st_full)
        split_ok = ens["split_state"]["state"] != L.R.NOT_ASSESSABLE
        evs = L.node_events(ens)
        lak = L.loss_aware_keys([k for k, _ in ens["readings"]])
        spec_n12[("", sid)] = L.speciation_nodes(ens, L.SPLIT) if split_ok else []
        spec_n12[("_LA", sid)] = L.speciation_nodes(ens, L.SPLIT, set(lak)) if split_ok else []
        trees.append(dict(family=fam, subset_id=sid, state="read", tree_file=files[0], tree_md5=L.md5(files[0]), leaves=len(ens["gt"].leaf), readings=len(ens["readings"]),
                          root_keys=";".join(k for k, _ in ens["readings"]), roots_not_applicable="; ".join(f"{a}: {b}" for a, b in ens["skipped"]),
                          species_removed_by_pruning=";".join(ens["removed"]), N12_state=ens["split_state"]["state"], N12_reason=ens["split_state"]["reason"],
                          duplication_type_clades=len(evs), seconds=round(time.time() - t0, 1)))
        for rec in evs:
            c = L.classify_node(rec, ens["st"], st_full, gar_side, mac_side, split_ok)
            cl = L.classify_node(rec, ens["st"], st_full, gar_side, mac_side, split_ok, lak)
            o = organise(ctx, rec, ens)
            nid = f"{sid}:" + L.hashlib.md5(";".join(sorted(rec["leaves"])).encode()).hexdigest()[:10]
            row = dict(label=label, family=fam, subset_id=sid, node_id=nid, **c, depth_of_M_full_tree=depth_full(st_full, c["M"]) if c["M"] in st_full.depth else "")
            for k in ("state", "M", "older_bound", "younger_bound", "bracket_kind", "age_class", "n_readings", "n_dup_supported", "n_dup_unresolved_support", "n_speciation", "n_clade_absent"):
                row[k + "_LA"] = cl.get(k, "")
            row["depth_of_M_full_tree_LA"] = depth_full(st_full, cl["M"]) if cl["M"] in st_full.depth else ""
            row.update(local_amplification=o["local_amplification"], local_region=o["local_region"], conversion_flag=o["conversion_flag"])
            for h in ("Gar", "Mac"):
                d = o[h]
                for k in ("n_pairs", "org_class", "min_bp", "intervening_loci", "intervening_family", "intervening_other", "tandem", "sd_same_group", "sd_any", "region_size_max", "regions", "primary_region", "closest_pair", "dS_median", "dS_pairs"):
                    row[f"{h}_{k}"] = d.get(k, "")
                if d.get("dS_median", "") != "":
                    row[f"{h}_Ks_ratio_age_APPROX"] = round(d["dS_median"] / ks_orth, 3)
                else:
                    row[f"{h}_Ks_ratio_age_APPROX"] = ""
            copies = [ctx.copy_of_label.get(x) for x in sorted(rec["leaves"])]
            row["Gar_Mac_copies"] = ";".join(x for x in copies if x)
            row["locus_pairs"] = ";".join(sorted({p for x in copies if x for p in ctx.pair_of_region.get(ctx.region_of.get(x), [])}))
            row["_leaves"] = rec["leaves"]; row["_children"] = rec["children"]
            nodes.append(row)
        ens_info[sid] = ens
    return ctx, nodes, trees, spec_n12


def locus_table(fam, ctx, nodes, spec_n12, st_full, label, sfx=""):
    """three ages per locus (L22 locus pairs) and per region without a corresponding locus"""
    rows = []
    units = []
    for lp in ctx.locus_pairs:
        regs = [r for r, ps in ctx.pair_of_region.items() if lp["locus_pair_id"] in ps]
        units.append((lp["locus_pair_id"], regs, True))
    paired = {r for _, rs, _ in units for r in rs}
    for rid in sorted(ctx.regions):
        if rid not in paired and ctx.regions[rid]["n_copies"] >= 2:
            units.append((rid, [rid], False))
    for uid, regs, is_pair in units:
        cps = set(c for r in regs for c in ctx.regions[r]["copies"])
        gar = {c for c in cps if ctx.copies[c]["hap"] == "Gar"}; mac = cps - gar
        leaf_cps = {c for c in cps if ctx.copies[c].get("tree_state") == "leaf of a subset tree"}
        subs = sorted({ctx.copies[c]["subset_id"] for c in leaf_cps if ctx.copies[c]["subset_id"]})
        # family diversification: oldest stable duplication node with locus copies under >= 2 children
        best = None; n_unres_sep = 0
        for n in nodes:
            ch = n["_children"] or []
            k = sum(1 for c in ch if {ctx.copy_of_label.get(x) for x in c} & cps)
            if k >= 2:
                if n["state" + sfx] in STABLE:
                    d = n["depth_of_M_full_tree" + sfx] if n["depth_of_M_full_tree" + sfx] != "" else 99
                    if n["state" + sfx] == "ONE_SIDED_ROOT":
                        d = -1
                    if best is None or d < best[0]:
                        best = (d, n)
                elif n["state" + sfx].startswith("UNRESOLVED"):
                    n_unres_sep += 1
        fd = best[1] if best else None
        # locus establishment: root-stable speciation nodes at N12 with a Gar copy of this locus on one side and a Mac copy on the other
        orth = 0; orth_ms = 0; orth_g = set(); orth_m = set()
        for (sx, sid), lst in spec_n12.items():
            if sx != sfx:
                continue
            for clade, ch in lst:
                sides = [{ctx.copy_of_label.get(x) for x in c} - {None} for c in ch]
                for i in range(len(sides)):
                    for j in range(len(sides)):
                        if i != j and sides[i] & gar and sides[j] & mac:
                            orth += 1; orth_g |= sides[i] & gar; orth_m |= sides[j] & mac
                            if any(m in ctx.partners.get(g, ()) for g in sides[i] & gar for m in sides[j] & mac):
                                orth_ms += 1
        # local amplification
        la = [n for n in nodes if n["local_amplification"] and n["local_region"] in regs]
        rows.append(dict(label=label, family=fam, root_ensemble=L.LOSS_AWARE if sfx else L.STRICT, locus_unit=uid, unit_kind="L22 locus pair (Gar window + Mac window)" if is_pair else "region without a corresponding locus pair",
                         regions=";".join(regs), Gar_copies=len(gar), Mac_copies=len(mac), copies_that_are_tree_leaves=len(leaf_cps), subset_trees=";".join(subs),
                         family_diversification_node=fd["node_id"] if fd else "", family_diversification_state=fd["state" + sfx] if fd else ("copies in several subset trees: separation older than every subset-tree node (not bracketed by these trees)" if len(subs) > 1 else "no stable duplication node separates copies of this locus"),
                         family_diversification_older_bound=fd["older_bound" + sfx] if fd else "", family_diversification_younger_bound=fd["younger_bound" + sfx] if fd else "",
                         family_diversification_age_class=fd["age_class" + sfx] if fd else "", family_diversification_spans_subset_trees=len(subs) > 1,
                         unresolved_nodes_separating_locus_copies=n_unres_sep,
                         locus_establishment=("before the Gar-Mac split (N12 speciation node with a Gar copy of this locus on one side and a Mac copy of the corresponding locus on the other); older bound not assessable without outgroup loci" if orth else
                                              ("not assessable: no corresponding locus pair" if not is_pair else "no root-stable N12 speciation node joins Gar and Mac copies of these loci (establishment not bracketed)")),
                         locus_establishment_with_microsynteny=("before the Gar-Mac split, with a GENESPACE pangene pair (Gar copy, Mac copy) across the N12 speciation node" if orth_ms else
                                                                ("not assessable: no corresponding locus pair" if not is_pair else "no N12 speciation node joins a pangene pair of these loci")),
                         N12_orthologous_nodes_with_pangene_pair=orth_ms,
                         N12_orthologous_nodes=orth, Gar_copies_with_N12_partner=len(orth_g), Mac_copies_with_N12_partner=len(orth_m),
                         local_amplification_nodes_Gar=sum(1 for n in la if n["state" + sfx] in STABLE and n["Gar_leaves"] > 0), local_amplification_nodes_Mac=sum(1 for n in la if n["state" + sfx] in STABLE and n["Mac_leaves"] > 0),
                         local_amplification_unresolved=sum(1 for n in la if n["state" + sfx].startswith("UNRESOLVED")),
                         local_amplification_nodes=";".join(n["node_id"] for n in la)))
    return rows


# ------------------------------------------------------------------------------------------------ profiles and tests
STATS = ("fraction tandem neighbours", "fraction same 500-kb region (incl. tandem)", "median log10(bp + 1) of the closest same-chromosome pair",
         "fraction sharing a segmental-duplication group", "median size of the largest region (copies)")


def profile_rows(nodes, sfx=""):
    """unit = (node, haplotype) with >= 1 cross-child pair in that haplotype; stable nodes with an age class in AGE3"""
    out = []
    for n in nodes:
        if n["state" + sfx] not in STABLE or n["age_class" + sfx] not in AGE3:
            continue
        for h in ("Gar", "Mac"):
            if not n[f"{h}_n_pairs"]:
                continue
            out.append(dict(node_id=n["node_id"], family=n["family"], root_ensemble=L.LOSS_AWARE if sfx else L.STRICT, hap=h, age_class=n["age_class" + sfx], after=n["age_class" + sfx] != AGE3[0],
                            tandem=n[f"{h}_tandem"] is True, same_region=n[f"{h}_org_class"] in ORG_ORDER[:2], org_class=n[f"{h}_org_class"],
                            logbp=math.log10(n[f"{h}_min_bp"] + 1) if n[f"{h}_min_bp"] != "" else None, sd=n[f"{h}_sd_same_group"] is True,
                            size=n[f"{h}_region_size_max"] if n[f"{h}_region_size_max"] != "" else None, cluster=n[f"{h}_primary_region"] or f"none:{n['node_id']}",
                            intervening_other=n[f"{h}_intervening_other"]))
    return out


def wmedian(x, w):
    o = np.argsort(x); x, w = x[o], w[o]; c = np.cumsum(w)
    return float(x[np.searchsorted(c, c[-1] / 2.0)])


KEYS = ("tandem", "same_region", "logbp", "sd", "size")


def arrays(P, weighted):
    w = np.array([p["w"] if weighted else 1.0 for p in P])
    V = {k: np.array([np.nan if p[k] is None else float(p[k]) for p in P]) for k in KEYS}
    return w, V


def stat_values(P, lab_after, weighted, pre=None):
    """P: profile rows of one family; lab_after: boolean per row. -> 5 differences (after - before)"""
    vals = []
    w_all, V = pre if pre is not None else arrays(P, weighted)
    a = np.asarray(lab_after); b = ~a
    for key in KEYS:
        v = V[key]; ok = ~np.isnan(v)
        ma, mb = a & ok, b & ok
        if ma.sum() == 0 or mb.sum() == 0:
            vals.append(np.nan); continue
        if key in ("tandem", "same_region", "sd"):
            vals.append(np.average(v[ma], weights=w_all[ma]) - np.average(v[mb], weights=w_all[mb]))
        else:
            vals.append(wmedian(v[ma], w_all[ma]) - wmedian(v[mb], w_all[mb]))
    return np.array(vals)


def collapse(P):
    """one record per node: mean over its haplotype rows (a pre-split node can have a Gar and a Mac row, a post-split node has
    one row by construction; testing on rows would mix row multiplicity into the statistic). Weight = 1 / nodes whose first
    row sits in the same region (per-cluster weight)."""
    by = {}
    for p in P:
        by.setdefault(p["node_id"], []).append(p)
    out = []
    for n, rs in by.items():
        def m(k):
            v = [float(r[k]) for r in rs if r[k] is not None]
            return sum(v) / len(v) if v else None
        out.append(dict(node_id=n, after=rs[0]["after"], tandem=m("tandem"), same_region=m("same_region"), logbp=m("logbp"), sd=m("sd"), size=m("size"), cluster=rs[0]["cluster"]))
    cnt = {}
    for o in out:
        cnt[o["cluster"]] = cnt.get(o["cluster"], 0) + 1
    for o in out:
        o["w"] = 1.0 / cnt[o["cluster"]]
    return out


def perm_test(P, B, rng, weighted):
    """node-level shuffle of the age class within the family, on node-level values (see collapse)"""
    P = collapse(P)
    nodes = sorted({p["node_id"] for p in P}); idx = {n: i for i, n in enumerate(nodes)}
    lab = np.zeros(len(nodes), bool)
    for p in P:
        lab[idx[p["node_id"]]] = p["after"]
    ri = np.array([idx[p["node_id"]] for p in P]); pre = arrays(P, weighted)
    obs = stat_values(P, lab[ri], weighted, pre); ge = np.zeros(len(obs))
    for _ in range(B):
        perm = rng.permutation(lab)
        s = stat_values(P, perm[ri], weighted, pre)
        ge += (np.abs(s) >= np.abs(obs) - 1e-12) & ~np.isnan(s)
    p = (ge + 1) / (B + 1)
    return obs, p


def add_weights(P):
    cnt = {}
    for p in P:
        cnt[p["cluster"]] = cnt.get(p["cluster"], 0) + 1
    for p in P:
        p["w"] = 1.0 / cnt[p["cluster"]]


def bh(ps):
    ps = np.asarray(ps, float); n = len(ps); o = np.argsort(ps); q = np.empty(n); prev = 1.0
    for r in range(n - 1, -1, -1):
        prev = min(prev, ps[o[r]] * n / (r + 1)); q[o[r]] = prev
    return q


def describe(vals):
    v = np.array([x for x in vals if x is not None], float)
    if len(v) == 0:
        return dict(n=0, median="", q1="", q3="", min="", max="")
    return dict(n=len(v), median=round(float(np.median(v)), 3), q1=round(float(np.percentile(v, 25)), 3), q3=round(float(np.percentile(v, 75)), 3), min=round(float(v.min()), 3), max=round(float(v.max()), 3))


def main():
    ap = argparse.ArgumentParser(allow_abbrev=False)
    ap.add_argument("--trees-dir", default=None, help="default: <work folder of the first family>\\b4_trees (TRIM / CTL: D:\\_WL_tree_rebuild_TRIM_CTL_2026-11-29\\b4_trees, as before)")
    ap.add_argument("--b4", default="L14_RECORD_T1_17taxa_2026-11-30")
    ap.add_argument("--record", action="store_true"); ap.add_argument("--date", default="2026-11-30")
    ap.add_argument("--B", type=int, default=9999); ap.add_argument("--neg-datasets", type=int, default=200); ap.add_argument("--neg-B", type=int, default=199)
    ap.add_argument("--out", default=RES); ap.add_argument("--cluster-rule", default="500kb", help="500kb (rule of record) or rank:<delta_r_max> (L19 rank-first calls; PROPOSAL until AD042)"); ap.add_argument("--seed", type=int, default=20261130); ap.add_argument("--families", default="TRIM,CTL"); ap.add_argument("--overwrite", action="store_true", help="write over existing outputs of the same tag (record runs)")
    a = ap.parse_args()
    _f0 = a.families.split(",")[0]                                        # 2026-12-01 (L58): folders of the family definition; one call = families that share them (TRIM,CTL or NLR)
    if len({(L.b4_root(f), L.trees_dir(f)) for f in a.families.split(",")}) != 1:
        sys.exit(f"STOPPED: the families {a.families} have different run folders: one call per folder set (e.g. --families TRIM,CTL then --families NLR)")
    a.trees_dir = a.trees_dir or L.trees_dir(_f0)
    label = "RUN OF RECORD" if a.record else "TEST TREES, NOT THE RUN OF RECORD"
    tag = a.date + ("" if a.record else "_TEST")
    # 2026-12-01 fix round (verifier Y10 step 8): the default pair TRIM,CTL keeps its names (the record tables of today are named that way);
    # every other family list puts its ids into every output name; a PROPOSAL family is never labelled RUN OF RECORD; an existing record
    # output is never overwritten without --overwrite.
    label, tag = L.run_label_and_tag(a.families.split(","), a.date, a.record)
    if a.record:
        import glob as _glob
        L.FAMREG.refuse_overwrite(sorted(_glob.glob(os.path.join(a.out, f"L28_*_{tag}.*"))), a.overwrite, f"an L28 output of tag {tag}")
    b4_dir = os.path.join(L.b4_root(_f0), a.b4); st_full = L.species_tree(); gar_side, mac_side = L.side_sets(st_full)
    orth = [float(r["Ks"]) for r in L.read_tsv(L.ORTH_KS) if r["Ks"] not in ("", "nan")]
    orth = [x for x in orth if not math.isnan(x)]; ks_orth = float(np.median(orth))
    head = (f"{label}. L28 duplication age (simple model: speciation brackets, no clock), {a.date}. Trees: {a.trees_dir}; copy context: L08 B4 folder {a.b4}. "
            f"Species tree: {L.SPTREE} (collapsed 17-taxon ASTRAL, node names of L08; no dated tree exists on disk: brackets are node names, not ages). "
            f"Support rule SH-aLRT >= 80 AND UFBoot >= 95 (gfcgraph.settings); root ensemble as L08 B4 (min_dup ties, min_dup_min_loss, midpoint, outgroup).")
    allnodes = []; alltrees = []; allloci = []; prof_all = []; tests = []; negs = []; perclu = []; run_info = dict(label=label, args=vars(a), Ks_orthologue_median=ks_orth, Ks_orthologue_n=len(orth))
    rng = np.random.default_rng(a.seed); t_start = time.time()
    for fam in a.families.split(","):
        t0 = time.time()
        ctx, nodes, trees, spec = run_family(fam, a.trees_dir, b4_dir, label, st_full, gar_side, mac_side, ks_orth)
        loci = locus_table(fam, ctx, nodes, spec, st_full, label, "") + locus_table(fam, ctx, nodes, spec, st_full, label, "_LA")
        allnodes += nodes; alltrees += trees; allloci += loci
        run_info[fam] = dict(seconds_trees=round(time.time() - t0, 1), regions=len(ctx.regions), locus_pairs=len(ctx.locus_pairs), dS_pairs_loaded=len(ctx.dS),
                             copies=len(ctx.copies), gene_cache=ctx.gene_cache_files)
        for sfx in ("", "_LA"):
            ENS = L.LOSS_AWARE if sfx else L.STRICT
            P = profile_rows(nodes, sfx); add_weights(P); prof_all += P
            for weighted in (False, True):
                t1 = time.time(); obs, p = perm_test(P, a.B, rng, weighted)
                for s, o, pp in zip(STATS, obs, p):
                    tests.append(dict(label=label, family=fam, root_ensemble=ENS, unit="node (mean of its haplotype rows)" if not weighted else "node weighted 1 / nodes in the same region (per-cluster)",
                                      statistic=s, difference_after_minus_before=round(float(o), 4) if not np.isnan(o) else "", P_perm=round(float(pp), 5) if not np.isnan(o) else "",
                                      draws=a.B, n_rows=len(P), n_nodes=len({x["node_id"] for x in P}), n_nodes_after=len({x["node_id"] for x in P if x["after"]}), n_after=sum(1 for x in P if x["after"]), n_before=sum(1 for x in P if not x["after"]), seconds=round(time.time() - t1, 1)))
                # NEG-: datasets with the age class shuffled among nodes; each tested with neg-B draws
                t2 = time.time(); called = np.zeros(len(STATS)); tested = np.zeros(len(STATS))
                for k in range(a.neg_datasets):
                    nodes_ = sorted({x["node_id"] for x in P}); lab = {n: False for n in nodes_}
                    for x in P:
                        lab[x["node_id"]] = x["after"]
                    perm = dict(zip(nodes_, rng.permutation([lab[n] for n in nodes_])))
                    Q = [dict(x, after=perm[x["node_id"]]) for x in P]
                    o_, p_ = perm_test(Q, a.neg_B, rng, weighted)
                    ok = ~np.isnan(o_); tested += ok; called += ok & (p_ < 0.05)
                for s, c_, t_ in zip(STATS, called, tested):
                    negs.append(dict(label=label, family=fam, root_ensemble=ENS, control="NEG- age class shuffled among nodes within family", unit="node weighted per cluster" if weighted else "node",
                                     statistic=s, datasets_tested=int(t_), called_P_below_0_05=int(c_), called_fraction=round(c_ / t_, 3) if t_ else "",
                                     expected_fraction=0.05, pass_rule="called fraction <= 0.05 + 2 x sqrt(0.05 x 0.95 / datasets) (PROPOSAL)",
                                     state=("pass" if t_ and c_ / t_ <= 0.05 + 2 * math.sqrt(0.0475 / t_) else "fail") if t_ else "not tested", draws_per_dataset=a.neg_B, seconds=round(time.time() - t2, 1)))
            # per cluster: age classes of the stable nodes whose closest pair sits in the region
            for rid, g in sorted(ctx.regions.items()):
                rs = [x for x in P if x["cluster"] == rid]
                if rs:
                    perclu.append(dict(label=label, family=fam, root_ensemble=ENS, region_id=rid, hap=g["hap"], copies=g["n_copies"], locus_pairs=";".join(ctx.pair_of_region.get(rid, [])),
                                       rows=len(rs), before_split=sum(1 for x in rs if not x["after"]), after_split=sum(1 for x in rs if x["after"]),
                                       tandem_rows=sum(1 for x in rs if x["tandem"]), sd_rows=sum(1 for x in rs if x["sd"])))
        print(fam, "done", round(time.time() - t0, 1), "s", flush=True)
    q = bh([t["P_perm"] for t in tests if t["P_perm"] != ""]); i = 0
    for t in tests:
        if t["P_perm"] != "":
            t["BH_q_over_family_of_tests"] = round(float(q[i]), 5); i += 1
        t["tests_in_family"] = sum(1 for x in tests if x["P_perm"] != "")
        t["smallest_resolvable_P"] = round(1 / (a.B + 1), 6)
    # ------------------------------------------------------------------ write
    cols_node = [k for k in allnodes[0] if not k.startswith("_")] if allnodes else []
    L.write_tsv(os.path.join(a.out, f"L28_duplication_nodes_{tag}.tsv"), allnodes, head + "\nOne row per gene-tree clade called duplication (supported or not) in at least one rooted reading. state: BRACKETED (supported duplication in every reading, one mapped node, two-sided bracket) / ONE_SIDED_TIP (mapped to a tip species: after the split at older_bound, younger bound = present) / ONE_SIDED_ROOT (mapped to the root of the pruned species tree: older than every sampled split) / UNRESOLVED_SUPPORT (support under the rule in >= 1 reading) / UNRESOLVED_ROOT (call or mapping changes with the root). Gar_/Mac_ columns: cross-child pairs of that haplotype (closest same-chromosome pair: bp, intervening loci from the LiftOn protein-coding gene list). Ks_ratio_age_APPROX = median D1 pair dS / median Gar-Mac orthologue Ks, in units of the Gar-Mac split time; assumes equal synonymous rates, no saturation, no gene conversion: never used for a claim.", cols_node)
    L.write_tsv(os.path.join(a.out, f"L28_trees_read_{tag}.tsv"), alltrees, head)
    L.write_tsv(os.path.join(a.out, f"L28_locus_three_ages_{tag}.tsv"), allloci, head + "\nThree ages per locus kept separate: family diversification (oldest root-stable duplication node with copies of the locus under two of its children), locus establishment (root-stable N12 speciation node joining a Gar copy of the locus and a Mac copy of the corresponding locus), local amplification (stable duplication nodes whose leaves are all copies of one haplotype in one region). Regions: family copies at most 500 kb apart (W32 / L22 rule); correspondence: L22 LOCUS_PAIRS (one-to-one neighbour windows).")
    pcols = ["family", "root_ensemble", "node_id", "hap", "age_class", "after", "org_class", "tandem", "same_region", "logbp", "sd", "size", "intervening_other", "cluster", "w"]
    L.write_tsv(os.path.join(a.out, f"L28_profile_rows_{tag}.tsv"), prof_all, head + "\nUnit = (stable duplication node, haplotype) with >= 1 cross-child pair in that haplotype. w = 1 / rows whose closest pair sits in the same region (per-cluster weight).", pcols)
    # profile summary per family x age class x haplotype
    summ = []
    for fam in a.families.split(","):
      for ENS in (L.STRICT, L.LOSS_AWARE):
        for age in AGE3:
            for h in ("Gar", "Mac", "both"):
                rs = [x for x in prof_all if x["family"] == fam and x["root_ensemble"] == ENS and x["age_class"] == age and (h == "both" or x["hap"] == h)]
                n = len(rs)
                row = dict(label=label, family=fam, root_ensemble=ENS, age_class=age, hap=h, rows=n, nodes=len({x["node_id"] for x in rs}), clusters=len({x["cluster"] for x in rs}))
                for oc in ORG_ORDER:
                    k = sum(1 for x in rs if x["org_class"] == oc); row[oc] = k; row[oc + " (fraction)"] = round(k / n, 3) if n else ""
                row["sd_same_group"] = sum(1 for x in rs if x["sd"]); row["sd_fraction"] = round(row["sd_same_group"] / n, 3) if n else ""
                for key, nm in (("logbp", "log10_bp"), ("size", "region_size"), ("intervening_other", "intervening_other_genes")):
                    d = describe([x[key] if x[key] not in ("", None) else None for x in rs])
                    for kk, vv in d.items():
                        row[f"{nm}_{kk}"] = vv
                summ.append(row)
    L.write_tsv(os.path.join(a.out, f"L28_profiles_by_age_class_{tag}.tsv"), summ, head + "\nOrganization profile per age class and haplotype (counts, fractions, median [IQR], range). 'both' pools Gar and Mac rows (a node can contribute one row per haplotype).")
    L.write_tsv(os.path.join(a.out, f"L28_tests_{tag}.tsv"), tests, head + f"\nOne family of {len(tests)} tests (2 families x 2 root ensembles x 5 statistics x 2 units), stated before running. Unit = node (values averaged over its Gar / Mac rows: post-split nodes have one row by construction, so a row-level statistic would mix row multiplicity into the test). Two-sided permutation P, node-level shuffle of the age class (after vs before the Gar-Mac split) within family, P never below 1 / (B + 1); BH over the whole family.")
    L.write_tsv(os.path.join(a.out, f"L28_control_NEG_{tag}.tsv"), negs, head)
    L.write_tsv(os.path.join(a.out, f"L28_per_cluster_{tag}.tsv"), perclu, head + "\nPer region (cluster): rows of the profile whose closest pair sits in it. Copies of one array are not independent: read the tests in the weighted unit beside the node unit.")
    run_info["seconds_total"] = round(time.time() - t_start, 1)
    with open(os.path.join(a.out, f"L28_run_info_{tag}.json"), "w", encoding="utf-8") as f:
        json.dump(run_info, f, indent=1, default=str)
    print(json.dumps({k: v for k, v in run_info.items() if k != "args"}, default=str)[:2000])


if __name__ == "__main__":
    main()

"""Pure aggregators of HOGweave: no file, no graph. Input = MEMBER ROWS, one per (copy, view), as plain dicts:

  copy_id, hap, chrom, start, end, strand, locus, locus_kind (cluster | below_minimum | single), component ('' = none),
  r5_state (matched | unresolved | counterpart_absent_callable), and the group fields of the copy:
  og, og_revised, hog, hog_kind (hog | singleton | residual | ''), hog_parent, residual_class, integrity, annotated, copy_class

Rules kept in every function (contract 02):
  - a cell counts DISTINCT copy ids; a copy with two groups is one row per group with flag multi_group, never summed;
  - a copy without a group stays visible in an explicit residual class (unknown is never zero);
  - a residual group (may hold more than one ancestral gene) is a column / row of its own kind, never counted as one gene lineage;
  - no absence is ever written without a recorded callable-absence state on the locus (tri-state);
  - positional correspondence (component, r5_state) is an INPUT here: nothing in this module derives it from group overlap.
"""
import random
from .tables import dispersion

HAPS = ("Gar", "Mac")
LEVELS = ("OG", "OG_revised", "HOG")
DELTA = "Mac minus Gar (d > 0 = more Mac copies; d < 0 = more Gar copies; W34 / atlas convention, HOG.FC06.I013); no gain or loss implied"
# ONE sign convention in every header of the lane (fix round 2, verifier W12c): Gar minus Mac. The d* columns of the O6 tables keep
# the first-round sign (Mac minus Gar); the Gar minus Mac value is written beside each of them (columns d*_Gar_minus_Mac).
SIGN_CONVENTION = ("sign convention of this lane: Gar minus Mac (d > 0 = more Gar copies; d < 0 = more Mac copies); raw counts kept; no gain or loss implied. "
                   "Columns that follow it: every column named *_Gar_minus_Mac, and dT, dM, dU, dD, dR, dO of the GFC09 tables. "
                   "Columns kept from the first round with the OTHER sign (Mac minus Gar; W34 / atlas convention, HOG.FC06.I013), each with its Gar minus Mac value beside it: "
                   "dT, dM, dU, dD, dR, dO of the spatial_decomposition tables (beside them: dT_Gar_minus_Mac ... dO_Gar_minus_Mac) and every column named *_Mac_minus_Gar")
NO_ABSENCE = "counterpart not tested: no callable-absence evidence exists (decision 38b); U = 0 is a consequence of missing evidence, not a result"


def _split(v):
    return [x for x in str(v or "").replace(",", ";").split(";") if x.strip()]


def group_keys(m, level):
    """-> [(key, column_kind)] of one member row at a level. column_kind: orthogroup | hog | singleton | residual (group that may
    hold more than one ancestral gene) | residual_class (no group at this level; explicit class, never zero)."""
    if level == "OG":
        g = _split(m.get("og"))
        return [(x, "orthogroup") for x in g] or [("unassigned_OG", "residual_class")]
    if level == "OG_revised":
        g = _split(m.get("og_revised"))
        return [(x, "revised_group_PROPOSAL") for x in g] or [("unassigned_revised_group", "residual_class")]
    if level == "HOG":
        g = _split(m.get("hog"))
        if g:
            return [(x, m.get("hog_kind") or "unknown") for x in g]          # a group without a recorded kind is never read as hog
        return [(m.get("residual_class") or "OG_only_HOG_unresolved", "residual_class")]
    raise ValueError(f"unknown level {level}")


def may(kind):
    """may the group hold more than one ancestral gene? True (residual) | False | 'unknown' (kind not recorded for the run)"""
    return True if kind == "residual" else "unknown" if kind == "unknown" else False


def is_group(kind):
    return kind != "residual_class"


def loci_of(members):
    """locus id -> dict(hap, chrom, start, end, kind, component, r5_state, n) from the member rows"""
    L = {}
    for m in members:
        a = L.setdefault(m["locus"], dict(locus=m["locus"], hap=m["hap"], chrom=m["chrom"], start=m["start"], end=m["end"], kind=m["locus_kind"],
                                          component=m.get("component", ""), r5_state=m.get("r5_state", "unresolved"), copies=set()))
        a["start"] = min(a["start"], m["start"]); a["end"] = max(a["end"], m["end"]); a["copies"].add(m["copy_id"])
    for a in L.values():
        a["n"] = len(a["copies"])
    return L


def _order(ms):
    return sorted(ms, key=lambda m: (m["chrom"], m["start"], m["end"], m["copy_id"]))


# ------------------------------------------------------------------ O3 composition
def composition_long(members, level):
    """one row per hap x locus x (group | residual class). Row sums over a locus can exceed its copy count only through
    multi_group copies (flagged); n_locus_copies is the number of distinct copies of the locus."""
    L = loci_of(members); by = {}
    for m in members:
        ks = group_keys(m, level)
        for k, kind in ks:
            by.setdefault((m["locus"], k, kind), []).append((m, len(ks) > 1))
    unres = {}
    for m in members:
        if any(not is_group(kind) for _, kind in group_keys(m, level)):
            unres.setdefault(m["locus"], set()).add(m["copy_id"])
    path = {}
    for lid in L:
        ms = _order([m for m in members if m["locus"] == lid]); seen = set(); p = []
        for m in ms:
            if m["copy_id"] not in seen:
                seen.add(m["copy_id"]); p.append("+".join(k for k, _ in group_keys(m, level)))
        path[lid] = p
    rows = []
    for (lid, k, kind), v in sorted(by.items()):
        a = L[lid]; ms = _order([m for m, _ in v]); ids = []
        for m in ms:
            if m["copy_id"] not in ids:
                ids.append(m["copy_id"])
        uniq = {m["copy_id"]: m for m in ms}.values()
        integ = {x: sum(1 for m in uniq if m.get("integrity", "unknown") == x) for x in ("intact", "disrupted", "partial", "unknown")}
        stab = {}
        for m in uniq:
            if m.get("hog_stability") and level == "HOG":
                stab[m["hog_stability"]] = stab.get(m["hog_stability"], 0) + 1
        rows.append(dict(hap=a["hap"], locus=lid, locus_kind=a["kind"], chrom=a["chrom"], locus_start=a["start"], locus_end=a["end"],
                         component=a["component"], r5_state=a["r5_state"], level=level, group=k, column_kind=kind,
                         may_contain_more_than_one_ancestral_gene=may(kind), n_copies=len(ids), copy_ids=ids,
                         strands="".join(m["strand"] for m in uniq), n_intact=integ["intact"], n_disrupted=integ["disrupted"], n_partial=integ["partial"],
                         n_integrity_unknown=integ["unknown"], n_recovered_not_annotated=sum(1 for m in uniq if not m.get("annotated")),
                         group_stability_counts=";".join(f"{s}={n}" for s, n in sorted(stab.items())),
                         n_multi_group_copies=len({m["copy_id"] for m, mg in v if mg}),
                         n_locus_copies=a["n"], n_locus_unresolved=len(unres.get(lid, ())),
                         ordered_group_path=">".join(path[lid]) if len(path[lid]) <= 400 else ">".join(path[lid][:400]) + ">...(truncated)"))
    return rows


def composition_wide(long_rows, cluster_only_rows=True):
    """rows = loci (cluster loci one by one; all non-cluster loci of a haplotype in ONE row 'DISPERSED|<hap>' when
    cluster_only_rows), columns = groups (largest first) then every residual class, n_unresolved and the copy total.
    A 0 in a group column with n_unresolved > 0 means 'not observed among the assigned copies', never 'absent'.
    -> (rows, columns)"""
    tot = {}; kinds = {}
    for r in long_rows:
        tot[r["group"]] = tot.get(r["group"], 0) + r["n_copies"]; kinds[r["group"]] = r["column_kind"]
    gcols = sorted((g for g in tot if is_group(kinds[g])), key=lambda g: (-tot[g], g))
    rcols = sorted(g for g in tot if not is_group(kinds[g]))
    rows = {}
    for r in long_rows:
        disp = cluster_only_rows and r["locus_kind"] != "cluster"
        key = f"DISPERSED|{r['hap']}" if disp else r["locus"]
        a = rows.setdefault(key, dict(row=key, hap=r["hap"], chrom="several" if disp else r["chrom"], start="" if disp else r["locus_start"],
                                      end="" if disp else r["locus_end"], locus_kind="dispersed (single + below_minimum loci)" if disp else r["locus_kind"],
                                      component="" if disp else r["component"], r5_state="" if disp else r["r5_state"], _loci={}, _cells={}))
        a["_loci"][r["locus"]] = (r["n_locus_copies"], r["n_locus_unresolved"])
        a["_cells"][r["group"]] = a["_cells"].get(r["group"], 0) + r["n_copies"]
    out = []
    for key in sorted(rows, key=lambda k: (rows[k]["hap"], k.startswith("DISPERSED"), str(rows[k]["chrom"]), rows[k]["start"] or 0)):
        a = rows[key]; d = {k: v for k, v in a.items() if not k.startswith("_")}
        for g in gcols + rcols:
            d[g] = a["_cells"].get(g, 0)
        d["n_loci_in_row"] = len(a["_loci"]); d["n_unresolved"] = sum(u for _, u in a["_loci"].values())
        d["all_eligible_copies"] = sum(n for n, _ in a["_loci"].values())
        out.append(d)
    cols = ["row", "hap", "chrom", "start", "end", "locus_kind", "component", "r5_state"] + gcols + rcols + ["n_unresolved", "n_loci_in_row", "all_eligible_copies"]
    return out, cols, dict(group_columns=len(gcols), residual_class_columns=len(rcols), residual_group_columns=sum(1 for g in gcols if kinds[g] == "residual"), unknown_kind_group_columns=sum(1 for g in gcols if kinds[g] == "unknown"),
                           rows=len(out), cluster_rows=sum(1 for d in out if not d["row"].startswith("DISPERSED")))


# ------------------------------------------------------------------ O4 occupancy
def occupancy(members, level):
    """one row per group x hap, plus a 'both' row. Residual classes are not groups: they have no row, and are counted as
    n_unresolved_candidates in the cluster loci the group occupies."""
    L = loci_of(members); cnt = {}; kinds = {}; gl = {}; ul = {}
    for m in members:
        for k, kind in group_keys(m, level):
            if is_group(kind):
                cnt.setdefault((k, m["hap"], m["locus"]), set()).add(m["copy_id"]); kinds[k] = kind
                gl.setdefault(m["locus"], set()).add(k)
            else:
                ul.setdefault(m["locus"], set()).add(m["copy_id"])
    comp_haps = {}
    for (k, hap, lid), ids in cnt.items():
        if L[lid]["component"]:
            comp_haps.setdefault((k, L[lid]["component"]), set()).add(hap)
    rows = []
    for k in sorted(kinds):
        per_hap = {}
        for hap in HAPS:
            ls = {lid: len(ids) for (kk, h, lid), ids in cnt.items() if kk == k and h == hap}
            cl = {lid: n for lid, n in ls.items() if L[lid]["kind"] == "cluster"}
            n = len(set().union(*[cnt[(k, hap, lid)] for lid in ls])) if ls else 0
            big = sorted(cl.items(), key=lambda x: (-x[1], x[0]))[:1]
            co = set().union(*[gl[lid] for lid in cl]) - {k} if cl else set()
            shared = [lid for lid in cl if L[lid]["component"] and len(comp_haps.get((k, L[lid]["component"]), ())) == 2]
            oneh = [lid for lid in cl if L[lid]["component"] and len(comp_haps.get((k, L[lid]["component"]), ())) == 1]
            per_hap[hap] = dict(n=n, ls=ls, cl=cl, big=big, co=co)
            rows.append(dict(level=level, group=k, group_kind=kinds[k], may_contain_more_than_one_ancestral_gene=may(kinds[k]), hap=hap,
                             n_copies=n, n_loci_occupied=len(cl), n_copies_in_cluster_loci=sum(cl.values()), n_dispersed=sum(v for lid, v in ls.items() if lid not in cl),
                             n_dispersed_loci=len(ls) - len(cl), largest_locus_id=big[0][0] if big else "", n_in_largest_locus=big[0][1] if big else 0,
                             fraction_in_largest_locus=round(big[0][1] / n, 4) if big and n else ("NA" if not n else 0.0),
                             n_co_occupying_groups=len(co), co_occupying_groups=sorted(co),
                             loci_with_counts=";".join(f"{lid}={v}" for lid, v in sorted(ls.items(), key=lambda x: (-x[1], x[0]))),
                             n_cluster_loci_matched_group_in_both_haps=len(shared), n_cluster_loci_matched_group_in_this_hap_only=len(oneh),
                             n_cluster_loci_unmatched=len([lid for lid in cl if not L[lid]["component"]]),
                             n_unresolved_candidates_in_occupied_loci=len(set().union(*[ul.get(lid, set()) for lid in cl])) if cl else 0,
                             conservation_across_species="not tested (no outgroup positions in the pilot tables)"))
        g, m_ = per_hap["Gar"], per_hap["Mac"]; n = g["n"] + m_["n"]
        big = sorted(list(g["big"]) + list(m_["big"]), key=lambda x: (-x[1], x[0]))[:1]
        rows.append(dict(level=level, group=k, group_kind=kinds[k], may_contain_more_than_one_ancestral_gene=may(kinds[k]), hap="both", n_copies=n,
                         n_loci_occupied=len(g["cl"]) + len(m_["cl"]), n_copies_in_cluster_loci=sum(g["cl"].values()) + sum(m_["cl"].values()),
                         n_dispersed=n - sum(g["cl"].values()) - sum(m_["cl"].values()), n_dispersed_loci=len(g["ls"]) + len(m_["ls"]) - len(g["cl"]) - len(m_["cl"]),
                         largest_locus_id=big[0][0] if big else "", n_in_largest_locus=big[0][1] if big else 0,
                         fraction_in_largest_locus=round(big[0][1] / n, 4) if big and n else ("NA" if not n else 0.0),
                         n_co_occupying_groups=len(g["co"] | m_["co"]), co_occupying_groups=sorted(g["co"] | m_["co"]), loci_with_counts="",
                         n_cluster_loci_matched_group_in_both_haps="", n_cluster_loci_matched_group_in_this_hap_only="", n_cluster_loci_unmatched="",
                         n_unresolved_candidates_in_occupied_loci="", conservation_across_species="not tested (no outgroup positions in the pilot tables)"))
    return rows


GROUP_CLASSES = (("groups (hog / singleton / orthogroup)", ("hog", "singleton", "orthogroup", "revised_group_PROPOSAL")),
                 ("residual groups (may hold > 1 ancestral gene)", ("residual",)),
                 ("groups of unknown kind (group kind not recorded for this run)", ("unknown",)))


def group_class(kind):
    for name, kinds in GROUP_CLASSES:
        if kind in kinds:
            return name
    return GROUP_CLASSES[0][0]


def occupancy_summary(occ_rows):
    """dispersion of the occupancy measures over groups, per hap and group class (residual and unknown-kind groups apart).
    The statement 'a group occupies more than one cluster locus' is TESTABLE only for a group with >= 2 copies in cluster loci
    of the haplotype: those rows carry called / tested."""
    out = []
    for hap in HAPS + ("both",):
        for name, kind_set in GROUP_CLASSES:
            rs = [r for r in occ_rows if r["hap"] == hap and r["group_kind"] in kind_set and r["n_copies"] > 0]
            if not rs:
                continue
            for measure in ("n_copies", "n_loci_occupied", "fraction_in_largest_locus", "n_dispersed", "n_co_occupying_groups"):
                d = dispersion([r[measure] for r in rs if r[measure] != "NA"])
                out.append(dict(hap=hap, group_class=name, measure=measure, n_groups=d["n"], median=d["median"], q1=d["q1"], q3=d["q3"], min=d["min"], max=d["max"], mean=d["mean"], sd=d["sd"], called="", tested=""))
            if hap != "both":
                test = [r for r in rs if r["n_copies_in_cluster_loci"] >= 2]
                out.append(dict(hap=hap, group_class=name, measure="groups_in_more_than_one_cluster_locus (called / tested; tested = groups with >= 2 copies in cluster loci of the haplotype)",
                                n_groups=len(rs), called=sum(1 for r in test if r["n_loci_occupied"] > 1), tested=len(test)))
            else:
                out.append(dict(hap=hap, group_class=name, measure="groups_with_cluster_loci_in_both_haplotypes (called / tested; tested = groups with a cluster copy in each haplotype is not required: all groups)",
                                n_groups=len(rs), called=sum(1 for r in rs if r["n_loci_occupied"] > 1), tested=len(rs)))
            out.append(dict(hap=hap, group_class=name, measure="groups_with_no_cluster_locus (all copies dispersed) (called / tested)", n_groups=len(rs), called=sum(1 for r in rs if r["n_loci_occupied"] == 0), tested=len(rs)))
    return out


def occupancy_shuffle_null(members, draws=200, seed=20261201):
    """NEG- control of the statement 'no group occupies more than one cluster locus within one haplotype': the group labels of
    the grouped copies are shuffled WITHIN subset tree x haplotype (groups never span two subset trees), loci unchanged.
    Statistic = number of (group x haplotype) rows, groups not residual / not of unknown kind, with copies in more than one
    cluster locus (called) among the rows with >= 2 copies in cluster loci (tested). P_low = (1 + draws with called <= observed)
    / (draws + 1): never below 1 / (draws + 1). Description of one family, no multiple testing."""
    grouped = [m for m in members if m.get("hog")]
    def stat(labels):
        per = {}
        for m, (g, kind) in zip(grouped, labels):
            if kind in ("residual", "unknown") or m["locus_kind"] != "cluster":
                continue
            per.setdefault((g, m["hap"]), []).append(m["locus"])
        tested = [v for v in per.values() if len(v) >= 2]
        return sum(1 for v in tested if len(set(v)) > 1), len(tested)
    obs_l = [(m["hog"], m.get("hog_kind") or "unknown") for m in grouped]; obs = stat(obs_l); rnd = random.Random(seed); strata = {}      # an empty kind is unknown (W07)
    for i, m in enumerate(grouped):
        strata.setdefault((m.get("subset_id", ""), m["hap"]), []).append(i)
    null = []
    for _ in range(draws):
        lab = obs_l[:]
        for idx in strata.values():
            sub = [obs_l[i] for i in idx]; rnd.shuffle(sub)
            for i, x in zip(idx, sub):
                lab[i] = x
        null.append(stat(lab))
    c = sorted(x[0] for x in null); q = lambda p: c[min(len(c) - 1, int(p * len(c)))] if c else "NA"
    p_low = round((1 + sum(1 for x in c if x <= obs[0])) / (draws + 1), 4)
    return [dict(control="NEG- label shuffle within subset tree x haplotype", statistic="group x haplotype rows with copies in more than one cluster locus", observed_called=obs[0], observed_tested=obs[1],
                 null_median_called=q(0.5), null_q025=q(0.025), null_q975=q(0.975), null_median_tested=sorted(x[1] for x in null)[len(null) // 2] if null else "NA",
                 draws=draws, draws_with_called_le_observed=sum(1 for x in c if x <= obs[0]), P_low=p_low, seed=seed,
                 n_grouped_copies=len(grouped), n_strata=len(strata), note="residual groups and groups of unknown kind are set apart (not in called / tested); one family = one test; description, not a claim of absence",
                 P_resolution=round(1 / (draws + 1), 4), reading_PROPOSAL=occupancy_reading(obs[0], obs[1], p_low, draws),
                 statement=occupancy_statement(obs[0], obs[1], q(0.5), q(0.025), q(0.975), p_low, draws))]


OCC_ALPHA = 0.05                        # PROPOSAL: descriptive cut-off of the reading below; the P value and its resolution are always printed beside it


def occupancy_reading(called, tested, p_low, draws):
    """reading of the statement 'no group (not residual) occupies more than one cluster locus of one haplotype' against the
    label shuffle of the SAME run (verifier W14): it differs from the shuffle only when P_low <= OCC_ALPHA."""
    if not tested:
        return "not testable (no group with >= 2 copies in cluster loci)"
    if p_low <= OCC_ALPHA:
        return "fewer rows than the label shuffle (observation differs from the shuffle in the expected direction)"
    return "the observation does not differ from the label shuffle: the statement is not informative for this family"


def occupancy_statement(called, tested, med, lo, hi, p_low, draws):
    """one sentence with called / tested, the shuffle distribution, the permutation P and its resolution"""
    return (f"{called} of {tested} tested group x haplotype rows (groups not residual) have copies in more than one cluster locus; label shuffle: median {med} (2.5-97.5 % {lo}-{hi}); "
            f"permutation P_low = {p_low} ({draws} draws; resolution 1 / {draws + 1} = {round(1 / (draws + 1), 4)}; no P below it can be reported); " + occupancy_reading(called, tested, p_low, draws))


def species_only_tally(rep_rows):
    """tally of the species-only groups under TWO candidate definitions and at two scopes, side by side (verifier W05):
    all candidate types (the lane rule: includes copies without an orthogroup and, at a counterpart locus, pending / not-in-a-tree
    copies of another orthogroup) | same-orthogroup candidates only (the narrower definition). One row per haplotype x group
    class x candidate scope; never sum over candidate_scope. Also: how many 'with unresolved candidate' groups have ONLY copies
    without an orthogroup as candidates."""
    out = []
    for gclass, kinds in GROUP_CLASSES:
        for hap in HAPS:
            rs = [r for r in rep_rows if r["group_kind"] in kinds and r["repertoire_class"] == f"observed_only_{hap}"]
            if not rs and gclass != GROUP_CLASSES[0][0]:
                continue
            for scope, sfx in (("other_haplotype", ""), ("counterpart_loci", "_counterpart_loci")):
                a = lambda col, v: sum(1 for r in rs if r[col] == v)
                ca, cn = "species_only_class" + sfx, "species_only_class_same_OG_candidates_only" + sfx
                out.append(dict(group_class=gclass, observed_only_in=hap, candidate_scope=scope, n_species_only_groups=len(rs),
                                all_candidate_types_with_unresolved_candidate=a(ca, "observed_only_with_unresolved_candidate"), all_candidate_types_no_candidate=a(ca, "observed_only_no_candidate"),
                                all_candidate_types_unknown=a(ca, "unknown"),
                                n_groups_whose_only_candidates_lack_an_orthogroup=sum(1 for r in rs if r["only_candidates_lack_an_orthogroup" + sfx] is True),
                                same_OG_candidates_only_with_unresolved_candidate=a(cn, "observed_only_with_unresolved_candidate"), same_OG_candidates_only_no_candidate=a(cn, "observed_only_no_candidate"),
                                same_OG_candidates_only_unknown=a(cn, "unknown"),
                                note="'no candidate' under all candidate types is nearly excluded by the rule itself: copies without an orthogroup count as candidates and sit at the counterpart loci "
                                     "of the recovered stage; the same-orthogroup columns give the tally without them. Neither reading is supported absence (not tested)"))
    return out


# ------------------------------------------------------------------ O5 shared / observed-only / elsewhere
def _delta_dir(d):
    return "more Mac (d>0)" if d > 0 else "more Gar (d<0)" if d < 0 else "equal (d=0)"


CAND_TYPES = ("cand_ungrouped_same_OG", "cand_residual_or_unknown_kind_group_same_OG", "cand_no_OG", "cand_pending_or_not_in_tree_other_OG")


def candidates(pool, ogs, level, with_tree_type=True):
    """copies of `pool` (member rows of the OTHER haplotype) that could belong to a group whose members carry the orthogroups
    `ogs`: (i) copies without a group in one of these orthogroups; (ii) copies of these orthogroups that sit in a residual
    group or in a group of unknown kind (such a group may hold more than one ancestral gene); (iii) copies with no orthogroup;
    and, at a counterpart locus only (with_tree_type), copies of another orthogroup that are pending or not in a tree.
    At the orthogroup level only (iii, no orthogroup) exists. -> {type: set of copy ids}"""
    out = {t: set() for t in CAND_TYPES}
    for m in pool:
        mo = set(_split(m.get("og")))
        if not mo:
            out["cand_no_OG"].add(m["copy_id"]); continue
        if level != "HOG":
            continue
        if not m.get("hog"):
            if mo & ogs:
                out["cand_ungrouped_same_OG"].add(m["copy_id"])
            elif with_tree_type and m.get("residual_class") in ("pending", "tree_ineligible"):
                out["cand_pending_or_not_in_tree_other_OG"].add(m["copy_id"])
        elif (m.get("hog_kind") or "unknown") in ("residual", "unknown") and mo & ogs:      # an EMPTY kind is read as unknown, as in group_keys (verifier W07, plant P6)
            out["cand_residual_or_unknown_kind_group_same_OG"].add(m["copy_id"])
    return out


SAME_OG_TYPES = CAND_TYPES[:2]          # the narrower candidate definition: same-orthogroup candidates only (ungrouped, or in a residual / unknown-kind group)


def candidate_readings(cand):
    """-> (n all candidate types, n same-orthogroup candidates only, only_candidates_lack_an_orthogroup: True when there are
    candidates and every one of them is a copy without an orthogroup)."""
    allc = set().union(*cand.values()); same = set().union(*[cand[t] for t in SAME_OG_TYPES])
    return len(allc), len(same), bool(allc) and allc == cand["cand_no_OG"]


def shared_edge_class(kinds):
    """class of a 'shared tree group' network edge from the kinds of the groups its two loci share (verifier W06):
    'shared group' (no shared group is residual) | 'shared residual group only' (every shared group is residual: a residual
    group may hold more than one ancestral gene, so the edge is NOT one shared ancestral gene) | 'mixed' |
    'shared group of unknown kind only' (kind not recorded for the run) | '' (nothing shared).
    -> (class, n_residual, n_not_residual, n_unknown_kind); n_not_residual counts hog and singleton groups only."""
    kinds = [k or "unknown" for k in kinds]
    nr = sum(1 for k in kinds if k == "residual"); nu = sum(1 for k in kinds if k == "unknown"); nn = len(kinds) - nr - nu
    cls = "" if not kinds else "shared residual group only" if nr == len(kinds) else "shared group" if nn == len(kinds) else "shared group of unknown kind only" if nu == len(kinds) else "mixed"
    return cls, nr, nn, nu


EDGE_STATE = {"shared group": "descriptive: shared composition never builds a component; no shared group is residual",
              "shared residual group only": "descriptive: shared composition never builds a component; RESTS ONLY ON RESIDUAL GROUPS: a residual group may hold more than one ancestral gene, so this edge is NOT one shared ancestral gene",
              "mixed": "descriptive: shared composition never builds a component; mixed: some of the shared groups are residual (may hold more than one ancestral gene), see n_shared_residual",
              "shared group of unknown kind only": "descriptive: shared composition never builds a component; kind of the shared groups not recorded for this run: never read as one shared ancestral gene",
              "": "descriptive: shared composition never builds a component"}


def locus_group_kinds(members, level):
    """locus id -> {group id: kind} over the member rows (groups only; residual classes are not groups)"""
    out = {}
    for m in members:
        for k, kind in group_keys(m, level):
            if is_group(kind):
                out.setdefault(m["locus"], {})[k] = kind
    return out


def shared_edge(kinds_a, kinds_b):
    """groups shared by two loci ({group: kind} each) -> the marking of a composition edge: shared_groups (residual groups are
    written 'id (residual)'), n_shared, n_shared_residual, n_shared_not_residual, n_shared_unknown_kind, shared_residual_groups,
    edge_class, state."""
    sh = sorted(set(kinds_a) & set(kinds_b)); cls, nr, nn, nu = shared_edge_class([kinds_a[g] for g in sh])
    tag = lambda g: g + (" (residual)" if kinds_a[g] == "residual" else " (kind unknown)" if (kinds_a[g] or "unknown") == "unknown" else "")
    return dict(shared_groups=[tag(g) for g in sh], n_shared=len(sh), n_shared_residual=nr, n_shared_not_residual=nn, n_shared_unknown_kind=nu,
                shared_residual_groups=[g for g in sh if kinds_a[g] == "residual"], edge_class=cls, state=EDGE_STATE[cls])


def shared_private(members, level):
    """one row per (matched component x group) and per (unmatched cluster locus x group). Local classes: shared_local |
    observed_only_Gar | observed_only_Mac | unmatched_locus. The counterpart state of an observed-only group is 'unresolved'
    unless the loci of the other side carry a recorded callable absence. observed_only_class says whether the counterpart loci
    hold a copy that could belong to the group (candidates by type; see `candidates`): observed_only_no_candidate |
    observed_only_with_unresolved_candidate | unknown (no matched counterpart locus). 'elsewhere' says whether the group has a
    member in the other haplotype outside the component (shared_globally_locally_different = potential redistribution)."""
    L = loci_of(members); by = {}; kinds = {}; where = {}; unres = {}; ogs = {}; side = {}
    for m in members:
        unit = L[m["locus"]]["component"] or ("" if L[m["locus"]]["kind"] != "cluster" else "UNMATCHED|" + m["locus"])
        if unit:
            side.setdefault((unit, m["hap"]), {})[m["copy_id"]] = m
        for k, kind in group_keys(m, level):
            if is_group(kind):
                kinds[k] = kind; where.setdefault((k, m["hap"]), {}).setdefault(m["locus"], set()).add(m["copy_id"]); ogs.setdefault(k, set()).update(_split(m.get("og")))
                if unit:
                    by.setdefault((unit, k), {}).setdefault(m["hap"], set()).add(m["copy_id"])
            elif unit:
                unres.setdefault((unit, m["hap"]), set()).add(m["copy_id"])
    unit_loci = {}
    for a in L.values():
        unit = a["component"] or ("" if a["kind"] != "cluster" else "UNMATCHED|" + a["locus"])
        if unit:
            unit_loci.setdefault(unit, []).append(a)
    rows = []
    for (unit, k), d in sorted(by.items()):
        g, mc = len(d.get("Gar", ())), len(d.get("Mac", ())); ls = unit_loci[unit]; matched = not unit.startswith("UNMATCHED|")
        if not matched:
            cls = "unmatched_locus"; other = "Mac" if ls[0]["hap"] == "Gar" else "Gar"; here = ls[0]["hap"]
        elif g and mc:
            cls = "shared_local"; other = here = ""
        else:
            here = "Gar" if g else "Mac"; other = "Mac" if g else "Gar"; cls = f"observed_only_{here}"
        callable_abs = bool(other) and matched and all(a["r5_state"] == "counterpart_absent_callable" for a in ls if a["hap"] == here)
        else_loci = {} if not other else {lid: len(ids) for lid, ids in where.get((k, other), {}).items() if (L[lid]["component"] or "UNMATCHED|" + lid) != unit}
        cand = candidates(side.get((unit, other), {}).values(), ogs[k] if level == "HOG" else set(), level) if other and matched else {t: set() for t in CAND_TYPES}
        ncand = len(set().union(*cand.values()))
        oclass = "" if cls == "shared_local" else "unknown" if not matched else ("observed_only_with_unresolved_candidate" if ncand else "observed_only_no_candidate")
        rows.append(dict(level=level, unit=unit, unit_kind="matched_component" if matched else "unmatched_cluster_locus",
                         loci_Gar=sorted(a["locus"] for a in ls if a["hap"] == "Gar"), loci_Mac=sorted(a["locus"] for a in ls if a["hap"] == "Mac"),
                         group=k, group_kind=kinds[k], may_contain_more_than_one_ancestral_gene=may(kinds[k]), n_Gar=g, n_Mac=mc,
                         delta_Mac_minus_Gar=(mc - g) if matched else "", delta_Gar_minus_Mac=(g - mc) if matched else "", delta_direction=_delta_dir(mc - g) if matched else "not compared (no matched counterpart locus)",
                         local_class=cls, dosage="" if cls != "shared_local" else ("equal" if g == mc else "unequal"),
                         counterpart_state="" if cls == "shared_local" else ("callable_absent" if callable_abs else "unresolved"),
                         counterpart_state_reason="" if cls == "shared_local" or callable_abs else NO_ABSENCE,
                         observed_only_class=oclass, n_candidates_at_counterpart_loci=ncand if other and matched else "",
                         **{t: (len(cand[t]) if other and matched else "") for t in CAND_TYPES},
                         n_unresolved_copies_other_side=len(unres.get((unit, other), ())) if other and matched else "",
                         n_unresolved_copies_Gar=len(unres.get((unit, "Gar"), ())), n_unresolved_copies_Mac=len(unres.get((unit, "Mac"), ())),
                         elsewhere="" if cls == "shared_local" else ("shared_globally_locally_different" if else_loci else "not_observed_elsewhere_in_the_other_haplotype"),
                         elsewhere_loci=";".join(f"{lid}={n}" for lid, n in sorted(else_loci.items())), copy_ids_Gar=sorted(d.get("Gar", ())), copy_ids_Mac=sorted(d.get("Mac", ()))))
    return rows


def repertoire(members, level):
    """one row per group over the whole view: both_haps | observed_only_Gar | observed_only_Mac. 'supported_absent' is never
    written (no genome-wide recovery + callability record exists: 'not tested').
    For a group seen in ONE haplotype, three explicit classes, at two scopes (one column each):
      species_only_class                  (scope = counterpart loci AND the rest of the other haplotype; the default of the tallies)
      species_only_class_counterpart_loci (scope = the loci of the other haplotype in the matched components of the group's loci)
      observed_only_no_candidate | observed_only_with_unresolved_candidate | unknown (no copy of the group lies in a matched
      component: no counterpart locus to inspect).
    Candidates by type and scope are counted in the cand_* columns (see `candidates`); pending / not-in-a-tree copies of ANOTHER
    orthogroup count only at a counterpart locus. state_other_hap_rule_before_fix = the rule of the first round (ungrouped
    copies of the same orthogroup only), kept for the old-vs-new comparison."""
    L = loci_of(members); by = {}; kinds = {}; og_of = {}; unres_og = {h: {} for h in HAPS}; unres_all = {h: set() for h in HAPS}; loc = {}; disp = {}
    uniq = {h: {} for h in HAPS}; comp_of = {}; in_comp = {}
    for m in members:
        uniq[m["hap"]].setdefault(m["copy_id"], m)
        cm = L[m["locus"]]["component"]
        if cm:
            in_comp.setdefault((cm, m["hap"]), {})[m["copy_id"]] = m
        for k, kind in group_keys(m, level):
            if is_group(kind):
                by.setdefault(k, {}).setdefault(m["hap"], set()).add(m["copy_id"]); kinds[k] = kind
                og_of.setdefault(k, set()).update(_split(m.get("og")))
                if cm:
                    comp_of.setdefault(k, set()).add(cm)
                (loc if m["locus_kind"] == "cluster" else disp).setdefault((k, m["hap"]), set()).add(m["locus"] if m["locus_kind"] == "cluster" else m["copy_id"])
            else:
                unres_all[m["hap"]].add(m["copy_id"])
                for og in _split(m.get("og")):
                    unres_og[m["hap"]].setdefault(og, set()).add(m["copy_id"])
    rows = []
    for k in sorted(by):
        g, mc = len(by[k].get("Gar", ())), len(by[k].get("Mac", ()))
        cls = "both_haps" if g and mc else "observed_only_Gar" if g else "observed_only_Mac"
        other = "" if cls == "both_haps" else ("Mac" if g else "Gar")
        r = dict(level=level, group=k, group_kind=kinds[k], may_contain_more_than_one_ancestral_gene=may(kinds[k]), original_orthogroups=sorted(og_of[k]),
                 n_Gar=g, n_Mac=mc, delta_Mac_minus_Gar=mc - g, delta_Gar_minus_Mac=g - mc, delta_direction=_delta_dir(mc - g), repertoire_class=cls, dosage="" if other else ("equal" if g == mc else "unequal"))
        if other:
            ogs = og_of[k] if level == "HOG" else set(); cp = {}
            for cm in comp_of.get(k, ()):
                cp.update(in_comp.get((cm, other), {}))
            rest = [m for c, m in uniq[other].items() if c not in cp]
            a = candidates(cp.values(), ogs, level, True); b = candidates(rest, ogs, level, False)
            na, nb = len(set().union(*a.values())), len(set().union(*b.values())); has_cp = bool(comp_of.get(k))
            old = set().union(*[unres_og[other].get(og, set()) for og in og_of[k]]) if level == "HOG" else unres_all[other]
            r.update(species_only_class="unknown" if not has_cp else ("observed_only_with_unresolved_candidate" if na + nb else "observed_only_no_candidate"),
                     species_only_class_counterpart_loci="unknown" if not has_cp else ("observed_only_with_unresolved_candidate" if na else "observed_only_no_candidate"),
                     n_counterpart_loci=len({m["locus"] for m in cp.values()}), n_candidates_at_counterpart_loci=na, n_candidates_elsewhere_in_other_hap=nb,
                     **{t + "_at_counterpart_loci": len(a[t]) for t in CAND_TYPES}, **{t + "_elsewhere": len(b[t]) for t in CAND_TYPES[:3]},
                     state_other_hap_rule_before_fix="unknown" if old else "observed_only", supported_absent="not tested")
            # fix round 2 (verifier W05): the class under the NARROWER candidate definition (same-orthogroup candidates only), and whether the
            # only candidates are copies without an orthogroup (such copies sit at nearly every counterpart of the recovered stage)
            _, sa, only_a = candidate_readings(a); _, sab, only_ab = candidate_readings({t: a[t] | b[t] for t in CAND_TYPES})
            cls3 = lambda n: "unknown" if not has_cp else ("observed_only_with_unresolved_candidate" if n else "observed_only_no_candidate")
            r.update(species_only_class_same_OG_candidates_only=cls3(sab), species_only_class_same_OG_candidates_only_counterpart_loci=cls3(sa),
                     only_candidates_lack_an_orthogroup=only_ab if has_cp else "", only_candidates_lack_an_orthogroup_counterpart_loci=only_a if has_cp else "",
                     n_same_OG_candidates_at_counterpart_loci=sa, n_same_OG_candidates_in_other_hap=sab)
        else:
            r.update(species_only_class="", species_only_class_counterpart_loci="", n_counterpart_loci="", n_candidates_at_counterpart_loci="", n_candidates_elsewhere_in_other_hap="",
                     **{t + "_at_counterpart_loci": "" for t in CAND_TYPES}, **{t + "_elsewhere": "" for t in CAND_TYPES[:3]}, state_other_hap_rule_before_fix="", supported_absent="",
                     species_only_class_same_OG_candidates_only="", species_only_class_same_OG_candidates_only_counterpart_loci="", only_candidates_lack_an_orthogroup="",
                     only_candidates_lack_an_orthogroup_counterpart_loci="", n_same_OG_candidates_at_counterpart_loci="", n_same_OG_candidates_in_other_hap="")
        r.update(n_cluster_loci_Gar=len(loc.get((k, "Gar"), ())), n_cluster_loci_Mac=len(loc.get((k, "Mac"), ())), n_dispersed_Gar=len(disp.get((k, "Gar"), ())), n_dispersed_Mac=len(disp.get((k, "Mac"), ())),
                 copy_ids_Gar=sorted(by[k].get("Gar", ())), copy_ids_Mac=sorted(by[k].get("Mac", ())))
        rows.append(r)
    return rows


SPECIES_ONLY_CLASSES = ("observed_only_no_candidate", "observed_only_with_unresolved_candidate", "unknown")


def group_tally(rep_rows, members, level, scope="other_haplotype"):
    """plot-ready tally for the upgraded Fig. 3B / 3D: shared groups (equal / more Gar / more Mac), species-only groups in the
    three explicit classes, and copies without a group, kept apart; residual groups and groups of unknown kind are classes of
    their own. scope = 'other_haplotype' (candidates anywhere in the other haplotype) | 'counterpart_loci'.
    n_groups is blank (never 0) in the rows that count copies."""
    col = "species_only_class" if scope == "other_haplotype" else "species_only_class_counterpart_loci"; out = []
    for gclass, kinds in GROUP_CLASSES:
        rs = [r for r in rep_rows if r["group_kind"] in kinds]
        if not rs and gclass != GROUP_CLASSES[0][0]:
            continue
        def line(cat, sel, note=""):
            x = [r for r in rs if sel(r)]
            out.append(dict(level=level, candidate_scope=scope, group_class=gclass, category=cat, n_groups=len(x), n_copies_Gar=sum(r["n_Gar"] for r in x), n_copies_Mac=sum(r["n_Mac"] for r in x), note=note))
        line("shared: equal copy number", lambda r: r["repertoire_class"] == "both_haps" and r["n_Gar"] == r["n_Mac"])
        line("shared: more Gar copies", lambda r: r["repertoire_class"] == "both_haps" and r["n_Gar"] > r["n_Mac"])
        line("shared: more Mac copies", lambda r: r["repertoire_class"] == "both_haps" and r["n_Gar"] < r["n_Mac"])
        for hap in HAPS:
            for sc in SPECIES_ONLY_CLASSES:
                line(f"species-only: observed only in {hap}: {sc}", lambda r, hap=hap, sc=sc: r["repertoire_class"] == f"observed_only_{hap}" and r[col] == sc,
                     {"observed_only_no_candidate": "observed only; no copy that could belong to it in the scope; not supported absence", "observed_only_with_unresolved_candidate": "the scope holds copies that could belong to it",
                      "unknown": "no matched counterpart locus to inspect"}[sc])
    un = {}
    for m in members:
        for k, kind in group_keys(m, level):
            if not is_group(kind):
                un.setdefault(k, {h: set() for h in HAPS})[m["hap"]].add(m["copy_id"])
    for k in sorted(un):
        out.append(dict(level=level, candidate_scope=scope, group_class="copies without a group", category=f"unresolved: {k}", n_groups="", n_copies_Gar=len(un[k]["Gar"]), n_copies_Mac=len(un[k]["Mac"]),
                        note="copies, not groups (n_groups not applicable: blank); never read as absence of a group"))
    return out


# ------------------------------------------------------------------ O6 T = M + U + D + R
def bucket(m):
    """M: copy in a cluster locus of a matched component; U: cluster locus with a RECORDED callable absent counterpart;
    D: copy outside every defined cluster (below_minimum + single), whatever its positional relations; R: cluster locus with
    unresolved correspondence. The group of the copy plays no part."""
    if m["locus_kind"] != "cluster":
        return "D"
    s = m.get("r5_state", "unresolved")
    return "M" if s == "matched" else "U" if s == "counterpart_absent_callable" else "R"


def tmudr(members, level, largest=None):
    """one row per group (and per residual class, and one 'ALL' row = the family universe of the view) with Gar and Mac
    counts, O = U + D + R, deltas Mac - Gar and the sum checks. largest = {hap: locus id of the largest cluster locus} for the
    two historical columns (M restricted to the largest loci when they share a component; when the largest locus is matched at all)."""
    L = loci_of(members); cnt = {}; kinds = {"ALL (family universe of the view)": "family"}; seen = {}
    lg = largest or {}
    l2l = bool(lg.get("Gar") and lg.get("Mac") and L.get(lg["Gar"], {}).get("component") and L[lg["Gar"]]["component"] == L.get(lg["Mac"], {}).get("component"))
    for m in members:
        b = bucket(m)
        for k, kind in [("ALL (family universe of the view)", "family")] + group_keys(m, level):
            if (k, m["copy_id"]) in seen:
                if seen[(k, m["copy_id"])] != b:
                    raise ValueError(f"copy {m['copy_id']} falls in two buckets of one partition ({k})")
                continue
            seen[(k, m["copy_id"])] = b; kinds[k] = kind
            c = cnt.setdefault((k, m["hap"]), dict(M=0, U=0, D=0, R=0, Dpos=0, L2L=0, L2A=0, Rrel=0))
            if b == "R" and m.get("cluster_relation_to_below_minimum_locus"):
                c["Rrel"] += 1
            c[b] += 1
            if b == "D" and (L[m["locus"]]["component"] or m.get("dispersed_relation")):
                c["Dpos"] += 1
            if b == "M" and m["locus"] == lg.get(m["hap"]):
                c["L2A"] += 1; c["L2L"] += int(l2l)
    rows = []
    for k in sorted(kinds, key=lambda x: (kinds[x] != "family", not is_group(kinds[x]), x)):
        d = {h: cnt.get((k, h), dict(M=0, U=0, D=0, R=0, Dpos=0, L2L=0, L2A=0, Rrel=0)) for h in HAPS}
        r = dict(level=level, group=k, group_kind=kinds[k], may_contain_more_than_one_ancestral_gene=may(kinds[k]))
        for h in HAPS:
            c = d[h]; T = c["M"] + c["U"] + c["D"] + c["R"]
            r.update({f"{h}_T": T, f"{h}_M": c["M"], f"{h}_U": c["U"], f"{h}_D": c["D"], f"{h}_R": c["R"], f"{h}_O": c["U"] + c["D"] + c["R"],
                      f"{h}_M_convention_V2a_PROPOSAL": c["M"] + c["Rrel"], f"{h}_R_convention_V2a_PROPOSAL": c["R"] - c["Rrel"],
                      f"{h}_R_copies_whose_only_relation_goes_to_a_below_minimum_locus": c["Rrel"], f"{h}_D_with_positional_counterpart_locus": c["Dpos"], f"{h}_M_largest_to_anywhere": c["L2A"], f"{h}_M_largest_to_largest": c["L2L"]})
        for b in ("T", "M", "U", "D", "R", "O"):
            r["d" + b] = r[f"Mac_{b}"] - r[f"Gar_{b}"]
        for b in ("T", "M", "U", "D", "R", "O"):                 # the convention of the headers (Gar minus Mac), beside the first-round columns
            r[f"d{b}_Gar_minus_Mac"] = r[f"Gar_{b}"] - r[f"Mac_{b}"]
        r["sign_of_dT_dM_dU_dD_dR_dO"] = "Mac minus Gar (first-round columns); the columns d*_Gar_minus_Mac carry the convention of the headers"
        r["delta_direction"] = _delta_dir(r["dT"])
        r["check_T"] = "ok" if all(r[f"{h}_T"] == r[f"{h}_M"] + r[f"{h}_U"] + r[f"{h}_D"] + r[f"{h}_R"] and r[f"{h}_O"] == r[f"{h}_T"] - r[f"{h}_M"] for h in HAPS) else "FAIL"
        r["check_dT"] = "ok" if r["dT"] == r["dM"] + r["dU"] + r["dD"] + r["dR"] and r["dO"] == r["dU"] + r["dD"] + r["dR"] else "FAIL"
        r["U_note"] = NO_ABSENCE if r["Gar_U"] + r["Mac_U"] == 0 else "U from recorded callable absence"
        rows.append(r)
    return rows


# ------------------------------------------------------------------ O8 same position, different group
def discordance(members, copies, provenance=None):
    """Flag table (no merge, no verdict). (a) copy_level: a copy whose GENESPACE pangene partner sits in ANOTHER group
    (column microsynteny_vs_group of the B4 table), with the loci and component of both copies in this view;
    (b) component_level: a matched component where a group is observed only on the Gar side and another group only on the Mac
    side (every such pair of groups; position inside the component is not resolved at this grain)."""
    L = loci_of(members); mem = {}
    for m in members:
        mem.setdefault(m["copy_id"], m)
    cp = {c["copy_id"]: c for c in copies}; prov = provenance or {}
    def side(cid):
        c = cp.get(cid, {}); m = mem.get(cid)
        return dict(copy=cid, group=c.get("hog", ""), kind=c.get("hog_kind", ""), og=c.get("og", ""), stab=c.get("hog_stability", ""),
                    locus=m["locus"] if m else "not in this view", lkind=m["locus_kind"] if m else "", comp=L[m["locus"]]["component"] if m else "",
                    node=prov.get(c.get("hog", ""), ""), state=c.get("assignment_state", ""))
    rows = []; seen = set()
    for c in copies:
        if c.get("microsynteny_vs_group") != "partner in another group" or not c.get("hog"):
            continue
        for pid in _split(c.get("pangene_partners")):
            b = cp.get(pid)
            if not b or not b.get("hog") or b["hog"] == c["hog"]:
                continue
            x, y = (c["copy_id"], pid) if c["hap"] == "Gar" else (pid, c["copy_id"])
            if (x, y) in seen:
                continue
            seen.add((x, y)); A, B = side(x), side(y)
            rows.append(dict(flag="copy_level_pangene_partner_in_another_group", component=A["comp"] if A["comp"] and A["comp"] == B["comp"] else "",
                             same_component="yes" if A["comp"] and A["comp"] == B["comp"] else "no" if (A["comp"] or B["comp"]) else "neither locus in a component",
                             locus_a=A["locus"], locus_kind_a=A["lkind"], locus_b=B["locus"], locus_kind_b=B["lkind"], copy_a=x, group_a=A["group"], group_kind_a=A["kind"],
                             copy_b=y, group_b=B["group"], group_kind_b=B["kind"], OG_a=A["og"], OG_b=B["og"], same_OG="yes" if A["og"] and A["og"] == B["og"] else "no",
                             provenance_node_a=A["node"], provenance_node_b=B["node"], stability_a=A["stab"], stability_b=B["stab"],
                             residual_flag="yes" if "residual" in (A["kind"], B["kind"]) else "unknown" if "unknown" in (A["kind"], B["kind"]) else "no",
                             n_Gar_group_a_in_component="", n_Mac_group_b_in_component="", status="flag only: not merged, separation not accepted"))
    sp = [r for r in shared_private(members, "HOG") if r["unit_kind"] == "matched_component" and r["local_class"].startswith("observed_only")]
    byc = {}
    for r in sp:
        byc.setdefault(r["unit"], {}).setdefault(r["local_class"], []).append(r)
    ogs = {}
    for c in copies:
        if c.get("hog"):
            ogs.setdefault(c["hog"], set()).update(_split(c.get("og")))
    for unit in sorted(byc):
        for a in byc[unit].get("observed_only_Gar", []):
            for b in byc[unit].get("observed_only_Mac", []):
                oa, ob = ogs.get(a["group"], set()), ogs.get(b["group"], set())
                rows.append(dict(flag="component_level_group_only_Gar_and_other_group_only_Mac", component=unit, same_component="yes",
                                 locus_a=";".join(a["loci_Gar"]), locus_kind_a="", locus_b=";".join(b["loci_Mac"]), locus_kind_b="",
                                 copy_a=";".join(a["copy_ids_Gar"]), group_a=a["group"], group_kind_a=a["group_kind"], copy_b=";".join(b["copy_ids_Mac"]),
                                 group_b=b["group"], group_kind_b=b["group_kind"], OG_a=";".join(sorted(oa)), OG_b=";".join(sorted(ob)),
                                 same_OG="yes" if oa & ob else "no", provenance_node_a=prov.get(a["group"], ""), provenance_node_b=prov.get(b["group"], ""),
                                 stability_a="", stability_b="", residual_flag="yes" if "residual" in (a["group_kind"], b["group_kind"]) else "unknown" if "unknown" in (a["group_kind"], b["group_kind"]) else "no",
                                 n_Gar_group_a_in_component=a["n_Gar"], n_Mac_group_b_in_component=b["n_Mac"], status="flag only: not merged, separation not accepted"))
    return rows


def discordant_locus_pairs(disc_rows):
    """distinct (locus_a, locus_b) pairs of the flag table with the number of flagged group pairs of each flag type"""
    out = {}
    for r in disc_rows:
        if r["same_component"] != "yes":
            continue
        k = (r["component"], r["locus_a"], r["locus_b"])
        a = out.setdefault(k, dict(component=k[0], locus_a=k[1], locus_b=k[2], n_copy_level_flags=0, n_component_level_group_pairs=0, n_with_same_OG=0, n_with_residual_group=0))
        a["n_copy_level_flags" if r["flag"].startswith("copy_level") else "n_component_level_group_pairs"] += 1
        a["n_with_same_OG"] += r["same_OG"] == "yes"; a["n_with_residual_group"] += r["residual_flag"] == "yes"
    return [out[k] for k in sorted(out)]


# ------------------------------------------------------------------ NEG- control of the composition (exploratory)
def neg_label_shuffle(members, level="HOG", draws=100, seed=20261201):
    """NEG- (exploratory): the group labels of the grouped copies are shuffled across copies within the family (both
    haplotypes together), loci unchanged. Statistics per draw: mean number of distinct groups per cluster locus, and mean
    over groups of the fraction of the group in its largest cluster locus. -> rows observed + NEG- distribution."""
    grouped = [m for m in members if is_group(group_keys(m, level)[0][1])]
    def stats(labels):
        per_l = {}; per_g = {}
        for m, k in zip(grouped, labels):
            if m["locus_kind"] == "cluster":
                per_l.setdefault(m["locus"], set()).add(k)
            per_g.setdefault(k, {}).setdefault(m["locus"] if m["locus_kind"] == "cluster" else None, 0)
            per_g[k][m["locus"] if m["locus_kind"] == "cluster" else None] += 1
        a = sum(len(v) for v in per_l.values()) / len(per_l) if per_l else float("nan")
        fr = [max([n for l, n in d.items() if l is not None] or [0]) / sum(d.values()) for d in per_g.values()]
        return a, sum(fr) / len(fr) if fr else float("nan")
    obs_labels = [group_keys(m, level)[0][0] for m in grouped]; obs = stats(obs_labels); rnd = random.Random(seed); neg = []
    for _ in range(draws):
        lab = obs_labels[:]; rnd.shuffle(lab); neg.append(stats(lab))
    rows = []
    for i, name in enumerate(("mean_distinct_groups_per_cluster_locus", "mean_fraction_of_a_group_in_its_largest_cluster_locus")):
        d = dispersion([x[i] for x in neg]) if neg else {}
        rows.append(dict(statistic=name, level=level, observed=obs[i], **{"NEG-_" + k: v for k, v in d.items()}, draws=draws, seed=seed, n_grouped_copies=len(grouped),
                         note="NEG- = group labels shuffled across copies within the family; exploratory description, no P value"))
    return rows

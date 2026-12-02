"""Planted known-answer checks (fix round 2, verifier W10): small member sets built here, with the answer written by hand, run
through the SAME functions as the family data. They are external to the family data: a wrong rule fails them whatever the
record holds. They enter every ACCEPTANCE table with check_kind 'external known answer' and the note 'planted fixture'.
Pure: no file, no graph.

    from hogweave import selfcheck; selfcheck.planted_checks() -> [dict(check, expected, observed, ok, note)]
"""
from . import core as C, gfc09 as G9

_N = [0]
NOTE = "planted fixture: independent of the family data (the same rows appear in the table of every family; count them once)"


def _m(hap, locus, hog="", kind="cluster", comp="", og="OG1", hog_kind=None, residual="", **kw):
    """one member row; hog_kind=None -> 'hog' for a grouped copy; hog_kind='' plants a group with an EMPTY kind"""
    _N[0] += 1
    d = dict(copy_id=f"{hap}:planted{_N[0]}", hap=hap, chrom=f"{hap}_chrP", start=_N[0] * 1000, end=_N[0] * 1000 + 500, strand="+", locus=locus, locus_kind=kind,
             component=comp, r5_state="matched" if comp else "unresolved", og=og, og_revised=og, hog=hog, hog_kind=("hog" if hog else "") if hog_kind is None else hog_kind,
             hog_parent="", residual_class="" if hog else (residual or ("unassigned_OG" if not og else "pending")), integrity="unknown", annotated=True, copy_class="annotated protein-coding")
    d.update(kw)
    return d


# ------------------------------------------------------------------ species-only classes (H6; plants P1-P9 of the second verifier)
def species_only_plants():
    """-> {plant: (member rows, expected (class at the other-haplotype scope, class at the counterpart loci, class under the
    same-orthogroup definition at the counterpart loci, only_candidates_lack_an_orthogroup at the counterpart loci))}.
    The group under test is H1 (two Gar copies of OG1 in cluster A, matched to Mac cluster A')."""
    base = lambda: [_m("Gar", "A", "H1", comp="CM"), _m("Gar", "A", "H1", comp="CM")]
    W, N0, UNK = "observed_only_with_unresolved_candidate", "observed_only_no_candidate", "unknown"
    return {
        "P1 other hog group of another orthogroup": (base() + [_m("Mac", "A'", "H9", comp="CM", og="OG2")], (N0, N0, N0, False)),
        "P2 same-orthogroup copy in a residual group": (base() + [_m("Mac", "A'", "R1", comp="CM", hog_kind="residual")], (W, W, W, False)),
        "P3 ungrouped same-orthogroup copy": (base() + [_m("Mac", "A'", "", comp="CM", residual="pending")], (W, W, W, False)),
        "P4 copy without an orthogroup": (base() + [_m("Mac", "A'", "", comp="CM", og="")], (W, W, N0, True)),
        "P5 same-orthogroup copy in ANOTHER hog group": (base() + [_m("Mac", "A'", "H9", comp="CM")], (N0, N0, N0, False)),
        "P6 same-orthogroup copy in a group with an EMPTY kind": (base() + [_m("Mac", "A'", "X1", comp="CM", hog_kind="")], (W, W, W, False)),
        "P7 copy with two orthogroups, one of them shared": (base() + [_m("Mac", "A'", "", comp="CM", og="OG7;OG1", residual="pending")], (W, W, W, False)),
        "P8 residual same-orthogroup copy elsewhere only": (base() + [_m("Mac", "A'", "H9", comp="CM", og="OG2"), _m("Mac", "far", "R1", kind="single", hog_kind="residual")], (W, N0, N0, False)),
        "P9 group only in a dispersed locus": ([_m("Gar", "d1", "H1", kind="single"), _m("Mac", "A'", "", comp="CM", og="")], (UNK, UNK, UNK, "")),
    }


def check_species_only():
    exp, obs = {}, {}
    for name, (ms, want) in species_only_plants().items():
        r = {x["group"]: x for x in C.repertoire(ms, "HOG")}["H1"]
        exp[name[:2]] = want
        obs[name[:2]] = (r["species_only_class"], r["species_only_class_counterpart_loci"], r["species_only_class_same_OG_candidates_only_counterpart_loci"], r["only_candidates_lack_an_orthogroup_counterpart_loci"])
    bad = sorted(k for k in exp if exp[k] != obs[k])
    return dict(check="PLANTED species-only classes: 9 planted counterparts (P1-P9; H6 rule, both scopes, both candidate definitions)", expected="9 of 9 plants in the planted class",
                observed=f"{len(exp) - len(bad)} of {len(exp)}" + (f"; wrong: {', '.join(f'{k} got {obs[k]} want {exp[k]}' for k in bad)}" if bad else ""), ok=not bad, note=NOTE)


# ------------------------------------------------------------------ network edge classes (W06)
def network_plant():
    """four planted pairs of loci: A-A' share one hog group; B-B' share one residual group only; C-C' share a hog group and a
    residual group; D-D' share no group. -> (member rows, {(locus_a, locus_b): (class, n_shared, n_residual, n_not_residual)})"""
    ms = ([_m("Gar", "A", "H1"), _m("Mac", "A'", "H1"), _m("Gar", "A", "S1", hog_kind="singleton")] +
          [_m("Gar", "B", "R1", hog_kind="residual"), _m("Gar", "B", "R1", hog_kind="residual"), _m("Mac", "B'", "R1", hog_kind="residual"), _m("Mac", "B'", "", og="")] +
          [_m("Gar", "C", "H2"), _m("Gar", "C", "R2", hog_kind="residual"), _m("Mac", "C'", "H2"), _m("Mac", "C'", "R2", hog_kind="residual")] +
          [_m("Gar", "D", "H3"), _m("Mac", "D'", "H4")])
    return ms, {("A", "A'"): ("shared group", 1, 0, 1), ("B", "B'"): ("shared residual group only", 1, 1, 0), ("C", "C'"): ("mixed", 2, 1, 1), ("D", "D'"): ("", 0, 0, 0)}


def check_network():
    ms, want = network_plant(); gk = C.locus_group_kinds(ms, "HOG"); obs = {}
    for (a, b) in want:
        e = C.shared_edge(gk.get(a, {}), gk.get(b, {})); obs[(a, b)] = (e["edge_class"], e["n_shared"], e["n_shared_residual"], e["n_shared_not_residual"])
    bad = [k for k in want if want[k] != obs[k]]
    return dict(check="PLANTED network: class of four planted 'shared tree group' edges (shared group / shared residual group only / mixed / nothing shared)",
                expected="; ".join(f"{a}-{b}: {v[0] or 'no edge'}" for (a, b), v in want.items()), observed="; ".join(f"{a}-{b}: {v[0] or 'no edge'} (n {v[1]}, residual {v[2]})" for (a, b), v in obs.items()),
                ok=not bad, note=NOTE)


# ------------------------------------------------------------------ GFC-09 and T = M + U + D + R
GFC09_STATES = ("intact", "disrupted", "pseudogene_record")


def gfc09_plant():
    """Gar: 7 copies in one matched cluster (5 intact, 1 disrupted, 1 pseudogene record outside T) + 1 dispersed; Mac: 3 copies in
    two matched clusters of the same component, 3 in a cluster without counterpart (R), 2 dispersed.
    Answer by hand: Gar T 7 = M 6 + U 0 + D 1 + R 0; Mac T 8 = M 3 + U 0 + D 2 + R 3; Gar minus Mac: dT -1, dM +3, dO -4."""
    f = lambda hap, locus, state, **kw: dict(_m(hap, locus, "H1", **kw), st=state)
    return ([f("Gar", "A", "intact", comp="CM") for _ in range(5)] + [f("Gar", "A", "disrupted", comp="CM")] + [f("Gar", "A", "pseudogene_record", comp="CM")] +
            [f("Mac", "A1", "intact", comp="CM") for _ in range(2)] + [f("Mac", "A2", "intact", comp="CM")] +
            [f("Gar", "d1", "intact", kind="single")] + [f("Mac", "R1", "intact") for _ in range(3)] + [f("Mac", "d2", "disrupted", kind="below_minimum"), f("Mac", "d2", "intact", kind="below_minimum")])


def check_gfc09():
    r = G9.add_flags(G9.decompose(gfc09_plant(), lambda x: [("FAM", "family")], lambda x: x["st"], lambda s: s != "pseudogene_record", GFC09_STATES, "planted", "R1", "FAM"))[0]
    keys = ("Gar_T", "Gar_M", "Gar_U", "Gar_D", "Gar_R", "Mac_T", "Mac_M", "Mac_U", "Mac_D", "Mac_R", "dT", "dM", "dO")
    want = dict(zip(keys, (7, 6, 0, 1, 0, 8, 3, 0, 2, 3, -1, 3, -4))); got = {k: r[k] for k in keys}
    wf = "opposing_differences_inside_and_outside;similar_totals_different_spatial_distribution"
    return dict(check="PLANTED GFC-09: decomposition and pattern flags of a planted family (answer written by hand; Gar minus Mac)", expected=f"{want}; flags {wf}",
                observed=f"{got}; flags {r['pattern_flags_PROPOSAL']}", ok=got == want and r["pattern_flags_PROPOSAL"] == wf, note=NOTE)


def check_tmudr():
    """T, M, D, R counted by hand on a planted family, against core.tmudr (the O6 sum check holds by construction; this one does not)"""
    ms = ([_m("Gar", "A", "H1", comp="CM") for _ in range(4)] + [_m("Gar", "B", "H2") for _ in range(2)] + [_m("Gar", f"s{i}", "", kind="single", og="") for i in range(3)] +
          [_m("Mac", "A'", "H1", comp="CM") for _ in range(5)] + [_m("Mac", "b", "H2", kind="below_minimum") for _ in range(2)])
    a = C.tmudr(ms, "HOG")[0]; keys = ("Gar_T", "Gar_M", "Gar_U", "Gar_D", "Gar_R", "Mac_T", "Mac_M", "Mac_U", "Mac_D", "Mac_R", "dT_Gar_minus_Mac", "dT")
    want = dict(zip(keys, (9, 4, 0, 3, 2, 7, 5, 0, 2, 0, 2, -2))); got = {k: a[k] for k in keys}
    return dict(check="PLANTED T = M + U + D + R: counts of a planted family written by hand (both sign columns)", expected=str(want), observed=str(got), ok=got == want, note=NOTE)


def planted_checks():
    return [check_tmudr(), check_gfc09(), check_species_only(), check_network()]

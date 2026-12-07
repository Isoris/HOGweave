"""GFC-09: spatial decomposition of gene-family copy numbers (author input of 2026-12-01, section O; resolutions of section P).
Pure functions on member rows (see hogweave.core): no file, no graph.

  T = M + U + D + R, each copy once per defined unit.
    M  copy inside a cluster that belongs to a matched component (any cluster, not only the largest; 1 : 1, 1 : n, n : m)
    U  copy inside a cluster with a RECORDED callable absent counterpart (no such record exists today: U = 0, reason stated)
    D  copy outside every defined cluster (single or below the cluster minimum), whatever its positional relations
    R  copy inside a cluster whose correspondence is unresolved (ambiguous or insufficient positional evidence)
  O = T - M;  f_clustered = (M + U + R) / T (R is by definition inside clusters);  f_matched = M / T
  delta = Gar minus Mac (coordinator instruction for the GFC-09 tables; the O6 tables of the first round keep Mac minus Gar:
  the sign convention is a column of every table).  delta T = delta M + delta U + delta D + delta R.
Nothing here is an inference of gain or loss: no outgroup evidence is used.
"""
from .core import HAPS, NO_ABSENCE, bucket, loci_of
from .tables import dispersion

BUCKETS = ("M", "U", "D", "R")
DELTA = "Gar minus Mac (d > 0 = more Gar copies; d < 0 = more Mac copies); raw counts kept; no gain or loss implied"
# PROPOSAL parameters of the descriptive pattern flags (each flag carries the numbers behind it; a sweep is written beside)
FLAG_PARAMS = dict(min_abs=3, frac=2 / 3, similar_frac=0.05, df_min=0.10, min_T=5)
FLAG_NAMES = ("difference_predominantly_within_matched_clusters", "difference_predominantly_outside_matched_clusters", "opposing_differences_inside_and_outside",
              "similar_totals_different_spatial_distribution")
FLAG_RULES = {
    "difference_predominantly_within_matched_clusters": "|dT| >= min_abs AND |dM| / (|dM| + |dO|) >= frac AND dM has the sign of dT",
    "difference_predominantly_outside_matched_clusters": "|dT| >= min_abs AND |dO| / (|dM| + |dO|) >= frac AND dO has the sign of dT (dO = dU + dD + dR)",
    "opposing_differences_inside_and_outside": "dM and dO of opposite sign AND min(|dM|, |dO|) >= min_abs",
    "similar_totals_different_spatial_distribution": "|dT| <= max(1, similar_frac x mean T) AND |f_matched Gar - f_matched Mac| >= df_min AND T >= min_T in both haplotypes",
}


def _sign(x):
    return (x > 0) - (x < 0)


def _ratio(a, b):
    return round(a / b, 4) if b else "NA"


def decompose(members, units_of, state_of, counted, states, universe, level, family, extra=None):
    """members: one row per (unit, copy) at most (a copy listed twice in one unit must fall in one bucket: checked).
    units_of(m) -> [(unit id, unit kind)]; state_of(m) -> the catalogue's own state of the copy; counted(state) -> is the state
    counted in T; states = ordered list of the state values of this universe (columns <hap>_<bucket>_<state>).
    -> one row per unit: Gar / Mac T M U D R O, fractions, per bucket x state counts, records outside T, deltas, checks."""
    cnt = {}; kinds = {}; seen = {}; declared = set(states)
    for m in members:
        b = bucket(m); st = state_of(m)
        if st not in declared:                                   # verifier W11 (latent): such a copy would drop out of T silently
            raise ValueError(f"copy {m['copy_id']} has state {st!r}, which is not one of the declared states {tuple(states)}: it would drop out of T; declare the state or map the copy")
        for u, kind in units_of(m):
            if (u, m["copy_id"]) in seen:
                if seen[(u, m["copy_id"])] != b:
                    raise ValueError(f"copy {m['copy_id']} falls in two categories of one unit ({u})")
                continue
            seen[(u, m["copy_id"])] = b; kinds[u] = kind
            c = cnt.setdefault((u, m["hap"]), {})
            c[(b, st)] = c.get((b, st), 0) + 1
            if b == "R" and m.get("cluster_relation_to_below_minimum_locus") and counted(st):
                c["Rrel"] = c.get("Rrel", 0) + 1
    rows = []
    for u in sorted(kinds, key=lambda x: (kinds[x] != "family", str(x))):
        r = dict(universe=universe, family=family, level=level, unit=u, unit_kind=kinds[u], delta_convention=DELTA)
        r.update(extra(u) if extra else {})
        for h in HAPS:
            c = cnt.get((u, h), {})
            for b in BUCKETS:
                r[f"{h}_{b}"] = sum(c.get((b, s), 0) for s in states if counted(s))
            T = sum(r[f"{h}_{b}"] for b in BUCKETS)
            r[f"{h}_T"] = T; r[f"{h}_O"] = T - r[f"{h}_M"]
            r[f"{h}_f_clustered"] = _ratio(r[f"{h}_M"] + r[f"{h}_U"] + r[f"{h}_R"], T); r[f"{h}_f_matched"] = _ratio(r[f"{h}_M"], T)
            r[f"{h}_M_convention_V2a_PROPOSAL"] = r[f"{h}_M"] + c.get("Rrel", 0); r[f"{h}_R_convention_V2a_PROPOSAL"] = r[f"{h}_R"] - c.get("Rrel", 0)
            for s in states:
                for b in BUCKETS:
                    r[f"{h}_{b}_{s}"] = c.get((b, s), 0)
                r[f"{h}_T_{s}"] = sum(c.get((b, s), 0) for b in BUCKETS)
            r[f"{h}_records_not_in_T"] = sum(c.get((b, s), 0) for b in BUCKETS for s in states if not counted(s))
        for b in ("T",) + BUCKETS + ("O",):
            r["d" + b] = r[f"Gar_{b}"] - r[f"Mac_{b}"]
        r["delta_direction"] = "more Gar (d>0)" if r["dT"] > 0 else "more Mac (d<0)" if r["dT"] < 0 else "equal (d=0)"
        r["d_f_matched"] = round(r["Gar_f_matched"] - r["Mac_f_matched"], 4) if "NA" not in (r["Gar_f_matched"], r["Mac_f_matched"]) else "NA"
        den = abs(r["dM"]) + abs(r["dO"])
        r["share_of_difference_within_matched"] = _ratio(abs(r["dM"]), den)
        r["check_sums"] = "ok" if all(r[f"{h}_T"] == sum(r[f"{h}_{b}"] for b in BUCKETS) for h in HAPS) and r["dT"] == r["dM"] + r["dU"] + r["dD"] + r["dR"] and r["dO"] == r["dU"] + r["dD"] + r["dR"] else "FAIL"
        r["U_note"] = NO_ABSENCE if r["Gar_U"] + r["Mac_U"] == 0 else "U from a recorded callable absence"
        rows.append(r)
    return rows


def flags_of(r, p=FLAG_PARAMS):
    """descriptive pattern flags of one decomposition row (not exclusive) -> list of flag names ([] = none)"""
    dT, dM, dO = r["dT"], r["dM"], r["dO"]; den = abs(dM) + abs(dO); out = []
    if abs(dT) >= p["min_abs"] and den and abs(dM) / den >= p["frac"] and _sign(dM) == _sign(dT):
        out.append(FLAG_NAMES[0])
    if abs(dT) >= p["min_abs"] and den and abs(dO) / den >= p["frac"] and _sign(dO) == _sign(dT):
        out.append(FLAG_NAMES[1])
    if dM * dO < 0 and min(abs(dM), abs(dO)) >= p["min_abs"]:
        out.append(FLAG_NAMES[2])
    meanT = (r["Gar_T"] + r["Mac_T"]) / 2
    if (min(r["Gar_T"], r["Mac_T"]) >= p["min_T"] and abs(dT) <= max(1, p["similar_frac"] * meanT) and r["d_f_matched"] != "NA" and abs(r["d_f_matched"]) >= p["df_min"]):
        out.append(FLAG_NAMES[3])
    return out


def add_flags(rows, p=FLAG_PARAMS):
    for r in rows:
        f = flags_of(r, p)
        r["pattern_flags_PROPOSAL"] = ";".join(f) or "none"
        for n in FLAG_NAMES:
            r["flag_" + n] = n in f
        r["flag_numbers"] = f"dT={r['dT']}; dM={r['dM']}; dO={r['dO']} (dU={r['dU']}, dD={r['dD']}, dR={r['dR']}); share within matched={r['share_of_difference_within_matched']}; f_matched Gar={r['Gar_f_matched']}, Mac={r['Mac_f_matched']}"
        r["flag_parameters_PROPOSAL"] = "; ".join(f"{k}={round(v, 4)}" for k, v in p.items())
    return rows


def flag_counts(rows, p=FLAG_PARAMS):
    out = {n: 0 for n in FLAG_NAMES}; out["none"] = 0; out["more_than_one_flag"] = 0
    for r in rows:
        f = flags_of(r, p)
        for n in f:
            out[n] += 1
        out["none"] += not f; out["more_than_one_flag"] += len(f) > 1
    return out


def flag_sweep(rows):
    """number of units under each flag over a small grid of the PROPOSAL parameters (the default setting is marked)"""
    out = []
    for min_abs in (2, 3, 5):
        for frac in (0.6, 2 / 3, 0.75):
            for df_min in (0.05, 0.10, 0.20):
                p = dict(FLAG_PARAMS, min_abs=min_abs, frac=frac, df_min=df_min); c = flag_counts(rows, p)
                out.append(dict(min_abs=min_abs, frac=round(frac, 4), df_min=df_min, similar_frac=p["similar_frac"], min_T=p["min_T"], n_units=len(rows),
                                default_setting=(min_abs, round(frac, 4), df_min) == (FLAG_PARAMS["min_abs"], round(FLAG_PARAMS["frac"], 4), FLAG_PARAMS["df_min"]), **c))
    return out


def distribution(rows, universe, level):
    """distribution of the continuous quantities over units, written BEFORE any class is read from them"""
    out = []
    def q(name, vals, note=""):
        v = [x for x in vals if x != "NA"]; d = dispersion(v)
        out.append(dict(universe=universe, level=level, quantity=name, n_units=d["n"], median=d["median"], q1=d["q1"], q3=d["q3"], min=d["min"], max=d["max"], mean=d["mean"], sd=d["sd"],
                        n_zero=sum(1 for x in v if x == 0), n_positive=sum(1 for x in v if x > 0), n_negative=sum(1 for x in v if x < 0), note=note))
    for h in HAPS:
        for k in ("T", "M", "U", "D", "R", "O", "f_clustered", "f_matched"):
            q(f"{h}_{k}", [r[f"{h}_{k}"] for r in rows])
    for k in ("dT", "dM", "dU", "dD", "dR", "dO"):
        q(k, [r[k] for r in rows], "Gar minus Mac; n_positive = units with more Gar copies")
    q("d_f_matched", [r["d_f_matched"] for r in rows], "f_matched Gar minus f_matched Mac; units with T = 0 in a haplotype left out")
    q("share_of_difference_within_matched", [r["share_of_difference_within_matched"] for r in rows], "|dM| / (|dM| + |dO|); units with dM = dO = 0 left out")
    q("abs_dT", [abs(r["dT"]) for r in rows])
    n = len(rows)
    for name, sel in (("units with dT = 0", lambda r: r["dT"] == 0), ("units with dT = 0 and dM != 0 (differences inside and outside cancel)", lambda r: r["dT"] == 0 and r["dM"] != 0),
                      ("units with dM and dO of opposite sign", lambda r: r["dM"] * r["dO"] < 0), ("units with dM and dO of the same sign (both non-zero)", lambda r: r["dM"] * r["dO"] > 0),
                      ("units with dO = 0 and dM != 0", lambda r: r["dO"] == 0 and r["dM"] != 0), ("units with dM = 0 and dO != 0", lambda r: r["dM"] == 0 and r["dO"] != 0)):
        out.append(dict(universe=universe, level=level, quantity=name, n_units=n, median=sum(1 for r in rows if sel(r)), note="count of units (in column median)"))
    return out


def stacked_bars(rows):
    """plot-ready rows for paired stacked bars: one row per unit x haplotype (matched vs outside matched; D / U / R as columns)"""
    out = []
    for r in rows:
        for h in HAPS:
            out.append(dict(universe=r["universe"], family=r["family"], level=r["level"], unit=r["unit"], unit_label=r.get("unit_label", ""), haplotype=h, T=r[f"{h}_T"], matched_M=r[f"{h}_M"],
                            outside_matched_O=r[f"{h}_O"], D=r[f"{h}_D"], U=r[f"{h}_U"], R=r[f"{h}_R"], f_matched=r[f"{h}_f_matched"], f_clustered=r[f"{h}_f_clustered"],
                            M_convention_V2a_PROPOSAL=r[f"{h}_M_convention_V2a_PROPOSAL"], pattern_flags_PROPOSAL=r.get("pattern_flags_PROPOSAL", ""), dT_Gar_minus_Mac=r["dT"], dM=r["dM"], dO=r["dO"]))
    return out


def shortlist(rows, per_flag=6):
    """suggested families per pattern flag: the units with the largest |dT| (for the similar-totals flag: the largest |d f_matched|)"""
    out = []
    for n in FLAG_NAMES:
        sel = [r for r in rows if r.get("flag_" + n)]
        key = (lambda r: -abs(r["d_f_matched"])) if n == FLAG_NAMES[3] else (lambda r: -abs(r["dT"]))
        for i, r in enumerate(sorted(sel, key=lambda r: (key(r), str(r["unit"])))[:per_flag]):
            out.append(dict(flag=n, rule_PROPOSAL=FLAG_RULES[n], rank=i + 1, n_units_with_flag=len(sel), universe=r["universe"], unit=r["unit"], unit_label=r.get("unit_label", ""),
                            Gar_T=r["Gar_T"], Mac_T=r["Mac_T"], Gar_M=r["Gar_M"], Mac_M=r["Mac_M"], Gar_O=r["Gar_O"], Mac_O=r["Mac_O"], dT=r["dT"], dM=r["dM"], dO=r["dO"], dD=r["dD"], dR=r["dR"],
                            f_matched_Gar=r["Gar_f_matched"], f_matched_Mac=r["Mac_f_matched"], other_flags=r["pattern_flags_PROPOSAL"]))
    return out


# ------------------------------------------------------------------ resolutions R1-R6 (section P)
def resolution_tables(members, universe, family, og_key="og", group_key="hog", kind_key="hog_kind", component_shape=None):
    """-> (counts rows, scatter rows). counts: Gar and Mac numbers of UNITS and of copies at each resolution where it exists.
    scatter: one point per unit with its Gar and Mac copy numbers (R1 family, R2 orthogroup, R3 group, R5 matched component;
    R4 cluster loci without a matched component have a count in one haplotype and NA in the other, never 0)."""
    uniq = {}
    for m in members:
        uniq.setdefault((m["hap"], m["copy_id"]), m)
    ms = list(uniq.values()); L = loci_of(ms); n = lambda sel: {h: sum(1 for m in ms if m["hap"] == h and sel(m)) for h in HAPS}
    def units(key, sel=lambda m: True):
        d = {}
        for m in ms:
            if sel(m):
                for u in str(m.get(key) or "").replace(",", ";").split(";"):
                    if u:
                        d.setdefault(u, {h: 0 for h in HAPS})[m["hap"]] += 1
        return d
    counts = []; scatter = []
    def crow(res, quantity, g, mc, note=""):
        counts.append(dict(universe=universe, family=family, resolution=res, quantity=quantity, Gar=g, Mac=mc, difference_Gar_minus_Mac=(g - mc) if isinstance(g, int) and isinstance(mc, int) else "", note=note))
    def srow(res, unit, kind, g, mc, state=""):
        scatter.append(dict(universe=universe, family=family, resolution=res, unit=unit, unit_kind=kind, n_Gar=g, n_Mac=mc, state=state))
    t = n(lambda m: True); crow("R1 broad family", "copies", t["Gar"], t["Mac"]); srow("R1 broad family", family, "family", t["Gar"], t["Mac"])
    og = units(og_key); x = n(lambda m: not m.get(og_key))
    crow("R2 orthogroup", "orthogroups with a copy", sum(1 for v in og.values() if v["Gar"]), sum(1 for v in og.values() if v["Mac"]), "units, not copies")
    crow("R2 orthogroup", "orthogroups with copies in both haplotypes", sum(1 for v in og.values() if v["Gar"] and v["Mac"]), sum(1 for v in og.values() if v["Gar"] and v["Mac"]), "same number in both columns by definition")
    crow("R2 orthogroup", "copies without an orthogroup", x["Gar"], x["Mac"], "not a unit: copies kept visible")
    for u, v in sorted(og.items()):
        srow("R2 orthogroup", u, "orthogroup", v["Gar"], v["Mac"])
    for cls, kinds in (("group (hog / singleton)", ("hog", "singleton")), ("residual group (may hold > 1 ancestral gene)", ("residual",)), ("group of unknown kind", ("unknown", ""))):
        gr = units(group_key, lambda m, kinds=kinds: (m.get(kind_key) or "") in kinds and m.get(group_key))
        if not gr and cls != "group (hog / singleton)":
            continue
        crow("R3 group at the Gar-Mac ancestor", f"{cls}: groups with a copy", sum(1 for v in gr.values() if v["Gar"]), sum(1 for v in gr.values() if v["Mac"]), "units, not copies")
        crow("R3 group at the Gar-Mac ancestor", f"{cls}: groups with copies in both haplotypes", sum(1 for v in gr.values() if v["Gar"] and v["Mac"]), sum(1 for v in gr.values() if v["Gar"] and v["Mac"]))
        crow("R3 group at the Gar-Mac ancestor", f"{cls}: copies", sum(v["Gar"] for v in gr.values()), sum(v["Mac"] for v in gr.values()))
        for u, v in sorted(gr.items()):
            srow("R3 group at the Gar-Mac ancestor", u, cls, v["Gar"], v["Mac"])
    x = n(lambda m: not m.get(group_key)); crow("R3 group at the Gar-Mac ancestor", "copies without a group", x["Gar"], x["Mac"], "not a unit: copies kept visible; never read as absence of a group")
    cl = [a for a in L.values() if a["kind"] == "cluster"]
    crow("R4 cluster locus", "cluster loci", sum(1 for a in cl if a["hap"] == "Gar"), sum(1 for a in cl if a["hap"] == "Mac"))
    x = n(lambda m: m["locus_kind"] == "cluster"); crow("R4 cluster locus", "copies in cluster loci", x["Gar"], x["Mac"])
    x = n(lambda m: m["locus_kind"] != "cluster"); crow("R4 cluster locus", "copies outside cluster loci (D)", x["Gar"], x["Mac"])
    comp = {}
    for a in cl:
        if a["component"]:
            comp.setdefault(a["component"], {h: [0, 0] for h in HAPS}); comp[a["component"]][a["hap"]][0] += 1; comp[a["component"]][a["hap"]][1] += a["n"]
    crow("R5 matched component", "matched components", len(comp), len(comp), "same number in both columns by definition")
    crow("R5 matched component", "cluster loci in matched components", sum(v["Gar"][0] for v in comp.values()), sum(v["Mac"][0] for v in comp.values()))
    crow("R5 matched component", "copies in matched components (M)", sum(v["Gar"][1] for v in comp.values()), sum(v["Mac"][1] for v in comp.values()))
    shapes = {}
    for c, v in comp.items():
        sh = f"Gar {v['Gar'][0]} : Mac {v['Mac'][0]}"; shapes[sh] = shapes.get(sh, 0) + 1
        srow("R5 matched component", c, "component " + ("1 : 1" if v["Gar"][0] == 1 and v["Mac"][0] == 1 else "one-to-many" if 1 in (v["Gar"][0], v["Mac"][0]) else "many-to-many") + f" ({sh})", v["Gar"][1], v["Mac"][1])
    for sh, k in sorted(shapes.items()):
        crow("R5 matched component", f"components of type {sh}", k, k, "component type (cluster loci Gar : Mac)")
    for a in cl:
        if not a["component"]:
            srow("R4 cluster locus", a["locus"], "cluster locus without a matched component", a["n"] if a["hap"] == "Gar" else "NA", a["n"] if a["hap"] == "Mac" else "NA",
                 "correspondence unresolved (R): the other haplotype is not counted, NA is not zero")
    crow("R6 copy", "copies (each once)", t["Gar"], t["Mac"], "= R1; a copy is the unit of every count above")
    return counts, scatter


def long_states(rows, states, state_column, counted):
    """long form of the per-category x state counts of `decompose` rows: one row per unit x haplotype x category x state"""
    out = []
    for r in rows:
        for h in HAPS:
            for b in BUCKETS:
                for s in states:
                    out.append(dict(universe=r["universe"], family=r["family"], level=r["level"], unit=r["unit"], unit_kind=r["unit_kind"], haplotype=h, category=b, state_column=state_column, state=s,
                                    n_copies=r[f"{h}_{b}_{s}"], counted_in_T=bool(counted(s))))
    return out


def component_types(members, universe, family):
    """matched components of the cluster loci by type (cluster loci Gar : Mac): 1 : 1, one-to-many, many-to-many"""
    L = loci_of(members); comp = {}
    for a in L.values():
        if a["kind"] == "cluster" and a["component"]:
            c = comp.setdefault(a["component"], {h: [0, 0] for h in HAPS}); c[a["hap"]][0] += 1; c[a["hap"]][1] += a["n"]
    out = {}
    for c, v in comp.items():
        g, m = v["Gar"][0], v["Mac"][0]
        t = "1 : 1" if (g, m) == (1, 1) else "one-to-many" if 1 in (g, m) else "many-to-many"
        o = out.setdefault((t, f"Gar {g} : Mac {m}"), dict(universe=universe, family=family, component_type=t, cluster_loci_Gar_to_Mac=f"Gar {g} : Mac {m}", n_components=0, copies_Gar=0, copies_Mac=0))
        o["n_components"] += 1; o["copies_Gar"] += v["Gar"][1]; o["copies_Mac"] += v["Mac"][1]
    return [out[k] for k in sorted(out)]

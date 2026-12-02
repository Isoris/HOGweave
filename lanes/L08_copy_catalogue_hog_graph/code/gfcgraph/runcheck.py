"""Reader-side check of a B4 run folder (fix round of 2026-12-01, verifier findings F3 / F4, coordinator decision H7): a reader of
the B4 tables takes group_kind from the stored tables and checks the version of the code that wrote them; it never recomputes
residual groups with its own root set.

    import gfcgraph as G
    info = G.assert_run_compatible(run_dir)          # raises G.RunIncompatible with the reason; returns what it read
"""
import glob, json, os


class RunIncompatible(ValueError):
    pass


def _v(text):
    return tuple(int(x) for x in str(text).split(".")[:3])


def run_info(run_dir):
    """{family: content of B4_run_info_<FAM>.json} of a run folder ({} when it holds none)"""
    out = {}
    for p in sorted(glob.glob(os.path.join(run_dir, "B4_run_info_*.json"))):
        with open(p, encoding="utf-8") as f:
            out[os.path.basename(p)[len("B4_run_info_"):-len(".json")]] = json.load(f)
    return out


def _header(path):
    with open(path, encoding="utf-8") as f:
        for line in f:
            if not line.startswith("#"):
                return line.rstrip("\n").split("\t")
    return []


# 0.7.2 (L58): versions whose B4 tables differ ONLY in the version token of the scheme id (evidence: the regression of the lane
# that made the version). Never used unless a caller asks with accept_equivalent=True; the default stays strict.
EQUIVALENT = (("0.7.1", "0.7.2", "0.7.3", "0.7.4", "0.7.5"),)          # 0.7.4 / 0.7.5: lane L64 (T1 regression repeated under each). Versions are equivalent ONLY for runs with the same pipeline settings (below)
# 0.7.5 (L64 fix round, F2): the explicit pipeline settings of a run (B4_run_info key pipeline_settings; the key is absent from a run made with
# the settings of gfcgraph 0.7.3, which is how the TRIM / CTL record was built). Two runs with different settings are never compatible, whatever
# their versions: a run with the copy-builder switch on and one with it off have different copy rows.
LEGACY_PIPELINE_SETTINGS = {"canonical_model_anchor": False, "exclusion_reason_rule": "single_text", "neg_pool_rule": "all_non_nodes", "neg_floor": "seed_draw", "length_reference_min_aa": 0, "long_model_tree_input": "keep"}


def pipeline_state(d):
    """the settings of one run info that decide its tables, as one comparable text (neg_floor_seeds only when the floor is a median)"""
    ps = dict(LEGACY_PIPELINE_SETTINGS); given = d.get("pipeline_settings") or {}; ps.update({k: v for k, v in given.items() if k in ps})
    if ps["neg_floor"] == "median_over_seeds":
        ps["neg_floor_seeds"] = given.get("neg_floor_seeds")
    return "; ".join(f"{k}={ps[k]}" for k in sorted(ps))


EQUIVALENT_NOTE = ("gfcgraph 0.7.1 / 0.7.2 / 0.7.3 / 0.7.4 / 0.7.5 accepted as equivalent (accept_equivalent=True): this rests on ONE comparison, the T1 17-taxon TRIM / CTL record recomputed "
                   "under each later version (28 of 28 tables equal but for the version token); T2 and 13 taxa were not recomputed. State this line in the header of any output that mixes them.")


def _same(a, b, accept_equivalent):
    return a == b or (accept_equivalent and any(a in c and b in c for c in EQUIVALENT))


def assert_run_compatible(run_dir, min_version="0.7.1", require=("group_kind", "assignment_state"), same_as=None, accept_equivalent=False):
    """Checks, for every family of the run folder: B4_run_info_<FAM>.json exists and names gfcgraph_version >= min_version (runs
    made before 0.7.0 have no such key: their groups have no kind and residual groups are written stable there); every column
    of `require` is in B4_copies_<FAM>.tsv. same_as: another run folder (or a list) that must have the same gfcgraph_version,
    root_set and residual_scope (folders compared with each other, e.g. T1 / T2 / 13 taxa).
    0.7.2: the families of ONE folder must agree with each other too, and two folders are compared even when they hold
    DIFFERENT families (e.g. an NLR folder against the TRIM / CTL folder; before, only families present in both were compared,
    so such a mix passed unseen). accept_equivalent=True accepts the version pairs of EQUIVALENT (tables equal but for the
    version token); the default refuses every mixed version.
    -> {family: dict(gfcgraph_version, root_set, residual_scope, scheme_ids_carry_version)}; raises RunIncompatible otherwise."""
    info = run_info(run_dir); bad = []; out = {}
    name = os.path.basename(os.path.normpath(run_dir))
    for d in info.values():
        d["pipeline_state"] = pipeline_state(d)          # 0.7.5: compared like root_set and residual_scope, never 'equivalent'
    for k in ("gfcgraph_version", "root_set", "residual_scope", "pipeline_state"):
        vals = sorted({str(d.get(k)) for d in info.values()})
        if len(vals) > 1 and not (k == "gfcgraph_version" and all(_same(vals[0], v, accept_equivalent) for v in vals)):
            bad.append(f"{k} differs between the families of {name}: " + ", ".join(f"{f} {d.get(k)}" for f, d in sorted(info.items())))
    if not info:
        raise RunIncompatible(f"{run_dir}: no B4_run_info_<FAM>.json (not a B4 run folder, or an unfinished run)")
    for fam, d in sorted(info.items()):
        ver = d.get("gfcgraph_version")
        if not ver:
            bad.append(f"{fam}: run info has no gfcgraph_version (run made before 0.7.0: no group_kind, residual groups written stable)")
        elif _v(ver) < _v(min_version):
            bad.append(f"{fam}: gfcgraph_version {ver} < {min_version}")
        cp = os.path.join(run_dir, f"B4_copies_{fam}.tsv"); cols = _header(cp) if os.path.exists(cp) else []
        miss = [c for c in require if c not in cols]
        if miss:
            bad.append(f"{fam}: B4_copies_{fam}.tsv lacks the column(s) {', '.join(miss)}")
        out[fam] = dict(gfcgraph_version=ver or "", root_set=d.get("root_set", ""), residual_scope=d.get("residual_scope", ""), pipeline_state=d["pipeline_state"])
    used_equivalence = False
    for other in ([same_as] if isinstance(same_as, str) else list(same_as or [])):
        oi = run_info(other); oname = os.path.basename(os.path.normpath(other))
        for d in oi.values():
            d["pipeline_state"] = pipeline_state(d)
        # 0.7.3 (verifier Y07): the same_as folder must be consistent in itself, and EVERY family of it is compared with EVERY family of
        # run_dir, whether or not the folders share families (before: a folder sharing one family hid a different scheme of another family)
        for k in ("gfcgraph_version", "root_set", "residual_scope", "pipeline_state"):
            vals = sorted({str(d.get(k)) for d in oi.values()})
            if len(vals) > 1 and not (k == "gfcgraph_version" and all(_same(vals[0], v, accept_equivalent) for v in vals)):
                bad.append(f"{k} differs between the families of {oname}: " + ", ".join(f"{f} {d.get(k)}" for f, d in sorted(oi.items())))
            a = sorted({str(d.get(k)) for d in info.values()})
            if not all(x == y or (k == "gfcgraph_version" and _same(x, y, accept_equivalent)) for x in a for y in vals):
                bad.append(f"{k} differs between {name} ({', '.join(sorted(info))}: {', '.join(a)}) and {oname} ({', '.join(sorted(oi))}: {', '.join(vals)})")
            elif k == "gfcgraph_version" and set(a) | set(vals) != set(a) & set(vals):
                used_equivalence = True
        for fam in sorted(set(info) & set(oi)):
            for k in ("gfcgraph_version", "root_set", "residual_scope", "pipeline_state"):
                if info[fam].get(k) != oi[fam].get(k) and not (k == "gfcgraph_version" and _same(str(info[fam].get(k)), str(oi[fam].get(k)), accept_equivalent)):
                    bad.append(f"{fam}: {k} differs between {os.path.basename(os.path.normpath(run_dir))} ({info[fam].get(k)}) and {os.path.basename(os.path.normpath(other))} ({oi[fam].get(k)})")
        if info and oi and not set(info) & set(oi):                      # 0.7.2: folders of different families (e.g. NLR against TRIM / CTL)
            for k in ("gfcgraph_version", "root_set", "residual_scope", "pipeline_state"):
                a = sorted({str(d.get(k)) for d in info.values()}); b = sorted({str(d.get(k)) for d in oi.values()})
                if a != b and not (k == "gfcgraph_version" and all(_same(x, y, accept_equivalent) for x in a for y in b)):
                    bad.append(f"{k} differs between {name} ({', '.join(sorted(info))}: {', '.join(a)}) and {os.path.basename(os.path.normpath(other))} ({', '.join(sorted(oi))}: {', '.join(b)})")
        if not oi:
            bad.append(f"{other}: no B4_run_info_<FAM>.json")
    if len({str(d.get("gfcgraph_version")) for d in info.values()}) > 1:
        used_equivalence = True
    if accept_equivalent and used_equivalence and not bad:
        import sys
        print("NOTE (gfcgraph.runcheck): " + EQUIVALENT_NOTE, file=sys.stderr)
    if bad:
        raise RunIncompatible(f"B4 run folder {run_dir} is not compatible: " + "; ".join(bad))
    return out

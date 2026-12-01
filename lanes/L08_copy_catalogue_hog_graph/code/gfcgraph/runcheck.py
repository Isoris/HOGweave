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


def assert_run_compatible(run_dir, min_version="0.7.1", require=("group_kind", "assignment_state"), same_as=None):
    """Checks, for every family of the run folder: B4_run_info_<FAM>.json exists and names gfcgraph_version >= min_version (runs
    made before 0.7.0 have no such key: their groups have no kind and residual groups are written stable there); every column
    of `require` is in B4_copies_<FAM>.tsv. same_as: another run folder (or a list) that must have the same gfcgraph_version,
    root_set and residual_scope (folders compared with each other, e.g. T1 / T2 / 13 taxa).
    -> {family: dict(gfcgraph_version, root_set, residual_scope, scheme_ids_carry_version)}; raises RunIncompatible otherwise."""
    info = run_info(run_dir); bad = []; out = {}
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
        out[fam] = dict(gfcgraph_version=ver or "", root_set=d.get("root_set", ""), residual_scope=d.get("residual_scope", ""))
    for other in ([same_as] if isinstance(same_as, str) else list(same_as or [])):
        oi = run_info(other)
        for fam in sorted(set(info) & set(oi)):
            for k in ("gfcgraph_version", "root_set", "residual_scope"):
                if info[fam].get(k) != oi[fam].get(k):
                    bad.append(f"{fam}: {k} differs between {os.path.basename(os.path.normpath(run_dir))} ({info[fam].get(k)}) and {os.path.basename(os.path.normpath(other))} ({oi[fam].get(k)})")
        if not oi:
            bad.append(f"{other}: no B4_run_info_<FAM>.json")
    if bad:
        raise RunIncompatible(f"B4 run folder {run_dir} is not compatible: " + "; ".join(bad))
    return out

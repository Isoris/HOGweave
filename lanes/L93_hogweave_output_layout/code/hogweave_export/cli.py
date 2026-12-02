"""Command line. No argument = export the run of record from the paths file. Every input can be replaced; the tool prints what it picked."""
import os, sys, json, argparse, time, datetime
from . import VERSION, util as U, sources as SRC


def _log(*a):
    print(*a, flush=True)


def free_gb():
    try:
        import ctypes

        class MS(ctypes.Structure):
            _fields_ = [("dwLength", ctypes.c_ulong), ("dwMemoryLoad", ctypes.c_ulong), ("ullTotalPhys", ctypes.c_ulonglong), ("ullAvailPhys", ctypes.c_ulonglong), ("a", ctypes.c_ulonglong), ("b", ctypes.c_ulonglong),
                        ("c", ctypes.c_ulonglong), ("d", ctypes.c_ulonglong), ("e", ctypes.c_ulonglong)]
        m = MS(); m.dwLength = ctypes.sizeof(MS); ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(m))
        return m.ullAvailPhys / 2 ** 30
    except Exception:
        return float("nan")


def out_dir(P, run_id, run, a):
    root = a.out or P["out_root"]
    if run.get("top_folder"):
        return os.path.join(root, P["default_run"], run["top_folder"], run_id)
    return os.path.join(root, run_id)


def plan(P, run_id, run, a):
    found = SRC.inputs_found(P, run)
    rows = SRC.plan_outputs(found)
    _log(f"\n== {run_id} ({run.get('kind')}) -> {out_dir(P, run_id, run, a)}")
    _log("inputs found:")
    for k, (ok, what) in found.items():
        _log(f"  [{'yes' if ok else 'NO '}] {k}: {what[:150]}")
    _log("outputs (rule: outputs follow inputs):")
    for r in rows:
        _log(f"  [{'will be made' if r['produced'] == 'yes' else 'NOT made    '}] {r['output']}" + ("" if r["produced"] == "yes" else f"  <- missing: {r['missing_input']}"))
    return found, rows


def export_run(P, run_id, run, a):
    from .model import Model
    from .export import Exporter
    from . import layers, checks
    found, rows = plan(P, run_id, run, a)
    if a.dry_run:
        return 0
    out = out_dir(P, run_id, run, a)
    for _w in range(60):          # memory gate of the machine rule: start at >= 1.2 GB free (waits up to 30 min, then starts and says so)
        if not (free_gb() < 1.2):
            break
        if _w == 0:
            _log(f"free memory {free_gb():.2f} GB: waiting for 1.2 GB before the export starts")
        time.sleep(30)
    _log(f"free memory {free_gb():.1f} GB")
    M = Model(P, run_id, run, log=_log)
    only = [x for x in (a.family or "").split(",") if x] or None
    if only:
        bad = [x for x in only if x not in M.families]
        if bad:
            raise SystemExit(f"family not in the run: {', '.join(bad)} (families.tsv lists the ids)")
    E = Exporter(M, out, only=only, force=a.force, cards=not a.no_cards, log=_log)
    E.args = a
    run_info = dict(tool=VERSION, run_id=run_id, kind=M.kind, written=datetime.datetime.now().isoformat(timespec="seconds"), rules=run.get("rules", {}), paths_file=P["paths_file"],
                    command=" ".join(sys.argv), partial_export_families=only or "all", inputs_found={k: dict(found=bool(v[0]), what=v[1]) for k, v in found.items()}, outputs_plan=rows, stages={})
    E.run_info = run_info
    E.derive()
    layers.organisation(E)                 # optional layer: internal organisation of clusters (gfcarch tables), SD columns
    layers.orthofinder_tables(E)           # orthogroups.tsv, orthogroup_membership.tsv, species counts
    E.tables()
    E.families()
    if not a.no_data:
        layers.annotation_and_sequences(E)   # GFF3, BED, FASTA per cluster / family / run; copy_annotation.tsv
        layers.tree_excerpts_and_group_fasta(E)
    else:
        layers.orthofinder_tables_finish(E, {})
    layers.features_gff(E)                 # tables/hogweave_features.*.gff3, hogweave_clusters.bed, clusters.bed, copies.bed
    layers.pairs_table(E)
    layers.organisation_overview(E)
    layers.settle_promises(E)
    run_info["inputs"] = [dict(role=r, path=p, bytes=os.path.getsize(p), md5=U.md5_cached(p)) for r, p in dict.fromkeys(M.sources)]
    run_info["tool_versions"] = layers.tool_versions(E)
    E.close(run_info)
    E.release = None
    if M.kind == "run of record" and only is None and not a.no_data:
        from . import release
        E.release = release.build(out, P, run_id, M.kind, _log, sd_pairs_file=getattr(E, "sd_src", {}).get("pairs", ""))
    res = checks.run_checks(E)
    layers.summary_and_readme(E, res)
    layers.manifest(E)
    nfail = sum(r["result"] == "FAIL" for r in res); nrep = sum(r["result"] == "reported" for r in res)
    _log(f"\nexport of {run_id} finished in {time.time() - E.t0:.0f} s: {len(M.families)} families, {len(M.components)} components, {len(M.clusters)} clusters, {len(M.copies)} copies, {len(E.figs)} figure files; CHECKS: {len(res) - nfail - nrep} pass / {nfail} FAIL / {nrep} reported (not a test)")
    return nfail


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m hogweave_export", description=__doc__)
    ap.add_argument("command", nargs="?", default="export", choices=("export", "from-orthofinder", "run", "release", "list"), help="export (default): write the standard output of an existing run (ends with the annotation release for the run of record); release: rebuild the annotation release from a finished export; from-orthofinder: clusters of every orthogroup; run: the whole flow (orchestrator); list: the runs of the paths file")
    ap.add_argument("--run", help="run id of the paths file (default: the run of record); 'all-check-runs' exports every check run under check_runs_not_of_record/")
    ap.add_argument("--paths", help="another paths file (JSON)")
    ap.add_argument("--out", help="output root (default: out_root of the paths file)")
    ap.add_argument("--family", "--only", dest="family", help="partial export: family ids, comma-separated (whole-run tables are still complete)")
    ap.add_argument("--dry-run", action="store_true", help="print the plan (inputs found, outputs that will / will not be made) and stop")
    ap.add_argument("--force", action="store_true", help="redraw the cluster cards of finished families")
    ap.add_argument("--no-cards", action="store_true", help="tables and folders only")
    ap.add_argument("--no-data", action="store_true", help="skip sequences, GFF3 and BED per cluster (tables, figures and feature files only)")
    ap.add_argument("--flank", type=int, default=10000, help="flank of cluster_region.fna and cluster.gff3 in bp (default 10000)")
    ap.add_argument("--max-region-gb", type=float, default=5.0, help="projected size limit of the cluster region FASTA; above it only the family units get cluster_region.fna, the others a samtools faidx command line")
    ap.add_argument("--sd-intervals", help="optional SD layer: sd_features.all.gff3 / sd_pairs.tsv of the SD output set, or a BED (provisional, SD pairs not frozen)")
    ap.add_argument("--sd-organisation", help="optional: sd_organisation_per_cluster.tsv of the SD output set")
    # from-orthofinder
    ap.add_argument("--orthogroups", help="OrthoFinder Orthogroups.tsv (default: the paths file)")
    ap.add_argument("--group-by", choices=("orthogroup", "family-label"), default="orthogroup")
    ap.add_argument("--gap", type=int, default=500000); ap.add_argument("--min-members", type=int, default=3)
    # run (orchestrator)
    ap.add_argument("--family-from-orthogroups", help="orthogroup ids (comma-separated): a minimal family definition = these orthogroups only")
    ap.add_argument("--family-id", help="id of the family of a new run (run command)")
    ap.add_argument("--from-stage", type=int, default=1); ap.add_argument("--to-stage", type=int, default=9)
    ap.add_argument("--execute-lane-stages", action="store_true", help="run: also start the lane stages 2-7 as subprocesses from the pinned code copy; what was executed from this entry point, per stage: RESULTS VALIDATION_orchestrator_stages table of the lane and flow_state.json of each run")
    ap.add_argument("--trees-dir", help="run: folder of stored subset trees for stage 6 (default: the tree folder that stage 5 fills)")
    ap.add_argument("--organisation-units", help="optional: folder with the organisation tables of the unit clusters (organisation_run_dir / organisation_additions_dir keyed by source cluster id; lane L104)")
    ap.add_argument("--all-labels", action="store_true", help="run --dry-run: the plan for every family label with time and memory estimates")
    a = ap.parse_args(argv)
    P = SRC.load_paths(a.paths)
    _log(f"{VERSION} | paths file {P['paths_file']}")
    if a.command == "list":
        for k, r in P["runs"].items():
            _log(f"  {k}\t{r.get('kind')}\tunits: {', '.join(u['id'] for u in r.get('units', []))}")
        return 0
    if a.command == "from-orthofinder":
        from . import ofclusters
        return ofclusters.main(P, a, _log)
    if a.command == "run":
        from . import flow
        return flow.main(P, a, _log)
    if a.command == "release":
        from . import release
        rid = a.run or P["default_run"]
        if rid not in P["runs"]:
            raise SystemExit(f"run '{rid}' is not in the paths file")
        out = out_dir(P, rid, P["runs"][rid], a)
        if not os.path.exists(os.path.join(out, "tables", "cluster_members.tsv")):
            raise SystemExit(f"no finished export in {out}: run `python -m hogweave_export` first (the release is built from its tables)")
        info = release.build(out, P, rid, P["runs"][rid].get("kind", ""), _log)
        if info:
            rows = []
            release.checks(out, info, lambda check, expected, observed, ok=None, note="": rows.append((check, expected, observed, (str(expected) == str(observed)) if ok is None else ok, note)))
            for c_, e_, o_, ok_, n_ in rows:
                _log(f"  [{'pass' if ok_ else 'FAIL'}] {c_}: {str(o_)[:160]}")
            return 0 if all(r[3] for r in rows) else 1
        return 0
    ids = [a.run or P["default_run"]]
    if a.run == "all-check-runs":
        ids = [k for k, r in P["runs"].items() if r.get("kind") != "run of record"]
    bad = 0
    for rid in ids:
        if rid not in P["runs"]:
            raise SystemExit(f"run '{rid}' is not in the paths file; known runs: {', '.join(P['runs'])}")
        bad += export_run(P, rid, P["runs"][rid], a)
    return 1 if bad else 0

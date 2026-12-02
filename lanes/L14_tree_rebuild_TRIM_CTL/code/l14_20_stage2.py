"""L14 stage 2 orchestrator (2026-11-29): priority-1 subset trees of TRIM and C-type lectin from the L08 subsets (never the broad files).
Jobs: T1 17 taxa for every priority-1 subset; T1 13 taxa for every CTL priority-1 subset and TRIM_S01..S04 when the 13-taxon FASTA differs from the 17-taxon one;
T2 (alternative alignment: pyfamsa guide tree UPGMA instead of the default single linkage; same column rule, same restricted ModelFinder) for TRIM_S01 and CTL_S01 at 17 taxa.
Only files named in <FAM>_subsets_manifest.json are used (md5 checked against the manifest).
Modes (resumable; state = ../RESULTS/STAGE2_STATE_2026-11-29.json):
  plan        : align + column-trim audit for every job (driver --prepare-only), projected cost (L14 cost fit), where = local if projected local wall < 20 min else Galaxy
  run-local   : run the local jobs one at a time (IQ-TREE 2.4.0, 2 threads; checkpoint resume), skip finished ones
  submit      : submit the Galaxy jobs not yet submitted (l14_09, IQ-TREE 3.1.3+galaxy1)
  fetch       : fetch finished Galaxy jobs (l14_09 fetch --once)
  validate    : per job: leaves vs input, model, supports, ML vs consensus, versions, times, md5 -> ../RESULTS/STAGE2_TREES_2026-11-29.tsv
  stage-b4    : copy the 17-taxon T1 .treefile / .contree as <subset_id>_17taxa_T1.* into D:/_WL_tree_rebuild_TRIM_CTL_2026-11-29/b4_trees/
usage: python l14_20_stage2.py plan|run-local|submit|fetch|validate|stage-b4 [--only JOB]

2026-12-01 (lane L58): the family is a parameter. Without --family the script works on the default families (TRIM, CTL) with the
same state file, folders and job rules as before (the rules now sit in the family definition files, L08 code\families). With
  --family NLR      subsets, work folder and job rules of that family; state / plan / tree tables carry its tag
                    (STAGE2_STATE_NLR_2026-12-01.json, STAGE2_PLAN_NLR_2026-12-01.tsv, STAGE2_TREES_NLR_2026-12-01.tsv)
  plan --dry-run    lists every job with its sequences and projected time; nothing is aligned, run or written
  run-local --min-free-mb N   memory stop: no job starts under N MB of free memory (default: tree_jobs.min_free_mb of the definition)
  run-local --max-hours H     stops BEFORE a job whose projected time would pass H hours of this call (default: tree_jobs.max_step_hours)
  --allow-over-cap  also plan / run the subsets above the size check of the definition (held otherwise: author decision)
Every job is its own checkpoint: a finished job is skipped, an interrupted one resumes from its IQ-TREE checkpoint."""
import os, sys, json, csv, re, math, time, subprocess, hashlib, shutil, glob
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from l14_lib import read_fasta, parse_newick, splits, leaves, parse_support, md5
sys.path.insert(0, r"F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\code")
from gfcgraph import families as FAMREG
# 2026-12-01 fix round (verifier Y08a): one strict command line (argparse through families.script_args): '--family X' and '--family=X' are read,
# a bare '--family', an unknown flag or an unknown family id stops the script (exit code 2). sys.argv is rewritten in canonical form.
ARGS = FAMREG.script_args("l14_20_stage2.py", modes=("plan", "run-local", "submit", "fetch", "validate", "stage-b4"),
                          valued=("--only", "--min-free-mb", "--max-hours", "--exclude", "--local-max-min"), flags=("--dry-run", "--allow-over-cap", "--overwrite", "--galaxy"))
_arg = lambda k, d=None: sys.argv[sys.argv.index(k) + 1] if k in sys.argv else d
FAMS = ARGS.family_ids; FAMS = sorted(FAMS, key=lambda f: (FAMREG.get(f)["l13"].get("table_order", 1), f)) if "--family" not in sys.argv else FAMS     # default: TRIM, CTL (the order of before)
_roots = sorted({FAMREG.work_root(f) for f in FAMS}); _tags = sorted({FAMREG.get(f)["outputs"]["state_tag"] for f in FAMS})
if len(_roots) != 1 or len(_tags) != 1:
    raise SystemExit(f"STOPPED: the families {FAMS} have different work folders or state tags ({_roots}; {_tags}): run them one at a time with --family")
TAG = _tags[0]; RES = os.path.join(HERE, "..", "RESULTS"); STATE = os.path.join(RES, f"STAGE2_STATE_{TAG}.json")
SUBS = {f: FAMREG.subsets_dir(f) for f in FAMS}; SUB = SUBS[FAMS[0]]              # TRIM / CTL: tree_inputs_TRIM_CTL_2026-11-29\subsets for both, as before
WORK = os.path.join(_roots[0], "stage2"); GAL = os.path.join(_roots[0], "galaxy_runs"); B4 = os.path.join(_roots[0], "b4_trees")
OUTRES = RES                                   # where the state / plan / tree tables are written (the cost fit is always read from RES)
# 2026-12-01 (lane L64), TESTS ONLY: with the environment variable GFC_L14_STAGE2_TEST_ROOT=<folder> every folder this script reads subsets from
# or writes to lies under that folder (<folder>\subsets, \RESULTS, \stage2, \galaxy_runs, \b4_trees): a planted subset table can be planned,
# validated and staged without touching the folders of any family. Refused for the default families (no --family).
_TEST = os.environ.get("GFC_L14_STAGE2_TEST_ROOT")
if _TEST:
    if "--family" not in sys.argv:
        raise SystemExit("STOPPED: GFC_L14_STAGE2_TEST_ROOT is set (test folders) and no --family was given: the test root is never used for the default families")
    OUTRES = os.path.join(_TEST, "RESULTS"); STATE = os.path.join(OUTRES, f"STAGE2_STATE_{TAG}.json"); SUBS = {f: os.path.join(_TEST, "subsets") for f in FAMS}; SUB = SUBS[FAMS[0]]
    WORK = os.path.join(_TEST, "stage2"); GAL = os.path.join(_TEST, "galaxy_runs"); B4 = os.path.join(_TEST, "b4_trees")
PY = sys.executable
# a job is placed 'local' when its projected local time (cost fit, no slowdown) is under LOCAL_MAX_MIN, else 'galaxy' (rule of the TRIM / CTL runs: 20 min).
# The value is tree_jobs.local_max_min of the family definition when given, or --local-max-min; run-local runs local jobs only.
LOCAL_MAX_MIN = float(_arg("--local-max-min", min([FAMREG.get(f)["tree_jobs"].get("local_max_min", 20.0) for f in FAMS])))
GALAXY_FLAG = "--galaxy" in sys.argv; NEEDS_GALAXY_FLAG = any(FAMREG.get(f)["status"] != "of_record" for f in FAMS)
DRY = "--dry-run" in sys.argv; OVER_CAP = "--allow-over-cap" in sys.argv; SLOWDOWN = 2.0          # measured local slowdown on the shared machine (median of 25 L14 local runs; L47 NLR_TREE_PROJECTION)


def free_mb():
    """free physical memory in MB (Windows; None elsewhere)"""
    try:
        import ctypes
        class M(ctypes.Structure):
            _fields_ = [("dwLength", ctypes.c_ulong), ("dwMemoryLoad", ctypes.c_ulong)] + [(n, ctypes.c_ulonglong) for n in ("ullTotalPhys", "ullAvailPhys", "ullTotalPageFile", "ullAvailPageFile", "ullTotalVirtual", "ullAvailVirtual", "ullAvailExtendedVirtual")]
        m = M(); m.dwLength = ctypes.sizeof(M); ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(m)); return m.ullAvailPhys / 1048576
    except Exception:
        return None
FIT = json.load(open(os.path.join(RES, "COST_MODEL_fit_2026-11-29.json")))["all_cpu"]["coef"]
st = json.load(open(STATE)) if os.path.exists(STATE) else {"jobs": {}}
DROPPED = {}          # job -> keys removed by plan in this process (leftover skip / reuse_of of an earlier plan)
def save():
    """merge-save: re-read the state file and overwrite only the jobs this process holds, keeping keys written by other processes"""
    if DRY:
        return
    cur = json.load(open(STATE)) if os.path.exists(STATE) else {"jobs": {}}
    for k, v in st["jobs"].items():
        base = cur["jobs"].get(k, {}); base.update(v)
        for kk in DROPPED.get(k, ()):               # fix round after the L64 verifier (F5): keys that plan removed from a job stay removed in the file
            base.pop(kk, None)
        cur["jobs"][k] = base
    json.dump(cur, open(STATE, "w"), indent=1)


def rtsv(p):
    return list(csv.DictReader((l for l in open(p, encoding="utf-8") if not l.startswith("#")), delimiter="\t"))


def cpu_h(n, p):
    return math.exp(FIT[0] + FIT[1] * math.log(n) + FIT[2] * math.log(max(p, 1))) / 3600


def jobs_wanted():
    out = []
    for fam in FAMS:
        SUB = SUBS[fam]; TJ = FAMREG.get(fam)["tree_jobs"]
        if not os.path.exists(os.path.join(SUB, f"{fam}_subsets.tsv")):
            raise SystemExit(f"STOPPED: no subset table for family {fam} ({SUB}): b5_og_network_subsets.py --family {fam} has not run. For a projection before that step: "
                             f"python -B L08 code\\validation\\family_def.py dry-run --family {fam}. Nothing was written.")
        man = json.load(open(os.path.join(SUB, f"{fam}_subsets_manifest.json"))); fm = man["files_md5"]
        for r in rtsv(os.path.join(SUB, f"{fam}_subsets.tsv")):
            if r["tree_state"] != "tree_input" or not r["priority"].startswith(TJ.get("priority", "1")):
                continue
            held = "" if OVER_CAP or not TJ.get("hold_over_cap") or not r.get("size_check", "").startswith("LARGER") else "above the size check of the family definition (" + r["size_check"].split(":")[0] + "): not started without --allow-over-cap (author decision: Galaxy or split)"
            extra = dict(held=held, median_length=r.get("median_length_reference", "")) if TJ.get("hold_over_cap") or DRY else {}
            sid = r["subset_id"]; f17 = r["file_17taxa"]
            # 2026-12-01 (lane L64): the 13-taxon cell is a FASTA name or a placeholder text of b5 ('same as 17taxa' when the two sequence sets are equal,
            # 'fewer than the minimum number of leaves'); it is read through gfcgraph.families.file_13taxa and a placeholder is never looked up as a file.
            try:
                k13, f13, note13 = FAMREG.file_13taxa(r)
            except FAMREG.FamilyDefinitionError as e:
                raise SystemExit(f"STOPPED: {e} ({os.path.join(SUB, fam + '_subsets.tsv')}). Nothing was written.")
            for f in (f17, f13):
                if f and f not in fm:
                    raise SystemExit(f"STOPPED: {f} (subset {sid}) is not in the manifest {fam}_subsets_manifest.json of {SUB}. Nothing was written.")
            out.append(dict(job=f"{sid}_17taxa_T1", fam=fam, sid=sid, scope="17", tier="T1", faa=f17, guide="sl", **extra))
            want13 = TJ["scope13"] == "all" or (isinstance(TJ["scope13"], list) and sid in TJ["scope13"])
            if want13 and k13 == "same_as_17":           # one job, two labels: the 13-taxon label points at the 17-taxon job of the same subset
                out.append(dict(job=f"{sid}_13taxa_T1", fam=fam, sid=sid, scope="13", tier="T1", faa=f17, guide="sl", skip=note13, reuse_of=f"{sid}_17taxa_T1"))
            elif want13 and k13 == "none":               # fix round (F5): also for an EMPTY cell (before: no 13-taxon label at all, silently)
                out.append(dict(job=f"{sid}_13taxa_T1", fam=fam, sid=sid, scope="13", tier="T1", faa=f17, guide="sl", skip=note13 + ": no 13-taxon tree"))
            elif want13 and f13:
                a = set(read_fasta(os.path.join(SUB, f17))); b = set(read_fasta(os.path.join(SUB, f13)))
                if a != b:
                    out.append(dict(job=f"{sid}_13taxa_T1", fam=fam, sid=sid, scope="13", tier="T1", faa=f13, guide="sl", **extra))
                else:
                    out.append(dict(job=f"{sid}_13taxa_T1", fam=fam, sid=sid, scope="13", tier="T1", faa=f13, guide="sl", skip="13-taxon file holds the same sequences as the 17-taxon file"))
            if sid in TJ.get("t2", []):
                out.append(dict(job=f"{sid}_17taxa_T2", fam=fam, sid=sid, scope="17", tier="T2", faa=f17, guide="upgma", **extra))
    return out


def prefix(j):
    return os.path.join(WORK, j["job"], j["job"])


mode = sys.argv[1]; only = sys.argv[sys.argv.index("--only") + 1] if "--only" in sys.argv else None
if mode == "plan" and DRY:
    # lists the jobs with sizes and projected time WITHOUT computing: no alignment, no trimming audit, no state or plan file.
    # Columns after trimming are not known before the alignment: the reference median length of the subset is used (as b5 does).
    tot = {"local": 0.0, "held": 0.0}; reused = []; njob = {}; print("job\tfamily\tsubset\ttaxa\ttier\tn_sequences\tassumed_columns\tproj_cpu_h\tproj_local_wall_h_fit\tproj_local_wall_h_with_slowdown\tproj_galaxy_wall_h\tstate")
    for j in jobs_wanted():
        if j.get("skip"):
            if j.get("reuse_of"):          # lane L64: same input as the 17-taxon job of the subset: one job, two labels
                reused.append(j["job"]); print(j["job"], j["fam"], j["sid"], j["scope"], j["tier"], len(read_fasta(os.path.join(SUBS[j["fam"]], j["faa"]))), "", 0, 0, 0, 0, f"no job of its own: {j['skip']} (= {j['reuse_of']})", sep="\t"); continue
            print(j["job"], j["fam"], j["sid"], j["scope"], j["tier"], "", "", "", "", "", "", "skip: " + j["skip"], sep="\t"); continue
        n = len(read_fasta(os.path.join(SUBS[j["fam"]], j["faa"]))); cols = int(float(j.get("median_length") or 0)) or 600; c = cpu_h(n, cols); place = "local" if c / 1.6 * 60 < LOCAL_MAX_MIN else "galaxy"; done = os.path.exists(prefix(j) + ".iqtree") and os.path.exists(prefix(j) + ".run.json")
        gal = st["jobs"].get(j["job"], {}).get("where") == "galaxy"
        state = "finished (skipped by run-local)" if done else ("HELD: " + j["held"]) if j.get("held") else "Galaxy job in the state file (not a local job)" if gal else f"to run: plan would place it on {place.upper() if place == 'galaxy' else place} (limit {LOCAL_MAX_MIN:g} min projected local)"
        if not done and not gal:
            _k = "held" if j.get("held") else place; njob[_k] = njob.get(_k, 0) + 1
            tot["held" if j.get("held") else "local" if place == "local" else "galaxy"] = tot.get("held" if j.get("held") else "local" if place == "local" else "galaxy", 0.0) + (c / 3.9 if place == "galaxy" and not j.get("held") else c / 1.6 * SLOWDOWN)
        print(j["job"], j["fam"], j["sid"], j["scope"], j["tier"], n, cols, round(c, 2), round(c / 1.6, 2), round(c / 1.6 * SLOWDOWN, 2), round(c / 3.9, 2), state, sep="\t")
    print(f"# Jobs that plan would place on Galaxy (projected local time >= {LOCAL_MAX_MIN:g} min): {tot.get('galaxy', 0.0):.1f} h Galaxy wall in total (4 slots, jobs one after the other); run-local never runs them; submit needs --galaxy for a family that is not of record.")
    print(f"# DRY RUN, nothing computed or written. Projected local wall time of the jobs to run: {tot['local']:.1f} h (2 threads, L14 cost fit x measured slowdown {SLOWDOWN}; fit error about a factor 1.7 either way); held jobs: {tot['held']:.1f} h if run locally.")
    print(f"# Jobs to run by placement (jobs already finished or already in the state file as Galaxy jobs are not counted): local {njob.get('local', 0)}, Galaxy {njob.get('galaxy', 0)}, held {njob.get('held', 0)}. "
          f"13-taxon labels without a job of their own ({FAMREG.REUSE_NOTE}): {len(reused)} ({', '.join(reused) or 'none'}).")
    print(f"# free memory now: {free_mb() and round(free_mb())} MB; state file {STATE} ({'exists' if os.path.exists(STATE) else 'not yet written'}); work folder {WORK}")
elif mode == "plan":
    FAMREG.refuse_overwrite([STATE], "--overwrite" in sys.argv, f"the stage-2 state file of {', '.join(FAMS)} (plan would re-plan its jobs)")
    FAMREG.preflight(FAMS, "l14_20 plan", memory=False)
    for j in jobs_wanted():
        if j.get("held"):
            J = st["jobs"].setdefault(j["job"], {}); J.update(j); J["where"] = "held"; save(); print(j["job"], "HELD:", j["held"]); continue
        J = st["jobs"].setdefault(j["job"], {}); J.update({k: v for k, v in j.items() if k not in J or k in ("faa", "skip", "reuse_of")})
        stale = [k for k in ("skip", "reuse_of") if k in J and k not in j]          # fix round (F5): a job that was skipped / reused under an earlier plan and now has an input of its own
        if stale:
            for k in stale:
                J.pop(k)
            DROPPED.setdefault(j["job"], set()).update(stale); print(j["job"], "leftover key(s) of an earlier plan removed:", ", ".join(stale), flush=True)
        SUB = SUBS[j["fam"]]; man = json.load(open(os.path.join(SUB, f"{j['fam']}_subsets_manifest.json")))["files_md5"]
        J["faa_path"] = os.path.join(SUB, j["faa"]); J["faa_md5"] = md5(J["faa_path"]); J["faa_md5_matches_manifest"] = J["faa_md5"] == man[j["faa"]]
        if j.get("skip"):
            save(); continue
        P = prefix(j)
        if not os.path.exists(P + ".prepare.json"):
            os.makedirs(os.path.dirname(P), exist_ok=True)
            r = subprocess.run([PY, os.path.join(HERE, "l14_10_tree_driver.py"), J["faa_path"], P, "--prepare-only", "--leaf-map", os.path.join(SUB, f"{j['fam']}_subset_leaf_map.tsv"),
                                "--subset-id", j["sid"], "--guide-tree", j["guide"]], capture_output=True, text=True)
            if r.returncode != 0:
                J["prepare_error"] = r.stderr[-400:]; save(); print(j["job"], "PREPARE FAILED", r.stderr[-300:]); continue
        pj = json.load(open(P + ".prepare.json")); J.update(n_seq=pj["n_input"], cols_kept=pj["cols_kept"], aln_columns=pj["aln_columns"], n_would_drop_build2_rule=pj["n_would_drop_build2_rule"])
        c = cpu_h(J["n_seq"], J["cols_kept"]); J["proj_cpu_h"] = round(c, 2); J["proj_local_min"] = round(c / 1.6 * 60, 1); J["proj_galaxy_h"] = round(c / 3.9, 2)
        if J.get("where") == "held":                       # 2026-12-01 (L58): a job held by an earlier plan and now allowed (--allow-over-cap) is placed again
            J.pop("where"); J.pop("held", None)
        J.setdefault("where", "local" if J["proj_local_min"] < LOCAL_MAX_MIN else "galaxy"); save()
        print(j["job"], J["n_seq"], J["cols_kept"], J["proj_local_min"], "min local |", J["proj_galaxy_h"], "h Galaxy ->", J["where"], flush=True)
    _now = {j["job"] for j in jobs_wanted()}; _old = sorted(k for k, v in st["jobs"].items() if k not in _now and v.get("fam") in FAMS)
    if _old:                                         # fix round (F5): jobs of an earlier plan whose subset is no longer a tree input of the current subset table: reported, never removed here
        print(f"WARNING: {len(_old)} job(s) of the state file are not jobs of the current subset table (subsets re-made since the earlier plan?): {', '.join(_old)}. They stay in the state file; "
              "run-local would still run the local ones: remove them from the state file, or plan into a new state (outputs.state_tag), before run-local.", flush=True)
    rows = sorted(st["jobs"].values(), key=lambda x: x["job"]); cols = ["job", "fam", "sid", "scope", "tier", "faa", "faa_md5", "faa_md5_matches_manifest", "skip", "n_seq", "aln_columns", "cols_kept",
                                                                         "n_would_drop_build2_rule", "proj_cpu_h", "proj_local_min", "proj_galaxy_h", "where"]
    if any(r.get("reuse_of") for r in rows):            # lane L64: column only when a 13-taxon label reuses a 17-taxon job (the TRIM / CTL plan table keeps its columns)
        cols.append("reuse_of")
    _r = [r["job"] for r in rows if r.get("reuse_of")]
    _g = [r for r in rows if r.get("where") == "galaxy" and not r.get("skip")]; _l = [r for r in rows if r.get("where") == "local" and not r.get("skip")]; _h = [r for r in rows if r.get("where") == "held"]
    print(f"PLAN: {len(_l)} local jobs ({sum(r.get('proj_local_min', 0) for r in _l) / 60 * SLOWDOWN:.1f} h projected with slowdown), {len(_g)} GALAXY jobs ({sum(r.get('proj_galaxy_h', 0) for r in _g):.1f} h Galaxy wall): {', '.join(r['job'] for r in _g) or 'none'}; held: {', '.join(r['job'] for r in _h) or 'none'}. "
          f"run-local runs the local jobs only; nothing is submitted to Galaxy by plan or run-local."
          + (f" 13-taxon labels without a job of their own ({FAMREG.REUSE_NOTE}): {', '.join(_r)}." if _r else ""), flush=True)
    with open(os.path.join(OUTRES, f"STAGE2_PLAN_{TAG}.tsv"), "w", encoding="utf-8", newline="\n") as f:
        f.write("\t".join(cols) + "\n"); [f.write("\t".join(str(r.get(c, "")) for c in cols) + "\n") for r in rows]

elif mode == "run-local":
    order = sorted([J for J in st["jobs"].values() if J.get("where") == "local" and not J.get("skip")], key=lambda x: x["proj_local_min"])
    _tj = [FAMREG.get(f)["tree_jobs"] for f in FAMS]; MIN_FREE = _arg("--min-free-mb", max([t.get("min_free_mb") or 0 for t in _tj]) or None); MAX_H = _arg("--max-hours", min([t["max_step_hours"] for t in _tj if t.get("max_step_hours")], default=None)); T0 = time.time()
    for J0 in order:
        if only and J0["job"] != only:
            continue
        if not (os.path.exists(prefix(J0) + ".iqtree") and os.path.exists(prefix(J0) + ".run.json")):          # 2026-12-01 (L58): memory stop and step budget, checked before every job that would start
            fm = free_mb()
            if MIN_FREE is not None and fm is not None and fm < float(MIN_FREE):
                print(time.strftime("%H:%M:%S"), f"STOP (memory): {fm:.0f} MB free < {float(MIN_FREE):.0f} MB before {J0['job']}; nothing started. Finished jobs are kept; run the same command again to continue.", flush=True); break
            if MAX_H is not None and (time.time() - T0) / 3600 + J0["proj_local_min"] / 60 * SLOWDOWN > float(MAX_H):
                print(time.strftime("%H:%M:%S"), f"STOP (step budget): {J0['job']} is projected at {J0['proj_local_min'] / 60 * SLOWDOWN:.1f} h and would pass {float(MAX_H):g} h of this call; run the same command again to continue.", flush=True); break
        st2 = json.load(open(STATE)); J = st2["jobs"][J0["job"]]
        if J.get("where") != "local" or (only and J["job"] != only):
            continue
        st["jobs"][J["job"]] = J
        P = prefix(J)
        if os.path.exists(P + ".iqtree") and os.path.exists(P + ".run.json"):
            continue
        print(time.strftime("%H:%M:%S"), "start", J["job"], J["n_seq"], "seq", J["proj_local_min"], "min projected", flush=True)
        J["local_started"] = time.strftime("%Y-%m-%d %H:%M:%S"); save()
        r = subprocess.run([PY, os.path.join(HERE, "l14_10_tree_driver.py"), J["faa_path"], P, "--leaf-map", os.path.join(SUBS[J["fam"]], f"{J['fam']}_subset_leaf_map.tsv"), "--subset-id", J["sid"],
                            "--guide-tree", J["guide"]], capture_output=True, text=True)
        J["local_rc"] = r.returncode; J["local_finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
        if r.returncode != 0:
            J["local_error"] = (r.stderr or r.stdout)[-400:]
        save(); print(time.strftime("%H:%M:%S"), "done", J["job"], "rc", r.returncode, flush=True)

elif mode == "submit":
    if NEEDS_GALAXY_FLAG and not GALAXY_FLAG:
        raise SystemExit(f"STOPPED: submit sends jobs to Galaxy; for a family that is not of record ({', '.join(FAMS)}) this needs the explicit flag --galaxy (author's go). Nothing was submitted.")
    for J in sorted(st["jobs"].values(), key=lambda x: -x.get("proj_cpu_h", 0)):
        if J.get("where") != "galaxy" or J.get("skip") or J.get("galaxy_job") or (only and J["job"] != only):
            continue
        P = prefix(J)
        r = subprocess.run([PY, os.path.join(HERE, "l14_09_galaxy_iqtree_run.py"), "submit", J["job"], P + ".trim.faa", "--mset", "JTT,JTTDCMut,LG,WAG,Q.pfam", "--seed", "20261129", "--tool", "3.1.3+galaxy1"],
                           capture_output=True, text=True)
        print(r.stdout.strip(), r.stderr[-300:], flush=True)
        m = re.search(r"submitted job (\S+)", r.stdout)
        if m:
            J["galaxy_job"] = m.group(1); J["galaxy_submitted"] = time.strftime("%Y-%m-%d %H:%M:%S"); save()

elif mode == "fetch":
    r = subprocess.run([PY, os.path.join(HERE, "l14_09_galaxy_iqtree_run.py"), "fetch", "--once"], capture_output=True, text=True); print(r.stdout[-3000:], r.stderr[-500:])

elif mode in ("validate", "stage-b4"):
    gst = json.load(open(os.path.join(OUTRES, "galaxy_runs_state_2026-11-29.json")))["runs"] if os.path.exists(os.path.join(OUTRES, "galaxy_runs_state_2026-11-29.json")) else {}
    def result_prefix(J_):
        """path prefix of the result files of a job: the stage-2 folder for a local job, the Galaxy download folder otherwise"""
        return prefix(J_) if J_.get("where") == "local" else os.path.join(GAL, J_["job"], J_["job"])
    rows = []
    for J in sorted(st["jobs"].values(), key=lambda x: x["job"]):
        row = dict(job=J["job"], subset=J["sid"], taxa=J["scope"], tier=J["tier"], n_input=J.get("n_seq", ""), where=J.get("where", ""), skip=J.get("skip", ""))
        if J.get("skip"):
            if J.get("reuse_of"):                  # lane L64: filled after the loop from the row of the 17-taxon job (one job, two labels)
                row["reuse_of"] = J["reuse_of"]
                J17 = st["jobs"].get(J["reuse_of"])
                if mode == "stage-b4" and J17 and not J17.get("skip") and J17.get("where") in ("local", "galaxy"):
                    P17 = result_prefix(J17); dst = B4 + "_13taxa"
                    copied = {}
                    for x in (".treefile", ".contree"):
                        if os.path.exists(P17 + x):
                            os.makedirs(dst, exist_ok=True); shutil.copyfile(P17 + x, os.path.join(dst, f"{J['sid']}_13taxa_T1{x}")); copied[f"{J['sid']}_13taxa_T1{x}"] = md5(P17 + x)
                    if copied:                     # fix round (F5): marker beside the copied trees, so that a reader of the 13-taxon tree folder can tell a reused 17-taxon tree
                        with open(os.path.join(dst, f"{J['sid']}_13taxa_T1.REUSED_17taxon_tree.json"), "w", encoding="utf-8") as f:
                            json.dump(dict(label=J["job"], reuse_of=J["reuse_of"], note=FAMREG.REUSE_NOTE, source_prefix=P17, files_md5=copied,
                                           meaning="these tree files are the 17-taxon tree of the same subset (its 13-taxon sequence set equals its 17-taxon set); they are not a second tree run"), f, indent=1)
            rows.append(row); continue
        if J["where"] == "local":
            P = prefix(J); row["program"] = "IQ-TREE 2.4.0 Windows, local, 2 threads"
        else:
            P = os.path.join(GAL, J["job"], J["job"]); g = gst.get(J["job"], {}); row["program"] = "IQ-TREE 3.1.3 (usegalaxy.org iuc/iqtree 3.1.3+galaxy1, 4 slots)"
            row["galaxy_job"] = g.get("job", ""); row["galaxy_state"] = g.get("state", "submitted, not fetched" if g else "not submitted")
        if not os.path.exists(P + ".iqtree") or not os.path.exists(P + ".treefile"):
            row["state"] = "no result yet"; rows.append(row); continue
        it = open(P + ".iqtree", encoding="utf-8", errors="replace").read()
        g_ = lambda rx: (re.search(rx, it, re.M) or [None, ""])[1]
        row.update(state="finished", model=g_(r"Best-fit model according to BIC: (\S+)"), lnL_ml=g_(r"Log-likelihood of the tree: (\S+)"), lnL_consensus=g_(r"Log-likelihood of consensus tree: (\S+)"),
                   RF_reported=g_(r"Robinson-Foulds distance between ML tree and consensus tree: (\d+)"), consensus_note="yes" if "Consensus tree has higher likelihood" in it else "",
                   wall_s=g_(r"Total wall-clock time used: ([0-9.]+)"), cpu_s=g_(r"Total CPU time used: ([0-9.]+)"), sites=g_(r"sequences with (\d+) amino-acid sites"),
                   version_line=it.splitlines()[0].strip())
        ml = parse_newick(open(P + ".treefile").read()); L = set(leaves(ml)); inp = set(read_fasta(J["faa_path"]))
        row["n_leaves"] = len(L); row["inputs_not_leaves"] = ";".join(sorted(inp - L)); row["leaves_not_inputs"] = ";".join(sorted(L - inp))
        Sml, A = splits(ml); lab = [parse_support(v) for v in Sml.values()]
        row["internal_splits"] = len(Sml); row["splits_with_both_supports"] = sum(1 for a, b in lab if a is not None and b is not None)
        hc = {k for k, v in Sml.items() if (lambda t: t[0] is not None and t[0] >= 80 and t[1] is not None and t[1] >= 95)(parse_support(v))}; row["splits_sh80_uf95"] = len(hc)
        if os.path.exists(P + ".contree"):
            Sc, Ac = splits(parse_newick(open(P + ".contree").read()))
            row["RF_computed"] = len(set(Sml) ^ set(Sc)); row["hc_splits_absent_from_consensus"] = len(hc - set(Sc))
        files = {x: md5(P + x) for x in (".treefile", ".contree", ".iqtree", ".log", ".ckp.gz", ".ufboot", ".splits.nex", ".aln.faa", ".trim.faa", ".trim_audit.tsv") if os.path.exists(P + x)}
        row["files_md5"] = json.dumps(files); row["path_prefix"] = P
        rj = P + ".run.json"
        if os.path.exists(rj):
            rr = json.load(open(rj)); row["peak_working_set_MB"] = rr.get("peak_working_set_MB", ""); row["driver_wall_s"] = rr.get("wall_s", "")
        gj = P + ".galaxy_job.json"
        if os.path.exists(gj):
            gg = json.load(open(gj)); row["galaxy_metrics"] = json.dumps({k: gg["metrics"].get(k) for k in ("runtime_seconds", "memory.peak", "galaxy_slots") if k in gg.get("metrics", {})}); row["log_chars"] = gg.get("log_chars")
        rows.append(row)
        if mode == "stage-b4":
            EXCL = set(sys.argv[sys.argv.index("--exclude") + 1].split(",")) if "--exclude" in sys.argv else set()
            dst = {("T1", "17"): B4, ("T2", "17"): B4 + "_T2", ("T1", "13"): B4 + "_13taxa"}.get((J["tier"], J["scope"]))
            if dst and not (dst == B4 and J["sid"] in EXCL):
                os.makedirs(dst, exist_ok=True)
                for x in (".treefile", ".contree"):
                    if os.path.exists(P + x):
                        shutil.copyfile(P + x, os.path.join(dst, f"{J['sid']}_{J['scope']}taxa_{J['tier']}{x}"))
    byjob = {r["job"]: r for r in rows}
    for r in rows:                                   # lane L64: a 13-taxon label that reuses the 17-taxon job shows that job's result, said in `state`
        src = byjob.get(r.get("reuse_of", ""))
        if src is not None:
            keep = {k: r.get(k) for k in ("job", "taxa", "skip", "reuse_of")}
            r.update({k: v for k, v in src.items() if k not in keep}); r.update(keep)
            r["state"] = (src.get("state") or "no result yet") + f" (result of {r['reuse_of']} reused: {FAMREG.REUSE_NOTE})"
    cols = ["job", "subset", "taxa", "tier", "n_input", "n_leaves", "inputs_not_leaves", "leaves_not_inputs", "where", "program", "version_line", "galaxy_job", "galaxy_state", "state", "skip", "model", "sites",
            "lnL_ml", "lnL_consensus", "consensus_note", "RF_reported", "RF_computed", "internal_splits", "splits_with_both_supports", "splits_sh80_uf95", "hc_splits_absent_from_consensus",
            "wall_s", "cpu_s", "driver_wall_s", "peak_working_set_MB", "galaxy_metrics", "log_chars", "path_prefix", "files_md5"] + (["reuse_of"] if any(r.get("reuse_of") for r in rows) else [])
    with open(os.path.join(OUTRES, f"STAGE2_TREES_{TAG}.tsv"), "w", encoding="utf-8", newline="\n") as f:
        f.write("\t".join(cols) + "\n"); [f.write("\t".join(str(r.get(c, "")) for c in cols) + "\n") for r in rows]
    for r in rows:
        print(r["job"], r.get("state", r.get("skip")), r.get("where"), r.get("model", ""), r.get("lnL_ml", ""), r.get("RF_computed", ""), r.get("hc_splits_absent_from_consensus", ""), r.get("wall_s", ""))

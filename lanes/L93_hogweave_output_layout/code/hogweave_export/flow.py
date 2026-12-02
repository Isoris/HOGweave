"""`python -m hogweave_export run`: the whole flow as ONE entry point, stage after stage, ending with the export.

An ORCHESTRATOR over the existing lane packages: no stage is rewritten. Stages 1 and 9 are run by this package; stages 2-7 are
subprocess calls of the lane scripts from a PINNED, lane-local copy of the code (paths file: flow.pinned_code; made by
make_pin.py), the command chain that lane L90 ran for its check families. Stage 8 (locus maps, tree pages) stays manual.
What was executed from this entry point, and when, is in WIRED below and in the state file of every run.

Run directory: <out_root>/_flow_runs/<run id>/ with flow_state.json (resumable: a finished stage is never redone;
--from-stage / --to-stage), logs/ (one log per command), b4/ and hogweave/ (outputs of stages 6 and 7).
A new run is labelled 'check run, not of record' unless its id is the record's."""
import os, sys, json, math, time, glob, datetime, subprocess
from collections import defaultdict
from . import util as U, VERSION, sources as SRC

# ln(wall seconds) = c0 + c1 ln(sequences) + c2 ln(alignment patterns): fit of lane L14 on 98 local IQ-TREE runs with 2 threads
COST = dict(c=(-8.827286456298097, 2.049920217431447, 1.0270150890057335), n_range=(23, 409), source="L14 COST_MODEL_fit_2026-11-29.json, local_wall_2threads (98 runs, r2 0.76, rmse of ln 0.59)")
ASSUMED_PATTERNS = 400
# state of the wiring, per stage (updated by hand from the state files of the validation runs; see RESULTS\VALIDATION_orchestrator_*.tsv)
WIRED = {1: "executed from this entry point (record inputs; tiny fixture)", 2: "see the validation table", 3: "see the validation table", 4: "input stage (no command)",
         5: "see the validation table", 6: "see the validation table", 7: "see the validation table", 8: "manual: never executed from this entry point", 9: "executed from this entry point (run of record, check runs, tiny fixture)"}


def stages(P, fam, run_label, pin, rd, trees_dir=None):
    """the stage list with the lane commands (templates of lane L90's chain l90_cys_chain.sh)"""
    L08 = os.path.join(pin, "L08_copy_catalogue_hog_graph", "code"); L13 = os.path.join(pin, "L13_orthogroup_HOG_inputs_inventory", "code")
    L14 = os.path.join(pin, "L14_tree_rebuild_TRIM_CTL", "code"); L35 = os.path.join(pin, "L35_HOGweave_cluster_matrices_network", "code")
    L90 = os.path.join(P["WL"], "L90_locus_maps_and_hogweave_more_families", "code"); L88 = os.path.join(P["WL"], "L88_family_trees_for_SI", "code")
    py = [sys.executable, "-X", "utf8", "-B"]          # the interpreter that runs this package, not the first python of PATH
    b4root = os.path.join(rd, "b4"); b4 = os.path.join(b4root, run_label)
    trees = trees_dir or "{WORK_ROOT}\\b4_trees"
    return [
        dict(n=1, name="read the OrthoFinder result", by="this package (from-orthofinder)", cmds=[], internal="orthofinder", expects="orthogroup_clusters_all/tables/orthogroup_clusters.tsv, orthogroup_presence_absence.tsv"),
        dict(n=2, name="family / orthogroup universe (family definition)", by="gfcgraph family definition file (<FAM>.family.json in the pin) + l13_extend.py",
             cmds=[(L13, py + ["l13_extend.py", "--family", fam, "--min-free-mb", "700"])], expects=f"pin L13 RESULTS/{fam}_GROUPS_<date>.tsv"),
        dict(n=3, name="candidate table and physical clusters by the distance rule", by="gfcgraph validation steps (cut_family_fixtures, cut_pangenes, cut_domains, b2_family_repertoire, cut_7sp_trees, b5_og_network_subsets)",
             cmds=[(L08, py + ["validation/cut_family_fixtures.py", "--family", fam, "--l13-table", "{L13_TABLE}"]), (L08, py + ["validation/cut_pangenes.py", "--family", fam]), (L08, py + ["validation/cut_domains.py", "--family", fam]),
                   (L08, py + ["validation/b2_family_repertoire.py", "--family", fam, "--min-free-mb", "700"]), (L08, py + ["validation/cut_7sp_trees.py", "--family", fam]),
                   (L08, py + ["validation/b5_og_network_subsets.py", "--family", fam, "--min-free-mb", "700"])], expects=f"pin L08 RESULTS/tree_inputs_<tag>/subsets/*.faa, {fam}_candidates.tsv"),
        dict(n=4, name="positional correspondence between the haplotypes", by="existing tables (GENESPACE on orthogroups: W32 pair table; one-to-one pairs of lane L07)", cmds=[], expects=P.get("positional_pairs", "")),
        dict(n=5, name="alignments + trees per subset (IQ-TREE; one tree at a time; memory gate)", by="l14_20_stage2.py plan / run-local (repeated until validate reports no job left; at most 40 rounds) / validate / stage-b4",
             cmds=[(L14, py + ["l14_20_stage2.py", "plan", "--family", fam])], loop=dict(cwd=L14, run=py + ["l14_20_stage2.py", "run-local", "--family", fam, "--min-free-mb", "700", "--max-hours", "0.5"],
                                                                                       check=py + ["l14_20_stage2.py", "validate", "--family", fam], pending="no result yet", after=py + ["l14_20_stage2.py", "stage-b4", "--family", fam], max_rounds=40),
             expects="<work root of the family definition>\\b4_trees\\<subset>_17taxa_T1.treefile"),
        dict(n=6, name="tree groups and residual groups", by="gfcgraph validation/b4_rebuilt_trees.py (family as a parameter: gfcgraph >= 0.7.2; pin = 0.7.3)",
             cmds=[(L08, py + ["validation/b4_rebuilt_trees.py", "--family", fam, "--trees-dir", trees, "--label", run_label, "--out-root", b4root])], expects=b4 + f"\\B4_end_to_end_{fam}.tsv, B4_copies_{fam}.tsv"),
        dict(n=7, name="cluster x group matrices, components, T = M + U + D + R", by="hogweave run_hogweave.py (pinned copy)",
             cmds=[(L35, py + ["run_hogweave.py", "--run-dir", b4, "--families", fam, "--out", os.path.join(rd, "hogweave"), "--summary-out", os.path.join(rd, "hogweave_summary")])], expects=os.path.join(rd, "hogweave") + f"\\<label>\\{fam}\\locus_membership_{fam}_*.tsv"),
        dict(n=8, name="figures per family and component (locus maps, tree pages)", by="l90_locus_maps_record.py maps / merge (fc10 renderer); l88_family_trees_b.py",
             cmds=[(L90, [sys.executable, "-B", "-X", "utf8", "l90_locus_maps_record.py", "maps", "--family", fam]), (L88, [sys.executable, "-B", "-X", "utf8", "l88_family_trees_b.py", "--family", fam, "--b4", b4])], manual=1,
             expects="INDEX_locus_maps_<FAM>_*.tsv, SuppFig_tree_<FAM>_* (environment variables of lane L90 set by hand); cluster cards are drawn in stage 9"),
        dict(n=9, name="export + CHECKS (this package)", by="this package (export; for a flow run: tables, folders and cards from the b4 and hogweave folders of the run directory)", cmds=[], internal="export", expects="HOGweave_out/<record>/check_runs_not_of_record/<run>/ ..."),
    ]


def free_mb():
    from .cli import free_gb
    return free_gb() * 1024


def label_plan(P, log, out):
    """--dry-run --all-labels: per family label, orthogroups, copies, sequences of the 17 species, trees expected, time and memory estimates"""
    cat = P["runs"][P["default_run"]].get("catalogue") or {}
    mem = U.read_tsv(cat["membership"])
    ogs = defaultdict(set); cop = defaultdict(set); name = {}
    for r in mem:
        name[r["gfc_id"]] = r["fam"]; cop[r["gfc_id"]].add((r["hap"], r["gid"]))
        for og in r.get("og", "").replace(",", ";").split(";"):
            if og.strip().startswith("OG"):
                ogs[r["gfc_id"]].add(og.strip())
    size = {}
    with open(P["orthofinder"]["orthogroups"], encoding="utf-8") as fh:
        fh.readline()
        for l in fh:
            p = l.rstrip("\n").split("\t"); size[p[0]] = sum(len([x for x in c.split(",") if x.strip()]) for c in p[1:])
    rows = []
    c0, c1, c2 = COST["c"]
    for lab in sorted(ogs.keys() | cop.keys()):
        ss = sorted((size.get(o, 0) for o in ogs[lab]), reverse=True)
        trees = [s for s in ss if s >= 4]; skipped = len(ss) - len(trees)
        secs = sum(math.exp(c0 + c1 * math.log(s) + c2 * math.log(ASSUMED_PATTERNS)) for s in trees)
        big = max(ss) if ss else 0
        if big > 1200:
            feas = "needs more than this machine as one tree (largest orthogroup over 1,200 sequences): subset cutting of stage 3 decides; estimate not valid"
        elif big > COST["n_range"][1]:
            feas = "largest tree outside the fitted range (over 409 sequences): estimate extrapolated; run on Galaxy or expect hours"
        elif secs > 4 * 3600:
            feas = "feasible locally in more than one 4-h step"
        else:
            feas = "feasible locally"
        rows.append(dict(family_id=lab, family_name=name.get(lab, ""), copies_Gar_Mac=len(cop[lab]), n_orthogroups=len(ogs[lab]), sequences_17_species=sum(ss), largest_orthogroup_sequences=big,
                         trees_expected_one_per_orthogroup=len(trees), orthogroups_skipped_fewer_than_4_sequences=skipped, tree_time_estimate_h="%.2f" % (secs / 3600), memory_note="IQ-TREE peak rises with sequences x patterns; gate 700 MB free before each tree; one tree at a time",
                         feasibility=feas))
    rows.sort(key=lambda r: -float(r["tree_time_estimate_h"]))
    f = os.path.join(out, "PLAN_all_family_labels_DRY_RUN.tsv")
    U.write_tsv(f, rows, list(rows[0].keys()), [f"{VERSION}; dry-run plan for every family label; NOTHING WAS RUN", "definition used for the plan: the label's own orthogroups (minimal definition, no Pfam-class widening); one tree per orthogroup with >= 4 sequences (the subset cutting of stage 3 can merge or split orthogroups: the number of trees is an expectation, not a count)",
                                                f"time: ln(wall s) = {c0:.3f} + {c1:.3f} ln(sequences) + {c2:.3f} ln(patterns), {COST['source']}; patterns ASSUMED {ASSUMED_PATTERNS} for every tree (fitted range 98-1,528); valid for 23-409 sequences; error factor about e^0.59 = 1.8 either way",
                                                "tree time only: stages 2, 3, 6, 7 add minutes per family; locus maps about 15 s per page"])
    tot = sum(float(r["tree_time_estimate_h"]) for r in rows)
    log(f"plan for {len(rows)} family labels -> {f}")
    log(f"  trees expected {sum(r['trees_expected_one_per_orthogroup'] for r in rows)}; tree time, all labels, one at a time: about {tot:.0f} h (assumptions in the file header)")
    return 0


def _run(cmd, cwd, logf, log):
    """one lane command: memory gate (700 MB), the lane steps' own memory stop (exit 3) waited for at most 20 times, no blind retry of a failure"""
    waits = 0
    while True:
        if free_mb() < 700:
            waits += 1
            if waits > 20:
                raise RuntimeError("memory gate: less than 700 MB free after 20 waits of 30 s")
            time.sleep(30); continue
        with open(logf, "a", encoding="utf-8") as fh:
            fh.write(f"\n$ cd {cwd} && {' '.join(cmd)}   [{datetime.datetime.now().isoformat(timespec='seconds')}]\n"); fh.flush()
            p = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding="utf-8", errors="replace")
            fh.write(p.stdout or "")
        if p.returncode == 3 and waits < 20:
            waits += 1; time.sleep(30); continue
        if p.returncode != 0:
            raise RuntimeError(f"exit code {p.returncode}: {' '.join(cmd)} (not retried; log {logf})")
        return p.stdout or ""


def main(P, a, log):
    fl = P.get("flow", {})
    pin = fl.get("pinned_code", "")
    root = os.path.join(a.out or P["out_root"], "_flow_runs")
    if a.all_labels:
        os.makedirs(root, exist_ok=True)
        return label_plan(P, log, root)
    fam = a.family_id or (a.family or "").split(",")[0] or "TRIM"
    run_id = a.run or P["default_run"]
    record = run_id == P["default_run"] and not a.family_from_orthogroups and not a.family_id
    label = run_id if record else (a.run if (a.run and a.run not in P["runs"]) else f"FLOW_{fam}_{datetime.date.today().isoformat()}")
    kind = "run of record" if record else "check run, not of record"
    rd = os.path.join(root, label); sf = os.path.join(rd, "flow_state.json")
    st = U.read_json(sf) if os.path.exists(sf) else dict(run=label, kind=kind, family=fam, created=datetime.datetime.now().isoformat(timespec="seconds"), tool=VERSION, pinned_code=pin, stages={})
    S = stages(P, fam, label, pin or "<pinned code: set flow.pinned_code in the paths file>", rd, getattr(a, "trees_dir", None))
    log(f"\nflow run {label} ({kind}); family {fam}; run directory {rd}\npinned code: {pin or 'NOT SET'} ({fl.get('pinned_note', '')})")
    log("entry points (minimum inputs): (1) OrthoFinder result + GFF3 -> stages 1-3 (clusters, orthogroup tables); (2) + genome / protein FASTA -> sequences, maps; (3) + trees or the tree stage -> tree groups, matrices, T = M + U + D + R; (4) an existing HOGweave run directory -> stage 9 only (how the run of record is exported)")
    for s in S:
        done = st["stages"].get(str(s["n"]), {}).get("state") == "finished"
        inr = a.from_stage <= s["n"] <= a.to_stage
        log(f"\n  stage {s['n']}: {s['name']}\n     run by: {s['by']}\n     executed from this entry point: {WIRED[s['n']]}\n     expected outputs: {s['expects']}\n     this call: " + ("already finished (not redone)" if done else "in range" if inr else "outside --from-stage / --to-stage"))
        for cwd, cmd in s["cmds"]:
            log(f"     $ cd {cwd} && " + " ".join(cmd))
        if s.get("loop"):
            lp = s["loop"]; log(f"     $ cd {lp['cwd']} && " + " ".join(lp["run"]) + f"   (repeated while `validate` prints '{lp['pending']}', at most {lp['max_rounds']} rounds)\n     $ " + " ".join(lp["after"]))
    if a.family_from_orthogroups:
        ogs = [x for x in a.family_from_orthogroups.split(",") if x]
        d = dict(family=fam, definition="minimal: the label's own orthogroups only, no Pfam-class widening (the verifier of lane L90 showed that the Pfam route pulls in other families)", orthogroups=ogs, orthofinder=P["orthofinder"]["orthogroups"],
                 note="the conversion into the gfcgraph family definition (<FAM>.family.json) is manual: the 0.7.3 definition schema has no orthogroups-only route (its l13 step needs a Pfam rule)")
        log(f"\n  minimal family definition for {fam}: orthogroups {', '.join(ogs)}" + ("" if a.dry_run else f" -> {os.path.join(rd, fam + '.minimal_definition.json')}"))
        if not a.dry_run:
            os.makedirs(rd, exist_ok=True); U.write_json(os.path.join(rd, fam + ".minimal_definition.json"), d)
    if a.dry_run:
        from .cli import plan
        plan(P, run_id, P["runs"].get(run_id, {"units": [], "kind": kind}), a)
        log("\ndry run: nothing was started"); return 0
    os.makedirs(os.path.join(rd, "logs"), exist_ok=True)
    famdef = os.path.join(pin, "L08_copy_catalogue_hog_graph", "code", "families", fam + ".family.json")
    work_root = U.read_json(famdef).get("outputs", {}).get("work_root", "") if os.path.exists(famdef) else ""

    def fill(cmd):
        out = []
        for x in cmd:
            if "{L13_TABLE}" in x:
                t = U.newest(os.path.join(pin, "L13_orthogroup_HOG_inputs_inventory", "RESULTS", f"{fam}_GROUPS_*.tsv"))
                if not t:
                    raise RuntimeError(f"no {fam}_GROUPS_*.tsv in the pin: stage 2 has to run first")
                x = x.replace("{L13_TABLE}", t)
            out.append(x.replace("{WORK_ROOT}", work_root))
        return out
    for s in S:
        k = str(s["n"])
        if not (a.from_stage <= s["n"] <= a.to_stage) or st["stages"].get(k, {}).get("state") == "finished":
            continue
        t0 = time.time(); rec = dict(name=s["name"], started=datetime.datetime.now().isoformat(timespec="seconds"), commands=[], free_memory_mb_at_start=int(free_mb()))
        logf = os.path.join(rd, "logs", f"stage{s['n']}.log")
        try:
            if s.get("internal") == "orthofinder":
                from . import ofclusters
                ofclusters.main(P, a, log); rec["state"] = "finished"
                rec["inputs"] = [dict(path=P["orthofinder"]["orthogroups"], md5=U.md5_cached(P["orthofinder"]["orthogroups"]))]
            elif s.get("internal") == "export":
                from .cli import export_run
                if record:
                    nf = export_run(P, run_id, P["runs"][run_id], a)
                else:
                    b4 = os.path.join(rd, "b4", label); hw = U.newest(os.path.join(rd, "hogweave", "*" + label + "*", fam)) or os.path.join(rd, "hogweave", "CHECK_" + label, fam)
                    if not os.path.exists(os.path.join(b4, f"B4_end_to_end_{fam}.tsv")):
                        raise RuntimeError(f"no B4 tables in {b4}: stage 6 has to run first")
                    run = dict(kind="check run, not of record", top_folder="check_runs_not_of_record", rules={"cluster_rule": "gap 500 kb, minimum 3 members", "view": "inclusive_gap500kb_min3", "note": f"flow run {label} of hogweave_export (pinned code {os.path.basename(pin)})"},
                               units=[dict(id=fam, name=f"{fam} (flow run, check run)", labels=[], b4_dir=b4, hogweave_dir=hw)])
                    a.no_data = True
                    nf = export_run(P, label, run, a)
                rec["state"] = "finished" if nf == 0 else "finished with failing checks"; rec["checks_failed"] = nf
            elif s.get("manual"):
                rec["state"] = "not run"; rec["reason"] = "manual stage (never executed from this entry point)"
            elif not s["cmds"]:
                rec["state"] = "finished"; rec["reason"] = "input stage: tables read by later stages"
            elif not getattr(a, "execute_lane_stages", False) or not pin or not os.path.isdir(pin):
                rec["state"] = "not run"; rec["reason"] = "lane stages are started only with --execute-lane-stages and a pinned code copy (flow.pinned_code)"
            else:
                for cwd, cmd in s["cmds"]:
                    c = fill(cmd); rec["commands"].append(" ".join(c)); _run(c, cwd, logf, log)
                if s.get("loop"):
                    lp = s["loop"]; rounds = 0
                    while lp["pending"] in _run(fill(lp["check"]), lp["cwd"], logf, log):
                        rounds += 1
                        if rounds > lp["max_rounds"]:
                            raise RuntimeError(f"tree jobs still pending after {lp['max_rounds']} rounds of run-local: stopped (no endless retry); see {logf}")
                        _run(fill(lp["run"]), lp["cwd"], logf, log)
                    _run(fill(lp["after"]), lp["cwd"], logf, log); rec["tree_rounds"] = rounds
                    rec["commands"] += [" ".join(lp["run"]) + f" x{rounds}", " ".join(lp["after"])]
                rec["state"] = "finished"
        except Exception as ex:          # a failing stage ends the run; the state file says where
            rec["state"] = "FAILED"; rec["reason"] = str(ex)[:600]
        rec["seconds"] = round(time.time() - t0, 1); st["stages"][k] = rec
        U.write_json(sf, st)
        log(f"stage {s['n']}: {rec['state']} in {rec['seconds']} s" + (f" ({rec.get('reason', '')})" if rec.get("reason") else ""))
        if rec["state"] == "FAILED":
            return 1
    return 0

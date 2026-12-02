"""L14 step 09 (2026-11-29): Galaxy submission path for the stage-2 trees (usegalaxy.org, iuc/iqtree; default 3.1.3+galaxy1 = the build-2 tool of TRIM / CTL).
Resumable through a state file: 'submit' uploads one alignment and starts one IQ-TREE job (ModelFinder restricted with --mset, BIC, 1000 UFBoot with the
bootstrap trees written (wbtl), 1000 SH-aLRT, fixed seed, optional starting tree); 'fetch' downloads every output of finished jobs (treefile, consensus tree,
iqtree report, splits, UFBoot trees, mldist, bionj) plus the job's stdout as the IQ-TREE log (the wrapper has no .log output; the full stdout is fetched
from the job console endpoint when the server provides it, else the job record's stdout, whose length is recorded) and the job metrics; md5 of each file.
History: 'L14_tree_rebuild_TRIM_CTL_2026-11-29' routed to the scratch store (30-day; download promptly). Key read from ~/.galaxy/usegalaxy.org.key, never printed.
Alignment headers must match ^[A-Za-z0-9_|.]+$ (checked before upload).
usage: python l14_09_galaxy_iqtree_run.py submit <label> <alignment.faa> [--mset JTT,JTTDCMut,LG,WAG,Q.pfam] [--seed 20261129] [--start-tree t.nwk] [--model M] [--tool VERSION]
       python l14_09_galaxy_iqtree_run.py fetch [--once]      (outputs to D:/_WL_tree_rebuild_TRIM_CTL_2026-11-29/galaxy_runs/<label>/)"""
import os, sys, json, time, re, hashlib, argparse
from bioblend.galaxy import GalaxyInstance
sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
STATE = os.path.join(HERE, "..", "RESULTS", "galaxy_runs_state_2026-11-29.json")
OUT = "D:/_WL_tree_rebuild_TRIM_CTL_2026-11-29/galaxy_runs"
HNAME = "L14_tree_rebuild_TRIM_CTL_2026-11-29"
gi = GalaxyInstance("https://usegalaxy.org", key=open(os.path.expanduser("~/.galaxy/usegalaxy.org.key")).read().strip())
st = json.load(open(STATE)) if os.path.exists(STATE) else {"history": None, "runs": {}}
save = lambda: json.dump(st, open(STATE, "w"), indent=1)

def md5(p):
    h = hashlib.md5(); h.update(open(p, "rb").read()); return h.hexdigest()

def history():
    if not st["history"]:
        ex = [x for x in gi.histories.get_histories(name=HNAME) if not x.get("deleted")]
        h = ex[0] if ex else gi.histories.create_history(HNAME)
        try:
            gi.histories._put(payload={"preferred_object_store_id": "corral4-scratch"}, id=h["id"])
        except Exception as e:
            print("scratch routing not set:", str(e)[:120])
        st["history"] = h["id"]; save()
    return st["history"]

ap = argparse.ArgumentParser(); ap.add_argument("mode"); ap.add_argument("label", nargs="?"); ap.add_argument("aln", nargs="?")
ap.add_argument("--mset", default="JTT,JTTDCMut,LG,WAG,Q.pfam"); ap.add_argument("--seed", default="20261129"); ap.add_argument("--start-tree"); ap.add_argument("--model")
ap.add_argument("--tool", default="3.1.3+galaxy1"); ap.add_argument("--once", action="store_true")
a = ap.parse_args()

if a.mode == "submit":
    if a.label in st["runs"]:
        sys.exit(f"{a.label} already submitted: {st['runs'][a.label]['job']}")
    bad = [l for l in open(a.aln, encoding="utf-8") if l.startswith(">") and not re.match(r"^>[A-Za-z0-9_|.]+\s*$", l)]
    if bad:
        sys.exit(f"header check failed: {bad[:3]}")
    H = history(); TOOL = f"toolshed.g2.bx.psu.edu/repos/iuc/iqtree/iqtree/{a.tool}"
    up = gi.tools.upload_file(a.aln, H, file_name=os.path.basename(a.aln), file_type="fasta"); did = up["outputs"][0]["id"]
    inp = {"general_options|s": {"src": "hda", "id": did}, "general_options|seqtype": "AA", "general_options|seed": a.seed,
           "tree_parameters|single_branch|alrt": "1000", "bootstrap_parameters|ultrafast_bootstrap|ufboot": "1000",
           "bootstrap_parameters|ultrafast_bootstrap|wbtl": "true"}
    if a.model:
        inp.update({"modelling_parameters|automatic_model|cond_model|opt_custommodel": "true", "modelling_parameters|automatic_model|cond_model|m": a.model})
    else:
        inp.update({"modelling_parameters|automatic_model|cond_model|opt_custommodel": "false", "modelling_parameters|automatic_model|cond_model|m": "MFP",
                    "modelling_parameters|automatic_model|mset": a.mset, "modelling_parameters|automatic_model|merit": "BIC"})
    if a.start_tree:
        tu = gi.tools.upload_file(a.start_tree, H, file_name=os.path.basename(a.start_tree), file_type="newick")
        inp["general_options|t"] = {"src": "hda", "id": tu["outputs"][0]["id"]}
    r = gi.tools.run_tool(H, TOOL, inp)
    st["runs"][a.label] = {"alignment": os.path.abspath(a.aln), "alignment_md5": md5(a.aln), "input": did, "tool": TOOL, "params": {k: v for k, v in inp.items() if not isinstance(v, dict)},
                           "job": r["jobs"][0]["id"], "outputs": {o["output_name"]: o["id"] for o in r["outputs"]}, "submitted": time.strftime("%Y-%m-%d %H:%M:%S")}
    save(); print(a.label, "submitted job", r["jobs"][0]["id"], "outputs", list(st["runs"][a.label]["outputs"]))

elif a.mode == "fetch":
    EXT = {"treefile": "treefile", "consensus_tree": "contree", "iqtree": "iqtree", "splits": "splits.nex", "ufboot_out": "ufboot", "mldist": "mldist", "bionj": "bionj"}
    while True:
        pending = 0
        for lab, r in st["runs"].items():
            if r.get("fetched"):
                continue
            jb = gi.jobs.show_job(r["job"], full_details=True); s = jb["state"]
            if s in ("ok", "error"):
                d = f"{OUT}/{lab}"; os.makedirs(d, exist_ok=True); files = {}
                for name, did in r["outputs"].items():
                    if name not in EXT:
                        continue
                    ds = gi.datasets.show_dataset(did)
                    if ds.get("state") == "ok" and (ds.get("file_size") or 0) > 0:
                        p = f"{d}/{lab}.{EXT[name]}"; gi.datasets.download_dataset(did, file_path=p, use_default_filename=False); files[EXT[name]] = md5(p)
                log = jb.get("tool_stdout") or jb.get("stdout") or ""; src = "job record stdout"
                try:
                    co = gi.make_get_request(f"{gi.url}/jobs/{r['job']}/console_output", params={"stdout_position": 0, "stdout_length": 50_000_000, "stderr_position": 0, "stderr_length": 1_000_000})
                    if co.status_code == 200:
                        j = co.json(); full = j.get("stdout") or ""
                        if len(full) > len(log):
                            log = full; src = "jobs/<id>/console_output"
                except Exception as e:
                    src += f" (console_output not available: {str(e)[:60]})"
                open(f"{d}/{lab}.log", "w", encoding="utf-8").write(log); files["log"] = md5(f"{d}/{lab}.log")
                open(f"{d}/{lab}.stderr.txt", "w", encoding="utf-8").write(jb.get("tool_stderr") or jb.get("stderr") or "")
                try:
                    met = gi.jobs.get_metrics(r["job"])
                except Exception:
                    met = []
                json.dump({"job": r["job"], "state": s, "tool": jb.get("tool_id"), "command_line": jb.get("command_line"), "create_time": jb.get("create_time"),
                           "update_time": jb.get("update_time"), "metrics": {m["name"]: m["value"] for m in met}, "log_source": src, "log_chars": len(log)},
                          open(f"{d}/{lab}.galaxy_job.json", "w"), indent=1)
                r.update(fetched=time.strftime("%Y-%m-%d %H:%M:%S"), state=s, files_md5=files, log_source=src, log_chars=len(log)); save()
                print(lab, s, "fetched", sorted(files), "log", src, len(log), flush=True)
            elif s in ("deleted", "deleted_new", "paused", "failed"):
                r.update(fetched="no", state=s); save(); print(lab, "STOP", s, flush=True)
            else:
                pending += 1; print(lab, s, flush=True)
        if pending == 0 or a.once:
            break
        time.sleep(300)

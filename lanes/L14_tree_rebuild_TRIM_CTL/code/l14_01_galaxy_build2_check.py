"""L14 step 01 (2026-11-29): check whether the usegalaxy.org history of build 2 (family_trees_large_2026-11-01, scratch store) still holds the
consensus tree (.contree) and other IQ-TREE outputs of the C-type lectin (c_type_lectin_domain) and TRIM16-like (ubiquitin_protein_ligase_trim16_like) jobs,
and download the consensus trees + job stdout/stderr (IQ-TREE log text) when present. Read-only on Galaxy (no job is run, nothing deleted).
Key read from ~/.galaxy/usegalaxy.org.key, never printed. Dataset ids from F:/data/galaxy_api/family_trees_large_state.json.
Outputs: ../RESULTS/galaxy_build2_download/<slug>.<output>.{nwk,txt} + galaxy_check_2026-11-29.json
usage: python l14_01_galaxy_build2_check.py"""
import os, sys, json
from bioblend.galaxy import GalaxyInstance
sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "RESULTS", "galaxy_build2_download"); os.makedirs(OUT, exist_ok=True)
st = json.load(open("F:/data/galaxy_api/family_trees_large_state.json"))
gi = GalaxyInstance("https://usegalaxy.org", key=open(os.path.expanduser("~/.galaxy/usegalaxy.org.key")).read().strip())
rep = {"history": st["history"]}
try:
    h = gi.histories.show_history(st["history"])
    rep["history_state"] = {k: h.get(k) for k in ("name", "deleted", "purged", "update_time", "size", "preferred_object_store_id")}
except Exception as e:
    rep["history_state"] = "error: " + str(e)[:200]
for slug in ("c_type_lectin_domain", "ubiquitin_protein_ligase_trim16_like"):
    j = st["jobs"][slug]; r = {"job": j["job"]}
    try:
        jb = gi.jobs.show_job(j["job"], full_details=True)
        r["job_state"] = jb.get("state"); r["tool_id"] = jb.get("tool_id"); r["command_line"] = jb.get("command_line")
        for k in ("stdout", "stderr", "tool_stdout", "tool_stderr"):
            v = jb.get(k) or ""
            if v:
                open(os.path.join(OUT, f"{slug}.job_{k}.txt"), "w", encoding="utf-8").write(v)
            r[k + "_chars"] = len(v)
        try:
            r["metrics"] = gi.jobs.get_metrics(j["job"])
        except Exception as e:
            r["metrics"] = "error: " + str(e)[:120]
    except Exception as e:
        r["job_state"] = "error: " + str(e)[:200]
    outs = {}
    for name, did in j["outputs"].items():
        o = {"id": did}
        try:
            d = gi.datasets.show_dataset(did)
            o.update({k: d.get(k) for k in ("state", "deleted", "purged", "file_size", "name", "extension")})
            if name in ("consensus_tree", "splits") and d.get("state") == "ok" and not d.get("purged"):
                ext = "nwk" if name == "consensus_tree" else "splits.nex"
                p = os.path.join(OUT, f"{slug}.{name}.{ext}")
                gi.datasets.download_dataset(did, file_path=p, use_default_filename=False)
                o["downloaded_to"] = os.path.abspath(p)
        except Exception as e:
            o["error"] = str(e)[:200]
        outs[name] = o
    r["outputs"] = outs; rep[slug] = r
json.dump(rep, open(os.path.join(OUT, "galaxy_check_2026-11-29.json"), "w"), indent=1, default=str)
print(json.dumps(rep, indent=1, default=str)[:6000])

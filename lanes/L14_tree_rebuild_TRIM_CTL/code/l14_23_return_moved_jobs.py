"""L14 (2026-11-29 ~20:50): return to local the jobs moved to Galaxy at 19:25 that Galaxy has not started yet (state 'new' after ~80 min in the
account queue: 3 running, 24 waiting), as the coordinator's rule assigns them (projected < 20 min local). Their Galaxy jobs are cancelled
(own jobs only) and marked in galaxy_runs_state as 'cancelled: returned to local'. Jobs already running on Galaxy stay there.
usage: python l14_23_return_moved_jobs.py"""
import os, json, time
from bioblend.galaxy import GalaxyInstance
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, "..", "RESULTS")
SP = os.path.join(RES, "STAGE2_STATE_2026-11-29.json"); GP = os.path.join(RES, "galaxy_runs_state_2026-11-29.json")
gi = GalaxyInstance("https://usegalaxy.org", key=open(os.path.expanduser("~/.galaxy/usegalaxy.org.key")).read().strip())
st = json.load(open(SP)); gs = json.load(open(GP))
for k, J in st["jobs"].items():
    if not J.get("moved_to_galaxy") or J.get("where") != "galaxy":
        continue
    g = gs["runs"].get(k)
    if not g:
        continue
    s = gi.jobs.show_job(g["job"])["state"]
    if s in ("new", "queued"):
        try:
            gi.jobs.cancel_job(g["job"]); ok = "cancelled"
        except Exception as e:
            ok = "cancel failed: " + str(e)[:80]
        g["fetched"] = "no"; g["state"] = f"{ok}: returned to local {time.strftime('%Y-%m-%d %H:%M')}"
        J["where"] = "local"; J["returned_to_local"] = f"Galaxy state '{s}' after the 19:25 move; {ok}"
        print(k, s, ok, flush=True)
    else:
        print(k, s, "stays on Galaxy", flush=True)
json.dump(st, open(SP, "w"), indent=1); json.dump(gs, open(GP, "w"), indent=1)

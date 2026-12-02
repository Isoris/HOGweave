"""L14 step 08a (2026-11-29): read-only look at the IQ-TREE tools on usegalaxy.org: versions, outputs, and the input parameters relevant for stage 2
(mset, mrate, ufboot, alrt, wbtl / bootstrap-tree output, starting tree -t, seed, threads), plus account quota. Key never printed.
Output: ../RESULTS/galaxy_iqtree_tool_info_2026-11-29.json
usage: python l14_08_galaxy_iqtree_tool_info.py"""
import os, sys, json
from bioblend.galaxy import GalaxyInstance
sys.stdout.reconfigure(encoding="utf-8")
gi = GalaxyInstance("https://usegalaxy.org", key=open(os.path.expanduser("~/.galaxy/usegalaxy.org.key")).read().strip())
RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "RESULTS")
out = {"tools": []}
for q in ("iqtree", "IQ-TREE"):
    try:
        hits = gi.tools.search_tools(q) if hasattr(gi.tools, "search_tools") else []
    except Exception:
        hits = []
    for tid in hits:
        if "iqtree" in tid and tid not in [x["id"] for x in out["tools"]]:
            out["tools"].append({"id": tid, "version": tid.rsplit("/", 1)[-1]})
for t in gi.tools.get_tools(name="IQ-TREE"):
    if "iqtree" in t["id"] and t["id"] not in [x["id"] for x in out["tools"]]:
        out["tools"].append({"id": t["id"], "version": t.get("version")})
seen = set(); det = {}
for t in out["tools"]:
    if t["id"] in seen:
        continue
    seen.add(t["id"])
    try:
        s = gi.tools.show_tool(t["id"], io_details=True)
    except Exception as e:
        det[t["id"]] = "error " + str(e)[:100]; continue
    params = []
    def walk(inputs, pre=""):
        for i in inputs:
            nm = pre + i.get("name", "")
            if i.get("type") in ("section", "conditional", "repeat"):
                walk(i.get("inputs", []), nm + "|")
                for c in i.get("cases", []) or []:
                    walk(c.get("inputs", []), nm + "|")
            else:
                params.append(dict(name=nm, type=i.get("type"), label=(i.get("label") or "")[:80], value=str(i.get("value"))[:60]))
    walk(s.get("inputs", []))
    det[t["id"]] = {"version": s.get("version"), "outputs": [(o.get("name"), o.get("format"), (o.get("label") or "")[:60]) for o in s.get("outputs", [])],
                    "params": params}
out["details"] = det
try:
    u = gi.users.get_current_user(); out["quota_percent"] = u.get("quota_percent"); out["total_disk_usage"] = u.get("total_disk_usage")
    out["usage"] = gi.users._get(f"{u['id']}/usage") if hasattr(gi.users, "_get") else None
except Exception as e:
    out["quota"] = "error " + str(e)[:100]
json.dump(out, open(os.path.join(RES, "galaxy_iqtree_tool_info_2026-11-29.json"), "w"), indent=1, default=str)
print(json.dumps(out["tools"], indent=0))
for k, v in det.items():
    if isinstance(v, dict):
        print(k, v["version"], v["outputs"])
        print("  params:", [p["name"] for p in v["params"] if any(x in p["name"].lower() for x in ("mset", "mrate", "ufboot", "alrt", "wbt", "boot", "tree|t", "seed", "prefix", "contree", "keep", "redo", "fast", "te", "start"))])
print("quota", out.get("quota_percent"), out.get("usage"))

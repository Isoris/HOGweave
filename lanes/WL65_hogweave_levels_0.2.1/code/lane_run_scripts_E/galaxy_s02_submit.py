"""WL65 S02 tree on usegalaxy.org (RECEIPT_WL65_S02_galaxy_2026-12-08). Separate run from the local checkpoint restart.
    python -B -X utf8 galaxy_s02_submit.py upload   -> new history NLR_S02_iqtree_2026-12-08, upload trim.faa (md5 checked locally)
    python -B -X utf8 galaxy_s02_submit.py submit   -> IQ-TREE 2.4.0+galaxy2, flat keys, model fixed to the ModelFinder BIC result
    python -B -X utf8 galaxy_s02_submit.py show     -> job state, params read back, command_line
State in E:\\_WL_NLR_HOGweave_EDF_2026-12-07\\galaxy\\state.json. The API key is read by galaxy_connect.key() and never printed."""
import hashlib, json, os, re, sys, time, urllib.request
sys.path.insert(0, r"F:\data\galaxy_api")
import galaxy_connect as g

OUT = r"E:\_WL_NLR_HOGweave_EDF_2026-12-07\galaxy"; os.makedirs(OUT, exist_ok=True); ST = OUT + r"\state.json"
ALN = r"E:\_WL_NLR_HOGweave_EDF_2026-12-07\trees\NLR_S02_17taxa_T1\NLR_S02_17taxa_T1.trim.faa"
MF = r"D:\_WL_NLR_HOGweave_EDF_2026-12-07\work\trees\NLR_S02_17taxa_T1\NLR_S02_17taxa_T1_MF.iqtree"
TOOL = "toolshed.g2.bx.psu.edu/repos/iuc/iqtree/iqtree/2.4.0+galaxy2"
state = json.load(open(ST)) if os.path.exists(ST) else {}


def post(path, body):
    req = urllib.request.Request(f"{g.SERVER}/api/{path}", data=json.dumps(body).encode(), method="POST",
                                 headers={"x-api-key": g.key(), "Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.load(r)


def save():
    json.dump(state, open(ST, "w"), indent=1)


step = sys.argv[1]
if step == "upload":
    h = post("histories", {"name": "NLR_S02_iqtree_2026-12-08"})
    state["history_id"] = h["id"]
    txt = open(ALN, encoding="utf-8").read()
    state["aln_md5"] = hashlib.md5(txt.encode()).hexdigest()
    r = post("tools/fetch", {"history_id": h["id"], "targets": [{"destination": {"type": "hdas"}, "elements": [
        {"src": "pasted", "paste_content": txt, "name": "NLR_S02_17taxa_T1.trim.faa", "ext": "fasta", "to_posix_lines": True}]}]})
    state["aln_hda"] = r["outputs"][0]["id"]; save(); print("history", h["id"], "dataset", state["aln_hda"], "md5", state["aln_md5"])
elif step == "submit":
    model = re.search(r"Best-fit model according to BIC: (\S+)", open(MF, encoding="utf-8").read()).group(1)
    assert model == "JTT+F+I+R7", model
    ds = g.get(f"datasets/{state['aln_hda']}"); assert ds["state"] in ("ok", "queued", "running", "new"), ds["state"]  # Galaxy holds the job until the upload is ok
    inputs = {
        "general_options|s": {"src": "hda", "id": state["aln_hda"]},
        "general_options|seqtype": "AA",
        "general_options|seed": 20261129,
        "modelling_parameters|automatic_model|cond_model|opt_custommodel": "true",
        "modelling_parameters|automatic_model|cond_model|m": model,
        "tree_parameters|single_branch|alrt": 1000,
        "bootstrap_parameters|ultrafast_bootstrap|ufboot": 1000,
        "bootstrap_parameters|ultrafast_bootstrap|wbtl": True,
    }
    r = post("tools", {"history_id": state["history_id"], "tool_id": TOOL, "inputs": inputs})
    state["job_id"] = r["jobs"][0]["id"]; state["model"] = model; state["submitted"] = time.strftime("%Y-%m-%d %H:%M:%S")
    state["outputs"] = {o["output_name"]: o["id"] for o in r["outputs"]}; save()
    print("job", state["job_id"], "outputs", list(state["outputs"]))
elif step == "show":
    j = g.get(f"jobs/{state['job_id']}", full="true")
    p = j.get("params", {})
    keep = {k: p[k] for k in ("general_options", "modelling_parameters", "bootstrap_parameters", "tree_parameters") if k in p}
    print("state", j["state"], "tool", j.get("tool_id"))
    print(json.dumps(keep)[:3000])
    print("command_line:", j.get("command_line"))
    json.dump(j, open(OUT + r"\job_show.json", "w"), indent=1)
elif step == "download":                      # outputs to F: (coordinator 8 Dec: not D: or E:); only when the job state is ok
    j = g.get(f"jobs/{state['job_id']}")
    if j["state"] != "ok":
        sys.exit(f"job state {j['state']}: nothing downloaded")
    dst = r"F:\data\_WL_NLR_HOGweave_EDF_2026-12-07_second_copy\galaxy_S02_iqtree_2026-12-08"; os.makedirs(dst, exist_ok=True)
    for name, hid in state["outputs"].items():
        p = os.path.join(dst, f"NLR_S02_17taxa_T1_galaxy.{name}")
        req = urllib.request.Request(f"{g.SERVER}/api/datasets/{hid}/display?to_ext=data", headers={"x-api-key": g.key()})
        with urllib.request.urlopen(req, timeout=300) as r, open(p, "wb") as fh:
            fh.write(r.read())
        print(name, os.path.getsize(p), hashlib.md5(open(p, "rb").read()).hexdigest())

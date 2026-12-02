"""L14 step 03 (2026-11-29, coordinator addition): read-only state of the 16 per-bin 17-species OrthoFinder 2.5.5 MSA jobs submitted 2026-10-29 16:14
(history bbd44e69cb8906b58eb83eb7ae1806f6, script F:/data/galaxy_api/orthofinder_17sp_bins_pipeline_2026-10-29.py, state orthofinder_17sp_bins_state.json).
Lists every job state and every output dataset / collection (state, size, deleted / purged, element count). Marks the bins that hold the TRIM and C-type lectin
run-1 orthogroups (BIN_MAP.tsv of the bins folder; orthogroups = third header field of the five build-1 unit FASTAs + OG_run1_17sp of L13 TRIM16_CTL_GROUPS).
With --download: for target bins only, downloads the hogs N*.tsv datasets and the labelled species tree (if state ok) to
D:/_WL_tree_rebuild_TRIM_CTL_2026-11-29/galaxy_17sp_bins/<bin>/ and records md5. Nothing else is downloaded; nothing is run or deleted on Galaxy.
Key read from ~/.galaxy/usegalaxy.org.key, never printed.
Outputs: ../RESULTS/GALAXY_17sp_bins_state_2026-11-29.tsv, ../RESULTS/galaxy_17sp_bins_raw_2026-11-29.json
usage: python l14_03_galaxy_17sp_bins_state.py [--download]"""
import os, sys, json, csv, re
from bioblend.galaxy import GalaxyInstance
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from l14_lib import md5
sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, "..", "RESULTS")
DL = "D:/_WL_tree_rebuild_TRIM_CTL_2026-11-29/galaxy_17sp_bins"
st = json.load(open("F:/data/galaxy_api/orthofinder_17sp_bins_state.json")); HIST = "bbd44e69cb8906b58eb83eb7ae1806f6"
B1 = "F:/data/gene_trees_loci_2026-10-30/families"
FAM = {"TRIM": ["ubiquitin_protein_ligase_trim16_like", "tripartite_motif_containing_16_like", "ubiquitin_isg15_ligase"],
       "CTL": ["c_type_lectin_domain", "cd209_antigen_like"]}
ogs = {k: set() for k in FAM}
for k, slugs in FAM.items():
    for s in slugs:
        for l in open(f"{B1}/{s}/{s}.faa", encoding="utf-8"):
            if l.startswith(">"):
                ogs[k].add(l.strip().split("|")[2])
for r in csv.DictReader(open("F:/data/_WL_GFC_SD_closure_2026-11-29/L13_orthogroup_HOG_inputs_inventory/RESULTS/TRIM16_CTL_GROUPS_2026-11-29.tsv", encoding="utf-8"), delimiter="\t"):
    k = "TRIM" if r["unit"].startswith("TRIM") else "CTL"
    for o in re.split(r"[;, ]+", r["OG_run1_17sp"] or ""):
        if o.startswith("OG"):
            ogs[k].add(o)
binmap = {}
for r in csv.DictReader(open("F:/data/Siluriformes_comparative_v1.0/_orthofinder_galaxy_17sp_bins_2026-10-29/bins/BIN_MAP.tsv", encoding="utf-8"), delimiter="\t"):
    binmap[r["orthogroup"]] = "bin" + r["bin"]
target = {}
for k in ogs:
    for o in ogs[k]:
        target.setdefault(binmap.get(o, "not_in_BIN_MAP"), {}).setdefault(k, set()).add(o)
gi = GalaxyInstance("https://usegalaxy.org", key=open(os.path.expanduser("~/.galaxy/usegalaxy.org.key")).read().strip())
raw = {"history": HIST, "family_orthogroups": {k: sorted(v) for k, v in ogs.items()}, "target_bins": {b: {k: sorted(v) for k, v in d.items()} for b, d in target.items()}}
try:
    h = gi.histories.show_history(HIST); raw["history_state"] = {k: h.get(k) for k in ("name", "deleted", "purged", "update_time", "size", "preferred_object_store_id")}
except Exception as e:
    raw["history_state"] = "error: " + str(e)[:200]
coll_index = {}
try:
    for c in gi.histories.show_history(HIST, contents=True, deleted=None, visible=None, types=["dataset_collection"]):
        coll_index[c["id"]] = c
    raw["n_collections_in_history"] = len(coll_index)
except Exception as e:
    raw["collection_index_error"] = str(e)[:200]
print("collections indexed", len(coll_index), flush=True)
rows = []; dodl = "--download" in sys.argv
for b in sorted(st["jobs"], key=lambda x: int(x[3:])):
    for jid in st["jobs"][b]:
        try:
            jb = gi.jobs.show_job(jid); print(b, jb.get("state"), flush=True)
        except Exception as e:
            rows.append(dict(bin=b, job=jid, job_state="error: " + str(e)[:100])); continue
        base = dict(bin=b, job=jid, job_state=jb.get("state"), job_update=jb.get("update_time"),
                    holds_TRIM_OGs=";".join(sorted(target.get(b, {}).get("TRIM", []))), holds_CTL_OGs=";".join(sorted(target.get(b, {}).get("CTL", []))))
        dso = jb.get("outputs") or {}
        # discovered per-orthogroup files (gene trees, MSAs, ...) are thousands of dataset outputs: count them by name stem, inspect only the named outputs
        bulk = {}; named = []
        for n, o in dso.items():
            stem = re.sub(r"(OG\d+|N\d+\.HOG\d+|\d+)", "#", n)
            if re.search(r"OG\d{5,}", n):
                bulk[stem] = bulk.get(stem, 0) + 1
            else:
                named.append((n, o["id"], "dataset"))
        base["n_dataset_outputs_total"] = len(dso); base["bulk_output_counts"] = json.dumps(bulk)
        outs = named + [(n, o["id"], "collection") for n, o in (jb.get("output_collections") or {}).items()]
        print(b, "outputs", len(dso), "named", len(named), "collections", len(jb.get("output_collections") or {}), flush=True)
        if not outs:
            rows.append(dict(base, output="(none listed)")); continue
        for n, oid, kind in outs:
            r = dict(base, output=n, output_kind=kind, output_id=oid)
            try:
                if kind == "dataset":
                    d = gi.datasets.show_dataset(oid)
                    r.update(state=d.get("state"), deleted=d.get("deleted"), purged=d.get("purged"), file_size=d.get("file_size"), name=d.get("name"))
                    want = dodl and (base["holds_TRIM_OGs"] or base["holds_CTL_OGs"]) and d.get("state") == "ok" and not d.get("purged") and \
                        (re.search(r"hog|N\d+", n, re.I) or re.search(r"species.?tree", n, re.I))
                    if want:
                        os.makedirs(f"{DL}/{b}", exist_ok=True); p = f"{DL}/{b}/{n}.{d.get('extension') or 'txt'}"
                        gi.datasets.download_dataset(oid, file_path=p, use_default_filename=False); r["downloaded_to"] = p; r["md5"] = md5(p)
                else:
                    # light record first (no element list): gene-tree collections hold thousands of elements
                    c = coll_index.get(oid) or {}
                    r.update(state=c.get("populated_state"), deleted=c.get("deleted"), n_elements=c.get("element_count"), name=c.get("name"))
                    els = []
                    if re.search(r"hog|species", n, re.I) and (c.get("element_count") or 0) < 200:
                        cc = gi.dataset_collections.show_dataset_collection(oid); els = cc.get("elements") or []
                        sz = 0; stt = {}; names = []
                        for e in els:
                            o = e.get("object") or {}
                            stt[o.get("state")] = stt.get(o.get("state"), 0) + 1; sz += o.get("file_size") or 0; names.append(e.get("element_identifier"))
                        r.update(element_states=json.dumps(stt), elements_total_size=sz, element_names_head=";".join(names[:12]))
                    if dodl and (base["holds_TRIM_OGs"] or base["holds_CTL_OGs"]) and re.search(r"hog", n, re.I):
                        os.makedirs(f"{DL}/{b}/{n}", exist_ok=True); got = []
                        for e in els:
                            o = e.get("object") or {}; ei = e.get("element_identifier")
                            if o.get("state") == "ok" and re.match(r"^N\d+", ei or ""):
                                p = f"{DL}/{b}/{n}/{ei}" + ("" if ei.endswith(".tsv") else ".tsv")
                                gi.datasets.download_dataset(o["id"], file_path=p, use_default_filename=False); got.append(f"{os.path.basename(p)}={md5(p)}")
                        r["downloaded_to"] = f"{DL}/{b}/{n}"; r["md5"] = ";".join(got)
            except Exception as e:
                r["error"] = str(e)[:200]
            rows.append(r)
raw["rows"] = rows
json.dump(raw, open(os.path.join(RES, "galaxy_17sp_bins_raw_2026-11-29.json"), "w"), indent=1, default=str)
cols = ["bin", "job", "job_state", "job_update", "holds_TRIM_OGs", "holds_CTL_OGs", "n_dataset_outputs_total", "bulk_output_counts", "output", "output_kind", "output_id", "name", "state", "deleted", "purged",
        "file_size", "n_elements", "element_states", "elements_total_size", "element_names_head", "downloaded_to", "md5", "error"]
with open(os.path.join(RES, "GALAXY_17sp_bins_state_2026-11-29.tsv"), "w", encoding="utf-8", newline="\n") as f:
    f.write("\t".join(cols) + "\n")
    for r in rows:
        f.write("\t".join("" if r.get(c) is None else str(r.get(c)) for c in cols) + "\n")
print(json.dumps({k: raw[k] for k in ("history_state", "target_bins")}, indent=1, default=str))
for r in rows:
    print(r.get("bin"), r.get("job_state"), r.get("output"), r.get("output_kind"), r.get("state"), r.get("file_size") or r.get("n_elements"), r.get("purged"), r.get("downloaded_to", ""))

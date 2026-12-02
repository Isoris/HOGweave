"""L14 step 03b (2026-11-29): fast read-only state of the 16 per-bin 17-species OrthoFinder MSA jobs (history bbd44e69cb8906b58eb83eb7ae1806f6).
Replaces the per-dataset walk of l14_03 (too slow: each job has ~2,000 discovered outputs). One paginated index of every history item
(datasets + collections, incl. deleted / purged), joined to the 16 jobs (show_job: state + output ids), summarised per bin and output kind
(gene trees, resolved gene trees, MSAs, HOG N*.tsv, species trees, other) with counts by state / deleted / purged. Marks the bins holding the TRIM and
C-type lectin orthogroups (BIN_MAP.tsv; orthogroups from the build-1 unit FASTAs, L13 OG_run1_17sp, and the L08 tree-input leaf maps).
With --download: downloads HOG N*.tsv + labelled species tree of the target bins only when not purged and state ok (to D:/_WL_tree_rebuild_TRIM_CTL_2026-11-29/galaxy_17sp_bins/<bin>/), md5.
Outputs: ../RESULTS/GALAXY_17sp_bins_state_2026-11-29.tsv (one row per bin x output kind), ../RESULTS/galaxy_17sp_bins_raw_2026-11-29.json
usage: python l14_03b_galaxy_17sp_bins_index.py [--download]"""
import os, sys, json, csv, re, hashlib
from bioblend.galaxy import GalaxyInstance
sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, "..", "RESULTS")
DL = "D:/_WL_tree_rebuild_TRIM_CTL_2026-11-29/galaxy_17sp_bins"; HIST = "bbd44e69cb8906b58eb83eb7ae1806f6"
st = json.load(open("F:/data/galaxy_api/orthofinder_17sp_bins_state.json"))
B1 = "F:/data/gene_trees_loci_2026-10-30/families"
FAM = {"TRIM": ["ubiquitin_protein_ligase_trim16_like", "tripartite_motif_containing_16_like", "ubiquitin_isg15_ligase"], "CTL": ["c_type_lectin_domain", "cd209_antigen_like"]}
ogs = {k: set() for k in FAM}
for k, slugs in FAM.items():
    for s in slugs:
        for l in open(f"{B1}/{s}/{s}.faa", encoding="utf-8"):
            if l.startswith(">"):
                ogs[k].add(l.strip().split("|")[2])
for r in csv.DictReader(open("F:/data/_WL_GFC_SD_closure_2026-11-29/L13_orthogroup_HOG_inputs_inventory/RESULTS/TRIM16_CTL_GROUPS_2026-11-29.tsv", encoding="utf-8"), delimiter="\t"):
    k = "TRIM" if r["unit"].startswith("TRIM") else "CTL"
    ogs[k] |= {o for o in re.split(r"[;, ]+", r["OG_run1_17sp"] or "") if o.startswith("OG")}
TI = "F:/data/_WL_GFC_SD_closure_2026-11-29/L08_copy_catalogue_hog_graph/RESULTS/tree_inputs_TRIM_CTL_2026-11-29"
for k in FAM:
    p = f"{TI}/{k}_leaf_map.tsv"
    if os.path.exists(p):
        for r in csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"):
            ogs[k] |= {o for o in re.split(r"[;, ]+", r.get("orthogroup", "")) if o.startswith("OG")}
binmap = {r["orthogroup"]: "bin" + r["bin"] for r in csv.DictReader(open("F:/data/Siluriformes_comparative_v1.0/_orthofinder_galaxy_17sp_bins_2026-10-29/bins/BIN_MAP.tsv", encoding="utf-8"), delimiter="\t")}
target = {}
for k in ogs:
    for o in ogs[k]:
        target.setdefault(binmap.get(o, "not_in_BIN_MAP"), {}).setdefault(k, set()).add(o)
gi = GalaxyInstance("https://usegalaxy.org", key=open(os.path.expanduser("~/.galaxy/usegalaxy.org.key")).read().strip())
h = gi.histories.show_history(HIST)
raw = {"history_state": {k: h.get(k) for k in ("name", "deleted", "purged", "update_time", "size", "preferred_object_store_id", "count")}}
items = {}; off = 0
while True:
    page = gi.datasets.get_datasets(history_id=HIST, limit=1000, offset=off, deleted=None, purged=None, visible=None) if True else []
    if not page:
        break
    for d in page:
        items[d["id"]] = d
    off += len(page); print("indexed", off, flush=True)
    if len(page) < 1000:
        break
raw["n_items_indexed"] = len(items)
def kind(name):
    n = name or ""
    if re.search(r"resolved", n, re.I): return "resolved gene tree"
    if re.search(r"OG\d+_tree|gene_tree", n, re.I): return "gene tree"
    if re.search(r"OG\d+.*(msa|aln|fa)", n, re.I): return "MSA / sequences per OG"
    if re.match(r"^N\d+(\.tsv)?$", n) or re.search(r"hog", n, re.I): return "HOG N-level file"
    if re.search(r"species.?tree", n, re.I): return "species tree"
    return "other"
rows = []; summ = {}
for b in sorted(st["jobs"], key=lambda x: int(x[3:])):
    for jid in st["jobs"][b]:
        jb = gi.jobs.show_job(jid)
        outs = list((jb.get("outputs") or {}).items()); colls = list((jb.get("output_collections") or {}).items())
        agg = {}
        for name, o in outs:
            d = items.get(o["id"], {}); kd = kind(name)
            a = agg.setdefault(kd, {"n": 0, "ok": 0, "deleted": 0, "purged": 0, "names": []})
            a["n"] += 1; a["ok"] += d.get("state") == "ok"; a["deleted"] += bool(d.get("deleted")); a["purged"] += bool(d.get("purged"))
            if kd in ("HOG N-level file", "species tree", "other") and len(a["names"]) < 25:
                a["names"].append(f"{name}:{o['id']}:{d.get('state')}:{'purged' if d.get('purged') else ('deleted' if d.get('deleted') else 'live')}")
        for name, o in colls:
            a = agg.setdefault("collection", {"n": 0, "ok": 0, "deleted": 0, "purged": 0, "names": []}); a["n"] += 1; a["names"].append(f"{name}:{o['id']}")
        for kd, a in agg.items():
            rows.append(dict(bin=b, job=jid, job_state=jb.get("state"), job_update=jb.get("update_time"),
                             holds_TRIM_OGs=";".join(sorted(target.get(b, {}).get("TRIM", []))), holds_CTL_OGs=";".join(sorted(target.get(b, {}).get("CTL", []))),
                             output_kind=kd, n_outputs=a["n"], n_state_ok=a["ok"], n_deleted=a["deleted"], n_purged=a["purged"], names_head=" | ".join(a["names"][:25])))
        print(b, jb.get("state"), {k: (v["n"], v["purged"]) for k, v in agg.items()}, flush=True)
        if "--download" in sys.argv and (target.get(b)):
            for name, o in outs:
                kd = kind(name); d = items.get(o["id"], {})
                if kd in ("HOG N-level file", "species tree") and d.get("state") == "ok" and not d.get("purged"):
                    os.makedirs(f"{DL}/{b}", exist_ok=True); p = f"{DL}/{b}/{name}"
                    gi.datasets.download_dataset(o["id"], file_path=p, use_default_filename=False)
                    rows.append(dict(bin=b, job=jid, output_kind="downloaded " + kd, names_head=p + " md5=" + hashlib.md5(open(p, "rb").read()).hexdigest()))
raw["target_bins"] = {b: {k: sorted(v) for k, v in d.items()} for b, d in target.items()}
raw["items_by_state"] = {}
for d in items.values():
    k = f"{d.get('history_content_type')}|{d.get('state')}|deleted={d.get('deleted')}|purged={d.get('purged')}"
    raw["items_by_state"][k] = raw["items_by_state"].get(k, 0) + 1
raw["purge_update_times"] = sorted({(d.get("update_time") or "")[:13] for d in items.values() if d.get("purged")})[:20]
json.dump(raw, open(os.path.join(RES, "galaxy_17sp_bins_raw_2026-11-29.json"), "w"), indent=1, default=str)
cols = ["bin", "job", "job_state", "job_update", "holds_TRIM_OGs", "holds_CTL_OGs", "output_kind", "n_outputs", "n_state_ok", "n_deleted", "n_purged", "names_head"]
with open(os.path.join(RES, "GALAXY_17sp_bins_state_2026-11-29.tsv"), "w", encoding="utf-8", newline="\n") as f:
    f.write("\t".join(cols) + "\n")
    for r in rows:
        f.write("\t".join("" if r.get(c) is None else str(r.get(c)) for c in cols) + "\n")
print(json.dumps({k: raw[k] for k in ("history_state", "n_items_indexed", "items_by_state", "purge_update_times")}, indent=1, default=str))
print("target bins", {b: {k: len(v) for k, v in d.items()} for b, d in target.items()})

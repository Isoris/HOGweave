"""INPUTS.md of the sub-lane from the input manifests of the run folders (every input once, with the runs that read it)."""
import glob
import os

import pandas as pd

lane = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
rows = {}
for f in sorted(glob.glob(os.path.join(lane, "RESULTS", "run_*", "cluster_architecture_input_manifest.tsv"))):
    run = os.path.basename(os.path.dirname(f))
    d = pd.read_csv(f, sep="\t", comment="#", dtype=str, keep_default_na=False)
    for r in d.to_dict("records"):
        if r["role"] == "code":
            continue
        k = (r["role"], r["path"])
        rows.setdefault(k, dict(r, runs=[]))["runs"].append(run.replace("run_", ""))
with open(os.path.join(lane, "INPUTS.md"), "w", encoding="utf-8", newline="\n") as fh:
    fh.write("# INPUTS: L21, order F-C09, gene-cluster internal architecture (2026-11-30)\n\n")
    fh.write("All inputs are read-only. md5 of the whole file. The cluster table is the versioned input: its rule is in the note column.\n")
    fh.write("Gene models and proteins are the LiftOn annotation v1.0 (coordinates unchanged in assembly v1.0.2; clusters inside the two masked LG15 intervals are flagged and left out of the models).\n\n")
    fh.write("| role | path | state | bytes | modified | md5 | note | read by run |\n|---|---|---|---|---|---|---|---|\n")
    for (role, path), r in sorted(rows.items(), key=lambda x: (not x[0][0].startswith("cluster table"), x[0])):
        fh.write(f"| {role} | `{path}` | {r['state']} | {r['bytes']} | {r['modified']} | {r['md5']} | {r['note']} | {', '.join(r['runs'])} |\n")
    fh.write("\n## Read for the design, not a run input\n")
    for p in (r"D:\_APPENDUM_v2_full_unpack_2026-11-30\satdna_manuscript_package_v1.2\11_GENE_CLUSTER_INTERNAL_ARCHITECTURE_UNSUPERVISED_SPEC_v1.0.md",
              r"D:\_APPENDUM_v2_full_unpack_2026-11-30\satdna_manuscript_package_v1.2\13_D01_D02_X002_RANK_BASED_DISCOVERY_UPGRADE_v1.0.md",
              r"F:\data\manuscript_ready\_worklines_2026-11-26\W37_architecture_discovery\code\w37_lib.py (copied unchanged into code\gfcarch\)",
              r"F:\data\SatChain\code\module_order.py (approach reimplemented, not imported)",
              r"F:\data\_WL_GFC_SD_closure_2026-11-29\L19_FC04_rank_first_clusters\RESUME_STATE.md (table schema of the rank-first calls)",
              r"D:\fClaHyb_v1.0.2_2026-11-29\fClaHyb_v1.0.2_Mac_LG.fa (aerolysin step check only, one interval of LG02)"):
        fh.write(f"- `{p}`\n")
print(len(rows), "inputs")

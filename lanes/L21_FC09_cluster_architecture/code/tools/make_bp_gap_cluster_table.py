"""Cluster table of a bp-gap rule (default 100 kb: the rule pasted in AUTHOR_INPUT section M) for a gfcarch run.
The caller is the EXISTING function gfcrank.legacy_gap_clusters (lane L19, imported read-only), on the same inputs and mask
as L24 s02_counts.py / L39 l39_gap100kb_count.py (W33 membership_genome, M046; v1.0.2 mask): only the gap parameter differs.
Writes the cluster table (wide layout) and a JSON config copied from run_FC04_rank_gap2.json with the block `cluster_table`,
the cache folder and the pair table replaced. Coordinator decision of 1 Dec: third column only, never the rule of record.

usage (from code\\):  python -B tools\\make_bp_gap_cluster_table.py [--gap 100000]
then:  python -B gfc_arch.py map-pairs --config config\\run_L39_bp_gap100kb.json --source-config config\\run_W32_gap500kb_baseline.json --to ..\\RESULTS\\inputs_derived\\pairs_carried_to_bp_gap100kb.tsv
       python -B gfc_arch.py run --config config\\run_L39_bp_gap100kb.json --out ..\\RESULTS\\run_L39_bp_gap100kb"""
import argparse
import collections
import json
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
CODE = os.path.dirname(HERE)
L19 = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L19_FC04_rank_first_clusters"
W33 = r"F:\data\manuscript_ready\_worklines_2026-11-26\W33_family_graph_resolutions\work\membership_genome.tsv"
MASK = r"D:\fClaHyb_v1.0.2_2026-11-29\MASK_INTERVALS_v1.0.2.bed"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gap", type=int, default=100000)
    a = ap.parse_args()
    sys.path.insert(0, os.path.join(L19, "code"))
    import gfcrank as R                                    # read-only import
    kb = a.gap // 1000
    m = pd.read_csv(W33, sep="\t", comment="#", dtype={"gid": str})
    mask = [(l.split("\t")[0], int(l.split("\t")[1]) + 1, int(l.split("\t")[2])) for l in open(MASK) if l.strip()]
    m["masked"] = [any(c == mc and s <= b and e >= x for mc, x, b in mask) for c, s, e in zip(m.chrom, m.start, m.end)]
    rows = []
    cnt = collections.Counter()
    for (g, hap), t in m.groupby(["gfc_id", "hap"]):
        keep = [dict(copy_id=r.gid, hap=hap, chrom=r.chrom, start=int(r.start), end=int(r.end), strand=r.strand) for r, mk in zip(t.itertuples(), t.masked) if not mk]
        k = 0
        for c in sorted(R.legacy_gap_clusters(keep, a.gap, 3), key=lambda c: (-c["n_members"], c["chrom"], c["start"])):
            if c["kind"] != "cluster":
                continue
            k += 1
            rows.append(dict(cluster_id=f"{g}_{hap}_bp{kb}k_C{k:02d}", gfc_id=g, family=t.fam.iloc[0], hap=hap, chrom=c["chrom"], start=c["start"], end=c["end"],
                             copies=c["n_members"], gids=";".join(c["copy_ids"])))
            cnt[(hap, 3)] += 1
            cnt[(hap, 5)] += c["n_members"] >= 5
    out = os.path.join(os.path.dirname(CODE), "RESULTS", "inputs_derived", f"clusters_bp_gap_{kb}kb_v1.0.2_2026-12-01.tsv")
    with open(out, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(f"# bp-gap rule {kb} kb, >= 3 members of one catalogue label (140 labels, W33 membership_genome, M046), v1.0.2 mask; caller gfcrank.legacy_gap_clusters (L19, read-only), as L24 / L39; PRE-FREEZE universe\n")
        fh.write(f"# clusters Gar / Mac: >= 3: {cnt[('Gar', 3)]} / {cnt[('Mac', 3)]}; >= 5: {cnt[('Gar', 5)]} / {cnt[('Mac', 5)]} (L39 table for 100 kb: 382 / 341 and 224 / 198)\n")
        pd.DataFrame(rows).to_csv(fh, sep="\t", index=False, lineterminator="\n")
    cfg = json.load(open(os.path.join(CODE, "config", "run_FC04_rank_gap2.json"), encoding="utf-8"))
    cfg["cluster_table"] = {"path": out.replace("\\", "/"),
                            "version_label": f"bp-gap calls of 2026-12-01 (catalogue-label universe W33 / M046, masks of assembly v1.0.2 applied; pre-freeze copy universe)",
                            "rule_label": f"cluster rule: gap {kb} kb, >= 3 members" + (" (the rule pasted in the author's text; third column, not adopted)" if kb == 100 else ""),
                            "layout": "wide", "coordinate_base": 1, "member_separator": ";", "min_members": 3,
                            "column_map": {"cluster_id": "cluster_id", "family_id": "gfc_id", "family_name": "family", "hap": "hap", "chrom": "chrom",
                                           "start": "start", "end": "end", "members": "gids"}}
    cfg["cache_dir"] = f"D:/_WL_GFC_SD_closure_2026-11-29_data/L21_FC09_cache/bp_gap{kb}kb"
    cfg["correspondence_table"]["path"] = os.path.join(os.path.dirname(CODE), "RESULTS", "inputs_derived", f"pairs_carried_to_bp_gap{kb}kb.tsv").replace("\\", "/")
    cfg["correspondence_table"]["label"] = "W32 cluster pairs 2026-11-27 (gene-order collinearity and DNA anchors) carried to the bp-gap clusters by member overlap"
    cp = os.path.join(CODE, "config", f"run_L39_bp_gap{kb}kb.json")
    with open(cp, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(cfg, fh, indent=1)
    print(f"{len(rows)} clusters: Gar / Mac >= 3: {cnt[('Gar', 3)]} / {cnt[('Mac', 3)]}; >= 5: {cnt[('Gar', 5)]} / {cnt[('Mac', 5)]}")
    print(out)
    print(cp)


if __name__ == "__main__":
    main()

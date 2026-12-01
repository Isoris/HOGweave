"""TRIM-16 locus: the architecture record of the finished runs, as tables ready for a figure facet (author decision of
1 Dec: main Fig. 3 facet C = internal organization of the TRIM-16 gene family cluster). Reads run states; computes nothing
new. Two physical loci are reported: the large one (C. gariepinus LG02 / C. macrocephalus LG08) and the small pair
(LG20 / LG11) that another lane proposed as an alternative.

    python -B tools\\trim16_record.py --runs DIR [DIR ...] --out DIR"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from gfcarch import alt_tables, paths as P, w37_lib as W          # noqa: E402

LOCI = {"large locus": {"Gar": ("C_gar_LG02", 3_200_000, 5_900_000), "Mac": ("C_mac_LG08", 40_400_000, 42_300_000)},
        "small pair": {"Gar": ("C_gar_LG20", 0, 900_000), "Mac": ("C_mac_LG11", 300_000, 700_000)}}
NAME_KEYS = ("trim16", "tripartite motif-containing 16")
HOG = r"F:\data\manuscript_ready\_repetitive\analysis_array_catalogue_lifton\out\hog_n8_ml_sh80_c0.5_genes.tsv"
COLUMN_MM = 89.0

ap = argparse.ArgumentParser()
ap.add_argument("--runs", nargs="+", required=True)
ap.add_argument("--out", required=True)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
hog = {}
if os.path.exists(HOG):
    h = pd.read_csv(HOG, sep="\t")
    hog = {(r.hap, r.gid): r.hog for r in h[h.fam.str.contains("trim16", case=False)].itertuples()}
rec, genes, names = [], [], []
for d in a.runs:
    S = alt_tables.load_state(d)
    rule = S["label"].split("|", 1)[-1].strip()
    cfg = S["cfg"]
    cuts = list(S["cuts"])
    dk = f'{cfg["class_display_identity"]:g}'
    fit = S["fits"][cfg["shape_min_members"]]
    pos = {c: i for i, c in enumerate(fit["design"]["ids"])} if "pca" in fit else {}
    for c, us in S["units"].items():
        e = S["ext_rows"][c]
        fam = str(e.get("family_name") or "")
        if not any(k in fam.lower() for k in NAME_KEYS):
            continue
        q = S["qc"][c]
        names.append(dict(cluster_rule=rule, family_label=e["family_id"], family_name=fam, haplotype=q["hap"], cluster=c, chrom=e["chrom"], start=e["start"], end=e["end"],
                          copies=S["table"][c]["n_members"]))
        locus = next((ln for ln, hh in LOCI.items() if hh[q["hap"]][0] == e["chrom"] and e["end"] > hh[q["hap"]][1] and e["start"] < hh[q["hap"]][2]), None)
        if locus is None:
            continue
        mem = P.members(us)
        t = S["table"][c]
        st = S["mod"][c][dk]["statements"]
        strands = [u["strand_chrom"] for u in mem]
        runs = W.run_length(strands)
        oth, pse, gap = [], [], []
        idx = [i for i, u in enumerate(us) if u["is_core"]]
        for x, y in zip(idx, idx[1:]):
            seg = us[x + 1:y]
            oth.append(sum(u["unit_kind"] == "other_gene" for u in seg))
        lab = {k: {u["gene_id"]: S["labels"][k][q["family_id"]].get(f'{q["hap"]}|{u["gene_id"]}', "?") for u in mem} for k in cuts}
        row = dict(locus=locus, cluster_rule=rule, family_label=e["family_id"], family_name=fam, haplotype=q["hap"], cluster=c, chrom=e["chrom"], start=e["start"], end=e["end"],
                   span_kb=round(q["span_bp"] / 1e3, 1), copies=len(mem), other_genes_inside=q["n_other_genes"], pseudogene_records_inside=q["n_pseudogene_records"],
                   assembly_gaps_inside=q["n_assembly_gaps"], excluded_interval=q["excluded_interval"],
                   orientation_runs=" ".join(f"{s}x{n}" for s, n in runs), n_orientation_runs=len(runs), longest_orientation_run=max(n for _, n in runs),
                   same_strand_neighbour_share=t["cooriented_fraction"], head_on_junctions=sum(x == "+" and y == "-" for x, y in zip(strands, strands[1:])),
                   back_to_back_junctions=sum(x == "-" and y == "+" for x, y in zip(strands, strands[1:])),
                   distance_between_copies_median_bp=t["intermember_dist_median"],
                   distance_between_copies_q25_q75_bp="%d-%d" % tuple(np.percentile([max(0, y["start0"] - x["end"]) for x, y in zip(mem, mem[1:])], [25, 75])) if len(mem) > 1 else "",
                   start_to_start_median_bp=st["start_step_median_bp"], regular_spacing=("supported" if st["spacing_regular"] else "not supported") + f" (P {st['spacing_p']:.3f})" if st["spacing_tested"] else "not tested",
                   steps_without_other_gene_share=t["uninterrupted_step_fraction"], other_genes_per_step="max %d; steps with one or more: %d of %d" % (max(oth) if oth else 0, sum(x > 0 for x in oth), len(oth)),
                   protein_similarity_median=t["sim_median"], protein_similarity_iqr=t["sim_iqr"])
        for k in cuts:
            L = [lab[k][u["gene_id"]] for u in mem]
            rl = W.run_length(L)
            cnt = {}
            for x in L:
                cnt[x] = cnt.get(x, 0) + 1
            nrun = {}
            for x, _ in rl:
                nrun[x] = nrun.get(x, 0) + 1
            row[f"classes_at_identity_{k}"] = len(cnt)
            row[f"largest_class_copies_at_{k}"] = max(cnt.values())
            row[f"copies_next_to_a_same_class_copy_at_{k}"] = sum(n for _, n in rl if n >= 2)
            row[f"classes_in_two_or_more_separate_runs_at_{k}"] = sum(1 for v in nrun.values() if v >= 2)
            row[f"copies_alone_in_their_class_at_{k}"] = sum(1 for v in cnt.values() if v == 1)
        mods = [m for m in S["mod"][c][dk]["modules"] if m["called"]]
        row.update(single_gene_repetition=("supported" if st["run_supported"] else "not supported") + f" (longest run {st['longest_run']}, P {st['run_p']:.3f})" if st["run_tested"] else f"not tested ({st['run_reason']})",
                   repeated_block="; ".join(f"{m['kind'].replace('_', ' ')}: {m['unit']} ({m['members_in_module']} copies, P {m['order_p']:.3f})" for m in mods) or f"none called ({st['module_reason'] or 'P above the limit'})",
                   strand_blocks=("supported" if st["orient_supported"] else "not supported") + f" (P {st['orient_p']:.3f})" if st["orient_tested"] else f"not tested ({st['orient_reason']})",
                   class_recurrence_at_a_lag=("supported" if st["lag_supported"] else "not supported") + f" (best lag {st['best_lag']}, P {st['lag_p']:.3f})" if st["lag_tested"] else "not tested",
                   counterpart_class=e.get("partner_correspondence_classes", ""), counterpart_clusters=e.get("homologous_partners", ""),
                   copies_in_segmental_duplications=e.get("members_overlapping_sd", ""), family_copies_genome_wide_Gar=e.get("family_copies_Gar", ""), family_copies_genome_wide_Mac=e.get("family_copies_Mac", ""),
                   copies_with_a_tree_group_earlier_build=sum(1 for u in mem if (q["hap"], u["gene_id"]) in hog), tree_groups_earlier_build=len({hog[(q["hap"], u["gene_id"])] for u in mem if (q["hap"], u["gene_id"]) in hog}),
                   in_shape_model=c in pos, axis1=fit["pca"]["scores"][pos[c], 0] if c in pos else "", axis2=fit["pca"]["scores"][pos[c], 1] if c in pos else "")
        n_slots = len([u for u in us if u["unit_kind"] != "assembly_gap"])
        gl = float(np.median([u["length_bp"] for u in mem]))
        row.update(facet_units_to_draw=n_slots, facet_mm_per_gene_slot_at_89mm=round(COLUMN_MM / n_slots, 2), facet_median_gene_width_mm_to_scale_at_89mm=round(gl / q["span_bp"] * COLUMN_MM, 3))
        rec.append(row)
        for u in us:
            g = dict(locus=locus, cluster_rule=rule, family_label=e["family_id"], haplotype=q["hap"], cluster=c, order=u["order"], unit_kind=u["unit_kind"], gene=u["gene_id"], chrom=u["chrom"],
                     start=u["start0"] + 1, end=u["end"], strand=u["strand_chrom"], length_bp=u["length_bp"], distance_to_previous_unit_bp=u["signed_dist_to_prev_bp"],
                     flags=u["flags"], description=str(u["detail"]).split("desc=")[-1] if "desc=" in str(u["detail"]) else "")
            if u["is_core"]:
                for k in cuts:
                    g[f"class_at_identity_{k}"] = lab[k][u["gene_id"]]
                g["tree_group_earlier_build"] = hog.get((q["hap"], u["gene_id"]), "")
            genes.append(g)
hd = "# TRIM-16 locus, architecture record per cluster and cluster rule (order F-C09, 2026-11-30); first runs on cluster rules not chosen by the author; classes at 0.7 = display only\n"
for name, rows in (("TRIM16_locus_architecture_record_2026-11-30.tsv", rec), ("TRIM16_locus_facet_table_per_gene_2026-11-30.tsv", genes), ("TRIM16_named_clusters_all_2026-11-30.tsv", names)):
    with open(os.path.join(a.out, name), "w", encoding="utf-8", newline="\n") as fh:
        fh.write(hd)
        pd.DataFrame(rows).to_csv(fh, sep="\t", index=False, lineterminator="\n", float_format="%.6g")
r = pd.DataFrame(rec)
n = pd.DataFrame(names)
print(n.groupby(["cluster_rule", "family_label", "family_name", "haplotype"]).copies.agg(["count", "sum", "max"]).to_string())
print(r[["locus", "cluster_rule", "family_label", "haplotype", "chrom", "start", "end", "copies", "other_genes_inside", "n_orientation_runs", "classes_at_identity_0.7",
         "facet_units_to_draw", "facet_mm_per_gene_slot_at_89mm", "facet_median_gene_width_mm_to_scale_at_89mm"]].to_string())

"""Report of the gfcarch 0.2.0 additions over the runs that have additions tables (read-only).
usage (from code\\):  python -B tools\\summarise_additions.py [--to ..\\RESULTS\\additions_2026-12-01\\REPORT_L21_additions_2026-12-01.txt]"""
import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(os.path.dirname(os.path.dirname(HERE)), "RESULTS")
ADD = os.path.join(RES, "additions_2026-12-01")
L39 = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L39_architecture_spec_vs_L21\RESULTS\PATTERN_counts_per_run_hap_2026-12-01.tsv"


def rd(p, **kw):
    try:
        return pd.read_csv(p, sep="\t", comment="#", low_memory=False, **kw)
    except (FileNotFoundError, pd.errors.EmptyDataError):
        return None


def miq(x, nd=2):
    x = pd.to_numeric(pd.Series(x), errors="coerce").dropna()
    if not len(x):
        return "no value"
    return f"{x.median():.{nd}f} (IQR {x.quantile(.25):.{nd}f}-{x.quantile(.75):.{nd}f}, n {len(x)})"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--to", default=os.path.join(ADD, "REPORT_L21_additions_2026-12-01.txt"))
    a = ap.parse_args()
    out = []
    w = out.append
    w("REPORT L21 additions (gfcarch 0.2.0; A1-A10 of the L39 brief): first runs on the existing cluster tables. 2026-12-01.")
    w("Nothing here is a number of record: the cluster tables are superseded (W32 500-kb baseline, assembly v1.0 coordinates) or not chosen (rank gap 2); pre-freeze copy universe.")
    w("Clusters = counted once (not a second family label of a locus, not in a masked interval). Median (IQR, n). Flags are descriptive and overlap; they are not classes.")
    for d in sorted(glob.glob(os.path.join(ADD, "run_*"))):
        if not os.path.isdir(d):
            continue
        run = os.path.basename(d)
        w("")
        w("=" * 110)
        w(f"RUN {run}")
        fl = rd(os.path.join(d, "cluster_pattern_flags.tsv"))
        if fl is None:
            w("  no flag table yet")
            continue
        for mn in (3, 5):
            x = fl[fl.n_members >= mn]
            w(f"  clusters >= {mn} members: Gar {int((x.hap == 'Gar').sum())} / Mac {int((x.hap == 'Mac').sum())}")
        # ---- A1
        w("  A1 multi-family composition (>= 3):")
        iv = fl[pd.to_numeric(fl.n_intervening_genes_between_members, errors="coerce") > 0]
        w(f"    clusters with >= 1 intervening gene: {len(iv)} of {len(fl)}; of these with >= 1 gene of another catalogue family: {int((iv.n_other_catalogue_families > 0).sum())}")
        w(f"    share of the intervening genes in another catalogue family, clusters with intervening genes: {miq(iv.other_family_gene_share)}")
        w(f"    intervening genes: {int(fl.n_intervening_genes_between_members.sum())}, of them in another catalogue family: {int(fl.n_intervening_genes_other_family.sum())}")
        # ---- A2 / A3
        for mn in (3, 5):
            x = fl[fl.n_members >= mn]
            for hap in ("Gar", "Mac"):
                h = x[x.hap == hap]
                t = h[h.spacing_cp_tested.astype(str) == "True"]
                tr = h[h.spacing_trend_tested.astype(str) == "True"]
                w(f"  A2 / A3 (>= {mn}) {hap}: subarrays >= 2 in {int((t.n_subarrays >= 2).sum())} / {len(t)} tested (expected false calls at alpha 0.01: {0.01 * len(t):.1f}); "
                  f"3 or more subarrays {int((t.n_subarrays >= 3).sum())}; largest subarray share where cut: {miq(t[t.n_subarrays >= 2].largest_subarray_share)}; "
                  f"density gradient supported {int((tr.spacing_trend_supported.astype(str) == 'True').sum())} / {len(tr)} tested (expected false {0.01 * len(tr):.1f}); "
                  f"class change point at >= 3 of 5 cut-offs {int((pd.to_numeric(h.class_cp_supported_cutoffs, errors='coerce') >= 3).sum())} / {int((pd.to_numeric(h.class_cp_tested_cutoffs, errors='coerce') > 0).sum())} tested")
        # ---- A4
        if "spacer_sim_median" in fl.columns:
            w("  A4 spacer homology (>= 3, both haplotypes):")
            w(f"    spacer k = 20 sharing per cluster: {miq(fl.spacer_sim_median, 3)}; TE bases excluded: {miq(fl.spacer_sim_te_excluded_median, 3)}; k = 13: {miq(fl.spacer_sim_k13_median, 3)}")
            w(f"    gene-body k = 20 sharing per cluster: {miq(fl.gene_body_sim_median, 3)}; spacer minus flanking gene bodies (one scale): {miq(fl.spacer_minus_genebody_kmer_sim, 3)}; "
              f"spacer minus flanking protein similarity (mixed scales): {miq(fl.spacer_minus_gene_sim, 3)}")
            ev = fl[fl.spacer_sim_median.notna()]
            w(f"    clusters with spacer sharing >= 0.5: {int((ev.spacer_sim_median >= 0.5).sum())} / {len(ev)} measured; >= 0.1: {int((ev.spacer_sim_median >= 0.1).sum())}; "
              f"TE-excluded >= 0.5: {int((ev.spacer_sim_te_excluded_median >= 0.5).sum())}; neighbouring spacers more alike than others (difference > 0.1): "
              f"{int((ev.spacer_adjacent_minus_nonadjacent > 0.1).sum())} / {int(ev.spacer_adjacent_minus_nonadjacent.notna().sum())}")
            g = fl[pd.to_numeric(fl.n_unit_pairs_gene_shared, errors="coerce") > 0]
            w(f"    step pairs whose gene bodies are shared (>= 0.5): in {len(g)} clusters; share of those pairs whose spacers are shared too, per cluster: {miq(g.unit_pairs_spacer_shared_given_gene_shared, 2)}")
            w(f"    neighbouring spacers aligned (>= 5 % shared 13-mers): identity per cluster {miq(fl.spacer_adjacent_identity_median, 3)}; aligned cover of all neighbour pairs <= 10 kb {miq(fl.spacer_adjacent_aligned_cover_median, 3)}")
            ng = rd(os.path.join(d, "spacer_NEG_random_pairs.tsv"))
            if ng is not None and len(ng):
                r = ng.iloc[0]
                w(f"    NEG- spacers of clusters on different chromosomes: {int(r.n_pairs)} pairs, median {r.get('median', float('nan')):.4f}, q95 {r.get('q95', float('nan')):.4f}, q99 {r.get('q99', float('nan')):.4f}, max {r.get('max', float('nan')):.3f}, share >= 0.1 {r.get('share_ge_0_1', float('nan')):.4f}")
        # ---- A5
        if "te_bp_share_of_spacers" in fl.columns:
            w(f"  A5 TE (joint library): TE share of the spacer bp per cluster {miq(fl.te_bp_share_of_spacers)}; relative to the chromosome-wide TE share {miq(fl.te_share_spacers_over_chrom)}; "
              f"steps with >= 500 bp TE {miq(fl.steps_with_te_fraction)}; TE share of member gene bodies {miq(fl.te_bp_share_of_member_bodies)}")
        # ---- A9 / integrity
        if "n_intra_cluster_sd_pairs" in fl.columns:
            for hap in ("Gar", "Mac"):
                h = fl[fl.hap == hap]
                w(f"  A9 {hap}: clusters with >= 1 intra-cluster SD pair {int((h.n_intra_cluster_sd_pairs > 0).sum())} / {len(h)}; with a block of >= 2 members {int((h.n_intra_cluster_blocks_ge2_members > 0).sum())}; "
                  f">= half of the members in blocks {int((h.members_in_intra_cluster_sd_blocks_share >= 0.5).sum())}; pairs {int(h.n_intra_cluster_sd_pairs.sum())}")
        if "members_with_L08_state" in fl.columns:
            k = fl[fl.members_with_L08_state > 0]
            w(f"  integrity (L08 per-copy states; TRIM / C-type lectin repertoires only): clusters with >= 1 member state {len(k)}; members with a state {int(k.members_with_L08_state.sum())}; "
              f"tree-eligible share per cluster {miq(k.members_tree_eligible_share)}; fragment share {miq(k.members_fragment_share)}")
        # ---- flags
        cnt = rd(os.path.join(d, "pattern_flag_counts.tsv"))
        if cnt is not None:
            w("  FLAGS, true / evaluable (Gar | Mac):")
            for sub in ("minimum 3", "minimum 5"):
                x = cnt[cnt.subset == sub]
                parts = []
                for f in [f for f in x.flag.unique()]:
                    g_, m_ = x[(x.flag == f) & (x.hap == "Gar")], x[(x.flag == f) & (x.hap == "Mac")]
                    if len(g_) and len(m_):
                        parts.append(f"{f} {int(g_.n_true.iloc[0])}/{int(g_.n_evaluable.iloc[0])} | {int(m_.n_true.iloc[0])}/{int(m_.n_evaluable.iloc[0])}")
                w(f"    {sub}: " + "; ".join(parts))
            ov = rd(os.path.join(d, "pattern_flag_overlap_long.tsv"))
            if ov is not None:
                o = ov[(ov.subset == "minimum 3") & (ov.flag_row < ov.flag_col) & ~ov.flag_row.str.contains("x_|S2_|S5_") & ~ov.flag_col.str.contains("x_|S2_|S5_")]
                o = o.groupby(["flag_row", "flag_col"]).n_both.sum().sort_values(ascending=False).head(10)
                w("    largest overlaps (minimum 3, both haplotypes): " + "; ".join(f"{a_} x {b_} {int(v)}" for (a_, b_), v in o.items()))
        # ---- L39 regression of the L39 rules
        l39 = rd(L39)
        if l39 is not None and run in set(l39.run):
            x = l39[(l39.run == run) & (l39.subset == "min3")]
            mp = {"P1_homogeneous_tandem": "P1_homogeneous_tandem", "P2_multi_variant_tandem": "P2_multi_variant_tandem", "P3_composite_periodic": "P3_composite_periodic",
                  "P4_mixed_orientation": "P4_inverted_or_mixed_orientation", "P5_interrupted": "P5_interrupted", "P6x_partitioned_L39_proxy": "P6_internally_partitioned",
                  "S1_regular": "S1_regular", "S4_sequence_partitioned": "S4_sequence_partitioned", "S6x_nested_L39_proxy": "S6_nested"}
            parts = []
            for mine, theirs in mp.items():
                for hap in ("Gar", "Mac"):
                    a_ = int((fl[(fl.hap == hap)][mine].astype(str) == "True").sum())
                    b_ = int(x[x.hap == hap][theirs].iloc[0])
                    parts.append(f"{mine} {hap} {a_} vs L39 {b_}")
            w("    the L39 rules recomputed here vs the L39 table (minimum 3; L39 counted 3-4-gene second labels and masked clusters as eligible, this table does not {definition}): " + "; ".join(parts))
        # ---- profiles / agreement
        pa = rd(os.path.join(d, "homologous_pair_flag_agreement.tsv"))
        if pa is not None and "concordance" in pa.columns:
            t = pa[pa.state == "tested"]
            w(f"  Gar-Mac agreement of flags inside homologous cluster pairs (one pair per family; {int(t.n_pairs.iloc[0]) if len(t) else 0} pairs; {len(t)} flags tested, Bonferroni {0.05 / max(1, len(t)):.4f}):")
            for r in t.itertuples():
                w(f"    {r.flag}: concordance {r.concordance:.2f} vs NEG- re-paired median {r.NEG_repaired_median:.2f} (q95 {r.NEG_repaired_q95:.2f}); P {r.p_more_concordant_than_repaired:.3f}; both {r.both}, one side {r.only_cluster_a + r.only_cluster_b}, neither {r.neither}")
        pf = rd(os.path.join(d, "family_flag_profiles.tsv"))
        if pf is not None and "profile_abs_difference_mean" in pf.columns:
            b = pf[(pf.n_clusters_Gar >= 3) & (pf.n_clusters_Mac >= 3)]
            w(f"  family profiles: families with >= 3 clusters in each haplotype {len(b)}; mean |share Gar - share Mac| over flags per family: {miq(b.profile_abs_difference_mean)}")
        # ---- A6
        ft = rd(os.path.join(d, "family_architecture_similarity_test.tsv"))
        if ft is not None:
            w("  A6 same-family clusters alike? (statistic = median over families of the mean fingerprint distance within the family; NEG- = permuted labels)")
            for r in ft.itertuples():
                if getattr(r, "state", "") == "tested":
                    w(f"    {r.model}, {r.hap}, {r.scope}: {r.statistic:.2f} vs NEG- {r.NEG_permuted_labels_median:.2f} (q05 {r.NEG_permuted_labels_q05:.2f}); ratio {r.ratio_to_permuted:.2f}; P {r.p_more_alike_than_permuted_labels:.3f}; {int(r.n_families)} families, {int(r.n_clusters)} clusters")
                else:
                    w(f"    {r.model}, {r.hap}, {r.scope}: {getattr(r, 'state', '')}")
        # ---- A7
        dm = rd(os.path.join(d, "fingerprint_damage_real_loci.tsv"))
        if dm is not None:
            w("  A7 element removal on real loci (minimum 5 model):")
            for r in dm.itertuples():
                if "axis" in r.statistic or "k = 2 " in r.statistic or r.level.startswith("0"):
                    w(f"    {r.level}: {r.statistic.split(',')[0][:95]}: {r.value:.3g}" + (f" (IQR {r.q25:.3g}-{r.q75:.3g}; q95 {r.q95:.3g}; loci {int(r.n_loci)}; draws {int(r.n_draws)})" if r.q25 == r.q25 else ""))
        # ---- sens
        se = rd(os.path.join(d, "continuum_with_added_features.tsv"))
        if se is not None and "k" in se.columns:
            w("  continuum with the added features (types rule: silhouette P <= 0.05 / 7 AND subsample index >= 0.80):")
            for m_, g in se[se.k.notna()].groupby("model", sort=False):
                k2 = g[g.k == 2].iloc[0]
                best = g.sort_values("subsample_ari_median", ascending=False).iloc[0]
                ok = g[(g.p_silhouette <= 0.05 / len(g)) & (g.subsample_ari_median >= 0.80)]
                w(f"    {m_}: {int(k2.n_loci)} loci, {int(k2.n_features)} features; k = 2 silhouette {k2.silhouette:.2f} vs NEG- q95 {k2.NEG_unimodal_reference_q95:.2f}, subsample index {k2.subsample_ari_median:.2f} (IQR {k2.subsample_ari_q25:.2f}-{k2.subsample_ari_q75:.2f}); "
                  f"highest index over k: {best.subsample_ari_median:.2f} at k = {int(best.k)}; cuts passing the types rule: {', '.join(str(int(v)) for v in ok.k) or 'none'}")
                if isinstance(k2.get("added_features_in_model", ""), str) and k2.get("added_features_in_model", ""):
                    w(f"      added features in the model: {k2.added_features_in_model}")
                if isinstance(k2.get("added_features_dropped", ""), str) and k2.get("added_features_dropped", ""):
                    w(f"      added features dropped by the rules: {k2.added_features_dropped[:600]}")
            for r in se[se.k.isna()].itertuples():
                if isinstance(r.statistic, str) and r.statistic.startswith("axis"):
                    w(f"    {r.model}: {r.statistic}: {r.note}")
        # ---- named loci
        nl = rd(os.path.join(d, "named_loci_record.tsv"))
        if nl is not None:
            w("  NAMED LOCI (largest cluster of the name per haplotype under this rule):")
            for r in nl.to_dict("records"):
                if not isinstance(r.get("cluster_id"), str) or not r["cluster_id"]:
                    w(f"    {r['named_locus']}: {r.get('note', '')}")
                    continue

                def g(k, nd=2):
                    v = pd.to_numeric(pd.Series([r.get(k)]), errors="coerce").iloc[0]
                    return "na" if v != v else (f"{v:.{nd}f}" if abs(v - round(v)) > 1e-9 else str(int(round(v))))
                w(f"    {r['named_locus']} {r['hap']} {r.get('chrom', '')}:{float(r.get('start', 0)) / 1e6:.2f}-{float(r.get('end', 0)) / 1e6:.2f} Mb ({g('n_members')} copies): other catalogue families {g('n_other_catalogue_families')} "
                  f"(share of intervening genes {g('other_family_gene_share')}); subarrays {g('n_subarrays')} (largest {g('largest_subarray_share')}); class segments {g('n_class_segments')}; "
                  f"gradient rho {g('spacing_trend_rho_chrom_order')} (P {g('spacing_trend_p', 3)}); spacer sharing {g('spacer_sim_median', 3)} (TE excluded {g('spacer_sim_te_excluded_median', 3)}), gene bodies {g('gene_body_sim_median', 3)}; "
                  f"TE share of spacers {g('te_bp_share_of_spacers')} ({g('te_share_spacers_over_chrom')} x chromosome); intra-cluster SD pairs {g('n_intra_cluster_sd_pairs')}, members in blocks {g('members_in_intra_cluster_sd_blocks')}; "
                  f"L08 states {r.get('L08_states') if isinstance(r.get('L08_states'), str) and r.get('L08_states') else 'none'}; flags: {r.get('flags_true') if isinstance(r.get('flags_true'), str) and r.get('flags_true') else 'none'}")
    ct = rd(os.path.join(ADD, "additions_control_results.tsv"))
    if ct is not None:
        w("")
        w("CONTROLS (synthetic loci, 30 per cell, each cell judged alone): " + "; ".join(f"{r.control_group} {r.addition} | {r.case} | {r.cell}: {r.n_called}/{r.n_tested}" + ("" if r.passed else " (OUTSIDE)") for r in ct.itertuples()))
    with open(a.to, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    sys.exit(main())

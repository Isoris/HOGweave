"""Report of the fix round (gfcarch 0.2.1) on the run on the cluster table of record, with the earlier W32 numbers beside.
No TE number is written (verifier U10). usage (from code\\):  python -B tools\\summarise_additions_fix.py"""
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(os.path.dirname(os.path.dirname(HERE)), "RESULTS")
NEW = os.path.join(RES, "additions_fix_2026-12-01", "run_L24_gap500kb_record")
OLD = os.path.join(RES, "additions_2026-12-01", "run_W32_gap500kb_baseline")
OUT = os.path.join(RES, "additions_fix_2026-12-01", "REPORT_L21_additions_fix_round_2026-12-01.txt")


def rd(p, **kw):
    try:
        return pd.read_csv(p, sep="\t", comment="#", low_memory=False, **kw)
    except (FileNotFoundError, pd.errors.EmptyDataError):
        return None


def miq(x, nd=3):
    x = pd.to_numeric(pd.Series(x), errors="coerce").dropna()
    return "no value" if not len(x) else f"{x.median():.{nd}f} (IQR {x.quantile(.25):.{nd}f}-{x.quantile(.75):.{nd}f}, n {len(x)})"


def T(s):
    return s.astype(str) == "True"


out = []
w = out.append
fl = rd(os.path.join(NEW, "cluster_pattern_flags.tsv"))
fl = fl[fl.counted_once.astype(str) == "True"].copy()
old = rd(os.path.join(OLD, "cluster_pattern_flags.tsv"))
w("REPORT L21 additions, FIX ROUND after the verifier (gfcarch 0.2.1), run on the cluster table of record. 2026-12-01.")
w("Table of record: 500-kb rule, >= 3 members of one catalogue label, L24 universe (W33 membership M046, v1.0.2 mask): 350 Gar / 302 Mac clusters; >= 5: 233 / 195.")
w("Still pre-freeze: catalogue membership M046 used the 17-species orthogroups (name + orthogroup rule); a rebuilt catalogue after the OrthoFinder rerun changes these rows {data version}.")
w("Wording rules of this report: 'share exact 20-mers' (never homology); flags are descriptive and overlap; no TE number (no filtered library yet). Median (IQR, n).")
w(f"Clusters counted once (not a second label of a locus, not masked): Gar {(fl.hap == 'Gar').sum()} / Mac {(fl.hap == 'Mac').sum()}; >= 5 members: {((fl.hap == 'Gar') & (fl.n_members >= 5)).sum()} / {((fl.hap == 'Mac') & (fl.n_members >= 5)).sum()}. Earlier table (W32): {(old.hap == 'Gar').sum()} / {(old.hap == 'Mac').sum()}.")
w("")
w("1. SPACING STRUCTURE (U01): one boundary step per cluster, two nulls, 999 draws, BH over the tested clusters")
t = fl[T(fl.structure_tested)]
w(f"  tested (>= 6 members): {len(t)}; states: " + "; ".join(f"{k} {v}" for k, v in t.spacing_structure.value_counts().items()))
w(f"  uncorrected P <= 0.01 under the position null: {(t.p_position_null <= 0.01).sum()}; q <= 0.05: {(t.q_position_null <= 0.05).sum()}; under the step-shuffle null: P <= 0.01 {(t.p_step_shuffle_null <= 0.01).sum()}, q <= 0.05 {(t.q_step_shuffle_null <= 0.05).sum()}")
ls = t[t.spacing_structure == "one long step"]
w(f"  'one long step' clusters: {len(ls)} (Gar {(ls.hap == 'Gar').sum()} / Mac {(ls.hap == 'Mac').sum()}); step length {miq(ls.boundary_step_bp / 1000, 0)} kb; the step is the single largest of the cluster in {T(ls.boundary_is_largest_step).sum()}; "
  f"holds >= 1 other gene in {(ls.boundary_other_genes >= 1).sum()}, >= 5 in {(ls.boundary_other_genes >= 5).sum()}; other genes in the step {miq(ls.boundary_other_genes, 0)}")
sb = t[t.spacing_structure == "subarrays"]
w(f"  'subarrays' (both nulls, no other gene in the boundary): {len(sb)}" + ("" if not len(sb) else ": " + "; ".join(f"{r.family_name} {r.hap} ({r.n_members})" for r in sb.itertuples())))
w(f"  orientation runs (own descriptor): clusters with one strand run {(fl.n_strand_runs == 1).sum()} of {len(fl)}; two runs {(fl.n_strand_runs == 2).sum()}; three or more {(fl.n_strand_runs >= 3).sum()}; runs per cluster with >= 6 members {miq(fl[fl.n_members >= 6].n_strand_runs, 0)}")
w("")
w("2. DENSITY GRADIENT (U02)")
pw = rd(os.path.join(NEW, "gradient_power_table.tsv"))
if pw is not None:
    w("  power on planted gradients at the observed spacing variability (log10 noise SD %.2f): " % pw.log10_noise_sd.iloc[0] + "; ".join(f"n {int(r.n_members)} x{r.gradient_fold_first_to_last_step:g}: {r.power:.2f}" for r in pw.itertuples()))
w("  state of the clusters: " + "; ".join(f"{k} {v}" for k, v in fl.spacing_trend_state.value_counts().items()))
w(f"  calls among the tested clusters (uncorrected, alpha 0.01): {T(fl.spacing_trend_supported).sum()} of {T(fl.spacing_trend_tested).sum()} = the false-call level; to be written 'not testable at these sizes', not 'not detected'")
w("")
w("3. MULTI-FAMILY COMPOSITION (U03): four classes of labelled intervening genes")
iv = rd(os.path.join(NEW, "cluster_intervening_genes.tsv"))
if iv is not None:
    iv = iv[iv.cluster_id.isin(set(fl.cluster_id))]
    vc = iv.intervening_class.value_counts()
    n = len(iv)
    w(f"  intervening protein-coding genes: {n}; " + "; ".join(f"{k} {vc.get(k, 0)} ({vc.get(k, 0) / n:.1%})" for k in ("other_family_unit", "own_label_elsewhere", "same_family_unit", "broad_label_only", "no_catalogue_label")))
    d = iv[iv.intervening_class == "other_family_unit"]
    w(f"  HEADLINE (other family unit only): {len(d)} of {n} intervening genes ({len(d) / n:.1%}) in {d.cluster_id.nunique()} clusters; flag X1 (>= 0.25 of the steps): Gar {(T(fl.X1_multi_family_composite) & (fl.hap == 'Gar')).sum()} / Mac {(T(fl.X1_multi_family_composite) & (fl.hap == 'Mac')).sum()}")
    w(f"  clusters of a broad label (flagged, family_is_broad_label): {T(fl.family_is_broad_label).sum()}")
w("")
w("4. SPACERS SHARING EXACT 20-MERS (U04)")
ev = fl[fl.spacer_sim_median.notna()]
w(f"  per cluster, spacer pairs: containment (shared / smaller) {miq(ev.spacer_sim_median)}; Jaccard {miq(ev.spacer_jaccard_median)}; low-complexity 20-mers removed {miq(ev.spacer_sim_lowcomplexity_removed_median)}")
w(f"  member gene bodies: containment {miq(fl.gene_body_sim_median)}; Jaccard {miq(fl.gene_body_jaccard_median)}")
w(f"  clusters with spacer containment >= 0.5: {(ev.spacer_sim_median >= 0.5).sum()} of {len(ev)} measured; with Jaccard >= 0.5: {(ev.spacer_jaccard_median >= 0.5).sum()}; containment >= 0.1: {(ev.spacer_sim_median >= 0.1).sum()}")
ng = rd(os.path.join(NEW, "spacer_NEG_random_pairs.tsv"))
if ng is not None and len(ng):
    r = ng.iloc[0]
    w(f"  NEG- spacers of clusters on different chromosomes ({int(r.n_pairs)} pairs): median {r['median']:.4f}, q95 {r.q95:.4f}, q99 {r.q99:.4f}, share >= 0.1 {r.share_ge_0_1:.4f}")
w("")
w("5. INTRA-CLUSTER SD PAIRS (U05)")
sp = rd(os.path.join(NEW, "cluster_intra_sd_pairs.tsv"))
if sp is not None:
    sp = sp[sp.cluster_id.isin(set(fl.cluster_id))]
    w(f"  pairs with both copies inside one cluster: {len(sp)} in {sp.cluster_id.nunique()} clusters; self-offset (array aligned against itself) {(sp.pair_class == 'self-offset').sum()}; separate copies {(sp.pair_class == 'separate copies').sum()}")
    w(f"  clusters with a block of >= 2 members made of self-offset pairs only (= tandem unit, not nesting): {(fl.n_blocks_ge2_members_self_offset_only > 0).sum()}; with separate-copy pairs: {(fl.n_blocks_ge2_members_separate_copies > 0).sum()}; flag S6 (>= half of the members in separate-copy blocks): {T(fl.S6_nested).sum()}")
    w(f"  tandem unit length from the offsets, clusters with a self-offset pair: {miq(fl.tandem_unit_offset_bp_median, 0)} bp")
w("")
w("6. FLAGS (true / evaluable, Gar | Mac; minimum 3)")
cnt = rd(os.path.join(NEW, "pattern_flag_counts.tsv"))
x = cnt[cnt.subset == "minimum 3"]
parts = []
for f in x.flag.unique():
    g_, m_ = x[(x.flag == f) & (x.hap == "Gar")], x[(x.flag == f) & (x.hap == "Mac")]
    if len(g_) and len(m_):
        parts.append(f"{f} {int(g_.n_true.iloc[0])}/{int(g_.n_evaluable.iloc[0])} | {int(m_.n_true.iloc[0])}/{int(m_.n_evaluable.iloc[0])}")
w("  " + "; ".join(parts))
w("")
w("7. Gar-Mac AGREEMENT OF FLAGS inside homologous cluster pairs (U06): size-stratified re-pairing is the null of record")
pa = rd(os.path.join(NEW, "homologous_pair_flag_agreement.tsv"))
tt = pa[pa.state == "tested"]
w(f"  {int(tt.n_pairs.iloc[0])} pairs (one per family); {len(tt)} flags tested; Bonferroni {0.05 / len(tt):.4f}; 1,999 draws (smallest P 0.0005)")
w(f"  pass under the size-stratified null: {', '.join(tt[T(tt.passes_bonferroni_size_stratified)].flag) or 'none'}")
w(f"  pass under free re-pairing only: {', '.join(tt[T(tt.passes_bonferroni_free_repairing) & ~T(tt.passes_bonferroni_size_stratified)].flag) or 'none'}")
for r in tt.itertuples():
    w(f"    {r.flag}: concordance {r.concordance:.2f}; stratified NEG- {r.NEG_size_stratified_median:.2f} (q95 {r.NEG_size_stratified_q95:.2f}), P {r.p_size_stratified:.4f}; free NEG- {r.NEG_free_repairing_median:.2f}, P {r.p_free_repairing:.4f}; both {r.both}, one side {r.only_cluster_a + r.only_cluster_b}, neither {r.neither}; evaluable pairs {r.n_pairs_evaluable}")
w("")
w("8. SAME FAMILY ALIKE (A6; holds under the verifier's size-matched variants)")
ft = rd(os.path.join(NEW, "family_architecture_similarity_test.tsv"))
for r in ft.itertuples():
    if getattr(r, "state", "") == "tested":
        w(f"  {r.model}, {r.hap}, {r.scope}: {r.statistic:.2f} vs NEG- permuted labels {r.NEG_permuted_labels_median:.2f} (q05 {r.NEG_permuted_labels_q05:.2f}); ratio {r.ratio_to_permuted:.2f}; P {r.p_more_alike_than_permuted_labels:.3f}; {int(r.n_families)} families, {int(r.n_clusters)} clusters")
w("")
w("9. ELEMENT REMOVAL (A7)")
dm = rd(os.path.join(NEW, "fingerprint_damage_real_loci.tsv"))
for r in dm.itertuples():
    if "axis" in r.statistic or r.level.startswith("0"):
        w(f"  {r.level}: {r.statistic.split(',')[0][:80]}: {r.value:.3g}" + (f" (IQR {r.q25:.2g}-{r.q75:.2g}; q95 {r.q95:.1g}; loci {int(r.n_loci)}; draws {int(r.n_draws)})" if r.q25 == r.q25 else ""))
w("")
w("10. TWO-GROUP CUT WITH THE ADDED FEATURES (U09): reported as what it is")
se = rd(os.path.join(NEW, "continuum_with_added_features.tsv"))
for m_, g in se[se.k.notna()].groupby("model", sort=False):
    k2 = g[g.k == 2].iloc[0]
    ok = g[(g.p_silhouette <= 0.05 / len(g)) & (g.subsample_ari_median >= 0.80)]
    w(f"  {m_}: {int(k2.n_loci)} loci; k = 2 silhouette {k2.silhouette:.2f} vs NEG- q95 {k2.NEG_unimodal_reference_q95:.2f}; subsample index {k2.subsample_ari_median:.2f} (IQR {k2.subsample_ari_q25:.2f}-{k2.subsample_ari_q75:.2f}); cuts passing the types rule: {', '.join(str(int(v)) for v in ok.k) or 'none'}")
for r in se[se.k.isna()].itertuples():
    if isinstance(r.statistic, str) and r.statistic.startswith("U09"):
        w(f"    {r.model}: {r.statistic[5:60]}: {r.note}")
w("  Reading: where a two-group cut passes, it is one threshold on gene-body sharing of exact 20-mers (a zero-inflated continuous descriptor); it is not a type of architecture.")
w("")
w("11. NAMED LOCI on the table of record (up to three clusters of the name per haplotype)")
nl = rd(os.path.join(NEW, "named_loci_record.tsv"))


def g(r, k, nd=2):
    v = pd.to_numeric(pd.Series([r.get(k)]), errors="coerce").iloc[0]
    return "na" if v != v else (f"{v:.{nd}f}" if abs(v - round(v)) > 1e-9 else str(int(round(v))))


for r in nl.to_dict("records"):
    if not isinstance(r.get("cluster_id"), str) or not r["cluster_id"]:
        w(f"  {r['named_locus']}: {r.get('note', '')}")
        continue
    s = lambda k: r.get(k) if isinstance(r.get(k), str) and r.get(k) else "none"      # noqa: E731
    w(f"  {r['named_locus']} {r['hap']} cluster {g(r, 'rank_by_members')} [{r['family_id']} {r.get('family_name', '')}] {r.get('chrom', '')}:{float(r.get('start', 0)) / 1e6:.2f}-{float(r.get('end', 0)) / 1e6:.2f} Mb, {g(r, 'n_members')} members: "
      f"spacing {s('spacing_structure')} (boundary step {g(r, 'boundary_step_bp')} bp with {g(r, 'boundary_other_genes')} other genes; q position {g(r, 'q_position_null', 3)}, q step shuffle {g(r, 'q_step_shuffle_null', 3)}); strand runs {s('strand_runs')}; "
      f"intervening genes of another family unit {g(r, 'n_intervening_other_family_unit')} (same unit {g(r, 'n_intervening_same_family_unit')}, own label {g(r, 'n_intervening_own_label_elsewhere')}, broad {g(r, 'n_intervening_broad_label_only')}, no label {g(r, 'n_intervening_no_catalogue_label')}); "
      f"spacers share 20-mers: containment {g(r, 'spacer_sim_median', 3)}, Jaccard {g(r, 'spacer_jaccard_median', 3)}, length ratio {g(r, 'spacer_length_ratio_max_over_min', 1)}, spacers used {g(r, 'n_spacers_used')}; gene bodies {g(r, 'gene_body_sim_median', 3)} (Jaccard {g(r, 'gene_body_jaccard_median', 3)}); "
      f"SD pairs self-offset {g(r, 'n_self_offset_pairs')} (unit {g(r, 'tandem_unit_offset_bp_median')} bp; members covered {g(r, 'members_in_self_offset_alignment')}), separate copies {g(r, 'n_separate_copy_pairs')}; L08 states {s('L08_states')}; flags: {s('flags_true')}")
with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
    fh.write("\n".join(out) + "\n")
print("\n".join(out))
sys.exit(0)

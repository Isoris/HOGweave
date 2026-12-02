"""Lane L104 step 5: the organisation tables of the 81 unit clusters in the column layout of the HOGweave export.

    python -B export_units.py

Reads the gfcarch run of this lane (D:\\...\\L104_2026-12-02\\run_L104_unit_clusters + additions), the member manifest and the
projection table; writes RESULTS\\organisation_*_UNITS_2026-12-02.tsv, the per-cluster organisation.tsv files, the comparison
with the overlapping label clusters of the record run, and the tables keyed by source_cluster_id that the L93 exporter reads
(organisation_run_dir / organisation_additions_dir layout). The column mapping is the one of hogweave_export.layers.organisation."""
import collections
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import l104_paths as L                      # noqa: E402
import fixround_lib as FX                   # noqa: E402

CUT = "0.7"
NC = "nc"                                   # token of a member without sequence class
NOCLASS = re.compile(r"^u[A-Z]+$")
FLAG = re.compile(r"^[PSX]\d")
OCOLS = ["cluster_id", "source_cluster_id", "family_id", "organisation", "organisation_reason", "n_members", "n_other_genes_in_span", "median_distance_between_members_bp", "spacing_structure",
         "cooriented_fraction", "strand_runs", "n_intervening_genes", "n_sequence_classes", "signed_class_path", "periodic_module_statement", "n_modules_called", "modules", "n_subarrays",
         "pattern_flags", "flags_set_n", "in_shape_model", "te_bp_share_of_spacers"]
GCOLS = ["cluster_id", "source_cluster_id", "family_id", "haplotype", "chrom", "order", "unit_kind", "gene_id", "label_path", "signed_token", "start", "end", "strand_chrom", "strand_rel",
         "gap_to_prev_bp", "copy_category", "biotype", "other_family_id", "flags"]
GEXTRA = ["member_order", "copy_id", "has_gene_model", "annotated", "orthogroup", "tree_group", "group_kind", "counted", "assignment_state", "strand_in_copies_tsv", "strand_source", "sequence_class_gfcarch"]
MCOLS = ["cluster_id", "source_cluster_id", "module_id", "kind", "called", "reason", "unit", "unit_genes", "n_repeats", "members_in_module", "n_members", "coverage", "first_member_order",
         "last_member_order", "order_p", "boundary_uncertainty", "module_P_nominal", "module_q_BH", "call_wording", "unit_shown", "unit_copies_agreement", "first_member_order_gfcarch_0based", "last_member_order_gfcarch_0based"]
HCOLS = ["pair_id", "cluster_a", "cluster_b", "correspondence_class", "correspondence_support", "state", "n_a", "n_b", "d_signed", "d_unsigned", "part_copy_number", "part_class_turnover",
         "part_reordering", "part_orientation", "orientation_used", "class_jaccard", "retained_copies", "retained_share_of_smaller", "module_homology", "correspondence_state"]
CLASS_FLAGS = ("P1_homogeneous_tandem", "P2_multi_variant_tandem", "P3_composite_periodic", "S4_sequence_partitioned", "S4c_class_change_point", "S5_recurrent_composite_blocks")
SD_FLAGS = ("S6_nested", "S6x_nested_L39_proxy")
BH_FLAGS = ("P6_internally_partitioned", "S2_compartmentalized", "X3_one_long_step")
UNIT_FLAGS = ("P5u_interrupted_by_unrelated_genes", "X1_multi_family_composite")
SEED_FLAGS = ("P4s_strand_blocks_supported", "S1_regular")


def nruns(strands):
    """strand runs over the members that have a strand (+ / -)"""
    s = [x for x in strands if x in ("+", "-")]
    return sum(1 for i, x in enumerate(s) if i == 0 or x != s[i - 1])


def tok(label, strand):
    return (NC if NOCLASS.match(label) else label) + (strand if strand in "+-" else ".")


def main():
    rd, ad = L.RUN, L.ADD
    ct = {r["cluster_id"]: r for r in L.read_tsv(os.path.join(L.DER, f"unit_clusters_for_gfcarch_L104_{L.DATE}.tsv"))}
    man = collections.defaultdict(list)
    for r in L.read_tsv(os.path.join(L.DER, f"unit_cluster_members_L104_{L.DATE}.tsv")):
        man[r["cluster_id"]].append(r)
    gp = collections.defaultdict(list)
    for r in L.read_tsv(os.path.join(rd, "cluster_gene_path.tsv")):
        gp[r["cluster_id"]].append(r)
    for v in gp.values():
        v.sort(key=lambda r: int(r["order"]))
    st = {r["cluster_id"]: r for r in L.read_tsv(os.path.join(rd, "cluster_path_statements.tsv")) if r["cutoff_key"] == CUT}
    mods = collections.defaultdict(list)
    for r in L.read_tsv(os.path.join(rd, "cluster_recurrent_modules.tsv")):
        if r["cutoff_key"] == CUT:
            mods[r["cluster_id"]].append(r)
    hom = [r for r in L.read_tsv(os.path.join(rd, "homologous_cluster_architecture_comparison.tsv")) if r["cutoff_key"] == CUT]
    fl = {r["cluster_id"]: r for r in L.read_tsv(os.path.join(ad, "cluster_pattern_flags.tsv"))}
    sub = collections.defaultdict(list)
    for r in L.read_tsv(os.path.join(ad, "cluster_subarrays.tsv")):
        if r["segmentation"] == "spacing":
            sub[r["cluster_id"]].append(r)
    bnd = {r["cluster_id"]: r for r in L.read_tsv(os.path.join(ad, "cluster_spacing_boundaries.tsv"))}
    isd = collections.defaultdict(list)
    for r in L.read_tsv(os.path.join(ad, "cluster_intra_sd_pairs.tsv")):
        isd[r["cluster_id"]].append(r)
    prj = {r["cluster_id"]: r for r in L.read_tsv(os.path.join(L.RES, f"organisation_model_projection_UNITS_{L.DATE}.tsv"))}
    X = FX.extra()
    CDEF = FX.class_definition(X)
    Q, NT = FX.bh([m for v in mods.values() for m in v])
    union = FX.label_union()
    sd95 = L.read_tsv(os.path.join(L.L95_T, "sd_pairs.tsv"))
    cpy = [r for r in L.read_tsv(os.path.join(L.SNAP, "copies.tsv")) if r["family_unit"] in L.UNITS]
    cpy_by = {r["copy_id"]: r for r in cpy}
    outside = []
    FL = [k for k in next(iter(fl.values())).keys() if FLAG.match(k)]
    with open(os.path.join(L.EXP_T, "organisation_per_cluster.tsv"), encoding="utf-8") as fh:
        exp_cols = next(l for l in fh if not l.startswith("#")).rstrip("\n").split("\t")
    sdo = [c for c in exp_cols if c.startswith("sd_org__")]
    assert exp_cols[:len(OCOLS)] == OCOLS, "layout of the export changed"
    xcols = ["l104__members_without_gene_model", "l104__members_without_sequence_class", "l104__members_strand_not_recorded", "l104__members_strand_from_annotation_record", "l104__strand_runs_counted_here", "l104__strand_runs_without_the_members_with_annotation_strand", "l104__n_classes_gfcarch_with_own_class_per_member_without_protein",
             "l104__module_test", "l104__spacing_test", "l104__boundary_step_bp", "l104__boundary_other_genes", "l104__q_position_null", "l104__q_step_shuffle_null", "l104__n_strand_runs",
             "l104__flags_not_evaluable", "l104__sd_pairs_both_ends_inside", "l104__sd_pairs_self_offset", "l104__sd_pairs_separate_copies", "l104__members_in_sd_blocks", "l104__sd_source",
             "l104__spacer_c20_containment_median", "l104__intervening_other_family_unit", "l104__intervening_same_family_unit", "l104__intervening_no_catalogue_label",
             "l104__projection_state", "l104__PC1", "l104__PC2", "l104__nearest_record_cluster", "l104__component_id", "l104__counterpart",
             "l104__module_P_nominal", "l104__module_q_BH", "l104__module_row_with_smallest_P", "l104__classes_within_cluster_pool", "l104__largest_class_within_cluster_pool", "l104__largest_class_unit_pool",
             "l104__share_members_without_sequence_class", "l104__ge_20pct_members_without_sequence_class", "l104__projection_state_classes_over_members_with_protein", "l104__PC1_classes_over_members_with_protein", "l104__PC2_classes_over_members_with_protein",
             "l104__projection_set_to_show", "l104__copies_of_record_not_unit_member", "l104__interruption_features_without_them", "l104__strand_runs_if_a_copy_without_strand_is_its_own_run", "l104__sd_pairs_one_end_inside", "l104__unit_candidates_not_counted_inside_the_boundary_step", "l104__notes"]
    rows, grows, mrows = [], [], []
    pc_dir = os.path.join(L.BIG, "per_cluster")
    for cid, c in ct.items():
        g, f, p = gp.get(cid, []), fl.get(cid), st.get(cid)
        s = c["source_cluster_id"]
        if not g:
            rows.append(dict(cluster_id=cid, source_cluster_id=s, family_id=c["family_id"], organisation="not_computed", organisation_reason="no path row in the gfcarch run of lane L104"))
            continue
        mem = [r for r in g if r["unit_kind"] == "member"]
        mm = {r["gfcarch_gene_id"]: r for r in man[cid]}
        nomodel = [r for r in mem if mm[r["gene_id"]]["has_gene_model"] != "yes"]
        nocls = [r for r in mem if NOCLASS.match(r["label_path"])]
        nostr = [r for r in mem if r["strand_chrom"] not in "+-"]
        flags_true = [k for k in FL if f and f.get(k) == "True"]
        flags_ne = [k for k in FL if f and f.get(k) == ""]
        # ---- fix round C1 / C2: module ranges as 1-based copy ranks (gfcarch numbers them from 0), nominal P, BH q, wording
        toks = [tok(x["label_path"], x["strand_chrom"]) for x in mem]
        mlist = []
        for m in mods.get(cid, []):
            m2 = dict(m, first_member_order_gfcarch_0based=m.get("first_member_order", ""), last_member_order_gfcarch_0based=m.get("last_member_order", ""))
            f1 = l1 = None
            if m.get("first_member_order", "") not in ("", "nan"):
                f1, l1 = int(float(m["first_member_order"])) + 1, int(float(m["last_member_order"])) + 1
                m2["first_member_order"], m2["last_member_order"] = f1, l1
            qv = Q.get(m["module_id"])
            ag = FX.agreement(m, toks, f1, l1) if m["called"] == "True" else ""
            m2.update(module_P_nominal=m.get("order_p", ""), module_q_BH=("%.4g" % qv) if qv is not None else "", unit_shown=FX.unit_text(m.get("unit", "")), unit_copies_agreement=ag,
                      call_wording=FX.wording(m, qv if qv is not None else float("nan"), NT, ag) + (f"; copies {f1}-{l1}" if f1 and m["called"] == "True" else ""))
            mlist.append(m2)
        cm = [m for m in mlist if m["called"] == "True"]
        tested = [m for m in mlist if m["module_P_nominal"] not in ("", "nan")]
        best = min(tested, key=lambda m: float(m["module_P_nominal"])) if tested else None
        sa = sub.get(cid, [])
        classes = {r["label_path"] for r in mem if not NOCLASS.match(r["label_path"])}
        pr = isd.get(cid, [])
        why = "computed by lane L104 on the unit's own cluster call (copy of gfcarch 0.1.0 + additions 0.2.1, settings of the run of record, every setting a proposal); " \
              f"{len(mem)} members of copies.tsv in the path; {len(nomodel)} without a gene model enter with their locus interval; {len(nocls)} members without a protein carry no sequence class " \
              "(spacing / orientation / interruption features count them; class features see each as its own class, the gfcarch rule for a copy without protein)"
        b = bnd.get(cid, {})
        q = prj.get(cid, {})
        r = dict(cluster_id=cid, source_cluster_id=s, family_id=c["family_id"], organisation="computed", organisation_reason=why, n_members=len(mem),
                 n_other_genes_in_span=sum(x["unit_kind"] != "member" for x in g), median_distance_between_members_bp=(f or {}).get("raw__intermember_dist_median", "") or "not in the flag table",
                 spacing_structure=(f or {}).get("spacing_structure", "") or "not in the flag table", cooriented_fraction=(f or {}).get("raw__cooriented_fraction", "") or (p or {}).get("cooriented_fraction", "") or "not computed",
                 strand_runs=(f or {}).get("strand_runs", "") or "not in the flag table", n_intervening_genes=(f or {}).get("n_intervening_genes_between_members", "") or "not in the flag table",
                 n_sequence_classes=len(classes), signed_class_path=" ".join(tok(x["label_path"], x["strand_chrom"]) for x in mem),
                 periodic_module_statement=(p or {}).get("periodic_module_statement", "") or "not computed (fewer members than the test needs or no path statement)",
                 n_modules_called=len(cm), modules=("; ".join(m["call_wording"] for m in cm) + ("; " + "; ".join(m["call_wording"] for m in tested if m["called"] != "True") if any(m["called"] != "True" for m in tested) else "")) if cm
                 else ("; ".join(m["call_wording"] for m in tested) if tested else "not tested: " + ((p or {}).get("module_reason", "") or "fewer members than the test needs")),
                 n_subarrays=(f or {}).get("n_subarrays", "") or len(sa) or "not computed (fewer than 6 members: spacing segments not tested)", pattern_flags="; ".join(flags_true) or "none set", flags_set_n=len(flags_true),
                 in_shape_model="no: the model of record is not refitted; position on its axes in the l104__ columns", te_bp_share_of_spacers=(f or {}).get("te_bp_share_of_spacers", "") or "not computed")
        for k in sdo:
            r[k] = "no row in the SD output set (lane L95 lists the clusters of the organisation run of lane L21; the intra-cluster SD pairs of this unit cluster are in the l104__sd columns)"
        ann = {x["gene_id"] for x in mem if mm[x["gene_id"]].get("strand_source", "").startswith("strand from the annotation")}
        r.update({"l104__members_strand_from_annotation_record": len(ann), "l104__strand_runs_counted_here": nruns([x["strand_chrom"] for x in mem]), "l104__strand_runs_without_the_members_with_annotation_strand": nruns([x["strand_chrom"] for x in mem if x["gene_id"] not in ann]),
                  "l104__members_without_gene_model": len(nomodel), "l104__members_without_sequence_class": len(nocls), "l104__members_strand_not_recorded": len(nostr),
                  "l104__n_classes_gfcarch_with_own_class_per_member_without_protein": (f or {}).get("n_classes_display", ""),
                  "l104__module_test": ("tested" if (p or {}).get("module_tested") == "True" else "not tested: " + ((p or {}).get("module_reason", "") or "no statement")),
                  "l104__spacing_test": ("tested" if (f or {}).get("structure_tested") == "True" else "not tested: " + ((f or {}).get("structure_reason", "") or "fewer than 6 members")),
                  "l104__boundary_step_bp": b.get("boundary_step_bp", "not tested"), "l104__boundary_other_genes": b.get("other_genes_in_step", "not tested"),
                  "l104__q_position_null": b.get("q_position_null", "not tested"), "l104__q_step_shuffle_null": b.get("q_step_shuffle_null", "not tested"),
                  "l104__n_strand_runs": (f or {}).get("n_strand_runs", ""), "l104__flags_not_evaluable": "; ".join(flags_ne) or "none",
                  "l104__sd_pairs_both_ends_inside": len(pr), "l104__sd_pairs_self_offset": sum(x["pair_class"] == "self-offset" for x in pr),
                  "l104__sd_pairs_separate_copies": sum(x["pair_class"] == "separate copies" for x in pr), "l104__members_in_sd_blocks": (f or {}).get("members_in_intra_cluster_sd_blocks", ""),
                  "l104__sd_source": "sd_pairs.tsv of the SD output set of lane L95: provisional, SD pairs not frozen",
                  "l104__spacer_c20_containment_median": (f or {}).get("spacer_sim_median", ""), "l104__intervening_other_family_unit": (f or {}).get("n_intervening_other_family_unit", ""),
                  "l104__intervening_same_family_unit": (f or {}).get("n_intervening_same_family_unit", ""), "l104__intervening_no_catalogue_label": (f or {}).get("n_intervening_no_catalogue_label", ""),
                  "l104__projection_state": q.get("projection_state", ""), "l104__PC1": q.get("PC1", ""), "l104__PC2": q.get("PC2", ""), "l104__nearest_record_cluster": q.get("nearest_record_cluster", ""),
                  "l104__component_id": c["component_id"], "l104__counterpart": c["partner_clusters"] if c["partner_clusters"] != "none" else "counterpart not placed"})
        # ---- fix round C3 / C4 / C5 / C6 / C7
        cp_ = X["cluster_pool"].get(cid, {})
        nested = FX.NESTED.get(cid, {})
        lo_, hi_ = min(int(x["start0"]) + 1 for x in mem), max(int(x["end"]) for x in mem)
        one_end, one_end_other = FX.sd_one_end(c["chrom"], lo_, hi_, sd95)
        nstep = ""
        notes = []
        if b.get("spacing_structure") == "one long step":
            k = int(float(b["boundary_step"]))
            a_, z_ = int(mem[k - 1]["end"]), int(mem[k]["start0"]) + 1
            inside = [x for x in cpy if x["haplotype"] == c["hap"] and x["chromosome"] == c["chrom"] and x["family_unit"] == c["family_id"] and int(x["start"]) > a_ and int(x["end"]) < z_ and x["counted"] != "yes"]
            nstep = len(inside)
            notes.append(f"long step after copy {k} ({mem[k - 1]['gene_id']} | {mem[k]['gene_id']}): {nstep} record(s) of the unit that are not counted lie inside the step" + (": " + ", ".join(x["copy_id"] + " [" + x["counted_why"] + "]" for x in inside) if inside else ""))
        if one_end or one_end_other:
            notes.append(f"SD pairs of lane L95 with one end overlapping the span: {one_end} with the other end outside the span on the same chromosome, {one_end_other} with the other end on another chromosome (provisional, SD pairs not frozen)")
        for x in mem:
            if x["gene_id"] == "tmem244":
                m_ = cpy_by.get(mm[x["gene_id"]]["copy_id"], {})
                notes.append(f"tmem244 is a unit member (copies.tsv: counted {m_.get('counted', '')}: {m_.get('counted_why', '')}; found by {m_.get('discovery_route', '')}; tree group {m_.get('tree_group', '')}; labels: {m_.get('family_labels', '')}): for the author's attention, not changed here")
        if nested:
            notes.append("; ".join(f"{g}: {t}; drawn and listed apart, not counted among the intervening genes" for g, t in nested.items()))
        if nostr:
            notes.append(f"strand runs skip the {len(nostr)} cop{'y' if len(nostr) == 1 else 'ies'} without strand ({nruns([x['strand_chrom'] for x in mem])} runs; {FX.runs_with_unstranded([x['strand_chrom'] for x in mem])} if each is counted as its own run)")
        if nested and str(r["n_intervening_genes"]).isdigit():
            r["n_intervening_genes"] = int(r["n_intervening_genes"]) - len(nested)
        r.update({"l104__module_P_nominal": best["module_P_nominal"] if best else "not tested", "l104__module_q_BH": best["module_q_BH"] if best else "not tested",
                  "l104__module_row_with_smallest_P": (best["module_id"] + " " + FX.KIND.get(best["kind"], best["kind"])) if best else "not tested",
                  "l104__classes_within_cluster_pool": cp_.get("classes_cluster_pool", ""), "l104__largest_class_within_cluster_pool": cp_.get("largest_class_cluster_pool", ""), "l104__largest_class_unit_pool": cp_.get("largest_class_unit_pool", ""),
                  "l104__share_members_without_sequence_class": q.get("share_members_without_sequence_class", ""), "l104__ge_20pct_members_without_sequence_class": q.get("ge_20pct_members_without_sequence_class", ""),
                  "l104__projection_state_classes_over_members_with_protein": q.get("projection_state_classes_over_members_with_protein", ""), "l104__PC1_classes_over_members_with_protein": q.get("PC1_classes_over_members_with_protein", "") or "not projected",
                  "l104__PC2_classes_over_members_with_protein": q.get("PC2_classes_over_members_with_protein", "") or "not projected",
                  "l104__projection_set_to_show": "classes over members with a protein (the record loci were built from gene models; own-class singletons of members without protein shift the other set)",
                  "l104__copies_of_record_not_unit_member": "; ".join(f"{c['hap']}:{g}" for g in nested) or "none",
                  "l104__interruption_features_without_them": ("; ".join(f"{n} {X['nested'][cid]['before'][n]:.4f} -> {X['nested'][cid]['after'][n]:.4f}" for n in X["nested"][cid]["before"]) + "; no flag changes (P5 threshold 0.25)") if cid in X["nested"] else "not applicable",
                  "l104__strand_runs_if_a_copy_without_strand_is_its_own_run": FX.runs_with_unstranded([x["strand_chrom"] for x in mem]),
                  "l104__sd_pairs_one_end_inside": one_end, "l104__unit_candidates_not_counted_inside_the_boundary_step": nstep if nstep != "" else "no long step", "l104__notes": " || ".join(notes) or "none"})
        if cid in union:
            for x in mem:
                m_ = mm[x["gene_id"]]
                if m_["copy_id"] not in union[cid]:
                    cr = cpy_by.get(m_["copy_id"], {})
                    outside.append(dict(cluster_id=cid, copy_rank=m_["member_order"], copy_id=m_["copy_id"], chromosome=c["chrom"], start=m_["start"], end=m_["end"], strand=m_["strand"], has_gene_model=m_["has_gene_model"], annotated=m_["annotated"],
                                        family_labels=m_["family_labels"], discovery_route=m_["discovery_route"], counted=m_["counted"], counted_why=cr.get("counted_why", ""), orthogroup=m_["orthogroup"], tree_group=m_["tree_group"],
                                        assignment_state=m_["assignment_state"], sequence_class="no sequence class" if NOCLASS.match(x["label_path"]) else x["label_path"],
                                        why_a_unit_member=f"copies.tsv: {cr.get('counted_why', '')}; found by {m_['discovery_route']}" + ("; a candidate of the unit by its evidence route only: no catalogue label and no tree group" if m_["has_gene_model"] == "yes" else "")))
        for k in OCOLS + xcols:
            if r.get(k, "") == "":
                r[k] = "not computed"
        rows.append(r)
        # ---- gene path
        mo = 0
        mine = []
        for x in g:
            ism = x["unit_kind"] == "member"
            y = dict(x, cluster_id=cid, source_cluster_id=s, start=int(x["start0"]) + 1)
            if ism:
                mo += 1
                m = mm[x["gene_id"]]
                nc = bool(NOCLASS.match(x["label_path"]))
                y.update(member_order=mo, copy_id=m["copy_id"], has_gene_model=m["has_gene_model"], annotated=m["annotated"], orthogroup=m["orthogroup"], tree_group=m["tree_group"], group_kind=m["group_kind"],
                         counted=m["counted"], assignment_state=m["assignment_state"], strand_in_copies_tsv=m["strand"], strand_source=m.get("strand_source", ""), sequence_class_gfcarch=x["label_path"],
                         label_path="no sequence class" if nc else x["label_path"], signed_token=tok(x["label_path"], x["strand_chrom"]),
                         copy_category="annotated_member" if m["annotated"] == "yes" else "member, " + m["annotated"].replace("no (", "").rstrip(")"),
                         flags=";".join(v for v in (x["flags"], "member, no sequence class (no protein: own class %s in gfcarch)" % x["label_path"] if nc else "",
                                                    "strand not recorded" if x["strand_chrom"] not in "+-" else "", m["note"]) if v))
            elif x["gene_id"] in nested:
                y.update(copy_category="copy of record, not a unit member (nested record)", flags=";".join(v for v in (x["flags"], nested[x["gene_id"]]) if v))
            mine.append(y)
        grows += mine
        os.makedirs(os.path.join(pc_dir, cid), exist_ok=True)
        L.write_tsv(os.path.join(pc_dir, cid, "organisation.tsv"), mine, GCOLS + GEXTRA,
                    L.HEAD + [f"organisation path of unit cluster {cid} ({s}): {c['chrom']}:{c['start']}-{c['end']}; subset of RESULTS\\organisation_gene_path_UNITS_{L.DATE}.tsv; label_path = sequence class at the display cut-off (identity {CUT}); {NC} = member without sequence class",
                              f"members {len(mem)} | sequence classes {len(classes)} | signed class path: {r['signed_class_path']}",
                              f"strand runs: {r['strand_runs']} | spacing: {r['spacing_structure']} | order tests (candidates only, none supported after BH): {r['modules']} | flags set: {r['pattern_flags']} | SD pairs with both ends inside (provisional, SD pairs not frozen): {len(pr)}",
                              f"model of record not refitted: {q.get('projection_state', '')}" + (f"; axis 1 {q.get('PC1')}, axis 2 {q.get('PC2')}" if q.get("PC1") else "")])
        mrows += [dict(m, cluster_id=cid, source_cluster_id=s) for m in mlist]
    L.write_tsv(os.path.join(L.RES, f"MEMBERS_outside_label_union_TRIM16like_{L.DATE}.tsv"), outside,
                ["cluster_id", "copy_rank", "copy_id", "chromosome", "start", "end", "strand", "has_gene_model", "annotated", "family_labels", "discovery_route", "counted", "counted_why", "orthogroup", "tree_group", "assignment_state", "sequence_class", "why_a_unit_member"],
                L.HEAD + ["members of the unit clusters TRIM-G06 / TRIM-M13 that are NOT in the cluster table of record of the TRIM16-like locus (union of the labels GFC007, GFC008, GFC009: 44 Gar / 40 Mac copies of record)",
                          "the other direction: Gar:LOC128541170 (labels GFC008; GFC009) is a copy of record and NOT a unit member, because the unannotated member record Gar:wl06_h1:C_gar_LG02:5526365-5530296:+ is nested in it; in Mac all 40 copies of record are unit members"])
    hd = L.HEAD + [CDEF, FX.MODULE_RULE % NT + "; module positions (first_member_order / last_member_order) are 1-based copy ranks in these tables (gfcarch numbers them from 0: columns *_gfcarch_0based; sub-array and boundary positions are 1-based in gfcarch)",
                   f"{NC} = member without sequence class (no protein; a copy without a gene model has a locus interval only); such a member is in the path, in the strand runs and in every spacing feature"]
    L.write_tsv(os.path.join(L.RES, f"organisation_per_cluster_UNITS_{L.DATE}.tsv"), rows, OCOLS + sdo + xcols,
                hd + ["columns 1-22 and the sd_org__ columns: layout of tables/organisation_per_cluster.tsv of the HOGweave export; l104__ columns are added at the end",
                      "n_sequence_classes counts classes of members WITH a protein (the record rows of the export count the own class of every member without protein as well: that count is in l104__n_classes_gfcarch_...) {definition}",
                      "in_shape_model: the PCA / assignments of the record run are not refitted; the unit clusters are projected onto the fitted model (organisation_model_projection_UNITS)",
                      "SD columns: provisional, SD pairs not frozen; TE share: joint-library hits as in lane L21, no filtered library (not a number of record)",
                      "n_modules_called = number of CANDIDATE calls (nominal); modules = their wording with nominal P and BH q, or 'tested, not called (P ...)', or 'not tested: reason'; l104__module_P_nominal / l104__module_q_BH = the order-tested row of the cluster with the smallest P",
                      "fix round after the verifier (2 Dec): columns from l104__module_P_nominal on; the files before the round are in RESULTS/run2_before_fixround"])
    L.write_tsv(os.path.join(L.RES, f"organisation_gene_path_UNITS_{L.DATE}.tsv"), grows, GCOLS + GEXTRA,
                hd + ["one row per unit of each cluster path (members, other genes inside the span, pseudogene records, assembly gaps); start 1-based, end closed; columns 1-19 = layout of tables/organisation_gene_path.tsv of the export; member columns from copies.tsv added at the end"])
    L.write_tsv(os.path.join(L.RES, f"organisation_modules_UNITS_{L.DATE}.tsv"), mrows, MCOLS,
                hd + ["repeated blocks found in the class path of a cluster at the display cut-off; called = nominal call of gfcarch (order P <= 0.01, no multiplicity correction) = a CANDIDATE; call_wording is the text to use; columns 1-16 = layout of tables/organisation_modules.tsv, fix-round columns added at the end"])
    hrows = [dict(h) for h in hom]
    paired = {x for h in hom for x in (h["cluster_a"], h["cluster_b"])}
    for cid, c in ct.items():
        if cid not in paired:
            hrows.append(dict(pair_id=c["component_id"], cluster_a=cid if c["hap"] == "Gar" else "counterpart not placed", cluster_b=cid if c["hap"] == "Mac" else "counterpart not placed",
                              correspondence_class="component of one haplotype", correspondence_support=c["counterpart_state"], state="not compared: counterpart not placed", n_a=c["n_members"] if c["hap"] == "Gar" else "", n_b=c["n_members"] if c["hap"] == "Mac" else ""))
    L.write_tsv(os.path.join(L.RES, f"organisation_homologous_comparison_UNITS_{L.DATE}.tsv"), hrows, HCOLS,
                hd + ["organisation of a Gar unit cluster against its Mac counterpart(s); pairs named by the component table of the HOGweave run of record (components.tsv), never by organisation distance; a component with several clusters per haplotype gives every Gar x Mac pair (rows of one component are not independent)",
                      "d_signed = edit distance of the signed class paths / longer path, minimised over whole-locus reversal; members without sequence class are own tokens (never matched); layout of tables/organisation_homologous_comparison.tsv"])
    print("per cluster rows:", len(rows), "computed:", sum(r["organisation"] == "computed" for r in rows), "| path rows:", len(grows), "| module rows:", len(mrows), "| comparison rows:", len(hrows))
    compare(ct, gp, fl, FL, man)
    keyed(ct)


def compare(ct, gp, fl, FL, man):
    """unit cluster against every overlapping label cluster of the record run (crosswalk of the export)"""
    # crosswalk layout of the L93 export of 22:16 (2 Dec): label clusters of ANY label are listed; the comparison keeps the label clusters of the unit's own labels, as before
    cw = [dict(r, same_family_label=r.get("same_family_label", r.get("label_among_the_unit_labels", ""))) for r in L.read_tsv(os.path.join(L.EXP_T, "organisation_cluster_crosswalk.tsv"))
          if r["cluster_id"] in ct and not r["relation"].startswith("none") and r.get("label_among_the_unit_labels", "yes").startswith("yes") and "lane L21" in r.get("organisation_source", "lane L21")]
    rgp = collections.defaultdict(list)
    for r in L.read_tsv(os.path.join(L.L21_RUN, "cluster_gene_path.tsv")):
        if r["unit_kind"] == "member":
            rgp[r["cluster_id"]].append(r)
    rfl = {r["cluster_id"]: r for r in L.read_tsv(os.path.join(L.L21_ADD, "cluster_pattern_flags.tsv"))}
    out = []
    for r in cw:
        cid = r["cluster_id"]
        m = re.search(r"\(([^)]+)\)\s*$", r["organisation_cluster_id"])
        lid = m.group(1) if m else r["organisation_cluster_id"]
        um = [x for x in gp[cid] if x["unit_kind"] == "member"]
        lm = sorted(rgp.get(lid, []), key=lambda x: int(x["order"]))
        row = dict(unit_cluster_id=cid, label_cluster=r["organisation_cluster_id"], label_cluster_source_id=lid, relation=r["relation"], same_family_label=r["same_family_label"],
                   n_members_unit=len(um), n_members_label=len(lm))
        if not lm:
            row["state"] = "label cluster has no path in the record run"
            out.append(row)
            continue
        ul = {x["gene_id"]: x for x in um}
        ll = {x["gene_id"]: x for x in lm}
        sh = [g for g in ul if g in ll]
        row.update(n_shared_members=len(sh), members_only_in_unit=len(ul) - len(sh), members_only_in_label=len(ll) - len(sh),
                   members_only_in_unit_without_gene_model=sum(1 for g in ul if g not in ll and {q["gfcarch_gene_id"]: q for q in man[cid]}[g]["has_gene_model"] != "yes"))
        # order and strand of the shared members
        ou = [g for g in (x["gene_id"] for x in um) if g in ll]
        ol = [g for g in (x["gene_id"] for x in lm) if g in ul]
        row["shared_members_same_order"] = "yes" if ou == ol else "no"
        row["shared_members_same_strand"] = "yes" if all(ul[g]["strand_chrom"] == ll[g]["strand_chrom"] for g in sh) else "no"
        # class partition on the shared members with a class on both sides
        cs = [g for g in sh if not NOCLASS.match(ul[g]["label_path"]) and not NOCLASS.match(ll[g]["label_path"])]
        both = uo = lo = 0
        for i in range(len(cs)):
            for j in range(i + 1, len(cs)):
                a = ul[cs[i]]["label_path"] == ul[cs[j]]["label_path"]
                b = ll[cs[i]]["label_path"] == ll[cs[j]]["label_path"]
                both += a and b
                uo += a and not b
                lo += b and not a
        row.update(shared_members_with_class_both_sides=len(cs), pairs_same_class_in_both=both, pairs_same_class_in_unit_only=uo, pairs_same_class_in_label_only=lo,
                   class_partition_on_shared_members="agrees" if uo == lo == 0 else "differs",
                   class_path_unit_shared=" ".join(tok(ul[g]["label_path"], ul[g]["strand_chrom"]) for g in ou), class_path_label_shared=" ".join(tok(ll[g]["label_path"], ll[g]["strand_chrom"]) for g in ol))
        notes = []
        if uo or lo:
            notes.append(f"class partition: {uo} pair(s) joined in the unit only, {lo} in the label only {{definition}}: complete-linkage classes are built inside the pooled copies of the family (unit pool of all its labels and haplotypes against the pool of one catalogue label); the same pair identities, another pool, another complete-linkage cut")
        if ou != ol:
            notes.append("order of the shared members differs {definition}: the unit cluster places a member by its copies.tsv interval (run 2 of lane L104), the label cluster of the record run by the interval of the gene record")
        same_set = len(sh) == len(ul) == len(ll)
        fu, flb = fl.get(cid), rfl.get(lid)
        if fu and flb:
            d, eq = [], 0
            for k in FL:
                a, b = fu.get(k, ""), flb.get(k, "")
                if a == b:
                    eq += 1
                    continue
                va, vb = (a or "not evaluable"), (b or "not evaluable")
                if not same_set:
                    cause = f"{{definition}}: member set differs (unit {len(ul)}, label {len(ll)}, shared {len(sh)})"
                elif k in CLASS_FLAGS:
                    cause = "{definition}: sequence classes pooled over the family unit, not over one catalogue label"
                elif k in SD_FLAGS:
                    cause = "{data version}: SD layer of lane L95 instead of the L04 tables; {execution version}: start coordinate of the SD pairs read 0-based half-open in this copy"
                elif k in BH_FLAGS:
                    cause = "{definition}: Benjamini-Hochberg q over the tested clusters of this run (81 unit clusters), not over those of the record run; {execution version}: null draws seeded by the cluster id"
                elif k in UNIT_FLAGS:
                    cause = "{definition}: intervening genes classed against the family unit, not against one catalogue label"
                elif k in SEED_FLAGS or k.startswith("S3"):
                    cause = "{execution version}: null draws seeded by the cluster id (another id, another random stream); S3: {definition} testable size from the power table of this run"
                else:
                    cause = "cause not identified (same members, deterministic rule): to inspect"
                d.append(f"{k}: unit {va} / label {vb} {cause}")
            row.update(flags_compared=len(FL), flags_equal=eq, flags_different=len(d), flag_differences_with_cause=" || ".join(d) or "none")
        else:
            row.update(flags_compared=0, flags_equal="", flags_different="", flag_differences_with_cause="label cluster not in the flag table of the record run (second family label of a locus: counted once under another label)")
        row["member_set"] = "identical" if same_set else "differs {definition}: unit clusters hold the counted copies of every label of the unit and the recovered copies without a gene model"
        row["other_differences_with_cause"] = " || ".join(notes) or "none"
        row["state"] = "compared"
        out.append(row)
    cols = ["unit_cluster_id", "label_cluster", "label_cluster_source_id", "relation", "same_family_label", "state", "n_members_unit", "n_members_label", "n_shared_members", "members_only_in_unit",
            "members_only_in_unit_without_gene_model", "members_only_in_label", "member_set", "shared_members_same_order", "shared_members_same_strand", "shared_members_with_class_both_sides",
            "pairs_same_class_in_both", "pairs_same_class_in_unit_only", "pairs_same_class_in_label_only", "class_partition_on_shared_members", "flags_compared", "flags_equal", "flags_different",
            "flag_differences_with_cause", "other_differences_with_cause", "class_path_unit_shared", "class_path_label_shared"]
    L.write_tsv(os.path.join(L.RES, f"UNITS_vs_overlapping_label_clusters_{L.DATE}.tsv"), out, cols,
                L.HEAD + ["one row per unit cluster x overlapping label cluster of the record run of lane L21 (every row of organisation_cluster_crosswalk.tsv of the export with a relation; the relation column says which side contains the other)",
                          "class letters are local to a pool and are not compared: the PARTITION of the shared members is (pairs of shared members in one class on each side); flags of the label cluster: cluster_pattern_flags.tsv of the fix round of lane L21",
                          "causes in braces: {definition} / {data version} / {execution version}"])
    nu = len({r["unit_cluster_id"] for r in out})
    print(f"comparison: {len(out)} rows, {nu} unit clusters with an overlapping label cluster; relations: {dict(collections.Counter(r['relation'] for r in out))}")
    print("  class partition on shared members:", dict(collections.Counter(r.get("class_partition_on_shared_members", "not compared") for r in out)), "| strands equal:", dict(collections.Counter(r.get("shared_members_same_strand", "na") for r in out)))


def keyed(ct):
    """the gfcarch tables the L93 exporter reads, with cluster ids replaced by source_cluster_id (its join key)"""
    src = {c: r["source_cluster_id"] for c, r in ct.items()}
    out = L.KEYED
    for d, sub_, names in ((L.RUN, "organisation_run_dir", ["cluster_gene_path.tsv", "cluster_path_statements.tsv", "cluster_recurrent_modules.tsv", "homologous_cluster_architecture_comparison.tsv"]),
                           (L.ADD, "organisation_additions_dir", ["cluster_subarrays.tsv", "cluster_intra_sd_pairs.tsv", "cluster_pattern_flags.tsv"])):
        os.makedirs(os.path.join(out, sub_), exist_ok=True)
        for n in names:
            with open(os.path.join(d, n), encoding="utf-8") as fh, open(os.path.join(out, sub_, n), "w", encoding="utf-8", newline="\n") as fo:
                cols = None
                for line in fh:
                    if line.startswith("#"):
                        fo.write(line)
                        continue
                    p = line.rstrip("\n").split("\t")
                    if cols is None:
                        cols = p
                        fo.write("# lane L104: cluster ids replaced by the source_cluster_id of the HOGweave export (join key of hogweave_export.layers.organisation)\n" + line)
                        continue
                    for k in ("cluster_id", "cluster_a", "cluster_b", "path_id"):
                        if k in cols:
                            i = cols.index(k)
                            p[i] = src.get(p[i], p[i])
                    if "module_id" in cols:
                        i = cols.index("module_id")
                        a = p[i].split("|", 1)
                        p[i] = src.get(a[0], a[0]) + ("|" + a[1] if len(a) > 1 else "")
                    fo.write("\t".join(p) + "\n")
    L.write_tsv(os.path.join(out, "NOTES_for_L93_fixround_2026-12-02.tsv"), [
        dict(item="module positions", note="cluster_recurrent_modules.tsv keeps the gfcarch numbering: first_member_order / last_member_order count members from 0 (the exporter strip code already reads them so: (mi - 1) in range); a table that PRINTS them must add 1 (TRIM-M13 module = copies 36-49). Sub-array and boundary positions are 1-based."),
        dict(item="module wording", note="called = nominal call of gfcarch (order P <= 0.01, 199 draws, no multiplicity correction): write 'candidate'; BH q over the order-tested rows of the run is in RESULTS/organisation_modules_UNITS (module_q_BH); no row reaches q <= 0.05"),
        dict(item="Gar:LOC128541170 in TRIM-G06", note="path row unit_kind other_gene (gfcarch): it is a copy of the cluster table of record that is not a unit member (the member record Gar:wl06_h1:C_gar_LG02:5526365-5530296:+ is nested in it); the export-layout gene path of lane L104 marks it in copy_category / flags"),
        dict(item="strand", note="8 members carry the strand of the annotation record where copies.tsv records none: column strand_source of RESULTS/organisation_gene_path_UNITS"),
        dict(item="sequence classes", note="pool = the family unit over both haplotypes; full definition in the header of the RESULTS tables; another pool gives other classes"),
        dict(item="projection", note="show the coordinates l104__PC1 / PC2 _classes_over_members_with_protein of RESULTS/organisation_per_cluster_UNITS")], ["item", "note"], L.HEAD)
    print("tables keyed by source_cluster_id:", out)


if __name__ == "__main__":
    main()

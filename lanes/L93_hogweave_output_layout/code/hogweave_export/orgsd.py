"""Optional layers read from other output sets (never recomputed here):
- internal organisation of clusters: gfcarch tables of the catalogue-label clusters (lane L21) and, with --organisation-units,
  the same tables for the clusters of the family units (lane L104), joined by source cluster id;
- segmental duplications: the SD output set of lane L95 (--sd-intervals / --sd-organisation; its join tables are keyed by the
  cluster ids of this export). Everything SD is labelled 'provisional, SD pairs not frozen'."""
import os, re, glob
from collections import defaultdict
from . import util as U

SD_LABEL = "provisional, SD pairs not frozen"
CLASSDEF = ("sequence class = complete-linkage class of the member proteins: local alignment (Smith-Waterman, BLOSUM62, gap open 11 / extend 1), two proteins linked at identity >= 0.7 with coverage of the longer protein >= 0.5; "
            "pool of the label clusters = the organisation run of the catalogue labels (lane L21); pool of the clusters of a family unit = the family unit over both haplotypes (lane L104): class letters of the two runs are not the same letters, and another pool gives other classes; "
            "'nc' = member without a sequence class (no gene model or no protein)")
ORG_FILES_RUN = ("cluster_gene_path.tsv", "cluster_path_statements.tsv", "cluster_recurrent_modules.tsv", "homologous_cluster_architecture_comparison.tsv")
ORG_FILES_ADD = ("cluster_pattern_flags.tsv", "cluster_subarrays.tsv", "cluster_intra_sd_pairs.tsv")


SD_COLS = ("sd_pairs_with_an_end_in_cluster", "sd_pairs_one_end_in_cluster", "sd_pairs_both_ends_overlap_span", "sd_pairs_both_ends_overlap_span_separate_ends", "sd_pairs_contained_in_span", "sd_pairs_contained_in_span_ends_overlap_each_other",
           "sd_pairs_contained_in_span_separate_ends", "sd_pairs_both_ends_hold_a_member_copy", "sd_bp_in_span", "sd_share_of_span", "sd_share_of_span_covered_by_intra_cluster_pairs_pct", "sd_organisation_class_PROPOSAL",
           "sd_organisation_class_without_self_overlapping_pairs_PROPOSAL")
SD_ORG_FROM_LABEL_RUN = ("n_recurrent_modules_display_cutoff", "n_recurrent_modules_called", "share_of_modules_overlapped_by_intra_cluster_SD_ends_pct", "share_of_called_modules_overlapped_by_intra_cluster_SD_ends_pct",
                         "share_of_module_copies_that_coincide_with_SD_ends", "n_class_path_subarray_boundaries", "n_spacing_segmentation_splits", "n_spacing_boundaries", "spacing_segmentation_split_without_spacing_boundary", "pattern_flags", "organisation_cluster_id")
SD_DEF = ("definitions: with_an_end_in_cluster = at least one end overlaps the span (>= 1 bp) = one_end_in_cluster + both_ends_overlap_span; both_ends_overlap_span = both ends overlap the span, an end may reach beyond it; contained_in_span = both ends lie completely inside the span "
          "(the column 'both ends inside' of the SD output set); both_ends_hold_a_member_copy = separate ends (they do not overlap each other) and each end overlaps >= 1 bp of a member interval of the cluster. A count of 0 in one column does not say that the cluster has no SD: read with_an_end_in_cluster and the class")


def _hdr(E, *more):
    return E.header + list(more)


NOPOS = "not stored by the organisation run (a run of one class: the block has no positions)"


def _p1(v):
    """member position as printed: the gfcarch tables count members from 0; '' when the run stores no position"""
    try:
        return str(int(float(v)) + 1)
    except (TypeError, ValueError):
        return ""


def nc_text(v):
    """class tokens in a text: the own class 'u..' that gfcarch gives to a member without a protein is written nc (that member has no sequence class)"""
    return re.sub(r"(?<![A-Za-z])u[A-Z]{1,3}(?=[+\-.](?:\s|$|x\d|\)|;|,))", "nc", v or "")


def nc_row(r):
    """one unit of a gene path: label_path / signed_token of a member without a sequence class -> nc"""
    if r["unit_kind"] == "member" and (r["label_path"] == "no sequence class" or re.fullmatch(r"u[A-Z]{1,3}", r["label_path"] or "")):
        r["label_path"] = "nc"
        if not r.get("signed_token", "").startswith("nc"):
            r["signed_token"] = "nc" + (r["strand_rel"] if r.get("strand_rel") in ("+", "-") else ".")
        r["flags"] = re.sub(r" ?\(no protein: own class u[A-Z]{1,3} in gfcarch\)", " (no protein)", r.get("flags", ""))
    return r


def module_text(called, n_not_called, all_rows):
    """the modules of a cluster in words, built from the structured rows (never by splitting a text): called = [wording], the others are counted"""
    parts = [w for w in called if w]
    if n_not_called:
        parts.append(f"{n_not_called} {'more ' if called else ''}block{'s' if n_not_called != 1 else ''} tested, not called")
    return "; ".join(parts) if parts else ("no block in the module table" if all_rows else "not tested (too few members or one signed class)")


def label_call(m, q=""):
    """wording of one called row of the label-cluster run"""
    pos = f"; copies {_p1(m.get('first_member_order'))}-{_p1(m.get('last_member_order'))}" if _p1(m.get("first_member_order")) and _p1(m.get("last_member_order")) else ""
    what = "run of one class" if m.get("kind") == "single_gene_run" else "module"
    return f"candidate {what} {nc_text(m.get('unit', ''))} x{m.get('n_repeats', '')} (order test, nominal P {m.get('order_p', '') or 'not stored'}; BH q {q or 'not computed for this run'})" + pos


def hold_member(p, members):
    """the rule of sd_pairs_both_ends_hold_a_member_copy on one SD pair: separate ends (they do not overlap each other) and EACH end overlaps >= 1 bp of a member interval; members = [(chromosome, start, end)]"""
    if p["self_overlap"] or not p["A"] or not p["B"]:
        return False
    return all(any(iv[0] == m[0] and iv[1] <= m[2] and iv[2] >= m[1] for m in members) for iv in (p["A"], p["B"]))


def find_sd(E):
    """locate the SD inputs: explicit options first, then the SD output set named in the paths file"""
    a = E.args; M = E.M
    given = getattr(a, "sd_intervals", None); sdo = getattr(a, "sd_organisation", None)
    root = M.P.get("sd_output_set", "") if M.kind == "run of record" or given else ""
    out = dict(pairs="", intervals="", per_cluster="", cluster_x_sd="", x_org="", x_gene="", root="")
    if given and os.path.exists(given):
        if os.path.basename(given).lower().startswith("sd_pairs") and given.lower().endswith(".tsv"):
            out["pairs"] = given
        else:
            out["intervals"] = given
        d = os.path.dirname(os.path.dirname(os.path.abspath(given)))
        if os.path.isdir(os.path.join(d, "tables")):
            root = d
    if root and os.path.isdir(os.path.join(root, "tables")):
        out["root"] = root; t = os.path.join(root, "tables")
        for k, n in (("pairs", "sd_pairs.tsv"), ("per_cluster", "sd_organisation_per_cluster.tsv"), ("cluster_x_sd", "cluster_x_sd.tsv"), ("x_org", "sd_x_cluster_organisation.tsv"), ("x_gene", "sd_x_gene_clusters.tsv")):
            if not out[k] and os.path.exists(os.path.join(t, n)):
                out[k] = os.path.join(t, n)
    if sdo and os.path.exists(sdo):
        out["per_cluster"] = sdo
    return out


def read_pairs(src):
    """SD pairs -> [dict(pair_id, A=(chrom, start, end), B=(...) or None, orientation, identity, self_overlap)] (1-based closed)"""
    out = []
    if src["pairs"]:
        for r in U.read_tsv(src["pairs"]):
            out.append(dict(pair_id=r["pair_id"], A=(r["A_chromosome"], int(r["A_start"]), int(r["A_end"])), B=(r["B_chromosome"], int(r["B_start"]), int(r["B_end"])), orientation=r.get("orientation", "") or "not recorded",
                            identity=r.get("identity_pct", "") or "not recorded", self_overlap=r.get("ends_overlap_each_other", "no") == "yes"))
    elif src["intervals"]:
        p = src["intervals"]; by = defaultdict(list)
        if p.lower().endswith((".gff3", ".gff")):
            for l in U.lines(p):
                q = l.rstrip("\n").split("\t")
                if len(q) >= 9 and not l.startswith("#"):
                    at = U.gff_attrs(q[8]); by[at.get("pair_id") or at.get("Parent") or at.get("ID", "")].append((q[0], int(q[3]), int(q[4])))
        else:
            for i, l in enumerate(U.lines(p)):
                q = l.rstrip("\n").split("\t")
                if len(q) >= 3 and q[1].isdigit():
                    by[q[3] if len(q) > 3 else f"interval_{i + 1}"].append((q[0], int(q[1]) + 1, int(q[2])))
        for pid, iv in by.items():
            out.append(dict(pair_id=pid, A=iv[0], B=iv[1] if len(iv) > 1 else None, orientation="not recorded", identity="not recorded", self_overlap=False))
    return out


def organisation(E):
    M = E.M; cat = M.run.get("catalogue") or {}; a = E.args
    rd, ad = cat.get("organisation_run_dir", ""), cat.get("organisation_additions_dir", "")
    units = getattr(a, "organisation_units", None) or (M.P.get("organisation_units", "") if M.kind == "run of record" else "")
    if units:          # a folder written by another lane is read only when it carries its READY marker; a '<folder>_fixround' with a marker is preferred
        ready = [d for d in (units.rstrip("\\/") + "_fixround", units) if os.path.isdir(d) and glob.glob(os.path.join(d, "READY*.done"))]
        if not ready and os.path.isdir(units):
            M.not_produced.append(dict(output="organisation of the clusters of the family units: folder found without its READY marker, not read", unit="whole run", missing_input=units + "\\READY_for_L93.done (the folder is being written by its lane)"))
        units = ready[0] if ready else ""
    E.org = {}; E.extra_cluster_cols = []; E.sd = []; E.sd_cards = {}
    cut = cat.get("organisation_display_cutoff", "0.7")
    gp = defaultdict(list); st = {}; mods = defaultdict(list); sub = defaultdict(list); hom = []; isd = defaultdict(list); fl = dict(getattr(M, "flags", {}) or {})
    org_src = {}

    def load(rdir, adir, tag):
        n0 = len(gp)
        rt = lambda d, n: U.read_tsv(M.src(f"organisation ({tag}): {n}", os.path.join(d, n))) if d and os.path.exists(os.path.join(d, n)) else []
        for r in rt(rdir, "cluster_gene_path.tsv"):
            gp[r["cluster_id"]].append(nc_row(r)); org_src[r["cluster_id"]] = tag
        for r in rt(rdir, "cluster_path_statements.tsv"):
            if r["cutoff_key"] == cut:
                st[r["cluster_id"]] = r
        for r in rt(rdir, "cluster_recurrent_modules.tsv"):
            if r["cutoff_key"] == cut:
                mods[r["cluster_id"]].append(r)
        for r in rt(adir, "cluster_subarrays.tsv"):
            if r["segmentation"] == "spacing":
                sub[r["cluster_id"]].append(r)
        hom.extend(r for r in rt(rdir, "homologous_cluster_architecture_comparison.tsv") if r["cutoff_key"] == cut)
        for r in rt(adir, "cluster_intra_sd_pairs.tsv"):
            isd[r["cluster_id"]].append(r)
        for r in rt(adir, "cluster_pattern_flags.tsv"):
            fl.setdefault(r["cluster_id"], r); org_src.setdefault(r["cluster_id"], tag)
        return len(gp) - n0
    have = False
    if rd and os.path.isdir(rd):
        load(rd, ad, "gfcarch run on the catalogue-label clusters, lane L21"); have = True
    E.org_units_merged = 0
    if units and os.path.isdir(units):
        E.org_units_merged = load(os.path.join(units, "organisation_run_dir"), os.path.join(units, "organisation_additions_dir"), "gfcarch run on the clusters of the family units, lane L104"); have = True
        E.org_units_dir = units
    elif any(c["cluster_set"].startswith("clusters of the family unit") for c in M.clusters.values()):
        M.not_produced.append(dict(output="organisation of the clusters of the family units (organisation.tsv, strip)", unit="whole run", missing_input="organisation tables of the unit clusters (--organisation-units <folder>, lane L104)"))
    modq = {}          # module id -> BH q, where an organisation run gives it (unit-cluster run of lane L104: RESULTS table organisation_modules_UNITS, column module_q_BH)
    mq = M.P.get("organisation_units_modules_q", "") if E.org_units_merged else ""
    if mq and os.path.exists(mq):
        for r in U.read_tsv(M.src("organisation of the unit clusters: module q values (lane L104)", mq)):
            k_ = (r.get("source_cluster_id", "") + "|" + "|".join(r.get("module_id", "").split("|")[1:])) if r.get("source_cluster_id") else r.get("module_id", "")          # the hand-over tables key modules by source cluster id
            if k_ and r.get("module_q_BH", "") != "":
                modq[k_] = r["module_q_BH"]
    # ---------------- the export-layout tables of the unit-cluster run (lane L104 RESULTS): they REPLACE the raw gfcarch rows of the unit clusters
    ur = M.P.get("organisation_units_results", "") if E.org_units_merged else ""
    pc, pj, mod_units, gpu, homu = {}, {}, [], [], []
    if ur and os.path.isdir(ur):
        pick = lambda stem: U.newest(os.path.join(ur, stem + "_UNITS_*.tsv"))
        rows_of = lambda stem, what: U.read_tsv(M.src("organisation of the unit clusters, export layout (lane L104): " + what, pick(stem))) if pick(stem) else []
        pc = {r_["cluster_id"]: r_ for r_ in rows_of("organisation_per_cluster", "per cluster")}
        pj = {r_["cluster_id"]: r_ for r_ in rows_of("organisation_model_projection", "model projection")}
        mod_units = rows_of("organisation_modules", "modules"); gpu = rows_of("organisation_gene_path", "gene path"); homu = rows_of("organisation_homologous_comparison", "homologous comparison")
        by_s = defaultdict(list)
        for r_ in gpu:
            by_s[r_["source_cluster_id"]].append(nc_row(dict(r_, start0=str(int(r_["start"]) - 1))))
        for s_, lst in by_s.items():
            gp[s_] = lst; org_src.setdefault(s_, "gfcarch run on the clusters of the family units, lane L104")
    # ---------------- SD inputs
    src = find_sd(E); E.sd_src = src
    pairs = read_pairs(src); E.sd_pairs = pairs
    for k in ("pairs", "intervals", "per_cluster", "cluster_x_sd", "x_gene"):
        if src[k]:
            M.src("SD output set (lane L95, provisional): " + os.path.basename(src[k]), src[k])
    E.sd_source = src["pairs"] or src["intervals"] or ""
    for p in pairs:
        for end in ("A", "B"):
            if p[end]:
                E.sd.append((p[end][0], p[end][1], p[end][2], p["pair_id"], end, p["orientation"], p["identity"], "yes" if p["self_overlap"] else "no"))
    if not have and not pairs:
        for cid in M.clusters:
            E.cl[cid]["organisation"] = "not_computed: no organisation tables (gfcarch) given for this run"
        M.not_produced.append(dict(output="tables/organisation_*.tsv, organisation.tsv per cluster, organisation strip on the cards", unit="whole run", missing_input="organisation tables of gfcarch (cluster_gene_path, cluster_path_statements, ...)"))
        M.not_produced.append(dict(output="tables/cluster_x_sd.tsv, SD columns of clusters.tsv, SD arcs on the cards, segmental_duplication features", unit="whole run", missing_input="SD intervals (--sd-intervals: sd_pairs.tsv / sd_features.all.gff3 of the SD output set, or a BED)"))
        return
    src2short = {c["source_cluster_id"]: cid for cid, c in M.clusters.items()}
    catset = set(M.cat_id.values())
    # ---------------- crosswalk
    cw = []; by_chrom = defaultdict(list)
    for cid in sorted(catset, key=U.natkey):
        by_chrom[M.clusters[cid]["chromosome"]].append(cid)
    rel_of = defaultdict(list)
    for cid, c in M.clusters.items():
        s = c["source_cluster_id"]
        base = dict(cluster_id=cid, source_cluster_id=s, family_id=c["family_id"], chromosome=c["chromosome"], start=c["start"], end=c["end"], counted_once=c["counted_once"])
        if cid in catset:
            has = s in gp
            cw.append(dict(base, organisation_cluster_id=s if has else "none", relation=("exact (same cluster call, joined by id)" if s in fl else "exact (same cluster call, joined by id; gene path only, no flag row: second family label)") if has else "none",
                           organisation_start=c["start"] if has else "not applicable", organisation_end=c["end"] if has else "not applicable", shared_bp=c["end"] - c["start"] + 1 if has else 0, shared_copies=len(M.members.get(cid, [])) if has else 0,
                           label_among_the_unit_labels="not applicable", in_flag_table="yes" if s in fl else "no", organisation_source=org_src.get(s, "none")))
        else:
            labs = set(M.families[c["family_id"]].get("labels", [])); mine = set(M.members.get(cid, []))
            if s in gp or s in fl:
                cw.append(dict(base, organisation_cluster_id=s, relation="exact (own organisation row of the unit-cluster run, joined by id)", organisation_start=c["start"], organisation_end=c["end"], shared_bp=c["end"] - c["start"] + 1, shared_copies=len(mine),
                               label_among_the_unit_labels="not applicable", in_flag_table="yes" if s in fl else "no", organisation_source=org_src.get(s, "none")))
            hits = 0
            for x in by_chrom.get(c["chromosome"], []):
                o = M.clusters[x]; ov = min(c["end"], o["end"]) - max(c["start"], o["start"]) + 1
                if ov <= 0:
                    continue
                shared = len(mine & set(M.members.get(x, [])))
                rel = "exact span" if (o["start"], o["end"]) == (c["start"], c["end"]) else "label cluster inside the unit cluster" if o["start"] >= c["start"] and o["end"] <= c["end"] else \
                    "unit cluster inside the label cluster" if c["start"] >= o["start"] and c["end"] <= o["end"] else "partial overlap"
                hits += 1
                row = dict(base, organisation_cluster_id=f"{x} ({o['source_cluster_id']})", relation="label cluster of the catalogue: " + rel, organisation_start=o["start"], organisation_end=o["end"], shared_bp=ov, shared_copies=shared,
                           label_among_the_unit_labels="yes" if o["family_id"] in labs else f"no ({o['family_id']}: {o['family_name']})", in_flag_table="yes" if o["source_cluster_id"] in fl else "no", organisation_source=org_src.get(o["source_cluster_id"], "none"))
                cw.append(row); rel_of[cid].append((x, rel, shared, o["family_id"] in labs))
            if not hits and not (s in gp or s in fl):
                cw.append(dict(base, organisation_cluster_id="none", relation="none: no cluster of the organisation runs overlaps", organisation_start="not applicable", organisation_end="not applicable", shared_bp=0, shared_copies=0,
                               label_among_the_unit_labels="not applicable", in_flag_table="no", organisation_source="none"))
    E.org_crosswalk = cw
    U.write_tsv(os.path.join(E.out, "tables", "organisation_cluster_crosswalk.tsv"), cw, list(cw[0].keys()) if cw else ["cluster_id"],
                _hdr(E, "crosswalk between the clusters of this export and the clusters of the organisation runs (gfcarch). Catalogue-label clusters: the same cluster calls, joined by id. Clusters of a family unit: one row for their own organisation row (unit-cluster run, when given) "
                        "and one row per catalogue-label cluster of ANY label that overlaps them on the chromosome (relation, shared bp, shared copies, whether the label is one of the unit's labels). Organisation values are joined by id only, never by position.",
                        "INTERFACE: cluster_id and copy_id are the stable ids; coordinates 1-based closed in tables and GFF3, 0-based half-open in BED"))
    # ---------------- SD per cluster
    l95 = {r["cluster_id"]: r for r in U.read_tsv(src["per_cluster"])} if src["per_cluster"] else {}
    l95x = {r["cluster_id"]: r for r in U.read_tsv(src["cluster_x_sd"])} if src["cluster_x_sd"] else {}
    xg = defaultdict(list)          # the neutral join of the SD output set: one row per SD pair x cluster with an end in the cluster
    for r in (U.read_tsv(src["x_gene"]) if src["x_gene"] else []):
        xg[r["cluster_id"]].append(r)
    bych = defaultdict(list)
    for p in pairs:
        if p["A"]:
            bych[p["A"][0]].append(p)
        if p["B"] and p["B"][0] != p["A"][0]:
            bych[p["B"][0]].append(p)
    sd_rows = []; E.sd_own = {}; E.sd_xg = {}
    NA_ = "not assessed: no SD intervals given"
    for cid, c in M.clusters.items():
        s = c["source_cluster_id"]
        inside = lambda iv: iv is not None and iv[0] == c["chromosome"] and iv[1] <= c["end"] and iv[2] >= c["start"]
        full = lambda iv: iv is not None and iv[0] == c["chromosome"] and iv[1] >= c["start"] and iv[2] <= c["end"]
        mem_iv = [(c["chromosome"], max(M.mc(cid, k)[0], c["start"]), min(M.mc(cid, k)[1], c["end"])) for k in M.members.get(cid, [])]
        cont, both, one = [], [], 0          # contained: both ends fully inside the span; both: both ends overlap the span (contained included); one: exactly one end overlaps it
        for p in bych.get(c["chromosome"], []):
            ia, ib = inside(p["A"]), inside(p["B"])
            if ia and ib:
                both.append(p)
                if full(p["A"]) and full(p["B"]):
                    cont.append(p)
            elif ia or ib:
                one += 1
        hold = sum(hold_member(p, mem_iv) for p in both)
        E.sd_own[cid] = (len(cont), one, len(both), sum(not p["self_overlap"] for p in both), hold)
        xr = [r for r in xg.get(cid, []) if r["ends_overlapping"] == "A and B"]
        xh = sum(r["ends_overlap_each_other"] == "no" and int(r["A_member_copies"]) > 0 and int(r["B_member_copies"]) > 0 for r in xr)
        E.sd_xg[cid] = (len(xg.get(cid, [])), len(xr), sum(r["ends_overlap_each_other"] == "no" for r in xr), xh)
        own = {}
        if pairs:
            own = dict(sd_pairs_with_an_end_in_cluster=len(both) + one, sd_pairs_one_end_in_cluster=one, sd_pairs_both_ends_overlap_span=len(both), sd_pairs_both_ends_overlap_span_separate_ends=sum(not p["self_overlap"] for p in both),
                       sd_pairs_contained_in_span=len(cont), sd_pairs_contained_in_span_ends_overlap_each_other=sum(p["self_overlap"] for p in cont), sd_pairs_contained_in_span_separate_ends=sum(not p["self_overlap"] for p in cont),
                       sd_pairs_both_ends_hold_a_member_copy=hold)
        if cid in l95:
            r = l95[cid]; x = l95x.get(cid, {}); g_ = lambda k: r.get(k, "") or "not in the SD output set"
            v = dict(sd_pairs_with_an_end_in_cluster=g_("sd_pairs_with_an_end_in_cluster"), sd_pairs_one_end_in_cluster=g_("sd_pairs_one_end_inside"),
                     sd_pairs_both_ends_overlap_span=E.sd_xg[cid][1] if src["x_gene"] else own.get("sd_pairs_both_ends_overlap_span", NA_), sd_pairs_both_ends_overlap_span_separate_ends=E.sd_xg[cid][2] if src["x_gene"] else own.get("sd_pairs_both_ends_overlap_span_separate_ends", NA_),
                     sd_pairs_contained_in_span=g_("sd_pairs_both_ends_inside"), sd_pairs_contained_in_span_ends_overlap_each_other=g_("sd_pairs_both_ends_inside_ends_overlap_each_other"), sd_pairs_contained_in_span_separate_ends=g_("sd_pairs_both_ends_inside_separate_ends"),
                     sd_pairs_both_ends_hold_a_member_copy=E.sd_xg[cid][3] if src["x_gene"] else hold,
                     sd_bp_in_span=x.get("sd_bp_in_span", "") or "not in the SD output set", sd_share_of_span=x.get("sd_share_of_span", "") or "not in the SD output set",
                     sd_share_of_span_covered_by_intra_cluster_pairs_pct=g_("share_of_span_covered_by_intra_cluster_pairs_pct"), sd_organisation_class_PROPOSAL=g_("sd_organisation_class_PROPOSAL"),
                     sd_organisation_class_without_self_overlapping_pairs_PROPOSAL=g_("sd_organisation_class_without_self_overlapping_pairs_PROPOSAL"),
                     sd_source="SD output set of lane L95 (sd_organisation_per_cluster.tsv, cluster_x_sd.tsv, sd_x_gene_clusters.tsv; joined by cluster_id)", sd_state=SD_LABEL)
        elif pairs:
            v = dict(own, sd_bp_in_span="not computed here (plain interval overlap gives the pair counts only)", sd_share_of_span="not computed here", sd_share_of_span_covered_by_intra_cluster_pairs_pct="not computed here",
                     sd_organisation_class_PROPOSAL="not given (no SD organisation table)", sd_organisation_class_without_self_overlapping_pairs_PROPOSAL="not given (no SD organisation table)",
                     sd_source="plain interval overlap with " + os.path.basename(E.sd_source), sd_state=SD_LABEL)
        elif s in isd or s in gp:
            pr = isd.get(s, []); w_ = "not assessed: only pairs with both copies inside one cluster are in this source"
            v = dict(sd_pairs_with_an_end_in_cluster=w_, sd_pairs_one_end_in_cluster=w_, sd_pairs_both_ends_overlap_span=w_, sd_pairs_both_ends_overlap_span_separate_ends=w_, sd_pairs_contained_in_span=len(pr),
                     sd_pairs_contained_in_span_ends_overlap_each_other=sum(p_.get("pair_class") == "self-offset" for p_ in pr), sd_pairs_contained_in_span_separate_ends=sum(p_.get("pair_class") != "self-offset" for p_ in pr),
                     sd_pairs_both_ends_hold_a_member_copy=w_, sd_bp_in_span="not assessed", sd_share_of_span="not assessed", sd_share_of_span_covered_by_intra_cluster_pairs_pct="not assessed",
                     sd_organisation_class_PROPOSAL="not given", sd_organisation_class_without_self_overlapping_pairs_PROPOSAL="not given",
                     sd_source="SECOND SOURCE (no SD output set given): gfcarch cluster_intra_sd_pairs (SD pair table of lane L04, 29 Nov)", sd_state=SD_LABEL)
        else:
            v = {k: NA_ for k in SD_COLS}
            v.update(sd_source="none", sd_state=SD_LABEL)
        if both:
            nc_ = len(cont); nb_ = len(both) - nc_; ni = sum(p["orientation"] == "inverted" for p in both); ns = sum(p["self_overlap"] for p in both)
            unit = l95.get(cid, {}).get("modal_unit_whole_member_genes", ""); pl_ = lambda n_: f"{n_} pair{'s' if n_ != 1 else ''}"
            keep = sorted(both, key=lambda p: -(abs((p["B"][1] + p["B"][2]) - (p["A"][1] + p["A"][2]))))[:60]
            note = (f"SD pairs whose two ends overlap the span: {len(both)} = {nc_} contained in the span (solid arc) + {nb_} with an end reaching beyond it (dashed arc, clipped at the span); {len(both) - ns} with separate ends, {ns} whose two ends overlap each other (o); {ni} inverted (i). "
                    f"{v['sd_pairs_both_ends_hold_a_member_copy']} of them hold{'s' if str(v['sd_pairs_both_ends_hold_a_member_copy']) == '1' else ''} a member copy at each end (separate ends, each end >= 1 bp of a member interval). Not drawn: {pl_(one)} with one end in the cluster. Bars = the two ends; every arc has its own height (not a value)."
                    + (f" Modal unit of the contained pairs: {unit}." if unit and not unit.startswith("not") else "") + f" SD layer: {SD_LABEL}; a cluster 'overlaps a segmental duplication', nothing more is said.")
            E.sd_cards[cid] = dict(title="SD pairs with both ends at the cluster, to scale (" + SD_LABEL + ")", note=note + (f" Drawn: 60 of {len(both)} (the 60 with the longest distance between the ends)." if len(both) > 60 else ""), n_pairs=len(both), n_contained=nc_,
                                   arcs=[dict(a=(max(p["A"][1], c["start"]), min(p["A"][2], c["end"])), b=(max(p["B"][1], c["start"]), min(p["B"][2], c["end"])), inverted=p["orientation"] == "inverted", self_overlap=p["self_overlap"], contained=full(p["A"]) and full(p["B"])) for p in keep])
        E.cl[cid].update(v)
        sd_rows.append(dict(cluster_id=cid, family_id=c["family_id"], chromosome=c["chromosome"], start=c["start"], end=c["end"], **v))
    E.extra_cluster_cols = ["sd_pairs_with_an_end_in_cluster", "sd_pairs_both_ends_overlap_span", "sd_pairs_contained_in_span", "sd_pairs_contained_in_span_separate_ends", "sd_pairs_both_ends_hold_a_member_copy", "sd_pairs_one_end_in_cluster", "sd_share_of_span",
                            "sd_organisation_class_PROPOSAL", "sd_source", "sd_state"]
    U.write_tsv(os.path.join(E.out, "tables", "cluster_x_sd.tsv"), sd_rows, list(sd_rows[0].keys()) if sd_rows else ["cluster_id"],
                _hdr(E, f"SD overlay per cluster ({SD_LABEL}). Wording rule: a cluster 'overlaps a segmental duplication'; nothing here says that a duplication made a cluster.", SD_DEF,
                     "source: " + ("the SD output set of lane L95 (its join tables sd_organisation_per_cluster.tsv, cluster_x_sd.tsv and sd_x_gene_clusters.tsv, keyed by the cluster ids of this export; nothing is recomputed here, the own interval overlap is a check only). "
                                   "Full join: " + src["root"] + "\\tables\\sd_x_gene_clusters.tsv, sd_x_cluster_copies.tsv, sd_x_cluster_organisation.tsv" if l95 else
                                   ("plain interval overlap with " + E.sd_source if pairs else "SECOND SOURCE: no SD output set was given; the intra-cluster SD pairs stored by the organisation run (gfcarch cluster_intra_sd_pairs) are shown"))))
    if not pairs:
        M.not_produced.append(dict(output="SD arcs on the cluster cards; type=segmental_duplication features in tables/hogweave_features.*.gff3; SD columns from the SD output set", unit="whole run", missing_input="SD pairs (--sd-intervals: sd_pairs.tsv of the SD output set of lane L95)"))
    if not l95:
        M.not_produced.append(dict(output="organisation_per_cluster.tsv: SD-organisation columns (sd_org__*)", unit="whole run", missing_input="sd_organisation_per_cluster.tsv of the SD output set (--sd-organisation)"))
    # ---------------- per-cluster organisation rows
    FL = [k for k in (next(iter(fl.values())).keys() if fl else []) if re.match(r"^[PSX]\d", k)]
    rows = []
    for cid, c in M.clusters.items():
        s = c["source_cluster_id"]; f = fl.get(s); p = st.get(s); g = gp.get(s, [])
        over = rel_of.get(cid, [])
        over_txt = ("; overlapping label clusters: " + "; ".join(f"{x} [{rel}, {sh} shared cop{'y' if sh == 1 else 'ies'}{'' if inl else ', label outside the unit'}]" for x, rel, sh, inl in over[:5]) + (f"; and {len(over) - 5} more (crosswalk table)" if len(over) > 5 else "")) if over else ""
        if f:
            mem = [r for r in g if r["unit_kind"] == "member"]
            flags_true = [k for k in FL if f.get(k) == "True"]
            cm = [m for m in mods.get(s, []) if m["called"] == "True"]
            sa = sub.get(s, [])
            r = dict(cluster_id=cid, source_cluster_id=s, family_id=c["family_id"], organisation="computed", organisation_reason="row of " + org_src.get(s, "the organisation run") + "; every setting of that run is a proposal",
                     n_members=len(mem) or f.get("n_members", ""), n_other_genes_in_span=sum(r_["unit_kind"] != "member" for r_ in g),
                     median_distance_between_members_bp=f.get("raw__intermember_dist_median", "") or "not in the flag table", spacing_structure=f.get("spacing_structure", "") or "not in the flag table",
                     cooriented_fraction=f.get("raw__cooriented_fraction", "") or (p or {}).get("cooriented_fraction", "") or "not computed", strand_runs=f.get("strand_runs", "") or "not in the flag table",
                     n_intervening_genes=f.get("n_intervening_genes_between_members", "") or "not in the flag table", n_sequence_classes=len({r_["label_path"] for r_ in mem if r_["label_path"] != "nc"}), n_members_without_sequence_class=sum(r_["label_path"] == "nc" for r_ in mem), n_classes_counting_each_member_without_protein_as_its_own=f.get("n_classes_display", "") or "not in the flag table",
                     signed_class_path=nc_text((p or {}).get("signed_path", "")) or " ".join(r_.get("signed_token", "") for r_ in mem) or "not computed",
                     periodic_module_statement=nc_text((p or {}).get("periodic_module_statement", "")) or "not computed (fewer members than the test needs or no path statement)",
                     n_modules_called=len(cm), modules=("; ".join(label_call(m, modq.get(m.get("module_id", ""), "")) for m in cm) or ("tested, not called" if mods.get(s) else "not tested (too few members or one signed class)")),
                     n_subarrays=f.get("n_subarrays", "") or len(sa) or "not computed", pattern_flags="; ".join(flags_true) or "none set", flags_set_n=len(flags_true),
                     in_shape_model=f.get("in_shape_model", "") or "not in the flag table", te_bp_share_of_spacers=f.get("te_bp_share_of_spacers", "") or "not computed")
            r["_flags"] = ", ".join(flags_true) or "none"; r["_over"] = over_txt
            r["_mods"] = module_text([label_call(m, modq.get(m.get("module_id", ""), "")) for m in cm], sum(m["called"] != "True" for m in mods.get(s, [])), len(mods.get(s, [])))
            mod_orders = set()
            for m in cm:
                try:
                    mod_orders |= set(range(int(float(m["first_member_order"])), int(float(m["last_member_order"])) + 1))
                except ValueError:
                    pass
            bound = set()
            for x in sa[:-1] if len(sa) > 1 else []:
                try:
                    bound.add(int(float(x["last_member_order"])))
                except ValueError:
                    pass
            genes = []; mi = 0
            for r_ in sorted(g, key=lambda r_: int(r_["order"])):
                if r_["unit_kind"].startswith("assembly"):
                    continue
                ism = r_["unit_kind"] == "member"
                if ism:
                    mi += 1
                lab_ = r_["label_path"]          # 'nc' = member without a sequence class (nc_row)
                genes.append(dict(strand=r_["strand_chrom"] if r_["strand_chrom"] in ("+", "-") else ".", member=ism, cls=lab_ if ism else "", gene_id=r_.get("gene_id", ""), start=int(r_["start0"]) + 1,
                                  boundary_after=ism and mi in bound, module=ism and (mi - 1) in mod_orders))
                r_["member_rank"] = mi if ism else "not a member"
                r_["in_called_module"] = ("yes" if (mi - 1) in mod_orders else "no") if ism else "not applicable"
                r_["subarray_boundary_after"] = ("yes" if mi in bound else "no") if ism else "not applicable"
            key = [f"sand box = member gene, its letters = sequence class at identity {cut} (class codes of the organisation run)", "hollow box = other gene in the span"]
            if any(q["member"] and q["cls"] in ("", "nc") for q in genes):
                key.append("grey box = member gene with no sequence class (no gene model or no protein)")
            if cid not in catset:
                key.append("class letters of a family unit are pooled over the unit: they are not the letters of the label clusters")
            if any(q["boundary_after"] for q in genes):
                key.append("| = sub-array boundary (spacing)")
            if any(q["module"] for q in genes):
                key.append("underline = in a candidate module (nominal P; BH q in organisation_per_cluster.tsv; not a supported repeat unit)")
            E.org[cid] = dict(title="Organisation (gfcarch): genes of the span in order; arrow = strand", genes=genes, key=key) if genes else dict(title="Organisation (gfcarch)", genes=[], state="flag row present, gene path not given")
        else:
            if c["counted_once"] != "yes" and cid in catset:
                why = "second family label of a counted locus (" + c["counted_once_why"] + "): the organisation run measures the cluster counted once; this label's gene path is kept in organisation_gene_path.tsv, without flags"
            elif cid not in catset:
                why = "the organisation runs given hold no row for this unit cluster (organisation of the unit clusters: --organisation-units)" + over_txt
            else:
                why = "no row for this cluster in the organisation run"
            r = dict(cluster_id=cid, source_cluster_id=s, family_id=c["family_id"], organisation="not_computed", organisation_reason=why)
            E.cl[cid]["organisation"] = "not_computed: " + why
            E.org[cid] = dict(title="Organisation (gfcarch)", genes=[], state="not computed for this cluster (the reason is in the text block below)")
        rows.append(r)
    # ---------------- values, columns and wording of the unit-cluster run in its export layout (lane L104 RESULTS), merged for the unit clusters
    lcols = []
    FROM_UNITS = ("organisation_reason", "n_members", "n_other_genes_in_span", "median_distance_between_members_bp", "spacing_structure", "cooriented_fraction", "strand_runs", "n_intervening_genes", "n_sequence_classes", "signed_class_path", "periodic_module_statement",
                  "n_modules_called", "modules", "n_subarrays", "pattern_flags", "flags_set_n", "in_shape_model", "te_bp_share_of_spacers")
    DROP_L104 = ("l104__sd_pairs_both_ends_inside", "l104__sd_pairs_self_offset", "l104__sd_pairs_separate_copies", "l104__sd_pairs_one_end_inside", "l104__sd_source", "l104__component_id", "l104__counterpart")          # values of another definition of the same thing: the SD layer and the counterpart columns of this export are the ones to read
    E.org_units_table = pc; E.org_units_path = gpu
    if pc or pj:
        lcols = [c_ for c_ in (next(iter(pc.values())).keys() if pc else []) if c_.startswith("l104__") and c_ not in DROP_L104]
        for c_ in ("share_members_without_sequence_class", "ge_20pct_members_without_sequence_class", "PC1_classes_over_members_with_protein", "PC2_classes_over_members_with_protein"):
            if pj and "l104__" + c_ not in lcols:
                lcols.append("l104__" + c_)
        mby = defaultdict(list)
        for m_ in mod_units:
            mby[m_["cluster_id"]].append(m_)
        for r in rows:
            cid_ = r["cluster_id"]; u_ = pc.get(cid_)
            for c_ in lcols:
                v_ = (u_ or {}).get(c_, "") or pj.get(cid_, {}).get(c_[6:], "")
                r[c_] = (v_ if v_ != "" else "none") if (u_ or cid_ in pj) else "not applicable: column of the unit-cluster run (lane L104)"
            if u_ and r.get("organisation") == "computed":
                for c_ in FROM_UNITS:
                    if u_.get(c_, "") != "":
                        r[c_] = u_[c_]
                r["n_members_without_sequence_class"] = u_.get("l104__members_without_sequence_class", "") or r["n_members_without_sequence_class"]
                r["n_classes_counting_each_member_without_protein_as_its_own"] = u_.get("l104__n_classes_gfcarch_with_own_class_per_member_without_protein", "") or r["n_classes_counting_each_member_without_protein_as_its_own"]
                ms_ = mby.get(cid_, [])
                r["_mods"] = module_text([m_["call_wording"] for m_ in ms_ if U.yn(m_["called"]) == "yes"], sum(U.yn(m_["called"]) != "yes" for m_ in ms_), len(ms_)) if ms_ else r["modules"]
            nm = (u_ or {}).get("l104__copies_of_record_not_unit_member", "")
            if nm and nm not in ("none", "0") and E.org.get(cid_, {}).get("genes"):
                for q in E.org[cid_]["genes"]:
                    if not q["member"] and q.get("gene_id") and q["gene_id"] in nm:
                        q["record_copy"] = True
                if any(q.get("record_copy") for q in E.org[cid_]["genes"]):
                    E.org[cid_]["key"].append("hollow box with * = copy of the cluster table of record that is not a member of the unit cluster (a record of the unit is nested in it); it is not counted as an unrelated intervening gene")
            if u_ and U.yn((u_ or {}).get("l104__ge_20pct_members_without_sequence_class", pj.get(cid_, {}).get("ge_20pct_members_without_sequence_class", ""))) == "yes" and E.org.get(cid_, {}).get("genes"):
                E.org[cid_]["key"].append("20 % or more of the members have no sequence class: class-based values of this cluster rest on the members with a protein")
        E.readme_notes = getattr(E, "readme_notes", [])
        E.readme_notes.append("Unit clusters: the organisation values, the gene path, the module wording and the columns l104__* of tables/organisation_per_cluster.tsv are the export-layout tables of lane L104 (" + ur + "); model coordinates there are a projection onto the model of the label clusters (the set over members with a protein is the one to show), not a refit. "
                              "n_sequence_classes counts the classes of members WITH a protein, in both cluster sets; n_classes_counting_each_member_without_protein_as_its_own is the count stored by gfcarch {definition}.")
    for r in rows:
        if r.get("organisation") == "computed":
            E.cl[r["cluster_id"]]["organisation"] = "flags set: " + r.pop("_flags", "none") + "; spacing: " + str(r["spacing_structure"]) + "; modules: " + r.pop("_mods", str(r["modules"])) + r.pop("_over", "")
    ocols = ["cluster_id", "source_cluster_id", "family_id", "organisation", "organisation_reason", "n_members", "n_other_genes_in_span", "median_distance_between_members_bp", "spacing_structure", "cooriented_fraction", "strand_runs",
             "n_intervening_genes", "n_sequence_classes", "n_members_without_sequence_class", "n_classes_counting_each_member_without_protein_as_its_own", "signed_class_path", "periodic_module_statement", "n_modules_called", "modules", "n_subarrays", "pattern_flags", "flags_set_n", "in_shape_model", "te_bp_share_of_spacers"]
    extra = []
    if l95:
        skip = {"cluster_id", "source_cluster_id", "cluster_set", "family_id", "family_name", "haplotype", "chromosome", "start", "end", "span_bp", "n_members", "counted_once", "organisation_cluster_id"}
        extra = ["sd_org__" + k for k in next(iter(l95.values())).keys() if k not in skip]
        for r in rows:
            for k in extra:
                r[k] = l95.get(r["cluster_id"], {}).get(k[8:], "") or "no row in the SD output set"
                if k[8:] in SD_ORG_FROM_LABEL_RUN and r["cluster_id"] not in catset:          # the SD output set joined the organisation run of the LABEL clusters only: its organisation columns say nothing about a unit cluster
                    r[k] = "not applicable to a cluster of a family unit: the SD output set joined the organisation run of the label clusters; read the organisation columns of this row"
    for r in rows:
        for k in ocols + extra + lcols:
            if r.get(k, "") == "":
                r[k] = "not computed"
    E.org_rows = {r["cluster_id"]: r for r in rows}
    U.write_tsv(os.path.join(E.out, "tables", "organisation_per_cluster.tsv"), rows, ocols + extra + lcols,
                _hdr(E, "internal organisation of each cluster, read from the organisation runs of gfcarch (catalogue-label clusters: lane L21" + ("; clusters of the family units: lane L104, merged by source cluster id" if E.org_units_merged else "") + f"; display cut-off of the sequence classes: identity {cut}). Every setting of those runs is a proposal; values are not numbers of record.",
                     "organisation = computed (the cluster has a row in the flag table of an organisation run) / not_computed (with the reason). Definitions: docs/DEFINITIONS_gene_organisation.md (draft)." + (" Columns sd_org__*: the SD output set of lane L95 (sd_organisation_per_cluster.tsv), " + SD_LABEL if extra else "") + (" Columns l104__*: the unit-cluster run in its export layout (lane L104 RESULTS), for the clusters of the family units only." if lcols else ""),
                     CLASSDEF, "modules: 'candidate module (nominal P; BH q)' = the order test of gfcarch passed at nominal P <= 0.01 (no multiplicity correction; " + (f"smallest BH q of the unit-cluster run {min(float(x) for x in modq.values()):g}" if modq else "no BH q given") + "); 'tested, not called' otherwise; never a supported repeat unit. Member positions are printed from 1 (the gfcarch tables count from 0)."))
    grows = []
    for s, lst in gp.items():
        if s in src2short:
            for r_ in lst:
                cid_ = src2short[s]; k_ = r_.get("copy_id", "") or (M.clusters[cid_]["haplotype"] + ":" + r_.get("gene_id", "") if r_["unit_kind"] == "member" else "")
                grows.append(dict(r_, cluster_id=cid_, source_cluster_id=s, start=int(r_["start0"]) + 1, copy_id=k_ if k_ in M.copies else ("not a member" if r_["unit_kind"] != "member" else "no copy record under this id")))
    gcols = ["cluster_id", "source_cluster_id", "family_id", "haplotype", "chrom", "order", "unit_kind", "gene_id", "copy_id", "label_path", "signed_token", "start", "end", "strand_chrom", "strand_rel", "gap_to_prev_bp", "copy_category", "biotype", "other_family_id", "flags", "member_rank", "in_called_module", "subarray_boundary_after"]
    for r_ in grows:
        for k in gcols:
            if r_.get(k, "") == "":
                r_[k] = "none" if k in ("flags", "other_family_id", "gene_id", "biotype", "gap_to_prev_bp") else "not applicable: not a member" if k == "signed_token" and r_["unit_kind"] != "member" else ("not assessed: cluster without a flag row" if k in ("member_rank", "in_called_module", "subarray_boundary_after") else "not recorded")
    U.write_tsv(os.path.join(E.out, "tables", "organisation_gene_path.tsv"), grows, gcols, _hdr(E, "one row per unit of each cluster path (member genes, other genes inside the span, pseudogene records, assembly gaps); start 1-based, end closed; label_path = sequence class at the display cut-off, nc = member without a sequence class (no gene model or no protein); rows of the clusters of the family units: lane L104 RESULTS"))
    E.org_gene_path = defaultdict(list)
    for r_ in grows:
        E.org_gene_path[r_["cluster_id"]].append(r_)
    E.org_gcols = gcols
    unit_ids = {m_["cluster_id"] for m_ in mod_units}
    mrows = []
    for s, lst in mods.items():
        if s not in src2short or src2short[s] in unit_ids:
            continue
        for m in lst:
            called = m.get("called") == "True"; m = dict(m, unit=nc_text(m.get("unit", "")))
            mrows.append(dict(m, cluster_id=src2short[s], source_cluster_id=s, first_member_rank=_p1(m.get("first_member_order")), last_member_rank=_p1(m.get("last_member_order")), first_member_order_gfcarch_0based=m.get("first_member_order", ""),
                              last_member_order_gfcarch_0based=m.get("last_member_order", ""), module_P_nominal=m.get("order_p", "") or "not tested", module_q_BH="not computed for the label-cluster run",
                              call_wording=(label_call(m, modq.get(m.get("module_id", ""), "")) if called
                                            else f"{m.get('kind', 'block').replace('_', ' ')}: tested, not called ({m.get('reason', '')})")))
    for m in mod_units:
        mrows.append(dict(m, unit=nc_text(m.get("unit", "")), first_member_rank=m.get("first_member_order", ""), last_member_rank=m.get("last_member_order", "")))
    for m in mrows:
        for k_ in ("module_P_nominal", "module_q_BH", "call_wording", "first_member_rank", "last_member_rank", "first_member_order_gfcarch_0based", "last_member_order_gfcarch_0based", "reason", "unit", "order_p", "boundary_uncertainty", "coverage", "unit_genes", "n_repeats", "members_in_module"):
            if m.get(k_, "") == "":
                m[k_] = (NOPOS if m.get("kind") == "single_gene_run" else "not stored by the organisation run") if "member" in k_ and k_ != "members_in_module" else "none" if k_ == "reason" else "not tested" if k_ in ("order_p", "module_P_nominal") else "not computed for this run" if k_ == "module_q_BH" else "not stored by the organisation run"
    mcols = ["cluster_id", "source_cluster_id", "module_id", "kind", "called", "call_wording", "reason", "unit", "unit_genes", "n_repeats", "members_in_module", "n_members", "coverage", "first_member_rank", "last_member_rank",
             "first_member_order_gfcarch_0based", "last_member_order_gfcarch_0based", "order_p", "module_P_nominal", "module_q_BH", "boundary_uncertainty"]
    U.write_tsv(os.path.join(E.out, "tables", "organisation_modules.tsv"), mrows, mcols, _hdr(E, "repeated blocks found in the class path of a cluster at the display cut-off; called = the order test of gfcarch passed at nominal P <= 0.01: a CANDIDATE module (column call_wording), never a supported repeat unit; blocks that failed are kept ('tested, not called')",
                                                                                                             "first_member_rank / last_member_rank count the members from 1; the *_gfcarch_0based columns keep the numbering of the gfcarch tables. module_q_BH: Benjamini-Hochberg q over the order tests of the unit-cluster run (lane L104); not computed for the label-cluster run", CLASSDEF))
    hrows = [dict(h, cluster_a=src2short.get(h["cluster_a"], h["cluster_a"]), cluster_b=src2short.get(h["cluster_b"], h["cluster_b"])) for h in hom]
    have_h = {(h["cluster_a"], h["cluster_b"]) for h in hrows}
    for h in homu:          # rows of lane L104 that the keyed folder does not carry: clusters without a compared counterpart
        if (h["cluster_a"], h["cluster_b"]) not in have_h:
            hrows.append({k_: (v_ if v_ != "" else "not applicable: not compared") for k_, v_ in h.items()})
    for h in hrows:
        c_ = M.clusters.get(h["cluster_a"], {})
        h["counterpart_class_of_cluster_a"] = c_.get("counterpart_class", "not a cluster of this export") + ("" if c_.get("partner_clusters") or not c_ else ": " + c_.get("counterpart_detail", ""))
    for h in hrows:
        for k_ in list(h):
            if h[k_] == "":
                h[k_] = "not stored by the organisation run"
    hcols = ["pair_id", "cluster_a", "cluster_b", "correspondence_class", "correspondence_support", "state", "n_a", "n_b", "d_signed", "d_unsigned", "part_copy_number", "part_class_turnover", "part_reordering", "part_orientation",
             "orientation_used", "class_jaccard", "retained_copies", "retained_share_of_smaller", "module_homology", "correspondence_state", "counterpart_class_of_cluster_a"]
    U.write_tsv(os.path.join(E.out, "tables", "organisation_homologous_comparison.tsv"), hrows, hcols, _hdr(E, "organisation of a cluster on the C. gariepinus haplotype against its matched cluster on the C. macrocephalus haplotype (pairs named by the correspondence table, never by organisation distance). State 'not compared: counterpart not placed' = the words of lane L104 (no cluster of the component on the other haplotype); whether the locus map places a region for that cluster is in counterpart_class_of_cluster_a"))
    df = cat.get("organisation_definitions", "")
    if df and os.path.exists(df):
        txt = U.read_text(df)
        U.write_text(os.path.join(E.out, "docs", "DEFINITIONS_gene_organisation.md"), "> Copied from lane L55 (%s). STATUS: FINAL DRAFT of 1 Dec 2026, not approved by the author; the organisation settings are proposals.\n\n" % os.path.basename(df) + txt)
        M.src("organisation definitions (L55, draft)", df)
    E.readme_notes = getattr(E, "readme_notes", [])
    if E.org_units_merged:
        E.readme_notes.append("Organisation of the clusters of the family units (lane L104, merged by source cluster id): class letters are pooled over the family unit and therefore differ from the letters of the label clusters; "
                              "members without a sequence class (no gene model or no protein) carry the token 'nc' and a grey box on the cards; model coordinates of that run are a projection onto the model of the label clusters, not a refit.")
    if have:
        E.readme_notes.append("Sequence classes of the organisation layer: " + CLASSDEF + ". Modules: a called module is a 'candidate module (nominal P; BH q)', never a supported repeat unit.")
    E.org_card = lambda cid: E.org.get(cid)
    E.log(f"organisation: {sum(r['organisation'] == 'computed' for r in rows)} clusters computed, {sum(r['organisation'] != 'computed' for r in rows)} not computed; unit-cluster paths merged: {E.org_units_merged}; SD pairs read: {len(pairs)}; clusters with SD arcs: {len(E.sd_cards)}")


def organisation_overview(E):
    """one page per family: strips of its largest clusters (member genes sand, other genes hollow, sub-array boundaries); all families in one PDF"""
    M = E.M
    if not getattr(E, "org", None) or not E.cards:
        return
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    from .cardfig import draw_org_strip, INK, INK2, RED
    out = os.path.join(E.out, "figures"); os.makedirs(out, exist_ok=True)
    pdfp = os.path.join(out, "organisation_overview_all_families.pdf")
    n = 0
    with PdfPages(pdfp) as pdf:
        for fid, F in M.families.items():
            cl = [c for c in F["clusters"] if E.org.get(c, {}).get("genes")]
            if not cl:
                continue
            cl.sort(key=lambda c: -len(E.org[c]["genes"])); show = cl[:8]
            W = 7.2; rows = [max(1, (len(E.org[c]["genes"]) + 59) // 60) for c in show]
            H = 0.75 + sum(0.32 + 0.34 * r for r in rows) + 0.55
            fig = plt.figure(figsize=(W, H)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
            stamp = "" if M.kind == "run of record" else "  ·  CHECK RUN, not of record"
            ax.text(0.25, H - 0.2, (f"Organisation overview · {F['family_name']} ({fid})")[:88] + stamp, fontsize=10.5, fontweight="bold", va="top", color=INK)
            ax.text(0.25, H - 0.42, f"{len(show)} largest of {len(F['clusters'])} cluster{'s' if len(F['clusters']) != 1 else ''}; genes of the span in order; sand box = member gene with its class letters; hollow = other gene", fontsize=7.2, va="top", color=INK2)
            y = H - 0.75
            for c, r in zip(show, rows):
                k = M.clusters[c]; g = E.org[c]["genes"]
                ax.text(0.25, y, f"{c} · {k['haplotype']} {U.lg(k['chromosome'])} {U.mb(k['start'], k['end'])} · {sum(q['member'] for q in g)} members", fontsize=7.6, va="top", color=INK); y -= 0.20
                y = draw_org_strip(ax, E.org[c], 0.25, y, W - 0.5, per_row=60, h=0.18, pitch=0.34) - 0.12
            ax.text(0.25, 0.36, "| = sub-array boundary (spacing); underline = in a called module; arrow = strand; class codes are those of the organisation run", fontsize=6.4, va="center", color=INK)
            ax.text(0.25, 0.1, "DRAFT, not placed", fontsize=8, color=RED, fontweight="bold", va="bottom")
            ax.text(W - 0.25, 0.1, f"{M.run_id} · organisation settings are proposals (gfcarch)", fontsize=5.8, color=INK2, va="bottom", ha="right")
            pdf.savefig(fig)
            if (fid in M.unit_tables or len(cl) >= 6) and E.want(fid):
                p = os.path.join(E.fam_dir(fid), f"organisation_overview_{fid}.png")
                fig.savefig(p, dpi=278); E.fig("family", fid, fid, "organisation overview", p, "L93 hogweave_export", "drawn by the exporter")
            plt.close(fig); n += 1
    E.fig("run", M.run_id, "all", "organisation overview (one page per family, PDF)", pdfp, "L93 hogweave_export", "drawn by the exporter")
    E.log(f"organisation overview: {n} family pages")

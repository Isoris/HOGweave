"""HOGweave pilot run (lane L35): one B4 run folder -> loci, correspondence, matrices, occupancy, shared / species-only,
T = M + U + D + R, cluster network, same-position-different-group flags, for TRIM and C-type lectin.

    python -B run_hogweave.py                       # no argument: the check run L14_CHECK_T1_17taxa_2026-12-01, both families, label CHECK
    python -B run_hogweave.py --run-dir <B4 run folder> [--families TRIM,CTL] [--of-record]

THE RUN FOLDER IS THE ONE ARGUMENT THAT NAMES THE ASSIGNMENT RUN. Every output carries the label CHECK unless --of-record is given,
and --of-record is refused for test / check folders (fc10.config.NEVER_OF_RECORD).
Full tables: D:\\_WL_GFC_SD_closure_2026-11-29_data\\L35_2026-12-01\\<label>_<run folder>\\<FAM>\\ (F: is nearly full);
the small summary files (acceptance, summaries, plot-ready tables) are copied to RESULTS\\<label>_<run folder>\\.
Thresholds are PROPOSALS written in every header. Nothing outside this lane is written.
"""
import argparse, collections, datetime, json, os, shutil, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True
from hogweave import VERSION, core as C, gfc09 as G9, graphlayer as GL, selfcheck as SC, universe as U, levels as LV
from hogweave.tables import write_tsv, read_tsv, md5, dispersion

LANE = os.path.dirname(HERE)
DEFAULT_RUN = os.path.join(GL.WL, "L08_copy_catalogue_hog_graph", "RESULTS", "rebuilt_trees_TRIM_CTL_2026-11-29", "L14_CHECK_T1_17taxa_2026-12-01")
BULK = "D:/_WL_NLR_HOGweave_EDF_2026-12-07/RESULTS_followup/HOGweave_0.2.1"          # full tables; the small summary files are copied to RESULTS
SMALL = ("levels_", "ACCEPTANCE", "pilot_summary", "small_cluster_LG20_LG11_group_occupancy", "matrix_sizes", "cluster_components_summary", "group_locus_occupancy_summary",
         "spatial_decomposition_by_component_set", "NEG_group_label_shuffle", "locus_pairs_with_group_discordance", "species_only_groups", "neighbour_windows",
         "NEG_occupancy_label_shuffle", "M_by_positional_evidence", "GFC09_spatial_decomposition", "GFC09_component_types", "GFC09_resolution_counts", "GFC09_scatter_by_resolution",
         "FIG3B_", "FIG3D_", "species_only_tally_two_candidate_definitions", "network_edge_classes", "ACCEPTANCE_by_check_kind", "GFC09_M_R_flags_by_evidence_set")
CHECK_KINDS = ("by construction", "two counts of the same data", "partition invariant", "external known answer")       # verifier W10: what a check can and cannot show
KIND_NOTE = {"by construction": "cannot fail: the two sides are computed from one another (bookkeeping, not validation)",
             "two counts of the same data": "internal consistency: the same copies counted by two routes (catches a counting bug, not a wrong input or rule)",
             "partition invariant": "an invariant of the partition (each copy once; classes exclusive and complete): catches lost or doubled copies",
             "external known answer": "the answer comes from outside the tables under test: an earlier lane's recorded number, or a planted fixture with the answer written by hand"}
# external known answers of C-type lectin (verifier W10: none existed)
CTL_P01 = dict(Gar=("C_gar_LG20", 16887297, 23353412), Mac=("C_mac_LG11", 15652443, 22342101))      # L22 LOCUS_PAIRS_CTL_2026-11-30.tsv, pair CTL_P01: Gar 102 / Mac 110 plotted copies
CTL_W32 = dict(Gar=("GFC003_Gar_C01", "C_gar_LG20", 17517681, 22727659, 64), Mac=("GFC003_Mac_C01", "C_mac_LG11", 16630555, 21393750, 61))      # W32_clusters_all_2026-11-27.tsv: largest cluster of label GFC003 per haplotype (annotated copies)
STAGES = ("annotated", "recovered")
PILOT_STATES = ("annotated_protein_coding", "pseudogene_record", "unannotated_candidate", "de_novo_model_only")      # copy_class of the catalogue, as column names
# old figure labels of the small TRIM cluster -> group ids (L22 legend LEGEND_groups_TRIM.tsv + member lists of 30 Nov, checked by the verifier; an id is a hash of the member set)
OLD_LABELS = {"N12.g1117030c": "H1", "N12.g35998be2": "H2", "N12.ga61e3589": "H3", "N12.gbea599c6": "H4"}
SMALL_TRIM = dict(Gar=("C_gar_LG20", 248450, 992913), Mac=("C_mac_LG11", 0, 1235213))      # L22 locus pair TRIM_P09 (window of the old small-cluster figure)
P01 = dict(Gar=("C_gar_LG02", 3522805, 5565938), Mac=("C_mac_LG08", 40859064, 42048471))
HISTORICAL = os.path.join(GL.WL, "L33_HOGweave_v16_inventory_items", "RESULTS", "HISTORICAL_Fig3BD_groups_incl_species_only_2026-12-01.tsv")
HIST_NAME = {"TRIM": "trim16-like", "CTL": "c-type lectin"}          # historical Fig. 3B / 3D rows exist for these two families only; another family has no historical row
OG_PAIRS = None; NO_LEVELS = False; SCRATCH = "D:/_WL_NLR_HOGweave_EDF_2026-12-07/work/levels_scratch"          # 0.2.0: set by main()


def say(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def header(info, extra=()):
    lab = info["label"]
    h = [f"{lab}: " + ("groups of the B4 run of record" if lab == "RECORD" else "NOT the run of record. Groups come from a check / test run of the tree lane; counts are PROVISIONAL (pre-freeze catalogue), "
                                                                                 "method validation, not family counts. Group ids are clades (label C) until the run of record exists (decision 23)."),
         f"{VERSION}; family {info['family']}; assembly fClaHyb v1.0.2 (masked LG15 intervals excluded); B4 run folder {info['run_dir']}; table md5 {info['table_md5']}; made {info['made']}",
         "universe = rows of B4_end_to_end with excluded_interval == False; count-eligible = membership supported or candidate (rejected copies stay in the ledger file, outside every count); "
         "views (PROPOSAL presets of gfcgraph.view_presets): inclusive = every eligible copy; conservative = gene model or >= 2 evidence sources, no merge / split / long-alignment flag. Both are reported, none is chosen.",
         "count stages (PROPOSAL mapping, brief section 3): annotated = annotated protein-coding copies; recovered = annotated + pseudogene record + de novo model only + unannotated candidate. "
         "Loci are called ONCE per view on the recovered universe; the annotated stage counts the annotated copies inside those loci.",
         "group levels: OG = original_orthogroup (of17 = OrthoFinder 2.5.5, 17-species run 1); OG_revised = revised_group (PROPOSAL layer, never mixed with OG); "
         f"HOG = group at {info['level']} (Gar-Mac ancestor) of the named B4 run; group_N0 = parent column, never summed with {info['level']}. Levels are never summed.",
         "group kinds: hog | singleton (a group of one copy: a group, not a residual) | residual (may contain more than one ancestral gene: a class of its own, never counted as one ancestral gene) | unknown (kind not recorded for the run: a class of its own, never read as hog); "
         "copies without a group: unassigned_OG | OG_only_HOG_unresolved | tree_ineligible | pending | unresolved_after_review (reserved, empty). Unknown is never zero.",
         "loci: gap rule 500 kb with >= 3 and >= 5 members (legacy rule of record in the text; AD043: both); rank-first gaps 1-3 = sensitivity only (AD042 open). "
         "correspondence: W32 pair table (GENESPACE collinearity, whole-genome alignment, flank k-mer anchors) + windows of supported one-to-one neighbour pairs (L22, reach 1 Mb, PROPOSAL); only CLUSTER loci are joined into components.",
         GL.GENESPACE_NOTE,
         "U = 0 (coordinator decision, PROPOSAL): " + C.NO_ABSENCE + "; such loci count in R. Alternative reading (legacy W34: projected position without an annotated family gene = U) is shown in the regression table.",
         C.SIGN_CONVENTION]
    idn = info.get("identity") or {}
    if lab == "RECORD":                                       # what the RECORD label rests on (verifier W08)
        h.append("RECORD label, provenance: " + (f"the run info records the run name '{idn['recorded_run_name']}' (field {idn['recorded_name_field']}) = the folder name" if idn.get("recorded_run_name") else U.PROVENANCE_GAP) +
                 f"; folder name '{idn.get('folder_name', '')}'; gfcgraph_version {idn.get('gfcgraph_version')}; run info md5 {str(idn.get('run_info_md5', ''))[:8]}; table md5 {str(idn.get('table_md5', ''))[:8]}; "
                 "copy test: no test / check folder of the tree lane holds a byte-identical run info (a renamed copy of such a folder is refused; a copy whose source was deleted cannot be seen)")
    h += ["fallback used: " + f for f in info.get("fallbacks", [])] or []
    if not info.get("fallbacks"):
        h.append("columns of the L08 schema of 2026-12-01 read from the run tables: " + ", ".join(info.get("columns_read", [])))
    return h + list(extra)


def run_family(D, fam, run_dir, label, out_root, date, with_rank=True):
    t0 = time.time(); copies, info = U.load_run(run_dir, fam)
    info.update(label=label, made=time.strftime("%Y-%m-%d %H:%M"), level=copies[0]["level"])
    run_tag = f"{label}_{info['run_name']}"; out = os.path.join(out_root, fam); os.makedirs(out, exist_ok=True)
    name = lambda prod, ext="tsv": os.path.join(out, f"{prod}_{fam}_{run_tag}_{date}.{ext}")
    g, scheme = GL.build_graph(D, fam, copies, info); byid = {c["copy_id"]: c for c in copies}
    elig = [c for c in copies if c["in_universe"] and not c["rejected"]]
    index, rinfo = GL.rank_index(D, fam, g) if with_rank else (None, {})
    reg, pairs, oto, oto_info = GL.l22_pairs(D, fam, copies)
    info["pins"] = D.pins; info["oto"] = oto_info; info["rank_index"] = rinfo
    H = header(info); acc = []; summ = dict(family=fam, label=label, run=info["run_name"], universe=dict(
        rows=len(copies), excluded_interval=sum(c["excluded"] for c in copies), rejected_not_excluded=sum(c["rejected"] and not c["excluded"] for c in copies),
        eligible={h: sum(1 for c in elig if c["hap"] == h) for h in C.HAPS}, eligible_annotated={h: sum(1 for c in elig if c["hap"] == h and c["annotated"]) for h in C.HAPS}), views={})
    def check(name_, expected, observed, ok, note="", kind=None):
        if kind not in CHECK_KINDS:                           # every check states what it is (verifier W10)
            raise ValueError(f"acceptance check without a declared check_kind: {name_}")
        acc.append(dict(family=fam, check=name_, check_kind=kind, expected=expected, observed=observed, verdict="PASS" if ok is True else "FAIL" if ok is False else ok, note=note))
    # ---- ledger of copies outside every count (rejected / excluded): kept with the reason
    write_tsv(name("copies_outside_count_eligible_views"), [dict(c, why="excluded assembly interval" if c["excluded"] else "membership rejected: " + c["membership_reason"]) for c in copies if c["excluded"] or c["rejected"]],
              ["copy_id", "hap", "chrom", "start", "end", "strand", "copy_class", "membership_state", "why", "og", "hog", "assignment_state", "reason_code", "reason_text", "discovery_source"],
              H + ["this file: copies of the catalogue that no count-eligible view holds, with the recorded reason (contract 01 Stage 0: preserved, never deleted)"])
    # ---- views
    specs = GL.view_specs(D, fam, with_rank); o1 = []; members = {}; lociv = {}; corr_rows = []; win_rows = []; edge_rows = []; node_rows = []; comp_summary = []; ecl_rows = []
    pair_of = {}; wantv = {}
    if len(pairs):
        for r in pairs.itertuples():
            for h in C.HAPS:
                ch = getattr(r, f"{h}_chrom")
                if ch:
                    pair_of.setdefault((h, ch), []).append((int(getattr(r, f"{h}_start")), int(getattr(r, f"{h}_end")), r.locus_pair_id))
    for s in specs:
        vid = GL.build_view(D, g, s, index); loci = GL.broad_loci(D, g, vid, fam); lociv[s["key"]] = loci; rel = []; wins = []; n = {}
        if s["full"]:
            wrows, wrel, wlog = GL.w32_evidence(loci, D.B2.FAMILIES[fam]["unit_labels"])
            orows, wins, orel = GL.oto_evidence(D, loci, oto); rel = wrel + orel
            crows = GL.confirm_widened(wrows, orel)              # a widened window gives an edge only where W32 evidence joins the same two loci (F3)
            n, comps = GL.add_correspondence(D, g, vid, wrows + orows + crows)
            wlog["widened_window_relations_between_cluster_loci"] = len({(r["locus_a"], r["locus_b"]) for r in orel if r.get("kind") == GL.WIDENED and r.get("both_cluster")})
            wlog["widened_window_relations_confirmed_by_W32"] = len({(r["locus_a"], r["locus_b"]) for r in crows})
            for w in wins:
                win_rows.append(dict(view=s["key"], **w))
        ms = GL.member_rows(D, g, vid, fam, byid)
        relloci = {x for r in rel for x in (r["locus_a"], r["locus_b"])}
        relbelow = {x for r in rel if not r.get("both_cluster") for x in (r["locus_a"], r["locus_b"])}      # relations that involve a locus below the cluster minimum
        for m in ms:
            m["dispersed_relation"] = m["locus_kind"] != "cluster" and m["locus"] in relloci
            m["cluster_relation_to_below_minimum_locus"] = m["locus_kind"] == "cluster" and m["r5_state"] != "matched" and m["locus"] in relbelow     # F6: R here, M under the W34 V2a convention
        members[s["key"]] = ms
        ids = [m["copy_id"] for m in ms]
        want = {c["copy_id"] for c in elig if not D.G.rejection_reasons(g, s["view"], c["copy_id"])}
        wantv[s["key"]] = want
        check(f"O1 {s['key']}: every eligible copy in exactly one R4 locus", f"{len(want)} copies, each once", f"{len(ids)} rows, {len(set(ids))} distinct", len(ids) == len(set(ids)) and set(ids) == want, kind="partition invariant")
        xw = GL.w32_crosswalk(D, loci)
        cset = {cs: {a["locus"]: D.G.r5_state(g, a["locus"], cs) for a in loci} for cs in GL.COMPONENT_SETS} if s["full"] else {}
        for m in ms:
            lp = sorted({pid for a, b, pid in pair_of.get((m["hap"], m["chrom"]), []) if m["end"] > a and m["start"] < b})
            o1.append(dict(copy_id=m["copy_id"], hap=m["hap"], chrom=m["chrom"], start=m["start"], end=m["end"], strand=m["strand"], view_id=vid, view=s["key"], view_preset=s["preset"],
                           locus_rule=s["rule"], R4_locus=m["locus"], R4_locus_kind=m["locus_kind"], R4_n_members=m["locus_n_members"], R4_physical_locus=m["physical_locus"], rank_all=m["rank_all"],
                           R5_component=m["component"] if s["full"] else "not built for this view (sensitivity: loci only)", R5_state=m["r5_state"] if s["full"] else "",
                           R5_component_W32_only=cset["W32_only"][m["locus"]][1] if s["full"] else "", R5_component_oto_only=cset["oto_only"][m["locus"]][1] if s["full"] else "",
                           MUDR=C.bucket(m) if s["full"] else "", dispersed_with_positional_relation=m["dispersed_relation"] if s["full"] else "",
                           evidence="gfcgraph.build_view + add_locus_matches + build_components (component set all)" if s["full"] else "gfcrank.rank_locus_caller through gfcgraph.build_view",
                           W32_cluster_ids=xw.get(m["locus"], ([], 0))[0], W32_n_hits=xw.get(m["locus"], ([], 0))[1], L22_locus_pair_id=lp,
                           copy_class=m["copy_class"], membership_state=m["membership_state"], annotated=m["annotated"], OG=m["og"], OG_revised=m["og_revised"], HOG=m["hog"], HOG_kind=m["hog_kind"],
                           HOG_parent_N0=m["hog_parent"], residual_class=m["residual_class"], tree_axis=m["tree_axis"], assignment_state=m["assignment_state"], assignment_cause=m["assignment_cause"]))
        kinds = collections.Counter((a["hap"], a["kind"]) for a in loci)
        vs = summ["views"].setdefault(s["key"], dict(view_id=vid, rule=s["rule"], members=len(ms), loci={f"{h} {k}": kinds.get((h, k), 0) for h in C.HAPS for k in ("cluster", "below_minimum", "single")},
                                                     largest={h: max(((a["n_members"], a["locus"]) for a in loci if a["hap"] == h and a["kind"] == "cluster"), default=(0, "")) for h in C.HAPS}))
        if not s["full"]:
            continue
        # ---- O2 correspondence
        vs["evidence_rows"] = n; vs["w32_log"] = wlog; vs["components"] = {cs: GL.shapes(D, g, comps[cs]) for cs in comps}
        vs["cluster_loci_by_state"] = dict(collections.Counter(f"{a['hap']} {cset['all'][a['locus']][0]}" for a in loci if a["kind"] == "cluster"))
        lset = {a["locus"] for a in loci}
        for e in g.edges_of("locus_match"):
            if e["src"] in lset and e["dst"] in lset:
                a, b = (e["src"], e["dst"]) if g.nodes[e["src"]]["hap"] == "Gar" else (e["dst"], e["src"]); cm = cset["all"][a][1]
                corr_rows.append(dict(view=s["key"], locus_a=a, locus_b=b, hap_a="Gar", hap_b="Mac", evidence_type=e["evidence_type"], source=e.get("evidence_source", ""), support_metric=e.get("metric", ""),
                                      value=e.get("value", ""), orientation=str(e.get("units", "")).replace("orientation=", ""), method_version=e.get("method_version", ""), uncertainty=e.get("uncertainty", ""),
                                      component_id=cm, component_multiplicity=g.nodes[cm]["multiplicity"] if cm else "", component_shape=g.nodes[cm]["shape"] if cm else "",
                                      component_id_W32_only=cset["W32_only"][a][1], component_id_oto_only=cset["oto_only"][a][1], verdict="matched", verdict_reason="positional evidence between two cluster loci"))
        for a in loci:
            if a["kind"] == "cluster" and cset["all"][a["locus"]][0] != "matched":
                w = [x for x in wins if x["lead_locus"] == a["locus"]]
                corr_rows.append(dict(view=s["key"], locus_a=a["locus"] if a["hap"] == "Gar" else "", locus_b=a["locus"] if a["hap"] == "Mac" else "", hap_a="Gar" if a["hap"] == "Gar" else "",
                                      hap_b="Mac" if a["hap"] == "Mac" else "", evidence_type="none", verdict=cset["all"][a["locus"]][0], verdict_reason=C.NO_ABSENCE + ("; " + w[0]["state"] if w else "")))
        for k2 in sorted({(r["locus_a"], r["locus_b"], r["source"], r["orientation"]) for r in rel if r.get("kind") == GL.WIDENED and r.get("both_cluster")}):
            conf = (k2[0], k2[1]) in {(r["locus_a"], r["locus_b"]) for r in crows}
            corr_rows.append(dict(view=s["key"], locus_a=k2[0], locus_b=k2[1], hap_a="Gar", hap_b="Mac", evidence_type=GL.OTO_TYPE + "_widened", source="L35", support_metric=k2[2], orientation=k2[3],
                                  component_id=cset["all"][k2[0]][1] if conf else "", verdict="matched (widened window confirmed by W32 evidence)" if conf else GL.WIDENED,
                                  verdict_reason="fewer than 3 one-to-one pairs within 300 kb of the lead locus: the window comes from the 1 Mb reach and gives no match by itself (verifier finding F3)"))
        for cs in comps:
            for k, v in GL.shapes(D, g, comps[cs]).items():
                comp_summary.append(dict(view=s["key"], component_set=cs, what="components by multiplicity", key=k, n=v))
        for k, v in sorted(collections.Counter(r["evidence_type"] for r in corr_rows if r["view"] == s["key"] and r["evidence_type"] != "none").items()):
            comp_summary.append(dict(view=s["key"], component_set="all", what="locus_match edges by evidence type", key=k, n=v))
        for k, v in sorted(vs["cluster_loci_by_state"].items()):
            comp_summary.append(dict(view=s["key"], component_set="all", what="cluster loci by state (never 'absent' without a callable record)", key=k, n=v))
        # ---- O7 network
        comp_long = {lv: C.composition_long(ms, lv) for lv in ("OG", "HOG")}
        cstr = {lv: collections.defaultdict(list) for lv in comp_long}
        for lv, rows in comp_long.items():
            for r in rows:
                cstr[lv][r["locus"]].append((r["n_copies"], r["group"], r["n_locus_unresolved"], r["n_locus_copies"]))
        for a in loci:
            hs = sorted(cstr["HOG"][a["locus"]], key=lambda x: (-x[0], x[1])); osx = sorted(cstr["OG"][a["locus"]], key=lambda x: (-x[0], x[1]))
            node_rows.append(dict(view=s["key"], node=a["locus"], node_kind="cluster_locus" if a["kind"] == "cluster" else f"dispersed_locus ({a['kind']})", hap=a["hap"], chrom=a["chrom"], start=a["start"], end=a["end"],
                                  n_copies=a["n_members"], component_id=cset["all"][a["locus"]][1], r5_state=cset["all"][a["locus"]][0], composition_HOG=";".join(f"{k}={n_}" for n_, k, _, _ in hs),
                                  composition_OG=";".join(f"{k}={n_}" for n_, k, _, _ in osx), n_unresolved_HOG=hs[0][2] if hs else 0, unresolved_fraction_HOG=round(hs[0][2] / hs[0][3], 4) if hs else "NA",
                                  W32_cluster_ids=xw.get(a["locus"], ([], 0))[0],
                                  residual_groups_HOG=sorted(r["group"] for r in comp_long["HOG"] if r["locus"] == a["locus"] and r["column_kind"] == "residual"),
                                  n_residual_groups_HOG=sum(1 for r in comp_long["HOG"] if r["locus"] == a["locus"] and r["column_kind"] == "residual")))
        for r in corr_rows:
            if r["view"] == s["key"] and r["evidence_type"] != "none":
                edge_rows.append(dict(view=s["key"], edge_type="positional", node_a=r["locus_a"], node_b=r["locus_b"], evidence_type=r["evidence_type"], support=f"{r['support_metric']}={r['value']}",
                                      orientation=r["orientation"], multiplicity=r["component_multiplicity"], state="positional evidence", shared_groups="", n_shared="", jaccard="", source=r["method_version"]))
        nc = {"R2:of17": "composition_OG", "R3:" + scheme: "composition_HOG"}
        for lv, et in nc.items():
            D.G.composition_edges(g, vid, lv)
        gk = {lv: C.locus_group_kinds(ms, lv) for lv in ("OG", "HOG")}      # locus -> {group: kind} (recovered stage, as the node compositions)
        gl = {lv: collections.defaultdict(set, {l: set(d) for l, d in gk[lv].items()}) for lv in gk}
        nbad = 0; ecls = collections.Counter()
        for e in g.edges_of("locus_shared_composition"):
            if e["src"] in lset and e["dst"] in lset and e.get("evidence_source") in nc:
                a, b = (e["src"], e["dst"]) if g.nodes[e["src"]]["hap"] == "Gar" else (e["dst"], e["src"]); et = nc[e["evidence_source"]]
                # fix round 2 (verifier W06): the groups the two loci share are NAMED with their kind; an edge that rests only on residual groups is its own class
                se = C.shared_edge(gk["HOG" if et == "composition_HOG" else "OG"].get(a, {}), gk["HOG" if et == "composition_HOG" else "OG"].get(b, {}))
                nbad += str(se["n_shared"]) != str(e.get("value", "")).split(".")[0]
                if et == "composition_HOG":
                    ecls[se["edge_class"]] += 1
                else:                                            # orthogroups are not tree groups: no residual kind exists at this level
                    se.update(edge_class="shared orthogroup (not a tree group)", n_shared_residual="", n_shared_not_residual="", n_shared_unknown_kind="", shared_residual_groups="", state="descriptive: shared composition never builds a component")
                edge_rows.append(dict(view=s["key"], edge_type=et, node_a=a, node_b=b, evidence_type=e["evidence_type"], support="", orientation="", multiplicity="",
                                      state=se["state"], shared_groups=se["shared_groups"], n_shared=e.get("value", ""), jaccard=e.get("jaccard", ""), source=e.get("evidence_source", ""),
                                      edge_class=se["edge_class"], n_shared_residual=se["n_shared_residual"], n_shared_not_residual=se["n_shared_not_residual"], n_shared_unknown_kind=se["n_shared_unknown_kind"],
                                      shared_residual_groups=se["shared_residual_groups"]))
        check(f"O7 {s['key']}: groups shared by the two loci of each composition edge (member rows) = n_shared of the graph edge", "equal in every composition edge", f"{nbad} edges differ", nbad == 0, kind="two counts of the same data")
        for k_ in ("shared group", "shared residual group only", "mixed", "shared group of unknown kind only"):
            if k_ in ecls or not k_.startswith("shared group of"):
                comp_summary.append(dict(view=s["key"], component_set="all", what="composition_HOG ('shared tree group') edges by class; a residual group may hold more than one ancestral gene", key=k_, n=ecls.get(k_, 0)))
                ecl_rows.append(dict(family=fam, view=s["key"], edge_type="composition_HOG", edge_class=k_, n_edges=ecls.get(k_, 0), n_edges_of_the_type=sum(ecls.values()),
                                     reading={"shared group": "no shared group is residual", "shared residual group only": "NOT one shared ancestral gene: every shared group is residual (may hold more than one ancestral gene)",
                                              "mixed": "some shared groups are residual"}.get(k_, "kind not recorded")))
        seen = set()
        for r in rel:
            k = (r["locus_a"], r["locus_b"], r["source"])
            if k in seen:
                continue
            seen.add(k); sh, so = gl["HOG"][r["locus_a"]] & gl["HOG"][r["locus_b"]], gl["OG"][r["locus_a"]] & gl["OG"][r["locus_b"]]
            wd = r.get("kind") == GL.WIDENED; se = C.shared_edge(gk["HOG"].get(r["locus_a"], {}), gk["HOG"].get(r["locus_b"], {}))
            edge_rows.append(dict(view=s["key"], edge_type="uncertain_window_widened" if wd else "uncertain_dispersed", node_a=r["locus_a"], node_b=r["locus_b"], evidence_type=";".join(r["evidence_types"]), support=r["source"], orientation=r["orientation"],
                                  multiplicity="", state=(GL.WIDENED + " (no match from a widened window alone); " if wd else "uncertain: positional relation to a locus below the cluster minimum (the copies stay D); ") +
                                  (("same HOG group on both sides" + ("" if se["edge_class"] == "shared group" else f" ({se['edge_class']}: a residual group may hold more than one ancestral gene)")) if sh else "same orthogroup on both sides" if so else "no shared group"),
                                  shared_groups=se["shared_groups"] if sh else sorted(so), n_shared=len(sh) or len(so), jaccard="", source="L35",
                                  edge_class=se["edge_class"] if sh else ("shared orthogroup (not a tree group)" if so else ""), n_shared_residual=se["n_shared_residual"] if sh else "", n_shared_not_residual=se["n_shared_not_residual"] if sh else "",
                                  n_shared_unknown_kind=se["n_shared_unknown_kind"] if sh else "", shared_residual_groups=se["shared_residual_groups"] if sh else ""))
    try:
        D.G.gate(g); check("graph invariants (gfcgraph.gate) after all views and components", "pass", "pass", True, kind="partition invariant")
    except Exception as e:
        check("graph invariants (gfcgraph.gate) after all views and components", "pass", str(e)[:300], False, kind="partition invariant")
    O1COLS = list(o1[0].keys())
    write_tsv(name("locus_membership"), o1, O1COLS, H + ["this file (O1): one row per eligible copy x view; R4 locus ids are coordinate ids of gfcgraph (LC|view|label|hap|chrom:start-end); MUDR from the component set 'all'",
                                                       f"rank index: {json.dumps(rinfo)}", f"one-to-one pairs: {json.dumps(oto_info)}", "pins (md5 of imported code): " + json.dumps(D.pins)])
    CC = ["view", "locus_a", "locus_b", "hap_a", "hap_b", "evidence_type", "source", "support_metric", "value", "orientation", "method_version", "uncertainty", "component_id", "component_multiplicity",
          "component_shape", "component_id_W32_only", "component_id_oto_only", "verdict", "verdict_reason"]
    write_tsv(name("cluster_correspondence"), corr_rows, CC, H + ["this file (O2): one row per typed positional edge between two CLUSTER loci (locus level only; no copy-level pairing) + one row per cluster locus without a component (verdict unresolved)",
                                                                 "component sets reported: all | W32_only | oto_only; the one-to-one neighbour window is a NEW positional evidence type of this lane (PROPOSAL)"])
    write_tsv(name("cluster_components_summary"), comp_summary, ["view", "component_set", "what", "key", "n"], H)
    write_tsv(name("neighbour_windows"), win_rows, ["view", "lead_locus", "lead_kind", "lead_hap", "window_hap", "window_chrom", "window_start", "window_end", "reversed", "n_neighbour_pairs", "n_inner_pairs", "widened", "n_cluster_loci_in_window", "n_other_loci_in_window", "state"],
              H + ["this file: the window of the other haplotype found from supported one-to-one neighbour pairs for every locus with >= 3 copies; a window without a family cluster is NOT an absence",
                   "n_inner_pairs = supported pairs within 300 kb of the lead locus; widened = fewer than 3: the window comes from the 1 Mb reach and gives NO match by itself (relation window_widened: unresolved; the cluster stays R unless W32 evidence joins the same loci)"])
    write_tsv(name("cluster_network_nodes"), node_rows, ["view", "node", "node_kind", "hap", "chrom", "start", "end", "n_copies", "component_id", "r5_state", "composition_HOG", "composition_OG", "n_unresolved_HOG", "unresolved_fraction_HOG", "W32_cluster_ids",
                                                         "n_residual_groups_HOG", "residual_groups_HOG"],
              H + ["this file (O7 nodes): R4 loci of the broad family universe; dispersed loci are their own node kind; composition = recovered stage",
                   "residual_groups_HOG = the groups of composition_HOG whose stored kind is residual (may hold more than one ancestral gene)"])
    k0 = "inclusive_gap500kb_min3"; ec0 = {r["edge_class"]: r["n_edges"] for r in ecl_rows if r["view"] == k0}
    EH = ["EDGE CLASS of the 'shared tree group' edges (edge_type composition_HOG; fix round 2, second verifier W06): shared group = no shared group is residual | shared residual group only = every shared group is residual | mixed. "
          "A residual group may hold more than one ancestral gene: an edge of class 'shared residual group only' must never be read as one shared ancestral gene. The edge type is unchanged; the class is the column edge_class.",
          f"this run, view inclusive gap 500 kb >= 3, family {fam}: {sum(ec0.values())} composition_HOG edges = {ec0.get('shared group', 0)} shared group + {ec0.get('shared residual group only', 0)} shared residual group only + {ec0.get('mixed', 0)} mixed",
          "shared_groups names every shared group; a residual group is written 'id (residual)'; n_shared = n_shared_residual + n_shared_not_residual + n_shared_unknown_kind; n_shared_not_residual counts hog and singleton groups"]
    write_tsv(name("cluster_network_edges"), edge_rows, ["view", "edge_type", "node_a", "node_b", "evidence_type", "support", "orientation", "multiplicity", "state", "shared_groups", "n_shared", "jaccard", "source",
                                                         "edge_class", "n_shared_residual", "n_shared_not_residual", "n_shared_unknown_kind", "shared_residual_groups"],
              H + ["this file (O7 edges): typed, never merged: positional | composition_OG | composition_HOG (descriptive; Jaccard over groups; from the graph memberships of all member copies) | uncertain_dispersed | uncertain_window_widened",
                   "sd_block edges: " + (f"{len(g.nodes_of('block'))} blocks loaded" if g.nodes_of("block") else "not loaded (no SD block layer in the pilot graph)")] + EH)
    write_tsv(name("network_edge_classes"), ecl_rows, ["family", "view", "edge_type", "edge_class", "n_edges", "n_edges_of_the_type", "reading"], H + EH[:2] + ["one row per view x class; the views are readings of the same data: never sum over views"])
    summ["network_edge_classes"] = {r["view"]: {x["edge_class"]: x["n_edges"] for x in ecl_rows if x["view"] == r["view"]} for r in ecl_rows}
    say(f"   {fam} network (inclusive >= 3): {EH[1].split(': ', 1)[1]}")
    json.dump(dict(nodes=node_rows, edges=edge_rows), open(name("cluster_network", "json"), "w", encoding="utf-8"), indent=0, default=str)
    # ---- O3-O6, O8 per full view x stage x level
    comp_all, occ_all, occs_all, sp_all, rep_all, tally_all, td_all, tdset_all, neg_all, disc_all, dpairs_all, sizes = [], [], [], [], [], [], [], [], [], [], [], []
    mev_all, occnull_all, g9_all, g9_long, g9_ct, g9_res, g9_sc = [], [], [], [], [], [], []
    sot_all, g9_ev = [], []                                  # fix round 2: species-only tally under two candidate definitions; GFC-09 family rows per positional evidence set
    prov = {}
    pp = os.path.join(run_dir, f"B4_group_provenance_{fam}.tsv")
    if os.path.exists(pp):
        for r in read_tsv(pp)[1]:
            prov[r["group"]] = f"{r['gene_tree_node_id']} ({r['node_definition']}; SH-aLRT {r.get('SH_aLRT', '')} / UFBoot {r.get('UFBoot', '')})"
    for s in specs:
        if not s["full"]:
            continue
        key = s["key"]; lg = {h: summ["views"][key]["largest"][h][1] for h in C.HAPS}
        for stage in STAGES:
            ms = [m for m in members[key] if U.stage_filter(stage)(m)]; tag = dict(view=key, stage=stage)
            nun = collections.Counter(m["hap"] for m in ms)
            for lv in C.LEVELS:
                cl = C.composition_long(ms, lv); comp_all += [dict(tag, **r) for r in cl]
                # acceptance: row sums and partition
                per_l = collections.defaultdict(int); mg = 0
                for r in cl:
                    per_l[r["locus"]] += r["n_copies"]; mg += r["n_multi_group_copies"]
                nl = {a: len(v["copies"]) for a, v in C.loci_of(ms).items()}
                bad = [a for a in nl if per_l[a] != nl[a]]
                check(f"O3 {key} {stage} {lv}: row sums = locus member counts", "equal in every locus" + (" (multi-group copies flagged)" if mg else ""), f"{len(bad)} loci differ; {mg} multi-group rows", (not bad) or (mg > 0 and "INFO"), kind="two counts of the same data")
                LL = C.loci_of(ms); uni = collections.Counter(byid[c]["hap"] for c in wantv[key] if U.stage_filter(stage)(byid[c]))
                got = {h: sum(v for a, v in nl.items() if LL[a]["hap"] == h) for h in C.HAPS}
                check(f"O3 {key} {stage} {lv}: copies in cluster loci + dispersed loci = universe of the view per hap", {h: uni.get(h, 0) for h in C.HAPS}, got, all(got[h] == uni.get(h, 0) for h in C.HAPS), kind="two counts of the same data")
                if lv in ("OG", "HOG"):
                    wide, cols, wsz = C.composition_wide(cl)
                    wname = os.path.join(out, "wide", f"cluster_x_{'OG' if lv == 'OG' else 'HOG_' + info['level']}_wide_{fam}_{key}_{stage}_{date}.tsv")
                    write_tsv(wname, wide, cols, H + [f"this file (O3 wide): view {key}; stage {stage}; level {lv}; rows = cluster loci + one row per haplotype for all dispersed loci; columns = groups (largest first), then the residual classes, n_unresolved, total",
                                                      "a 0 in a group column of a row with n_unresolved > 0 means 'not observed among the assigned copies', never 'absent'"])
                    sizes.append(dict(tag, level=lv, **wsz))
                oc = C.occupancy(ms, lv); occ_all += [dict(tag, **r) for r in oc]; occs_all += [dict(tag, level=lv, **r) for r in C.occupancy_summary(oc)]
                badocc = [r for r in oc if r["hap"] != "both" and r["n_copies_in_cluster_loci"] + r["n_dispersed"] != r["n_copies"]]
                check(f"O4 {key} {stage} {lv}: per-locus counts + dispersed = copies of the group", "equal for every group x hap", f"{len(badocc)} rows differ", not badocc, kind="two counts of the same data")
                sp = C.shared_private(ms, lv); sp_all += [dict(tag, **r) for r in sp]
                dup = len(sp) - len({(r["unit"], r["group"]) for r in sp}); absn = sum(1 for r in sp if r["counterpart_state"] == "callable_absent")
                check(f"O5 {key} {stage} {lv}: each unit x group once; no absence without a callable record", "0 duplicates; 0 callable_absent (no producer)", f"{dup} duplicates; {absn} callable_absent", dup == 0 and absn == 0, "rows are keyed by (unit, group) and no producer writes callable_absent: holds by construction", kind="by construction")
                rp = C.repertoire(ms, lv); rep_all += [dict(tag, **r) for r in rp]
                sot_all += [dict(tag, family=fam, level=lv, **r) for r in C.species_only_tally(rp)]
                for scope, sub in (("whole repertoire of the view", ms), ("cluster loci only", [m for m in ms if m["locus_kind"] == "cluster"]),
                                   ("component of the largest Gar cluster locus", [m for m in ms if m["component"] and m["component"] == next((x["component"] for x in ms if x["locus"] == lg["Gar"]), None)])):
                    rsub = rp if sub is ms else C.repertoire(sub, lv)
                    for cscope in ("other_haplotype", "counterpart_loci"):
                        tally_all += [dict(tag, family=fam, scheme=f"{label} {info['run_name']}", scope=scope, **r) for r in C.group_tally(rsub, sub, lv, cscope)]
                td = C.tmudr(ms, lv, lg); td_all += [dict(tag, **r) for r in td]
                check(f"O6 {key} {stage} {lv}: T = M + U + D + R and delta sums", "ok in 100 % of rows", f"{sum(r['check_T'] != 'ok' or r['check_dT'] != 'ok' for r in td)} of {len(td)} rows fail", all(r["check_T"] == "ok" and r["check_dT"] == "ok" for r in td),
                      "T is computed as M + U + D + R and O as U + D + R, then compared: holds by construction (the planted T = M + U + D + R check is the known-answer check)", kind="by construction")
                allrow = td[0]
                check(f"O6 {key} {stage} {lv}: each eligible copy once (ALL row T = members)", dict(nun), {h: allrow[f"{h}_T"] for h in C.HAPS}, all(allrow[f"{h}_T"] == nun.get(h, 0) for h in C.HAPS), kind="partition invariant")
            ung = [m for m in ms if not m["hog"]]
            check(f"O3 {key} {stage}: residual classes partition the copies without a group", len(ung), sum(1 for m in ung if m["residual_class"] in U.RESIDUAL_CLASSES), all(m["residual_class"] in U.RESIDUAL_CLASSES for m in ung) and all(not m["residual_class"] for m in ms if m["hog"]), kind="partition invariant")
            # T/M/U/D/R of the family under each component set
            stset = {}; altset = {}
            for cs in GL.COMPONENT_SETS:
                st = {a["locus"]: D.G.r5_state(g, a["locus"], cs) for a in lociv[key]}; stset[cs] = st
                alt = [dict(m, r5_state=st[m["locus"]][0], component=st[m["locus"]][1]) for m in ms]; altset[cs] = alt
                tdset_all.append(dict(tag, component_set=cs, **C.tmudr(alt, "HOG", lg)[0]))
            # M under each evidence setting (F3): W32 only | window only | both | either (= reported)
            for h in C.HAPS:
                cl_ = [m for m in ms if m["hap"] == h and m["locus_kind"] == "cluster"]
                mw = {m["copy_id"] for m in cl_ if stset["W32_only"][m["locus"]][0] == "matched"}; mo = {m["copy_id"] for m in cl_ if stset["oto_only"][m["locus"]][0] == "matched"}
                me = {m["copy_id"] for m in cl_ if stset["all"][m["locus"]][0] == "matched"}
                lw = collections.Counter(m["locus"].split("|")[-1] for m in cl_ if m["copy_id"] in me - mw)
                mev_all.append(dict(tag, family=fam, hap=h, T=sum(1 for m in ms if m["hap"] == h), M_W32_only=len(mw), M_window_only=len(mo), M_both_W32_and_window=len(mw & mo), M_either_reported=len(me),
                                    M_moved_by_the_window_alone=len(me - mw), M_moved_by_W32_alone=len(me - mo), R_reported=len(cl_) - len(me), R_under_W32_only=len(cl_) - len(mw),
                                    loci_matched_by_the_window_alone=";".join(f"{k_}={v_}" for k_, v_ in sorted(lw.items())),
                                    note="window = one-to-one neighbour window, a PROPOSAL evidence type; widened windows give no match by themselves"))
            neg_all += [dict(tag, **r) for r in C.neg_label_shuffle(ms, "HOG")]
            occnull_all += [dict(tag, family=fam, **r) for r in C.occupancy_shuffle_null(ms)]
            # GFC-09 (author input section O): decomposition per family / orthogroup / group, states of the catalogue kept apart
            uni_txt = f"pilot network catalogue ({label}; run {info['run_name']}; view {key}; stage {stage})"
            for lvname, fn in (("R1 broad family", lambda m: [(fam, "family")]), ("R2 orthogroup (of17)", lambda m: C.group_keys(m, "OG")), ("R3 group at the Gar-Mac ancestor", lambda m: C.group_keys(m, "HOG"))):
                cls_of = lambda m: m["copy_class"].replace(" ", "_").replace("-", "_")
                rows9 = G9.add_flags(G9.decompose(ms, fn, cls_of, lambda s_: True, PILOT_STATES, uni_txt, lvname, fam))
                # fix round 2 (second verifier, W13 / list 5): the same decomposition under W32 evidence ONLY (without the neighbour window, a PROPOSAL evidence type), side by side
                w9 = {r["unit"]: r for r in G9.add_flags(G9.decompose(altset["W32_only"], fn, cls_of, lambda s_: True, PILOT_STATES, uni_txt, lvname, fam))}
                for r in rows9:
                    r.update(view=key, stage=stage); x = w9[r["unit"]]
                    r.update({f"{h}_{b}_W32_evidence_only": x[f"{h}_{b}"] for h in C.HAPS for b in ("M", "R")})
                    r.update(dM_W32_evidence_only=x["dM"], dO_W32_evidence_only=x["dO"], pattern_flags_W32_evidence_only_PROPOSAL=x["pattern_flags_PROPOSAL"],
                             flags_differ_under_W32_evidence_only=x["pattern_flags_PROPOSAL"] != r["pattern_flags_PROPOSAL"])
                if lvname.startswith("R1"):
                    for cs in GL.COMPONENT_SETS:
                        for x in G9.add_flags(G9.decompose(altset[cs], fn, cls_of, lambda s_: True, PILOT_STATES, uni_txt, lvname, fam)):
                            g9_ev.append(dict(family=fam, view=key, stage=stage, positional_evidence_set={"all": "all (W32 pair evidence or neighbour window) = reported", "W32_only": "W32_only (without the neighbour window)",
                                                                                                           "oto_only": "oto_only (neighbour window alone, PROPOSAL evidence type)"}[cs],
                                              **{k_: x[k_] for k_ in ("Gar_T", "Gar_M", "Gar_U", "Gar_D", "Gar_R", "Gar_O", "Gar_f_matched", "Mac_T", "Mac_M", "Mac_U", "Mac_D", "Mac_R", "Mac_O", "Mac_f_matched", "dT", "dM", "dU", "dD", "dR", "dO",
                                                                      "share_of_difference_within_matched", "pattern_flags_PROPOSAL", "flag_numbers", "flag_parameters_PROPOSAL", "delta_convention")}))
                g9_all += rows9; g9_long += [dict(view=key, stage=stage, **r) for r in G9.long_states(rows9, PILOT_STATES, "copy_class (catalogue)", lambda s_: True)]
                rows9i = G9.decompose(ms, fn, lambda m: m["integrity"], lambda s_: True, ("intact", "disrupted", "partial", "unknown"), uni_txt, lvname, fam)
                g9_long += [dict(view=key, stage=stage, **r) for r in G9.long_states(rows9i, ("intact", "disrupted", "partial", "unknown"), "integrity record of the catalogue (INTACT / DISRUPTED / PARTIAL; pseudogene record = disrupted; else unknown)", lambda s_: True)]
            g9_ct += [dict(view=key, stage=stage, **r) for r in G9.component_types(ms, uni_txt, fam)]
            if key == "inclusive_gap500kb_min3":
                rc, rs_ = G9.resolution_tables(ms, uni_txt, fam); g9_res += [dict(view=key, stage=stage, **r) for r in rc]; g9_sc += [dict(view=key, stage=stage, **r) for r in rs_]
            if stage == "recovered":
                dr = C.discordance(ms, copies, prov); disc_all += [dict(tag, **r) for r in dr]; dpairs_all += [dict(tag, **r) for r in C.discordant_locus_pairs(dr)]
    def w(prod, rows, lead, note, extra=()):
        cols = lead + [k for k in (rows[0].keys() if rows else []) if k not in lead]
        write_tsv(name(prod), rows, cols, H + [note] + list(extra))
    w("cluster_composition_long", comp_all, ["view", "stage", "level", "hap", "locus", "locus_kind", "group", "column_kind", "n_copies"],
      "this file (O3 long): one row per view x stage x level x haplotype x R4 locus x (group | residual class); n_copies = DISTINCT copy ids; OG, OG_revised and HOG rows are separate partitions: never sum over 'level'")
    write_tsv(name("matrix_sizes"), sizes, ["view", "stage", "level", "rows", "cluster_rows", "group_columns", "residual_group_columns", "residual_class_columns"], H + ["sizes of the wide matrices in folder wide\\"])
    w("group_locus_occupancy", occ_all, ["view", "stage", "level", "group", "group_kind", "hap", "n_copies", "n_loci_occupied", "n_dispersed", "fraction_in_largest_locus"],
      "this file (O4): one row per group x haplotype + a 'both' row; n_loci_occupied = cluster loci; n_dispersed = copies in single / below-minimum loci; co-occupying = other groups in its cluster loci")
    occ0 = next((r for r in occnull_all if r["view"] == "inclusive_gap500kb_min3" and r["stage"] == "recovered"), None)
    OCCH = [f"statement 'no tree group (not residual) occupies more than one cluster locus of one haplotype', THIS run, family {fam}, view inclusive gap 500 kb >= 3, stage recovered: " + (occ0["statement"] if occ0 else "not computed"),
            f"the statement is quoted PER FAMILY with its shuffle result of the same run (second verifier, W14); reading_PROPOSAL uses the descriptive cut-off P_low <= {C.OCC_ALPHA}; a P from another run folder (a check run) does not apply to this one"]
    say(f"   {fam} occupancy: " + (occ0["statement"] if occ0 else "not computed"))
    summ["occupancy_statement"] = occ0
    write_tsv(name("group_locus_occupancy_summary"), occs_all, ["view", "stage", "level", "hap", "group_class", "measure", "n_groups", "median", "q1", "q3", "min", "max", "mean", "sd", "called", "tested"],
              H + ["dispersion of the occupancy measures over groups; the count measures carry called / tested: 'a group occupies more than one cluster locus' is testable only for groups with >= 2 copies in cluster loci of the haplotype (tested); "
                   "residual groups and groups of unknown kind are reported apart"] + OCCH)
    write_tsv(name("NEG_occupancy_label_shuffle"), occnull_all, ["family", "view", "stage", "control", "statistic", "observed_called", "observed_tested", "null_median_called", "null_q025", "null_q975", "null_median_tested", "draws",
                                                               "draws_with_called_le_observed", "P_low", "seed", "n_grouped_copies", "n_strata", "note", "P_resolution", "reading_PROPOSAL", "statement"],
              H + ["NEG- control (verifier finding F5): group labels shuffled within subset tree x haplotype, 200 draws; called = group x haplotype rows with copies in more than one cluster locus, tested = rows with >= 2 copies in cluster loci; "
                   "P_low never below 1 / 201; one family = one test (no multiple testing across the rows of this file: the rows are views and stages of the same data, not independent tests)"] + OCCH)
    SOH = ["'no species-only group is free of candidates' is a CONSEQUENCE OF THE RULE, not a result (second verifier, W05): copies without an orthogroup count as candidates and sit at the counterpart loci of the recovered stage "
           "(and, at the whole-haplotype scope, anywhere in the other haplotype). Columns only_candidates_lack_an_orthogroup(_counterpart_loci) mark the groups whose ONLY candidates are such copies; "
           "columns species_only_class_same_OG_candidates_only(_counterpart_loci) give the class under the narrower candidate definition (same-orthogroup candidates only: ungrouped, or in a residual / unknown-kind group). "
           "Table species_only_tally_two_candidate_definitions holds both tallies side by side. Neither reading is supported absence (not tested)."]
    write_tsv(name("species_only_tally_two_candidate_definitions"), sot_all, ["family", "view", "stage", "level", "group_class", "observed_only_in", "candidate_scope", "n_species_only_groups", "all_candidate_types_with_unresolved_candidate",
                                                                                "all_candidate_types_no_candidate", "all_candidate_types_unknown", "n_groups_whose_only_candidates_lack_an_orthogroup",
                                                                                "same_OG_candidates_only_with_unresolved_candidate", "same_OG_candidates_only_no_candidate", "same_OG_candidates_only_unknown", "note"],
              H + SOH + ["one row per view x stage x level x group class x haplotype x candidate scope; never sum over candidate_scope, view, stage or level"])
    write_tsv(name("GFC09_M_R_flags_by_evidence_set"), g9_ev, ["family", "view", "stage", "positional_evidence_set"] + [k_ for k_ in (g9_ev[0] if g9_ev else {}) if k_ not in ("family", "view", "stage", "positional_evidence_set")],
              H + ["GFC-09 family row (R1) under each positional evidence set, side by side (second verifier, W13 and list 5): the neighbour window is a PROPOSAL evidence type whose dense NEG- control still fails; "
                   "M, R and the pattern flags are therefore given WITH it (all = reported) and WITHOUT it (W32_only). One row = one evidence set: never sum rows.", "delta = " + G9.DELTA])
    w("M_by_positional_evidence", mev_all, ["family", "view", "stage", "hap", "T", "M_W32_only", "M_window_only", "M_both_W32_and_window", "M_either_reported"],
      "this file (verifier finding F3): copies in matched clusters under each positional evidence setting; 'either' = the reported M (component set all)",
      ["READ SIDE BY SIDE (second verifier, W13): M_either_reported / R_reported include the neighbour window (PROPOSAL evidence type; its dense NEG- control still fails); M_W32_only / R_under_W32_only are the same counts without it. "
       "The GFC-09 flags under W32 evidence only are in GFC09_M_R_flags_by_evidence_set and in the *_W32_evidence_only columns of GFC09_spatial_decomposition."])
    w("shared_private_comparison", sp_all, ["view", "stage", "level", "unit", "unit_kind", "group", "group_kind", "n_Gar", "n_Mac", "local_class", "counterpart_state", "observed_only_class", "elsewhere"],
      "this file (O5): matched component x group, and unmatched cluster locus x group; no P value; observed_only is never 'absent'; observed_only_class counts the copies of the counterpart loci that could belong to the group (cand_* columns)")
    w("group_repertoire_classes", rep_all, ["view", "stage", "level", "group", "group_kind", "n_Gar", "n_Mac", "repertoire_class", "species_only_class", "species_only_class_counterpart_loci"],
      "this file (O5 repertoire): one row per group over the whole view: both_haps | observed_only_Gar | observed_only_Mac; for a one-haplotype group: observed_only_no_candidate | observed_only_with_unresolved_candidate | unknown, "
      "at two scopes; candidates = ungrouped copies of the same orthogroup, same-orthogroup copies in a residual (or unknown-kind) group, copies without an orthogroup, and at the counterpart locus pending / not-in-a-tree copies; supported_absent is 'not tested'", SOH)
    w("species_only_groups", [r for r in rep_all if r["repertoire_class"] != "both_haps"], ["view", "stage", "level", "group", "group_kind", "n_Gar", "n_Mac", "repertoire_class", "species_only_class", "species_only_class_counterpart_loci"],
      "this file (G7): groups with members in one haplotype only, in three explicit classes, kept apart from the shared-group table; state_other_hap_rule_before_fix = the first-round rule, kept for comparison", SOH)
    w("group_tally_shared_species_only_unresolved", tally_all, ["family", "scheme", "view", "stage", "level", "scope", "candidate_scope", "group_class", "category", "n_groups", "n_copies_Gar", "n_copies_Mac"],
      "this file: tally behind the plot-ready Fig. 3B / 3D tables: shared (equal / more Gar / more Mac), species-only in three classes, copies without a group; residual and unknown-kind groups apart; raw counts, no P value; "
      "candidate_scope = where candidates are looked for (one row = one scope; never sum over candidate_scope); n_groups blank = not applicable (rows of copies)", SOH)
    G9H = H + ["GFC-09 spatial decomposition (author input 2026-12-01, section O): T = M + U + D + R per unit and haplotype; O = T - M; f_clustered = (M + U + R) / T; f_matched = M / T; delta = " + G9.DELTA,
               "one row = one analysis: the universe, view, stage and level are columns; never sum rows of different universes or levels. No statement of gain or loss is made (no outgroup evidence).",
               "pattern flags are DESCRIPTIVE and PROPOSAL (parameters in the column flag_parameters_PROPOSAL): " + "; ".join(f"{k}: {v}" for k, v in G9.FLAG_RULES.items()),
               "M_convention_V2a_PROPOSAL / R_convention_V2a_PROPOSAL: the other convention for a cluster whose only positional relation goes to a locus below the cluster minimum (M under W34 V2a; R in the lane default)",
               "M AND THE FLAGS WITH AND WITHOUT THE NEIGHBOUR WINDOW (second verifier, W13): the reported M counts clusters matched by W32 pair evidence OR by the one-to-one neighbour window, a PROPOSAL evidence type whose dense NEG- control still fails. "
               "Columns <hap>_M_W32_evidence_only, <hap>_R_W32_evidence_only, dM_W32_evidence_only, dO_W32_evidence_only and pattern_flags_W32_evidence_only_PROPOSAL give the same row without the window; "
               "flags_differ_under_W32_evidence_only marks the rows whose flags change. Family rows per evidence set: table GFC09_M_R_flags_by_evidence_set."]
    lead9 = ["universe", "family", "view", "stage", "level", "unit", "unit_kind", "Gar_T", "Gar_M", "Gar_U", "Gar_D", "Gar_R", "Gar_O", "Gar_f_clustered", "Gar_f_matched", "Mac_T", "Mac_M", "Mac_U", "Mac_D", "Mac_R", "Mac_O",
             "Mac_f_clustered", "Mac_f_matched", "dT", "dM", "dU", "dD", "dR", "dO", "delta_direction", "d_f_matched", "share_of_difference_within_matched", "pattern_flags_PROPOSAL"]
    write_tsv(name("GFC09_spatial_decomposition"), g9_all, lead9 + [k_ for k_ in (g9_all[0] if g9_all else {}) if k_ not in lead9], G9H + ["states of the catalogue kept apart in every category: columns <hap>_<category>_<copy_class>"])
    write_tsv(name("GFC09_category_by_state_long"), [r_ for r_ in g9_long if r_["view"] == "inclusive_gap500kb_min3"], ["universe", "family", "view", "stage", "level", "unit", "unit_kind", "haplotype", "category", "state_column", "state", "n_copies", "counted_in_T"],
              G9H + ["long form (view inclusive gap 500 kb >= 3 only): one row per unit x haplotype x category (M / U / D / R) x state; two state columns of the catalogue: copy_class and the integrity record; no new classification"])
    write_tsv(name("GFC09_component_types"), g9_ct, ["universe", "family", "view", "stage", "component_type", "cluster_loci_Gar_to_Mac", "n_components", "copies_Gar", "copies_Mac"], G9H + ["matched components by type: one-to-many and many-to-many are kept and counted once"])
    write_tsv(name("GFC09_resolution_counts"), g9_res, ["universe", "family", "view", "stage", "resolution", "quantity", "Gar", "Mac", "difference_Gar_minus_Mac", "note"],
              G9H + ["counts at each resolution R1-R6 (author input section P); R7 internal blocks are not built in this lane"])
    write_tsv(name("GFC09_scatter_by_resolution"), g9_sc, ["universe", "family", "view", "stage", "resolution", "unit", "unit_kind", "n_Gar", "n_Mac", "state"],
              G9H + ["plot-ready: one point per unit at each resolution (copies in Gar, copies in Mac); NA = not counted (no matched counterpart), never zero"])
    w("spatial_decomposition", td_all, ["view", "stage", "level", "group", "group_kind", "Gar_T", "Gar_M", "Gar_U", "Gar_D", "Gar_R", "Gar_O", "Mac_T", "Mac_M", "Mac_U", "Mac_D", "Mac_R", "Mac_O", "dT", "dM", "dU", "dD", "dR", "dO"],
      "this file (O6): T = M + U + D + R, O = U + D + R per group / residual class / family (first row of each block = ALL); component set 'all'; the group of a copy plays no part in its bucket",
      ["SIGN OF THE COLUMNS OF THIS TABLE: dT, dM, dU, dD, dR, dO = Mac minus Gar (first-round columns, kept under their names); dT_Gar_minus_Mac, dM_Gar_minus_Mac, dU_Gar_minus_Mac, dD_Gar_minus_Mac, dR_Gar_minus_Mac, dO_Gar_minus_Mac = Gar minus Mac (the convention of the headers)"])
    w("spatial_decomposition_by_component_set", tdset_all, ["view", "stage", "component_set", "Gar_T", "Gar_M", "Gar_U", "Gar_D", "Gar_R", "Mac_T", "Mac_M", "Mac_U", "Mac_D", "Mac_R"],
      "family totals (ALL row) under each positional evidence set: all | W32_only | oto_only",
      ["SIGN OF THE COLUMNS OF THIS TABLE: dT ... dO = Mac minus Gar (first-round columns); dT_Gar_minus_Mac ... dO_Gar_minus_Mac = Gar minus Mac (the convention of the headers)"])
    w("NEG_group_label_shuffle", neg_all, ["view", "stage", "statistic", "observed"], "NEG- control (exploratory): group labels shuffled across copies within the family, 100 draws; description only, no P value")
    w("locus_group_discordance", disc_all, ["view", "stage", "flag", "component", "same_component", "locus_a", "locus_b", "copy_a", "group_a", "copy_b", "group_b", "OG_a", "OG_b", "same_OG"],
      "this file (O8): same position, different group. Flag only: nothing is merged and no separation is accepted (author input F). copy_level rows use the GENESPACE pangene partner (orthogroup-based run)")
    w("locus_pairs_with_group_discordance", dpairs_all, ["view", "stage", "component", "locus_a", "locus_b"], "distinct locus pairs (same component) of the flag table")
    # ---- acceptance on named loci
    inc = members["inclusive_gap500kb_min3"]
    def at(ms, hap, iv):
        return [m for m in ms if m["hap"] == hap and m["chrom"] == iv[0] and m["end"] > iv[1] and m["start"] < iv[2]]
    small = None
    if fam == "TRIM":
        lr = GL.label_rows(D, g, summ["views"]["inclusive_gap500kb_min3"]["view_id"], fam)
        g7 = collections.Counter(r["R4_locus"] for r in lr if r["group"] == "GFC007" and r["hap"] == "Gar").most_common(1)
        units = D.B2.FAMILIES[fam]["unit_labels"]; um = {}
        for r in lr:
            if r["group"] in units and r["hap"] == "Gar":
                um[r["copy_id"]] = dict(copy_id=r["copy_id"], hap="Gar", chrom=r["chrom"], start=r["start"], end=r["end"])
        ul = max((x for x in D.G.gap_rule_caller(GL.GAP_BP, 3)(list(um.values()), "union", "Gar")), key=lambda x: len(x["copy_ids"]), default=None)
        us = (min(um[c]["start"] for c in ul["copy_ids"]), max(um[c]["end"] for c in ul["copy_ids"]), len(ul["copy_ids"])) if ul else None
        obs = f"GFC007 alone: {g7[0][0].split('|')[-1] if g7 else 'none'} ({g7[0][1] if g7 else 0} copies); union of {'+'.join(units)}: C_gar_LG02:{us[0]}-{us[1]} ({us[2]} copies)" if us else "none"
        ok = bool(us and (us[0], us[1]) == (3769897, 5565938)) or bool(g7 and g7[0][0].endswith("C_gar_LG02:3769897-5565938"))
        check("O1 label-only universe: largest Gar locus of the TRIM-16 labels (judged on the span)", "C_gar_LG02:3769897-5565938 (L21 / W33: 45 copies)", obs, ok if ok else "INFO",
              "the span is that of the union of the three TRIM-16 labels (decision 44), not of GFC007 alone. Copy count here = graph copies with an eligible edge to one of the three labels in the inclusive view; "
              "a count other than 45 = other member universe {definition} (W33 union of gene ids vs physical copies after the merge of double records)", kind="external known answer")
        for nm, iv, want in (("TRIM_P01", P01, (58, 51)), ("TRIM_P09", SMALL_TRIM, (10, 8))):
            got = tuple(len(at(inc, h, iv[h])) for h in C.HAPS)
            check(f"O1 broad universe reproduces L22 region {nm} (inclusive, gap 500 kb >= 3)", f"Gar {want[0]} / Mac {want[1]} copies", f"Gar {got[0]} / Mac {got[1]}", got == want, kind="external known answer")
        sm = at(inc, "Gar", SMALL_TRIM["Gar"]) + at(inc, "Mac", SMALL_TRIM["Mac"])
        ta = collections.Counter("singleton" if m["hog_kind"] == "singleton" else "assigned" if m["hog"] else m["tree_axis"] for m in sm)
        check("O3 TRIM_P09 by tree state (L22 caption)", "10 assigned / 4 tree_ineligible / 3 pending / 1 singleton", dict(ta), "INFO",
              "tree-state axis of the same copies; the exclusive residual classes of the matrices test the orthogroup first (unassigned_OG) {definition}; group kinds differ between runs {execution version}", kind="external known answer")
        small = small_cluster(fam, sm, inc, occ_all, copies, info, name, H, rep_all)
    if fam == "CTL":                                          # external known answers of C-type lectin (verifier W10: none existed)
        # L22 region CTL_P01, copy by copy: the L22 set (catalogue file of the tree-input step, membership supported or candidate) against the copies of this view
        catp = D.FC.paths(fam)["catalogue"]; cat = {r["copy_id"]: r for r in read_tsv(catp)[1]} if os.path.exists(catp) else {}
        obs = []; ok = bool(cat); n22 = []
        for h in C.HAPS:
            ch, s_, e_ = CTL_P01[h]; v = {m["copy_id"] for m in at(inc, h, CTL_P01[h])}
            p22 = {k_ for k_, r in cat.items() if r["hap"] == h and r["chrom"] == ch and int(r["end"]) > s_ and int(r["start"]) < e_ and r["membership_state"] in ("supported", "candidate")}
            ex = {k_ for k_ in p22 - v if k_ in byid and byid[k_]["excluded"]}; newrow = {k_ for k_ in v - p22 if k_ not in cat}
            other = len(p22 - v - ex) + len(v - p22 - newrow); ok = ok and other == 0; n22.append(len(p22))
            obs.append(f"{h}: {len(v)} copies in the view, {len(p22)} plotted by L22, {len(v & p22)} in both; only in L22: {len(ex)} on an excluded assembly interval of the B4 table; "
                       f"only in the view: {len(newrow)} row(s) of the B4 table that the L22 catalogue file lacks; differences without a recorded cause: {other}")
        check("O1 broad universe against L22 region CTL_P01, copy by copy (inclusive, gap 500 kb >= 3)",
              "L22 LOCUS_PAIRS_CTL_2026-11-30.tsv: Gar 102 / Mac 110 plotted copies; every copy that differs from the view has a recorded cause",
              "; ".join(obs) if cat else f"catalogue file not found: {catp}", ok and tuple(n22) == (102, 110),
              "the counts differ from L22 (view Gar 102 / Mac 109 on the run of record) for two recorded causes: L22 plots copies on an excluded assembly interval, this lane leaves them out {definition}; "
              "the B4 table holds rows that the catalogue file of the tree-input step lacks {data version}. Equal Gar counts (102 = 102) are one copy out and one copy in, not identity", kind="external known answer")
        lgl = {h: max((a for a in lociv["inclusive_gap500kb_min3"] if a["hap"] == h and a["kind"] == "cluster"), key=lambda a: a["n_members"], default=None) for h in C.HAPS}; obs = []; ok = True
        for h in C.HAPS:
            cid, ch, s_, e_, n_ = CTL_W32[h]; a = lgl[h]; na = sum(1 for m in inc if a and m["locus"] == a["locus"] and m["annotated"])
            inside = bool(a) and a["chrom"] == ch and a["start"] <= s_ and a["end"] >= e_
            ok = ok and inside and na >= n_; obs.append(f"{h}: largest cluster locus {a['chrom']}:{a['start']}-{a['end']} ({na} annotated copies of the broad universe)" if a else f"{h}: no cluster locus")
        check("O1 largest cluster locus per haplotype contains the largest W32 cluster of label GFC003 (judged on the span and on the annotated copies)",
              "; ".join(f"{h}: {CTL_W32[h][0]} {CTL_W32[h][1]}:{CTL_W32[h][2]}-{CTL_W32[h][3]} ({CTL_W32[h][4]} annotated label copies) inside the largest locus, which holds at least as many annotated copies" for h in C.HAPS),
              "; ".join(obs), ok, "W32_clusters_all_2026-11-27.tsv (label universe; the broad universe of this lane contains it) {definition}", kind="external known answer")
    for pc in SC.planted_checks():                            # planted fixtures with the answer written by hand: GFC-09, species-only classes, network, T = M + U + D + R
        check(pc["check"], pc["expected"], pc["observed"], pc["ok"], pc["note"], kind="external known answer")
    bykind = collections.OrderedDict((k, collections.Counter()) for k in CHECK_KINDS)
    for a in acc:
        bykind[a["check_kind"]][a["verdict"]] += 1
    krows = [dict(family=fam, check_kind=k, n_checks=sum(v.values()), PASS=v.get("PASS", 0), INFO=v.get("INFO", 0), FAIL=v.get("FAIL", 0), what_this_kind_can_show=KIND_NOTE[k]) for k, v in bykind.items()]
    AH = ["acceptance checks of the brief, per item; INFO = reported, not a pass / fail criterion",
          "check_kind says what each check IS (second verifier, W10): " + "; ".join(f"{k} = {v}" for k, v in KIND_NOTE.items()),
          "totals per kind of this table: " + "; ".join(f"{r['check_kind']}: {r['PASS']} PASS" + (f" + {r['INFO']} INFO" if r["INFO"] else "") + (f" + {r['FAIL']} FAIL" if r["FAIL"] else "") for r in krows) +
          ". Only the 'external known answer' checks are validation; the other kinds are bookkeeping. A total PASS count over kinds is not a validation statement."]
    write_tsv(name("ACCEPTANCE"), acc, ["family", "check", "check_kind", "expected", "observed", "verdict", "note"], H + AH)
    write_tsv(name("ACCEPTANCE_by_check_kind"), krows, ["family", "check_kind", "n_checks", "PASS", "INFO", "FAIL", "what_this_kind_can_show"], H + AH[1:])
    summ["acceptance"] = dict(collections.Counter(a["verdict"] for a in acc)); summ["seconds"] = round(time.time() - t0, 1); summ["out"] = out; summ["fallbacks"] = info["fallbacks"]
    summ["acceptance_by_check_kind"] = {r["check_kind"]: dict(PASS=r["PASS"], INFO=r["INFO"], FAIL=r["FAIL"]) for r in krows}; summ["identity"] = info.get("identity", {})
    summ["matrix_sizes"] = sizes; summ["small_cluster"] = small
    k = "inclusive_gap500kb_min3"
    summ["headline_inclusive_min3_recovered"] = dict(
        tmudr_ALL={x: [r for r in td_all if r["view"] == k and r["stage"] == "recovered" and r["level"] == "HOG"][0][x] for x in ("Gar_T", "Gar_M", "Gar_U", "Gar_D", "Gar_R", "Mac_T", "Mac_M", "Mac_U", "Mac_D", "Mac_R", "dT", "dM", "dD", "dR")},
        tally=[dict(group_class=r["group_class"], category=r["category"], n_groups=r["n_groups"], Gar=r["n_copies_Gar"], Mac=r["n_copies_Mac"]) for r in tally_all
               if r["view"] == k and r["stage"] == "recovered" and r["level"] == "HOG" and r["scope"].startswith("whole") and r["candidate_scope"] == "other_haplotype"],
        tally_counterpart_loci_scope=[dict(group_class=r["group_class"], category=r["category"], n_groups=r["n_groups"], Gar=r["n_copies_Gar"], Mac=r["n_copies_Mac"]) for r in tally_all
               if r["view"] == k and r["stage"] == "recovered" and r["level"] == "HOG" and r["scope"].startswith("whole") and r["candidate_scope"] == "counterpart_loci"],
        species_only_old_rule=dict(collections.Counter(f"{r['repertoire_class']} | {C.group_class(r['group_kind'])} | {r['state_other_hap_rule_before_fix']}" for r in rep_all
                                                       if r["view"] == k and r["stage"] == "recovered" and r["level"] == "HOG" and r["repertoire_class"] != "both_haps")),
        M_by_evidence=[r for r in mev_all if r["view"] == k and r["stage"] == "recovered"], occupancy_null=[r for r in occnull_all if r["view"] == k and r["stage"] == "recovered"],
        gfc09_family=[{x: r[x] for x in ("Gar_T", "Gar_M", "Gar_U", "Gar_D", "Gar_R", "Gar_O", "Gar_f_clustered", "Gar_f_matched", "Mac_T", "Mac_M", "Mac_U", "Mac_D", "Mac_R", "Mac_O", "Mac_f_clustered", "Mac_f_matched",
                                                "dT", "dM", "dU", "dD", "dR", "dO", "pattern_flags_PROPOSAL", "Gar_M_convention_V2a_PROPOSAL", "Mac_M_convention_V2a_PROPOSAL", "stage")}
                      for r in g9_all if r["view"] == k and r["level"].startswith("R1")],
        occupancy=[r for r in occs_all if r["view"] == k and r["stage"] == "recovered" and r["level"] == "HOG" and r["hap"] in C.HAPS and r["group_class"].startswith("groups")],
        species_only_two_candidate_definitions=[r for r in sot_all if r["view"] == k and r["stage"] == "recovered" and r["level"] == "HOG"],
        gfc09_family_by_evidence_set=[r for r in g9_ev if r["view"] == k],
        network_edge_classes=summ.get("network_edge_classes", {}).get(k, {}),
        discordance=dict(copy_level_rows=sum(1 for r in disc_all if r["view"] == k and r["flag"].startswith("copy_level")),
                         copy_level_same_component=sum(1 for r in disc_all if r["view"] == k and r["flag"].startswith("copy_level") and r["same_component"] == "yes"),
                         component_level_group_pairs=sum(1 for r in disc_all if r["view"] == k and r["flag"].startswith("component_level")),
                         locus_pairs_flagged=sum(1 for r in dpairs_all if r["view"] == k)))
    json.dump(summ, open(name("pilot_summary", "json"), "w", encoding="utf-8"), indent=1, default=str)
    # ---- 0.2.0: levels step (HOG layer, sequence-network components and communities, crosswalks, orthogroup-pair tests): default output of every family
    if NO_LEVELS:
        summ["levels"] = "not produced: --no-levels given"
    else:
        try:
            summ["levels"] = LV.write_levels(D, fam, run_dir, copies, members, name, H, info, say, SCRATCH, GL.L08_CODE, OG_PAIRS)
            for x in summ["levels"]["checks"]:
                say("    levels check", x["verdict"], "|", x["check"], "| expected", x["expected"], "| observed", x["observed"], ("| " + x["note"]) if x["note"] else "")
        except Exception as e:                                   # outputs follow inputs: the base tables above are kept, the levels step names its failure
            import traceback
            with open(name("levels_NOT_PRODUCED", "txt"), "w", encoding="utf-8") as fh:
                fh.write(f"levels step failed for {fam}: {type(e).__name__}: {e}" + chr(10) + traceback.format_exc())
            summ["levels"] = f"not produced: {type(e).__name__}: {e}"; say(fam, "LEVELS STEP FAILED:", type(e).__name__, e)
    json.dump(summ, open(name("pilot_summary", "json"), "w", encoding="utf-8"), indent=1, default=str)
    return summ, tally_all, acc, dict(decomposition=g9_all, component_types=g9_ct, resolution=g9_res, scatter=g9_sc)


def small_cluster(fam, sm, inc, occ_all, copies, info, name, H, rep_all=()):
    """coordinator addition d: occupancy rows of every group present in the small TRIM cluster (Gar LG20 / Mac LG11)"""
    groups = sorted({m["hog"] for m in sm if m["hog"]}); rows = []
    st = collections.defaultdict(collections.Counter); inl = collections.defaultdict(collections.Counter)
    for c in copies:
        if c["hog"] in groups:
            st[(c["hog"], c["hap"])][c["assignment_state"]] += 1
    for m in sm:
        if m["hog"]:
            inl[m["hog"]][m["hap"]] += 1
    rep = {r["group"]: r for r in rep_all if r["view"] == "inclusive_gap500kb_min3" and r["stage"] == "recovered" and r["level"] == "HOG"}
    for r in occ_all:
        if r["view"] == "inclusive_gap500kb_min3" and r["stage"] == "recovered" and r["level"] == "HOG" and r["group"] in groups:
            h = r["hap"]; rr = rep.get(r["group"], {})
            rows.append(dict(group=r["group"], old_figure_label=OLD_LABELS.get(r["group"], "no old label for this member set"), original_orthogroups=rr.get("original_orthogroups", ""), repertoire_class=rr.get("repertoire_class", ""),
                             species_only_class=rr.get("species_only_class", ""), species_only_class_counterpart_loci=rr.get("species_only_class_counterpart_loci", ""),
                             **{k_: rr.get(k_, "") for k_ in rr if k_.startswith("cand_")}, label_prefix="C (clade; check run)" if info["label"] != "RECORD" else "H", group_kind=r["group_kind"], may_contain_more_than_one_ancestral_gene=r["may_contain_more_than_one_ancestral_gene"], hap=h,
                             n_copies_in_small_cluster=inl[r["group"]][h] if h != "both" else sum(inl[r["group"]].values()), n_copies_genome_wide=r["n_copies"], n_cluster_loci_occupied=r["n_loci_occupied"],
                             largest_locus_id=r["largest_locus_id"], fraction_in_largest_locus=r["fraction_in_largest_locus"], n_dispersed=r["n_dispersed"], n_co_occupying_groups=r["n_co_occupying_groups"],
                             loci_with_counts=r["loci_with_counts"], copies_by_assignment_state=";".join(f"{k}={v}" for k, v in sorted((st[(r["group"], h)] if h != "both" else st[(r["group"], "Gar")] + st[(r["group"], "Mac")]).items()))))
    res = collections.Counter((m["hap"], m["residual_class"] or ("grouped: " + m["hog_kind"])) for m in sm)
    note = "copies of the two loci by haplotype and class: " + "; ".join(f"{h} {k}={v}" for (h, k), v in sorted(res.items()))
    loci = sorted({m["locus"] for m in sm})
    write_tsv(name("small_cluster_LG20_LG11_group_occupancy"), rows, list(rows[0].keys()) if rows else ["group"],
              H + ["this file (coordinator addition d): every group with a copy in the small TRIM cluster (L22 pair TRIM_P09: Gar LG20 0.25-0.99 Mb / Mac LG11 0-1.24 Mb), view inclusive gap 500 kb >= 3, stage recovered, with its genome-wide occupancy",
                   "loci: " + "; ".join(loci), note, "old_figure_label: H1-H4 of the old small-cluster figure, by member set (L22 legend LEGEND_groups_TRIM.tsv and the member lists of 30 Nov, checked by the verifier); an id is a hash of the member set, so a label applies in any run that holds the same member set"])
    return dict(groups=groups, loci=loci, classes={f"{h} {k}": v for (h, k), v in sorted(res.items())}, rows=rows)


def figure_tables(out_root, run_tag, date, tallies, label):
    """coordinator addition c: two plot-ready tables for the upgraded Fig. 3B / 3D. No figure is drawn."""
    cur = [r for r in tallies if r["view"] == "inclusive_gap500kb_min3" and r["level"] == "HOG"]
    hist = []
    if os.path.exists(HISTORICAL):
        com, rows = read_tsv(HISTORICAL)
        for r in rows:
            f = r["fam"]
            for cat, g, a, b in (("shared: equal copy number", r["shared_equal"], "", ""), ("shared: more Gar copies", r["shared_Gar_more"], "", ""), ("shared: more Mac copies", r["shared_Mac_more"], "", ""),
                                 ("shared: all (copies)", r["shared_groups"], r["copies_in_shared_Gar"], r["copies_in_shared_Mac"]),
                                 ("species-only: observed only in Gar: candidates not searched (historical scheme)", r["Gar_only_groups"], r["Gar_only_copies"], 0),
                                 ("species-only: observed only in Mac: candidates not searched (historical scheme)", r["Mac_only_groups"], 0, r["Mac_only_copies"]),
                                 ("unresolved: member without a group", "", r["members_without_group_Gar"], r["members_without_group_Mac"])):
                hist.append(dict(family=f, scheme="HISTORICAL build-1 ML N12 cut (hog_n8_ml_sh80_c0.5), annotated array members; L33 recount", view="annotated array members (old Fig. 3B step a / 3D open bars)",
                                 stage="annotated", level="HOG", scope="array members", group_class="groups (historical; residual kind not recorded)", category=cat, n_groups=g, n_copies_Gar=a, n_copies_Mac=b,
                                 note="species-only = observed in one haplotype in this member set, not supported absence"))
    H = [f"{label}: plot-ready table, NOT a figure and not a manuscript number. Whether species-only groups enter the main panels is an open author question.",
         "shared groups as in the old panels (equal / more Gar / more Mac) + species-only groups in three explicit classes (no candidate / with unresolved candidate / unknown) + copies without a group, each kept apart; residual groups and groups of unknown kind are classes of their own",
         "candidate_scope: other_haplotype = a copy that could belong to the group anywhere in the other haplotype; counterpart_loci = at the matched counterpart loci only. One row = one scope: never sum over candidate_scope. Blank n_groups = not applicable.",
         "no P value (contract 04): raw counts and directions; this table has no difference column. " + C.SIGN_CONVENTION,
         "'no species-only group is free of candidates' is a CONSEQUENCE OF THE RULE, not a result (second verifier, W05): copies without an orthogroup count as candidates and sit at the counterpart loci of the recovered stage. "
         "The tally under the narrower definition (same-orthogroup candidates only) and the number of groups whose only candidates lack an orthogroup are in species_only_tally_two_candidate_definitions_<FAM> of the same run.",
         f"current-scheme rows: view inclusive gap 500 kb >= 3, level HOG at the Gar-Mac ancestor, run {run_tag}; historical rows: {HISTORICAL}"]
    cols = ["family", "scheme", "view", "stage", "level", "scope", "candidate_scope", "group_class", "category", "n_groups", "n_copies_Gar", "n_copies_Mac", "note"]
    # Fig. 3D: per family
    d_rows = cur + [r for r in hist if r["family"] in HIST_NAME.values()]
    pd_ = os.path.join(out_root, f"FIG3D_plot_ready_per_family_{run_tag}_{date}.tsv")
    write_tsv(pd_, d_rows, cols, H + ["0.2.0: current-scheme rows of this file = the families of this call (" + ", ".join(sorted({str(r["family"]) for r in cur})) + "); the next sentence was written for the TRIM / CTL pilot. Fig. 3D input: per family; pilot families only for the current scheme (TRIM = catalogue labels GFC007-009 broad universe, CTL = GFC003 / GFC005 broad universe); historical rows = 'trim16-like' and 'c-type lectin' of the old panel {definition: other member universe}"])
    # Fig. 3B: all families
    agg = collections.OrderedDict()
    for r in hist:
        k = (r["scheme"], r["view"], r["stage"], r["scope"], r.get("candidate_scope", "not applicable (historical scheme: no candidate search)"), r["group_class"], r["category"])
        a = agg.setdefault(k, dict(family="all families of the historical table", scheme=k[0], view=k[1], stage=k[2], level="HOG", scope=k[3], candidate_scope=k[4], group_class=k[5], category=k[6], n_groups=0 if r["n_groups"] != "" else "", n_copies_Gar=0, n_copies_Mac=0, n_families=0,
                                   note="sum over families; species-only groups are the denominator the old panel leaves out"))
        for c in ("n_groups", "n_copies_Gar", "n_copies_Mac"):
            if a[c] != "" and r[c] != "":                       # blank = not applicable (rows of copies have no group count): never written as 0
                a[c] += int(r[c])
        a["n_families"] += 1
    for r in cur:
        k = (r["scheme"], r["view"], r["stage"], r["scope"], r.get("candidate_scope", "not applicable (historical scheme: no candidate search)"), r["group_class"], r["category"])
        a = agg.setdefault(k, dict(family="pilot families only (TRIM + CTL)", scheme=k[0], view=k[1], stage=k[2], level="HOG", scope=k[3], candidate_scope=k[4], group_class=k[5], category=k[6], n_groups=0 if r["n_groups"] != "" else "", n_copies_Gar=0, n_copies_Mac=0, n_families=0,
                                   note="two pilot families; NOT comparable with the all-family historical rows"))
        for c in ("n_groups", "n_copies_Gar", "n_copies_Mac"):
            if a[c] != "" and r[c] != "":                       # blank = not applicable (rows of copies have no group count): never written as 0
                a[c] += int(r[c])
        a["n_families"] += 1
    pb = os.path.join(out_root, f"FIG3B_plot_ready_all_families_{run_tag}_{date}.tsv")
    write_tsv(pb, list(agg.values()), cols[:1] + ["n_families"] + cols[1:], H + ["Fig. 3B input: sums over families. The current-scheme rows cover the two pilot families only until the catalogue-wide step runs on the run of record"])
    return pb, pd_


def main():
    global OG_PAIRS, NO_LEVELS, SCRATCH
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run-dir", default=DEFAULT_RUN, help="B4 run folder (holds B4_end_to_end_<FAM>.tsv); THE argument that names the assignment run")
    ap.add_argument("--families", default="TRIM,CTL")
    ap.add_argument("--of-record", action="store_true", help="label the outputs RECORD; refused for check / test folders")
    ap.add_argument("--out", default=BULK, help="root of the full tables")
    ap.add_argument("--summary-out", default=os.path.join(LANE, "RESULTS"), help="root of the copies of the small summary files")
    ap.add_argument("--date", default=datetime.date.today().isoformat())
    ap.add_argument("--no-rank", action="store_true", help="skip the rank-first sensitivity views")
    ap.add_argument("--no-levels", action="store_true", help="0.2.0: skip the levels step (HOG layer, network components and communities, crosswalks)")
    ap.add_argument("--og-pairs", default="", help="0.2.0: orthogroup pairs of the pair tests, 'OGa:OGb,OGc:OGd' (default: Gar-only x Mac-only orthogroups of one phylogenetic subset)")
    ap.add_argument("--scratch", default=SCRATCH, help="0.2.0: scratch folder of the levels step (b2 scratch tables)")
    a = ap.parse_args()
    NO_LEVELS = a.no_levels; SCRATCH = a.scratch; OG_PAIRS = [tuple(x.split(":")) for x in a.og_pairs.split(",") if x] or None
    D = GL.deps(); run_name = os.path.basename(os.path.normpath(a.run_dir)); fams = a.families.split(",")
    missing = [f for f in fams if not os.path.exists(os.path.join(a.run_dir, f"B4_end_to_end_{f}.tsv"))]
    if missing:                                              # checked BEFORE any output folder is made
        sys.exit(f"STOPPED: B4_end_to_end_<FAM>.tsv not found for {', '.join(missing)} in {a.run_dir}; no output folder was created")
    label = "CHECK"
    if a.of_record:
        why = U.record_gate(a.run_dir, fams, D.FC.NEVER_OF_RECORD)
        if why:
            sys.exit("REFUSED: this folder cannot be labelled as the run of record; no output folder was created. Reasons: " + " | ".join(why))
        label = "RECORD"
    run_tag = f"{label}_{run_name}"; out_root = os.path.join(a.out, run_tag); os.makedirs(out_root, exist_ok=True)
    cautions = [c for c in (U.root_scheme_caution(a.run_dir, f) for f in fams) if c]          # review 2026-12-08: a run of another root scheme than the author's rule is labelled in its output folder
    if cautions:
        with open(os.path.join(out_root, "CAUTION_ROOT_SCHEME.txt"), "w", encoding="utf-8") as fh:
            fh.write(chr(10).join(cautions) + chr(10))
        for c in cautions:
            say(c)
    say(f"HOGweave pilot: run {run_name}; label {label}; out {out_root}; gfcgraph {D.versions['gfcgraph']}; {D.versions['fc10']}")
    tallies, allacc, summs = [], [], {}
    for fam in a.families.split(","):
        s, t, acc, g9 = run_family(D, fam, a.run_dir, label, out_root, a.date, not a.no_rank); tallies += t; allacc += acc; summs[fam] = s
        say(fam, "done in", s["seconds"], "s; acceptance by check kind", s["acceptance_by_check_kind"])
        for x in acc:
            if x["verdict"] != "PASS":
                say("   ", x["verdict"], x["check"], "| expected", x["expected"], "| observed", x["observed"])
    pb, pd_ = figure_tables(out_root, run_tag, a.date, tallies, label)
    json.dump(summs, open(os.path.join(out_root, f"pilot_summary_all_{run_tag}_{a.date}.json"), "w", encoding="utf-8"), indent=1, default=str)
    say("plot-ready tables:", pb, pd_)
    sdir = os.path.join(a.summary_out, run_tag); os.makedirs(sdir, exist_ok=True); n = 0
    for root, _, files in os.walk(out_root):
        if os.path.basename(root) == "wide":
            continue
        for f in files:
            if f.startswith(SMALL):
                shutil.copy2(os.path.join(root, f), os.path.join(sdir, f)); n += 1
    say(f"{n} summary files copied to {sdir}")
    bad =[x for x in allacc if x["verdict"] == "FAIL"]
    say("acceptance BY CHECK KIND (only 'external known answer' is validation; the other kinds are bookkeeping; no single PASS count is reported):")
    for kd in CHECK_KINDS:
        c = collections.Counter(x["verdict"] for x in allacc if x["check_kind"] == kd)
        say(f"    {kd}: {c.get('PASS', 0)} PASS" + (f" + {c['INFO']} INFO" if c.get("INFO") else "") + (f" + {c['FAIL']} FAIL" if c.get("FAIL") else "") + f"   ({KIND_NOTE[kd]})")
    say("    planted-fixture rows are the same in every family table (4 per family): counted once per family above")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())

"""Copy universe of one family from ONE B4 run folder (the single argument that names the assignment run).

Reads B4_end_to_end_<FAM>.tsv (one row per catalogue copy). Columns written by the L08 fix of 2026-12-01 (group_kind,
group_flags, assignment_state, assignment_cause, reason_code, discovery_source; RECEIPT_L08_B4_residual_rootset_2026-12-01.md,
"SCHEMA FOR READERS") are read when present, first from B4_end_to_end, then from B4_copy_states. When absent, the documented
fallbacks below are used and named in info['fallbacks'] (they go into every output header).
Nothing is inferred from a sequence: every value is a record of the pipeline.
"""
import os
from .tables import read_tsv, md5

WL = r"F:\data\_WL_GFC_SD_closure_2026-11-29"
RESIDUAL_COPIES_FALLBACK = os.path.join(WL, "L14_tree_rebuild_TRIM_CTL", "RESULTS", "B4_CHECK_residual_copies_2026-11-30.tsv")
ELIGIBILITY = os.path.join(WL, "L08_copy_catalogue_hog_graph", "RESULTS", "tree_inputs_TRIM_CTL_2026-11-29", "{fam}_eligibility.tsv")
PRIMARY_LEVEL = "N12"                       # Gar-Mac ancestor in the 17-species tree (author decision 2026-11-29); read per run from group_level
NEW_COLUMNS = ("group_kind", "group_flags", "assignment_state", "assignment_cause", "reason_code", "discovery_source")
ANNOTATED = "annotated protein-coding"
# residual classes of a copy WITHOUT a group at the primary level (exclusive; order of the tests = order of the brief, section O3)
RESIDUAL_CLASSES = ("unassigned_OG", "OG_only_HOG_unresolved", "tree_ineligible", "pending", "unresolved_after_review")
# integrity classes from the catalogue records (PROPOSAL mapping, stated in the headers): the graph value of the copy node
INTEGRITY_MAP = {"INTACT": "intact", "DISRUPTED": "disrupted", "PARTIAL": "partial"}


def integrity_class(copy_class, graph_integrity):
    """intact | disrupted | partial | unknown. A pseudogene record is 'disrupted'; a graph value that names two states, or
    'unchecked' / 'NOT_TESTED' / anything else, is 'unknown' (never guessed)."""
    if copy_class == "pseudogene record":
        return "disrupted"
    return INTEGRITY_MAP.get(str(graph_integrity or "").strip(), "unknown")


def _truth(v):
    return str(v).strip().lower() in ("true", "1", "yes")


def residual_class(og, has_group, tree_state, group_state, assignment_state=""):
    """exclusive class of a copy without a group ('' when it has one). Order: no original orthogroup -> unassigned_OG;
    orthogroup + leaf of a tree without a group -> OG_only_HOG_unresolved; orthogroup + not a tree input -> tree_ineligible;
    orthogroup + tree input without a delivered tree -> pending. unresolved_after_review is reserved (no review verdict exists)."""
    if has_group:
        return ""
    if not og:
        return "unassigned_OG"
    ts = (tree_state or "").lower()
    if assignment_state == "analysis_not_completed" or "no tree delivered" in ts:
        return "pending"
    if assignment_state == "not_in_tree" or "not a tree input" in ts:
        return "tree_ineligible"
    return "OG_only_HOG_unresolved"


def tree_axis(has_group, tree_state, excluded):
    """second, independent axis (tree state only; the orthogroup is not looked at): grouped | leaf_without_group | tree_ineligible | pending | excluded_interval"""
    ts = (tree_state or "").lower()
    if excluded:
        return "excluded_interval"
    if has_group:
        return "grouped"
    if "no tree delivered" in ts:
        return "pending"
    if "not a tree input" in ts:
        return "tree_ineligible"
    return "leaf_without_group"


def residual_list_fit(rows, listed):
    """Does the fallback residual list describe the groups of THIS run? rows = B4_end_to_end rows; listed = rows of the list
    (copy_id, subset_id, residual_group_size) of the family and level. The list fits when EVERY group that holds a listed copy
    (a) is made only of listed copies, (b) of one listed group (one subset_id + residual_group_size), and (c) has the listed
    size minus the listed copies of that group that carry no group in the table (e.g. a copy on an excluded interval).
    -> dict(fits, reason, n_listed, n_marked_groups, n_matching_groups, groups = the matching group ids)"""
    L = {r["copy_id"]: (r.get("subset_id", ""), r.get("residual_group_size", "")) for r in listed}
    mem = {}; grouped = set()
    for r in rows:
        if r.get("group"):
            mem.setdefault(r["group"], []).append(r["copy_id"]); grouped.add(r["copy_id"])
    nogroup = {}
    for c, k in L.items():
        if c not in grouped:
            nogroup[k] = nogroup.get(k, 0) + 1
    marked = {g for g, m in mem.items() if any(c in L for c in m)}; ok = set(); bad = []
    for g in sorted(marked):
        m = mem[g]; keys = {L[c] for c in m if c in L}
        if not all(c in L for c in m):
            bad.append(f"{g}: {sum(c not in L for c in m)} of {len(m)} members not listed")
        elif len(keys) != 1:
            bad.append(f"{g}: members of {len(keys)} listed groups")
        else:
            k = next(iter(keys))
            try:
                want = int(k[1])
            except ValueError:
                want = None
            if want is not None and len(m) + nogroup.get(k, 0) != want and len(m) != want:
                bad.append(f"{g}: {len(m)} members, listed size {want}")
            else:
                ok.add(g)
    n_lost = sum(1 for c in L if c not in grouped)
    if not L:
        reason = "no listed copy for this family and level"
    elif not marked:
        reason = f"none of the {len(L)} listed copies has a group in this run"
    elif bad:
        reason = f"{len(bad)} of {len(marked)} groups holding a listed copy do not match the list (e.g. {'; '.join(bad[:2])}); {n_lost} of {len(L)} listed copies have no group here"
    elif n_lost > len(L) // 2:
        reason = f"{n_lost} of {len(L)} listed copies have no group in this run"
    else:
        reason = ""
    return dict(fits=bool(L) and bool(marked) and not bad and n_lost <= len(L) // 2, reason=reason, n_listed=len(L), n_marked_groups=len(marked), n_matching_groups=len(ok),
                n_listed_copies_without_group=n_lost, groups=ok)


def _version_tuple(v):
    try:
        return tuple(int(x) for x in str(v).strip().split(".")[:3])
    except ValueError:
        return None


B4_ROOT = os.path.join(WL, "L08_copy_catalogue_hog_graph", "RESULTS", "rebuilt_trees_TRIM_CTL_2026-11-29")      # where the tree lane writes its run folders (read only)
NAME_KEYS = ("run_name", "run_folder", "run_label", "label")          # fields of B4_run_info that would record the run's own name (none is written by L08 today)
LABEL_KEYS = ("intended_label", "run_kind")                           # field that would record TEST / CHECK / RECORD (not written by L08 today)
PROVENANCE_GAP = ("B4_run_info_<FAM>.json records neither the run's own name nor its intended label (TEST / CHECK / RECORD): the RECORD label rests on the folder name, the L08 schema, "
                  "gfcgraph_version and the copy test below, not on a field of the run {missing provenance field}")


def run_identity(run_dir, fam):
    """What the run folder records about ITSELF (verifier W08): -> dict(folder_name, recorded_run_name ('' = no such field),
    recorded_label ('' = no such field), gfcgraph_version, run_info_md5, table_md5, readable)."""
    import json
    d = dict(folder_name=os.path.basename(os.path.normpath(run_dir)), recorded_run_name="", recorded_name_field="", recorded_label="", gfcgraph_version=None, run_info_md5="", table_md5="", readable=False)
    pj = os.path.join(run_dir, f"B4_run_info_{fam}.json"); pt = os.path.join(run_dir, f"B4_end_to_end_{fam}.tsv")
    if os.path.exists(pt):
        d["table_md5"] = md5(pt)
    if os.path.exists(pj):
        d["run_info_md5"] = md5(pj)
        try:
            with open(pj, encoding="utf-8") as fh:
                j = json.load(fh)
            d["readable"] = isinstance(j, dict)
        except Exception:
            j = {}
        if isinstance(j, dict):
            d["gfcgraph_version"] = j.get("gfcgraph_version")
            for k in NAME_KEYS:
                if j.get(k):
                    d["recorded_run_name"] = os.path.basename(os.path.normpath(str(j[k]))); d["recorded_name_field"] = k; break
            for k in LABEL_KEYS:
                if j.get(k):
                    d["recorded_label"] = str(j[k]); break
    return d


def copies_of_never_runs(run_dir, fam, never_prefixes, roots=None):
    """folders with a never-of-record name (test / check run), in the parent of run_dir and in the B4 root of the tree lane,
    whose B4_run_info_<fam>.json is BYTE-IDENTICAL to the one of run_dir: run_dir is then a (renamed) copy of that run.
    Two separate runs differ in the run info (it records the seconds of the run), even when their tables are identical."""
    me = os.path.join(run_dir, f"B4_run_info_{fam}.json")
    if not os.path.exists(me):
        return []
    mine = md5(me); here = os.path.normcase(os.path.abspath(run_dir)); hits = []
    for root in (roots if roots is not None else [os.path.dirname(os.path.abspath(os.path.normpath(run_dir))), B4_ROOT]):
        if not os.path.isdir(root):
            continue
        for d in sorted(os.listdir(root)):
            p = os.path.join(root, d); q = os.path.join(p, f"B4_run_info_{fam}.json")
            if os.path.normcase(os.path.abspath(p)) == here or not any(d.upper().startswith(str(x).upper()) for x in never_prefixes) or not os.path.exists(q):
                continue
            if md5(q) == mine and p not in hits:
                hits.append(p)
    return hits


# ---- review 2026-12-08 (root-rule verify, fix 5): which root rule made the groups of a B4 run folder
AUTHOR_SCHEME_TOKEN = "every_fewest_duplication_root"
MIN_GFCGRAPH_AUTHOR_SCHEME = (0, 7, 7)
# Switch of the record gate: OFF until the rerun under the author's rule is taken over as the run that the results are read from
# (then: set the environment variable HOGWEAVE_REQUIRE_AUTHOR_SCHEME=1, or change the default here). While it is off, a run folder
# of the loss-aware scheme is still accepted, and every output made from it is [METHOD NOT YET CORRECT] (root_scheme_caution).
REQUIRE_AUTHOR_SCHEME = os.environ.get("HOGWEAVE_REQUIRE_AUTHOR_SCHEME", "0") == "1"


def root_scheme_of_run(run_dir, fam):
    """-> 'author' | 'author + outgroup root in the primary set (gfcgraph 0.7.6)' | 'loss-aware' | 'not recorded', from the scheme ids of B4_end_to_end"""
    p = os.path.join(run_dir, f"B4_end_to_end_{fam}.tsv"); seen = set()
    if not os.path.exists(p):
        return "not recorded"
    with open(p, encoding="utf-8") as f:
        head = None
        for l in f:
            if l.startswith("#"):
                continue
            x = l.rstrip(chr(10)).split(chr(9))
            if head is None:
                head = x
                if "group_scheme" not in head:
                    return "not recorded"
                continue
            s = x[head.index("group_scheme")] if len(x) > head.index("group_scheme") else ""
            if s:
                seen.add("author + outgroup root in the primary set (gfcgraph 0.7.6)" if AUTHOR_SCHEME_TOKEN + "+outgroup" in s else "author" if AUTHOR_SCHEME_TOKEN in s
                         else "loss-aware" if "every_loss_aware_root" in s else "other")
    return seen.pop() if len(seen) == 1 else "not recorded" if not seen else "mixed: " + "; ".join(sorted(seen))


def root_scheme_caution(run_dir, fam):
    """'' for a run under the author's root rule; else the caution line that every output of the run carries"""
    sch = root_scheme_of_run(run_dir, fam)
    if sch == "author":
        return ""
    return (f"CAUTION [METHOD NOT YET CORRECT]: the tree groups of {fam} in this run folder were made with the root scheme '{sch}', not with the author's root rule "
            "(every fewest-duplication root, ties kept; outgroup, loss-aware and midpoint roots as sensitivity). Matrices, levels and figures built from it carry this label "
            "until they are rebuilt from a run of gfcgraph >= 0.7.7.")


def record_gate(run_dir, families, never_prefixes=(), min_gfcgraph=(0, 7, 0), twin_roots=None, require_author_scheme=None):
    """Reasons why a run folder can NOT be labelled as the run of record ([] = it can). Checked before any output folder is
    made: (1) the folder name starts, in any letter case, with a prefix of the never-of-record list; (2) a table of a family is
    missing (B4_end_to_end, B4_copy_states); (3) a column of the L08 schema of 2026-12-01 (group_kind, assignment_state ...) is
    absent, i.e. any fallback would be used; (4) the run info is missing or its gfcgraph_version is below 0.7.0;
    (5, fix round 2, verifier W08) what the run records about itself disagrees with the folder: a run name recorded in the run
    info that differs from the folder name, an intended label other than RECORD, or a run info that is byte-identical to the
    run info of a test / check folder (= a renamed copy of that run). The run info of L08 has no name / label field today:
    then only the copy test can refuse, and the gap is stated (PROVENANCE_GAP) in every header of a RECORD output."""
    import json
    name = os.path.basename(os.path.normpath(run_dir)); why = []
    for fam in families:
        idn = run_identity(run_dir, fam)
        if idn["recorded_run_name"] and idn["recorded_run_name"] != name:
            why.append(f"{fam}: the run info records the run as '{idn['recorded_run_name']}' (field {idn['recorded_name_field']}), the folder is named '{name}': renamed or copied folder")
        if idn["recorded_label"] and idn["recorded_label"].strip().upper() != "RECORD":
            why.append(f"{fam}: the run info records the intended label '{idn['recorded_label']}', not RECORD")
        for twin in copies_of_never_runs(run_dir, fam, never_prefixes, twin_roots):
            why.append(f"{fam}: B4_run_info_{fam}.json is byte-identical to the run info of the test / check folder '{twin}' (md5 {idn['run_info_md5'][:8]}): this folder is a copy of that run under another name")
    hit = [p for p in never_prefixes if name.upper().startswith(str(p).upper())]
    if hit:
        why.append(f"folder name '{name}' starts with '{hit[0]}' (check / test run or run of earlier code; letter case ignored)")
    for fam in families:
        p = os.path.join(run_dir, f"B4_end_to_end_{fam}.tsv")
        if not os.path.exists(p):
            why.append(f"{fam}: B4_end_to_end_{fam}.tsv not found in {run_dir}"); continue
        if not os.path.exists(os.path.join(run_dir, f"B4_copy_states_{fam}.tsv")):
            why.append(f"{fam}: B4_copy_states_{fam}.tsv not found (table of the L08 fix)")
        with open(p, encoding="utf-8") as f:
            head = next((l for l in f if not l.startswith("#")), "").rstrip("\n").split("\t")
        miss = [c for c in NEW_COLUMNS if c not in head]
        if miss:
            why.append(f"{fam}: columns absent from B4_end_to_end ({', '.join(miss)}): the fallbacks of a check run would be used")
        pj = os.path.join(run_dir, f"B4_run_info_{fam}.json"); v = None
        if os.path.exists(pj):
            try:
                with open(pj, encoding="utf-8") as fh:
                    v = json.load(fh).get("gfcgraph_version")
            except Exception:
                v = None
        vt = _version_tuple(v) if v is not None else None
        if vt is None or vt < tuple(min_gfcgraph):
            why.append(f"{fam}: gfcgraph_version of the run info = {v!r} (needs >= {'.'.join(map(str, min_gfcgraph))})")
        if REQUIRE_AUTHOR_SCHEME if require_author_scheme is None else require_author_scheme:          # review 2026-12-08 (root-rule verify, fix 5)
            sch = root_scheme_of_run(run_dir, fam)
            if sch != "author":
                why.append(f"{fam}: root scheme of the run = {sch}; the run of record needs the author's root rule (scheme token {AUTHOR_SCHEME_TOKEN} without +outgroup)")
            if vt is None or vt < MIN_GFCGRAPH_AUTHOR_SCHEME:
                why.append(f"{fam}: gfcgraph_version of the run info = {v!r} (the author's root rule needs >= {'.'.join(map(str, MIN_GFCGRAPH_AUTHOR_SCHEME))})")
    return why


def load_run(run_dir, fam, residual_fallback=RESIDUAL_COPIES_FALLBACK, eligibility=None):
    """-> (copies: list of dicts, one per catalogue copy; info: provenance, digests, fallbacks used)"""
    p = os.path.join(run_dir, f"B4_end_to_end_{fam}.tsv")
    com, rows = read_tsv(p)
    info = dict(family=fam, run_dir=os.path.abspath(run_dir), run_name=os.path.basename(os.path.normpath(run_dir)), table=p, table_md5=md5(p),
                n_rows=len(rows), fallbacks=[], columns_read=[])
    have = set(rows[0]) if rows else set()
    states = {}
    ps = os.path.join(run_dir, f"B4_copy_states_{fam}.tsv")
    if not set(NEW_COLUMNS) <= have and os.path.exists(ps):
        states = {r["copy_id"]: r for r in read_tsv(ps)[1]}
        info["copy_states_table"] = ps; info["copy_states_md5"] = md5(ps)
    new = {c: (c in have or (states and c in next(iter(states.values())))) for c in NEW_COLUMNS}
    info["columns_read"] = [c for c in NEW_COLUMNS if new[c]]
    res_groups, kind_unknown = set(), False
    if not new["group_kind"]:
        listed = []
        if residual_fallback and os.path.exists(residual_fallback):
            listed = [r for r in read_tsv(residual_fallback)[1] if r["family"] == fam and r["level"] == PRIMARY_LEVEL]
        fit = residual_list_fit(rows, listed)
        info["residual_list_fit"] = {k: v for k, v in fit.items() if k != "groups"}
        if listed and fit["fits"]:
            res_groups = fit["groups"]
            info["fallbacks"].append(f"group_kind absent in the run tables: residual groups = the {len(res_groups)} groups whose member sets match {os.path.basename(residual_fallback)} "
                                     f"(md5 {md5(residual_fallback, 8)}; {len(listed)} listed copies, family {fam}, level {PRIMARY_LEVEL}; fit checked: every group that holds a listed copy is made "
                                     "only of listed copies of one listed group, sizes agree); singleton = a group with one copy in the table; else hog")
        else:
            kind_unknown = True
            info["fallbacks"].append("GROUP KIND UNKNOWN IN THIS RUN: group_kind is absent from the run tables and the residual list " +
                                     (f"{os.path.basename(residual_fallback)} does NOT fit the member sets of this run ({fit['reason']})" if listed else "was not found") +
                                     ". Every group has kind 'unknown' (a class of its own): no group of this run may be read as hog, singleton or as one ancestral gene (decision 39) {data version}")
    for c in ("assignment_state", "assignment_cause", "reason_code", "discovery_source"):
        if not new[c]:
            info["fallbacks"].append({"assignment_state": "assignment_state absent: derived from tree_state / group_state of the same table (vocabulary of the L08 schema)",
                                      "assignment_cause": "assignment_cause absent: group_state of the same table where it names a cause, else empty",
                                      "reason_code": "reason_code absent: text of column 'reasons' of the eligibility table of the tree-input step (verbatim, not coded)",
                                      "discovery_source": "discovery_source absent: column evidence_sources of the same table"}[c])
    elig = {}
    pe = eligibility or ELIGIBILITY.format(fam=fam)
    if not eligibility and not os.path.exists(pe):               # 0.2.0: a family other than TRIM / CTL keeps its eligibility table in the tree-input folder of its definition
        try:
            from gfcgraph import families as _F
            pe = os.path.join(_F.results_dir(fam, "tree_inputs"), f"{fam}_eligibility.tsv")
        except Exception:
            pass
    if os.path.exists(pe):
        for r in read_tsv(pe)[1]:
            if r.get("copy_id") and r.get("reasons"):
                elig.setdefault(r["copy_id"], [])
                if r["reasons"] not in elig[r["copy_id"]]:
                    elig[r["copy_id"]].append(r["reasons"])
        info["eligibility_table"] = pe; info["eligibility_md5"] = md5(pe, 8)
    size = {}
    for r in rows:
        if r.get("group"):
            size[r["group"]] = size.get(r["group"], 0) + 1
    out = []
    for r in rows:
        s = states.get(r["copy_id"], {})
        get = lambda c: r[c] if c in r else s.get(c, "")
        grp = r.get("group", "")
        excluded = _truth(r["excluded_interval"])
        if new["group_kind"]:
            kind = get("group_kind")
        else:
            kind = "" if not grp else "unknown" if kind_unknown else "residual" if grp in res_groups else "singleton" if size[grp] == 1 else "hog"
        if new["assignment_state"]:
            astate = get("assignment_state")
        else:
            ts = r["tree_state"].lower()
            astate = ("leaf_excluded_from_assignment" if excluded and "leaf" in ts else "not_in_tree" if "not a tree input" in ts else
                      "analysis_not_completed" if "no tree delivered" in ts else "in_residual_group" if kind == "residual" else
                      "in_group_of_unknown_kind" if kind == "unknown" else "assigned_root_stable_group" if grp else "unresolved_after_analysis")
        cause = get("assignment_cause") if new["assignment_cause"] else (r["group_state"] if r["group_state"] not in ("", "assigned") else "")
        og = r.get("original_orthogroup", "")
        out.append(dict(
            copy_id=r["copy_id"], hap=r["hap"], chrom=r["chrom"], start=int(r["start"]), end=int(r["end"]), strand=r["strand"],
            gene_id=r.get("gene_id", ""), description=r.get("description", ""), copy_class=r["copy_class"], n_sources=r.get("n_sources", ""),
            copy_flags=r.get("flags", ""), membership_state=r["membership_state"], membership_reason=r.get("membership_reason", ""),
            excluded=excluded, rejected=r["membership_state"] == "rejected",
            in_universe=not excluded, annotated=r["copy_class"] == ANNOTATED,
            og=og, og_revised=r.get("revised_group", ""), revised_change=r.get("revised_change", ""),
            hog=grp, hog_kind=kind, hog_flags=get("group_flags") if new["group_flags"] else ("residual_list_of_the_check_run" if kind == "residual" else ""),
            hog_parent=r.get("group_N0", ""), hog_stability=r.get("group_stability", ""), hog_stability_by_scores=get("group_stability_by_scores"),
            scheme=r.get("group_scheme", ""), level=r.get("group_level", "") or PRIMARY_LEVEL, subset_id=r.get("subset_id", ""),
            tree_state=r["tree_state"], group_state=r["group_state"], assignment_state=astate, assignment_cause=cause,
            reason_code=get("reason_code") if new["reason_code"] else "", reason_text=" | ".join(elig.get(r["copy_id"], [])) or r.get("reason_recorded_text", ""),
            discovery_source=get("discovery_source") if new["discovery_source"] else r.get("evidence_sources", ""),
            residual_class=residual_class(og, bool(grp), r["tree_state"], r["group_state"], astate if new["assignment_state"] else ""),
            tree_axis=tree_axis(bool(grp), r["tree_state"], excluded),
            microsynteny_vs_group=r.get("microsynteny_vs_group", ""), pangene_partners=r.get("genespace_pangene_partners", ""),
            partner_groups=r.get("partner_groups", ""), locus_class_b4=r.get("locus_class", ""), integrity="unknown"))
    info["identity"] = run_identity(run_dir, fam)                # what the run records about itself (W08): name / label fields, versions, md5
    pj = os.path.join(run_dir, f"B4_run_info_{fam}.json")
    if os.path.exists(pj):
        import json
        try:
            with open(pj, encoding="utf-8") as fh:
                j = json.load(fh)
            info["b4_run_info"] = {k: j.get(k, "not in the run info (run made before 2026-12-01)") for k in ("gfcgraph_version", "root_set", "residual_scope", "trees_dir")}
        except Exception as e:                                   # a run info that cannot be read is named, never guessed
            info["b4_run_info"] = {"state": f"not readable: {e}"}
    return out, info


def stage_filter(stage):
    """count stages (PROPOSAL mapping of the brief, section 3): annotated = annotated protein-coding copies; recovered = every
    copy of the view (annotated + pseudogene record + de novo model only + unannotated candidate, membership supported / candidate)"""
    if stage == "annotated":
        return lambda m: m["annotated"]
    if stage == "recovered":
        return lambda m: True
    raise ValueError(f"unknown count stage {stage} (annotated | recovered; 'reassessed' = recovered on the run of record)")

# -*- coding: utf-8 -*-
"""L88 Part 4: inventory of the cluster catalogue by family (no new analysis; stored tables and text dumps only).
One row per family label of the cluster table of the 500-kb rule (>= 3 members; clusters counted once: 312 Gar / 274 Mac).
Columns: tree of record, tree on a check run, cluster x group matrix figure, architecture entry, population layer, text; what is missing;
rank by the seven declared reasons of lane L75 and by gene count.
usage: python -B -X utf8 l88_clusters_pending.py
"""
import csv, os, re, collections, glob
csv.field_size_limit(10 ** 9)
WL = r"F:\data\_WL_GFC_SD_closure_2026-11-29"
OUT = os.path.join(WL, "L88_family_trees_for_SI", "RESULTS")
FLAGS = os.path.join(WL, r"L21_FC09_cluster_architecture\RESULTS\additions_fix_2026-12-01\run_L24_gap500kb_record\cluster_pattern_flags.tsv")
NAMED = os.path.join(WL, r"L21_FC09_cluster_architecture\RESULTS\additions_fix_2026-12-01\run_L24_gap500kb_record\named_loci_record.tsv")
T4B = os.path.join(WL, r"L46_orthogroup_first_cluster_universe\RESULTS\T4b_CATALOGUE_LABELS_with_their_orthogroups_2026-12-01.tsv")
L75 = os.path.join(WL, r"L75_find_deep_dive_families_by_declared_reason\RESULTS\CANDIDATES_by_reason_2026-12-02.tsv")
DUMPS = {"MS_v250": os.path.join(WL, r"L85_appendum_recount\RESULTS\doc_text\MS_v250_paras.tsv"),
         "SI_newest": os.path.join(WL, r"L85_appendum_recount\RESULTS\doc_text\SI_newest_paras.tsv"),
         "short_newest": os.path.join(WL, r"L85_appendum_recount\RESULTS\doc_text\short_newest_paras.tsv")}
UNITS = {"TRIM": (["GFC007", "GFC008", "GFC009"], ["GFC036", "GFC056", "GFC094"]),
         "CTL": (["GFC003", "GFC005"], ["GFC029", "GFC041", "GFC048", "GFC060", "GFC098", "GFC114", "GFC130"]),
         "NLR": (["GFC012", "GFC015"], [])}     # L08 code\families\<FAM>.family.json: catalogue.unit_labels / related_labels


# fix round b: symbols and synonyms per label (substring of the label name -> terms looked for in the text; tier 'family' = a word for a wider family)
SYNONYMS = [("trim16", ["TRIM16", "TRIM16-like", "TRIM-16"], "synonym"), ("isg15", ["ubiquitin/ISG15 ligase", "ISG15 ligase", "TRIM25"], "synonym"), ("trim39", ["TRIM39", "TRIM39-like"], "synonym"),
            ("trim35", ["TRIM35", "TRIM35-like"], "synonym"), ("cd209", ["CD209"], "synonym"), ("cd276", ["CD276"], "synonym"),
            ("class histocompatibility", ["MHC class I", "MHC class II", "MHC", "major histocompatibility"], "synonym"), ("olfactory receptor", ["olfactory receptor"], "synonym"),
            ("odorant receptor", ["odorant receptor", "olfactory receptor"], "synonym"), ("hemoglobin", ["haemoglobin", "hemoglobin"], "synonym"), ("toll-like", ["Toll-like receptor", "TLR"], "synonym"),
            ("perforin", ["perforin"], "synonym"), ("imap", ["GIMAP"], "synonym"), ("nacht", ["NLR", "NACHT-LRR-PYD", "NACHT"], "synonym"), ("nlr card", ["NLR-CARD", "NLR"], "synonym"),
            ("c-type lectin", ["C-type lectin", "CTL"], "synonym"), ("aerolysin", ["aerolysin"], "synonym"), ("hatching enzyme", ["hatching enzyme"], "synonym"), ("trace amine", ["TAAR"], "synonym"),
            ("myoglobin", ["myoglobin"], "synonym"), ("histone", ["histone"], "family"), ("butyrophilin", ["butyrophilin"], "family"), ("chemokine", ["chemokine"], "family"), ("cd22", ["CD22", "Siglec"], "family"),
            ("lectin", ["lectin"], "family"), ("zinc finger", ["zinc-finger", "zinc finger"], "family"), ("interferon", ["interferon"], "family"), ("immunoglobulin", ["immunoglobulin"], "family"),
            ("trim", ["TRIM"], "family"), ("tripartite", ["TRIM", "tripartite motif"], "family")]


def read(path):
    with open(path, encoding="utf8", newline="") as fh:
        rows = [r for r in csv.reader((l for l in fh if not l.startswith("#")), delimiter="\t")]
    return [dict(zip(rows[0], r + [""] * (len(rows[0]) - len(r)))) for r in rows[1:]]


def main():
    flags = read(FLAGS)
    once = [r for r in flags if r["counted_once"] == "True"]
    n_once = collections.Counter(r["hap"] for r in once)
    fam = collections.OrderedDict()
    for r in flags:
        f = fam.setdefault(r["family_id"], {"name": r["family_name"], "cl": collections.Counter(), "mem": collections.Counter(), "cl_all": collections.Counter(), "shape": 0, "largest": collections.Counter()})
        f["cl_all"][r["hap"]] += 1
        if r["counted_once"] == "True":
            f["cl"][r["hap"]] += 1; f["mem"][r["hap"]] += int(r["n_members"]); f["shape"] += r["in_shape_model"] == "True"
            f["largest"][r["hap"]] = max(f["largest"][r["hap"]], int(r["n_members"]))
    named = collections.defaultdict(set)
    for r in read(NAMED):
        if r["family_id"]: named[r["family_id"]].add(r["named_locus"])
    t4 = {}
    for r in read(T4B):
        if r["orthogroup_run"] != "OF17": continue
        m = re.search(r"\[(GFC\d+)\]", r["catalogue_label"])
        if m: t4[m.group(1)] = r
    cand = read(L75)
    norm = lambda x: " " + re.sub(r"[^a-z0-9]+", " ", x.lower()).strip() + " "      # letters and digits only: 'NACHT-LRR-PYD' = 'nacht lrr pyd'
    dumps = {k: [norm(l.split("\t", 1)[1] if "\t" in l else l) for l in open(p, encoding="utf8")][1:] for k, p in DUMPS.items()}

    def short_key(name):
        k = name.lower()
        for suf in (" domain-containing", "-containing", " domain", "-like protein", "-like", " protein"):
            k = k.replace(suf, "")
        return re.sub(r"\s+", " ", k).strip()

    nlr_index = sorted(f for f in glob.glob(os.path.join(OUT, "SuppFig_tree_NLR_checkrun_INDEX_*.tsv")) if not f.endswith("_b.tsv"))
    nlr_pages = len(read(nlr_index[0])) if nlr_index else 0
    trim_pages = len(read(os.path.join(OUT, "SuppFig_tree_TRIM_INDEX_2026-12-02.tsv")))
    ctl_pages = len(read(os.path.join(OUT, "SuppFig_tree_CTL_INDEX_2026-12-02.tsv")))
    rows = []
    for gid, f in fam.items():
        name = f["name"]; t = t4.get(gid, {})
        ogs = {m.group(1): int(m.group(2)) for m in re.finditer(r"(OG\d{7}): (\d+)", t.get("orthogroups", ""))}
        # ---- (i) / (ii) trees
        tree_rec = "no"; tree_chk = "no"; matrix = "no"; pop = "no"; other_tree = ""
        if gid in UNITS["TRIM"][0]:
            tree_rec = f"yes: TRIM family unit, {trim_pages} subset trees of record (gfcgraph 0.7.1), L88 SuppFig_tree_TRIM (draft); 84 copies of the unit in subsets not yet analysed"
            matrix = "yes: [NEW: Supplementary Fig. HOG-M] part 1 (draft)"; pop = "yes: TRIM16-like locus, per-fish copies (the only population layer)"
        elif gid in UNITS["CTL"][0]:
            tree_rec = f"yes: C-type lectin unit, {ctl_pages} subset trees of record (gfcgraph 0.7.1), L88 SuppFig_tree_CTL (draft); 114 copies of the unit in subsets not yet analysed"
            matrix = "yes: [NEW: Supplementary Fig. HOG-M] part 2 (draft)"
        elif gid in UNITS["TRIM"][1]: tree_rec = "no (related label of the TRIM unit: not a unit label of the run of record)"
        elif gid in UNITS["CTL"][1]: tree_rec = "no (related label of the C-type lectin unit: not a unit label of the run of record)"
        if gid in UNITS["NLR"][0]:
            tree_chk = (f"yes: {nlr_pages} subset trees, check run, gfcgraph 0.7.5, not of record (L88 SuppFig_tree_NLR_checkrun); partly: 9 of the 12 priority-1 subsets; NLR_S01 (holds the LG12 cluster orthogroups OG0000412 + OG0000177) and NLR_S02 (both Galaxy jobs, not submitted) and NLR_S09 (no tree possible) are without a tree; 23 priority-2 subsets not planned" if nlr_pages else "no: NLR subsets defined (35; gfcgraph 0.7.5), trees not run")
        if "aerolysin" in name.lower(): other_tree = "Extended Data Fig. R-AER B: orthogroup tree (OG0000253 + OG0021159), midpoint-rooted; not a tree-group run"
        if "interferon" in name.lower() and "induced" not in name.lower(): other_tree = "interferon ligand tree of inversion A7 (lane _inv_functional_NLR, Supp. Fig. F-S10 of 3 Nov; not a tree-group run; check placement)"
        # ---- (iv) architecture
        arch = f"yes: {f['cl']['Gar'] + f['cl']['Mac']} clusters with flags ({f['shape']} in the descriptor model)" if (f["cl"]["Gar"] + f["cl"]["Mac"]) else "no cluster counted once (second label of a locus or masked)"
        if named.get(gid): arch += "; named locus: " + ", ".join(sorted(named[gid]))
        # ---- (vi) text
        key = short_key(name)
        # fix round b (verifier claim 9b): the full name is matched from a word start and may be followed by a plural s (no trailing space asked);
        # British spellings; gene symbols and synonyms per label (SYNONYMS); family-level words are kept apart (a weaker match)
        def count(term):
            pat = re.compile(" " + re.escape(norm(term).strip()) + r"(s|es)? ")
            return {k: sum(1 for p in d if pat.search(p)) for k, d in dumps.items()}
        variants = [name] + ([name.replace("hemoglobin", "haemoglobin")] if "hemoglobin" in name else [])
        hits = {k: sum(count(v)[k] for v in variants) for k in dumps}
        hits_k = ({k: sum(count(short_key(v))[k] for v in variants) for k in dumps}) if len(key) >= 5 else {k: "" for k in dumps}
        syn_hits = []; fam_hits = []
        for sub, syns, tier in SYNONYMS:
            if sub in name.lower():
                for sy in syns:
                    c_ = count(sy)
                    if any(c_.values()): (syn_hits if tier == "synonym" else fam_hits).append(f"{sy} ({c_['MS_v250']} / {c_['SI_newest']} / {c_['short_newest']})")
        by = []
        if any(hits.values()): by.append("full label name")
        if any(v for v in hits_k.values() if v != ""): by.append("label name without -like / domain / containing / protein")
        if syn_hits: by.append("symbol or synonym: " + "; ".join(syn_hits))
        if fam_hits and not by: by.append("family-level word only: " + "; ".join(fam_hits))
        elif fam_hits: by.append("family-level word: " + "; ".join(fam_hits))
        in_text = bool(by)
        # ---- L75 declared reasons
        reasons = []
        for c in cand:
            cogs = re.findall(r"OG\d{7}", c["orthogroup"]); cg = re.findall(r"GFC\d{3}", c["orthogroup"] + " " + c["name"])
            hit = [o for o in cogs if ogs.get(o, 0) >= 3]
            if gid in cg or hit:
                rs = c["reason"].split(" ", 1)[0]
                how = "label named" if gid in cg else "; ".join(f"{o}: {ogs[o]} members of the label" for o in hit)
                reasons.append((rs, c["rank"], how, c["state"][:60]))
        reasons.sort()
        best = reasons[0][0] if reasons else ""
        missing = []
        if tree_rec.startswith("no") and tree_chk.startswith("no"): missing.append("tree")
        elif tree_rec.startswith("no"): missing.append("tree of record (check run only)")
        if matrix == "no": missing.append("cluster x group matrix figure")
        if arch.startswith("no"): missing.append("architecture entry")
        if pop == "no": missing.append("population layer")
        if not in_text: missing.append("text (not found by name)")
        elif by[0].startswith("family-level word only"): missing.append("text (family-level word only)")
        rows.append({"family_id": gid, "family_name": name,
                     "clusters_Gar_counted_once": f["cl"]["Gar"], "clusters_Mac_counted_once": f["cl"]["Mac"],
                     "clusters_Gar_all_rows": f["cl_all"]["Gar"], "clusters_Mac_all_rows": f["cl_all"]["Mac"],
                     "members_in_clusters_Gar": f["mem"]["Gar"], "members_in_clusters_Mac": f["mem"]["Mac"],
                     "largest_cluster_Gar": f["largest"]["Gar"], "largest_cluster_Mac": f["largest"]["Mac"],
                     "catalogue_members_Gar": t.get("members_Gar", ""), "catalogue_members_Mac": t.get("members_Mac", ""),
                     "n_orthogroups_OF17": t.get("n_orthogroups", ""), "largest_orthogroups": "; ".join(f"{o}: {n}" for o, n in list(ogs.items())[:3]),
                     "i_tree_of_record": tree_rec, "ii_tree_on_check_run": tree_chk, "other_tree_figure_outside_the_group_runs": other_tree,
                     "iii_cluster_x_group_matrix_figure": matrix, "iv_architecture_entry": arch, "v_population_layer": pop,
                     "vi_text_paragraphs_with_full_name (MS_v250 / SI_newest / short_newest)": f"{hits['MS_v250']} / {hits['SI_newest']} / {hits['short_newest']}",
                     "vi_text_search_key": key, "vi_text_paragraphs_with_key (MS / SI / short)": f"{hits_k['MS_v250']} / {hits_k['SI_newest']} / {hits_k['short_newest']}",
                     "vi_in_text": ("yes" if (in_text and not by[0].startswith("family-level word only")) else "family-level word only" if in_text else "not found by name"),
                     "vi_matched_by (paragraphs MS / SI / short)": " | ".join(by),
                     "missing": "; ".join(missing) if missing else "none of the six",
                     "L75_declared_reasons": " | ".join(f"{r[0]} rank {r[1]} ({r[2]}; L75 state: {r[3]})" for r in reasons),
                     "L75_best_reason": best, "_genes": f["mem"]["Gar"] + f["mem"]["Mac"]})
    # ---- ranks among the families with something missing other than the population layer alone
    def needs(r): return r["missing"] not in ("none of the six",)
    by_genes = sorted(rows, key=lambda r: -r["_genes"])
    for i, r in enumerate(by_genes, 1): r["rank_by_genes_in_clusters"] = i
    with_reason = sorted([r for r in rows if r["L75_best_reason"]], key=lambda r: (r["L75_best_reason"], -r["_genes"]))
    for i, r in enumerate(with_reason, 1): r["rank_by_declared_reason"] = i
    for r in rows: r.setdefault("rank_by_declared_reason", "")
    rows.sort(key=lambda r: (r["rank_by_declared_reason"] == "", r["rank_by_declared_reason"] if r["rank_by_declared_reason"] != "" else 0, r["rank_by_genes_in_clusters"]))
    for r in rows: r["genes_in_clusters_Gar_plus_Mac"] = r.pop("_genes")
    path = os.path.join(OUT, "CLUSTERS_pending_2026-12-02_b.tsv")
    n_tree = sum(1 for r in rows if r["i_tree_of_record"].startswith("yes")); n_chk = sum(1 for r in rows if r["ii_tree_on_check_run"].startswith("yes"))
    n_txt = sum(1 for r in rows if r["vi_in_text"] == "yes"); n_fam_only = sum(1 for r in rows if r["vi_in_text"] == "family-level word only"); n_reason = sum(1 for r in rows if r["L75_best_reason"])
    head = [f"# L88 Part 4 (2026-12-02): inventory, not new analysis. One row per family label of the cluster table of the 500-kb rule (>= 3 members); source {FLAGS}",
            f"# clusters counted once: Gar {n_once['Gar']} / Mac {n_once['Mac']} (all rows of the table: {len(flags)}); family labels: {len(rows)}. Catalogue before its freeze; architecture settings are proposals (gfcarch 0.2.1).",
            f"# with a tree of record: {n_tree} labels (TRIM unit GFC007-009, C-type lectin unit GFC003 + GFC005); with a tree on a check run only: {n_chk}; named in a text dump: {n_txt} (+ {n_fam_only} by a family-level word only); matched to an L75 declared-reason candidate: {n_reason}.",
            "# (v) population layer = per-fish copies; only the TRIM16-like locus has one. Read depth of 30 fish for the aerolysin array (Extended Data Fig. R-AER E) is another kind of layer and is not counted here.",
            "# FIX ROUND b (2026-12-02, verifier claim 9b): text match redone: full name from a word start with an optional plural s; British spelling (haemoglobin); gene symbols and synonyms per label (list SYNONYMS in the script); column vi_matched_by says which term matched and in how many paragraphs; a label found by a family-level word only (e.g. 'chemokine', 'lectin') is kept apart; 'not found by name' is not 'absent from the text'. The first-round table CLUSTERS_pending_2026-12-02.tsv is unchanged.",
            "# (vi) text = paragraphs of the three dumps of L85 (MS v250, newest SI, newest short) that contain the full label name / the search key (label without '-like', 'domain', 'containing', 'protein'); punctuation and case are ignored ('NACHT-LRR-PYD' = 'nacht lrr pyd'); the key is matched from a word start and can match longer words: read its count as an upper bound.",
            "# L75 match: the label is named in a candidate row (GFC id) or holds >= 3 members of a candidate orthogroup (OF17; L46 table T4b). Reasons R1-R7 = L75 DEFINITIONS_declared_reasons_2026-12-02.md. A match says the label overlaps a candidate, not that the reason is supported.",
            "# order of rows: labels with an L75 reason first (R1 to R7, then genes in clusters), then the others by genes in clusters (Gar + Mac members of clusters counted once)."]
    with open(path, "w", encoding="utf8", newline="") as fh:
        fh.write("\n".join(head) + "\n")
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
    print("\n".join(head)); print(path, len(rows))
    print(collections.Counter(r["missing"] for r in rows).most_common(8))


if __name__ == "__main__":
    main()

"""Phase 6 of the NLR follow-up (2026-12-07): audit of the family definition GFC012 + GFC015 (an open author PROPOSAL; it stays a proposal).
    python -B -X utf8 p6_family_definition_audit.py <levels_per_copy_NLR table (0.2.1)> <B4 run folder> <P1 folder> <P3 folder> <P5 folder> <out folder>

Reads tables only. The definition is compared with (a) the unit labels of the membership table, (b) the description of the gene record,
(c) the domain architecture of the model protein (phase 5; one scan method), (d) genomic copies after removing duplicate placements and
overlapping records. Alternative definitions are then applied as FILTERS on the copies, and the key numbers of phases 0-5 are recounted
on the retained copies. Trees, orthogroups, HOG layers and pairwise similarities are NOT recomputed: a retained copy keeps its values;
a definition that changes the input set of a tree would need new trees (not done). No definition is chosen here."""
import collections, csv, os, re, statistics, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True
import p1_tree_evidence as P1
FX = os.path.dirname(P1.DOM)


def desc_class(d):
    x = d.lower()
    if "no description" in x or not x.strip():
        return "no description recorded"
    if re.search(r"zinc finger|znf", x):
        return "zinc finger protein (description)"
    if "nynrin" in x:
        return "NYNRIN-like (description)"
    if "k02a2.6" in x:
        return "K02A2.6-like (description)"
    if "c12orf56" in x:
        return "C12orf56-like (description)"
    if re.search(r"nlr|nacht|nod\d|nucleotide-binding oligomerization|ciita|nwd\d|nlrx|nlrc|nlrp", x):
        return "description names an NLR-type protein"
    return "other description"


def main():
    levp, b4dir, p1, p3, p5, out = sys.argv[1:7]; os.makedirs(out, exist_ok=True)
    lev = P1.rd(levp); row = {r["copy_id"] for r in P1.rd(P1.ROW)}
    dom = {r["copy_id"]: r for r in P1.rd(os.path.join(p5, "P5_domains_per_copy_2026-12-07.tsv"))}
    alnp = os.path.join(p5, "P5_domain_alignment_unscanned_proteins_2026-12-07.tsv")
    aln = {(r["copy_id"], r["domain_class"]): r["state"] for r in P1.rd(alnp)} if os.path.exists(alnp) else {}
    prov = {r["group"]: r for r in P1.rd(os.path.join(b4dir, "B4_group_provenance_NLR.tsv")) if r["level_is_primary"] == "yes"}
    pairs = P1.rd(os.path.join(p1, "P1_supported_sister_pairs_2026-12-07.tsv"))
    cause = {r["copy_id"]: r for r in P1.rd(os.path.join(p1, "P1_LG12_per_record_causes_2026-12-07.tsv"))}
    near = {r["copy_id"]: r for r in P1.rd(os.path.join(p3, "P3_nearest_neighbours_LG12_2026-12-07.tsv"))} if os.path.exists(os.path.join(p3, "P3_nearest_neighbours_LG12_2026-12-07.tsv")) else {}
    units = collections.defaultdict(set); mrule = collections.defaultdict(set); mint = collections.defaultdict(list)
    for r in P1.rd(os.path.join(FX, "membership_genome.cut.tsv")):
        if r.get("chrom") and r.get("start"):
            mint[(r["hap"], r["chrom"])].append((int(r["start"]), int(r["end"]), r["gid"]))
    span = {}                                                     # genomic span of the LG12 row per haplotype: first start to last end of its records
    for r in lev:
        if r["copy_id"] in row:
            k = (r["hap"], r["chrom"]); a, b = span.get(k, (10**12, 0)); span[k] = (min(a, int(r["start"])), max(b, int(r["end"])))
    for r in P1.rd(os.path.join(FX, "membership_genome.cut.tsv")):
        units[(r["hap"], r["gid"])].add(r["gfc_id"]); mrule[(r["hap"], r["gid"])].add(r["rule"])
    base_gene = lambda r: re.sub(r"_\d+$", "", r["gene_id"])
    use = [r for r in lev if r["count_eligible"] == "yes" or r["copy_id"] in row]
    # ---- duplicate placements and overlapping records (count-eligible copies)
    elig = [r for r in lev if r["count_eligible"] == "yes"]
    shared = collections.Counter(r["panel_protein_id"] for r in elig if r["panel_protein_id"].startswith(("Cgari", "Cmacr")))
    ov = {}; cid = 0
    for key in sorted({(r["hap"], r["chrom"]) for r in elig}):
        rs = sorted((r for r in elig if (r["hap"], r["chrom"]) == key), key=lambda r: (int(r["start"]), int(r["end"]))); end = -1
        for r in rs:
            if int(r["start"]) > end:
                cid += 1
            ov[r["copy_id"]] = cid; end = max(end, int(r["end"]))
    ovn = collections.Counter(ov.values())
    per = []
    for r in sorted(use, key=lambda x: (x["hap"], x["chrom"], int(x["start"]))):
        d = dom.get(r["copy_id"], {}); u = units.get((r["hap"], r["gene_id"])) or units.get((r["hap"], base_gene(r))) or set()
        nacht = d.get("NACHT__any_member_database", "not assessed"); core = [cl for cl in ("NACHT", "FISNA", "LRR", "PYD", "CARD") if d.get(f"{cl}__any_member_database") == "yes"]
        sp_ = span.get((r["hap"], r["chrom"])); inspan = bool(sp_) and int(r["start"]) >= sp_[0] and int(r["end"]) <= sp_[1]
        mo = sorted({g for a, b, g in mint.get((r["hap"], r["chrom"]), []) if a <= int(r["end"]) and int(r["start"]) <= b}) if not u else []
        per.append(dict(copy_id=r["copy_id"], hap=r["hap"], chrom=r["chrom"], start=r["start"], end=r["end"], on_LG12_row="yes" if r["copy_id"] in row else "no",
                        position_relative_to_the_LG12_row="on the row" if r["copy_id"] in row else "inside the genomic span of the row, not on the row" if inspan else "outside the genomic span of the row",
                        interval_overlaps_a_member_gene_of_the_membership_table=("; ".join(mo) if mo else "no") if not u else "not applicable: gene in the membership table", tree_group_kind=r.get("tree_group_kind", ""), count_eligible=r["count_eligible"], copy_class=r["copy_class"], membership_state=r["membership_state"],
                        gene_id=r["gene_id"], description=r["description"], description_class=desc_class(r["description"]),
                        unit_labels_of_the_membership_table=" + ".join(sorted(u)) or "gene not in the membership table (copy added by another route)", in_both_units="yes" if len(u) > 1 else "no",
                        membership_rule="; ".join(sorted(mrule.get((r["hap"], r["gene_id"])) or mrule.get((r["hap"], base_gene(r))) or [])) or "not recorded", OG=r["OG"],
                        domain_state=d.get("domain_state", "not assessed"), architecture_class=d.get("architecture_class", "not assessed"), NACHT_row=nacht, n_NLR_class_domains=len(core) if d.get("protein", "none") != "none" else "not assessed",
                        NACHT_segment_by_alignment_DIFFERENT_METHOD=aln.get((r["copy_id"], "NACHT"), "not applicable: scanned protein" if nacht in ("yes", "no row") else "not assessed: no protein to align"),
                        short_protein=d.get("short_protein", "not assessed"), model_protein_length=d.get("protein_length", "no protein"),
                        placements_sharing_the_panel_protein=shared.get(r["panel_protein_id"], 0) or "no panel protein", overlap_cluster=ov.get(r["copy_id"], "not count-eligible"),
                        records_in_the_overlap_cluster=ovn.get(ov.get(r["copy_id"]), "not count-eligible"), tree_group=r["tree_group"], state_class_LG12=cause[r["copy_id"]]["state_class"] if r["copy_id"] in cause else "not on the LG12 row"))
    assessable = lambda x: x["NACHT_row"] in ("yes", "no row")
    DEFS = collections.OrderedDict([
        ("A0 proposal GFC012 + GFC015 as catalogued", lambda x: True),
        ("A1 without the copies described as zinc finger proteins", lambda x: x["description_class"] != "zinc finger protein (description)"),
        ("A2 without the copies described as NYNRIN-like, K02A2.6-like or C12orf56-like", lambda x: x["description_class"] not in ("NYNRIN-like (description)", "K02A2.6-like (description)", "C12orf56-like (description)")),
        ("A3 without the copies with no description recorded", lambda x: x["description_class"] != "no description recorded"),
        ("A4 without A1 + A2 + A3", lambda x: x["description_class"] in ("description names an NLR-type protein", "other description")),
        ("C1 description names an NLR-type protein", lambda x: x["description_class"] == "description names an NLR-type protein"),
        ("B1 NACHT row required; copies without a scanned protein dropped", lambda x: x["NACHT_row"] == "yes"),
        ("B2 NACHT row required where a scanned protein exists; copies without a scanned protein kept as not assessable", lambda x: x["NACHT_row"] == "yes" or not assessable(x)),
        ("B3 any NLR-class row (NACHT, FISNA, LRR, PYD, CARD) where a scanned protein exists; copies without a scanned protein kept as not assessable", lambda x: not assessable(x) or (x["n_NLR_class_domains"] not in ("not assessed", 0))),
        ("B5 NACHT row (scan) or NACHT segment found by alignment (different method, for proteins excluded from the scan input; the two counted apart); other copies dropped",
         lambda x: x["NACHT_row"] == "yes" or x["NACHT_segment_by_alignment_DIFFERENT_METHOD"] == "segment found by alignment"),
        ("B4 NACHT row and at least 200 residues; copies without a scanned protein dropped", lambda x: x["NACHT_row"] == "yes" and str(x["model_protein_length"]).isdigit() and int(x["model_protein_length"]) >= 200),
    ])
    for x in per:
        for k, f in DEFS.items():
            x["in_" + k.split(" ")[0]] = "yes" if f(x) else "no"
    H = ["levels table: " + levp, "family definition NLR (GFC012 + GFC015) is an open author PROPOSAL and stays one; this table audits it and chooses nothing. No gain or loss of a copy is inferred.",
         "description_class is read from the description of the gene record (annotation text, not evidence of function). Domain columns: phase 5 (model protein of the copy; InterProScan 5.78-109.0 genome-wide table; one method). "
         "'not assessed' = no scanned protein for the copy (no gene model, or gene record without a protein in the scan input).",
         "overlap_cluster = count-eligible copies of one haplotype whose intervals overlap by at least 1 bp (chained). placements_sharing_the_panel_protein = count-eligible copies with the same panel protein.",
         "NACHT_segment_by_alignment_DIFFERENT_METHOD: alignment to NACHT segments of scanned family proteins (phase 5 table P5_domain_alignment_unscanned_proteins), only for proteins excluded from the scan input; it is never pooled into NACHT_row.",
         "description_class rule, first match on the lower-case description: 'no description' or empty -> no description recorded; regex 'zinc finger|znf' -> zinc finger; 'nynrin'; 'k02a2.6'; 'c12orf56'; "
         "regex 'nlr|nacht|nod[0-9]|nucleotide-binding oligomerization|ciita|nwd[0-9]|nlrx|nlrc|nlrp' -> description names an NLR-type protein; else other description. "
         "Consequences {definition}: 'class II MHC transactivator' (CIITA written out; 2 copies) falls in 'other description'; 'NACHT and WD repeat domain-containing' (NWD1 / NWD2) counts as NLR-type through 'nacht'.",
         "alternative definitions (columns in_A0 ... in_B5): " + " | ".join(DEFS)]
    P1.wr(os.path.join(out, "P6_family_audit_per_copy_2026-12-07.tsv"), per, H + ["rows: every count-eligible copy and every record of the LG12 row"])
    el = [x for x in per if x["count_eligible"] == "yes"]
    # ---- cross tables
    ct = []
    for (a, b), n in sorted(collections.Counter((x["description_class"], x["architecture_class"]) for x in el).items(), key=lambda kv: (kv[0][0], -kv[1])):
        s = [x for x in el if x["description_class"] == a and x["architecture_class"] == b]
        ct.append(dict(description_class=a, architecture_class=b, n_copies=n, n_Gar=sum(x["hap"] == "Gar" for x in s), n_Mac=sum(x["hap"] == "Mac" for x in s), n_on_LG12_row=sum(x["on_LG12_row"] == "yes" for x in s),
                       orthogroups="; ".join(f"{k}: {v}" for k, v in sorted(collections.Counter(x["OG"][:40] for x in s).items(), key=lambda kv: (-kv[1], kv[0]))[:6])))
    P1.wr(os.path.join(out, "P6_description_by_architecture_2026-12-07.tsv"), ct, H + ["count-eligible copies by description class and domain architecture class"])
    un = []
    for k, n in sorted(collections.Counter((x["unit_labels_of_the_membership_table"], x["description_class"]) for x in el).items()):
        s = [x for x in el if (x["unit_labels_of_the_membership_table"], x["description_class"]) == k]
        un.append(dict(unit_labels=k[0], description_class=k[1], n_copies=n, n_Gar=sum(x["hap"] == "Gar" for x in s), n_Mac=sum(x["hap"] == "Mac" for x in s), n_with_NACHT_row=sum(x["NACHT_row"] == "yes" for x in s),
                       n_without_NACHT_row=sum(x["NACHT_row"] == "no row" for x in s), n_not_assessed=sum(not assessable(x) for x in s)))
    P1.wr(os.path.join(out, "P6_units_by_description_2026-12-07.tsv"), un, H + ["count-eligible copies by unit label of the membership table and description class (overlapping membership = a gene listed under both units)"])
    dd = []
    for h in ("Gar", "Mac"):
        s = [x for x in el if x["hap"] == h]; cl = collections.Counter(x["overlap_cluster"] for x in s)
        dd.append(dict(hap=h, n_count_eligible_copies=len(s), n_overlap_clusters=len(cl), n_copies_in_a_cluster_of_more_than_one=sum(v for v in cl.values() if v > 1), n_clusters_of_more_than_one=sum(1 for v in cl.values() if v > 1),
                       n_copies_after_one_per_overlap_cluster=len(cl), n_copies_sharing_a_panel_protein=sum(1 for x in s if x["placements_sharing_the_panel_protein"] not in ("no panel protein", 1)),
                       n_panel_proteins_shared=len({r["panel_protein_id"] for r in elig if r["hap"] == h and shared.get(r["panel_protein_id"], 0) > 1}),
                       n_copies_with_a_gene_in_both_units=sum(x["in_both_units"] == "yes" for x in s), n_copies_gene_not_in_the_membership_table=sum(x["unit_labels_of_the_membership_table"].startswith("gene not") for x in s),
                       n_short_proteins=sum(x["short_protein"].startswith("yes") for x in s), n_without_a_scanned_protein=sum(not assessable(x) for x in s)))
    P1.wr(os.path.join(out, "P6_deduplicated_copies_2026-12-07.tsv"), dd, H + ["duplicate placements, overlapping records, overlapping membership and short proteins among the count-eligible copies. Overlapping records are counted, not removed, in every other table."])
    # ---- position relative to the LG12 row and interval overlap with member genes
    ls = []
    for k in sorted({x["description_class"] for x in el}):
        s_ = [x for x in el if x["description_class"] == k]; i_ = [x for x in s_ if x["position_relative_to_the_LG12_row"].startswith("inside")]
        nm = [x for x in s_ if x["unit_labels_of_the_membership_table"].startswith("gene not")]; om = [x for x in nm if x["interval_overlaps_a_member_gene_of_the_membership_table"] != "no"]
        ls.append(dict(description_class=k, n_count_eligible_copies=len(s_), n_on_the_LG12_row=sum(x["on_LG12_row"] == "yes" for x in s_), n_inside_the_row_span_not_on_the_row=len(i_), inside_Gar=sum(x["hap"] == "Gar" for x in i_), inside_Mac=sum(x["hap"] == "Mac" for x in i_),
                       n_gene_not_in_the_membership_table=len(nm), n_of_those_overlapping_a_member_gene_interval=len(om), copies_inside_the_row_span_not_on_the_row="; ".join(x["copy_id"] for x in i_) or "none",
                       copies_overlapping_a_member_gene_interval="; ".join(f"{x['copy_id']} ({x['interval_overlaps_a_member_gene_of_the_membership_table']})" for x in om) or "none"))
    P1.wr(os.path.join(out, "P6_row_span_and_member_overlap_2026-12-07.tsv"), ls, H + [
        "genomic span of the LG12 row: " + "; ".join(f"{k[0]} {k[1]} {v[0]}-{v[1]}" for k, v in sorted(span.items())) + ". The row is a fixed list of records; a count-eligible copy can lie inside its span without being on it. "
        "The alternative definitions leave the numbers of the row unchanged where no record of the row is filtered: that follows from how the row is built and says nothing about the copies inside the span that are not on it.",
        "'gene not in the membership table' is a statement about the gene id; such a copy can overlap the interval of a member gene {definition}."])
    # ---- alternative definitions: recount on the retained copies
    by = {x["copy_id"]: x for x in per}; levof = {r["copy_id"]: r for r in lev}; res = []
    for k, f in DEFS.items():
        R = {x["copy_id"] for x in per if f(x)}; e = [x for x in el if x["copy_id"] in R]; lg = [x for x in per if x["on_LG12_row"] == "yes" and x["copy_id"] in R]
        ogs = collections.Counter(x["OG"] for x in e if not x["OG"].startswith(("not ", "unres")))
        grp = collections.defaultdict(list)
        for x in e:
            if not x["tree_group"].startswith(("not ", "unresolved", "excluded")):
                grp[x["tree_group"]].append(x)
        stable = lambda g: prov.get(g.split(" [")[0], {}).get("root_stable_under_full_root_set") == "yes"
        pr = [p for p in pairs if all(c in R for c in (p["Gar_copies"] + ";" + p["Mac_copies"]).split(";"))]
        ppair = [p for p in pr if {p["Gar_orthogroup"], p["Mac_orthogroup"]} == set(P1.PAIR)]
        sc = collections.Counter(x["state_class_LG12"] for x in lg)
        nn = [near[x["copy_id"]] for x in lg if x["copy_id"] in near]; nk = next((c for c in (nn[0] if nn else {}) if "nearest" in c and "haplotype" in c and "overall" in c), None)
        res.append(collections.OrderedDict([
            ("definition", k), ("n_count_eligible_copies", len(e)), ("n_Gar", sum(x["hap"] == "Gar" for x in e)), ("n_Mac", sum(x["hap"] == "Mac" for x in e)), ("n_copies_dropped", len(el) - len(e)),
            ("n_not_assessable_kept", sum(not assessable(x) for x in e)), ("n_retained_with_NACHT_row_scan", sum(x["NACHT_row"] == "yes" for x in e)),
            ("n_retained_with_NACHT_segment_by_alignment_different_method", sum(x["NACHT_segment_by_alignment_DIFFERENT_METHOD"] == "segment found by alignment" for x in e)), ("n_orthogroups_17_species_run", len(ogs)), ("n_copies_without_an_orthogroup", sum(x["OG"].startswith(("not ", "unres")) for x in e)),
            ("n_OG0000412", ogs.get("OG0000412", 0)), ("n_OG0000177", ogs.get("OG0000177", 0)),
            ("n_tree_groups_at_N12_with_a_retained_copy", len(grp)), ("n_copies_in_groups_of_kind_hog_stable_under_the_full_root_set", sum(1 for g, v in grp.items() if "[residual" not in g and stable(g) for x in v if x["tree_group_kind"] == "hog")),
            ("n_copies_in_singleton_groups_stable_under_the_full_root_set", sum(1 for g, v in grp.items() if "[residual" not in g and stable(g) for x in v if x["tree_group_kind"] != "hog")),
            ("n_copies_in_residual_groups", sum(len(v) for g, v in grp.items() if "[residual" in g)), ("n_Gar_Mac_sister_pairs_both_retained", len(pr)), ("n_supported_sister_pairs", sum(p["supported"] == "yes" for p in pr)),
            ("n_sister_pairs_OG0000412_x_OG0000177", len(ppair)), ("n_supported_OG0000412_x_OG0000177", sum(p["supported"] == "yes" for p in ppair)),
            ("LG12_row_records_retained", len(lg)), ("LG12_Gar", sum(x["hap"] == "Gar" for x in lg)), ("LG12_Mac", sum(x["hap"] == "Mac" for x in lg)),
            ("LG12_root_stable_tree_group", sc.get("root-stable tree group", 0)), ("LG12_residual_group", sum(v for c, v in sc.items() if c.startswith("residual"))), ("LG12_unresolved_no_group_at_N12", sum(v for c, v in sc.items() if c.startswith("unresolved"))),
            ("LG12_not_assessed_not_a_tree_input", sc.get("not assessed: not a tree input", 0)), ("LG12_not_assessed_no_tree", sc.get("not assessed: no tree for its subset", 0)),
            ("LG12_records_with_NACHT_row", sum(x["NACHT_row"] == "yes" for x in lg)), ("LG12_records_short_protein", sum(x["short_protein"].startswith("yes") for x in lg)),
            ("LG12_records_dropped", "; ".join(sorted(x["copy_id"] for x in per if x["on_LG12_row"] == "yes" and x["copy_id"] not in R)[:40]) or "none")]))
    P1.wr(os.path.join(out, "P6_alternative_definitions_2026-12-07.tsv"), res, H + [
        "one row per alternative definition, applied as a FILTER on the copies of the proposal. Trees, orthogroups and similarities are not recomputed: the values of a retained copy do not change, only the counts do. "
        "A definition that removes leaves of a tree could change that tree; new trees were not built.", "sister pairs = Gar-Mac sister pairs of the delivered ML trees (phase 1) with both copies retained. LG12 state classes as in P1_LG12_per_record_causes."])
    # ---- print
    print("count-eligible", len(el), "| description classes:", dict(collections.Counter(x["description_class"] for x in el)))
    print("LG12 row description classes:", dict(collections.Counter(x["description_class"] for x in per if x["on_LG12_row"] == "yes")))
    print("NACHT row (count-eligible):", dict(collections.Counter(x["NACHT_row"] for x in el)), "| LG12:", dict(collections.Counter(x["NACHT_row"] for x in per if x["on_LG12_row"] == "yes")))
    for c in ct:
        if c["n_copies"] >= 5:
            print("  ", c["description_class"][:38], "|", c["architecture_class"][:60], "|", c["n_copies"], "LG12", c["n_on_LG12_row"], "|", c["orthogroups"][:110])
    for d in dd:
        print(dict(d))
    print("inside the row span, not on the row:", sum(x["n_inside_the_row_span_not_on_the_row"] for x in ls), {x["description_class"][:14]: (x["inside_Gar"], x["inside_Mac"]) for x in ls}, "| not in membership table and overlapping a member gene:", sum(x["n_of_those_overlapping_a_member_gene_interval"] for x in ls), "of", sum(x["n_gene_not_in_the_membership_table"] for x in ls))
    for u in un:
        print("  unit", u["unit_labels"][:30], "|", u["description_class"][:38], "|", u["n_copies"], "NACHT", u["n_with_NACHT_row"], "no", u["n_without_NACHT_row"], "na", u["n_not_assessed"])
    for r in res:
        print(r["definition"][:60], "| n", r["n_count_eligible_copies"], f"({r['n_Gar']}/{r['n_Mac']})", "OGs", r["n_orthogroups_17_species_run"], "412/177", r["n_OG0000412"], r["n_OG0000177"], "| groups", r["n_tree_groups_at_N12_with_a_retained_copy"],
              "| pairs", r["n_Gar_Mac_sister_pairs_both_retained"], "sup", r["n_supported_sister_pairs"], "| LG12", r["LG12_row_records_retained"], f"({r['LG12_Gar']}/{r['LG12_Mac']})",
              "states", r["LG12_root_stable_tree_group"], r["LG12_residual_group"], r["LG12_unresolved_no_group_at_N12"], r["LG12_not_assessed_not_a_tree_input"], r["LG12_not_assessed_no_tree"])


if __name__ == "__main__":
    main()

"""Lane L104 step 7: CHECKS and SUMMARY tables.

    python -B checks_units.py

Each check re-reads the files (export copies.tsv, the tables of this lane, the two-cluster rerun, the test result table)."""
import collections
import glob
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import l104_paths as L                      # noqa: E402

RERUN = os.path.join(L.BIG, "rerun_two_clusters")
RERUN_IDS = ("TRIM-G06", "CTL-M15")
FLAG = re.compile(r"^[PSX]\d")


def main():
    ck, sm = [], []

    def add(check, ok, value, expected, detail=""):
        ck.append(dict(check=check, status="PASS" if ok else "FAIL", value=value, expected=expected, detail=detail))
        print(ck[-1]["status"], check, value, "|", detail[:200])
    per = L.read_tsv(os.path.join(L.RES, f"organisation_per_cluster_UNITS_{L.DATE}.tsv"))
    gp = collections.defaultdict(list)
    for r in L.read_tsv(os.path.join(L.RES, f"organisation_gene_path_UNITS_{L.DATE}.tsv")):
        gp[r["cluster_id"]].append(r)
    cl = [r for r in L.read_tsv(os.path.join(L.EXP_T, "clusters.tsv")) if r["organisation"].startswith("not_computed") and r["family_id"] in L.UNITS]
    ids = [r["cluster_id"] for r in cl]
    comp = sum(r["organisation"] == "computed" for r in per)
    reason = sum(r["organisation"] != "computed" and r["organisation_reason"] != "" for r in per)
    add("81 of 81 unit clusters have a row (computed) or a stated reason", len(per) == 81 == comp + reason and {r["cluster_id"] for r in per} == set(ids), f"rows {len(per)}; computed {comp}; with a reason {reason}", "81")
    cp = collections.defaultdict(list)
    for r in L.read_tsv(os.path.join(L.EXP_T, "copies.tsv")):
        if r["cluster_id"] in set(ids):
            cp[r["cluster_id"]].append(r)
    n_cnt = n_ord = n_str = 0
    bad_o, bad_s, tot = [], [], 0
    for c in ids:
        a = [r["copy_id"] for r in sorted(cp[c], key=lambda r: (int(r["start"]), int(r["end"]), r["copy_id"]))]
        mem = [r for r in sorted(gp[c], key=lambda r: int(r["order"])) if r["unit_kind"] == "member"]
        b = [r["copy_id"] for r in mem]
        tot += len(b)
        n_cnt += (len(a) == len(b) and set(a) == set(b))
        if a == b:
            n_ord += 1
        else:
            bad_o.append(c + ": " + ", ".join(f"{x} / {y}" for x, y in zip(a, b) if x != y)[:300])
        st = {r["copy_id"]: r["strand"] for r in cp[c]}
        d = [f"{r['copy_id']} path {r['strand_chrom']} copies.tsv {st[r['copy_id']]}" for r in mem if (r["strand_chrom"] if r["strand_chrom"] in "+-" else ".") != (st[r["copy_id"]] if st[r["copy_id"]] in "+-" else ".")]
        if d:
            bad_s.append(c + ": " + "; ".join(d))
        else:
            n_str += 1
    add("members in the path = members in copies.tsv (same set and count) for every cluster", n_cnt == 81, f"{n_cnt} of 81 clusters; {tot} members", "81; 957")
    add("member order in the path = order in copies.tsv (start, end, copy id) for every cluster", n_ord == 81, f"{n_ord} of 81 clusters", "81",
        ("{definition}: gfcarch places a member by the interval of its gene record in the annotation of record (as the record run does); for 82 members copies.tsv gives another (wider) interval, named in the note column of the member manifest; in 4 clusters this moves a member by one or two places. Not changed here: decision for the author / coordinator (alternative: place every member by its copies.tsv interval). " + "; ".join(bad_o)) if bad_o else "")
    allmem = [r for c in ids for r in gp[c] if r["unit_kind"] == "member"]
    dot = [r for r in allmem if r["strand_in_copies_tsv"] not in ("+", "-")]
    marked = [r for r in dot if r["strand_chrom"] in ("+", "-") and r["strand_source"].startswith("strand from the annotation") and "strand from the annotation record" in r["flags"]]
    nostr = [r for r in dot if r["strand_chrom"] not in ("+", "-")]
    add("members without a strand in copies.tsv: strand of the annotation record kept AND marked in the path, or no strand", len(marked) + len(nostr) == len(dot), f"{len(dot)} members: {len(marked)} with the strand of the annotation record (marked), {len(nostr)} without strand", "all accounted",
        "coordinator decision of 2 Dec; clusters with a marked member: " + ", ".join(f"{k} {v}" for k, v in sorted(collections.Counter(r["cluster_id"] for r in marked).items())) + "; strand-run counts with and without these members: l104__strand_runs columns of the per-cluster table")
    known = sum(1 for c in ids for r in cp[c] if r["strand"] in "+-")
    okk = sum(1 for c in ids for r in gp[c] if r["unit_kind"] == "member" and r["strand_in_copies_tsv"] in "+-" and r["strand_in_copies_tsv"] == r["strand_chrom"])
    add("strand of every member whose strand copies.tsv records (+ / -) = strand in the path", okk == known, f"{okk} of {known} members", "all", f"members without a recorded strand in copies.tsv: {tot - known}; of them without strand in the path: {sum(1 for r_ in (x for v in gp.values() for x in v) if r_['unit_kind'] == 'member' and r_['strand_chrom'] not in '+-')}")
    man = L.read_tsv(os.path.join(L.DER, f"unit_cluster_members_L104_{L.DATE}.tsv"))
    nomodel = sum(r["has_gene_model"] != "yes" for r in man)
    allm = [r for v in gp.values() for r in v if r["unit_kind"] == "member"]
    nc = [r for r in allm if r["label_path"] == "no sequence class"]
    add("no silent drop: members without a gene model are in the path", sum(r["has_gene_model"] != "yes" for r in allm) == nomodel, f"{sum(r['has_gene_model'] != 'yes' for r in allm)} in the path; {nomodel} in the member manifest", "equal",
        f"members without sequence class {len(nc)} = {sum(r['has_gene_model'] != 'yes' for r in nc)} without a gene model + {sum(r['has_gene_model'] == 'yes' for r in nc)} with a gene model and no protein in the protein file of the run")
    add("every member without a gene model has no sequence class", all(r["label_path"] == "no sequence class" for r in allm if r["has_gene_model"] != "yes"), f"{sum(r['label_path'] == 'no sequence class' for r in allm if r['has_gene_model'] != 'yes')} of {nomodel}", "all",
        "members entered by a pseudogene record of the annotation have a gene record and no protein")
    # settings
    log = open(os.path.join(L.RUN, "run_units.log"), encoding="utf-8").read()
    add("settings equal the config written by the record run (every block that is not an input path)", "different: none" in log, "different: none" if "different: none" in log else "see run_units.log", "none")
    add("candidate loci never enter another cluster's path as a non-member gene", "as a non-member: 0" in log, "0" if "as a non-member: 0" in log else "see run_units.log", "0")
    with open(os.path.join(L.RUN, "cluster_architecture_config_used.json"), encoding="utf-8") as fh:
        cu = json.load(fh)["config"]
    add("module null draws and seed as the record run", cu["module"]["n_shuffle"] == 199 and cu["seed"] == 20261130 and cu["class_display_identity"] == 0.7, f"n_shuffle {cu['module']['n_shuffle']}; seed {cu['seed']}; display identity {cu['class_display_identity']}; grid {cu['class_identity_grid']}", "199; 20261130; 0.7")
    # SD convention
    sd = {r["pair_id"]: r for r in L.read_tsv(os.path.join(L.L95_T, "sd_pairs.tsv"))}
    isd = L.read_tsv(os.path.join(L.ADD, "cluster_intra_sd_pairs.tsv"))
    okc = sum(1 for r in isd if int(r["copy1_start0"]) + 1 == int(sd[r["pair_id"]]["A_start"]) and r["copy1_end"] == sd[r["pair_id"]]["A_end"] and int(r["copy2_start0"]) + 1 == int(sd[r["pair_id"]]["B_start"]) and r["copy2_end"] == sd[r["pair_id"]]["B_end"])
    add("SD pairs: start0 + 1 = 1-based start of the SD output set of lane L95 for every intra-cluster pair (no 1-bp shift)", okc == len(isd), f"{okc} of {len(isd)} pairs in {len({r['cluster_id'] for r in isd})} clusters", "all")
    # tests
    tp = os.path.join(L.RES, f"tests_gfcarch_copy_L104_{L.DATE}.tsv")
    tr = L.read_tsv(tp) if os.path.exists(tp) else []
    add("gfcarch test suite passes in the copy", len(tr) == 3 and all(r["result"] == "OK" for r in tr), "; ".join(f"{r['test_file']}: {r['tests_run']} tests {r['result']}" for r in tr) or "not run", "3 files OK", "; ".join(r["detail"] for r in tr if r["detail"]))
    # rerun
    if os.path.isdir(RERUN):
        res = []
        for n, key in (("cluster_gene_path.tsv", "cluster_id"), ("cluster_recurrent_modules.tsv", "cluster_id"), ("cluster_path_statements.tsv", "cluster_id"), ("cluster_architecture_features.tsv", "cluster_id")):
            # an empty cell is written '' in the full table and 'None' in a table where the whole column is empty (pandas): same cell
            norm = lambda r: tuple(sorted((k, v) for k, v in r.items() if v not in ("", "None", "nan")))             # noqa: E731  (non-empty cells only: a column that is empty for both clusters is not written in the two-cluster table)
            a = [norm(r) for r in L.read_tsv(os.path.join(L.RUN, n)) if r[key] in RERUN_IDS]
            b = [norm(r) for r in L.read_tsv(os.path.join(RERUN, n)) if r[key] in RERUN_IDS]
            res.append((n, len(a), len(b), a == b))
        add(f"rerun of two clusters ({', '.join(RERUN_IDS)}) gives identical rows (seeded)", all(x[3] for x in res), "; ".join(f"{n}: {a} / {b} rows {'identical' if e else 'DIFFERENT'}" for n, a, b, e in res), "identical",
            "module and feature nulls drawn again without the module checkpoint; sequence classes from the same pooled copies; every non-empty cell compared (module columns that are empty for both clusters exist as empty columns in the full table and are not written in the two-cluster table)")
    else:
        add("rerun of two clusters gives identical rows (seeded)", False, "not run", "identical")
    pj = json.load(open(os.path.join(L.RUN, "projection_regression_L104.json"), encoding="utf-8"))
    add("projection code reproduces the stored axis scores of the record loci", pj["largest_abs_difference_axis_scores"] < 1e-4, f"largest |difference| {pj['largest_abs_difference_axis_scores']:.3g} on {pj['record_loci']} loci", "< 1e-4", "the model of record is not refitted")
    add("per-cluster organisation.tsv files", len(glob.glob(os.path.join(L.BIG, "per_cluster", "*", "organisation.tsv"))) == 81, str(len(glob.glob(os.path.join(L.BIG, "per_cluster", "*", "organisation.tsv")))), "81")
    # wording
    hits = []
    for p in glob.glob(os.path.join(L.RES, "*.tsv")) + glob.glob(os.path.join(L.RES, "figures", "*.tsv")):
        if os.path.basename(p).startswith("CHECKS"):
            continue
        txt = open(p, encoding="utf-8").read()
        for w in re.findall(r"\b(genuine|true|real|clean|robust|WeaveHOG|father|mother|sire)\b", txt):
            hits.append(os.path.basename(p) + ":" + w)
    add("wording: none of the excluded words in the result tables (boolean cells True / False of gfcarch are not prose)", not hits, str(len(hits)), "0", "; ".join(sorted(set(hits))))
    L.write_tsv(os.path.join(L.RES, f"CHECKS_L104_{L.DATE}.tsv"), ck, ["check", "status", "value", "expected", "detail"], L.HEAD)
    # ---------------------------------------------------------------- SUMMARY
    fam = {r["cluster_id"]: r["family_id"] for r in cl}
    hap = {r["cluster_id"]: r["haplotype"] for r in cl}

    def S(item, value, note=""):
        sm.append(dict(item=item, value=value, note=note))
    S("unit clusters", len(per), f"TRIM {sum(fam[r['cluster_id']] == 'TRIM' for r in per)}, C-type lectin {sum(fam[r['cluster_id']] == 'CTL' for r in per)}; Gar {sum(hap[r['cluster_id']] == 'Gar' for r in per)}, Mac {sum(hap[r['cluster_id']] == 'Mac' for r in per)}")
    S("clusters with organisation computed", comp, "path, classes, strand runs, intervening genes, SD pairs for every cluster")
    S("clusters with organisation not computed (reason stated)", reason)
    S("members in the paths", len(allm), f"with a gene record of the annotation {sum(r['has_gene_model'] == 'yes' for r in allm)}; without a gene model {nomodel}; without sequence class {len(nc)}; strand not recorded {sum(r['strand_chrom'] not in '+-' for r in allm)}")
    for k, lab in (("l104__module_test", "module (order) test"), ("l104__spacing_test", "spacing boundary test"), ("l104__projection_state", "position on the model of record")):
        c_ = collections.Counter(r[k].split(":")[0] + (": " + re.sub(r"^\d+ ", "n ", r[k].split(": ", 1)[1]) if ": " in r[k] and k != "l104__projection_state" else "") if k != "l104__projection_state" else re.sub(r"\d+ member genes", "n member genes", r[k]) for r in per)
        for a, b in sorted(c_.items(), key=lambda t: -t[1]):
            S(lab + ": " + a, b, "clusters")
    S("clusters with >= 1 called module", sum(int(r["n_modules_called"]) > 0 for r in per), f"modules called in all: {sum(int(r['n_modules_called']) for r in per)}")
    for a, b in sorted(collections.Counter(r["spacing_structure"] for r in per).items(), key=lambda t: -t[1]):
        S("spacing structure: " + a, b, "clusters (BH q over the tested unit clusters)")
    fl = L.read_tsv(os.path.join(L.ADD, "cluster_pattern_flags.tsv"))
    for k in [k for k in fl[0] if FLAG.match(k)]:
        v = {(u, h): [r[k] for r in fl if r["family_id"] == u and r["hap"] == h] for u in L.UNITS for h in ("Gar", "Mac")}
        S("flag " + k, sum(x == "True" for xs in v.values() for x in xs), "set / evaluable: " + "; ".join(f"{u} {h} {sum(x == 'True' for x in xs)}/{sum(x != '' for x in xs)}" for (u, h), xs in v.items()))
    S("intra-cluster SD pairs (both ends inside one unit cluster)", len(isd), f"in {len({r['cluster_id'] for r in isd})} clusters; self-offset {sum(r['pair_class'] == 'self-offset' for r in isd)}, separate copies {sum(r['pair_class'] == 'separate copies' for r in isd)}; provisional, SD pairs not frozen (lane L95)")
    hc = L.read_tsv(os.path.join(L.RES, f"organisation_homologous_comparison_UNITS_{L.DATE}.tsv"))
    S("Gar x Mac unit cluster pairs compared", sum(r["state"] == "compared" for r in hc), f"clusters with counterpart not placed: {sum(r['state'].startswith('not compared') for r in hc)}")
    cw = L.read_tsv(os.path.join(L.RES, f"UNITS_vs_overlapping_label_clusters_{L.DATE}.tsv"))
    S("unit cluster x overlapping label cluster rows", len(cw), f"unit clusters with >= 1 overlapping label cluster: {len({r['unit_cluster_id'] for r in cw})}; relations: " + "; ".join(f"{a}: {b}" for a, b in collections.Counter(r["relation"] for r in cw).items()))
    cc = [r for r in cw if r["state"] == "compared"]
    S("comparison: class partition on shared members", "agrees %d / differs %d" % (sum(r["class_partition_on_shared_members"] == "agrees" for r in cc), sum(r["class_partition_on_shared_members"] == "differs" for r in cc)), "rows compared: %d; strands of shared members equal in %d; member set identical in %d" % (len(cc), sum(r["shared_members_same_strand"] == "yes" for r in cc), sum(r["member_set"] == "identical" for r in cc)))
    S("comparison: rows with >= 1 flag different", sum(1 for r in cc if str(r["flags_different"]) not in ("", "0")), "flag pairs different in all: %d of %d compared; rows without flag comparison (label cluster not in the flag table): %d" % (sum(int(r["flags_different"] or 0) for r in cc), sum(int(r["flags_compared"] or 0) for r in cc), sum(1 for r in cc if r["flags_compared"] == "0")))
    for cid in ("TRIM-G06", "TRIM-M13"):
        r = next(x for x in per if x["cluster_id"] == cid)
        mem = [x for x in sorted(gp[cid], key=lambda x: int(x["order"])) if x["unit_kind"] == "member"]
        cn = collections.Counter(x["label_path"] for x in mem if x["label_path"] != "no sequence class")
        S(f"TRIM16-like locus {cid}", f"{len(mem)} copies",
          f"sequence classes {len(cn)} (with >= 2 copies here: {sum(v >= 2 for v in cn.values())}; largest {max(cn.values())} copies); without sequence class {sum(x['label_path'] == 'no sequence class' for x in mem)}; strand runs {r['l104__n_strand_runs']}: {r['strand_runs']}; "
          f"modules called {r['n_modules_called']} ({r['modules']}); spacing {r['spacing_structure']} (boundary step {r['l104__boundary_step_bp']} bp, {r['l104__boundary_other_genes']} other genes); sub-arrays {r['n_subarrays']}; SD pairs inside {r['l104__sd_pairs_both_ends_inside']}; flags: {r['pattern_flags']}")
    L.write_tsv(os.path.join(L.RES, f"SUMMARY_L104_{L.DATE}.tsv"), sm, ["item", "value", "note"], L.HEAD + ["counts re-read from the tables of this lane; every setting a proposal of the record run"])
    print("checks:", collections.Counter(r["status"] for r in ck))
    ready = os.path.join(L.BIG, "for_L93_exporter_keyed_by_source_cluster_id", "READY_for_L93.done")
    if all(r["status"] == "PASS" for r in ck) and os.path.isdir(os.path.dirname(ready)):
        import time
        with open(ready, "w", encoding="utf-8") as fh:
            fh.write(f"lane L104 run 2 (members by copies.tsv interval and strand) complete {time.strftime('%Y-%m-%d %H:%M:%S')}; {len(ck)} checks PASS; tables keyed by source_cluster_id: organisation_run_dir (4) + organisation_additions_dir (3); 81 unit clusters; provisional, SD pairs not frozen" + chr(10))
        print("written", ready)
    elif os.path.exists(ready):
        os.remove(ready)
    return 0


if __name__ == "__main__":
    sys.exit(main())

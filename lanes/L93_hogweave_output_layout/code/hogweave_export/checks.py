"""Self-validation of an export: the CHECKS table (one row = one check, with the expected and the observed value)."""
import os, re, glob
from collections import defaultdict
from . import util as U

STATE_COLS = {"copies.tsv": None, "clusters.tsv": None, "components.tsv": None, "families.tsv": None, "tree_groups.tsv": None, "cluster_edges.tsv": None, "figures_index.tsv": None, "tree_group_membership.tsv": None,
              "organisation_per_cluster.tsv": None, "copy_annotation.tsv": None, "cluster_x_sd.tsv": None, "orthogroup_x_haplotype_counts.tsv": None}


# The layout table of the documentation, written here a second time ON PURPOSE: the check must not use the promise list of the writers.
LAYOUT_RUN = ("run_info.json", "tables/copies.tsv", "tables/clusters.tsv", "tables/components.tsv", "tables/cluster_edges.tsv", "tables/families.tsv", "tables/cluster_members.tsv", "tables/tree_groups.tsv",
              "tables/tree_group_membership.tsv", "tables/group_presence_absence.tsv", "tables/group_presence_absence.Rtab", "tables/group_copy_number.Rtab", "tables/group_presence_absence.rows.tsv", "tables/orthogroups.tsv", "tables/orthogroup_membership.tsv",
              "tables/orthogroup_x_haplotype_counts.tsv", "tables/orthogroup_x_species_counts.tsv", "tables/hog_levels.tsv", "tables/genespace_positional_pairs.tsv", "tables/copy_annotation.tsv", "tables/organisation_per_cluster.tsv",
              "tables/organisation_gene_path.tsv", "tables/organisation_modules.tsv", "tables/organisation_homologous_comparison.tsv", "tables/organisation_cluster_crosswalk.tsv", "tables/cluster_x_sd.tsv", "tables/hogweave_features.all.gff3",
              "tables/hogweave_features.Gar.gff3", "tables/hogweave_features.Mac.gff3", "tables/hogweave_clusters.bed", "tables/clusters.bed", "tables/copies.bed", "tables/figures_index.tsv", "tables/outputs_not_produced.tsv", "sequences/all_copies.protein.faa",
              "sequences/all_copies.cds.fna", "sequences/all_copies.NO_SEQUENCE.tsv", "sequences/clusters.regions.fna", "annotation/Gar.hogweave.gff3", "annotation/Mac.hogweave.gff3", "annotation/Gar.hogweave.sorted.gff3", "annotation/Mac.hogweave.sorted.gff3",
              "figures/organisation_overview_all_families.pdf", "docs/DEFINITIONS_gene_organisation.md")
LAYOUT_CLUSTER = ("cluster_card.png", "cluster_card.tsv", "copies.tsv", "tree_tips.tsv", "tree_excerpt.nwk", "organisation.tsv", "members.protein.faa", "members.cds.fna", "members.genomic_loci.fna", "members.NO_SEQUENCE.tsv", "cluster_region.fna", "cluster.gff3",
                  "members.bed", "cluster.bed", "cluster_annotation.tsv")
LAYOUT_COMPONENT = ("component_card.tsv", "component_card.md", "locus_map")
LAYOUT_FAMILY = ("family_card.md", "trees", "matrices", "network", "groups", "population")
LAYOUT_RELEASE = ("annotations.tsv.gz", "members.tsv.gz", "copies_outside_clusters.tsv.gz", "organisation.tsv.gz", "organisation_modules.tsv.gz", "relationships.tsv.gz", "sd_links.bedpe", "clusters.all.gff3.gz", "clusters.Gar.gff3.gz", "clusters.Mac.gff3.gz", "clusters.all.bed",
                  "family_library.faa.gz", "trees.tar.gz", "treegroups_x_haplotype.presence_absence.tsv.gz", "orthogroups_x_haplotype.presence_absence.tsv.gz")


def layout_check(E, clu, com, np_):
    """(number of layout entries looked at, [entries that neither exist nor are named in outputs_not_produced.tsv]): read from the disk and from the tables only"""
    M = E.M; listed = {r["output"] for r in np_}; blob = " ; ".join(r["output"] + " " + r["missing_input"] for r in np_); n = 0; silent = []
    ex = lambda rel_: os.path.exists(os.path.join(E.out, rel_.replace("/", os.sep)))
    nodata = getattr(E.args, "no_data", False)
    for x in LAYOUT_RUN:
        n += 1
        if not ex(x) and not (os.path.basename(x) in blob or (x.startswith(("sequences/", "annotation/", "tables/copy_annotation")) and (nodata or "annotation GFF3" in blob)) or (x.startswith(("tables/organisation", "tables/cluster_x_sd", "figures/", "docs/")) and "organisation" in blob)
                              or (x.startswith("tables/ortho") and "OrthoFinder" in blob) or (x.startswith("docs/") and not (M.run.get("catalogue") or {}).get("organisation_definitions")) or (x.startswith("figures/") and not E.cards)):
            silent.append(x)
    for r in clu:
        if E.want(r["family_id"]):
            for x in LAYOUT_CLUSTER:
                n += 1
                if not ex(r["folder"] + "/" + x) and r["folder"] + "/" + x not in listed:
                    silent.append(r["folder"] + "/" + x)
    for r in com:
        if r["folder"] != "not applicable" and E.want(r["family_id"]):
            for x in LAYOUT_COMPONENT:
                n += 1
                if not (glob.glob(os.path.join(E.out, r["folder"].replace("/", os.sep), "locus_map_*.png")) if x == "locus_map" else ex(r["folder"] + "/" + x)) and r["folder"] + "/" + x not in listed:
                    silent.append(r["folder"] + "/" + x)
    for fid in M.families:
        if E.want(fid):
            fd = E.rel(E.fam_dir(fid))
            for x in LAYOUT_FAMILY:
                n += 1
                if not ex(fd + "/" + x) and not any(o == fd + "/" + x or o.startswith(fd + "/" + x + " ") for o in listed):
                    silent.append(fd + "/" + x)
    if getattr(E, "release", None):
        rel_np = " ".join(r["output"] for r in E.release["np"])
        for x in LAYOUT_RELEASE:
            n += 1
            fn = E.release["asm"] + ".geneclusters." + x
            if not os.path.exists(os.path.join(E.release["dir"], fn)) and fn not in rel_np:
                silent.append("annotation_release/" + fn)
        for x in ("README_annotation_release.md", "DATA_DICTIONARY.tsv", "MANIFEST.tsv", "COVERAGE_of_the_annotation_layer.tsv", "OUTPUTS_NOT_PRODUCED.tsv"):
            n += 1
            if not os.path.exists(os.path.join(E.release["dir"], x)):
                silent.append("annotation_release/" + x)
    return n, silent


def sd_recount(pairs_file, clu, mem):
    """the SD counts per cluster from sd_pairs.tsv, clusters.tsv and cluster_members.tsv only (own code, no function of orgsd): {cluster: dict}"""
    P = U.read_tsv(pairs_file); by = defaultdict(list)
    for p in P:
        a = (p["A_chromosome"], int(p["A_start"]), int(p["A_end"])); b = (p["B_chromosome"], int(p["B_start"]), int(p["B_end"]))
        ov = a[0] == b[0] and not (a[2] < b[1] or b[2] < a[1])
        for ch in {a[0], b[0]}:
            by[ch].append((a, b, ov))
    mi = defaultdict(list)
    for r in mem:
        mi[r["cluster_id"]].append((int(r["member_start"]), int(r["member_end"])))
    out = {}
    for r in clu:
        ch, s, e = r["chromosome"], int(r["start"]), int(r["end"]); d = defaultdict(int)
        for a, b, ov in by.get(ch, ()):
            ia, ib = [x[0] == ch and not (x[2] < s or e < x[1]) for x in (a, b)]
            if ia or ib:
                d["end"] += 1
            if ia and ib:
                d["both"] += 1; d["both_sep"] += not ov
                inn = all(s <= x[1] and x[2] <= e for x in (a, b))
                d["cont"] += inn; d["cont_sep"] += inn and not ov
                d["hold"] += (not ov) and all(any(not (x[2] < ms or me < x[1]) for ms, me in mi[r["cluster_id"]]) for x in (a, b))
        out[r["cluster_id"]] = d
    return out


def duplicate_headers(root, skip=("check_runs_not_of_record",)):
    """(tables read, [table: column]) for every .tsv / .tsv.gz / .Rtab / .bed / .bedpe written under root whose header line names a column twice"""
    n = 0; bad = []
    for d, dirs, fs in os.walk(root):
        dirs[:] = [x for x in dirs if x not in skip]
        for f in fs:
            if f.endswith((".tsv", ".tsv.gz", ".Rtab", ".bed", ".bedpe")):
                n += 1
                for l in U.lines(os.path.join(d, f)):
                    if l.startswith("#") and not l.startswith(("#chrom", "#chrom1")):
                        continue
                    h = l.rstrip("\n").lstrip("#").split("\t")
                    bad += [os.path.relpath(os.path.join(d, f), root) + ": " + c for c in sorted({c for c in h if h.count(c) > 1})]
                    break
    return n, bad


def run_checks(E):
    M = E.M; R = []
    partial = E.only is not None

    def add(check, expected, observed, ok=None, note="", reported=False):
        """reported = a number that is shown, not tested (result 'reported', not counted as a passed check)"""
        if ok is None:
            ok = str(expected) == str(observed)
        R.append(dict(check=check, expected=U.clean(expected), observed=U.clean(observed), result="reported" if reported else "pass" if ok else "FAIL", note=note or "none"))
    T = os.path.join(E.out, "tables")
    cop = U.read_tsv(os.path.join(T, "copies.tsv")); clu = U.read_tsv(os.path.join(T, "clusters.tsv")); com = U.read_tsv(os.path.join(T, "components.tsv"))
    # 1 every copy in exactly one primary cluster or flagged
    bad = [r["copy_id"] for r in cop if not r["cluster_id"]]
    multi = sum(1 for r in cop if "; " in r["all_cluster_ids"])
    add("every copy has one primary cluster or the words 'not in a cluster'", 0, len(bad), note=f"{sum(r['cluster_id'] != 'not in a cluster' for r in cop)} copies in a cluster, {sum(r['cluster_id'] == 'not in a cluster' for r in cop)} not in a cluster; {multi} copies are listed by more than one cluster (two family labels or unit + label): all_cluster_ids")
    add("copy ids unique", len(cop), len({r["copy_id"] for r in cop}))
    ids = {r["cluster_id"] for r in clu}
    add("primary cluster of every copy is a row of clusters.tsv", 0, sum(1 for r in cop if r["cluster_id"] != "not in a cluster" and r["cluster_id"] not in ids))
    # 2 record counts per unit
    for u in M.run.get("units", []):
        ex = u.get("expected") or {}; uid = u["id"]
        if "clusters" in ex:
            add(f"{uid}: clusters of the family unit", ex["clusters"], sum(r["family_id"] == uid for r in clu))
        g = [x for x in M.groups.values() if x["family_id"] == uid]
        if "copies_in_tree_groups" in ex:
            add(f"{uid}: copies in tree groups", ex["copies_in_tree_groups"], sum(1 for r in cop if r["family_unit"] == uid and not r["tree_group"].startswith("none")))
        if "copies_in_residual_groups" in ex:
            add(f"{uid}: copies in residual groups", ex["copies_in_residual_groups"], sum(1 for r in cop if r["family_unit"] == uid and r["group_kind"].startswith("residual group")))
        sc = [s for s in M.unit_tables[uid]["scopes"] if s.get("subset_id") == "ALL SUBSETS" and s.get("is_the_scope_of_this_run") == "yes" and s.get("level") == "primary"]
        if sc:
            add(f"{uid}: tree groups equal B4_residual_scopes (groups / residual groups)", f"{sc[0]['groups_root_stable']} / {sc[0]['residual_groups']}", f"{len(g)} / {sum(x['kind_code'] == 'residual' for x in g)}")
        for nl in u.get("named_loci", []):
            got = {}
            for h in ("Gar", "Mac"):
                ch, lo, hi = nl[h]; s = set()
                for cid, c in M.clusters.items():
                    if c["family_id"] in nl["labels"] and c["haplotype"] == h and c["chromosome"] == ch and c["start"] < hi and c["end"] > lo:
                        s |= set(M.members.get(cid, []))
                got[h] = len(s)
            add(f"{uid}: {nl['name']}, member genes of the label clusters over the locus span (Gar / Mac)", f"{nl['expected']['Gar']} / {nl['expected']['Mac']}", f"{got['Gar']} / {got['Mac']}")
        # T = M + U + D + R against hogweave spatial_decomposition
        sd = [s for s in M.unit_tables[uid]["sdec"] if s.get("group", "").startswith("ALL") and s.get("level") == "HOG"]
        for s in sd:
            suf = "" if s["stage"] == "recovered" else "_annotated"
            obs = {h + k: sum(int(r[f"{h}_{k}{suf}"]) for r in com if r["family_id"] == uid) for h in ("Gar", "Mac") for k in "TMUDR"}
            exp = {h + k: int(s[f"{h}_{k}"]) for h in ("Gar", "Mac") for k in "TMUDR"}
            add(f"{uid}: component sums of T, M, U, D, R reproduce hogweave spatial_decomposition (stage {s['stage']})", " ".join(f"{k}={v}" for k, v in exp.items()), " ".join(f"{k}={v}" for k, v in obs.items()))
        if M.unit_tables[uid]["lm"]:
            add(f"{uid}: T = M + U + D + R in every component row", 0, sum(1 for r in com if r["family_id"] == uid and r["T_equals_M_U_D_R"] != "yes"))
    cat = M.run.get("catalogue") or {}
    ex = cat.get("expected") or {}
    if ex:
        cc = [r for r in clu if r["cluster_set"].startswith("cluster table") and r["counted_once"] == "yes"]
        add("clusters of the catalogue labels counted once (Gar / Mac)", f"{ex['clusters_counted_once']['Gar']} / {ex['clusters_counted_once']['Mac']}", f"{sum(r['haplotype'] == 'Gar' for r in cc)} / {sum(r['haplotype'] == 'Mac' for r in cc)}")
        add("family labels with a cluster counted once", ex["family_labels_with_a_counted_cluster"], len({r["family_id"] for r in cc}))
    three = {"counterpart_cluster": "counterpart cluster", "counterpart_region_placed_no_cluster_of_the_family": "counterpart region placed, no cluster of the family there", "counterpart_not_placed": "counterpart not placed"}
    kst = {r["component_id"]: r["state"] for r in com}
    dcp = [r["cluster_id"] for r in clu if r["counterpart_class"] not in three or (r["partner_clusters"] != "none" and (r["counterpart_class"] != "counterpart_cluster" or not kst[r["component_id"]].startswith("matched"))) or
           (r["partner_clusters"] == "none" and three[r["counterpart_class"]] not in kst[r["component_id"]]) or (r["counterpart_class"] != "counterpart_not_placed" and r["counterpart_state"].startswith("counterpart not placed"))]
    add("one counterpart class of three per cluster; component state and text agree with it", 0, len(dcp), note="; ".join(f"{k_} {sum(r['counterpart_class'] == k_ for r in clu)}" for k_ in three) + f"; without a partner in the component {sum(r['partner_clusters'] == 'none' for r in clu)}" + ("; differ: " + ", ".join(dcp[:6]) if dcp else ""))
    # 3 folders and figures
    if not partial:
        add("every cluster has a folder with cluster_card.tsv and copies.tsv", len(clu), sum(os.path.exists(os.path.join(E.out, r["folder"], "cluster_card.tsv")) and os.path.exists(os.path.join(E.out, r["folder"], "copies.tsv")) for r in clu))
        if E.cards:
            add("every cluster has a cluster card figure", len(clu), sum(os.path.exists(os.path.join(E.out, r["folder"], "cluster_card.png")) for r in clu))
        add("every component has a folder with component_card", sum(r["folder"] != "not applicable" for r in com), sum(os.path.exists(os.path.join(E.out, r["folder"], "component_card.tsv")) for r in com if r["folder"] != "not applicable"))
    fi = U.read_tsv(os.path.join(T, "figures_index.tsv"))
    add("every row of figures_index.tsv points to an existing file", len(fi), sum(os.path.exists(os.path.join(E.out, r["path"])) for r in fi))
    # 4 no empty cell in the tables (a missing layer is written in words)
    for name in STATE_COLS:
        p = os.path.join(T, name)
        if not os.path.exists(p):
            continue
        rows = U.read_tsv(p); empty = defaultdict(int)
        for r in rows:
            for k, v in r.items():
                if v == "":
                    empty[k] += 1
        add(f"no empty cell in {name}", "0 empty cells", f"{sum(empty.values())} empty cells" + (": " + ", ".join(f"{k} {v}" for k, v in list(empty.items())[:6]) if empty else ""), ok=not empty)
    # 5 presence / absence table: column sums = copies of the cluster
    p = os.path.join(T, "group_copy_number.Rtab")
    with open(p, encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").split("\t")[1:]; sums = [0] * len(head)
        for l in fh:
            for i, v in enumerate(l.rstrip("\n").split("\t")[1:]):
                sums[i] += int(v)
    ncop = {r["cluster_id"]: int(r["n_copies"]) for r in clu}
    add("group_copy_number.Rtab: column sum of every cluster = copies of the cluster", 0, sum(1 for c, s in zip(head, sums) if ncop.get(c) != s))
    # 6 card strip order = coordinates of copies.tsv
    wrong = 0
    for cid in M.clusters:
        st = [M.mc(cid, k)[0] for k in M.members.get(cid, [])]
        wrong += st != sorted(st)
    add("member order of every cluster (card strip, copies.tsv of the cluster) follows the coordinates", 0, wrong)
    # 7 organisation: a row or a reason
    p = os.path.join(T, "organisation_per_cluster.tsv")
    if os.path.exists(p):
        o = U.read_tsv(p)
        add("every cluster has organisation = computed, or not_computed with a reason", len(clu), sum(1 for r in o if r["organisation"] == "computed" or (r["organisation"] == "not_computed" and r["organisation_reason"])), note=f"computed {sum(r['organisation'] == 'computed' for r in o)}; not_computed {sum(r['organisation'] == 'not_computed' for r in o)}")
        cw = U.read_tsv(os.path.join(T, "organisation_cluster_crosswalk.tsv")); rel = defaultdict(int)
        for r in cw:
            rel[r["relation"].split(" (")[0]] += 1
        add("organisation crosswalk: every cluster has at least one row", len(clu), len({r["cluster_id"] for r in cw}), note="rows by relation: " + ", ".join(f"{k} {v}" for k, v in sorted(rel.items())))
        if getattr(E, "org", None):
            mis = 0
            for cid in M.clusters:
                gq = [q for q in E.org.get(cid, {}).get("genes", []) if q["member"]]
                if gq and [q["start"] for q in gq] != sorted(q["start"] for q in gq):
                    mis += 1
            add("organisation strip: member order follows the coordinates", 0, mis)
    # 8 feature files
    L = getattr(E, "chrom_len", {})
    for f in sorted(glob.glob(os.path.join(T, "hogweave_features.*.gff3"))):
        ok, msg, cnt = validate_gff(f, L)
        add(f"GFF3 valid ({os.path.basename(f)}): parents resolve before children, coordinates inside sequence-region, sorted", "valid", msg, ok=ok)
        if f.endswith(".all.gff3"):
            add("hogweave_features.all.gff3: gene_cluster features = rows of clusters.tsv", len(clu), cnt.get("gene_cluster", 0))
            gc = {}; outside = 0; nm = 0
            for l_ in U.lines(f):
                q = l_.rstrip("\n").split("\t")
                if len(q) == 9 and q[2] == "gene_cluster":
                    gc[re.search(r"ID=([^;]+)", q[8]).group(1)] = (q[0], int(q[3]), int(q[4]))
                elif len(q) == 9 and q[2] == "cluster_member" and "Parent=" in q[8]:
                    par = gc.get(re.search(r"Parent=([^;]+)", q[8]).group(1)); nm += 1
                    outside += not (par and par[0] == q[0] and par[1] <= int(q[3]) <= int(q[4]) <= par[2])
            diff = [r["cluster_id"] for r in clu if gc.get(r["cluster_id"]) != (r["chromosome"], int(r["start"]), int(r["end"]))]
            add("hogweave_features.all.gff3: gene_cluster coordinates equal clusters.tsv for every cluster", 0, len(diff), note=", ".join(diff[:8]) or "none")
            add(f"hogweave_features.all.gff3: every cluster_member with a Parent lies inside its gene_cluster ({nm} members)", 0, outside)
            mem_t = U.read_tsv(os.path.join(T, "cluster_members.tsv"))
            crec = {r["copy_id"]: (r["start"], r["end"]) for r in cop}; crow_ = {r["cluster_id"]: r for r in clu}
            # testable version: the flag of every row is recomputed from copies.tsv and clusters.tsv. The written interval is clipped at the cluster, so a row flagged 'yes' must equal the copy record and a row flagged 'no' must name the copy record
            wrong_ = [r["copy_id"] for r in mem_t if (r["same_interval_as_the_copy_record"] == "yes" and ((r["member_start"], r["member_end"]) != (str(max(int(crec[r["copy_id"]][0]), int(crow_[r["cluster_id"]]["start"]))), str(min(int(crec[r["copy_id"]][1]), int(crow_[r["cluster_id"]]["end"])))))) or
                      (r["same_interval_as_the_copy_record"] != "yes" and "copy record %s-%s" % crec[r["copy_id"]] not in r["same_interval_as_the_copy_record"])]
            add("cluster_members.tsv: the column same_interval_as_the_copy_record agrees with copies.tsv in every row", 0, len(wrong_), note=f"{sum(1 for r in mem_t if r['same_interval_as_the_copy_record'] != 'yes')} of {len(mem_t)} member rows have another interval than the copy record")
            memb = sum(len(v) for v in M.members.values()) + sum(1 for k in M.copies if not M.copy_clusters.get(k))
            add("hogweave_features.all.gff3: cluster_member features = cluster memberships + copies not in a cluster", memb, cnt.get("cluster_member", 0))
            add("hogweave_features.all.gff3: every copy of copies.tsv is a cluster_member feature at least once", len(cop), cnt.get("_copies", 0))
    for name in ("clusters.bed", "copies.bed", "hogweave_clusters.bed"):
        p = os.path.join(T, name); bad = n = 0
        for l in U.lines(p):
            if l.startswith(("#", "track")):
                continue
            q = l.split("\t"); n += 1
            if not (0 <= int(q[1]) < int(q[2]) <= L.get(q[0], 10 ** 12)):
                bad += 1
        add(f"BED intervals inside the chromosome lengths ({name}, {n} rows)", 0, bad)
    # 9 data layer
    if hasattr(E, "prot") and not partial:
        nprot = 0; bad = 0; nbed = 0; gbad = []; bedbad = 0; mt = {(r["cluster_id"], r["copy_id"]): (int(r["member_start"]), int(r["member_end"])) for r in U.read_tsv(os.path.join(T, "cluster_members.tsv"))}
        for cid, c in M.clusters.items():
            cd = E.cl_dir(cid)
            f = os.path.join(cd, "members.protein.faa")
            n = sum(1 for l in U.lines(f) if l.startswith(">")) if os.path.exists(f) else -1
            exp = sum(1 for k in M.members.get(cid, []) if k in E.prot)
            bad += n != exp; nprot += max(n, 0)
            b = os.path.join(cd, "members.bed")
            rows_ = [l.rstrip("\n").split("\t") for l in U.lines(b) if not l.startswith("#")] if os.path.exists(b) else []
            nbed += len(rows_); bedbad += sum((q[0], int(q[1]) + 1, int(q[2])) != (c["chromosome"],) + mt.get((cid, q[3]), ()) or not (c["start"] <= int(q[1]) + 1 <= int(q[2]) <= c["end"]) for q in rows_)
        add("FASTA records of members.protein.faa = copies of the cluster with a protein, in every cluster", 0, bad)
        add("sum of members.bed rows over clusters = cluster memberships of the run", sum(len(v) for v in M.members.values()), nbed, note="a copy listed by two clusters (two family labels, or unit + label) has a row in each; copies.tsv keeps one primary cluster per copy")
        add("members.bed of every cluster: interval of every row = cluster_members.tsv, inside the cluster", 0, bedbad)
        pf = os.path.join(E.out, "sequences", "all_copies.protein.faa")
        hs = [l[1:].split()[0] for l in U.lines(pf) if l.startswith(">")]
        add("sequences/all_copies.protein.faa: every copy with a protein exactly once", len(E.prot), len(set(hs)), ok=len(hs) == len(set(hs)) == len(E.prot))
        miss = sum(1 for k, p in M.copies.items() if p["cluster_id"] and k in E.prot and k not in M.members.get(p["cluster_id"], ()))
        add("every clustered copy with a protein is in the members.protein.faa of its primary cluster", 0, miss, note="it is ALSO in the file of every other cluster that lists it (all_cluster_ids): 'exactly one file' holds for the primary cluster only, by design")
        add("every copy without a protein has a reason (all_copies.NO_SEQUENCE.tsv)", sum(1 for k in M.copies if k not in E.prot), sum(1 for k in M.copies if k not in E.prot and E.noseq.get(k)))
        nb = 0; nfiles = 0
        for cid in list(M.clusters):
            f = os.path.join(E.cl_dir(cid), "cluster.gff3")
            if os.path.exists(f):
                ok, msg, _ = validate_gff(f, L, sorted_check=False); nfiles += 1
                if not ok:
                    nb += 1; gbad.append(cid + ": " + msg)
        add(f"every cluster.gff3 validates (parents resolve, coordinates inside sequence-region; {nfiles} files)", 0, nb, note="; ".join(gbad[:3]) or "none")
        for f in sorted(glob.glob(os.path.join(E.out, "annotation", "*.hogweave.gff3"))):
            ok, msg, cnt = validate_gff(f, L, sorted_check=False)
            add(f"annotation/{os.path.basename(f)} validates", "valid", msg, ok=ok, note=f"{cnt.get('_member_genes', 0)} top-level features carry hogweave_member=yes")
    # 10 optional layers: organisation of the unit clusters, SD
    if getattr(E, "org_units_merged", 0):
        uc = [cid for cid, c_ in M.clusters.items() if c_["cluster_set"].startswith("clusters of the family unit")]
        add("organisation of the unit clusters (merged run): every unit cluster is computed", len(uc), sum(1 for x in uc if E.org_rows.get(x, {}).get("organisation") == "computed"))
        mis = 0
        for x in uc:
            gq = [q["gene_id"] for q in E.org.get(x, {}).get("genes", []) if q["member"]]
            mine = [M.copies[k]["gene_id"] for k in M.members.get(x, [])]
            mis += bool(gq) and len(gq) != len(mine)
        add("organisation strip of the unit clusters: number of members = copies of the cluster", 0, mis)
    if getattr(E, "org_units_table", None):          # the merged unit-cluster layer against the RESULTS tables of lane L104, cell by cell (read again from the files)
        pc = E.org_units_table; o = {r["cluster_id"]: r for r in U.read_tsv(os.path.join(T, "organisation_per_cluster.tsv"))}
        cc_ = [c_ for c_ in ("n_members", "n_other_genes_in_span", "median_distance_between_members_bp", "spacing_structure", "cooriented_fraction", "strand_runs", "n_intervening_genes", "n_sequence_classes", "signed_class_path", "periodic_module_statement",
                             "n_modules_called", "modules", "n_subarrays", "pattern_flags", "flags_set_n")]
        d_ = [f"{k_}:{c_}" for k_, r_ in pc.items() for c_ in cc_ if r_[c_] != "" and o.get(k_, {}).get(c_) != r_[c_]]
        add("organisation of the unit clusters: cells of organisation_per_cluster.tsv = the export-layout table of lane L104", 0, len(d_), note=", ".join(d_[:8]) or f"{len(cc_) * len(pc)} cells")
        gpx = {(r["cluster_id"], r["order"]): r for r in U.read_tsv(os.path.join(T, "organisation_gene_path.tsv"))}
        e_ = [f"{r_['cluster_id']}:{r_['order']}:{c_}" for r_ in E.org_units_path for c_ in ("unit_kind", "label_path", "signed_token", "copy_category", "start", "end", "strand_chrom", "gene_id")
              if (gpx.get((r_["cluster_id"], r_["order"])) or {}).get(c_) != ({"no sequence class": "nc"}.get(r_[c_], r_[c_]) if c_ == "label_path" else r_[c_] or {"signed_token": "not applicable: not a member", "gene_id": "none"}.get(c_, "not recorded"))]
        add("organisation gene path of the unit clusters = the export-layout table of lane L104 (no sequence class = nc)", 0, len(e_), note=", ".join(e_[:8]) or f"{8 * len(E.org_units_path)} cells")
        hm = U.read_tsv(os.path.join(T, "organisation_homologous_comparison.tsv"))
        add("organisation comparison: rows 'not compared: counterpart not placed' of lane L104 are carried", 16 if M.kind == "run of record" else "any", sum(r["state"].startswith("not compared") for r in hm), ok=None if M.kind == "run of record" else True)
        mod = U.read_tsv(os.path.join(T, "organisation_modules.tsv")); ct = {r["cluster_id"]: r["organisation"] for r in clu}; miss = []
        for m_ in mod:
            if m_["called"] == "yes" and ct.get(m_["cluster_id"], "").startswith("flags set"):
                if m_["call_wording"] not in ct[m_["cluster_id"]] or "BH q" not in m_["call_wording"]:
                    miss.append(m_["cluster_id"])
        bk = [c_ for c_, t_ in ct.items() if t_.count("(") != t_.count(")") or "not given" in t_]
        add("module text: the wording of every called block, with its BH q, stands whole in clusters.tsv; no open bracket, no 'not given'", "0 / 0", f"{len(miss)} / {len(bk)}", note=", ".join((miss + bk)[:8]) or f"{sum(m_['called'] == 'yes' for m_ in mod)} called blocks")
    if os.path.exists(os.path.join(T, "organisation_gene_path.tsv")):
        gp_ = U.read_tsv(os.path.join(T, "organisation_gene_path.tsv")); pth = U.read_tsv(os.path.join(T, "organisation_per_cluster.tsv")); md_ = U.read_tsv(os.path.join(T, "organisation_modules.tsv"))
        n1 = sum(bool(re.fullmatch(r"u[A-Z]{1,3}", r["label_path"])) or bool(re.match(r"u[A-Z]{1,3}[+\-.]$", r["signed_token"])) for r in gp_); pat = re.compile(r"(^| )u[A-Z]{1,3}[+\-.]")
        n2 = sum(bool(pat.search(r["signed_class_path"])) or bool(pat.search(r["periodic_module_statement"])) for r in pth); n3 = sum(bool(pat.search(r["unit"])) or bool(pat.search(r["call_wording"])) for r in md_)
        add("no own class 'u..' in the gene path, the class paths and the module table (nc = no sequence class)", "0 / 0 / 0", f"{n1} / {n2} / {n3}", note=f"{sum(r['label_path'] == 'nc' for r in gp_)} member rows with nc")
    tf = defaultdict(int)
    for name in sorted(os.listdir(T)):
        if name.endswith(".tsv") and name not in ("orthogroups.tsv", "orthogroup_membership.tsv", "group_presence_absence.tsv"):
            for r in U.read_tsv(os.path.join(T, name)):
                for k_, v_ in r.items():
                    if v_ in ("True", "False", "true", "false") or v_.endswith((": True", ": False")):
                        tf[name + ":" + k_] += 1
    add("booleans are written yes / no (no True / False cell in any table)", 0, sum(tf.values()), note="; ".join(f"{k_} {v_}" for k_, v_ in tf.items()) or "none")
    if getattr(E, "sd_pairs", None):
        l95n = sum(1 for cid in M.clusters if str(E.cl[cid].get("sd_source", "")).startswith("SD output set"))
        if l95n:
            got = lambda cid: tuple(int(E.cl[cid][k_]) for k_ in ("sd_pairs_contained_in_span", "sd_pairs_one_end_in_cluster", "sd_pairs_both_ends_overlap_span", "sd_pairs_both_ends_overlap_span_separate_ends", "sd_pairs_both_ends_hold_a_member_copy"))
            dis = [cid for cid in M.clusters if str(E.cl[cid].get("sd_pairs_contained_in_span", "")).isdigit() and got(cid) != E.sd_own[cid]]
            add("SD: contained / one end / both ends overlap / with separate ends / member copy at each end, by own interval overlap of sd_pairs.tsv = the join tables of the SD output set, in every cluster", 0, len(dis), note=("differ (own vs SD set): " + "; ".join(f"{x}: {E.sd_own[x]} vs {got(x)}" for x in dis[:14])) if dis else f"{l95n} clusters joined; clusters with arcs on the card: {len(E.sd_cards)}")
            add("SD: with_an_end_in_cluster = one_end + both_ends_overlap_span in every cluster", 0, sum(int(E.cl[c_]["sd_pairs_with_an_end_in_cluster"]) != int(E.cl[c_]["sd_pairs_one_end_in_cluster"]) + int(E.cl[c_]["sd_pairs_both_ends_overlap_span"]) for c_ in M.clusters))
        if l95n and E.sd_src.get("pairs"):
            rc = sd_recount(E.sd_src["pairs"], clu, U.read_tsv(os.path.join(T, "cluster_members.tsv"))); xs = {r["cluster_id"]: r for r in U.read_tsv(os.path.join(T, "cluster_x_sd.tsv"))}
            cols_ = dict(end="sd_pairs_with_an_end_in_cluster", both="sd_pairs_both_ends_overlap_span", both_sep="sd_pairs_both_ends_overlap_span_separate_ends", cont="sd_pairs_contained_in_span", cont_sep="sd_pairs_contained_in_span_separate_ends", hold="sd_pairs_both_ends_hold_a_member_copy")
            bad_ = [f"{c_}:{k_}" for c_ in rc for k_, col_ in cols_.items() if rc[c_].get(k_, 0) != int(xs[c_][col_])]
            add("SD: second recount from the files sd_pairs.tsv + clusters.tsv + cluster_members.tsv only = cluster_x_sd.tsv (6 columns x clusters)", 0, len(bad_), note=", ".join(bad_[:8]) or f"{6 * len(rc)} cells")
            for key, name in (("both_sep", "both ends overlap the span (separate ends)"), ("cont_sep", "contained in the span (separate ends)"), ("hold", "a member copy at each end (separate ends)")):
                for st_, what in ((False, "label clusters"), (True, "clusters of the family units")):
                    cl_ = [r for r in clu if r["counted_once"] == "yes" and r["cluster_set"].startswith("clusters of the family unit") == st_]
                    obs = " / ".join(str(sum(r["haplotype"] == h and rc[r["cluster_id"]].get(key, 0) > 0 for r in cl_)) for h in ("Gar", "Mac"))
                    exp_ = (M.run.get("sd_expected") or {}).get(("unit_" if st_ else "label_") + key)
                    add(f"SD: {what} counted once with a pair: {name}, Gar / Mac (second recount)", exp_ or "reported", obs, reported=not exp_)
            zero = [r["cluster_id"] for r in clu if int(xs[r["cluster_id"]]["sd_pairs_contained_in_span"]) == 0 and int(xs[r["cluster_id"]]["sd_pairs_one_end_in_cluster"]) == 0 and int(xs[r["cluster_id"]]["sd_pairs_with_an_end_in_cluster"]) > 0]
            add("SD: clusters that read 0 contained / 0 one end while an SD end overlaps them carry sd_pairs_with_an_end_in_cluster > 0 and a class other than 'no SD inside'", 0, sum(xs[c_]["sd_organisation_class_PROPOSAL"] in ("no SD inside", "") for c_ in zero), note=", ".join(zero) or "none")
            few = [c_ for c_, d_ in E.sd_cards.items() if len(d_["arcs"]) != min(60, d_["n_pairs"]) or sum(q_["contained"] for q_ in d_["arcs"]) > d_["n_contained"] or d_["n_pairs"] != int(E.cl[c_]["sd_pairs_both_ends_overlap_span"])]
            add("SD: arcs drawn on every card = pairs whose two ends overlap the span (at most 60 drawn, stated)", 0, len(few), note=", ".join(few[:6]) or f"{len(E.sd_cards)} cards with arcs")
        ends = {(x[0], x[1], x[2], x[3], x[4]) for x in E.sd if x[0] in L}
        gf = os.path.join(T, "hogweave_features.all.gff3")
        nsd = sum(1 for l_ in U.lines(gf) if "\tsegmental_duplication\t" in l_)
        add("hogweave_features.all.gff3: segmental_duplication features = ends of the SD pairs read (inside the sequence bounds: GFF3 check above)", len(ends), nsd)
    if hasattr(E, "prot") and not partial:
        allx = sum(1 for k, v in E.prot.items() if set(v[1].upper()) <= {"X"}) + sum(1 for k, v in E.cds.items() if set(v[1].upper()) <= {"N"})
        add("no all-X protein and no all-N CDS is written (copies inside masked intervals go to NO_SEQUENCE)", 0, allx, note=f"{sum(1 for k in M.copies if any('masked interval' in w for _, w in E.noseq.get(k, [])))} copies inside masked intervals have a NO_SEQUENCE reason")
        rel_n = [a_ for a_ in E.ann.values() if a_.get("identical_to_release_protein") in ("yes", "no")]
        if rel_n:
            add("release proteins: copies compared (informative; the exporter translation is the sequence written)", "reported", f"{sum(a_['identical_to_release_protein'] == 'yes' for a_ in rel_n)} identical of {len(rel_n)} compared", reported=True)
        add("stored alignments exported with the same sequence set as their tree", 0, getattr(E, "aln_mismatch", 0))
    # 11 outputs follow inputs: every promised file exists or has a row
    from . import layers as LY
    np_ = U.read_tsv(os.path.join(T, "outputs_not_produced.tsv"))
    listed = {r["output"] for r in np_}; pr = LY.promises(E)
    silent = [p_ for p_, _, _ in pr if not LY.promise_met(E, p_) and p_ not in listed]
    stale = [p_ for p_, _, _ in pr if LY.promise_met(E, p_) and p_ in listed]
    add("outputs follow inputs: every promised file or folder exists or has a row in outputs_not_produced.tsv", 0, len(silent), note=f"{len(pr)} promised outputs; {sum(1 for p_, _, _ in pr if p_ in listed)} listed as not produced" + ("; SILENT: " + ", ".join(silent[:5]) if silent else ""))
    n_lay, sil = layout_check(E, clu, com, np_)
    add("layout: every file of the layout table (second list, independent of the promise list of the writers) exists or is named in outputs_not_produced.tsv", 0, len(sil), note=f"{n_lay} entries" + ("; SILENT: " + ", ".join(sil[:6]) if sil else ""))
    add("outputs_not_produced.tsv lists no output that exists", 0, len(stale), note=", ".join(stale[:5]) or "none")
    add("outputs_not_produced.tsv: every row names the missing input", len(np_), sum(bool(r["missing_input"]) for r in np_), note=f"{len(np_)} outputs not produced")
    nt, dup = duplicate_headers(E.out)
    add("no duplicate column name in the header of any written table (tables/, annotation_release/, every folder; check runs apart)", 0, len(dup), note=f"{nt} tables read" + ("; " + ", ".join(dup[:6]) if dup else ""))
    if getattr(E, "release", None):
        from . import release as RL
        RL.checks(E.out, E.release, add)
    U.write_tsv(os.path.join(E.out, "CHECKS.tsv"), R, ["check", "expected","observed", "result", "note"], E.header + ["self-validation of the export; partial export (--family): folder checks are skipped" if partial else "self-validation of the export"])
    for r in R:
        E.log(f"  [{r['result']}] {r['check']}: {r['observed'][:140]}" + ("" if r["result"] == "pass" else f"  (expected {r['expected'][:140]})"))
    return R


def validate_gff(path, L, sorted_check=True):
    ids = set(); reg = {}; cnt = defaultdict(int); last = None; copies = set()
    order = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        first = fh.readline()
        if not first.startswith("##gff-version 3"):
            return False, "first line is not ##gff-version 3", cnt
        for n, l in enumerate(fh, 2):
            if l.startswith("##sequence-region"):
                q = l.split(); reg[q[1]] = (int(q[2]), int(q[3])); continue
            if l.startswith("#") or not l.strip():
                continue
            p = l.rstrip("\n").split("\t")
            if len(p) != 9:
                return False, f"line {n}: {len(p)} columns", cnt
            s, e = int(p[3]), int(p[4])
            if p[0] not in reg:
                return False, f"line {n}: sequence {p[0]} has no sequence-region line", cnt
            if not (reg[p[0]][0] <= s <= e <= reg[p[0]][1]):
                return False, f"line {n}: {p[0]}:{s}-{e} outside the sequence-region", cnt
            m = re.search(r"(?:^|;)ID=([^;]+)", p[8]); par = re.search(r"(?:^|;)Parent=([^;]+)", p[8])
            if par:
                for x in par.group(1).split(","):
                    if x not in ids:
                        return False, f"line {n}: Parent {x} not defined before its child", cnt
            if m:
                ids.add(m.group(1))
            cnt[p[2]] += 1
            if p[2] == "cluster_member":
                c = re.search(r"copy_id=([^;]+)", p[8])
                if c:
                    copies.add(c.group(1))
            if not par and "hogweave_member=yes" in p[8]:
                cnt["_member_genes"] += 1
            if sorted_check:
                key = (p[0], s)
                if last is not None and key[0] == last[0] and key[1] < last[1]:
                    return False, f"line {n}: not sorted by start", cnt
                last = key
    cnt["_copies"] = len(copies)
    return True, "valid", cnt

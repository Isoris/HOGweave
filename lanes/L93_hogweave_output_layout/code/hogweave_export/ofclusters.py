"""Entry point 'OrthoFinder in, clusters out' (check-run level, not of record).

Reads an OrthoFinder Orthogroups.tsv + one GFF3 per genome and calls the physical clusters of EVERY orthogroup by the distance
rule of the record (gap <= 500 kb from the running maximum end, >= 3 members on one chromosome of one genome; both are options).
--group-by orthogroup (default) or family-label (a label table: the catalogue membership of the record by default).
Then compares with the record: the cluster table of the catalogue labels, and the clusters of the two family units."""
import os, re, datetime
from collections import defaultdict
from . import util as U, VERSION


def gap_clusters(items, gap, min_members):
    """items: dicts(group, hap, chrom, start, end, id). Same linkage as gfcrank.legacy_gap_clusters / gfcgraph.views.gap_rule_caller:
    a new run starts when start - (running maximum end) - 1 > gap. Returns runs with >= min_members."""
    by = defaultdict(list)
    for m in items:
        by[(m["group"], m["hap"], m["chrom"])].append(m)
    out = []
    for (grp, hap, chrom), ms in by.items():
        ms.sort(key=lambda m: (m["start"], m["end"], m["id"]))
        cur = []; cur_end = None
        for m in ms + [None]:
            if m is None or (cur and m["start"] - cur_end - 1 > gap):
                if len(cur) >= min_members:
                    out.append(dict(group=grp, hap=hap, chrom=chrom, start=min(x["start"] for x in cur), end=max(x["end"] for x in cur), n_members=len(cur), ids=[x["id"] for x in cur]))
                cur = []
            if m is not None:
                cur.append(m); cur_end = max(cur_end, m["end"]) if len(cur) > 1 else m["end"]
    out.sort(key=lambda c: (c["group"], c["hap"], U.natkey(c["chrom"]), c["start"]))
    n = defaultdict(int)
    for c in out:
        n[(c["group"], c["hap"])] += 1
        c["cluster_id"] = f"{c['group']}-{c['hap'][0]}{n[(c['group'], c['hap'])]:02d}"
    return out


def read_gff_genes(path, hap):
    """gene coordinates and transcript -> gene of one GFF3 (gene / mRNA lines only)"""
    genes = {}; tx = {}
    with open(path, encoding="utf-8", errors="replace") as fh:
        for l in fh:
            if l.startswith("#"):
                continue
            p = l.split("\t", 9)
            if len(p) < 9:
                continue
            if p[2] in ("gene", "pseudogene"):
                m = re.search(r"(?:^|;)ID=([^;\n]+)", p[8])
                if m:
                    g = m.group(1); g = g[5:] if g.startswith("gene-") else g
                    genes[g] = dict(hap=hap, chrom=p[0], start=int(p[3]), end=int(p[4]), strand=p[6])
            elif "Parent=gene-" in p[8] or p[2] in ("mRNA", "transcript"):
                m = re.search(r"(?:^|;)ID=([^;\n]+)", p[8]); q = re.search(r"(?:^|;)Parent=([^;\n]+)", p[8])
                if m and q:
                    g = q.group(1); tx[m.group(1)] = g[5:] if g.startswith("gene-") else g
    return genes, tx


def masked(masks, chrom, s, e):
    return any(ch == chrom and s <= b and e >= a for ch, a, b in masks)


def main(P, a, log):
    of = P.get("orthofinder", {}); og_file = a.orthogroups or of.get("orthogroups", "")
    g = P.get("genomes", {}); haps = [h for h in ("Gar", "Mac") if h in g and os.path.exists(g[h].get("gff3", ""))]
    log(f"from-orthofinder: Orthogroups {og_file}\n  GFF3: " + "; ".join(g[h]["gff3"] for h in haps) + f"\n  rule: gap <= {a.gap} bp from the running maximum end, >= {a.min_members} members; group by {a.group_by}")
    if not os.path.exists(og_file):
        raise SystemExit("Orthogroups.tsv not found: give --orthogroups or set orthofinder.orthogroups in the paths file (OrthoFinder writes it to Results_*/Orthogroups/Orthogroups.tsv)")
    if not haps:
        raise SystemExit("no annotation GFF3 found: set genomes.<name>.gff3 in the paths file")
    out = os.path.join(a.out or P["out_root"], P["default_run"], "orthogroup_clusters_all")
    if a.dry_run:
        log(f"would write {out}\\tables\\orthogroup_clusters.tsv, orthogroup_presence_absence.tsv / .Rtab, COMPARISON_with_record.tsv, summary lines"); return 0
    masks = []
    if os.path.exists(g.get("masks_bed", "")):
        for l in U.lines(g["masks_bed"]):
            p = l.split("\t")
            if len(p) >= 3:
                masks.append((p[0], int(p[1]) + 1, int(p[2])))
    genes = {}; tx = {}
    for h in haps:
        gg, tt = read_gff_genes(g[h]["gff3"], h); genes[h] = gg; tx[h] = tt
        log(f"  {h}: {len(gg)} genes, {len(tt)} transcripts in the GFF3")
    idm = {}
    if of.get("id_map") and os.path.exists(of["id_map"]):
        ca, cb = of.get("id_map_columns", ["id_v4", "default_id"]); sp = {g[h]["orthofinder_column"] for h in haps}
        with open(of["id_map"], encoding="utf-8") as fh:
            head = fh.readline().rstrip("\n").split("\t"); ia, ib, isp = head.index(ca), head.index(cb), head.index("species")
            for l in fh:
                p = l.rstrip("\n").split("\t")
                if p[isp] in sp:
                    idm[p[ia]] = p[ib]
    col = {g[h]["orthofinder_column"]: h for h in haps}
    items = []; stat = defaultdict(int); og_of_gene = defaultdict(set)
    with open(og_file, encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").split("\t"); idx = {i: col[s] for i, s in enumerate(head) if s in col}
        if not idx:
            raise SystemExit(f"no column of Orthogroups.tsv matches the genomes of the paths file ({', '.join(col)})")
        for l in fh:
            p = l.rstrip("\n").split("\t"); stat["orthogroups"] += 1
            for i, h in idx.items():
                seen = set()
                for x in (p[i] if i < len(p) else "").split(","):
                    x = x.strip()
                    if not x:
                        continue
                    stat[h + "_ids"] += 1
                    t = idm.get(x, x); gene = tx[h].get(t) or (t if t in genes[h] else None)
                    if not gene or gene not in genes[h]:
                        stat[h + "_ids_not_in_gff"] += 1; continue
                    if gene in seen:
                        continue
                    seen.add(gene); q = genes[h][gene]
                    if masked(masks, q["chrom"], q["start"], q["end"]):
                        stat[h + "_genes_masked"] += 1; continue
                    og_of_gene[(h, gene)].add(p[0])
                    items.append(dict(group=p[0], hap=h, chrom=q["chrom"], start=q["start"], end=q["end"], id=f"{h}:{gene}"))
    label_items = None
    cat = P["runs"][P["default_run"]].get("catalogue") or {}
    if os.path.exists(cat.get("membership", "")):
        label_items = []; seen = set()
        for r in U.read_tsv(cat["membership"]):
            k = (r["gfc_id"], r["hap"], r["gid"])
            if k in seen or masked(masks, r["chrom"], int(r["start"]), int(r["end"])):
                continue
            seen.add(k); label_items.append(dict(group=r["gfc_id"], hap=r["hap"], chrom=r["chrom"], start=int(r["start"]), end=int(r["end"]), id=r["hap"] + ":" + r["gid"]))
    use = items
    if a.group_by == "family-label":
        if label_items is None:
            raise SystemExit("--group-by family-label needs a label table (catalogue.membership in the paths file: columns gfc_id, hap, gid, chrom, start, end)")
        use = label_items
    cl = gap_clusters(use, a.gap, a.min_members)
    hdr = [f"{VERSION}; command from-orthofinder; written {datetime.date.today().isoformat()}; CHECK-RUN LEVEL, NOT OF RECORD",
           f"input: {og_file}; GFF3: " + "; ".join(g[h]["gff3"] for h in haps), f"rule: one group ({a.group_by}), one genome, one chromosome; a new cluster starts when start - (running maximum end) - 1 > {a.gap} bp; kept with >= {a.min_members} members; genes inside masked intervals left out",
           "universe: annotated genes that are members of an orthogroup (one transcript per gene in the OrthoFinder input); recovered copies without a gene model are NOT in this universe"]
    T = os.path.join(out, "tables")
    U.write_tsv(os.path.join(T, "orthogroup_clusters.tsv"), [dict(c, haplotype=c["hap"], chromosome=c["chrom"], span_bp=c["end"] - c["start"] + 1, member_ids=", ".join(c["ids"])) for c in cl],
                ["cluster_id", "group", "haplotype", "chromosome", "start", "end", "span_bp", "n_members", "member_ids"], hdr + ["one row per cluster; group = " + a.group_by])
    grp = defaultdict(lambda: defaultdict(list))
    for c in cl:
        grp[c["group"]][c["hap"]].append(c)
    tot = defaultdict(lambda: defaultdict(int))
    for m in use:
        tot[m["group"]][m["hap"]] += 1
    rows = []
    for gr in sorted(tot):
        r = dict(group=gr)
        for h in haps:
            cs = grp[gr].get(h, [])
            r[f"{h}_genes"] = tot[gr].get(h, 0); r[f"{h}_clusters"] = len(cs); r[f"{h}_genes_in_clusters"] = sum(c["n_members"] for c in cs); r[f"{h}_cluster_ids"] = ", ".join(c["cluster_id"] for c in cs) or "none"
        r["state"] = "clusters on both haplotypes" if all(grp[gr].get(h) for h in haps) else ("clusters on one haplotype only" if any(grp[gr].get(h) for h in haps) else "no cluster (fewer than %d members within the gap on any chromosome)" % a.min_members)
        rows.append(r)
    U.write_tsv(os.path.join(T, "orthogroup_presence_absence.tsv"), rows, ["group", "state"] + [f"{h}_{s}" for h in haps for s in ("genes", "clusters", "genes_in_clusters", "cluster_ids")],
                hdr + ["Roary-style: one row per group (every group with a gene on a haplotype, clustered or not), columns per haplotype: genes, clusters, genes in clusters, cluster ids"])
    with open(os.path.join(T, "orthogroup_presence_absence.Rtab"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("Group\t" + "\t".join(f"{h}_has_cluster" for h in haps) + "\n")
        for r in rows:
            fh.write(r["group"] + "\t" + "\t".join("1" if r[f"{h}_clusters"] else "0" for h in haps) + "\n")
    n_any = sum(1 for r in rows if any(r[f"{h}_clusters"] for h in haps)); n_both = sum(1 for r in rows if all(r[f"{h}_clusters"] for h in haps))
    S = [f"OrthoFinder in, clusters out ({a.group_by}; gap {a.gap} bp, minimum {a.min_members}; check-run level, not of record)",
         f"Groups with a gene on a haplotype\t{len(rows)}", f"Groups with at least one cluster on a haplotype\t{n_any}", f"Groups with a cluster on both haplotypes\t{n_both}"] + \
        [f"Clusters, {h}\t{sum(c['hap'] == h for c in cl)}\t(genes in clusters {sum(c['n_members'] for c in cl if c['hap'] == h)})" for h in haps] + \
        [f"{k}\t{v}" for k, v in sorted(stat.items())]
    # ---- comparison with the record
    C = []
    if label_items is not None and os.path.exists(cat.get("cluster_table", "")):
        rec = U.read_tsv(cat["cluster_table"])
        mine = gap_clusters(label_items, a.gap, a.min_members)
        rs = {(r["gfc_id"], r["hap"], r["chrom"], int(r["start"]), int(r["end"]), int(r["copies"])) for r in rec}
        ms = {(c["group"], c["hap"], c["chrom"], c["start"], c["end"], c["n_members"]) for c in mine}
        C.append(dict(comparison="cluster table of the catalogue labels (record) vs this command with --group-by family-label on the same label table", record=f"{len(rs)} clusters (Gar {sum(1 for r in rs if r[1] == 'Gar')} / Mac {sum(1 for r in rs if r[1] == 'Mac')})",
                      this_command=f"{len(ms)} clusters (Gar {sum(1 for r in ms if r[1] == 'Gar')} / Mac {sum(1 for r in ms if r[1] == 'Mac')})", identical_clusters=len(rs & ms), only_in_record=len(rs - ms), only_here=len(ms - rs),
                      reading="reproduces the record" if rs == ms else "differences: " + "; ".join(f"{x[0]} {x[1]} {x[2]}:{x[3]}-{x[4]} ({x[5]})" for x in sorted(rs ^ ms)[:6])))
        # orthogroup grouping against the label clusters: how many label clusters are found again as one orthogroup cluster
        ogc = gap_clusters(items, a.gap, a.min_members); best = 0; split = 0
        byc = defaultdict(list)
        for c in ogc:
            byc[(c["hap"], c["chrom"])].append(c)
        for r in mine:
            s = set(r["ids"]); hit = [c for c in byc[(r["hap"], r["chrom"])] if c["start"] <= r["end"] and c["end"] >= r["start"] and s & set(c["ids"])]
            if any(set(c["ids"]) == s for c in hit):
                best += 1
            elif hit:
                split += 1
        C.append(dict(comparison="label clusters of the record vs clusters by ORTHOGROUP (default grouping)", record=f"{len(mine)} label clusters", this_command=f"{len(ogc)} orthogroup clusters genome-wide",
                      identical_clusters=best, only_in_record=len(mine) - best - split, only_here="not applicable",
                      reading=f"{best} label clusters are one orthogroup cluster with the same members; {split} overlap orthogroup clusters with other member sets (a label holds several orthogroups, or an orthogroup holds genes without the label name); {len(mine) - best - split} have no orthogroup cluster (their members sit in different orthogroups or in none). The record clusters by FAMILY LABEL: --group-by family-label reproduces it, --group-by orthogroup does not."))
    # the two family units: clusters of the unit's counted copies (from the export of the record, when it exists)
    cop = os.path.join(a.out or P["out_root"], P["default_run"], "tables", "copies.tsv")
    for u in P["runs"][P["default_run"]].get("units", []):
        exp = (u.get("expected") or {}).get("clusters")
        if os.path.exists(cop) and exp:
            rows_c = [r for r in U.read_tsv(cop) if r["family_unit"] == u["id"] and r["counted"] == "yes"]
            it = [dict(group=u["id"], hap=r["haplotype"], chrom=r["chromosome"], start=int(r["start"]), end=int(r["end"]), id=r["copy_id"]) for r in rows_c]
            mine = gap_clusters(it, a.gap, a.min_members)
            ann = gap_clusters([m for m, r in zip(it, rows_c) if r["has_gene_model"] == "yes" and r["annotated"] == "yes"], a.gap, a.min_members)
            ogs = {r["orthogroup"] for r in rows_c if r["orthogroup"].startswith("OG")}
            ogu = gap_clusters([dict(m, group=u["id"]) for m in items if m["group"] in ogs], a.gap, a.min_members)
            C.append(dict(comparison=f"family unit {u['id']}: clusters of the record (hogweave view, counted copies with recovered copies) vs the rule applied here to the same counted copies", record=f"{exp} clusters",
                          this_command=f"{len(mine)} clusters (Gar {sum(c['hap'] == 'Gar' for c in mine)} / Mac {sum(c['hap'] == 'Mac' for c in mine)})", identical_clusters="see reading", only_in_record="see reading", only_here="see reading",
                          reading=("reproduces the record count" if len(mine) == exp else f"count differs by {len(mine) - exp}") + f"; with annotated gene models only: {len(ann)} clusters; from OrthoFinder alone (genes of the unit's {len(ogs)} orthogroups, pooled): {len(ogu)} clusters. "
                                  "The unit of record is wider than its orthogroups (domain / candidate route, recovered copies without a gene model), so OrthoFinder + GFF3 alone cannot give the record's clusters: stage 3 of the flow (candidate table) is needed."))
    if C:
        U.write_tsv(os.path.join(T, "COMPARISON_with_record.tsv"), C, ["comparison", "record", "this_command", "identical_clusters", "only_in_record", "only_here", "reading"], hdr)
        S += ["", "Comparison with the record"] + [f"{c['comparison']}\t{c['record']}\t{c['this_command']}\t{c['reading']}" for c in C]
    U.write_text(os.path.join(out, "summary_statistics.txt"), "\n".join(S) + "\n")
    U.write_text(os.path.join(out, "README_FIRST.txt"), "orthogroup_clusters_all: 'OrthoFinder in, clusters out'.\nCheck-run level, NOT OF RECORD. Made by: python -m hogweave_export from-orthofinder.\ntables/orthogroup_clusters.tsv (one row per cluster), tables/orthogroup_presence_absence.tsv + .Rtab (one row per group), tables/COMPARISON_with_record.tsv, summary_statistics.txt.\n" + "\n".join(hdr) + "\n")
    for s in S:
        log("  " + s[:400])
    return 0

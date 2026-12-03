"""`python -m hogweave_export release`: the gene-cluster ANNOTATION RELEASE, a compact self-standing folder built from the tables
of a finished export (run of record only): <out>/<run>/annotation_release/.

It is the '01 Genomes and annotations' part for gene clusters: one annotation layer (clusters, members, organisation,
relationships, OG / tree-group relationships, family library, trees, presence / absence) with a data dictionary, a manifest
and a README. Formats follow the object: clusters as GFF3 / BED / TSV, relationships as TSV (+ Parquet when pyarrow is
installed), SD links as BEDPE. Nothing is computed here that is not in the export tables, except joins and the confidence
flags, whose rule is written in the README and in the data dictionary."""
import os, re, io, gzip, glob, json, tarfile, datetime
from collections import defaultdict, OrderedDict
from .orgsd import SD_DEF as SD_TEXT
from . import util as U, VERSION, dictionary as DIC, schema as S

PRE = "geneclusters"
SD_ATTR = ("sd_pairs_with_an_end_in_cluster", "sd_pairs_both_ends_overlap_span", "sd_pairs_contained_in_span", "sd_pairs_both_ends_hold_a_member_copy", "sd_organisation_class_PROPOSAL")
SDL = "provisional, SD pairs not frozen"
LAYER = "gene-cluster annotation layer of HOGweave"


def _rd(out, name):
    p = os.path.join(out, "tables", name)
    return U.read_tsv(p) if os.path.exists(p) else []


def _wgz(path, text):
    with open(path, "wb") as raw:          # mtime 0 and no file name in the header: the same content gives the same bytes
        with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as gz:
            gz.write(text.encode("utf-8"))


def _tsv_text(rows, cols, head):
    b = io.StringIO()
    for h in head:
        b.write("# " + h + "\n")
    b.write("\t".join(cols) + "\n")
    for r in rows:
        b.write("\t".join(U.clean(r.get(c, "")) for c in cols) + "\n")
    return b.getvalue()


def copy_tier(c, ann):
    """ordinal evidence tier of a copy, by rule (no score): 0 not counted; 1 counted + annotated protein-coding gene model with a CDS feature, without a flagged model label and without internal stop;
    2 counted + annotated gene model with a flagged model label (frameshift, stop, start lost, partial), or an internal stop in the exporter translation, or no CDS feature in the annotation of record; 3 counted candidate locus without a gene model"""
    if c["counted"] != "yes":
        return "0"
    if c["has_gene_model"] != "yes" or not c["annotated"].startswith("yes"):
        return "3"
    lab = (ann.get("model_label", "") or "").lower(); stops = ann.get("internal_stop_codons", "0")
    flagged = any(w in lab for w in TIER2_LABELS) or (stops.isdigit() and int(stops) > 0) or (ann.get("partial", "no") not in ("no", "not available", "")) or no_cds(ann)
    return "2" if flagged else "1"


TIER2_LABELS = ("frameshift", "stop", "start_lost", "partial")          # the rule of the README, word for word: in-frame insertions / deletions alone do not change the tier


def no_cds(ann):
    return ann.get("transcript_id", "").startswith("none:")


def build(out, P, run_id, kind, log=print, sd_pairs_file=""):
    if kind != "run of record":
        log("annotation release: only the run of record is released (check runs are excluded)"); return None
    rel = os.path.join(out, "annotation_release"); os.makedirs(rel, exist_ok=True)
    asm = P.get("genomes", {}).get("assembly", "assembly").replace(" ", "_")
    head = [f"{LAYER}, run of record {run_id}; {VERSION}; assembly {P.get('genomes', {}).get('assembly', '')}; sequence names as in the assembly FASTA of record; SD columns {SDL}",
            "haplotypes: Gar = C. gariepinus haplotype, Mac = C. macrocephalus haplotype of the F1 assembly; coordinates 1-based closed (BED / BEDPE: 0-based half-open)"]
    clu = _rd(out, "clusters.tsv"); cop = _rd(out, "copies.tsv"); mem = _rd(out, "cluster_members.tsv"); comp = _rd(out, "components.tsv"); edges = _rd(out, "cluster_edges.tsv")
    org = {r["cluster_id"]: r for r in _rd(out, "organisation_per_cluster.tsv")}; gpath = _rd(out, "organisation_gene_path.tsv"); mods = _rd(out, "organisation_modules.tsv")
    sdx = {r["cluster_id"]: r for r in _rd(out, "cluster_x_sd.tsv")}; ann = {r["copy_id"]: r for r in _rd(out, "copy_annotation.tsv")}
    tgm = _rd(out, "tree_group_membership.tsv"); tg = {r["tree_group"]: r for r in _rd(out, "tree_groups.tsv")}; spc = _rd(out, "orthogroup_x_species_counts.tsv")
    C = {r["copy_id"]: r for r in cop}; K = {r["cluster_id"]: r for r in clu}
    members = defaultdict(list); mcoord = {}
    for r in mem:
        members[r["cluster_id"]].append(r["copy_id"]); mcoord[(r["cluster_id"], r["copy_id"])] = (r.get("member_start", ""), r.get("member_end", ""))
    cls_of = {}          # (cluster, copy id) -> sequence class ('nc' = member without a sequence class)
    for r in gpath:
        if r["unit_kind"] == "member":
            cls_of[(r["cluster_id"], r["copy_id"])] = r["label_path"]
    units = [u["id"] for u in P.get("runs", {}).get(run_id, {}).get("units", [])]; unit_names = [u.get("name", u["id"]) for u in P.get("runs", {}).get(run_id, {}).get("units", [])]
    uw = " and ".join(unit_names) or "no family unit"
    gv = ", ".join(sorted({str(v) for k, v in (U.read_json(os.path.join(out, "run_info.json")).get("tool_versions", {}) if os.path.exists(os.path.join(out, "run_info.json")) else {}).items() if k.startswith("gfcgraph")}))
    files = OrderedDict(); dd = []; np_rows = []

    def dictionary(fname, rows, cols, defs, one_row):
        for c in cols:
            vals = [U.clean(r.get(c, "")) for r in rows]          # ALL rows: a value that occurs once is in the list
            nums = [v for v in vals if re.fullmatch(r"-?\d+", v)]; flo = [v for v in vals if re.fullmatch(r"-?\d*\.\d+(e-?\d+)?|-?\d+(\.\d+)?e-?\d+", v)]
            unit = DIC.unit_of(c); numeric = unit not in ("none",)
            typ = "integer" if vals and nums and len(nums) == len(vals) else "number" if vals and nums + flo and len(nums) + len(flo) == len(vals) else \
                ("integer, or words when the value does not exist" if not flo else "number, or words when the value does not exist") if numeric and nums + flo else "text"
            d = defs.get(c) or DIC.definition(c) or DEFS.get(c) or S.EXTRA_COLS.get(c, "")
            dd.append(dict(file=fname, one_row_is=one_row, column=c, type=typ, unit=unit, allowed_values=DIC.allowed(vals, typ) if vals else "no row in this release", description=d or "NOT DEFINED"))

    def put(name, rows, cols, one_row, defs=None, gz=True, extra_head=()):
        fn = f"{asm}.{PRE}.{name}.tsv" + (".gz" if gz else "") if not name.startswith("OG") else f"{asm}.{name}.tsv" + (".gz" if gz else "")
        txt = _tsv_text(rows, cols, head + [f"one row = {one_row}"] + list(extra_head))
        if gz:
            _wgz(os.path.join(rel, fn), txt)
        else:
            U.write_text(os.path.join(rel, fn), txt)
        files[fn] = (len(rows), one_row); dictionary(fn, rows, cols, defs or {}, one_row)
        return fn
    # ---------------- confidence flags
    tier = {k: copy_tier(c, ann.get(k, {})) for k, c in C.items()}
    cflags = {}
    for cid, k in K.items():
        ms = members.get(cid, []); t = [tier[x] for x in ms]
        o = org.get(cid, {})
        fl = ["counted_once" if k["counted_once"] == "yes" else "second_label_not_counted", "gene_models_only" if all(x in ("1", "2") for x in t) else "holds_candidate_loci_without_gene_model" if "3" in t else "holds_copies_not_counted",
              "tree_groups_of_record" if k["n_tree_groups"].isdigit() else "orthogroup_layer_only", k["counterpart_class"] + ("_same_component" if k["partner_clusters"] != "none" else "_on_the_locus_map_not_joined" if k["counterpart_class"] == "counterpart_cluster" else ""),
              "organisation_computed" if o.get("organisation") == "computed" else "organisation_not_computed"]
        if k["n_residual_groups"].isdigit() and int(k["n_residual_groups"]) > 0:
            fl.append("residual_groups_present")
        if k["LG15_mask"] not in ("no",) and "overlaps" in k["LG15_mask"]:
            fl.append("overlaps_masked_interval")
        if any(no_cds(ann.get(x, {})) for x in ms):
            fl.append("holds_gene_models_without_a_CDS_feature")
        cflags[cid] = "; ".join(fl)
    # ---------------- annotations (one row per cluster)
    arows = []
    ocols = [c for c in (next(iter(org.values())).keys() if org else []) if c not in ("cluster_id", "source_cluster_id", "family_id")]
    scols = [c for c in (next(iter(sdx.values())).keys() if sdx else []) if c not in ("cluster_id", "family_id", "chromosome", "start", "end")]
    kcols = [c for c in (clu[0].keys() if clu else []) if c not in ("folder", "figures") and c not in scols]
    crow = {r["component_id"]: r for r in comp}
    for cid, k in K.items():
        ms = [C[x] for x in members.get(cid, [])]
        st = "".join(m["strand"] if m["strand"] in "+-" else "." for m in ms)
        runs = re.findall(r"\++|-+|\.+", st)
        r = dict({c: k[c] for c in kcols})
        r.update(strand_plus=st.count("+"), strand_minus=st.count("-"), strand_runs_of_members=" ".join(f"{len(x)}{x[0]}" for x in runs) or "none", n_copies_tier1=sum(tier[m["copy_id"]] == "1" for m in ms), n_copies_tier2=sum(tier[m["copy_id"]] == "2" for m in ms),
                 n_copies_tier3=sum(tier[m["copy_id"]] == "3" for m in ms), n_copies_tier0=sum(tier[m["copy_id"]] == "0" for m in ms), component_state=crow.get(k["component_id"], {}).get("state", "not in the components table"),
                 confidence_flags=cflags[cid], run_kind="run of record")
        for c in ocols:
            r[c] = org.get(cid, {}).get(c, "not computed")
        for c in scols:
            r[c] = sdx.get(cid, {}).get(c, "not assessed")
        arows.append(r)
    acols = kcols + ["strand_plus", "strand_minus", "strand_runs_of_members", "n_copies_tier1", "n_copies_tier2", "n_copies_tier3", "n_copies_tier0", "component_state", "confidence_flags", "run_kind"] + [c for c in ocols if c not in kcols] + scols          # 'organisation' is in clusters.tsv and in organisation_per_cluster.tsv: written once
    put("annotations", arows, acols, "one gene cluster: its complete characterisation (position, copies, groups, component and counterpart, orientation, internal organisation, SD overlay, confidence flags)")
    # ---------------- members (copy x cluster)
    mrows = []

    def pid(a):
        v = a.get("release_protein_id", "not available")
        return "no protein id in the release protein file for this transcript (transcript_id identifies the protein)" if v.lower() in ("na", "none", "") else v
    for r in mem:
        c = C[r["copy_id"]]; a = ann.get(r["copy_id"], {})
        gid = c["gene_id"]
        mrows.append(dict(cluster_id=r["cluster_id"], family_id=K[r["cluster_id"]]["family_id"], rank_in_cluster=r["rank_in_cluster"], copy_id=r["copy_id"], gene_id=gid, release_protein_id=pid(a), transcript_id=a.get("transcript_id", "not available"),
                          haplotype=c["haplotype"], chromosome=c["chromosome"], start=r.get("member_start", c["start"]), end=r.get("member_end", c["end"]), copy_record_start=c["start"], copy_record_end=c["end"], strand=c["strand"], product=a.get("product", "not available"), orthogroup=c["orthogroup"], tree_group=c["tree_group"], group_kind=c["group_kind"],
                          sequence_class=cls_of.get((r["cluster_id"], r["copy_id"]), "not computed: no gene path for this copy in this cluster"), counted=c["counted"], counted_why=c["counted_why"],
                          annotated=c["annotated"], state=c["assignment_state"], position_class=c["position_class"], primary_cluster_of_the_copy=r["primary_cluster_of_the_copy"], mask_state=c["mask_state"], evidence_tier=tier[r["copy_id"]],
                          confidence_flags="; ".join(["counted" if c["counted"] == "yes" else "not_counted", "gene_model" if c["has_gene_model"] == "yes" else "candidate_locus_without_gene_model",
                                                      "in_a_residual_group" if c["group_kind"].startswith("residual") else "in_a_tree_group" if not c["tree_group"].startswith("none") else "no_tree_group"] + (["inside_masked_interval"] if c["mask_state"] != "no" else []) + (["no_CDS_feature"] if no_cds(a) else []))))
    mcols = list(mrows[0].keys()) if mrows else ["cluster_id"]
    put("members", mrows, mcols, "one copy in one cluster that lists it (a copy listed by two clusters has two rows)")
    # copies outside every cluster: kept in the release (complete layer)
    orows = [dict(copy_id=k, gene_id=c["gene_id"], haplotype=c["haplotype"], chromosome=c["chromosome"], start=c["start"], end=c["end"], strand=c["strand"], family_unit=c["family_unit"], family_labels=c["family_labels"], orthogroup=c["orthogroup"],
                  tree_group=c["tree_group"], group_kind=c["group_kind"], counted=c["counted"], counted_why=c["counted_why"], annotated=c["annotated"], state=c["assignment_state"], position_class=c["position_class"], mask_state=c["mask_state"], evidence_tier=tier[k])
             for k, c in C.items() if c["cluster_id"] == "not in a cluster"]
    put("copies_outside_clusters", orows, list(orows[0].keys()) if orows else ["copy_id"], "one copy of the run that is in no cluster (dispersed or below the minimum of three within 500 kb)")
    # ---------------- organisation
    gcols = [c for c in (gpath[0].keys() if gpath else [])]
    put("organisation", gpath, gcols or ["cluster_id"], "one unit of a cluster path in genomic order (member gene, other gene inside the span, pseudogene record, assembly gap)")
    put("organisation_modules", mods, list(mods[0].keys()) if mods else ["cluster_id"], "one repeated block found in the class path of a cluster (called or not, with the reason)")
    # ---------------- relationships + SD links
    rrows = []
    for e in edges:
        if e["both_ends_clusters"] != "yes":
            continue
        a_, b_ = K.get(e["cluster_a"]), K.get(e["cluster_b"])
        rrows.append(dict(cluster_a=e["cluster_a"], cluster_b=e["cluster_b"], relationship_class=("positional counterpart across the haplotypes" if e["edge_class"] == "position" and a_ and b_ and a_["haplotype"] != b_["haplotype"] else "position, same haplotype" if e["edge_class"] == "position" else e["edge_class"]),
                          detail=e["edge_detail"], evidence=e["evidence_type"], support=e["support"], orientation=e["orientation"], n_shared_groups=e["n_shared"], shared_groups=e["shared_groups"], family_id=e["family_id"], status="run of record"))
    sdfile = sd_pairs_file or os.path.join(P.get("sd_output_set", ""), "tables", "sd_pairs.tsv")
    bedpe = []; nsd = 0
    if os.path.exists(sdfile):
        byc = defaultdict(list)
        for cid, k in K.items():
            byc[k["chromosome"]].append((int(k["start"]), int(k["end"]), cid))
        hit = lambda ch, s, e: sorted([cid for (a_, b_, cid) in byc.get(ch, []) if s <= b_ and e >= a_], key=U.natkey)
        for p in U.read_tsv(sdfile):
            ca = hit(p["A_chromosome"], int(p["A_start"]), int(p["A_end"])); cb = hit(p["B_chromosome"], int(p["B_start"]), int(p["B_end"]))
            if not ca and not cb:
                continue
            nsd += 1
            bedpe.append("\t".join([p["A_chromosome"], str(int(p["A_start"]) - 1), p["A_end"], p["B_chromosome"], str(int(p["B_start"]) - 1), p["B_end"], p["pair_id"], p.get("identity_pct", "."), ".", ".",
                                    p.get("orientation", "not recorded"), "; ".join(ca) or "none", "; ".join(cb) or "none", p.get("ends_overlap_each_other", "not recorded"), SDL]))
            for x in ca:
                for y in cb:
                    rrows.append(dict(cluster_a=x, cluster_b=y, relationship_class="SD pair (" + SDL + ")" + (": both ends overlap the same cluster" if x == y else ""), detail=p["pair_id"], evidence="SD output set of lane L95 (sd_pairs.tsv), ends placed in clusters by interval overlap",
                                      support="identity " + p.get("identity_pct", "not recorded") + " %", orientation=p.get("orientation", "not recorded"), n_shared_groups="not applicable", shared_groups="not applicable",
                                      family_id=K[x]["family_id"] if K[x]["family_id"] == K[y]["family_id"] else K[x]["family_id"] + " / " + K[y]["family_id"], status=SDL))
        fn = f"{asm}.{PRE}.sd_links.bedpe"
        U.write_text(os.path.join(rel, fn), "".join("# " + h + "\n" for h in head) + "#chrom1\tstart1\tend1\tchrom2\tstart2\tend2\tpair_id\tidentity_pct\tstrand1\tstrand2\torientation\tclusters_at_end_1\tclusters_at_end_2\tends_overlap_each_other\tstatus\n" + "\n".join(bedpe) + ("\n" if bedpe else ""))
        files[fn] = (len(bedpe), "one SD pair with at least one end inside a gene cluster (BEDPE, 0-based half-open; " + SDL + ")")
        for c, d in (("chrom1", "sequence of end 1"), ("start1", "start of end 1, 0-based"), ("end1", "end of end 1"), ("chrom2", "sequence of end 2"), ("start2", "start of end 2, 0-based"), ("end2", "end of end 2"), ("pair_id", "id of the SD pair in the SD output set"),
                     ("identity_pct", "identity of the pair, percent"), ("strand1", "not used (.)"), ("strand2", "not used (.)"), ("orientation", "direct / inverted, as stored in the SD output set"), ("clusters_at_end_1", "gene clusters overlapped by end 1, or none"),
                     ("clusters_at_end_2", "gene clusters overlapped by end 2, or none"), ("ends_overlap_each_other", "yes / no: the two ends of the pair overlap each other"), ("status", SDL)):
            dd.append(dict(file=fn, one_row_is=files[fn][1], column=c, type="integer" if c in ("start1", "end1", "start2", "end2") else "text", unit="bp" if c in ("start1", "end1", "start2", "end2") else "percent" if c == "identity_pct" else "none", allowed_values="see description", description=d))
    else:
        np_rows.append(dict(output=f"{asm}.{PRE}.sd_links.bedpe; SD rows of relationships", missing_input="sd_pairs.tsv of the SD output set"))
    put("relationships", rrows, ["cluster_a", "cluster_b", "relationship_class", "detail", "evidence", "support", "orientation", "n_shared_groups", "shared_groups", "family_id", "status"], "one relationship between two gene clusters (positional counterpart across the haplotypes, shared orthogroup, shared tree group, SD pair)",
        extra_head=["an SD pair is repeated for every label and unit that lists a cluster at its ends (one locus can be a label cluster, a second label and a unit cluster): count SD pairs in sd_links.bedpe, not here"])
    # ---------------- OG / tree-group relationships
    grows = []
    for k, c in C.items():
        g = tg.get(c["tree_group"], {})
        grows.append(dict(copy_id=k, gene_id=c["gene_id"], haplotype=c["haplotype"], family_unit=c["family_unit"], family_labels=c["family_labels"], orthogroup=c["orthogroup"], tree_group=c["tree_group"], group_kind=c["group_kind"],
                          residual_group="yes" if c["group_kind"].startswith("residual") else "no" if not c["tree_group"].startswith("none") else "not applicable: no tree group", subset_tree=c["subset_tree"],
                          level_of_the_tree_group="ancestor of the C. gariepinus and C. macrocephalus haplotypes (N12)" if not c["tree_group"].startswith("none") else "not applicable", group_at_root_level_N0=g.get("group_N0", "not applicable") if g else "not applicable",
                          support_SH_aLRT=g.get("support_SH_aLRT", "not applicable") if g else "not applicable", support_UFBoot=g.get("support_UFBoot", "not applicable") if g else "not applicable", cluster_id=c["cluster_id"]))
    gcols2 = list(grows[0].keys()) if grows else ["copy_id"]
    put("OG_HOG.relationships", grows, gcols2, "one copy: copy -> orthogroup (17-species OrthoFinder run) -> tree group at the ancestor of the two haplotypes (the HOG layer of record), with kind and residual flag")
    if spc:
        put("OG.species_counts", spc, list(spc[0].keys()), "one orthogroup that holds a copy of the run: annotated genes per species of the 17-species run")
    try:
        import pyarrow as pa, pyarrow.parquet as pq          # noqa: F401
        pq.write_table(pa.table({c: [str(r.get(c, "")) for r in grows] for c in gcols2}), os.path.join(rel, f"{asm}.OG_HOG.relationships.parquet")); files[f"{asm}.OG_HOG.relationships.parquet"] = (len(grows), "same rows as OG_HOG.relationships.tsv.gz (all columns as text)")
    except ImportError:
        np_rows.append(dict(output=f"{asm}.OG_HOG.relationships.parquet; {asm}.OG.species_counts.parquet", missing_input="{missing runtime dependency}: the Python package pyarrow is not installed on this machine (nothing was installed); the same rows are in the .tsv.gz files"))
    # ---------------- presence / absence per haplotype
    for what, key, kindf in (("treegroups_x_haplotype", "tree_group", lambda c: c["group_kind"]), ("orthogroups_x_haplotype", "orthogroup", lambda c: "orthogroup")):
        d = OrderedDict()
        for k, c in C.items():
            v = c[key]
            if v.startswith("none") or v == "no orthogroup":
                continue
            r = d.setdefault(v, dict(group=v, row_kind=kindf(c), Gar_copies=0, Mac_copies=0, Gar_copy_ids=[], Mac_copy_ids=[]))
            r[c["haplotype"] + "_copies"] += 1; r[c["haplotype"] + "_copy_ids"].append(k)
        rows = [dict(r, Gar_copy_ids=", ".join(r["Gar_copy_ids"]) or "none", Mac_copy_ids=", ".join(r["Mac_copy_ids"]) or "none", pattern="both haplotypes" if r["Gar_copies"] and r["Mac_copies"] else "C. gariepinus haplotype only" if r["Gar_copies"] else "C. macrocephalus haplotype only") for r in d.values()]
        put(what + ".presence_absence", rows, ["group", "row_kind", "pattern", "Gar_copies", "Mac_copies", "Gar_copy_ids", "Mac_copy_ids"], "one " + key.replace("_", " ") + " with at least one copy of the run: copies per haplotype (all copies of the run, counted or not; 'only' = no copy of the run on the other haplotype, not a statement of absence)")
        fn = f"{asm}.{PRE}.{what}.Rtab"
        U.write_text(os.path.join(rel, fn), "Group\tGar\tMac\n" + "".join(f"{r['group']}\t{int(r['Gar_copies'] > 0)}\t{int(r['Mac_copies'] > 0)}\n" for r in rows)); files[fn] = (len(rows), "0 / 1 version of " + what + ".presence_absence")
        for c, dsc in (("Group", "group id, as in the column group of the presence / absence table"), ("Gar", "1 = at least one copy on the C. gariepinus haplotype"), ("Mac", "1 = at least one copy on the C. macrocephalus haplotype")):
            dd.append(dict(file=fn, one_row_is="one group", column=c, type="text" if c == "Group" else "integer", unit="none", allowed_values="identifier" if c == "Group" else "0; 1", description=dsc))
    # ---------------- GFF3 + BED (clusters and members), per haplotype and combined
    L = {}; hapch = {}; adict = {r["cluster_id"]: r for r in arows}
    for h in ("Gar", "Mac"):
        ln_ = U.fai_lengths(P.get("genomes", {}).get(h, {}).get("fasta", "")); L.update(ln_)
        hapch[h] = set(ln_) or {k["chromosome"] for k in clu if k["haplotype"] == h}
    feats = []
    for cid, k in K.items():
        ms = [C[x] for x in members.get(cid, [])]
        fs = int(k["start"]); fe = int(k["end"])
        a = adict[cid]
        at = [("ID", cid), ("Name", cid), ("family_id", k["family_id"]), ("family", k["family_name"]), ("cluster_set", k["cluster_set"]), ("counted_once", k["counted_once"]), ("n_copies", k["n_copies"]), ("n_copies_counted", k["n_copies_counted"]),
              ("strand_plus", a["strand_plus"]), ("strand_minus", a["strand_minus"]), ("strand_runs", a["strand_runs_of_members"][:200]), ("n_orthogroups", k["n_orthogroups"]), ("n_tree_groups", k["n_tree_groups"]), ("n_residual_groups", k["n_residual_groups"]),
              ("organisation_class_path", str(a.get("signed_class_path", "not computed"))[:300]), ("component_id", k["component_id"]), ("counterpart", k["partner_clusters"]), ("counterpart_class", k["counterpart_class"]), ("counterpart_state", k["counterpart_state"]), ("confidence_flags", cflags[cid])]
        at += [(c_, str(a.get(c_, "not assessed"))) for c_ in SD_ATTR] + [("sd_state", SDL), ("layer", LAYER + ", run of record " + run_id)]
        feats.append((k["chromosome"], fs, fe, 0, "\t".join([k["chromosome"], "HOGweave", "gene_cluster", str(fs), str(fe), ".", ".", ".", U.gff_fmt(at)])))
        for i, m in enumerate(ms):
            at = [("ID", f"{cid}.{m['copy_id']}"), ("Parent", cid), ("Name", m["copy_id"]), ("copy_id", m["copy_id"]), ("gene_id", m["gene_id"]), ("rank_in_cluster", i + 1), ("orthogroup", m["orthogroup"]), ("tree_group", m["tree_group"]), ("group_kind", m["group_kind"]),
                  ("counted", m["counted"]), ("annotated", m["annotated"]), ("state", m["assignment_state"]), ("evidence_tier", tier[m["copy_id"]])]
            ms0, me0 = mcoord.get((cid, m["copy_id"]), (m["start"], m["end"]))
            feats.append((m["chromosome"], int(ms0), int(me0), 1, "\t".join([m["chromosome"], "HOGweave", "cluster_member", str(ms0), str(me0), ".", m["strand"] if m["strand"] in "+-" else ".", ".", U.gff_fmt(at)])))
    order = {ch: i for i, ch in enumerate(sorted(L or {f[0] for f in feats}, key=U.natkey))}
    feats.sort(key=lambda f: (order.get(f[0], 1e9), f[1], f[3], -f[2]))
    for tag, keep in (("all", lambda ch: True), ("Gar", lambda ch: ch in hapch["Gar"]), ("Mac", lambda ch: ch in hapch["Mac"])):
        txt = "##gff-version 3.2.1\n" + "".join(f"##sequence-region {ch} 1 {L[ch]}\n" for ch in sorted(L, key=U.natkey) if keep(ch)) + "".join("# " + h + "\n" for h in head) + "".join(f[4] + "\n" for f in feats if keep(f[0]))
        fn = f"{asm}.{PRE}.clusters.{tag}.gff3.gz"; _wgz(os.path.join(rel, fn), txt)
        files[fn] = (sum(1 for f in feats if keep(f[0])), "one feature: gene_cluster (one per cluster) or cluster_member (one per copy x cluster, child of its cluster); GFF3 3.2.1, coordinate-sorted" + (" (plain gzip: for tabix, gunzip, then bgzip and tabix -p gff)" if tag == "all" else ""))
        bed = "".join("\t".join(map(str, [k["chromosome"], int(k["start"]) - 1, k["end"], cid, min(1000, 10 * int(k["n_copies"])), ".", k["family_id"], k["component_id"], k["counted_once"], k["partner_clusters"]])) + "\n"
                      for cid, k in sorted(K.items(), key=lambda kv: (order.get(kv[1]["chromosome"], 1e9), int(kv[1]["start"]))) if keep(k["chromosome"]))
        fb = f"{asm}.{PRE}.clusters.{tag}.bed"; U.write_text(os.path.join(rel, fb), "#chrom\tstart0\tend\tcluster_id\tscore\tstrand\tfamily_id\tcomponent_id\tcounted_once\tcounterpart\n" + bed)
        files[fb] = (bed.count("\n"), "one gene cluster (BED6 + 4 columns, 0-based half-open)")
        for c, dsc in (("chrom", "sequence name"), ("start0", "start, 0-based"), ("end", "end"), ("cluster_id", "cluster id"), ("score", "10 x number of copies, capped at 1000"), ("strand", "not used (.)"), ("family_id", "family"), ("component_id", "component"), ("counted_once", "yes / no"), ("counterpart", "clusters of the other haplotype in the same component, or none")):
            dd.append(dict(file=fb, one_row_is="one gene cluster", column=c, type="integer" if c in ("start0", "end", "score") else "text", unit="bp" if c in ("start0", "end") else "none", allowed_values="see description", description=dsc))
        for c, dsc in (("seqid", "sequence name of the assembly"), ("source", "HOGweave"), ("type", "gene_cluster or cluster_member"), ("start", "start, 1-based"), ("end", "end, closed"), ("score", "not used (.)"), ("strand", "strand of a member copy; '.' for a cluster"), ("phase", "not used (.)"),
                       ("attributes", "gene_cluster: ID, Name, family_id, family, cluster_set, counted_once, n_copies, n_copies_counted, strand_plus, strand_minus, strand_runs, n_orthogroups, n_tree_groups, n_residual_groups, organisation_class_path, component_id, counterpart, counterpart_class, counterpart_state, confidence_flags, " + ", ".join(SD_ATTR) + ", sd_state (provisional), layer. cluster_member: ID, Parent, Name, copy_id, gene_id, rank_in_cluster, orthogroup, tree_group, group_kind, counted, annotated, state, evidence_tier")):
            dd.append(dict(file=fn, one_row_is="one feature", column=c, type="integer" if c in ("start", "end") else "text", unit="bp" if c in ("start", "end") else "none", allowed_values="see description", description=dsc))
    # ---------------- family library (proteins) and trees
    pf = os.path.join(out, "sequences", "all_copies.protein.faa")
    if os.path.exists(pf):
        buf = []; n = 0
        for l in U.lines(pf):
            if l.startswith(">"):
                k = l[1:].split()[0]; c = C.get(k, {}); n += 1
                buf.append(f">{k} family={c.get('family_unit', '') if c.get('family_unit', '') in units else c.get('family_labels', '')} | cluster={c.get('cluster_id', '')} | orthogroup={c.get('orthogroup', '')} | tree_group={c.get('tree_group', '')} | gene={c.get('gene_id', '')} | {c.get('haplotype', '')} {c.get('chromosome', '')}:{c.get('start', '')}-{c.get('end', '')}({c.get('strand', '')})\n")
            else:
                buf.append(l)
        fn = f"{asm}.{PRE}.family_library.faa.gz"; _wgz(os.path.join(rel, fn), "".join(buf)); files[fn] = (n, "one protein of a copy of the run (reference library; the exporter's translation of the CDS of the annotation of record; header: copy id, family, cluster, orthogroup, tree group, gene, position)")
        dd.append(dict(file=fn, one_row_is="one protein record", column="FASTA header", type="text", unit="none", allowed_values="see description", description="copy_id family=<unit or labels> | cluster=<primary cluster> | orthogroup | tree_group | gene | haplotype chromosome:start-end(strand)"))
    else:
        np_rows.append(dict(output=f"{asm}.{PRE}.family_library.faa.gz", missing_input="sequences/all_copies.protein.faa of the export (data layer switched off or annotation GFF3 / genome FASTA not given)"))
    tfiles = sorted(glob.glob(os.path.join(out, "families", "*", "trees", "tree_files", "*")))
    if tfiles:
        fn = f"{asm}.{PRE}.trees.tar.gz"
        with open(os.path.join(rel, fn), "wb") as raw:
            with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as gz:
                with tarfile.open(fileobj=gz, mode="w") as tar:
                    for f in tfiles + sorted(glob.glob(os.path.join(out, "families", "*", "trees", "TREES_MANIFEST.tsv"))):
                        if f.endswith((".treefile", ".contree", "_leaf_map.tsv", "TREES_MANIFEST.tsv")):
                            famdir = os.path.dirname(os.path.dirname(os.path.dirname(f))) if os.path.basename(os.path.dirname(f)) == "tree_files" else os.path.dirname(os.path.dirname(f))
                            ti = tar.gettarinfo(f, arcname=os.path.basename(famdir).split("_")[0] + "/" + os.path.basename(f)); ti.mtime = 0
                            with open(f, "rb") as fh:
                                tar.addfile(ti, fh)
        files[fn] = (sum(1 for f in tfiles if f.endswith(".treefile")), "one subset tree of record (Newick .treefile and .contree of the family units, with the leaf maps leaf id -> copy id / species and the tree manifest)")
        dd.append(dict(file=fn, one_row_is="one tree file", column="archive members", type="text", unit="none", allowed_values="see description", description="<family>/<subset>_17taxa_T1.treefile (ML tree), .contree (consensus), <family>_subset_leaf_map.tsv (leaf id -> sequence, species, copy id), TREES_MANIFEST.tsv"))
    else:
        np_rows.append(dict(output=f"{asm}.{PRE}.trees.tar.gz", missing_input="tree files of the family units in the export (families/<unit>/trees/tree_files)"))
    # ---------------- coverage of the attributes the annotation layer should carry
    nK = len(K); nC = len(C); a0 = {r["cluster_id"]: r for r in arows}
    cnt = lambda f: sum(1 for r in arows if f(r))
    A = f"{asm}.{PRE}.annotations.tsv.gz"; Mf = f"{asm}.{PRE}.members.tsv.gz"
    cov = [
        ("coordinates", A + ": haplotype, chromosome, start, end, span_bp; clusters.*.gff3.gz / .bed", f"{nK} of {nK} clusters", "none", "complete"),
        ("member genes", Mf + ": copy_id, gene_id, release_protein_id, rank_in_cluster; " + f"{asm}.{PRE}.copies_outside_clusters.tsv.gz", f"{len({r['copy_id'] for r in mrows})} clustered copies + {len(orows)} copies outside clusters = {len({r['copy_id'] for r in mrows}) + len(orows)} of {nC} copies; over the member rows: transcript_id in {sum(not r['transcript_id'].startswith(('none', 'not ')) for r in mrows)} of {len(mrows)}, release_protein_id in {sum(bool(re.match(r'[A-Z]{{2}}_', r['release_protein_id'])) for r in mrows)} of {len(mrows)}", "release_protein_id: the release protein file gives no protein id (protein_id=na) for the other transcripts, and copies without a gene model have none (in words); transcript_id identifies the protein", "complete for copies and genes; partial for release_protein_id"),
        ("orientation", A + ": strand_plus, strand_minus, strand_runs_of_members (all clusters); cooriented_fraction, strand_runs (organisation run); " + Mf + ": strand", f"{cnt(lambda r: int(r['strand_plus']) + int(r['strand_minus']) > 0)} of {nK} clusters with member strands; {sum(1 for r in mrows if r['strand'] in '+-')} of {len(mrows)} member rows with a strand", f"{sum(1 for r in mrows if r['strand'] not in '+-')} member rows without a recorded strand (candidate loci)", "complete where a strand is recorded"),
        ("internal organisation", A + ": organisation, signed_class_path, spacing_structure, pattern_flags, modules, n_subarrays; " + f"{asm}.{PRE}.organisation.tsv.gz (gene path, module and boundary flags)", f"{cnt(lambda r: r.get('organisation') == 'computed')} of {nK} clusters computed", f"{cnt(lambda r: r.get('organisation') != 'computed')} not computed: second family labels of a counted locus (the counted cluster is measured), or no organisation run given", "partial by design"),
        ("copy number", A + ": n_copies, n_copies_counted, n_copies_annotated, n_copies_tier0..3; T, M, U, D, R per component: export tables/components.tsv (family units only)", f"{nK} of {nK} clusters", "T = M + U + D + R exists for the family units only (no hogweave run for the other classes)", "complete (counts); partial (position classes)"),
        ("orthogroup composition", A + ": n_orthogroups; " + Mf + ": orthogroup; " + f"{asm}.OG_HOG.relationships.tsv.gz; export tables/group_presence_absence.tsv (orthogroup x cluster)", f"{sum(1 for c in C.values() if c['orthogroup'] != 'no orthogroup')} of {nC} copies with an orthogroup", f"{sum(1 for c in C.values() if c['orthogroup'] == 'no orthogroup')} copies in no orthogroup (stated)", "complete"),
        ("HOG / tree-group composition", A + ": n_tree_groups, n_residual_groups; " + Mf + ": tree_group, group_kind; " + f"{asm}.OG_HOG.relationships.tsv.gz; trees.tar.gz", f"{cnt(lambda r: str(r['n_tree_groups']).isdigit())} of {nK} clusters in classes with tree groups of record; {sum(1 for c in C.values() if not c['tree_group'].startswith('none'))} of {nC} copies in a tree group", f"tree groups of record exist for {uw} only: gene trees for the other classes need the tree stage (stages 5-6) per family", "partial: needs new computation"),
        ("duplication relationships", A + ": sd_* columns; " + f"{asm}.{PRE}.sd_links.bedpe; {asm}.{PRE}.relationships.tsv.gz (SD rows); tandem unit: modules, periodic_module_statement, sd_org__modal_unit_whole_member_genes", f"{cnt(lambda r: str(r.get('sd_pairs_contained_in_span', '')).isdigit())} of {nK} clusters with SD counts; {cnt(lambda r: str(r.get('sd_pairs_with_an_end_in_cluster', '')).isdigit() and int(r['sd_pairs_with_an_end_in_cluster']) > 0)} clusters with an SD end in the span; {nsd} SD pairs with an end in a cluster", "SD layer " + SDL + "; duplication AGE per copy pair is not in the export (lane L28 ran on test trees only)", "complete for SD overlap (provisional); missing: duplication ages"),
        ("cross-haplotype correspondence", A + ": component_id, partner_clusters, counterpart_class, counterpart_state, component_state; " + f"{asm}.{PRE}.relationships.tsv.gz (positional counterpart rows)", f"{nK} of {nK} clusters with one of three classes: counterpart_cluster {cnt(lambda r: r['counterpart_class'] == 'counterpart_cluster')} (same component {cnt(lambda r: r['partner_clusters'] != 'none')}, on the locus map without a pair {cnt(lambda r: r['counterpart_class'] == 'counterpart_cluster' and r['partner_clusters'] == 'none')}); counterpart_region_placed_no_cluster_of_the_family {cnt(lambda r: r['counterpart_class'] == 'counterpart_region_placed_no_cluster_of_the_family')}; counterpart_not_placed {cnt(lambda r: r['counterpart_class'] == 'counterpart_not_placed')}", "none (every cluster has a state in words)", "complete"),
        ("cross-species correspondence", f"{asm}.OG.species_counts.tsv.gz (annotated genes per species per orthogroup, 17 species)", f"{len(spc)} orthogroups", "which SPECIES have a physical cluster of a family is NOT computed: it needs the cluster rule run on the annotation of each of the 15 other species (coordinates per species; projected proteomes flagged)", "partial: gene counts only; clusters per species need new computation"),
        ("annotation confidence", A + ": confidence_flags, n_copies_tier0..3, counted_once, organisation, LG15_mask, run_kind; " + Mf + ": evidence_tier, confidence_flags, counted_why, annotated, mask_state", f"{nK} of {nK} clusters and {len(mrows)} member rows", "a rule-based set of flags and an ordinal tier per copy (rule in the README); no statistical confidence value exists in the run", "complete as flags (rule stated)"),
    ]
    covrows = [dict(attribute=a_, where_in_the_release=w, complete_for=c_, missing_and_why=m_, state=s_) for a_, w, c_, m_, s_ in cov]
    fn = "COVERAGE_of_the_annotation_layer.tsv"
    U.write_tsv(os.path.join(rel, fn), covrows, ["attribute", "where_in_the_release", "complete_for", "missing_and_why", "state"], head + ["one row per attribute a gene-cluster annotation layer should carry: where it is in this release, for how many clusters / copies, what is missing and why"])
    files[fn] = (len(covrows), "one attribute of the annotation layer")
    for c, dsc in (("attribute", "attribute of a gene cluster"), ("where_in_the_release", "file and columns"), ("complete_for", "number of clusters / copies that carry it"), ("missing_and_why", "what is missing, with the reason"), ("state", "complete / partial / missing, in words")):
        dd.append(dict(file=fn, one_row_is="one attribute", column=c, type="text", unit="none", allowed_values="free text", description=dsc))
    # ---------------- outputs not produced, data dictionary, README, MANIFEST
    U.write_tsv(os.path.join(rel, "OUTPUTS_NOT_PRODUCED.tsv"), np_rows, ["output", "missing_input"], head + ["files of the release that could not be made, with the reason"])
    U.write_tsv(os.path.join(rel, "DATA_DICTIONARY.tsv"), dd, ["file", "one_row_is", "column", "type", "unit", "allowed_values", "description"], head + ["every column of every file of the release"])
    R = [f"# Gene-cluster annotation layer: {P.get('genomes', {}).get('assembly', '')}", "",
         f"{LAYER}, run of record `{run_id}`. Built by `{VERSION}` on {datetime.date.today().isoformat()} from the export of that run. A gene-cluster annotation layer, complementary to the gene annotation: each cluster has coordinates, member genes, orientation, internal organisation, copy number, orthogroup and tree-group composition, duplication (SD) links, cross-haplotype correspondence and confidence flags.",
         "", "CITATION: [to be set by the author]. LICENCE: [to be set by the author].", "",
         "## Of record and provisional", "",
         "- Of record: cluster calls (500-kb rule, three or more members), members, orthogroups, tree groups of " + uw + (f" (gfcgraph {gv}, level = ancestor of the two haplotypes)" if gv else " (level = ancestor of the two haplotypes)") + ", components and counterparts of the cluster pair table.",
         "- Proposals (settings not fixed by the author): the internal organisation (gfcarch).",
         f"- Provisional: every SD column, the BEDPE file and the SD rows of the relationships table ({SDL}). Wording: a cluster 'overlaps a segmental duplication'; nothing here says that a duplication made a cluster.",
         "- Check runs are not in this release.", "",
         "## Hierarchy and how the files relate", "",
         "family > component > cluster > member. A component is a matched set of clusters across the two haplotypes; a cluster without a partner in the cluster pair table is a component of one. Column `counterpart_class` (also in the confidence flags, the component state, the GFF3 and the cluster card) has three values: "
         f"`counterpart_cluster` ({sum(k['counterpart_class'] == 'counterpart_cluster' for k in clu)} clusters: {sum(k['partner_clusters'] != 'none' for k in clu)} in the same component; {sum(k['counterpart_class'] == 'counterpart_cluster' and k['partner_clusters'] == 'none' for k in clu)} shown in the placed region of the locus map, no pair in the pair table, components not joined); "
         f"`counterpart_region_placed_no_cluster_of_the_family` ({sum(k['counterpart_class'] == 'counterpart_region_placed_no_cluster_of_the_family' for k in clu)}; not evidence of absence); `counterpart_not_placed` ({sum(k['counterpart_class'] == 'counterpart_not_placed' for k in clu)}). The words 'not compared: counterpart not placed' in the organisation comparison are the words of the organisation lane.",
         "SD columns (provisional): " + SD_TEXT + ".",
         "Join keys: `cluster_id` (annotations, members, organisation, relationships, GFF3 ID of gene_cluster, BED name), `copy_id` (members, OG_HOG.relationships, family library header, GFF3 copy_id of cluster_member), `orthogroup`, `tree_group`.",
         "One SD pair is listed once in `sd_links.bedpe`; in `relationships` it is repeated for every label and unit that lists a cluster at its ends.",
         "Two cluster sets are kept apart (column cluster_set): clusters of the catalogue labels (annotated member genes of one family label; `counted_once` = yes / no) and clusters of the family units with tree groups (" + uw + "; counted copies, candidate loci without a gene model included). A copy can be listed by more than one cluster: the members file has one row per copy x cluster, the column primary_cluster_of_the_copy marks one of them.",
         "", "## Files", "", "| file | rows | one row = |", "|---|---|---|"]
    for fn_, (n_, w_) in files.items():
        R.append(f"| `{fn_}` | {n_} | {w_} |")
    R += ["| `DATA_DICTIONARY.tsv` | %d | one column of one file: type, unit, allowed values, description |" % len(dd), "| `OUTPUTS_NOT_PRODUCED.tsv` | %d | one file that could not be made, with the reason |" % len(np_rows), "| `MANIFEST.tsv` | | one file: bytes, sha256, rows |", "",
          "## Confidence: the rule", "",
          "No score is computed. Per copy, an ordinal `evidence_tier`: 0 = not counted (reason in counted_why); 1 = counted, annotated protein-coding gene model with a CDS feature, no flagged model label and no internal stop in the translation; 2 = counted, annotated gene model with a flagged model label (frameshift, stop gained or missing, start lost, partial), or an internal stop in the translation, or no CDS feature in the annotation of record (nothing to translate; flag no_CDS_feature); in-frame insertions and deletions alone do not change the tier; a model_label 'not recorded' (the transcript of record carries no LiftOn label) is not a flagged label: such a copy is tier 1 when no internal stop, partial flag or missing CDS puts it in tier 2; 3 = counted candidate locus without a gene model. "
          "Per copy and per cluster, `confidence_flags`: counted / not_counted; gene_model / candidate_locus_without_gene_model; in_a_tree_group / in_a_residual_group / no_tree_group; inside_masked_interval; no_CDS_feature; counted_once / second_label_not_counted; gene_models_only / holds_candidate_loci_without_gene_model / holds_copies_not_counted; tree_groups_of_record / orthogroup_layer_only; counterpart_cluster_same_component / counterpart_cluster_on_the_locus_map_not_joined / counterpart_region_placed_no_cluster_of_the_family / counterpart_not_placed; organisation_computed / organisation_not_computed; residual_groups_present; overlaps_masked_interval; holds_gene_models_without_a_CDS_feature. A residual group may hold more than one ancestral gene.",
          "", "## Loading in a genome browser", "",
          f"IGV / JBrowse on assembly {P.get('genomes', {}).get('assembly', '')}: load `{asm}.{PRE}.clusters.<haplotype>.gff3.gz` (gunzip, then `bgzip` and `tabix -p gff` for an indexed track; the files are coordinate-sorted) or the `.bed`; `{asm}.{PRE}.sd_links.bedpe` as an interaction track.",
          "Sequence names are those of the assembly FASTA of record and of the annotation release (" + (f"`{sorted(L, key=U.natkey)[0]}` ... `{sorted(L, key=U.natkey)[-1]}`" if L else "see the GFF3") + "); the annotation release folder of the project uses the same names and holds no GenBank accession names: the mapping to accession names is [to be set by the author] at deposit.",
          "Coordinates: 1-based closed in TSV and GFF3; 0-based half-open in BED and BEDPE.", "",
          "## What the layer does not hold", "", "See `COVERAGE_of_the_annotation_layer.tsv` (one row per attribute: complete / partial / missing and why) and `OUTPUTS_NOT_PRODUCED.tsv`.", ""]
    U.write_text(os.path.join(rel, "README_annotation_release.md"), "\n".join(R) + "\n")
    U.write_text(os.path.join(rel, "CITATION_and_LICENCE.txt"), "CITATION: [to be set by the author]\nLICENCE: [to be set by the author]\n")
    man = []
    for f in sorted(os.listdir(rel)):
        if f == "MANIFEST.tsv" or f.endswith(".part"):
            continue
        p = os.path.join(rel, f); man.append(dict(file=f, bytes=os.path.getsize(p), sha256=U.filehash(p, "sha256"), rows=files.get(f, ("not a table", ""))[0], one_row_is=files.get(f, ("", "documentation"))[1]))
    U.write_tsv(os.path.join(rel, "MANIFEST.tsv"), man, ["file", "bytes", "sha256", "rows", "one_row_is"], head)
    log(f"annotation release: {len(man)} files, {sum(m['bytes'] for m in man) / 2 ** 20:.1f} MB -> {rel}")
    return dict(dir=rel, files=files, dd=dd, np=np_rows, asm=asm, n_clusters=nK, n_copies=nC, n_member_rows=len(mrows), n_outside=len(orows))


def checks(out, info, add):
    """CHECKS of the release, read back from its own files only"""
    rel = info["dir"]; asm = info["asm"]
    rdz = lambda fn: U.read_tsv(os.path.join(rel, fn))
    an = rdz(f"{asm}.{PRE}.annotations.tsv.gz"); me = rdz(f"{asm}.{PRE}.members.tsv.gz"); ou = rdz(f"{asm}.{PRE}.copies_outside_clusters.tsv.gz"); og = rdz(f"{asm}.OG_HOG.relationships.tsv.gz"); re_ = rdz(f"{asm}.{PRE}.relationships.tsv.gz")
    add("release: every cluster of the run is a row of annotations", info["n_clusters"], len({r["cluster_id"] for r in an}))
    add("release: every copy of the run is in members or in copies_outside_clusters, and in OG_HOG.relationships", f"{info['n_copies']} / {info['n_copies']}", f"{len({r['copy_id'] for r in me} | {r['copy_id'] for r in ou})} / {len({r['copy_id'] for r in og})}")
    add("release: member rows = rows of tables/cluster_members.tsv", len(U.read_tsv(os.path.join(out, "tables", "cluster_members.tsv"))), len(me))
    from .checks import validate_gff
    import tempfile, shutil
    tmp = tempfile.mkdtemp(prefix="hw_release_")
    try:
        for tag in ("all", "Gar", "Mac"):
            fn = f"{asm}.{PRE}.clusters.{tag}.gff3.gz"; p = os.path.join(tmp, fn[:-3])
            with gzip.open(os.path.join(rel, fn), "rb") as fi, open(p, "wb") as fo:
                shutil.copyfileobj(fi, fo)
            ok, msg, cnt = validate_gff(p, {})
            add(f"release: {fn} parses as GFF3 (parents before children, inside sequence-region, sorted)", "valid", msg, ok=ok, note=f"gene_cluster {cnt.get('gene_cluster', 0)}, cluster_member {cnt.get('cluster_member', 0)}")
            if tag == "all":
                add("release: GFF3 features = clusters and member rows", f"{info['n_clusters']} / {info['n_member_rows']}", f"{cnt.get('gene_cluster', 0)} / {cnt.get('cluster_member', 0)}")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    bad = 0; n = 0
    for f in glob.glob(os.path.join(rel, "*.bed")) + glob.glob(os.path.join(rel, "*.bedpe")):
        for l in U.lines(f):
            if l.startswith("#") or not l.strip():
                continue
            q = l.rstrip("\n").split("\t"); n += 1
            cols = [(1, 2)] + ([(4, 5)] if f.endswith(".bedpe") else [])
            bad += any(not (q[a].isdigit() and q[b].isdigit() and 0 <= int(q[a]) < int(q[b])) for a, b in cols)
    add(f"release: BED and BEDPE rows parse (start < end, integers; {n} rows)", 0, bad)
    undefined = [f"{d['file']}:{d['column']}" for d in info["dd"] if not d["description"] or d["description"] == "NOT DEFINED" or not d["type"] or not d["unit"] or not d["allowed_values"]]
    circ = [f"{d['file']}:{d['column']}" for d in info["dd"] if re.search(r"column '|of the same name|column of the", d["description"])]
    add("release: no definition of the data dictionary refers to another table instead of defining the column", 0, len(circ), note=", ".join(circ[:5]) or "none")
    by_f = defaultdict(list)
    for d in info["dd"]:
        by_f[d["file"]].append(d)
    badv = []
    for fn, ds in by_f.items():          # vocabulary lists read back against ALL rows of the file
        if fn.endswith(".tsv.gz"):
            rows_ = rdz(fn)
            for d in ds:
                av = d["allowed_values"]
                if not av.startswith(("numbers from", "identifiers or free", "no row", "see ")):
                    voc = set(av.split("; "))
                    if any(p_ not in voc for r_ in rows_ for p_ in r_[d["column"]].split("; ")):
                        badv.append(fn + ":" + d["column"])
    add("release: every value of a column with a listed vocabulary is in its list (all rows)", 0, len(badv), note=", ".join(badv[:5]) or "none")
    uu = [f"{d['column']} = {d['unit']}" for d in info["dd"] if (d["unit"] == "bp" and re.search("pairs|inside|matched|order|shuffle", d["column"])) or (d["unit"] == "fraction 0 to 1" and "shared_groups" in d["column"]) or (d["column"] == "evidence_tier" and not d["unit"].startswith("ordinal"))]
    add("release: units of the data dictionary (no bp on counts, no fraction on shared groups, the tier is ordinal)", 0, len(uu), note=", ".join(uu[:5]) or "none")
    ucl = [f"{r['cluster_id']}:{r['copy_id']}" for r in me if re.fullmatch(r"u[A-Z]{1,3}", r["sequence_class"])]
    add("release: no own class 'u..' among the sequence classes of the members (nc = no sequence class)", 0, len(ucl), note=f"{sum(r['sequence_class'] == 'nc' for r in me)} member rows with nc; " + (", ".join(ucl[:5]) or "none"))
    three = {"counterpart_cluster", "counterpart_region_placed_no_cluster_of_the_family", "counterpart_not_placed"}
    cpw = {"counterpart_cluster": "counterpart cluster", "counterpart_region_placed_no_cluster_of_the_family": "counterpart region placed, no cluster of the family there", "counterpart_not_placed": "counterpart not placed"}
    dis = [r["cluster_id"] for r in an if r["counterpart_class"] not in three or not any(x.startswith(r["counterpart_class"]) for x in r["confidence_flags"].split("; ")) or sum(x.startswith(("counterpart_cluster", "counterpart_region", "counterpart_not")) for x in r["confidence_flags"].split("; ")) != 1
           or (r["partner_clusters"] == "none" and cpw[r["counterpart_class"]] not in r["component_state"]) or (r["partner_clusters"] != "none" and not r["component_state"].startswith("matched"))]
    add("release: one counterpart class per cluster, the same in counterpart_class, confidence_flags and component_state", 0, len(dis), note="; ".join(f"{x} {sum(r['counterpart_class'] == x for r in an)}" for x in sorted(three)) + (" | differ: " + ", ".join(dis[:6]) if dis else ""))
    t1 = [r["copy_id"] for r in me if r["evidence_tier"] == "1" and ("no_CDS_feature" in r["confidence_flags"] or r["transcript_id"].startswith(("none", "not ")))]
    add("release: no copy without a CDS feature is in evidence tier 1", 0, len(t1), note=", ".join(t1[:5]) or "none")
    add("release: release_protein_id is an id or words, never 'na'", 0, sum(r["release_protein_id"].lower() in ("na", "") for r in me))
    cols_in_files = 0; missing = []
    ddset = {(d["file"], d["column"]) for d in info["dd"]}
    for fn in info["files"]:
        if fn.endswith(".tsv.gz") or fn.endswith(".tsv"):
            if True:
                for l in U.lines(os.path.join(rel, fn)):
                    if not l.startswith("#"):
                        for c in l.rstrip("\n").split("\t"):
                            cols_in_files += 1
                            if (fn, c) not in ddset:
                                missing.append(fn + ":" + c)
                        break
    add("release: the data dictionary covers every column of every table, none empty", "0 columns without an entry; 0 entries with an empty field", f"{len(missing)} columns without an entry; {len(undefined)} entries with an empty field", ok=not missing and not undefined, note=f"{cols_in_files} table columns; {len(info['dd'])} dictionary rows" + ("; e.g. " + ", ".join((missing + undefined)[:6]) if missing or undefined else ""))
    # the release alone answers: where, which genes, which orientation, which groups, which counterpart, which SD links (5 clusters)
    pick = [r["cluster_id"] for r in sorted(an, key=lambda r: -int(r["n_copies"]))[:2]] + [r["cluster_id"] for r in an if r["partner_clusters"] == "none"][:1] + [r["cluster_id"] for r in an if str(r.get("sd_pairs_contained_in_span", "0")).isdigit() and int(r.get("sd_pairs_contained_in_span", "0")) > 0][:1] + [r["cluster_id"] for r in an if r["n_copies"] == "3"][:1]
    pick = list(dict.fromkeys(pick + [r["cluster_id"] for r in an][::max(1, len(an) // 7)]))[:5]
    sdl = [l.rstrip("\n").split("\t") for l in U.lines(os.path.join(rel, f"{asm}.{PRE}.sd_links.bedpe")) if not l.startswith("#")] if os.path.exists(os.path.join(rel, f"{asm}.{PRE}.sd_links.bedpe")) else []
    okn = 0; lines = []
    for cid in pick:
        a = [r for r in an if r["cluster_id"] == cid][0]; ms = [r for r in me if r["cluster_id"] == cid]
        sd_n = sum(1 for q in sdl if cid in q[11].split("; ") or cid in q[12].split("; "))
        ans = dict(where=f"{a['chromosome']}:{a['start']}-{a['end']}", genes=len(ms), orientation=f"+{a['strand_plus']} / -{a['strand_minus']}", orthogroups=len({m["orthogroup"] for m in ms}), tree_groups=len({m["tree_group"] for m in ms if not m["tree_group"].startswith("none")}),
                   counterpart=a["partner_clusters"] if a["partner_clusters"] != "none" else a["counterpart_state"][:40], sd_links=sd_n)
        good = bool(a["chromosome"]) and len(ms) == int(a["n_copies"]) and int(a["strand_plus"]) + int(a["strand_minus"]) <= len(ms) and bool(ans["counterpart"])
        okn += good; lines.append(f"{cid}: {ans['where']}, {ans['genes']} genes, strands {ans['orientation']}, {ans['orthogroups']} orthogroups, {ans['tree_groups']} tree groups, counterpart {ans['counterpart']}, {ans['sd_links']} SD links")
    add("release alone answers where / genes / orientation / orthogroups / tree groups / counterpart / SD links for 5 clusters (read from the release files only)", len(pick), okn, note=" | ".join(lines))


DEFS = {
    "cluster_id": "stable id of the cluster (<family>-G<nn> on the C. gariepinus haplotype, -M<nn> on the C. macrocephalus haplotype)", "source_cluster_id": "id of the cluster in the source table of the run", "copy_id": "stable id of the copy (<haplotype>:<gene id>, or the catalogue id of a candidate locus)",
    "gene_id": "gene id of the annotation of record, or words when the copy has no gene model", "family_id": "family: unit with tree groups (TRIM, CTL) or catalogue label (GFC...)", "family_name": "name of the family", "family_unit": "family unit with tree groups that holds the copy, or words",
    "family_labels": "catalogue family labels of the gene", "haplotype": "Gar = C. gariepinus haplotype, Mac = C. macrocephalus haplotype", "chromosome": "sequence name in the assembly", "chrom": "sequence name in the assembly", "start": "start, 1-based", "end": "end, closed",
    "strand": "+ / - / . (not recorded)", "copy_record_start": "start of the copy record of the run (it equals start except where a family unit holds a merged record of the gene)", "copy_record_end": "end of the copy record of the run", "span_bp": "end - start + 1", "cluster_set": "which cluster call: clusters of a family unit, or the cluster table of the catalogue labels", "counted_once": "yes / no: the cluster enters the cluster counts (definition of the source cluster table: one representative per physical locus)",
    "counted_once_why": "the reason, in words", "n_copies": "copies listed in the cluster", "n_copies_counted": "of them counted", "n_copies_annotated": "of them with an annotated protein-coding gene model", "n_orthogroups": "orthogroups among the copies",
    "n_tree_groups": "tree groups among the copies, or words when the class has none", "n_residual_groups": "residual groups among them (a residual group may hold more than one ancestral gene), or words", "n_copies_in_residual_groups": "copies in residual groups, or words",
    "n_copies_without_tree_group": "copies without a tree group, or words", "component_id": "component = matched set of clusters across the two haplotypes", "partner_clusters": "clusters of the other haplotype in the same component, or none", "counterpart_class": "counterpart_cluster / counterpart_region_placed_no_cluster_of_the_family / counterpart_not_placed (README: Hierarchy)", "counterpart_state": "the counterpart class in words, with the evidence (component, locus-map page, number of one-to-one pairs, state of the hogweave view)",
    "LG15_mask": "'no' or the relation of the cluster to the masked intervals of the assembly", "organisation": "computed / not_computed (internal organisation, gfcarch); in the cluster table: the flags that are set, or not_computed with the reason", "catalogue_cluster_ids_overlapping": "catalogue clusters named by the source node of a unit cluster, or words",
    "locus_map_pages": "locus-map pages of the full export that show the cluster", "tree_pages": "tree pages of the full export that hold its copies, or words", "strand_plus": "member copies on the + strand", "strand_minus": "member copies on the - strand",
    "strand_runs_of_members": "runs of consecutive member copies on one strand, in genomic order (e.g. 12- 1+ 3-)", "n_copies_tier1": "member copies of evidence tier 1", "n_copies_tier2": "member copies of evidence tier 2", "n_copies_tier3": "member copies of evidence tier 3",
    "n_copies_tier0": "member copies of evidence tier 0 (not counted)", "component_state": "state of the component, in words", "confidence_flags": "rule-based flags (README: Confidence)", "run_kind": "run of record", "organisation_reason": "source of the organisation row, or the reason why it is not computed",
    "n_members": "member genes of the cluster in the organisation run", "n_other_genes_in_span": "other genes inside the span", "median_distance_between_members_bp": "median distance between consecutive members", "spacing_structure": "spacing statement of the organisation run (no boundary / one long step / sub-arrays)",
    "cooriented_fraction": "share of consecutive member pairs on the same strand", "strand_runs": "strand runs of the members, as stored by the organisation run", "n_intervening_genes": "genes between members", "n_sequence_classes": "sequence classes among the members WITH a protein, at the display cut-off (members without a protein have none: token nc)", "n_members_without_sequence_class": "members without a sequence class (token nc: no gene model or no protein)", "n_classes_counting_each_member_without_protein_as_its_own": "the count stored by the organisation run, in which every member without a protein is one class of its own",
    "signed_class_path": "members in order as class letter + strand (the organisation class path)", "periodic_module_statement": "statement on repeated modules of the class path", "n_modules_called": "repeated modules whose order test passed", "modules": "the repeated blocks in words: candidate module (nominal P; BH q) or tested, not called",
    "n_subarrays": "sub-arrays by spacing", "pattern_flags": "pattern flags that are set (proposals of the organisation run)", "flags_set_n": "number of pattern flags set", "in_shape_model": "yes / no (with the reason for a cluster of a family unit): the cluster is in the descriptor model of the organisation run", "te_bp_share_of_spacers": "share of the spacer bp covered by transposable-element annotation",
    "rank_in_cluster": "rank of the copy in the cluster, in genomic order", "release_protein_id": "protein id of the annotation release for the transcript used, or words when the release protein file gives none (transcript_id identifies the protein)", "transcript_id": "transcript whose CDS gives the protein of the family library", "product": "product name of the annotation",
    "orthogroup": "orthogroup of the 17-species OrthoFinder run, or 'no orthogroup'", "tree_group": "tree group at the ancestor of the two haplotypes (id as stored), or 'none: <reason>'", "group_kind": "tree group / residual group (may hold more than one ancestral gene) / single copy at this level / none: <reason>",
    "sequence_class": "sequence class of the member in the organisation run of this cluster; nc = member without a sequence class (no gene model or no protein); words when no gene path exists for the cluster (joined by copy_id)", "counted": "yes / no / not assessed: the copy enters the counts of the run", "counted_why": "the reason, in words", "annotated": "yes = annotated protein-coding gene model; no (<class>) otherwise",
    "state": "state of the tree-group assignment, in words", "position_class": "M / U / D / R class of the copy in the hogweave view, or 'not assessed'", "primary_cluster_of_the_copy": "yes / no: this cluster is the primary cluster of the copy", "mask_state": "'no' or the masked interval that holds the copy",
    "evidence_tier": "ordinal 0 to 3 (README: Confidence)", "cluster_a": "cluster", "cluster_b": "cluster", "relationship_class": "class of the relationship", "detail": "class detail of the source, or the SD pair id", "evidence": "evidence behind the relationship", "support": "support value of the source",
    "orientation": "same / reversed / direct / inverted / not recorded", "n_shared_groups": "groups shared (composition relationships)", "shared_groups": "their ids", "status": "run of record, or " + SDL, "residual_group": "yes / no / not applicable", "subset_tree": "subset tree that holds the copy as a leaf, or words",
    "level_of_the_tree_group": "level at which the tree group is read", "group_at_root_level_N0": "group at the root level stored beside it, or words", "support_SH_aLRT": "SH-aLRT of the branch above the group, or words", "support_UFBoot": "UFBoot of that branch, or words",
    "group": "group id", "row_kind": "kind of the group", "pattern": "haplotypes with a copy of the run", "Gar_copies": "copies on the C. gariepinus haplotype", "Mac_copies": "copies on the C. macrocephalus haplotype", "Gar_copy_ids": "their ids", "Mac_copy_ids": "their ids",
    "order": "order of the unit in the cluster path", "unit_kind": "member / other gene / pseudogene record / assembly gap", "label_path": "sequence class at the display cut-off (class codes of the organisation run; 'nc' = no sequence class)", "signed_token": "class + strand token",
    "strand_chrom": "strand on the chromosome", "strand_rel": "strand relative to the majority of the cluster", "gap_to_prev_bp": "distance to the previous unit", "copy_category": "category of the unit in the organisation run", "biotype": "gene biotype", "other_family_id": "family label of an intervening gene of another family",
    "flags": "flags of the organisation run for the unit", "member_rank": "rank of a member among the members of the path, from 1, or words", "in_called_module": "yes / no: the member is inside a called module", "subarray_boundary_after": "yes / no: a sub-array boundary (spacing) follows the member",
    "module_id": "id of the repeated block", "call_wording": "the call in words: candidate module (nominal P; BH q) or tested, not called", "first_member_rank": "first member of the block, members counted from 1", "last_member_rank": "last member of the block, members counted from 1",
    "first_member_order_gfcarch_0based": "the same position in the numbering of the gfcarch tables (from 0)", "last_member_order_gfcarch_0based": "the same for the last member", "module_P_nominal": "nominal P of the order test (no multiplicity correction)",
    "module_q_BH": "Benjamini-Hochberg q over the order tests of the unit-cluster run, or words", "unit_shown": "the unit as shown in the call wording", "unit_copies_agreement": "agreement of the copies of the unit", "kind": "kind of block", "called": "yes / no: the order test of the block passed at nominal P <= 0.01 (no multiplicity correction)", "reason": "reason of the call", "unit": "the repeated unit as class tokens", "unit_genes": "genes per unit", "n_repeats": "repeats", "members_in_module": "members inside the block",
    "coverage": "share of the members inside the block", "first_member_order": "first member (0-based order among members)", "last_member_order": "last member", "order_p": "P of the order test of the block (199 draws), or words when not tested", "boundary_uncertainty": "what is not determined about the block boundaries",
    "catalogue_labels": "catalogue labels of the genes of the orthogroup", "counts_note": "what the counts are", "primary_cluster_counted_once": "yes / no",
}

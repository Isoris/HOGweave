"""EXPORTS of HOGweave: feature annotations and links, so that per-fish genotype-like tables of the other tools aggregate
up and down:   variant -> domain -> copy -> gene -> cluster -> component -> tree group / HOG / orthogroup -> family.

HOGweave holds no per-fish data for these families. It exports WHAT A FEATURE IS and WHAT IT BELONGS TO; the per-fish values
come from KWeave, BroodLink and the variant callers, in the contract table values.tsv. `aggregate` moves such values up the links.

  features.tsv            contract table: one row per feature (copy, gene, domain, cluster, component, tree group, HOG, orthogroup, family)
  links.tsv               contract table: child -> parent with the relation and the evidence kind
  crosswalk.tsv           contract table: contract id <-> native id of the HOGweave tables
  feature_annotation.tsv  one row per copy: coordinates (0-based half-open) and its group at every level, or the state text
  sets/<level>.tsv        interval members of every group, for variant collection (feature_id, member copy, contig, start0, end)
  CHECKS.tsv              checks of the export, each with its kind

Rules
  * a state text ('not assessed: ...', 'unresolved: ...') is never a group: no feature, no link; it stays in the annotation row
  * the tree-group link follows hogweave_modules.rootrule (unresolved over loss-minimised groups) when the B4 table is given
  * a residual group is linked with member_of_residual_group, never with member_of_tree_group
  * HOG17r (reconstructed) and HOG7 (OrthoFinder files of the 7-species run) are two sources, never merged; each feature names its source
  * network component and community have no contract level: they are columns of the annotation table only
  * aggregate: a parent gets a number only when every member child has one; else the state is missing with the reason, never 0"""
import collections
import os
import re

from . import NAME, VERSION, CONTRACT
from . import contract as K
from . import rootrule as RR
from . import maturity as MT
from .plugin import check_row, CHECK_COLS, ANNOT_BASE_COLS

LEVELS_WRITTEN = ["domain", "copy", "gene", "cluster", "component", "tree_group", "hog", "orthogroup", "family"]
TOOL = "HOGweave"
ANNOT_COLS = ANNOT_BASE_COLS + ["copy_id", "interval_source", "gene", "gene_family", "count_eligible", "membership_state", "copy_class", "protein_id", "cluster", "cluster_state",
                                "component", "orthogroup", "hog", "hog_source", "hog_node", "hog_kind", "hog_other_source", "tree_group", "tree_group_relation",
                                "tree_group_reading", "tree_group_reason", "tree_group_of_the_stored_scheme", "microsynteny_vs_group", "network_component",
                                "network_community", "phylogenetic_subset", "domains", "domain_state", "source_tool", "source_table"]
SET_COLS = ["feature_id", "level", "member_copy", "contig", "start0", "end", "strand"]
TREE_RELATIONS = ("member_of_tree_group", "member_of_residual_group")
_BRACKET = re.compile(r"\s*\[.*\]\s*$")


def _safe(body):
    return re.sub(r"\s+", "_", str(body).strip())


def _gid(level, value):
    """group feature id of a level value, or '' when the value is a state text"""
    if K.is_state(value):
        return ""
    return K.fid(level, _safe(_BRACKET.sub("", str(value))))


def read_domains(path, databases=("Pfam",), cols=None):
    """long domain table (one row per match) -> ({copy_id: [dict(database, accession, name, aa_start, aa_end)]}, set of copy ids in the table).
    Default column names = P5_domain_rows_long of hogweave 0.2.1 (copy_id, analysis, accession, name, start, end; amino acids, 1-based closed)."""
    c = dict(copy="copy_id", database="analysis", accession="accession", name="name", start="start", end="end")
    c.update(cols or {})
    out, scanned = collections.defaultdict(list), set()
    for r in K.read_tsv(path):
        scanned.add(r[c["copy"]])
        if databases and r[c["database"]] not in databases:
            continue
        out[r[c["copy"]]].append(dict(database=r[c["database"]], accession=r[c["accession"]], name=r.get(c["name"], ""),
                                      aa_start=int(r[c["start"]]), aa_end=int(r[c["end"]])))
    return out, scanned


def build(levels_rows, b4_rows=None, domains=None, family=None, hog_source="HOG17r", source_table="levels_per_copy", scanned=None, id_map=None):
    """-> dict(features, links, crosswalk, annotation, sets, checks, tally). levels_rows: rows of levels_per_copy (hogweave 0.2.x).
    domains: {copy_id: [...]} or None (no domain table given); scanned: set of copy ids with a domain scan (None = not given)."""
    feats, links, xw, annot, sets = collections.OrderedDict(), [], [], [], collections.defaultdict(list)
    rr = RR.apply(b4_rows) if b4_rows is not None else None
    seen_link = set()

    def feature(fid, level, label="", hap="", contig="", start0="", end="", strand="", note="", table=source_table, **attrs):
        if fid not in feats:
            feats[fid] = dict(feature_id=fid, level=level, label=label, genome="", haplotype=hap, contig=contig, start0=start0, end=end, strand=strand,
                              coordinate_note=note, source_tool=TOOL, source_table=table, attributes=attrs)
        return fid

    def link(child, relation, parent, evidence, table=source_table):
        k = (child, relation, parent)
        if k not in seen_link:
            seen_link.add(k)
            links.append(dict(child_id=child, relation=relation, parent_id=parent, evidence=evidence, source_tool=TOOL, source_table=table))

    other = "HOG7" if hog_source == "HOG17r" else "HOG17r"
    for r in levels_rows:
        fam = family or r.get("family", "")
        hap, contig, strand = r["hap"], r["chrom"], r.get("strand", "")
        s0, e = K.from_1based_closed(r["start"], r["end"])
        K.check_interval(s0, e, r["copy_id"])
        new_id = (id_map or {}).get(r["copy_id"], r["copy_id"])      # reissued candidate id, when a plan is given; the row keeps its stored id in copy_id
        cid = feature(K.fid("copy", _safe(new_id)), "copy", r.get("description", ""), hap, contig, s0, e, strand,
                      copy_class=r.get("copy_class", ""), count_eligible=r.get("count_eligible", ""), membership_state=r.get("membership_state", ""))
        xw.append(dict(feature_id=cid, tool=TOOL, native_id=r["copy_id"], native_table=source_table,
                       note="copy id of the HOGweave catalogue (<Hap>:<gene id>)" if new_id == r["copy_id"] else
                       "alias: copy id of the stored tables until the reissue (the id of the anchor evidence record)"))
        a = dict(feature_id=cid, level="copy", genome="", haplotype=hap, contig=contig, start0=s0, end=e, strand=strand, copy_id=r["copy_id"],
                 interval_source=(rr[r["copy_id"]]["interval_source"] or "not recorded") if rr is not None and r["copy_id"] in rr else "not recorded: B4 table not given (column evidence_sources)",
                 gene_family=fam, count_eligible=r.get("count_eligible", ""), membership_state=r.get("membership_state", ""), copy_class=r.get("copy_class", ""),
                 protein_id=r.get("panel_protein_id", ""), network_component=r.get("component", ""), network_community=r.get("community", ""),
                 phylogenetic_subset=r.get("subset", ""), source_tool=TOOL, source_table=source_table)
        parents = {}
        if r.get("gene_id"):
            parents["gene"] = feature(K.fid("gene", _safe(r["gene_id"])), "gene", r.get("description", ""), note="a gene id over haplotypes: no single interval")
            link(cid, "copy_of_gene", parents["gene"], "annotation")
        a["gene"] = parents.get("gene", "not assessed: copy without a gene id (candidate interval)")
        if fam:
            parents["family"] = feature(K.fid("family", _safe(fam)), "family", fam)
            link(cid, "member_of_family", parents["family"], "catalogue_label")
        # cluster (physical locus of kind cluster) and component (matched clusters across haplotypes)
        loc = r.get("locus", "")
        if loc and not K.is_state(loc) and r.get("locus_kind") == "cluster":
            parents["cluster"] = feature(K.fid("cluster", _safe(loc)), "cluster", "", hap, contig, s0, e, "",
                                         "span of the member copies of this table (never read from the id)", n_members=r.get("locus_n_members", ""))
            cf = feats[parents["cluster"]]                     # the interval of a cluster = from the first start to the last end of its member copies
            cf["start0"], cf["end"] = min(cf["start0"], s0), max(cf["end"], e)
            link(cid, "located_in_cluster", parents["cluster"], "physical_coordinates")
            a["cluster"], a["cluster_state"] = parents["cluster"], "cluster"
            comp = r.get("locus_component", "")
            if comp and not K.is_state(comp):
                parents["component"] = feature(K.fid("component", _safe(comp)), "component", note="a matched set of clusters: no single interval")
                link(parents["cluster"], "cluster_of_component", parents["component"], "positional_correspondence")
            a["component"] = parents.get("component", "none: " + (comp or "no component"))
        else:
            a["cluster_state"] = ("single locus (not a cluster)" if r.get("locus_kind") == "single" else loc if loc and K.is_state(loc) else "not assessed: no locus recorded")
            a["cluster"] = "none: " + a["cluster_state"]
            a["component"] = "none: copy not in a cluster"
        # orthogroup: not nested in a family label, so no orthogroup -> family link is written
        og = r.get("OG", "")
        parents["orthogroup"] = _gid("orthogroup", og)
        if parents["orthogroup"]:
            feature(parents["orthogroup"], "orthogroup", og, run="OrthoFinder, 17-species run")
            link(cid, "member_of_OG", parents["orthogroup"], "orthogroup_inference")
        a["orthogroup"] = parents["orthogroup"] or og or "not assessed"
        hv = r.get(hog_source, "")
        parents["hog"] = _gid("hog", hv)
        if parents["hog"]:
            feature(parents["hog"], "hog", hv, source=hog_source, kind=r.get(hog_source + "_kind", ""),
                    note_on_source=("reconstructed 17-species HOG (rule-based approximation of OrthoFinder HOGs)" if hog_source == "HOG17r"
                                    else "N-level HOG file of the 7-species OrthoFinder run"))
            link(cid, "member_of_HOG", parents["hog"], "orthogroup_run_gene_tree (%s)" % hog_source)
            if parents["orthogroup"] and hog_source == "HOG17r":
                link(parents["hog"], "HOG_of_OG", parents["orthogroup"], "nested by definition (same OrthoFinder run)")
        a["hog"] = parents["hog"] or hv or "not assessed"
        a["hog_source"] = hog_source
        a["hog_node"] = "" if not parents["hog"] else hv.split(".")[1] if hog_source == "HOG17r" and hv.count(".") >= 2 else hv.split(".")[0]
        a["hog_kind"] = r.get(hog_source + "_kind", "")
        a["hog_other_source"] = "%s=%s" % (other, r.get(other, ""))
        # tree group: the reading of the root rule when the B4 table is given, else the value of the levels table
        tgv = r.get("tree_group", "")
        level = r.get("tree_group_level", "")
        if rr is not None and r["copy_id"] in rr:
            d = rr[r["copy_id"]]
            if d["tree_group"] and level and not d["tree_group"].startswith(level + "."):          # a group of another node is not a group at the focal node
                d = dict(d, reading="unresolved", tree_group="", relation="", reason="unresolved: no group at %s (group of another node: %s)" % (level, d["tree_group"]))
            tg = _gid("tree_group", d["tree_group"]) if d["tree_group"] else ""
            kind = d["group_kind"]
            a.update(tree_group_reading=d["reading"], tree_group_reason=d["reason"], tree_group_relation=d["relation"],
                     tree_group_of_the_stored_scheme=d["group_of_the_stored_scheme"], microsynteny_vs_group=d["microsynteny_vs_group"])
        else:
            tg = _gid("tree_group", tgv)
            kind = r.get("tree_group_kind", "")
            resid = "residual group" in tgv or kind == "residual"
            a.update(tree_group_reading="root_set_not_recorded" if tg else "not_assessed" if tgv.startswith("not assessed") else "unresolved",
                     tree_group_reason=("group of the stored scheme; the B4 table was not given, so the reading of the full root set is not applied" if tg else tgv),
                     tree_group_relation=("member_of_residual_group" if resid else "member_of_tree_group") if tg else "",
                     tree_group_of_the_stored_scheme=_BRACKET.sub("", tgv) if tg else "", microsynteny_vs_group="")
        if tg:
            parents["tree_group"] = feature(tg, "tree_group", "", kind=kind, node=level, subset=r.get("subset", ""),
                                            note_on_kind="residual: may hold more than one ancestral gene" if a["tree_group_relation"] == "member_of_residual_group" else "")
            link(cid, a["tree_group_relation"], tg, "ML-tree reconciliation (%s)" % a["tree_group_reading"])
        a["tree_group"] = tg or "none: " + a["tree_group_reading"]
        # domains
        if domains is None:
            a["domains"], a["domain_state"] = "", "not assessed: no domain table given"
        else:
            ds = domains.get(r["copy_id"], [])
            ids = []
            for d in ds:
                did = K.fid("domain", "%s|%s|%s|%d-%d" % (_safe(new_id), _safe(d["database"]), _safe(d["accession"]), d["aa_start"], d["aa_end"]))
                feature(did, "domain", d["name"], hap, contig, "", "", strand,
                        "protein positions only (amino acids, 1-based closed, in the id); not mapped to the genome: variants reach a domain through its copy",
                        table="domain table", database=d["database"], accession=d["accession"], aa_start=d["aa_start"], aa_end=d["aa_end"])
                link(did, "domain_of_copy", cid, "protein_domain_match", "domain table")
                ids.append(did)
            a["domains"] = ";".join(ids)
            a["domain_state"] = (("%d domain rows" % len(ds)) if ds else "no domain row of the chosen databases (protein in the domain table)" if scanned is not None and r["copy_id"] in scanned
                                 else "not assessed: copy not in the domain table" if scanned is not None else "no domain row in the table (scan state not given)")
        annot.append(a)
        for lev, pid in parents.items():
            if pid:
                sets[lev].append(dict(feature_id=pid, level=lev, member_copy=cid, contig=contig, start0=s0, end=e, strand=strand))
    # ---- checks
    ch = []
    copies = [f for f in feats.values() if f["level"] == "copy"]
    ch.append(check_row("one copy feature per row of the levels table", "by construction", len(levels_rows), len(copies)))
    ch.append(check_row("copy ids are unique in the levels table", "partition invariant", len(levels_rows), len({r["copy_id"] for r in levels_rows})))
    ch.append(check_row("tree-group links = annotation rows with a tree group (two routes)", "two counts of the same data",
                        sum(1 for a in annot if not K.is_state(a["tree_group"])), sum(1 for l in links if l["relation"] in TREE_RELATIONS)))
    multi = collections.Counter((l["child_id"], "tree" if l["relation"] in TREE_RELATIONS else l["relation"]) for l in links
                                if l["relation"] in TREE_RELATIONS + ("member_of_HOG", "member_of_OG"))
    ch.append(check_row("no copy is linked to more than one tree group, HOG or orthogroup", "partition invariant", 0, sum(1 for n in multi.values() if n > 1)))
    ch.append(check_row("no link end is a state text", "partition invariant", 0,
                        sum(1 for l in links for x in (l["child_id"], l["parent_id"]) if K.is_state(x.split(":", 1)[1]))))
    ch.append(check_row("every link end is a feature of features.tsv", "partition invariant", 0, sum(1 for l in links for x in (l["child_id"], l["parent_id"]) if x not in feats)))
    tal = collections.Counter(a["tree_group_reading"] for a in annot)
    ch.append(check_row("readings of the root rule add up to the copies", "partition invariant", len(annot), sum(tal.values())))
    return dict(features=list(feats.values()), links=links, crosswalk=xw, annotation=annot, sets=sets, checks=ch, tally=dict(tal))


def write(res, out_dir, inputs=(), parameters=None, comments=()):
    prov = K.provenance("export feature annotations", module="export", inputs=inputs, parameters=parameters, root_rule=RR.RULE)
    head = list(comments) + ["coordinates 0-based half-open on the contigs of the assembly; a state text is never a group"]
    n = {}
    W = MT.Writer(out_dir, MT.lookup("export", "annotate: features"))
    n["features"] = W(os.path.join(out_dir, "features.tsv"), res["features"], K.FEATURE_COLS, prov, head)
    n["links"] = W(os.path.join(out_dir, "links.tsv"), res["links"], K.LINK_COLS, prov, head)
    n["crosswalk"] = W(os.path.join(out_dir, "crosswalk.tsv"), res["crosswalk"], K.XWALK_COLS, prov, head)
    n["feature_annotation"] = W(os.path.join(out_dir, "feature_annotation.tsv"), res["annotation"], ANNOT_COLS, prov, head + [
        "one row per copy; tree_group_reading follows the rule: " + RR.RULE,
        "maturity of the tree_group_* columns: %(maturity)s %(reason)s" % MT.lookup("export", "annotate: tree-group"),
        "maturity of each level = the label of the step that made it (hogweave maturity): HOG17r [EXPERIMENTAL]; network_component [METHOD NOT YET CORRECT] as a group; network_community [EXPERIMENTAL]",
        "an id cell holds a contract id or a text that starts with none / not / no; gene_family = gene family (never a sib family)",
        "network_component / network_community are columns only (no contract level); hog = source named in hog_source, the other source is in hog_other_source"])
    for lev, rows in sorted(res["sets"].items()):
        n["sets/" + lev] = W(os.path.join(out_dir, "sets", lev + ".tsv"), rows, SET_COLS, prov, ["interval members of every %s feature (for variant collection)" % lev])
    n["checks"] = W(os.path.join(out_dir, "CHECKS.tsv"), res["checks"], CHECK_COLS, prov,
                              ["only 'external known answer' checks are validation; the other kinds are bookkeeping"])
    n["manifest"] = W.finish(prov)
    return n


# --------------------------------------------------------------------------------------------- up and down the links
def parents_map(links, relations=None):
    up = collections.defaultdict(set)
    for l in links:
        if relations is None or l["relation"] in relations:
            up[l["child_id"]].add(l["parent_id"])
    return up


def ancestors(feature_id, up):
    """every feature above one feature (transitive), as {feature id: number of links between}"""
    out, front, d = {}, {feature_id}, 0
    while front:
        d += 1
        nxt = set()
        for x in front:
            for p in up.get(x, ()):
                if p not in out and p != feature_id:
                    out[p] = d
                    nxt.add(p)
        front = nxt
    return out


def members(feature_id, links, level=None):
    """every feature below one feature (transitive); with `level`, only the features of that level"""
    down = collections.defaultdict(set)
    for l in links:
        down[l["parent_id"]].add(l["child_id"])
    out, front = set(), {feature_id}
    while front:
        nxt = set()
        for x in front:
            for c in down.get(x, ()):
                if c not in out:
                    out.add(c)
                    nxt.add(c)
        front = nxt
    return sorted(x for x in out if level is None or K.level_of(x) == level)


def aggregate(values, links, to_levels=("gene", "cluster", "component", "tree_group", "hog", "orthogroup", "family"), stat="sum", child_level="copy"):
    """per-fish values of child features (contract rows, VALUE_COLS) -> values of their parent features.

    For one fish x parent x value_type: the statistic over the MEMBER children of the parent (every feature of `child_level`
    linked to it, directly or through other features). The parent gets state VALUE only when every member child has state
    VALUE for that fish; otherwise the state is NOT_ASSESSED with the reason (how many members have which state) and the
    partial number stays readable in raw_value. A missing child is never counted as 0; a member without a row for the fish
    counts as 'no row'. Dosage is not copy number: the value type and the estimator of the children are carried, and the
    statistic is named in the estimator."""
    if stat not in ("sum", "mean"):
        raise ValueError("stat is sum or mean")
    up = parents_map(links)
    anc, member_of = {}, collections.defaultdict(set)
    for c in {l["child_id"] for l in links if K.level_of(l["child_id"]) == child_level}:
        anc[c] = [p for p in ancestors(c, up) if K.level_of(p) in to_levels]
        for p in anc[c]:
            member_of[p].add(c)
    cell = collections.defaultdict(dict)                     # (fish, parent, value_type) -> {child: row}
    for v in values:
        for p in anc.get(v["feature_id"], ()):
            cell[(v["fish_id"], p, v["value_type"])][v["feature_id"]] = v
    out = []
    for (fish, p, vt), got in sorted(cell.items()):
        mem = member_of[p]
        ok = [float(got[c]["value"]) for c in mem if c in got and got[c]["state"] == K.STATE_VALUE]
        states = collections.Counter(got[c]["state"] if c in got else "no row" for c in mem)
        est = sorted({got[c].get("estimator", "") for c in got})
        estimator = "%s over %d member %s features of [%s]" % (stat, len(mem), child_level, "; ".join(est))
        part = (sum(ok) if stat == "sum" else sum(ok) / len(ok)) if ok else ""
        qual = "%d of %d members with a value" % (len(ok), len(mem))
        if len(ok) == len(mem):
            out.append(K.value_row(fish, p, part, vt, estimator=estimator, quality=qual, numeric_state="COMPUTED", source_tool=TOOL, source_table="aggregate"))
        else:
            reason = "members without a value: " + ", ".join("%s %d" % kv for kv in sorted(states.items()) if kv[0] != K.STATE_VALUE)
            out.append(K.value_row(fish, p, "", vt, state="NOT_ASSESSED", missing_reason=reason, raw_value=part, estimator=estimator, quality=qual,
                                   source_tool=TOOL, source_table="aggregate"))
    return out


# --------------------------------------------------------------------------------------------- commands
def cmd_annotate(a):
    MT.announce("export", "annotate: features")
    MT.announce("export", "annotate: tree-group")
    K.memory_gate(a.min_free_mb)
    lv, _cols, _prov, com = K.read_tsv(a.levels, with_meta=True)
    b4 = K.read_tsv(a.b4) if a.b4 else None
    dom, scanned = read_domains(a.domains, tuple(x for x in a.domain_databases.split(",") if x)) if a.domains else (None, None)
    id_map = None
    if a.id_aliases:
        from . import reissue as _reissue
        id_map = _reissue.read_mapping(a.id_aliases)
    res = build(lv, b4, dom, a.family or None, a.hog_source, os.path.basename(a.levels), scanned, id_map)
    keep = [c[2:] for c in com if c.startswith("# CHECK") or "family definition" in c][:3]
    n = write(res, a.out, [x for x in (a.levels, a.b4, a.domains) if x], dict(hog_source=a.hog_source, family=a.family, domain_databases=a.domain_databases),
              ["statements of the source table kept: " + " | ".join(keep)] if keep else [])
    print("written: " + "; ".join("%s %d" % kv for kv in n.items()))
    print("tree-group readings: " + "; ".join("%s %d" % kv for kv in sorted(res["tally"].items())))
    for c in res["checks"]:
        print("  [%s] (%s) %s: expected %s, observed %s" % (c["result"], c["check_kind"], c["check"], c["expected"], c["observed"]))
    return 1 if any(c["result"] != "pass" for c in res["checks"]) else 0


def cmd_aggregate(a):
    K.memory_gate(a.min_free_mb)
    out = aggregate(K.read_tsv(a.values), K.read_tsv(a.links), tuple(a.levels.split(",")), a.stat, a.child_level)
    lab, why = MT.announce("export", "aggregate")
    prov = K.provenance("aggregate per-fish values up the links", module="export", inputs=[a.values, a.links], parameters=dict(stat=a.stat, levels=a.levels, child_level=a.child_level),
                        maturity=K.MATURITY_TOKENS[lab], maturity_reason=why)
    n = K.write_tsv(a.out, out, K.VALUE_COLS, prov, ["maturity: %s %s" % (lab, why), "a parent has a value only when every member child has one; else NOT_ASSESSED with the reason; a missing value is never 0"])
    print("values written: %d (%d with a value)" % (n, sum(r["state"] == K.STATE_VALUE for r in out)))
    return 0


MEMBER_COLS = ["feature_id", "member_id", "member_level"]


def cmd_members(a):
    """the features below one feature; printed, and with --out written as members.tsv (feature_id, member_id, member_level)"""
    got = members(a.feature, K.read_tsv(a.links), a.level or None)
    for x in got:
        print(x)
    if a.out:
        rows = [dict(feature_id=a.feature, member_id=x, member_level=K.level_of(x)) for x in got]
        K.write_tsv(os.path.join(a.out, "members.tsv"), rows, MEMBER_COLS,
                    K.provenance("members of a feature", module="export", inputs=[a.links], parameters=dict(feature=a.feature, level=a.level)),
                    ["one row per feature below %s, down the links" % a.feature])
    return 0


def add_subparser(subparsers):
    p = subparsers.add_parser("export", help="feature annotations and links for GWAS / QTL tables; aggregation of per-fish values")
    sub = p.add_subparsers(dest="export_command")
    e = sub.add_parser("annotate", help="levels_per_copy (+ B4 table, + domain table) -> contract tables, feature annotation, set files")
    e.add_argument("--levels", required=True, help="levels_per_copy table of a hogweave 0.2.x run")
    e.add_argument("--b4", help="B4_end_to_end table of the same run (applies the root rule: unresolved over loss-minimised groups)")
    e.add_argument("--domains", help="long domain table: copy_id, analysis, accession, name, start, end (amino acids)")
    e.add_argument("--domain-databases", default="Pfam")
    e.add_argument("--hog-source", default="HOG17r", choices=["HOG17r", "HOG7"])
    e.add_argument("--family", default="")
    e.add_argument("--id-aliases", default="", help="copy_id_reissue_plan.tsv of `export reissue-ids`: write the reissued ids, with the stored ids as crosswalk aliases")
    e.add_argument("--out", required=True)
    e.add_argument("--min-free-mb", type=float, default=1200)
    e.set_defaults(func=cmd_annotate)
    g = sub.add_parser("aggregate", help="per-fish values of copies -> values of genes, clusters, groups, families")
    g.add_argument("--values", required=True, help="contract values.tsv (fish x feature)")
    g.add_argument("--links", required=True)
    g.add_argument("--out", required=True)
    g.add_argument("--levels", default="gene,cluster,component,tree_group,hog,orthogroup,family")
    g.add_argument("--child-level", default="copy")
    g.add_argument("--stat", default="sum", choices=["sum", "mean"])
    g.add_argument("--min-free-mb", type=float, default=1200)
    g.set_defaults(func=cmd_aggregate)
    m = sub.add_parser("members", help="the features below one feature (down the links)")
    m.add_argument("--links", required=True)
    m.add_argument("--feature", required=True)
    m.add_argument("--level", default="")
    m.add_argument("--out", default="", help="also write members.tsv (feature_id, member_id, member_level) to this folder; the guard manifest stands beside it")
    m.set_defaults(func=cmd_members)
    from . import sets as _sets                              # variant set files and domain mapping (imported here: sets imports this module)
    _sets.add_commands(sub)
    from . import reissue as _reissue
    _reissue.add_commands(sub)
    from . import srcrecords as _srcrecords
    _srcrecords.add_commands(sub)
    p.set_defaults(func=lambda a: (p.print_help() or 2))
    return p


def selftest():
    """planted levels table of four copies; answers written by hand"""
    rows = [dict(family="F", copy_id="Gar:g1", hap="Gar", chrom="S_gar_1", start="101", end="200", strand="+", gene_id="g1", OG="OG1", HOG17r="OG1.N2.d001",
                 HOG7="N2.HOG1", tree_group="N12.gaaa", tree_group_kind="hog", tree_group_level="N12", locus="LC|v|F|Gar|S_gar_1:101-900", locus_kind="cluster",
                 locus_component="CM|v|all|c1", locus_n_members="3"),
            dict(family="F", copy_id="Mac:g1", hap="Mac", chrom="S_mac_1", start="11", end="90", strand="-", gene_id="g1", OG="OG1", HOG17r="OG1.N2.d001",
                 HOG7="N2.HOG1", tree_group="N12.gaaa", tree_group_kind="hog", tree_group_level="N12", locus="LC|v|F|Mac|S_mac_1:11-90", locus_kind="single",
                 locus_component="no component", locus_n_members="1"),
            dict(family="F", copy_id="Gar:g2", hap="Gar", chrom="S_gar_1", start="301", end="400", strand="+", gene_id="g2", OG="OG1", HOG17r="OG1.N2.root",
                 HOG7="not assessed: protein not in a row of the 7-species HOG table of this node", tree_group="N12.gbbb [residual group: may hold more than one ancestral gene]",
                 tree_group_kind="residual", tree_group_level="N12", locus="LC|v|F|Gar|S_gar_1:101-900", locus_kind="cluster", locus_component="CM|v|all|c1", locus_n_members="3"),
            dict(family="F", copy_id="Gar:g3", hap="Gar", chrom="S_gar_1", start="801", end="900", strand="+", gene_id="g3", OG="not assessed: protein not assigned to an orthogroup by the 17-species run",
                 HOG17r="not assessed: protein not assigned to an orthogroup by the 17-species run", HOG7="not assessed: x", tree_group="not assessed: not a tree input",
                 tree_group_kind="no group", tree_group_level="N12", locus="LC|v|F|Gar|S_gar_1:101-900", locus_kind="cluster", locus_component="CM|v|all|c1", locus_n_members="3")]
    b4 = [dict(copy_id="Gar:g1", assignment_state="assigned_root_stable_group", state_full_root_set="unresolved_by_root", group="N12.gaaa", group_kind="hog"),
          dict(copy_id="Mac:g1", assignment_state="assigned_root_stable_group", state_full_root_set="assigned", group="N12.gaaa", group_kind="hog"),
          dict(copy_id="Gar:g2", assignment_state="in_residual_group", state_full_root_set="assigned", group="N12.gbbb", group_kind="residual"),
          dict(copy_id="Gar:g3", assignment_state="not_in_tree", state_full_root_set="", group="", group_kind="")]
    res = build(rows, b4)
    by = {a["copy_id"]: a for a in res["annotation"]}
    k = "external known answer"
    out = list(res["checks"])
    out.append(check_row("planted: a group that exists only under the loss-aware roots gets no tree-group link", k, ("unresolved_root_dependent", "none: unresolved_root_dependent"),
                         (by["Gar:g1"]["tree_group_reading"], by["Gar:g1"]["tree_group"])))
    out.append(check_row("planted: a residual group is linked as residual", k, "member_of_residual_group", by["Gar:g2"]["tree_group_relation"]))
    out.append(check_row("planted: a state text makes no orthogroup feature", k, 1, sum(f["level"] == "orthogroup" for f in res["features"])))
    out.append(check_row("planted: cluster interval = span of its member copies, 0-based half-open", k, (100, 900),
                         next((f["start0"], f["end"]) for f in res["features"] if f["level"] == "cluster")))
    vals = [K.value_row("IND001", "copy:Gar:g1", 1.0, "kmer_dosage", estimator="e"), K.value_row("IND001", "copy:Gar:g2", 2.0, "kmer_dosage", estimator="e"),
            K.value_row("IND001", "copy:Gar:g3", "", "kmer_dosage", state="LOW_SIGNAL", missing_reason="too few words", raw_value=0.1, estimator="e"),
            K.value_row("IND002", "copy:Gar:g1", 1.0, "kmer_dosage", estimator="e"), K.value_row("IND002", "copy:Gar:g2", 1.0, "kmer_dosage", estimator="e"),
            K.value_row("IND002", "copy:Gar:g3", 0.5, "kmer_dosage", estimator="e")]
    ag = {(v["fish_id"], v["feature_id"]): v for v in aggregate(vals, res["links"], ("cluster",))}
    clu = next(f["feature_id"] for f in res["features"] if f["level"] == "cluster")
    out.append(check_row("planted: cluster value = sum of its three copies when all have a value", k, ("VALUE", "2.5"), (ag[("IND002", clu)]["state"], "%g" % float(ag[("IND002", clu)]["value"]))))
    out.append(check_row("planted: a cluster with one LOW_SIGNAL copy has no value, the reason, and the partial sum in raw_value", k, ("NOT_ASSESSED", "", "3"),
                         (ag[("IND001", clu)]["state"], ag[("IND001", clu)]["value"], "%g" % float(ag[("IND001", clu)]["raw_value"]))))
    return out

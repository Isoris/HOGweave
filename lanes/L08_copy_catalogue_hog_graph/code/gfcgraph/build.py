"""Config-driven build, export and record-level queries.

A config is a JSON file; every path in it is relative to the config file unless absolute. Nothing about the production
universe is written in the code: genome version, annotation files, exclusion BED and freeze id all come from the config.
"""
import hashlib, json, os
from . import settings as _settings
from .model import Graph, SCHEMA_VERSION, NODE_TYPES, EDGE_TYPES, read_tsv, write_tsv
from . import evidence as ev, copies, layers, views, invariants, integrate, trees

STATUSES = ("FIXTURE", "PROVISIONAL", "FROZEN")


def _path(base, p):
    return p if os.path.isabs(p) else os.path.normpath(os.path.join(base, p))


def _md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def _rows(base, spec, used):
    """spec = {"path": ..., "columns": {canonical name: column in the file}, "where": {column: value}}"""
    p = _path(base, spec["path"]); used.append(p); rows = read_tsv(p); cm = spec.get("columns", {})
    out = []
    for r in rows:
        if any(r.get(k) != v for k, v in spec.get("where", {}).items()):
            continue
        d = dict(r)
        for canon, col in cm.items():
            d[canon] = r.get(col, "")
        out.append(d)
    return out


def build(cfg, base=".", reverse=False):
    """cfg: dict (see fixtures/synth/config.json and config/production_inputs.template.json). reverse = feed every input in
    reverse order (used by the rebuild gate: the result must not depend on input order)."""
    status = cfg.get("status", "PROVISIONAL")
    if status not in STATUSES:
        raise ValueError(f"status must be one of {STATUSES}")
    if status == "FROZEN" and not cfg.get("universe_freeze_id"):
        raise ValueError("status FROZEN needs universe_freeze_id (the copy universe is frozen only after the assembly correction)")
    used = []; rv = (lambda x: list(reversed(x))) if reverse else (lambda x: list(x))
    g = Graph(_settings.make(cfg.get("settings")), dict(name=cfg.get("name", ""), status=status, genome_version=cfg.get("genome_version", ""),
                                                     universe_freeze_id=cfg.get("universe_freeze_id", ""), schema=SCHEMA_VERSION))
    recs = []
    for e in cfg.get("evidence", []):
        p = _path(base, e["path"]); used.append(p)
        if e["loader"] == "gff_models":
            recs += ev.load_gff_models(p, e["hap"], e["source"], e.get("kind", "gene_model"))
        elif e["loader"] == "miniprot_gff":
            recs += ev.load_miniprot_gff(p, e["hap"], e.get("source", "miniprot"))
        elif e["loader"] == "candidates_tsv":
            recs += ev.load_candidates_tsv(p, e.get("source", "candidate"), e.get("columns"))
        else:
            raise ValueError(f"unknown evidence loader {e['loader']}")
    bed = []
    if cfg.get("exclusion_bed"):
        p = _path(base, cfg["exclusion_bed"]); used.append(p); bed = ev.load_bed(p)
        g.meta["exclusion_bed"] = {"path": p, "md5": _md5(p), "intervals": len(bed)}
    else:
        g.meta["exclusion_bed"] = {"path": "", "md5": "", "intervals": 0, "note": "NO exclusion BED given"}
    copies.build_copies(g, rv(recs), bed)
    if cfg.get("labels"):
        layers.add_labels(g, rv(_rows(base, cfg["labels"], used)), cfg["labels"].get("source", ""))
    if cfg.get("label_relations"):
        layers.add_label_relations(g, rv(_rows(base, cfg["label_relations"], used)), cfg["label_relations"].get("source", ""))
    layers.memberships_from_evidence(g)
    for m in cfg.get("memberships", []):
        layers.add_memberships(g, rv(_rows(base, m, used)), m.get("source", ""))
    for o in cfg.get("orthogroup_runs", []):
        p = _path(base, o["path"]); used.append(p)
        if o.get("format", "long") == "wide":
            idm = None
            if o.get("id_map"):
                mp = _path(base, o["id_map"]["path"]); used.append(mp)
                idm = {r[o["id_map"]["from"]]: r[o["id_map"]["to"]] for r in read_tsv(mp)}
            it = layers.read_orthogroups_wide(p, o["columns"], o.get("strip_prefix"), idm)
        else:
            it = layers.read_assignments_long(p, o.get("hap_col", "hap"), o.get("id_col", "gid"), o.get("group_col", "og"))
        layers.add_orthogroups(g, o["run"], rv(list(it)), o.get("source", os.path.basename(p)))
    for h in cfg.get("hog_schemes", []):
        groups = _rows(base, h["groups"], used) if h.get("groups") else []
        arows = _rows(base, h["assignments"], used); col = h.get("scheme_from_column")
        if col:      # group ids that are local to one tree: one scheme per tree, "<scheme>:<value of the column>"
            for val in sorted({r[col] for r in arows}):
                layers.add_hogs(g, f"{h['scheme']}:{val}", rv([r for r in arows if r[col] == val]), rv([x for x in groups if x.get(col) == val]),
                                dict(h.get("meta") or {}, tree_id=val), h.get("source", ""))
        else:
            layers.add_hogs(g, h["scheme"], rv(arows), rv(groups), h.get("meta"), h.get("source", ""))
    if cfg.get("blocks"):
        layers.add_blocks(g, rv(_rows(base, cfg["blocks"], used)), cfg["blocks"].get("source", ""))
    for s in cfg.get("pair_scores", []):
        layers.add_copy_pair_edges(g, s.get("edge_type", "seq_similarity"), rv(_rows(base, s, used)), s["source"], s.get("method_version", ""))
    for a, b in cfg.get("og_crosswalks", []):
        g.ledgers[f"og_crosswalk_{a}__{b}"] = layers.og_crosswalk(g, a, b)
    names = {}
    for v in cfg.get("views", []):
        v = dict(v); cl = v.pop("clusters", None)
        V = views.View(**v); names[V.name] = views.build_view(g, V, clusters=rv(_rows(base, cl, used)) if cl else None)
    for m in cfg.get("locus_matches", []):
        views.add_locus_matches(g, names[m["view"]], rv(_rows(base, m, used)), m.get("source", ""))
    for c in cfg.get("composition_edges", []):
        views.composition_edges(g, names[c["view"]], c["level"])
    for c in cfg.get("components", []):
        views.build_components(g, names[c["view"]], c.get("component_set", "all"), c.get("evidence_types"))
    for m in cfg.get("evidence_mappings", []):          # existing results attached through a mapping file (see integrate.py)
        mp = _path(base, m); used.append(mp); integrate.import_mapping(g, mp)
    for k in g.ledgers:
        if k == "unresolved_inputs":
            g.ledgers[k].sort(key=lambda r: json.dumps(r, sort_keys=True))
        elif k == "alias_conflicts":
            g.ledgers[k].sort(key=lambda r: json.dumps(r, sort_keys=True))
    g.meta["inputs"] = [{"path": p, "md5": _md5(p), "bytes": os.path.getsize(p)} for p in sorted(set(used))]
    g.meta["view_names"] = names
    return g


def build_file(config_path, reverse=False):
    with open(config_path, encoding="utf-8") as f:
        cfg = json.load(f)
    return build(cfg, os.path.dirname(os.path.abspath(config_path)), reverse)


# ---------------------------------------------------------------------------------------------- export
def copies_table(graph):
    rows = []
    for c in graph.nodes_of("copy"):
        a = graph.nodes[c]
        r = dict(copy_id=c, **{k: a[k] for k in ("hap", "chrom", "start", "end", "strand", "copy_class", "integrity", "agreement_class", "sources",
                                                 "n_sources", "linked_sources", "gene_ids", "prior_ids", "anchor_source", "flags", "merge_alt_ids",
                                                 "excluded", "exclusion_names", "exclusion_overlap_frac")})
        r["labels"] = sorted({graph.nodes[e["dst"]]["label_id"] + ("" if e["eligible"] else "(linked)") for e in graph.edges_of("member_of_label", src=c)})
        r["family_units"] = sorted({graph.nodes[u]["unit_id"] for e in graph.edges_of("member_of_label", src=c) for u in graph.targets(e["dst"], "label_in_unit")})
        r["orthogroups"] = sorted(f"{e['evkey']}={graph.nodes[e['dst']]['og_id']}" for e in graph.edges_of("in_orthogroup", src=c))
        r["hogs"] = sorted(f"{e['evkey']}={graph.nodes[e['dst']]['hog_id']}({e['assignment']})" for e in graph.edges_of("in_hog", src=c))
        r["n_core_evidence"] = len(graph.sources(c, "evidence_of")); r["n_linked_evidence"] = len(graph.sources(c, "alt_model_of"))
        rows.append(r)
    rows.sort(key=lambda r: (r["hap"], r["chrom"], r["start"], r["end"], r["copy_id"]))
    return rows


COPY_COLS = ["copy_id", "hap", "chrom", "start", "end", "strand", "copy_class", "integrity", "agreement_class", "sources", "n_sources",
             "linked_sources", "n_core_evidence", "n_linked_evidence", "gene_ids", "prior_ids", "anchor_source", "flags", "merge_alt_ids",
             "excluded", "exclusion_names", "exclusion_overlap_frac", "labels", "family_units", "orthogroups", "hogs"]


def evidence_table(graph):
    rows = []
    for n in graph.nodes_of("evidence"):
        a = graph.nodes[n]; core = graph.edges_of("evidence_of", src=n); alt = graph.edges_of("alt_model_of", src=n)
        rows.append(dict(evidence_id=n, **{k: a[k] for k in ("source", "source_id", "kind", "hap", "chrom", "start", "end", "strand", "parent", "target",
                                                             "tstart", "tend", "cds_bp", "source_locus")},
                         role="core" if core else ";".join(sorted({e["role"] for e in alt})), copy_ids=sorted(e["dst"] for e in core + alt),
                         labels=[f"{l}:{r}" for l, r in a["labels"]], src_attrs=a["src_attrs"]))
    rows.sort(key=lambda r: (r["hap"], r["chrom"], r["start"], r["end"], r["evidence_id"]))
    return rows


def export(graph, folder, gate=True):
    """Write the graph (nodes.tsv, edges.tsv, graph_state.json), the flat tables and manifest.json. Returns the manifest."""
    os.makedirs(folder, exist_ok=True)
    rep = invariants.gate(graph) if gate else invariants.check(graph)
    st = graph.meta.get("status", "PROVISIONAL"); head = f"gfcgraph export | status {st} | genome {graph.meta.get('genome_version', '')} | freeze id {graph.meta.get('universe_freeze_id', '') or 'none'} | digest {graph.digest()[:16]}"
    graph.save(folder)
    write_tsv(os.path.join(folder, "copies.tsv"), copies_table(graph), COPY_COLS, head + "\none row per physical copy (R6); excluded copies are kept with excluded = True")
    write_tsv(os.path.join(folder, "evidence_ledger.tsv"), evidence_table(graph), None, head + "\none row per source record with its original coordinates and its role")
    for name, rows in sorted(graph.ledgers.items()):
        write_tsv(os.path.join(folder, f"ledger_{name}.tsv"), rows, None, head)
    for name, vid in sorted(graph.meta.get("view_names", {}).items()):
        write_tsv(os.path.join(folder, f"view_{name}.tsv"), views.view_table(graph, vid), None, head + f"\nview {vid}: one row per (copy, group, locus); role = context rows are never counted")
        write_tsv(os.path.join(folder, f"loci_{name}.tsv"), views.loci_table(graph, vid), None, head + f"\nview {vid}: one row per R4 locus")
    if graph.nodes_of("measure") or graph.nodes_of("dup_node"):
        write_tsv(os.path.join(folder, "evidence_records.tsv"), integrate.records_table(graph), integrate.REC_COLS,
                  head + "\nPROVISIONAL evidence records, valid only for the copy catalogue " + integrate.catalogue_digest(graph)[:16])
        write_tsv(os.path.join(folder, "duplication_nodes.tsv"), [dict(node=d, **{k: v for k, v in graph.nodes[d].items() if k != "type"}) for d in graph.nodes_of("dup_node")], None, head)
    for t in graph.nodes_of("tree"):
        write_tsv(os.path.join(folder, f"tree_{graph.nodes[t]['tree_id']}.tsv".replace(":", "_")), trees.tree_table(graph, graph.nodes[t]["tree_id"]), None,
                  head + "\nimported tree as serialised in its file; no root chosen; PROVISIONAL")
    nt, et = {}, {}
    for a in graph.nodes.values():
        nt[a["type"]] = nt.get(a["type"], 0) + 1
    for k in graph.edges:
        et[k[0]] = et.get(k[0], 0) + 1
    man = dict(schema=SCHEMA_VERSION, meta=graph.meta, settings=graph.settings, digest=graph.digest(), node_counts=dict(sorted(nt.items())),
               edge_counts=dict(sorted(et.items())), invariants=rep, ledger_rows={k: len(v) for k, v in sorted(graph.ledgers.items())})
    with open(os.path.join(folder, "manifest.json"), "w", encoding="utf-8") as f:
        json.dump(man, f, indent=1, sort_keys=True)
    return man


# ---------------------------------------------------------------------------------------------- record queries
def copy_record(graph, copy_id):
    """everything the graph knows about one copy, across all layers and views"""
    a = dict(graph.nodes[copy_id]); a["copy_id"] = copy_id
    a["evidence"] = [dict(evidence_id=e["src"], role=e["role"], **{k: graph.nodes[e["src"]][k] for k in ("source", "source_id", "kind", "start", "end", "strand")})
                     for e in graph.edges_of("evidence_of", dst=copy_id) + graph.edges_of("alt_model_of", dst=copy_id)]
    a["labels"] = [dict(label=graph.nodes[e["dst"]]["label_id"], rule=e["evidence_source"], eligible=e["eligible"]) for e in graph.edges_of("member_of_label", src=copy_id)]
    a["orthogroups"] = {e["evkey"]: sorted(graph.nodes[x["dst"]]["og_id"] for x in graph.edges_of("in_orthogroup", src=copy_id) if x["evkey"] == e["evkey"])
                        for e in graph.edges_of("in_orthogroup", src=copy_id)}
    a["hogs"] = [dict(scheme=e["evkey"], hog=graph.nodes[e["dst"]]["hog_id"], assignment=e["assignment"], kind=graph.nodes[e["dst"]].get("kind", ""),
                      lineage=[graph.nodes[h]["hog_id"] for h in layers.hog_lineage(graph, e["dst"])]) for e in graph.edges_of("in_hog", src=copy_id)]
    a["loci"] = [dict(view=graph.nodes[e["dst"]]["view"], locus=e["dst"], role=e["role"], kind=graph.nodes[e["dst"]]["kind"]) for e in graph.edges_of("in_locus", src=copy_id)]
    a["pair_edges"] = [dict(type=k[0], other=k[2] if k[1] == copy_id else k[1], key=k[3], value=e["value"]) for k, e in sorted(graph.edges.items())
                       if k[0] in graph.settings["copy_pair_edge_types"] and copy_id in (k[1], k[2])]
    return a


def find_copies(graph, hap=None, label=None, unit=None, orthogroup=None, hog=None, flag=None, copy_class=None, include_excluded=False, where=None):
    """copy ids filtered on any layer. orthogroup = (run, og id); hog = (scheme, hog id), matched on the group itself or on any
    imported ancestor (nested assignments)."""
    out = []
    for c in graph.nodes_of("copy"):
        a = graph.nodes[c]
        if (a["excluded"] and not include_excluded) or (hap and a["hap"] != hap) or (flag and flag not in a["flags"]) or (copy_class and a["copy_class"] != copy_class):
            continue
        labs = [e["dst"] for e in graph.edges_of("member_of_label", src=c)]
        if label and "LB|" + label not in labs:
            continue
        if unit and not any("FU|" + unit in graph.targets(l, "label_in_unit") for l in labs):
            continue
        if orthogroup and f"OG|{orthogroup[0]}|{orthogroup[1]}" not in graph.targets(c, "in_orthogroup"):
            continue
        if hog and not any(f"HG|{hog[0]}|{hog[1]}" in layers.hog_lineage(graph, h) for h in graph.targets(c, "in_hog")):
            continue
        if where and not where(a):
            continue
        out.append(c)
    return out


def schema_text():
    lines = ["NODES (type | id prefix | level | meaning)"]
    lines += [f"  {t:15s} {p:3s} {lv:3s} {m}" for t, (p, lv, m) in NODE_TYPES.items()]
    lines += ["EDGES (type | source -> target | layer | meaning)"]
    lines += [f"  {t:25s} {a} -> {b} | {ly} | {m}" for t, (a, b, ly, m) in EDGE_TYPES.items()]
    lines += ["every edge: metric, value, units, evidence_source, method_version, uncertainty, eligible (+ evkey = one edge per evidence source / type)"]
    return "\n".join(lines)

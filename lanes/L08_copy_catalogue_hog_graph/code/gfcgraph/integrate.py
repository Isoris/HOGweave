"""Evidence-integration interface (author spec WL05-WL06, 2026-11-29): attach EXISTING results to the graph.

One generic record ("measure" node) = one measured value of one source, attached to a copy, a copy pair, a locus, a physical
locus, a HOG / orthogroup, a family unit / label, or a duplication node of an imported tree. Imports are driven by a mapping
(JSON); no importer is written per historical table. Nothing is inferred here: no mechanism, no dating, no selection label.

Rules enforced in code (each has POS- / NEG- tests):
 R1 physical organisation is independent of duplication history: a physical record never targets a duplication node, and a
    mechanism measure is refused when its dimension is physical_organization or its basis is proximity.
 R2 duplication history needs a phylogenetic basis (gene_tree / reconciliation / hog_hierarchy) or a declared complementary
    basis; copy_number, annotation_presence and proximity are refused. Duplication nodes are created only by import_dup_nodes()
    from tree id + node id; their position relative to the Gar-Mac split is imported, never derived.
 R3 sequence divergence is stored as measured; measure names or values that are interpretations (selection, functional
    divergence) are refused.
 R4 population variation is attached at the resolution the data support: a copy-level record must declare that the copy is
    distinguishable; if it is not, the record goes to the declared aggregate target and says so.
 R5 identifiers are reconciled through aliases, coordinates and membership, never through a cluster / HOG id alone; unmatched,
    ambiguous and one-to-many cases and targets in an excluded interval go to the ledger 'evidence_reconcile' and are not attached.
 R6 two sources that disagree are both kept (conflict_group); every record is PROVISIONAL and carries the catalogue digest.
"""
import hashlib, json, os, re
from .model import norm_id, read_tsv
from .layers import copy_index, copies_overlapping
from . import views as _views

DIMENSIONS = ("physical_organization", "duplication_history", "sequence_divergence", "population_variation")
RESOLUTIONS = ("copy", "pair", "locus", "HOG", "aggregate")
TARGET_TYPES = ("copy", "pair", "locus", "physical_locus", "hog", "orthogroup", "family_unit", "label", "dup_node")
POSITIONS = ("before_split", "within_Gar_lineage", "within_Mac_lineage", "unresolved", "not_applicable")
PHYLO_BASES = ("gene_tree", "reconciliation", "hog_hierarchy")
# proposals (one block; none approved)
EVIDENCE_SETTINGS = {
    "complementary_history_bases": ["microsynteny", "sequence_copy_validation"],       # spec section 2: complementary evidence
    "refused_history_bases": ["copy_number", "annotation_presence", "proximity", ""],
    "mechanism_pattern": r"mech",                                                       # measure name / column that states a mechanism
    "interpretive_pattern": r"selection|selected|neofunction|subfunction|functional.?diverg|adaptive",
    # allowed measures per dimension (PROPOSAL; review 2026-11-29, EVOL.WL0506.I006): a measure whose name matches no pattern of its
    # dimension is refused with a ledger row. The lists name MEASUREMENTS; a duplication mode or mechanism is in none of them.
    "allowed_measures": {
        "physical_organization": r"dist|interven|same_chrom|rank|orient|strand|cluster|locus|partner|neighbou?rhood|organi[sz]ation|outcome|position|span|length|count|genes",
        "duplication_history": r"event|duplication|leaves|node|support|root|speciation|loss",
        "sequence_divergence": r"identity|coverage|dn|ds|ks|ka|jaccard|containment|dist|diverg|omega",
        "population_variation": r"snp|het|pi|theta|fst|dxy|cnv|depth|marker|indel|sv|freq|tajima|variant"},
    # category VALUES that state a duplication mode / mechanism / event class (compared in lower case). Such a value is refused in
    # every dimension unless the record is duplication history with a phylogenetic basis (PROPOSAL vocabulary; D1 `mode`, WL06 POS_CLASS).
    # Words that also describe a present-day arrangement (tandem, proximal, dispersed) are NOT in the list: alone they are positional
    # labels; but ONE value of this list anywhere in a column marks the whole column as a duplication-mode classification, refused entirely.
    "mechanism_vocabulary": ["wgd", "ohnolog", "ohnologue", "transposed", "segmental", "retrotransposed", "retrocopy", "trd", "dsd", "unequal_crossing_over", "gene_conversion"],
    "mode_column_pattern": r"(^|_)mode$|mech",                                          # SOURCE column names that hold a duplication mode / mechanism (D1 mode, sub_mode): refused under any measure name
    "refused_reliability": ["do_not_promote"],                                           # L11 inventory column `reliability`
    "default_resolution": {"copy": "copy", "pair": "pair", "locus": "locus", "physical_locus": "locus", "hog": "HOG", "orthogroup": "HOG",
                           "family_unit": "aggregate", "label": "aggregate", "dup_node": "HOG"},
}


def catalogue_digest(graph):
    h = hashlib.sha256()
    for c in graph.nodes_of("copy"):
        a = graph.nodes[c]; h.update(json.dumps([c, a["hap"], a["chrom"], a["start"], a["end"], a["strand"], a["excluded"]]).encode())
    return h.hexdigest()


def _f(row, spec, default=""):
    """field spec: 'column' | {"const": v} | {"col": c, "regex": r, "group": name or number, "strip_prefix": p, "values": {from: to}}"""
    if spec is None:
        return default
    if isinstance(spec, str):
        return (row.get(spec) or "").strip()
    if "const" in spec:
        return spec["const"]
    v = (row.get(spec["col"]) or "").strip()
    if spec.get("regex"):
        m = re.search(spec["regex"], v); v = m.group(spec.get("group", 1)) if m else ""
    if spec.get("strip_prefix") and v.startswith(spec["strip_prefix"]):
        v = v[len(spec["strip_prefix"]):]
    if spec.get("values"):
        v = spec["values"].get(v, v)
    return v


def _derive(rows, spec, base):
    """spec["derive"] = [{"new": column, "col": source column, "map": {"file", "from", "to"}}]: add a column through a bridge
    table (e.g. OrthoFinder sequence id -> gene id). An id missing from the bridge gives an empty cell (-> ledger: unmatched)."""
    for d in spec.get("derive", []):
        p = d["map"]["file"] if os.path.isabs(d["map"]["file"]) else os.path.join(base, d["map"]["file"])
        m = {r[d["map"]["from"]]: r[d["map"]["to"]] for r in read_tsv(p)}
        for r in rows:
            r[d["new"]] = m.get((r.get(d["col"]) or "").strip(), "")
    return rows


def _led(graph, spec, row_key, target, reason, detail=""):
    graph.ledger("evidence_reconcile").append(dict(source_lane=spec.get("source_lane", ""), file=os.path.basename(spec.get("file", "")), row=str(row_key),
                                                   target_type=str(target), reason=reason, detail=str(detail)))


# ---------------------------------------------------------------------------------------------- identifier reconciliation
def reconcile_copy(graph, row, t, idx=None):
    """historical gene / transcript / prior id and / or coordinates -> one final copy id. Returns (copy id or None, reason)."""
    hap = _f(row, t.get("hap")); gid = _f(row, t.get("id")); found = None
    if gid:
        haps = [hap] if hap else sorted({graph.nodes[c]["hap"] for c in graph.nodes_of("copy")})
        hits = sorted({c for c in (graph.resolve(h, gid) for h in haps) if c})
        if len(hits) > 1:
            return None, f"ambiguous: id {gid} exists in {len(hits)} haplotypes and no haplotype is given"
        found = hits[0] if hits else None
    chrom, s, e = _f(row, t.get("chrom")), _f(row, t.get("start")), _f(row, t.get("end"))
    if chrom and s and e:
        s, e = int(float(s)), int(float(e)); theta = graph.settings["merge_min_reciprocal_overlap"]; idx = idx or copy_index(graph)
        haps = [hap] if hap else sorted({h for (h, c) in idx if c == chrom})
        ov = []
        for h in haps:
            for cs, ce, c in copies_overlapping(idx, h, chrom, s, e):
                o = min(e, ce) - max(s, cs) + 1
                if min(o / (e - s + 1), o / (ce - cs + 1)) >= theta:
                    ov.append(c)
        if found:
            if found not in ov:
                return None, f"id and coordinates disagree: {gid} is {found}, interval hits {ov or 'no copy'}"
        elif len(ov) == 1:
            found = ov[0]
        elif len(ov) > 1:
            return None, f"one-to-many: interval overlaps {len(ov)} copies ({';'.join(ov)})"
    if not found:
        return None, "unmatched: no copy for this id / interval"
    if graph.nodes[found]["excluded"]:
        return None, f"target in excluded assembly interval ({';'.join(graph.nodes[found]['exclusion_names'])}): {found}"
    return found, ""


def _members(graph, row, m, default_hap):
    """member gene ids of a historical group -> copies (membership route)"""
    out, bad = [], []
    for x in re.split(m.get("sep", r"[;,]\s*"), _f(row, m)):
        if not x.strip():
            continue
        c, why = reconcile_copy(graph, {"_id": x.strip(), "_hap": _f(row, m.get("hap"), default_hap)}, {"id": "_id", "hap": "_hap"})
        (out if c else bad).append(c or f"{x.strip()}: {why}")
    return out, bad


def _in_excluded(graph, chrom, s, e):
    return [n for c, a, b, n in graph.meta.get("exclusion_intervals", []) if c == chrom and b >= s and a <= e]


def reconcile_target(graph, row, t, idx=None):
    """-> (list of target node ids (2 for a pair, else 1) or None, reason). Never matches a locus / cluster / HOG on its id alone."""
    tt = t["type"]
    if tt == "copy":
        c, why = reconcile_copy(graph, row, t, idx); return ([c] if c else None), why
    if tt == "pair":
        out = []
        for side in ("a", "b"):
            sub = dict(t[side]); sub.setdefault("hap", t.get("hap"))
            c, why = reconcile_copy(graph, row, sub, idx)
            if not c:
                return None, f"side {side}: {why}"
            out.append(c)
        if out[0] == out[1]:
            return None, "both ids of the pair resolve to the same physical copy"
        return sorted(out), ""
    if tt in ("locus", "physical_locus"):
        vid = graph.meta.get("view_names", {}).get(t.get("view"), t.get("view")); hap = _f(row, t.get("hap"))
        pool = [n for n in graph.nodes_of(tt) if graph.nodes[n]["view"] == vid]
        chrom, s, e = _f(row, t.get("chrom")), _f(row, t.get("start")), _f(row, t.get("end")); hits = None
        if chrom and s and e:
            s, e = int(float(s)), int(float(e)); ex = _in_excluded(graph, chrom, s, e)
            hits = [n for n in pool if (lambda a: a["chrom"] == chrom and (not hap or a["hap"] == hap) and a["end"] >= s and a["start"] <= e)(graph.nodes[n])]
            grp = _f(row, t.get("group"))
            if grp and tt == "locus":
                hits = [n for n in hits if _views.raw_id(graph, graph.nodes[n]["group"]) == grp]
            if not hits and ex:
                return None, f"target in excluded assembly interval ({';'.join(ex)})"
        if t.get("members") and _f(row, t["members"]):
            cps, bad = _members(graph, row, t["members"], hap)
            if bad:
                return None, "membership: " + " | ".join(bad[:3])
            ls = set()
            for c in cps:
                for l in graph.targets(c, "in_locus", role="member"):
                    if graph.nodes[l]["view"] == vid:
                        ls.update([l] if tt == "locus" else graph.targets(l, "locus_in_physical_locus"))
            hits = sorted(ls if hits is None else ls & set(hits))
        if hits is None:
            return None, "a cluster / locus id alone is not accepted: give coordinates or member genes"
        if len(hits) != 1:
            return None, ("unmatched: no locus of the view at this interval / membership" if not hits else f"one-to-many: {len(hits)} loci ({';'.join(hits)})")
        return hits, ""
    if tt in ("hog", "orthogroup"):
        key = t.get("scheme") if tt == "hog" else t.get("run"); et = "in_hog" if tt == "hog" else "in_orthogroup"
        gid = _f(row, t.get("id")); node = f"{'HG' if tt == 'hog' else 'OG'}|{key}|{gid}" if gid else None
        if t.get("members") and _f(row, t["members"]):
            cps, bad = _members(graph, row, t["members"], _f(row, t.get("hap")))
            if bad:
                return None, "membership: " + " | ".join(bad[:3])
            gs = sorted({e["dst"] for c in cps for e in graph.edges_of(et, src=c) if e["evkey"] == key})
            if len(gs) != 1:
                return None, ("unmatched: the member genes carry no group of this scheme" if not gs else f"one-to-many: member genes lie in {len(gs)} groups ({';'.join(gs)})")
            if node and node != gs[0]:
                return None, f"id names another group than the members: id {node}, members {gs[0]}"
            return gs, ""
        if node and t.get("expect_members"):       # same run asserted by the mapping, checked through member counts per haplotype
            if node not in graph.nodes:
                return None, f"unmatched: no group {node}"
            cnt = {}
            for c in graph.sources(node, et):
                if not graph.nodes[c]["excluded"]:
                    cnt[graph.nodes[c]["hap"]] = cnt.get(graph.nodes[c]["hap"], 0) + 1
            exp = {h: int(float(_f(row, col) or 0)) for h, col in t["expect_members"].items()}
            if any(cnt.get(h, 0) != n for h, n in exp.items()):
                return None, f"id found but membership differs: source {exp}, catalogue {dict(sorted(cnt.items()))}"
            return [node], ""
        return None, "a HOG / orthogroup id alone is not accepted: give member genes, or expect_members for the same run"
    if tt in ("family_unit", "label"):
        node = ("FU|" if tt == "family_unit" else "LB|") + _f(row, t.get("id"))
        return ([node], "") if node in graph.nodes else (None, f"unmatched: no {tt} {node}")
    if tt == "dup_node":
        node = f"DN|{_f(row, t.get('tree'))}|{_f(row, t.get('node'))}"
        return ([node], "") if node in graph.nodes else (None, f"unmatched: duplication node {node} was not imported")
    raise ValueError(f"unknown target type {tt}")


# ---------------------------------------------------------------------------------------------- duplication nodes
def import_dup_nodes(graph, spec, base="."):
    """Typed nodes for duplication nodes of an imported tree. spec: file, source_lane, method_label, basis (must be phylogenetic),
    tree, node (field specs), position (field spec) + position_map {source value: one of POSITIONS}, support, where,
    keep (columns kept verbatim as attributes), members (optional member genes below the node -> copy_under_dup_node edges)."""
    if spec.get("basis") not in PHYLO_BASES:
        _led(graph, spec, "*", "dup_node", "spec refused: a duplication node needs a phylogenetic basis", spec.get("basis", "")); return 0
    path = spec["file"] if os.path.isabs(spec["file"]) else os.path.join(base, spec["file"]); n = 0
    for i, r in enumerate(read_tsv(path)):
        if any(r.get(k) != v for k, v in spec.get("where", {}).items()):
            continue
        tree, node = _f(r, spec["tree"]), _f(r, spec["node"])
        if not tree or not node:
            _led(graph, spec, i + 1, "dup_node", "unmatched: tree id or node id missing"); continue
        given = _f(r, spec.get("position")); pos = spec.get("position_map", {}).get(given, given)
        if pos not in POSITIONS:
            _led(graph, spec, i + 1, "dup_node", "position not in the vocabulary: stored as unresolved", given); pos = "unresolved"
        nid = f"DN|{tree}|{node}"
        if nid in graph.nodes:
            _led(graph, spec, i + 1, "dup_node", "duplicate tree node in the source: first row kept", nid); continue
        graph.add_node(nid, "dup_node", tree_id=tree, node_id=node, position=pos, position_as_given=given, support=_f(r, spec.get("support")),
                       basis=spec["basis"], source_lane=spec.get("source_lane", ""), source_file=os.path.basename(path), method_label=spec.get("method_label", ""),
                       src_attrs={k: r.get(k, "") for k in spec.get("keep", [])}, status="PROVISIONAL", catalogue_digest=catalogue_digest(graph))
        n += 1
        if spec.get("members"):
            cps, bad = _members(graph, r, spec["members"], _f(r, spec.get("hap")))
            for c in cps:
                graph.add_edge("copy_under_dup_node", c, nid, evidence_source=spec.get("source_lane", ""), method_version=spec.get("method_label", ""))
            for b in bad:
                _led(graph, spec, i + 1, "dup_node member", b)
    return n


# ---------------------------------------------------------------------------------------------- generic import
def validate_spec(spec):
    """-> (fatal error or '', {measure name: refusal reason}) for the rules R1-R4"""
    S = EVIDENCE_SETTINGS; dim = spec.get("dimension"); tt = spec.get("target", {}).get("type"); refused = {}
    if dim not in DIMENSIONS:
        return f"dimension must be one of {DIMENSIONS}", refused
    if tt not in TARGET_TYPES:
        return f"target type must be one of {TARGET_TYPES}", refused
    basis = spec.get("basis", "")
    if dim == "physical_organization" and tt == "dup_node":
        return "R1: a physical-organisation record cannot be attached to a duplication node", refused
    if dim == "duplication_history" and basis not in PHYLO_BASES + tuple(S["complementary_history_bases"]):
        return f"R2: duplication history needs a phylogenetic or declared complementary basis, not '{basis}'", refused
    if dim == "population_variation" and tt == "copy" and "distinguishable" not in spec:
        return "R4: a copy-level population record must declare 'distinguishable' (column or constant)", refused
    if spec.get("reliability") in S["refused_reliability"]:
        return f"inventory reliability '{spec['reliability']}': {spec.get('reliability_reason', 'no reason given')} (kept in the archive, not promoted into the network)", refused
    for m in spec.get("measures", []):
        name = m.get("name") or m["column"]
        if not re.search(S["allowed_measures"][dim], name, re.I):
            refused[name] = f"measure not in the allowed list of the dimension {dim} (EVIDENCE_SETTINGS.allowed_measures)"
        if re.search(S["mode_column_pattern"], m["column"], re.I) and not (dim == "duplication_history" and basis in PHYLO_BASES):
            refused[name] = f"R1: source column '{m['column']}' holds a duplication mode / mechanism class; it is not a measurement of {dim}, under any measure name"
        if re.search(S["mechanism_pattern"], name + " " + m["column"], re.I) or m.get("kind") == "mechanism":
            if dim != "duplication_history" or basis in S["refused_history_bases"] or basis not in PHYLO_BASES:
                refused[name] = "R1: a mechanism is not a physical measurement and is never set from proximity"
        if dim == "sequence_divergence" and re.search(S["interpretive_pattern"], name + " " + m["column"], re.I):
            refused[name] = "R3: an interpretation (selection / functional label) is not a sequence measurement"
    return "", refused


def import_evidence(graph, spec, base="."):
    """Import one table through a mapping. Returns counts {attached, not_estimable, ledger, refused_measures}.
    spec keys: file, source_lane, method_label, dimension, basis, target {...}, measures [{column, name, units, type number|category,
    na [...], uncertainty_column, conflict_tolerance}], resolution, distinguishable, aggregate_to {type, view | scheme | run},
    eligible {col, true_values} | bool, uncertainty (text), where {column: value}, row_key (field spec)."""
    S = EVIDENCE_SETTINGS; fatal, refused = validate_spec(spec); n = dict(attached=0, not_estimable=0, ledger=0, refused_measures=len(refused))
    if fatal:
        _led(graph, spec, "*", spec.get("target", {}).get("type", ""), "spec refused: " + fatal); n["ledger"] += 1; return n
    for name, why in sorted(refused.items()):
        _led(graph, spec, "*", name, "measure refused: " + why); n["ledger"] += 1
    path = spec["file"] if os.path.isabs(spec["file"]) else os.path.join(base, spec["file"])
    t = spec["target"]; dim = spec["dimension"]; idx = copy_index(graph); dig = catalogue_digest(graph); seen = {}
    res_default = spec.get("resolution") or S["default_resolution"][t["type"]]
    if res_default not in RESOLUTIONS:
        raise ValueError(f"resolution must be one of {RESOLUTIONS}")
    caveat = []                                 # L11 inventory columns carried by the spec (spec_from_inventory)
    if spec.get("reliability") and spec["reliability"] != "reusable":
        caveat.append(f"inventory reliability {spec['reliability']}: {spec.get('reliability_reason', '')}".strip())
    if str(spec.get("affected_by_assembly_duplicates", "")).lower().startswith(("yes", "cannot tell")):
        caveat.append("assembly duplicates: " + spec["affected_by_assembly_duplicates"])
    if caveat:
        _led(graph, spec, "*", t["type"], "flag: records of this table carry an inventory caveat", " | ".join(caveat)); n["ledger"] += 1
    table = _derive(read_tsv(path), spec, base)
    if not (dim == "duplication_history" and spec.get("basis", "") in PHYLO_BASES):       # value check: a mode vocabulary anywhere in a category column refuses the column
        for m in spec.get("measures", []):
            name = m.get("name") or m["column"]
            if name not in refused and m.get("type", "number") != "number":
                hit = sorted({(r.get(m["column"]) or "").strip() for r in table if (r.get(m["column"]) or "").strip().lower() in S["mechanism_vocabulary"]})
                if hit:
                    refused[name] = f"R1: the values of column '{m['column']}' are a duplication-mode / mechanism vocabulary ({', '.join(hit[:4])}), not a measurement of {dim}"
                    _led(graph, spec, "*", name, "measure refused: " + refused[name]); n["ledger"] += 1; n["refused_measures"] += 1
    for i, r in enumerate(table):
        if any(r.get(k) != v for k, v in spec.get("where", {}).items()):
            continue
        key = _f(r, spec.get("row_key")) or str(i + 1)
        targets, why = reconcile_target(graph, r, t, idx)
        if not targets:
            _led(graph, spec, key, t["type"], why); n["ledger"] += 1; continue
        res, ttype, note, moved = res_default, t["type"], "", ""
        if dim == "population_variation" and t["type"] == "copy":
            d = spec["distinguishable"]; ok = d if isinstance(d, bool) else (_f(r, d) in d.get("true_values", ["True", "true", "1", "yes"]))
            if not ok:                                   # R4: report at the aggregate resolution the data support
                agg = spec.get("aggregate_to")
                if not agg:
                    _led(graph, spec, key, "copy", "copy not distinguishable and no aggregate_to declared: not attached", targets[0]); n["ledger"] += 1; continue
                up = _aggregate(graph, targets[0], agg)
                if len(up) != 1:
                    _led(graph, spec, key, agg["type"], f"copy not distinguishable; aggregate target {'missing' if not up else 'one-to-many'}", targets[0]); n["ledger"] += 1; continue
                moved, targets, ttype, res = targets[0], up, agg["type"], "aggregate"
                note = f"copies not distinguishable in the source: reported at {agg['type']} level, not at copy {moved}"
        el = spec.get("eligible", True)
        elig = el if isinstance(el, bool) else (_f(r, el) in el.get("true_values", ["True", "true", "1", "yes"]))
        for m in spec.get("measures", []):
            name = m.get("name") or m["column"]
            if name in refused:
                continue
            raw = (r.get(m["column"]) or "").strip(); state, val = "measured", raw
            if raw in m.get("na", ["", "NA", "NaN", "nan", "na", "None"]):
                state, val = "not_estimable", None
            elif m.get("type", "number") == "number":
                try:
                    val = float(raw)
                except ValueError:
                    _led(graph, spec, key, name, "value is not a number", raw); n["ledger"] += 1; continue
            elif dim == "sequence_divergence" and re.search(S["interpretive_pattern"], raw, re.I):
                _led(graph, spec, key, name, "value refused: R3 interpretation, not a measurement", raw); n["ledger"] += 1; continue

            rid = "MS|" + hashlib.sha1(json.dumps([spec.get("source_lane", ""), os.path.basename(path), key, dim, name, targets]).encode()).hexdigest()[:16]
            seen[rid] = seen.get(rid, 0) + 1
            if seen[rid] > 1 or rid in graph.nodes:
                k = 2
                while f"{rid}#{k}" in graph.nodes:
                    k += 1
                rid = f"{rid}#{k}"
            graph.add_node(rid, "measure", dimension=dim, measure=name, value=val, value_type=m.get("type", "number"), units=m.get("units", ""), state=state,
                           resolution=res, target_type=ttype, targets=list(targets), source_lane=spec.get("source_lane", ""), source_file=os.path.basename(path),
                           source_row=key, method_label=spec.get("method_label", ""), basis=spec.get("basis", ""),
                           uncertainty="; ".join(x for x in [(r.get(m["uncertainty_column"], "") if m.get("uncertainty_column") else spec.get("uncertainty", ""))] + caveat if x),
                           inventory_reliability=spec.get("reliability", ""),
                           eligible=bool(elig), conflict_tolerance=m.get("conflict_tolerance"), conflict_group="", conflicts_with=[],
                           reassigned_from=moved, note=note, status="PROVISIONAL", catalogue_digest=dig,
                           declared_distinguishable=(dim == "population_variation" and t["type"] == "copy" and not moved))
            for j, tg in enumerate(targets):
                graph.add_edge("measure_on", rid, tg, evkey="ab"[j] if ttype == "pair" else "", evidence_source=spec.get("source_lane", ""),
                               method_version=spec.get("method_label", ""), metric=name, value="" if val is None else val, units=m.get("units", ""), eligible=bool(elig))
            n["attached" if state == "measured" else "not_estimable"] += 1
    graph.meta.setdefault("evidence_imports", []).append(dict(source_lane=spec.get("source_lane", ""), file=os.path.basename(path), dimension=dim,
                                                              target=t["type"], counts=n, catalogue_digest=dig, catalogue_status=graph.meta.get("status", "PROVISIONAL")))
    graph.ledger("evidence_reconcile").sort(key=lambda x: json.dumps(x, sort_keys=True))
    mark_conflicts(graph)
    return n


def _aggregate(graph, copy, agg):
    if agg["type"] in ("locus", "physical_locus"):
        vid = graph.meta.get("view_names", {}).get(agg.get("view"), agg.get("view"))
        ls = [l for l in graph.targets(copy, "in_locus", role="member") if graph.nodes[l]["view"] == vid]
        return sorted(set(ls if agg["type"] == "locus" else [p for l in ls for p in graph.targets(l, "locus_in_physical_locus")]))
    if agg["type"] == "hog":
        return sorted({e["dst"] for e in graph.edges_of("in_hog", src=copy) if e["evkey"] == agg["scheme"] and e["assignment"] == "primary"})
    if agg["type"] == "orthogroup":
        return sorted({e["dst"] for e in graph.edges_of("in_orthogroup", src=copy) if e["evkey"] == agg["run"]})
    if agg["type"] == "family_unit":
        return sorted({u for e in graph.edges_of("member_of_label", src=copy) if e["eligible"] for u in graph.targets(e["dst"], "label_in_unit")})
    raise ValueError(f"aggregate_to type {agg['type']} not supported")


def import_mapping(graph, mapping, base="."):
    """mapping = {"trees": [...], "dup_nodes": [...], "dup_node_links": [...], "scheme_tree_checks": [...], "evidence": [...]}
    (dict or path to a JSON file). Order: trees, duplication nodes, their links through tree leaves, scheme checks, evidence."""
    if isinstance(mapping, str):
        base = os.path.dirname(os.path.abspath(mapping))
        with open(mapping, encoding="utf-8") as f:
            mapping = json.load(f)
    out = []
    from . import trees as _trees
    for s in mapping.get("trees", []):
        _trees.import_tree(graph, s, base); out.append((s.get("source_lane", ""), os.path.basename(s["file"]), "tree", graph.nodes["TR|" + s["tree_id"]]["n_leaves"]))
    for s in mapping.get("dup_nodes", []):
        out.append((s.get("source_lane", ""), os.path.basename(s["file"]), "dup_nodes", import_dup_nodes(graph, s, base)))
    for s in mapping.get("dup_node_links", []):
        out.append(("", s["tree"], "dup_node_links", _trees.link_dup_nodes_to_tree(graph, s)))
    for s in mapping.get("scheme_tree_checks", []):
        rows = _trees.scheme_tree_agreement(graph, s["scheme"], s["tree"], anchor=s.get("anchor", True))
        graph.ledgers[f"scheme_vs_tree_{s['scheme']}__{s['tree']}".replace(":", "_")] = rows
        out.append(("", s["tree"], "scheme_tree_check " + s["scheme"], {str(k): sum(1 for r in rows if r["one_branch_side"] is k or r["one_branch_side"] == k) for k in (True, False, "not_testable")}))
    for s in mapping.get("evidence", []):
        out.append((s.get("source_lane", ""), os.path.basename(s["file"]), s.get("dimension", ""), import_evidence(graph, s, base)))
    return out


def mark_conflicts(graph):
    """Records on the same target, dimension and measure that disagree are ALL kept and share a conflict_group. Categories conflict
    when they differ; numbers only when both records carry a conflict_tolerance (absolute) and differ by more than it."""
    by = {}
    for m in graph.nodes_of("measure"):
        a = graph.nodes[m]; a["conflict_group"], a["conflicts_with"] = "", []
        if a["state"] == "measured":
            by.setdefault((tuple(a["targets"]), a["dimension"], a["measure"]), []).append(m)
    n = 0
    for key, ms in sorted(by.items()):
        clash = set()
        for i, x in enumerate(ms):
            for y in ms[i + 1:]:
                a, b = graph.nodes[x], graph.nodes[y]
                if a["value_type"] == "number" and b["value_type"] == "number":
                    tol = [t for t in (a["conflict_tolerance"], b["conflict_tolerance"]) if t is not None]
                    bad = len(tol) == 2 and abs(a["value"] - b["value"]) > max(tol)
                else:
                    bad = str(a["value"]) != str(b["value"])
                if bad:
                    clash.update((x, y))
        if clash:
            cg = "CF|" + hashlib.sha1(json.dumps([list(key[0]), key[1], key[2]]).encode()).hexdigest()[:12]; n += 1
            for x in clash:
                graph.nodes[x]["conflict_group"] = cg; graph.nodes[x]["conflicts_with"] = sorted(clash - {x})
    return n


# ---------------------------------------------------------------------------------------------- retrieval and summaries
REC_COLS = ["record_id", "dimension", "measure", "value", "units", "state", "resolution", "target_type", "targets", "source_lane", "source_file",
            "source_row", "method_label", "basis", "uncertainty", "eligible", "conflict_group", "conflicts_with", "reassigned_from", "note",
            "status", "catalogue_digest"]


def _rec(graph, m):
    a = graph.nodes[m]; return dict(record_id=m, **{k: a[k] for k in REC_COLS[1:]})


def evidence_of(graph, target, other=None, dimension=None, measure=None, include_ineligible=True):
    """records attached to a node (copy, locus, physical locus, HOG, orthogroup, family unit, label, duplication node), or to
    the pair (target, other)."""
    out = []
    for e in graph.edges_of("measure_on", dst=target):
        a = graph.nodes[e["src"]]
        if (other is None and a["target_type"] == "pair") or (other is not None and sorted(a["targets"]) != sorted((target, other))):
            continue
        if (dimension and a["dimension"] != dimension) or (measure and a["measure"] != measure) or (not include_ineligible and not a["eligible"]):
            continue
        out.append(_rec(graph, e["src"]))
    return sorted(out, key=lambda r: (r["dimension"], r["measure"], r["source_lane"], r["record_id"]))


def records_table(graph):
    return sorted((_rec(graph, m) for m in graph.nodes_of("measure")), key=lambda r: (r["dimension"], r["measure"], r["targets"], r["record_id"]))


def evidence_counts(graph):
    """{(dimension, resolution, state): number of records}"""
    out = {}
    for m in graph.nodes_of("measure"):
        a = graph.nodes[m]; k = (a["dimension"], a["resolution"], a["state"]); out[k] = out.get(k, 0) + 1
    return dict(sorted(out.items()))


def _cell(recs):
    if not recs:
        return "not_measured"
    return " | ".join("not_estimable" if r["state"] != "measured" else str(r["value"]) for r in recs)


def evidence_view_table(graph, view_id, level="copy", measures=None):
    """One row per target of a view (level = copy | locus | physical_locus | group) and one column per (dimension, measure).
    A cell is the value(s), 'not_estimable' (the source tried and gave none) or 'not_measured' (no record): never an empty 0."""
    tab = _views.view_table(graph, view_id, roles=("member",)); keyf = {"copy": "copy_id", "locus": "R4_locus", "physical_locus": "R4_physical_locus", "group": "group_node"}[level]
    targets = []
    for r in tab:
        if r[keyf] not in [t[0] for t in targets]:
            targets.append((r[keyf], r["group"], r["hap"]))
    cols = measures or sorted({(graph.nodes[m]["dimension"], graph.nodes[m]["measure"]) for m in graph.nodes_of("measure")})
    rows = []
    for tg, grp, hap in targets:
        row = dict(view=view_id, level=level, target=tg, group=grp, hap=hap if level != "group" else "")
        conf = set()
        for d, me in cols:
            recs = evidence_of(graph, tg, dimension=d, measure=me) if tg in graph.nodes else []
            row[f"{d}:{me}"] = _cell(recs); conf.update(r["conflict_group"] for r in recs if r["conflict_group"])
        row["conflict_groups"] = sorted(conf); rows.append(row)
    return rows


def summarize(graph, view_id, dimension, measure, level="copy"):
    """Per family group of the view: targets, measured, zero, not_estimable, not_measured, in conflict, median of measured numbers.
    'not measured' and zero are different columns."""
    out = {}
    for r in evidence_view_table(graph, view_id, level, [(dimension, measure)]):
        s = out.setdefault(r["group"], dict(view=view_id, level=level, group=r["group"], dimension=dimension, measure=measure, targets=0, measured=0,
                                            zero=0, not_estimable=0, not_measured=0, in_conflict=0, _v=[]))
        s["targets"] += 1; recs = evidence_of(graph, r["target"], dimension=dimension, measure=measure) if r["target"] in graph.nodes else []
        ok = [x for x in recs if x["state"] == "measured"]
        if not recs:
            s["not_measured"] += 1
        elif not ok:
            s["not_estimable"] += 1
        else:
            s["measured"] += 1; nums = [x["value"] for x in ok if isinstance(x["value"], (int, float))]
            s["zero"] += bool(nums) and all(v == 0 for v in nums); s["_v"] += nums; s["in_conflict"] += any(x["conflict_group"] for x in ok)
    rows = []
    for g in sorted(out):
        s = out[g]; v = sorted(s.pop("_v")); s["median_measured"] = "" if not v else (v[len(v) // 2] if len(v) % 2 else (v[len(v) // 2 - 1] + v[len(v) // 2]) / 2)
        rows.append(s)
    return rows


def spec_from_inventory(row):
    """Draft import entry from one row of an evidence inventory (L11). Accepted columns (first present wins):
    file | path | source_file; worklane | lane; dimension; target_type | resolution; hap_column | haplotype_from (a column, or the constant
    Gar / Mac, or none); id_column | key_columns | columns (first = id, or two ids separated by ; or , for a pair);
    chrom_column, start_column, end_column; measure_columns (name[:units[:number|category]] separated by ';'); method | method_label;
    basis; distinguishable_column. The draft must be reviewed: nothing is guessed beyond these columns."""
    g = lambda *ks: next((row[k].strip() for k in ks if row.get(k, "").strip()), "")
    tt = {"gene": "copy", "copy": "copy", "pair": "pair", "locus": "locus", "hog": "hog", "og": "orthogroup", "orthogroup": "orthogroup"}.get(g("target_type", "resolution").lower(), g("target_type", "resolution").lower())
    keys = [k.strip() for k in re.split(r"[;,]", g("id_column", "key_columns", "columns")) if k.strip()]
    hap = g("hap_column", "haplotype_from"); hap = None if hap in ("", "none") else ({"const": hap} if hap in ("Gar", "Mac") else hap)
    if not tt:
        tt = "pair" if len(keys) >= 2 else "copy"
    side = lambda k: {kk: v for kk, v in (("id", k), ("chrom", g("chrom_column")), ("start", g("start_column")), ("end", g("end_column"))) if v}
    target = {"type": tt, "hap": hap}
    if tt == "pair" and len(keys) >= 2:
        target.update(a={"id": keys[0]}, b={"id": keys[1]})
    else:
        target.update(side(keys[0] if keys else ""))
    ms = []
    for x in g("measure_columns").split(";"):
        p = [y.strip() for y in x.split(":")]
        if p[0]:
            ms.append({"column": p[0], "name": p[0], "units": p[1] if len(p) > 1 else "", "type": p[2] if len(p) > 2 else "number"})
    spec = {"file": g("file", "path", "source_file"), "source_lane": g("worklane", "lane"), "method_label": g("method", "method_label"), "dimension": g("dimension"),
            "basis": g("basis"), "target": {k: v for k, v in target.items() if v}, "measures": ms}
    if g("distinguishable_column"):
        spec["distinguishable"] = {"col": g("distinguishable_column")}
    for k in ("reliability", "reliability_reason", "affected_by_assembly_duplicates"):       # read, never dropped: do_not_promote rows are refused at import
        if g(k):
            spec[k] = g(k)
    return spec


def check_evidence(graph):
    """invariants of the evidence layer, same row format as invariants.check()"""
    N = graph.nodes; out = []; dig = catalogue_digest(graph)

    def add(name, what, bad):
        bad = sorted(str(b) for b in bad); out.append(dict(name=name, ok=not bad, n_violations=len(bad), examples=bad[:5], what=what))
    ms = graph.nodes_of("measure"); on = {}
    for e in graph.edges_of("measure_on"):
        on.setdefault(e["src"], []).append(e["dst"])
    add("E01_record_fields", "every record has a registered dimension, resolution, state and a source", [m for m in ms if N[m]["dimension"] not in DIMENSIONS
        or N[m]["resolution"] not in RESOLUTIONS or N[m]["state"] not in ("measured", "not_estimable") or not N[m]["source_file"]])
    add("E02_record_attached", "every record is attached to its targets (two copies for a pair, else one node)",
        [m for m in ms if sorted(on.get(m, [])) != sorted(N[m]["targets"]) or len(N[m]["targets"]) != (2 if N[m]["target_type"] == "pair" else 1)])
    add("E03_no_record_on_excluded_copy", "no record is attached to a copy in an excluded assembly interval",
        [m for m in ms for t in on.get(m, []) if t in N and N[t].get("excluded")])
    add("E04_physical_independent_of_history", "no physical-organisation record sits on a duplication node; no mechanism measure in the physical dimension",
        [m for m in ms if N[m]["dimension"] == "physical_organization" and (N[m]["target_type"] == "dup_node" or re.search(EVIDENCE_SETTINGS["mechanism_pattern"], N[m]["measure"], re.I))])
    add("E05_history_has_basis", "every duplication-history record and duplication node has a phylogenetic or declared complementary basis",
        [m for m in ms if N[m]["dimension"] == "duplication_history" and N[m]["basis"] not in PHYLO_BASES + tuple(EVIDENCE_SETTINGS["complementary_history_bases"])]
        + [d for d in graph.nodes_of("dup_node") if N[d]["basis"] not in PHYLO_BASES or N[d]["position"] not in POSITIONS or not N[d]["tree_id"] or not N[d]["node_id"]])
    add("E06_divergence_as_measured", "no sequence-divergence record carries a selection / functional label",
        [m for m in ms if N[m]["dimension"] == "sequence_divergence" and re.search(EVIDENCE_SETTINGS["interpretive_pattern"], f"{N[m]['measure']} {N[m]['value']}", re.I)])
    add("E07_population_resolution", "a copy-level population record is declared distinguishable; a reassigned record is at aggregate resolution",
        [m for m in ms if N[m]["dimension"] == "population_variation" and ((N[m]["target_type"] == "copy" and not N[m]["declared_distinguishable"])
                                                                          or (N[m]["reassigned_from"] and N[m]["resolution"] != "aggregate"))])
    add("E08_provisional_and_current", "every record and duplication node is PROVISIONAL and carries the digest of the current copy catalogue",
        [m for m in ms + graph.nodes_of("dup_node") if N[m]["status"] != "PROVISIONAL" or N[m]["catalogue_digest"] != dig])
    add("E09_conflicts_symmetric", "records of a conflict group point to each other and are all kept",
        [m for m in ms for o in N[m]["conflicts_with"] if o not in N or m not in N[o]["conflicts_with"] or N[o]["conflict_group"] != N[m]["conflict_group"]])
    return out

"""Membership layers on top of the copy catalogue: labels / family units (R1), orthogroup runs (R2), imported HOG schemes (R3),
blocks (R7), optional copy-pair evidence from other lanes. Everything is IMPORTED; nothing here infers a family, an orthogroup
or a HOG. Rows that cannot be attached to a copy go to the ledger 'unresolved_inputs' and are never dropped silently."""
from .model import norm_id, read_tsv


def copy_index(graph, include_excluded=True):
    idx = {}
    for cid in graph.nodes_of("copy"):
        a = graph.nodes[cid]
        if include_excluded or not a["excluded"]:
            idx.setdefault((a["hap"], a["chrom"]), []).append((a["start"], a["end"], cid))
    for v in idx.values():
        v.sort()
    return idx


def copies_overlapping(idx, hap, chrom, start, end):
    return [(s, e, c) for s, e, c in idx.get((hap, chrom), []) if e >= start and s <= end]


def _flag(graph, cid, flag):
    f = set(graph.nodes[cid]["flags"]); f.add(flag); graph.nodes[cid]["flags"] = sorted(f)


def _unresolved(graph, layer, row, why):
    graph.ledger("unresolved_inputs").append(dict(layer=layer, reason=why, row=dict(sorted((k, str(v)) for k, v in row.items()))))


# ------------------------------------------------------------------ R1 labels and family units
def add_labels(graph, rows, source=""):
    """rows: label_id [, label_name, family_unit, family_unit_name]"""
    for r in rows:
        lb = graph.add_node("LB|" + r["label_id"], "label", label_id=r["label_id"], label_name=r.get("label_name", ""))
        if r.get("family_unit"):
            fu = graph.add_node("FU|" + r["family_unit"], "family_unit", unit_id=r["family_unit"], unit_name=r.get("family_unit_name", ""))
            graph.add_edge("label_in_unit", lb, fu, evidence_source=source)


def add_label_relations(graph, rows, source=""):
    """rows: label_a, label_b, relation (alias / nested / partial / ... as imported; direction a -> b means 'a relation b')"""
    for r in rows:
        a, b = "LB|" + r["label_a"], "LB|" + r["label_b"]
        if a not in graph.nodes or b not in graph.nodes:
            _unresolved(graph, "label_relation", r, "label not declared"); continue
        graph.add_edge("label_relation", a, b, evkey=r["relation"], relation=r["relation"], evidence_source=source)


def add_memberships(graph, rows, source="", idx=None):
    """rows: label_id, hap, and either id (copy / gene / transcript id) or chrom + start + end; optional rule.
    Coordinates attach to the copies with reciprocal span overlap >= the merge threshold."""
    theta = graph.settings["merge_min_reciprocal_overlap"]; idx = idx or copy_index(graph); n = 0
    for r in rows:
        lb = "LB|" + r["label_id"]
        if lb not in graph.nodes:
            graph.add_node(lb, "label", label_id=r["label_id"], label_name="")
        cids = []
        if r.get("id"):
            c = graph.resolve(r["hap"], r["id"]); cids = [c] if c else []
        elif r.get("chrom"):
            s, e = int(r["start"]), int(r["end"])
            for cs, ce, c in copies_overlapping(idx, r["hap"], r["chrom"], s, e):
                o = min(e, ce) - max(s, cs) + 1
                if min(o / (e - s + 1), o / (ce - cs + 1)) >= theta:
                    cids.append(c)
        if not cids:
            _unresolved(graph, "membership", r, "no copy for this id / interval"); continue
        for c in cids:
            rule = r.get("rule", "") or source
            graph.add_edge("member_of_label", c, lb, evkey=rule, evidence_source=rule, uncertainty="multiple copies at interval" if len(cids) > 1 else "")
            n += 1
    return n


def memberships_from_evidence(graph):
    """labels carried by candidate rows: core evidence gives an eligible membership edge; a contained fragment gives an edge with
    eligible = False (kept, coloured, not counted by default); an alternative (bridging) model gives none (ledger)."""
    n = 0
    for ev in graph.nodes_of("evidence"):
        for label, rule in graph.nodes[ev]["labels"]:
            lb = "LB|" + label
            if lb not in graph.nodes:
                graph.add_node(lb, "label", label_id=label, label_name="")
            for c in graph.targets(ev, "evidence_of"):
                graph.add_edge("member_of_label", c, lb, evkey=rule, evidence_source=rule); n += 1
            for e in graph.edges_of("alt_model_of", src=ev):
                if e["role"] == "contained_fragment":
                    graph.add_edge("member_of_label", e["dst"], lb, evkey=rule + "|contained_fragment", evidence_source=rule,
                                   uncertainty="label carried by a contained fragment only", eligible=False); n += 1
                else:
                    _unresolved(graph, "membership", {"evidence": ev, "label": label, "copy": e["dst"]}, "label on an alternative model: not transferred")
    return n


# ------------------------------------------------------------------ R2 orthogroup runs
def read_orthogroups_wide(path, columns, strip_prefix=None, id_map=None):
    """OrthoFinder Orthogroups.tsv. columns = {hap: species column}; strip_prefix = {hap: prefix to remove};
    id_map = {orthofinder id: gene id}. Yields (hap, gene_id, orthogroup)."""
    for r in read_tsv(path):
        og = r.get("Orthogroup") or r.get("HOG") or ""
        for hap, col in columns.items():
            for g in (r.get(col) or "").split(","):
                g = g.strip()
                if not g:
                    continue
                if id_map is not None:
                    g = id_map.get(g, g)
                p = (strip_prefix or {}).get(hap, "")
                if p and g.startswith(p):
                    g = g[len(p):]
                yield hap, norm_id(g), og


def read_assignments_long(path, hap_col="hap", id_col="gid", group_col="og", sep=";"):
    """long table, one gene per row; several groups in one cell (sep) are kept as several assignments"""
    for r in read_tsv(path):
        for og in (r.get(group_col) or "").replace(",", sep).split(sep):
            if og.strip():
                yield r[hap_col], norm_id(r[id_col]), og.strip()


def add_orthogroups(graph, run, assignments, source=""):
    per_copy = {}; n = 0
    for hap, gid, og in assignments:
        c = graph.resolve(hap, gid)
        if not c:
            _unresolved(graph, "orthogroup", {"run": run, "hap": hap, "id": gid, "og": og}, "no copy for this gene id"); continue
        node = graph.add_node(f"OG|{run}|{og}", "orthogroup", run=run, og_id=og)
        graph.add_edge("in_orthogroup", c, node, evkey=run, evidence_source=source or run, run=run); n += 1
        per_copy.setdefault(c, set()).add(og)
    for c, ogs in per_copy.items():
        if len(ogs) > 1:
            _flag(graph, c, f"og_ambiguous:{run}")
    graph.meta.setdefault("orthogroup_runs", {})[run] = {"source": source, "assignments": n}
    return n


def copy_groups(graph, c, etype, key):
    return sorted(e["dst"] for e in graph.edges_of(etype, src=c) if e["evkey"] == key)


def og_crosswalk(graph, run_a, run_b, include_excluded=False):
    """Reconcile two orthogroup runs through MEMBERSHIP (shared copies), never through the identifier.
    Adds og_shares_members edges; returns one row per orthogroup with its partners, component and shape."""
    share, size = {}, {}
    for c in graph.nodes_of("copy"):
        if graph.nodes[c]["excluded"] and not include_excluded:
            continue
        A, B = copy_groups(graph, c, "in_orthogroup", run_a), copy_groups(graph, c, "in_orthogroup", run_b)
        if not A or not B:
            continue
        for x in A + B:
            size[x] = size.get(x, 0) + 1
        for a in A:
            for b in B:
                share[(a, b)] = share.get((a, b), 0) + 1
    parent = {}
    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for (a, b), n in sorted(share.items()):
        j = n / (size[a] + size[b] - n)
        graph.add_edge("og_shares_members", a, b, evkey=f"{run_a}~{run_b}", metric="shared_copies", value=n, units="copies",
                       jaccard=round(j, 4), evidence_source="membership crosswalk", method_version="gfcgraph.og_crosswalk")
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[max(ra, rb)] = min(ra, rb)
    comp = {}
    for x in sorted(size):
        comp.setdefault(find(x), []).append(x)
    rows = []
    for root in sorted(comp):
        na = sum(1 for x in comp[root] if graph.nodes[x]["run"] == run_a); nb = len(comp[root]) - na
        shape = "one-to-one" if (na, nb) == (1, 1) else "one-to-many (1:m)" if na == 1 else "many-to-one (k:1)" if nb == 1 else "many-to-many (k:m)"
        for x in comp[root]:
            is_a = graph.nodes[x]["run"] == run_a
            partners = sorted(((n, (b if is_a else a)) for (a, b), n in share.items() if (a if is_a else b) == x), key=lambda t: (-t[0], t[1]))
            best = partners[0]
            rows.append(dict(run=graph.nodes[x]["run"], orthogroup=graph.nodes[x]["og_id"], copies_compared=size[x], component=root,
                             component_shape=shape, n_partners=len(partners),
                             partners=";".join(f"{graph.nodes[p]['og_id']}:{n}" for n, p in partners),
                             best_partner=graph.nodes[best[1]]["og_id"], best_partner_shared=best[0],
                             best_partner_jaccard=round(best[0] / (size[x] + size[best[1]] - best[0]), 4),
                             same_id_is_best_partner=graph.nodes[best[1]]["og_id"] == graph.nodes[x]["og_id"]))
    return rows


# ------------------------------------------------------------------ R3 imported HOG / clade schemes
def add_hogs(graph, scheme, assignments, groups=None, meta=None, source=""):
    """assignments rows: hap, id, hog [, support, assignment (primary / alternative)]
    groups rows:      hog [, parent_hog, kind (hog / residual_clade / singleton / root ...), ancestral_node, level, tree_id, root, og, og_run]
    meta:             scheme-level provenance (method, species tree, taxonomic level, default ancestral node, rooting)
    Original identifiers are kept verbatim in hog_id. Nesting, residual clades, singletons and alternative assignments are
    stored as given; nothing is recomputed."""
    def node(h):
        return graph.add_node(f"HG|{scheme}|{h}", "hog", scheme=scheme, hog_id=h) if f"HG|{scheme}|{h}" not in graph.nodes else f"HG|{scheme}|{h}"
    dflt = meta or {}
    for g in groups or []:
        n = node(g["hog"])
        graph.nodes[n].update(kind=g.get("kind") or "hog", ancestral_node=g.get("ancestral_node") or dflt.get("ancestral_node", ""),
                              level=g.get("level") or dflt.get("level", ""), tree_id=g.get("tree_id", ""), root=g.get("root") or dflt.get("root", ""))
        if g.get("parent_hog"):
            p = node(g["parent_hog"])
            graph.add_edge("hog_nested_in", n, p, evidence_source=source or scheme)
        if g.get("og"):
            og = f"OG|{g.get('og_run', '')}|{g['og']}"
            if og in graph.nodes:
                graph.add_edge("hog_in_orthogroup", n, og, evkey=g.get("og_run", ""), evidence_source=source or scheme)
            else:
                _unresolved(graph, "hog_group", g, "orthogroup of this run not loaded")
    per_copy = {}
    for r in assignments:
        c = graph.resolve(r["hap"], r["id"])
        if not c:
            _unresolved(graph, "hog", dict(r, scheme=scheme), "no copy for this gene id"); continue
        per_copy.setdefault(c, []).append(r)
    for c in sorted(per_copy):
        rs = per_copy[c]; hogs = sorted({r["hog"] for r in rs})
        declared = [r for r in rs if (r.get("assignment") or "") == "primary"]
        for r in rs:
            n = node(r["hog"])
            for k, v in (("kind", "hog"), ("ancestral_node", dflt.get("ancestral_node", "")), ("level", dflt.get("level", "")), ("tree_id", ""), ("root", dflt.get("root", ""))):
                graph.nodes[n].setdefault(k, v)
            a = r.get("assignment") or ("primary" if len(hogs) == 1 else "ambiguous")
            graph.add_edge("in_hog", c, n, evkey=scheme, scheme=scheme, assignment=a, metric="support" if r.get("support") else "",
                           value=r.get("support", ""), evidence_source=source or scheme,
                           uncertainty="" if a == "primary" and len(hogs) == 1 else "more than one group recorded for this copy")
        if len(hogs) > 1:
            _flag(graph, c, f"hog_ambiguous:{scheme}")
            if len(declared) != 1:
                _flag(graph, c, f"hog_no_primary:{scheme}")
    graph.meta.setdefault("hog_schemes", {})[scheme] = dict(dflt, source=source, copies_assigned=len(per_copy))
    return len(per_copy)


def hog_lineage(graph, hog_node):
    """the node and its imported ancestors, innermost first (stops on a cycle)"""
    out, seen = [hog_node], {hog_node}
    while True:
        up = graph.targets(out[-1], "hog_nested_in")
        if not up or up[0] in seen:
            return out
        out.append(up[0]); seen.add(up[0])


def hog_at_level(graph, hog_node, level):
    for h in hog_lineage(graph, hog_node):
        if level in (graph.nodes[h].get("level"), graph.nodes[h].get("ancestral_node")):
            return h
    return None


# ------------------------------------------------------------------ R7 blocks, optional pair evidence
def add_blocks(graph, rows, source="", idx=None):
    """rows: block_id, hap, chrom, start, end [, kind]. Blocks are imported; R7 block counts are not gene counts."""
    idx = idx or copy_index(graph)
    for r in rows:
        s, e = int(r["start"]), int(r["end"])
        b = graph.add_node("BL|" + r["block_id"], "block", block_id=r["block_id"], hap=r["hap"], chrom=r["chrom"], start=s, end=e,
                           kind=r.get("kind", ""), source=r.get("source", source))
        for cs, ce, c in copies_overlapping(idx, r["hap"], r["chrom"], s, e):
            graph.add_edge("copy_overlaps_block", c, b, metric="overlap", value=min(e, ce) - max(s, cs) + 1, units="bp", evidence_source=r.get("source", source))


def add_copy_pair_edges(graph, etype, rows, source, method_version=""):
    """Optional evidence between two copies from another lane (e.g. L07 multi-k amino-acid scores as seq_similarity).
    rows: hap_a, id_a, hap_b, id_b, metric, value [, units, k, uncertainty]. One edge per (source, metric, k): scores are kept
    side by side and are never combined into one number. A score is not orthology."""
    if etype not in graph.settings["copy_pair_edge_types"]:
        raise ValueError(f"{etype} is not a registered copy-pair edge type")
    n = 0
    for r in rows:
        a, b = graph.resolve(r["hap_a"], r["id_a"]), graph.resolve(r["hap_b"], r["id_b"])
        if not a or not b:
            _unresolved(graph, etype, r, "copy id not found"); continue
        a, b = sorted((a, b))
        key = "|".join(x for x in (source, r["metric"], f"k{r['k']}" if r.get("k") else "") if x)
        graph.add_edge(etype, a, b, evkey=key, metric=r["metric"], value=float(r["value"]), units=r.get("units", ""), k=r.get("k", ""),
                       evidence_source=source, method_version=method_version, uncertainty=r.get("uncertainty", ""))
        n += 1
    return n

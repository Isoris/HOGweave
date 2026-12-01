"""Invariant checks as a callable gate.

    report = check(graph)          # list of dict(name, ok, n_violations, examples, what)
    gate(graph)                    # raises GateError when one check fails
    rebuild_gate(build_fn)         # builds twice (second time with the inputs reversed) and compares ids and digests
"""
from .model import NODE_TYPES, EDGE_TYPES, EDGE_STD


class GateError(Exception):
    pass


def check(graph):
    N, E = graph.nodes, graph.edges; S = graph.settings; out = []

    def add(name, what, bad):
        bad = sorted(str(b) for b in bad)
        out.append(dict(name=name, ok=not bad, n_violations=len(bad), examples=bad[:5], what=what))

    add("I01_node_types", "every node has a registered type and the id prefix of its type",
        [n for n, a in N.items() if a["type"] not in NODE_TYPES or (a["type"] != "copy" and not n.startswith(NODE_TYPES[a["type"]][0] + "|"))])
    add("I02_no_orphan_edge", "both endpoints of every edge exist", [k for k in E if k[1] not in N or k[2] not in N])
    add("I03_edge_endpoint_types", "edge endpoints have the node types of the edge schema",
        [k for k in E if k[1] in N and k[2] in N and (N[k[1]]["type"] != EDGE_TYPES[k[0]][0] or EDGE_TYPES[k[0]][1] not in ("*", N[k[2]]["type"]))])
    add("I04_edge_standard_fields", "every edge carries metric, value, units, evidence_source, method_version, uncertainty, eligible",
        [k for k, e in E.items() if any(f not in e for f in EDGE_STD)])
    core, alt = {}, {}
    for k in E:
        if k[0] == "evidence_of":
            core.setdefault(k[1], []).append(k[2])
        elif k[0] == "alt_model_of":
            alt.setdefault(k[1], []).append(k[2])
    evs = [n for n, a in N.items() if a["type"] == "evidence"]; copies = [n for n, a in N.items() if a["type"] == "copy"]
    add("I05_no_evidence_lost", "every evidence record is core evidence of exactly one copy, or linked evidence of >= 1 copy (never both, never none)",
        [n for n in evs if not ((len(core.get(n, [])) == 1 and n not in alt) or (n not in core and alt.get(n)))])
    has_core = {c for v in core.values() for c in v}
    add("I06_copy_has_core_evidence", "every copy has >= 1 core evidence record", [c for c in copies if c not in has_core])
    iso = {}
    for n in evs:
        a = N[n]
        if a["parent"] and a["kind"] != "protein_alignment":
            iso.setdefault((a["source"], a["hap"], a["parent"], a["source_locus"]), set()).add(tuple(sorted(core.get(n, []))) or ("linked",))
    add("I07_isoforms_one_copy", "all isoforms of one gene of one source sit in the same copy (isoforms are never separate copies)",
        [k for k, v in iso.items() if len(v) > 1])
    per = {}
    for n in evs:
        a = N[n]
        if a["kind"] in S.get("exclusive_kinds", []):
            for c in core.get(n, []):
                per.setdefault((c, a["source"]), set()).add(a["source_locus"])
    add("I08_paralogues_not_merged", "no copy holds two loci of one annotation source (two genes of one source are never one copy)",
        [k for k, v in per.items() if len(v) > 1])
    bad = []
    for n in evs:
        a = N[n]
        for c in core.get(n, []):
            if c in N and not (N[c]["hap"] == a["hap"] and N[c]["chrom"] == a["chrom"] and N[c]["start"] <= a["start"] and a["end"] <= N[c]["end"]):
                bad.append(n)
    add("I09_copy_spans_core_evidence", "copy coordinates contain all of its core evidence, same haplotype and chromosome", bad)
    haps = {}
    for c in copies:
        haps.setdefault(N[c]["chrom"], set()).add(N[c]["hap"])
    add("I10_chrom_one_haplotype", "a chromosome name belongs to one haplotype (the exclusion BED carries no haplotype column)",
        [c for c, h in haps.items() if len(h) > 1])
    # exclusion BED
    iv = graph.meta.get("exclusion_intervals", []); bad = []
    for c in copies:
        a = N[c]; hit = any(ch == a["chrom"] and e >= a["start"] and s <= a["end"] for ch, s, e, _ in iv)
        rule = "long_spliced_alignment" in (a.get("flags") or [])       # rule f of copies.py (2026-12-01): row excluded by the long spliced alignment rule
        if (hit or rule) != bool(a["excluded"]) or (rule and not any(str(x).startswith("rule:long_spliced_alignment") for x in a.get("exclusion_names", []))):
            bad.append(c)
    add("I11_exclusion_flag", "a copy is flagged excluded if and only if it overlaps an interval of the exclusion BED, or is a long spliced alignment row (flag long_spliced_alignment, rule named in exclusion_names)", bad)
    led = {r["copy_id"] for r in graph.ledgers.get("exclusion", [])}
    add("I12_exclusion_ledger", "the exclusion ledger lists exactly the excluded copies", led ^ {c for c in copies if N[c]["excluded"]})
    add("I13_excluded_in_no_view", "no excluded copy is in a locus of any view (member or context)",
        [k for k in E if k[0] == "in_locus" and k[1] in N and N[k[1]].get("excluded")])
    # views
    mem, ctx = {}, []
    for k, e in E.items():
        if k[0] == "in_locus" and k[2] in N:
            L = N[k[2]]
            if e["role"] == "member":
                mem.setdefault((L["view"], L["group"], k[1]), []).append(k[2])
            else:
                ctx.append((L["view"], L["group"], k[1], k[2]))
    add("I14_one_locus_per_copy_group_view", "every member copy is in exactly one R4 locus per group and view", [k for k, v in mem.items() if len(v) != 1])
    add("I15_context_is_not_member", "a context copy is not a member of the same locus group", [x for x in ctx if (x[0], x[1], x[2]) in mem])
    lpl = {}
    for k in E:
        if k[0] == "locus_in_physical_locus":
            lpl.setdefault(k[1], []).append(k[2])
    loci = [n for n, a in N.items() if a["type"] == "locus"]
    add("I16_locus_one_physical_locus", "every locus is in exactly one physical locus of its view", [l for l in loci if len(lpl.get(l, [])) != 1])
    cpl = {}
    for (view, group, c), ls in mem.items():
        for l in ls:
            cpl.setdefault((view, c), set()).update(lpl.get(l, []))
    add("I17_copy_one_physical_locus", "every member copy is in exactly one physical locus per view (all its groups together)",
        [k for k, v in cpl.items() if len(v) != 1])
    nm = {}
    for k, e in E.items():
        if k[0] == "in_locus" and e["role"] == "member":
            nm[k[2]] = nm.get(k[2], 0) + 1
    add("I18_locus_member_count", "n_members of a locus equals its member edges, and is >= 1", [l for l in loci if nm.get(l, 0) != N[l]["n_members"] or not nm.get(l)])
    # correspondence
    pos = set(S.get("positional_evidence_types", []))
    add("I19_match_edges_positional", "locus_match edges carry a registered positional evidence type; composition evidence is a separate edge type",
        [k for k, e in E.items() if (k[0] == "locus_match" and e.get("evidence_type") not in pos) or (k[0] == "locus_shared_composition" and e.get("evidence_type") in pos)])
    comp = {}
    for k in E:
        if k[0] == "locus_in_component":
            comp.setdefault(k[2], set()).add(k[1])
    madj = {}
    for k in E:
        if k[0] == "locus_match":
            madj.setdefault(k[1], set()).add(k[2]); madj.setdefault(k[2], set()).add(k[1])
    bad = []
    for cm, ls in comp.items():
        seen = {min(ls)}; todo = [min(ls)]
        while todo:
            for y in madj.get(todo.pop(), ()):
                if y in ls and y not in seen:
                    seen.add(y); todo.append(y)
        if seen != ls or len(ls) < 2:
            bad.append(cm)
    add("I20_component_from_positional_edges", "every R5 component is connected through locus_match edges alone (never through shared HOGs)", bad)
    add("I21_match_two_haplotypes", "a locus_match edge joins loci of two haplotypes of the same view",
        [k for k in E if k[0] == "locus_match" and k[1] in N and k[2] in N and (N[k[1]]["hap"] == N[k[2]]["hap"] or N[k[1]]["view"] != N[k[2]]["view"])])
    # ancestral groups
    up = {k[1]: k[2] for k in E if k[0] == "hog_nested_in"}; bad = []; nparent = {}
    for k in E:
        if k[0] == "hog_nested_in":
            nparent[k[1]] = nparent.get(k[1], 0) + 1
    for h in up:
        x, seen = h, set()
        while x in up and x not in seen:
            seen.add(x); x = up[x]
        if x in seen:
            bad.append(h)
    add("I22_hog_nesting_acyclic", "imported HOG nesting has no cycle", bad)
    add("I23_hog_one_parent", "an imported group has at most one parent in its scheme", [h for h, n in nparent.items() if n > 1])
    add("I24_copy_coordinates", "copies have start <= end and a strand in + - . ?", [c for c in copies if N[c]["start"] > N[c]["end"] or N[c]["strand"] not in "+-.?"])
    from .integrate import check_evidence
    from .trees import check_trees
    return out + check_evidence(graph) + check_trees(graph)


def gate(graph):
    rep = check(graph); bad = [r for r in rep if not r["ok"]]
    if bad:
        raise GateError("; ".join(f"{r['name']}: {r['n_violations']} (e.g. {r['examples'][:2]})" for r in bad))
    return rep


def rebuild_gate(build_fn):
    """build_fn(reverse_inputs: bool) -> Graph. Same inputs in another order must give the same node ids, edges and digest."""
    a, b = build_fn(False), build_fn(True)
    if set(a.nodes) != set(b.nodes):
        raise GateError(f"node ids differ between rebuilds: {sorted(set(a.nodes) ^ set(b.nodes))[:5]}")
    if set(a.edges) != set(b.edges):
        raise GateError(f"edges differ between rebuilds: {sorted(set(a.edges) ^ set(b.edges))[:5]}")
    if a.digest() != b.digest():
        raise GateError("graph digests differ between rebuilds with the same inputs")
    return a.digest()

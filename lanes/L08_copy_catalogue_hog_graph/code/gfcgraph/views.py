"""Views = declared, reproducible readings of the master graph (R-level, copy filter, locus rule). A view adds R4 locus,
physical-locus and (later) R5 component nodes scoped to its own view id; the master nodes are never changed or removed.

The locus rule is pluggable: F-C04 passes its rank-first caller as `locus_caller`; the built-in gap rule is only the M047
baseline. Locus ids are built from coordinates (no rank numbering), so two lanes can only be joined by overlap."""
import bisect, hashlib, json
from dataclasses import dataclass, field, asdict
from .layers import hog_at_level


@dataclass
class View:
    name: str
    family_level: str = "R1_unit"            # R1_unit | R1_label | R2:<run> | R3:<scheme> | R3:<scheme>@<level or ancestral node>
    scope_labels: list = None                # only copies that are members of one of these label ids; None = no restriction
    copy_classes: list = None                # allowed copy_class values; None = all
    exclude_flags: list = field(default_factory=list)   # copies with one of these flags are not eligible in this view
    include_ineligible_membership: bool = False          # also use membership edges with eligible = False
    multi_group_policy: str = "keep_all"     # keep_all: one row per (copy, group), flag multi_group | unresolved: one row, group AMBIG
    locus_source: str = "gap_rule"           # gap_rule | imported | caller
    locus_params: dict = None                # gap_rule: {"max_gap_bp":, "min_members":}
    context: bool = True                     # record non-member copies inside loci with >= 2 members as context
    integrity_in: list = None                # allowed integrity values; None = all
    min_sources_unless_annotated: int = None  # a copy without a transferred / de novo gene model needs this many evidence sources

    def view_id(self):
        d = asdict(self)
        for k in ("integrity_in", "min_sources_unless_annotated"):      # filters added later: absent from the id when unused, so older view ids stay valid
            if d[k] is None:
                del d[k]
        d = json.dumps(d, sort_keys=True)
        return f"{self.name}.{hashlib.sha1(d.encode()).hexdigest()[:8]}"


RAW = {"label": "label_id", "family_unit": "unit_id", "orthogroup": "og_id", "hog": "hog_id"}


def raw_id(graph, node):
    a = graph.nodes.get(node)
    return a[RAW[a["type"]]] if a and a["type"] in RAW else node.split("|")[-1]


def rejection_reasons(graph, view, c):
    """why copy c is not eligible in the view ([] = eligible). The copy stays in the master whatever the answer."""
    a = graph.nodes[c]; why = []
    if a["excluded"]:
        why.append("excluded assembly interval: " + ";".join(a["exclusion_names"]))
    if view.copy_classes and a["copy_class"] not in view.copy_classes:
        why.append(f"copy class '{a['copy_class']}' not in the view")
    bad = sorted(set(a["flags"]) & set(view.exclude_flags))
    if bad:
        why.append("flag excluded by the view: " + ";".join(bad))
    if view.integrity_in and a["integrity"] not in view.integrity_in:
        why.append(f"integrity '{a['integrity']}' not in the view")
    if view.min_sources_unless_annotated and a["copy_class"] in ("unannotated candidate", "pseudogene record") and a["n_sources"] < view.min_sources_unless_annotated:
        why.append(f"no gene model and {a['n_sources']} evidence source(s), view asks {view.min_sources_unless_annotated}")
    return why


def eligible_copies(graph, view):
    return [c for c in graph.nodes_of("copy") if not rejection_reasons(graph, view, c)]


def view_rejections(graph, view):
    """every copy of the master that the view does not count, with the reason(s): nothing is deleted by a filter"""
    scope = set("LB|" + x for x in (view.scope_labels or [])); rows = []
    for c in graph.nodes_of("copy"):
        why = rejection_reasons(graph, view, c)
        if scope and not scope & set(_labels(graph, c, view)):
            continue
        if why:
            a = graph.nodes[c]
            rows.append(dict(view=view.view_id(), copy_id=c, hap=a["hap"], chrom=a["chrom"], start=a["start"], end=a["end"], copy_class=a["copy_class"],
                             integrity=a["integrity"], sources=a["sources"], flags=a["flags"], reasons=why))
    return rows


def view_presets(family_level, scope_labels=None):
    """two reproducible filter views of the same master (PROPOSALS, not approved): inclusive = every non-excluded copy;
    conservative = copies with a gene model, or with >= 2 evidence sources (the W38 'counted' rule kept as the comparison),
    without the merge / split ambiguity flag."""
    return {"inclusive": View(f"inclusive_{family_level}".replace(":", "_").replace("|", "_"), family_level, scope_labels=scope_labels),
            "conservative": View(f"conservative_{family_level}".replace(":", "_").replace("|", "_"), family_level, scope_labels=scope_labels,
                                 exclude_flags=["merge_split_ambiguous", "spanned_by_long_alignment", "homologous_source_ambiguous"], min_sources_unless_annotated=2)}


def annotation_axes(graph, scheme=None, view_id=None, level=None):
    """One row per copy of the master with INDEPENDENT annotation axes (colour by any of them; none is derived from another):
    membership (labels and how they were given), integrity, annotation provenance, phylogenetic group under the NAMED scheme,
    physical location in the named view, correspondence state, SD / block links. A missing value says why it is missing."""
    from .layers import hog_at_level
    rows = []; loc = {}
    if view_id:
        for r in view_table(graph, view_id, roles=("member",)):
            loc.setdefault(r["copy_id"], r)
    for c in graph.nodes_of("copy"):
        a = graph.nodes[c]; lab = graph.edges_of("member_of_label", src=c)
        record = graph.meta.get("r3_schemes_of_record", [])
        if scheme or record:
            use = {scheme} if scheme else set(record)
            es = [e for e in graph.edges_of("in_hog", src=c) if e["evkey"] in use]
            hs = [(hog_at_level(graph, e["dst"], level) if level else e["dst"]) for e in es]
            grp = ";".join(sorted({graph.nodes[h]["hog_id"] for h in hs if h})) or "not_assigned_in_this_scheme"
            gstate = "excluded_interval" if a["excluded"] else "assigned" if es and len({e["dst"] for e in es}) == 1 else "ambiguous" if es else "unresolved: no group in this scheme"
            gkind = ";".join(sorted({graph.nodes[h].get("kind", "") for h in hs if h}))
        else:
            grp = gstate = gkind = "no scheme named"
        r = loc.get(c)
        rows.append(dict(copy_id=c, hap=a["hap"], chrom=a["chrom"], start=a["start"], end=a["end"],
                         membership_labels=sorted(graph.nodes[e["dst"]]["label_id"] for e in lab), membership_rules=sorted({e["evidence_source"] for e in lab}),
                         membership_support="member, eligible edge" if any(e["eligible"] for e in lab) else "linked evidence only" if lab else "no label",
                         n_sources=a["n_sources"], integrity=a["integrity"], copy_class=a["copy_class"], annotation_agreement=a["agreement_class"], sources=a["sources"],
                         copy_flags=a["flags"], phylo_scheme=scheme or (";".join(sorted({e["evkey"] for e in es})) or "of record: " + ";".join(record) if record else ""), phylo_group=grp, phylo_group_kind=gkind, phylo_state=gstate,
                         location_view=view_id or "", locus=r["R4_locus"] if r else "", locus_kind=r["R4_locus_kind"] if r else ("not in this view" if view_id else "no view named"),
                         dispersed=r["dispersed"] if r else "", correspondence=r["R5_state"] if r else "",
                         sd_links=len([k for k in graph.edges if k[0] == "sd_link" and c in (k[1], k[2])]), blocks=len(graph.targets(c, "copy_overlaps_block")),
                         excluded=a["excluded"]))
    return rows


def chrom_ranks(graph, where=None):
    """rank of every non-excluded copy along its chromosome (all copies, not family-only): {copy: (rank, tie)}.
    Order = (start, end, copy id); tie = True when another copy has the same start."""
    by = {}
    for c in graph.nodes_of("copy"):
        a = graph.nodes[c]
        if not a["excluded"] and (where is None or where(a)):
            by.setdefault((a["hap"], a["chrom"]), []).append((a["start"], a["end"], c))
    out = {}
    for k in sorted(by):
        v = sorted(by[k]); n = {}
        for x in v:
            n[x[0]] = n.get(x[0], 0) + 1
        for i, (s, e, c) in enumerate(v):
            out[c] = (i + 1, n[s] > 1)
    return out


def ranked_copies(graph, hap, chrom, where=None):
    """ordered copy records of one chromosome with their chromosome-wide rank (API for rank-first discovery)"""
    R = chrom_ranks(graph, where)
    rows = [dict(copy_id=c, rank=r, rank_tie=t, **{k: graph.nodes[c][k] for k in ("hap", "chrom", "start", "end", "strand", "copy_class")})
            for c, (r, t) in R.items() if graph.nodes[c]["hap"] == hap and graph.nodes[c]["chrom"] == chrom]
    return sorted(rows, key=lambda r: r["rank"])


def _labels(graph, c, view):
    return sorted({e["dst"] for e in graph.edges_of("member_of_label", src=c) if e["eligible"] or view.include_ineligible_membership})


def copy_groups_at(graph, c, view):
    """-> [(group node or pseudo id, group kind, flags, alternatives)] of one copy at the view's family level"""
    lv = view.family_level; flags, alts, out = set(), [], []
    if lv == "R1_label":
        out = [(l, "label") for l in _labels(graph, c, view)]
    elif lv == "R1_unit":
        seen = {}
        for l in _labels(graph, c, view):
            u = graph.targets(l, "label_in_unit")
            if u:
                seen[u[0]] = "family_unit"
            else:
                seen[l] = "label_without_unit"; flags.add("no_unit")
        out = sorted(seen.items())
    elif lv.startswith("R2:"):
        run = lv[3:]; out = [(e["dst"], "orthogroup") for e in graph.edges_of("in_orthogroup", src=c) if e["evkey"] == run]
    elif lv == "R3" or lv.startswith("R3@") or lv.startswith("R3:"):
        if lv.startswith("R3:"):
            scheme, _, level = lv[3:].partition("@"); schemes = {scheme}
        else:                                   # the scheme(s) of record of this graph (ML reconciliation, author decision 2026-11-29)
            level = lv[3:]; schemes = set(graph.meta.get("r3_schemes_of_record", [])); scheme = "of_record"
            if not schemes:
                raise ValueError("family_level 'R3' reads the R3 scheme of record, and none is set on this graph: run assign_hogs and set_scheme_of_record, or name a scheme ('R3:<scheme>')")
        es = [e for e in graph.edges_of("in_hog", src=c) if e["evkey"] in schemes]
        prim = [e for e in es if e["assignment"] == "primary"]
        use = prim if len(prim) == 1 else es
        alts = sorted(e["dst"] for e in es if e not in use)
        if alts or len(es) > 1:
            flags.add("hog_ambiguous")
        for e in use:
            h = e["dst"]
            if level:
                up = hog_at_level(graph, h, level)
                if up is None:
                    flags.add("no_ancestor_at_level")
                else:
                    h = up
            out.append((h, graph.nodes[h].get("kind", "hog")))
        out = sorted(set(out))
        if not out and view.scope_labels:
            out = [(f"HG|{scheme}|UNASSIGNED|{c}", "unassigned")]; flags.add("hog_unassigned")
    else:
        raise ValueError(f"unknown family_level {lv}")
    if len(out) > 1:
        if view.multi_group_policy == "unresolved":
            out = [("AMBIG|" + "+".join(raw_id(graph, g) for g, _ in out), "ambiguous")]; flags.add("group_ambiguous")
        else:
            flags.add("multi_group")
    return [(g, k, sorted(flags), alts) for g, k in out]


def gap_rule_caller(max_gap_bp, min_members):
    def call(members, group, hap):
        out, cur, cur_end, chrom = [], [], None, None
        for m in sorted(members, key=lambda m: (m["chrom"], m["start"], m["end"], m["copy_id"])):
            if cur and (m["chrom"] != chrom or m["start"] - cur_end - 1 > max_gap_bp):
                out.append(cur); cur = []
            cur.append(m); chrom = m["chrom"]; cur_end = max(cur_end, m["end"]) if len(cur) > 1 else m["end"]
        if cur:
            out.append(cur)
        return [dict(copy_ids=[m["copy_id"] for m in g],
                     kind="cluster" if len(g) >= min_members else "single" if len(g) == 1 else "below_minimum") for g in out]
    return call


def imported_caller(graph, clusters):
    """clusters rows: group (raw id of the group), hap, chrom, start, end [, cluster_id]. Members are placed by overlap."""
    by = {}
    for r in clusters:
        by.setdefault((r["group"], r["hap"]), []).append(r)
    def call(members, group, hap):
        cl = by.get((raw_id(graph, group), hap), []); got = {}; out = []
        for m in members:
            hits = sorted(((min(m["end"], int(r["end"])) - max(m["start"], int(r["start"])) + 1, -i) for i, r in enumerate(cl)
                           if r["chrom"] == m["chrom"] and min(m["end"], int(r["end"])) >= max(m["start"], int(r["start"]))), reverse=True)
            if hits:
                got.setdefault(-hits[0][1], []).append((m, len(hits) > 1))
            else:
                out.append(dict(copy_ids=[m["copy_id"]], kind="single", attrs={"placement": "outside imported clusters"}))
        for i in sorted(got):
            r = cl[i]
            out.append(dict(copy_ids=[m["copy_id"] for m, _ in got[i]], kind="cluster", span=(int(r["start"]), int(r["end"])),
                            attrs={"source_cluster_id": r.get("cluster_id", ""), "ambiguous_members": [m["copy_id"] for m, amb in got[i] if amb]}))
        return out
    return call


def drop_view(graph, vid):
    graph.remove_nodes([n for n, a in graph.nodes.items() if a.get("view") == vid])
    graph.meta.get("views", {}).pop(vid, None)


def build_view(graph, view, clusters=None, locus_caller=None):
    """Create the R4 loci of a view. Returns the view id."""
    vid = view.view_id(); drop_view(graph, vid)
    S = graph.settings; elig = eligible_copies(graph, view); scope = set("LB|" + x for x in (view.scope_labels or []))
    if view.locus_source == "caller":
        if locus_caller is None:
            raise ValueError("locus_source = caller needs locus_caller")
        caller = locus_caller
    elif view.locus_source == "imported":
        caller = imported_caller(graph, clusters or [])
    else:
        p = view.locus_params or S["locus_gap_rule"]; caller = gap_rule_caller(p["max_gap_bp"], p["min_members"])
    ranks = chrom_ranks(graph); members = {}; cflags = {}
    for c in elig:
        if scope and not scope & set(_labels(graph, c, view)):
            continue
        for g, kind, flags, alts in copy_groups_at(graph, c, view):
            members.setdefault((g, kind, graph.nodes[c]["hap"]), []).append(c); cflags[(c, g)] = (flags, alts)
    loci = []
    for (g, kind, hap) in sorted(members):
        ms = [dict(copy_id=c, rank=ranks[c][0], **{k: graph.nodes[c][k] for k in ("hap", "chrom", "start", "end", "strand")}) for c in sorted(members[(g, kind, hap)])]
        called = caller(ms, g, hap)
        got = sorted(c for L in called for c in L["copy_ids"])
        if got != sorted(m["copy_id"] for m in ms):
            raise ValueError(f"locus caller did not partition the members of {g} / {hap} (each member exactly once)")
        for L in called:
            a = [graph.nodes[c] for c in L["copy_ids"]]
            if len({x["chrom"] for x in a}) != 1:
                raise ValueError("a locus spans two chromosomes")
            s, e = L.get("span") or (min(x["start"] for x in a), max(x["end"] for x in a))
            lid = f"LC|{vid}|{raw_id(graph, g)}|{hap}|{a[0]['chrom']}:{s}-{e}"; n = 1
            while lid in graph.nodes:
                n += 1; lid = lid.split("#")[0] + f"#{n}"
            graph.add_node(lid, "locus", view=vid, group=g, group_kind=kind, hap=hap, chrom=a[0]["chrom"], start=s, end=e, kind=L["kind"],
                           n_members=len(a), attrs=L.get("attrs", {}))
            for c in L["copy_ids"]:
                fl, alts = cflags[(c, g)]
                graph.add_edge("in_locus", c, lid, evkey="member", role="member", evidence_source=view.locus_source, flags=fl, alt_groups=alts)
            loci.append(lid)
    if view.context:
        mids = {}
        for c in elig:
            a = graph.nodes[c]; mids.setdefault((a["hap"], a["chrom"]), []).append(((a["start"] + a["end"]) // 2, c))
        for v in mids.values():
            v.sort()
        for lid in loci:
            L = graph.nodes[lid]
            if L["n_members"] < 2:
                continue
            v = mids.get((L["hap"], L["chrom"]), []); mem = set(members[(L["group"], L["group_kind"], L["hap"])])
            for mid, c in v[bisect.bisect_left(v, (L["start"], "")):bisect.bisect_right(v, (L["end"], "￿"))]:
                if c not in mem:
                    graph.add_edge("in_locus", c, lid, evkey="context", role="context", eligible=False, evidence_source="inside the locus span, not a member of its group")
    spans = {}
    for lid in loci:
        L = graph.nodes[lid]; spans.setdefault((L["hap"], L["chrom"]), []).append((L["start"], L["end"], lid))
    for (hap, chrom) in sorted(spans):
        cur, s0, e0 = [], None, None
        for s, e, lid in sorted(spans[(hap, chrom)]) + [(None, None, None)]:
            if cur and (s is None or s > e0):
                pl = graph.add_node(f"PL|{vid}|{hap}|{chrom}:{s0}-{e0}", "physical_locus", view=vid, hap=hap, chrom=chrom, start=s0, end=e0,
                                    n_loci=len(cur), groups=sorted({raw_id(graph, graph.nodes[x]["group"]) for x in cur}))
                for x in cur:
                    graph.add_edge("locus_in_physical_locus", x, pl, evidence_source="span overlap")
                cur = []
            if s is None:
                break
            if not cur:
                s0, e0 = s, e
            cur.append(lid); e0 = max(e0, e)
    for b in graph.nodes_of("block"):
        B = graph.nodes[b]
        for s, e, lid in spans.get((B["hap"], B["chrom"]), []):
            if min(e, B["end"]) >= max(s, B["start"]):
                graph.add_edge("block_in_locus", b, lid, metric="overlap", value=min(e, B["end"]) - max(s, B["start"]) + 1, units="bp", evidence_source=B.get("source", ""))
    graph.meta.setdefault("views", {})[vid] = dict(asdict(view), n_loci=len(loci), n_member_rows=sum(len(v) for v in members.values()),
                                                   locus_rule=(view.locus_params or S["locus_gap_rule"]) if view.locus_source == "gap_rule" else view.locus_source)
    return vid


def view_loci(graph, vid):
    return [n for n in graph.nodes_of("locus") if graph.nodes[n]["view"] == vid]


def _resolve_locus(graph, vid, r, side):
    if r.get(f"locus_{side}"):
        return [r[f"locus_{side}"]] if r[f"locus_{side}"] in graph.nodes else []
    hap, chrom, s, e = r[f"hap_{side}"], r[f"chrom_{side}"], int(r[f"start_{side}"]), int(r[f"end_{side}"])
    return [l for l in view_loci(graph, vid) if (lambda a: a["hap"] == hap and a["chrom"] == chrom and a["end"] >= s and a["start"] <= e
            and (not r.get("group") or raw_id(graph, a["group"]) == r["group"]))(graph.nodes[l])]


def add_locus_matches(graph, vid, rows, source=""):
    """Locus-to-locus evidence from the correspondence lane (F-C05). rows: evidence_type, and per side either locus_a / locus_b or
    hap_a, chrom_a, start_a, end_a (+ same for b) [, group, metric, value, units, method_version, uncertainty].
    Positional evidence types give locus_match edges (one per evidence type); composition types (shared HOG / orthogroup,
    transferred ids) give locus_shared_composition edges, which can never build a component."""
    S = graph.settings; n = {"locus_match": 0, "locus_shared_composition": 0, "unresolved": 0}
    for r in rows:
        t = r["evidence_type"]
        if t in S["positional_evidence_types"]:
            et = "locus_match"
        elif t in S["composition_evidence_types"]:
            et = "locus_shared_composition"
        else:
            raise ValueError(f"evidence type '{t}' is not registered in settings (positional / composition)")
        A, B = _resolve_locus(graph, vid, r, "a"), _resolve_locus(graph, vid, r, "b")
        pairs = [(a, b) for a in A for b in B if graph.nodes[a]["hap"] != graph.nodes[b]["hap"]]
        if not pairs:
            graph.ledger("unresolved_inputs").append(dict(layer="locus_match", reason="no locus pair on two haplotypes for this row", row={k: str(v) for k, v in sorted(r.items())}))
            n["unresolved"] += 1; continue
        for a, b in pairs:
            a, b = sorted((a, b))
            graph.add_edge(et, a, b, evkey="|".join(x for x in (t, source) if x), evidence_type=t, metric=r.get("metric", ""), value=r.get("value", ""),
                           units=r.get("units", ""), evidence_source=source, method_version=r.get("method_version", ""),
                           uncertainty=r.get("uncertainty", "") or ("interval hits several loci" if len(pairs) > 1 else ""))
            n[et] += 1
    return n


def add_locus_absence(graph, locus, searched_hap, evidence_source, note=""):
    """Record a CALLABLE absence of a counterpart (supplied by F-C05 with its evidence). Without this record an unmatched locus is
    'unresolved', never 'absent'."""
    graph.nodes[locus]["absence"] = dict(searched_hap=searched_hap, evidence_source=evidence_source, note=note)


def composition_edges(graph, vid, level):
    """Shared composition between loci of different haplotypes at `level` ('R2:<run>' or 'R3:<scheme>'): a separate, descriptive
    edge type. It does not establish positional correspondence."""
    kind, key = level.split(":", 1); et = "in_orthogroup" if kind == "R2" else "in_hog"; comp = {}
    for l in view_loci(graph, vid):
        gs = set()
        for c in graph.sources(l, "in_locus", role="member"):
            gs.update(e["dst"] for e in graph.edges_of(et, src=c) if e["evkey"] == key)
        comp[l] = gs
    inv = {}
    for l, gs in comp.items():
        for g in gs:
            inv.setdefault(g, []).append(l)
    pairs = {}
    for g, ls in inv.items():
        for a in ls:
            for b in ls:
                if a < b and graph.nodes[a]["hap"] != graph.nodes[b]["hap"]:
                    pairs.setdefault((a, b), set()).add(g)
    t = "hog_composition" if kind == "R3" else "orthogroup_composition"
    for (a, b), gs in sorted(pairs.items()):
        graph.add_edge("locus_shared_composition", a, b, evkey=f"{t}|{key}", evidence_type=t, metric="shared_groups", value=len(gs), units="groups",
                       jaccard=round(len(gs) / len(comp[a] | comp[b]), 4), evidence_source=level, method_version="gfcgraph.composition_edges")
    return len(pairs)


def build_components(graph, vid, component_set="all", evidence_types=None):
    """R5 matched components = connected components of locus_match edges (positional evidence only; optionally a subset of
    evidence types). Handles one-to-many and many-to-many. Returns the component ids."""
    graph.remove_nodes([n for n in graph.nodes_of("component") if graph.nodes[n]["view"] == vid and graph.nodes[n]["component_set"] == component_set])
    loci = set(view_loci(graph, vid)); parent = {}; ev = {}
    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for e in graph.edges_of("locus_match"):
        if e["src"] in loci and e["dst"] in loci and e["eligible"] and (not evidence_types or e["evidence_type"] in evidence_types):
            a, b = find(e["src"]), find(e["dst"])
            if a != b:
                parent[max(a, b)] = min(a, b)
            ev.setdefault(e["src"], set()).add(e["evidence_type"]); ev.setdefault(e["dst"], set()).add(e["evidence_type"])
    comps = {}
    for x in sorted(parent):
        comps.setdefault(find(x), []).append(x)
    out = []
    for root in sorted(comps):
        ls = comps[root]; by = {}
        for l in ls:
            by[graph.nodes[l]["hap"]] = by.get(graph.nodes[l]["hap"], 0) + 1
        cm = graph.add_node(f"CM|{vid}|{component_set}|{hashlib.sha1(chr(10).join(ls).encode()).hexdigest()[:10]}", "component", view=vid,
                            component_set=component_set, n_loci=len(ls), n_loci_by_hap=dict(sorted(by.items())),
                            multiplicity=" : ".join(f"{h} {by[h]}" for h in sorted(by)), shape=":".join("1" if by[h] == 1 else "n" for h in sorted(by)),
                            evidence_types=sorted(set().union(*[ev[l] for l in ls])),
                            groups=sorted({raw_id(graph, graph.nodes[l]["group"]) for l in ls}))
        for l in ls:
            graph.add_edge("locus_in_component", l, cm, evkey=component_set, evidence_source="locus_match edges", evidence_types=sorted(ev[l]))
        out.append(cm)
    return out


def r5_state(graph, locus, component_set="all"):
    cm = [e["dst"] for e in graph.edges_of("locus_in_component", src=locus) if e["evkey"] == component_set]
    absent = "absence" in graph.nodes[locus]
    if cm and absent:
        return "conflict: matched and absence recorded", cm[0]
    if cm:
        return "matched", cm[0]
    return ("counterpart_absent_callable" if absent else "unresolved"), ""


def view_table(graph, vid, component_set="all", roles=("member", "context")):
    """One row per (copy, group, locus) of the view; context rows are marked and never counted."""
    ranks = chrom_ranks(graph); rows = []
    for lid in view_loci(graph, vid):
        L = graph.nodes[lid]; pl = graph.targets(lid, "locus_in_physical_locus"); state, cm = r5_state(graph, lid, component_set)
        for e in graph.edges_of("in_locus", dst=lid):
            if e["role"] not in roles:
                continue
            c = graph.nodes[e["src"]]
            rows.append(dict(view=vid, group=raw_id(graph, L["group"]), group_node=L["group"], group_kind=L["group_kind"],
                             group_scheme=graph.nodes[L["group"]].get("scheme", "") if L["group"] in graph.nodes else "", copy_id=e["src"], role=e["role"],
                             hap=c["hap"], chrom=c["chrom"], start=c["start"], end=c["end"], strand=c["strand"], rank_all=ranks[e["src"]][0],
                             rank_tie=ranks[e["src"]][1], copy_class=c["copy_class"], integrity=c["integrity"], agreement_class=c["agreement_class"],
                             copy_flags=c["flags"], view_flags=e.get("flags", []), alt_groups=[raw_id(graph, g) for g in e.get("alt_groups", [])],
                             R4_locus=lid, R4_locus_kind=L["kind"], R4_n_members=L["n_members"], dispersed=L["kind"] != "cluster",
                             R4_physical_locus=pl[0] if pl else "", R5_component=cm, R5_state=state))
    rows.sort(key=lambda r: (r["group"], r["hap"], r["chrom"], r["start"], r["copy_id"], r["role"]))
    return rows


def loci_table(graph, vid, component_set="all"):
    rows = []
    for lid in view_loci(graph, vid):
        L = graph.nodes[lid]; state, cm = r5_state(graph, lid, component_set); pl = graph.targets(lid, "locus_in_physical_locus")
        rows.append(dict(view=vid, R4_locus=lid, group=raw_id(graph, L["group"]), group_kind=L["group_kind"], hap=L["hap"], chrom=L["chrom"],
                         start=L["start"], end=L["end"], kind=L["kind"], n_members=L["n_members"],
                         n_context=len(graph.sources(lid, "in_locus", role="context")), R4_physical_locus=pl[0] if pl else "",
                         R5_component=cm, R5_state=state, n_blocks=len(graph.sources(lid, "block_in_locus")),
                         source_cluster_id=L["attrs"].get("source_cluster_id", "")))
    return rows


def count_copies(graph, vid, by=("group", "hap"), component_set="all"):
    """Counts of member copies of a view, each (copy, group) once. Context rows are not counted; a copy with two groups appears in
    both groups (flag multi_group) and must not be summed across groups."""
    out = {}
    for r in view_table(graph, vid, component_set, roles=("member",)):
        k = tuple(r[b] for b in by); out[k] = out.get(k, 0) + 1
    return dict(sorted(out.items()))


def crosswalk_clusters(rows_a, rows_b):
    """Join two cluster / locus tables by COORDINATES (id, hap, chrom, start, end), never by id: lanes number clusters
    independently. Returns every overlapping pair with both fractions; n_hits_a > 1 marks an ambiguous mapping."""
    out = []
    for a in rows_a:
        hits = []
        for b in rows_b:
            if a["hap"] == b["hap"] and a["chrom"] == b["chrom"]:
                o = min(int(a["end"]), int(b["end"])) - max(int(a["start"]), int(b["start"])) + 1
                if o > 0:
                    hits.append((b, o))
        for b, o in hits:
            out.append(dict(id_a=a["id"], id_b=b["id"], hap=a["hap"], chrom=a["chrom"], overlap_bp=o,
                            frac_a=round(o / (int(a["end"]) - int(a["start"]) + 1), 4), frac_b=round(o / (int(b["end"]) - int(b["start"]) + 1), 4),
                            n_hits_a=len(hits), same_id=a["id"] == b["id"]))
        if not hits:
            out.append(dict(id_a=a["id"], id_b="", hap=a["hap"], chrom=a["chrom"], overlap_bp=0, frac_a=0.0, frac_b=0.0, n_hits_a=0, same_id=False))
    return out

"""repertoire: copy-catalogue reconciliation of a declared unit with other declared copy sets (port of lane WL54, CTL-01; WL142 MS25).

    python -B hogweave_cli.py family repertoire --units U.tsv --catalogue RUN/catalogue.tsv --tree-groups RUN/tree_groups.tsv \
        --set locus=LOCUS.tsv --set-join locus=copy_id --set panel=PANEL.tsv --set-join panel=interval --set-coordinates "panel=1-based closed" \
        --placement PLACEMENT.tsv --protein-ids PROTEINS.faa --out REP

One row per copy in the union of the unit and every declared set (a set is a table of a locus plot, a panel, a catalogue of an earlier
round ...). A set is joined by copy id (`copy_id` column) or by the exact interval (haplotype, contig, start, end; base declared per set);
an optional filter keeps rows of one value of one column (`--set-filter NAME=COL=VALUE`); further columns of a set are carried
(`--set-col NAME=COL`). Nothing is joined by a name or a label: the reasons a copy is outside a set come from states (catalogue layer,
model record, protein record, tree-group state), never from family labels.

Placement tier (WL54 T1-T8; the tier says how the copy is placed in the evolutionary layer, it is not a group):
  T1 tree group; T2 residual group (may hold more than one ancestral gene); T3 single copy at this level   (from --tree-groups, ONE scheme)
  T4 sequence-similarity placement passing the margin rule (candidate, not a tree position)                (from --placement)
  T5 best hit at or above the score floor, below the margin rule
  T6 similarity query, not placed (the placement state is given)
  T7 in a tree, group depends on the root
  T8 no tree group and not a similarity query (the tree state is given)
Outputs: repertoire_crosswalk.tsv (stable crosswalk_id: order = rows of the first set first, then haplotype, contig, start),
repertoire_counts.tsv (per haplotype; unresolved beside resolved), repertoire_nesting.tsv (pairwise containment of the sets, the unit
included), repertoire_stratified.tsv and repertoire_confounder_association.tsv (tier by haplotype, raw and per confounder stratum)."""
import collections
import os

from . import contract as K
from . import portcommon as PC
from . import weaveguard as WG

TIERS = {
    "T1": "T1 tree group",
    "T2": "T2 residual group (may hold more than one ancestral gene)",
    "T3": "T3 single copy at this level",
    "T4": "T4 sequence-similarity placement, margin rule (candidate, not a tree position)",
    "T5": "T5 best hit at or above the score floor, below the margin rule (not placed)",
    "T6": "T6 similarity query, not placed",
    "T7": "T7 in a tree, group depends on the root",
    "T8": "T8 no tree group, not a similarity query",
}
GROUPED = ("T1", "T2", "T3")
COUNT_COLS = ["haplotype", "count", "n", "n_not_resolved_beside", "note"]
NEST_COLS = ["set_a", "set_b", "n_a", "n_b", "n_both", "n_only_a", "n_only_b", "relation"]


def _yes(v):
    return str(v).strip().lower() in ("yes", "true", "1")


def tier_of(tg, pl):
    """tg: tree-group row or None; pl: placement row or None -> (tier code, tier text)"""
    kind = (tg or {}).get("group_kind", "")
    state = " ".join(str((tg or {}).get(k, "")) for k in ("assignment_state", "state"))
    if kind.startswith("tree group") or kind == "tree":
        return "T1", TIERS["T1"]
    if kind.startswith("residual"):
        return "T2", TIERS["T2"]
    if kind.startswith("single copy"):
        return "T3", TIERS["T3"]
    if pl is not None:
        if _yes(pl.get("placed_margin", "")):
            return "T4", TIERS["T4"]
        if _yes(pl.get("above_floor", "")):
            return "T5", TIERS["T5"]
        return "T6", TIERS["T6"] + ": " + (pl.get("placement_state", "") or "state not given")
    if "unresolved" in state:
        return "T7", TIERS["T7"]
    return "T8", TIERS["T8"] + ": " + (state.strip() or "no tree state")


def read_set(name, path, join, base, filt, carry):
    """-> (keys: list of copy ids or (hap, contig, start0, end) in file order, {key: carried columns})"""
    rows, cols, prov, com = K.read_tsv(path, with_meta=True)
    if filt:
        col, _, val = filt.partition("=")
        if col not in cols:
            raise PC.PortError("set %s: filter column %s not in %s" % (name, col, path))
        rows = [r for r in rows if r[col] == val]
    keys, extra = [], {}
    for r in rows:
        if join == "copy_id":
            if "copy_id" not in cols:
                raise PC.PortError("set %s: join copy_id needs a copy_id column" % name)
            k = r["copy_id"]
        elif join == "interval":
            from . import family as F
            need = [c for c in ("haplotype", "contig") if c not in cols]
            if need:
                raise PC.PortError("set %s: join interval needs haplotype, contig, start|start0, end (missing %s)" % (name, ", ".join(need)))
            b = F.stated_base(path, prov, com, base)
            s, e = F.to_half_open(b, r["start0"] if "start0" in r else r["start"], r["end"])
            k = (r["haplotype"], r["contig"], s, e)
        else:
            raise PC.PortError("set %s: join must be copy_id or interval" % name)
        if k not in extra:
            keys.append(k)
            extra[k] = {c: r.get(c, "") for c in carry}
    return keys, extra


def _kv(items, what):
    d = {}
    for x in items or []:
        k, sep, v = x.partition("=")
        if not sep:
            raise PC.PortError("%s %r is not NAME=VALUE" % (what, x))
        d.setdefault(k, []).append(v)
    return d


def read_protein_ids(path):
    ids = set()
    with open(path, encoding="utf-8") as fh:
        first = fh.readline()
        fh.seek(0)
        if first.startswith(">"):
            for line in fh:
                if line.startswith(">"):
                    ids.add(line[1:].split()[0])
        else:
            for line in fh:
                if line.strip() and not line.startswith("#"):
                    ids.add(line.split("\t")[0].strip())
    return ids


def build(units, cat, sets, tree_groups, placement, proteins):
    """sets: [(name, keys, extra)] -> crosswalk rows"""
    ubc = collections.defaultdict(set)
    for u in units:
        ubc[u["copy_id"]].add(u["unit_id"])
    catd = {c["copy_id"]: c for c in cat}
    by_iv = {(c.get("haplotype", ""), c.get("contig", ""), int(c["start0"]), int(c["end"])): c["copy_id"] for c in cat if c.get("contig")}
    members, carried, unmatched = {}, {}, {}
    for name, keys, extra in sets:
        ids, un = [], []
        for k in keys:
            cid = k if isinstance(k, str) else by_iv.get(k)
            if cid is None:
                un.append(k)
                continue
            ids.append(cid)
            carried[(name, cid)] = extra[k]
        members[name] = ids
        unmatched[name] = un
    order = []
    if sets:
        order += members[sets[0][0]]
    rest = set(ubc) | {c for ids in members.values() for c in ids}
    rest -= set(order)

    def pos(c):
        r = catd.get(c, {})
        return (r.get("haplotype") or c.split(":", 1)[0], r.get("contig", ""), int(r["start0"]) if str(r.get("start0", "")).isdigit() else -1, c)
    order = list(dict.fromkeys(order)) + sorted(rest, key=pos)
    rows = []
    for i, cid in enumerate(order, 1):
        c = catd.get(cid, {})
        hap = c.get("haplotype") or cid.split(":", 1)[0]
        tg = tree_groups.get(cid) if tree_groups is not None else None
        code, text = tier_of(tg, (placement or {}).get(cid) if placement is not None else None)
        if tree_groups is None and placement is None:
            code, text = "", "not assessed: no tree-group or placement table"
        r = dict(crosswalk_id="X%05d" % i, copy_id=cid, unit_ids=";".join(sorted(ubc.get(cid, ()))) or "(not in the unit table)", in_unit=cid in ubc,
                 haplotype=hap, contig=c.get("contig", ""), start0=c.get("start0", ""), end=c.get("end", ""), strand=c.get("strand", ""),
                 source=c.get("model_source") or c.get("source", ""), layer=c.get("layer", "not in the catalogue" if not c else ""),
                 in_catalogue=bool(c), tree_group=(tg or {}).get("tree_group", ""), group_kind=(tg or {}).get("group_kind", ""),
                 placement_tier=code, placement_tier_text=text,
                 has_protein_record=("not assessed: no protein ids given" if proteins is None else (cid in proteins or cid.split(":", 1)[-1] in proteins)))
        why_out = []
        for name, _, _ in sets:
            inn = cid in set(members[name])
            r["in_set:" + name] = inn
            for k, v in carried.get((name, cid), {}).items():
                r["set:%s:%s" % (name, k)] = v
            if not inn:
                parts = ["not in the catalogue" if not c else ("catalogue layer %s" % c.get("layer")) if c.get("layer") and c.get("layer") != "model" else ""]
                if proteins is not None and r["has_protein_record"] is False:
                    parts.append("no protein record")
                if code not in GROUPED:
                    parts.append(text)
                why_out.append("%s: %s" % (name, "; ".join(p for p in parts if p) or "no recorded state explains it {definition}"))
        if not r["in_unit"]:
            why_out.append("unit: not in the unit table")
        r["reason_absent_from_set"] = " | ".join(why_out)
        rows.append(r)
    return rows, members, unmatched


def counts(rows, members, unmatched, setnames):
    out = []
    for hap in sorted({r["haplotype"] for r in rows}):
        H = [r for r in rows if r["haplotype"] == hap]
        U = [r for r in H if r["in_unit"]]
        g = sum(1 for r in U if r["placement_tier"] in GROUPED)
        out.append(dict(haplotype=hap, count="unit copies", n=len(U), n_not_resolved_beside="", note="declared unit table"))
        out.append(dict(haplotype=hap, count="unit copies in a tree group, residual group or single-copy group (T1-T3)", n=g, n_not_resolved_beside=len(U) - g,
                        note="beside: unit copies without a group (T4-T8 or not assessed)"))
        for s in setnames:
            S = [r for r in H if r.get("in_set:" + s)]
            out.append(dict(haplotype=hap, count="set %s rows matched to a copy" % s, n=len(S), n_not_resolved_beside="", note=""))
            out.append(dict(haplotype=hap, count="set %s rows inside the unit" % s, n=sum(1 for r in S if r["in_unit"]), n_not_resolved_beside=sum(1 for r in S if not r["in_unit"]),
                            note="beside: set rows outside the unit"))
            for t, n in sorted(collections.Counter(r["placement_tier"] for r in S).items()):
                out.append(dict(haplotype=hap, count="set %s rows, placement tier %s" % (s, t or "not assessed"), n=n, n_not_resolved_beside="", note=TIERS.get(t, "")))
            if all(r.get("has_protein_record") in (True, False) for r in S):
                pr = sum(1 for r in S if r["has_protein_record"] is True)
                out.append(dict(haplotype=hap, count="set %s rows with a protein record" % s, n=pr, n_not_resolved_beside=len(S) - pr, note="beside: without"))
    for s in setnames:
        out.append(dict(haplotype="all", count="set %s keys without a matching copy" % s, n=len(unmatched[s]), n_not_resolved_beside="",
                        note="; ".join(str(k) for k in unmatched[s][:20])))
    return out


def nesting(rows, setnames):
    sets = {"unit": {r["copy_id"] for r in rows if r["in_unit"]}}
    for s in setnames:
        sets[s] = {r["copy_id"] for r in rows if r.get("in_set:" + s)}
    names = list(sets)
    out = []
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            A, B = sets[a], sets[b]
            rel = "equal" if A == B else ("%s inside %s" % (b, a) if B <= A else ("%s inside %s" % (a, b) if A <= B else ("overlap" if A & B else "disjoint")))
            out.append(dict(set_a=a, set_b=b, n_a=len(A), n_b=len(B), n_both=len(A & B), n_only_a=len(A - B), n_only_b=len(B - A), relation=rel))
    return out


def cmd_repertoire(a):
    from . import family as F
    try:
        units, seeded = F.read_units(a.units, F._allow(a))
        cat = F.read_catalogue(a.catalogue)[0] if a.catalogue else []
        joins = {k: v[-1] for k, v in _kv(a.set_join, "--set-join").items()}
        bases = {k: v[-1] for k, v in _kv(a.set_coordinates, "--set-coordinates").items()}
        filts = {k: v[-1] for k, v in _kv(a.set_filter, "--set-filter").items()}
        carry = _kv(a.set_col, "--set-col")
        sets, inputs = [], [a.units] + [x for x in (a.catalogue, a.placement, a.protein_ids, a.confounders, a.sampling) if x]
        for name, paths in _kv(a.set, "--set").items():
            if not F.ID_RE.match(name):
                raise PC.PortError("set name %r is not an id" % name)
            keys, extra = read_set(name, paths[-1], joins.get(name, "copy_id"), bases.get(name, ""), filts.get(name, ""), carry.get(name, []))
            sets.append((name, keys, extra))
            inputs.append(paths[-1])
        if any(j == "interval" for j in joins.values()) and not cat:
            raise PC.PortError("an interval join needs --catalogue (the intervals of the copies)")
        tg, scheme = None, ""
        if a.tree_groups:
            rows_tg, cols_tg, prov_tg, _ = K.read_tsv(a.tree_groups, with_meta=True)
            if a.scheme_col:
                scheme = PC.one_scheme(rows_tg, a.scheme_col)
            else:
                scheme = str(((prov_tg or {}).get("parameters") or {}).get("gfcgraph_version") or "not recorded")
            tg = {r["copy_id"]: r for r in rows_tg}
            inputs.append(a.tree_groups)
        pl = None
        if a.placement:
            pr, pc, _, _ = K.read_tsv(a.placement, with_meta=True)
            miss = [c for c in ("copy_id", "placed_margin", "above_floor", "placement_state") if c not in pc]
            if miss:
                raise PC.PortError("%s: placement table needs copy_id, placed_margin, above_floor, placement_state (missing %s)" % (a.placement, ", ".join(miss)))
            pl = {r["copy_id"]: r for r in pr}
        prot = read_protein_ids(a.protein_ids) if a.protein_ids else None
        declared, dcols = PC.declared_confounders(a.confounders)
    except (PC.PortError, F.FamilyError, OSError) as e:
        return F._fail(e)
    rows, members, unmatched = build(units, cat, sets, tg, pl, prot)
    setnames = [s[0] for s in sets]
    ctx = PC.context_from_args(a, rows)
    conf = PC.attach_confounders(rows, ctx, declared, dcols)
    S = F.Step(a.out, "repertoire", a.guard_config, seeded, inputs + ctx.inputs,
               dict(sets={s: dict(join=joins.get(s, "copy_id"), coordinates=bases.get(s, ""), filter=filts.get(s, "")) for s in setnames}, tree_group_scheme=scheme))
    S.ask([r["copy_id"] for r in rows])
    for r in rows:
        r.update(S.page.identity(r["copy_id"]))
    head = PC.standard_header({r["haplotype"] for r in rows}, a, dcols, ["tree-group scheme: %s" % (scheme or "no tree-group table"),
                                                                          "sets are joined by copy id or exact interval only; reasons come from states, never from labels"])
    setcols = []
    for s in setnames:
        setcols.append("in_set:" + s)
        setcols += ["set:%s:%s" % (s, c) for c in carry.get(s, [])]
    cols = ["crosswalk_id", "copy_id", "unit_ids", "in_unit", "haplotype", "contig", "start0", "end", "strand", "layer", "in_catalogue", "tree_group", "group_kind",
            "placement_tier", "placement_tier_text", "has_protein_record"] + setcols + ["reason_absent_from_set"] + conf + WG.IDENTITY_COLS
    S.write("repertoire_crosswalk.tsv", rows, cols, head + ["crosswalk_id is stable for this input set (order: rows of the first set, then haplotype, contig, start)"])
    S.write("repertoire_counts.tsv", counts(rows, members, unmatched, setnames), COUNT_COLS, head)
    S.write("repertoire_nesting.tsv", nesting(rows, setnames), NEST_COLS, head + ["containment of the unit and the declared sets (copy ids)"])
    S.write("repertoire_stratified.tsv", PC.raw_and_stratified(rows, "haplotype", "placement_tier", conf, a.confounder_bins, lambda r: r["placement_tier"] in GROUPED),
            PC.RS_COLS, head + ["outcome = placement tier; T1-T3 counted as resolved, the rest in n_unresolved_in_group"])
    S.write("repertoire_confounder_association.tsv", PC.association(rows, "placement_tier", conf), PC.ASSOC_COLS, head)
    S.finish()
    print("repertoire: %d copies (%d in the unit); sets %s" % (len(rows), sum(1 for r in rows if r["in_unit"]), ", ".join("%s %d" % (s, len(members[s])) for s in setnames)))
    return 0


def add_commands(sub, common):
    s = common(sub.add_parser("repertoire", help="reconcile a declared unit with declared copy sets: crosswalk, placement tiers, counts, nesting"))
    s.add_argument("--units", required=True)
    s.add_argument("--catalogue", default="", help="catalogue.tsv of the family run (intervals; needed for an interval join and the confounders)")
    s.add_argument("--set", action="append", help="NAME=TABLE: a declared copy set (repeat)")
    s.add_argument("--set-join", action="append", help="NAME=copy_id|interval (default copy_id)")
    s.add_argument("--set-coordinates", action="append", help="NAME=<base> of an interval set ('1-based closed' or '0-based half-open') when the table does not state it")
    s.add_argument("--set-filter", action="append", help="NAME=COLUMN=VALUE: keep the rows of one value")
    s.add_argument("--set-col", action="append", help="NAME=COLUMN: carry this column of the set (repeat)")
    s.add_argument("--tree-groups", default="", help="tree_groups.tsv (copy_id, tree_group, group_kind, assignment_state / state); one scheme")
    s.add_argument("--scheme-col", default="")
    s.add_argument("--placement", default="", help="copy_id, placed_margin, above_floor, placement_state (similarity placement of copies without a tree group)")
    s.add_argument("--protein-ids", default="", help="FASTA or id list of the protein records")
    PC.add_context_args(s)
    s.set_defaults(func=cmd_repertoire, guarded_by_step=True)
    return [s]

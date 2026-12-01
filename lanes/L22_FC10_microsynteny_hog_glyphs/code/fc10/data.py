"""Order F-C10, data layer: plot-ready tables of one family and one locus pair.

Biological tables never hold a colour or a figure label: those live in the legend lookup (legend.py side: `group_legend`).
Every group id is read from a versioned assignment file that is named in the table; a copy without a supported assignment
gets an explicit status and is never placed in a group. Nothing is inferred here: no tree is built, no group is made."""
import os, re, glob, gzip, colorsys
import numpy as np, pandas as pd
from . import config as C

PRIMARY_LEVEL = "N12"            # DECIDED (author 2026-11-29): Gar-Mac ancestor is the primary comparative level
REGION_GAP = 500_000             # existing gap rule of the cluster calls (>= 3 members, gap <= 500 kb); reused, not new
REGION_MIN = 3
NEIGHBOUR_REACH = 1_000_000      # PROPOSAL: one-to-one neighbours looked at around a region to find the corresponding locus
OTO_WINDOW = "W5"                # the +-5 gene window of the one-to-one analysis (the middle of its three windows)

PLOT_COLUMNS = ["family", "locus_pair_id", "role", "species", "assembly", "haplotype", "chromosome", "start", "end", "strand",
                "copy_id", "gene_id", "description", "broad_family_id", "physical_locus_id", "copy_status", "copy_class", "membership_state",
                "group_id", "group_kind", "taxonomic_level", "group_root_node_id", "node_cut_support", "group_stability",
                "assignment_status", "assignment_note", "subset_id", "scheme", "assignment_file", "assignment_run", "assignment_run_kind",
                "locus_match_id", "synteny_evidence", "dna_anchor_evidence", "link_type", "source_version"]
# 2026-12-01: columns added after the earlier ones (the earlier columns keep their order and content)
NEW_COLUMNS = ["group_residual", "group_kind_source", "group_flags", "assignment_state", "reason_code", "reason_text", "discovery_source", "orthogroup", "fallbacks"]
PLOT_COLUMNS = PLOT_COLUMNS + NEW_COLUMNS


def read_tsv(path, **kw):
    return pd.read_csv(path, sep="\t", comment="#", low_memory=False, **kw)


# ------------------------------------------------------------------ genes of the annotation (physical layer)
def load_genes(p, hap):
    """LiftOn protein-coding genes: chrom, start, end, strand, gid, base, desc. A .tsv path is read as it is (fixtures)."""
    path = p[f"genes_{hap}"]
    if ("genes", hap) in p.setdefault("_cache", {}):
        return p["_cache"][("genes", hap)]
    d = _load_genes(p, hap, path); p["_cache"][("genes", hap)] = d
    return d


def _load_genes(p, hap, path):
    if path.endswith(".tsv"):
        return read_tsv(path).fillna({"desc": ""})
    os.makedirs(p["gene_cache"], exist_ok=True)
    st = os.stat(path); cache = os.path.join(p["gene_cache"], f"genes_{hap}_{st.st_size}_{int(st.st_mtime)}.tsv")
    if os.path.exists(cache):
        return read_tsv(cache).fillna({"desc": ""})
    rows = []
    with open(path, encoding="utf-8") as f:
        for l in f:
            if l.startswith("#"):
                continue
            c = l.rstrip("\n").split("\t")
            if len(c) < 9 or c[2] != "gene":
                continue
            gid = re.search(r"ID=gene-([^;]+)", c[8]); desc = re.search(r"description=([^;]+)", c[8])
            if gid:
                rows.append((c[0], int(c[3]), int(c[4]), c[6], gid.group(1), re.sub(r"_\d+$", "", gid.group(1)), (desc.group(1) if desc else "").replace("%2C", ",")))
    d = pd.DataFrame(rows, columns="chrom start end strand gid base desc".split()).sort_values(["chrom", "start"]).reset_index(drop=True)
    d.to_csv(cache, sep="\t", index=False)
    return d


# ------------------------------------------------------------------ catalogue
def load_catalogue(p):
    """one row per physical copy of the broad repertoire (all membership states), with its physical locus id and tree subset"""
    c = read_tsv(p["catalogue"])
    if os.path.exists(p["nodes"]):
        n = read_tsv(p["nodes"]); n = n[n.copy_id.notna()].drop_duplicates("copy_id").set_index("copy_id")
        c["physical_locus_id"] = c.copy_id.map(n["locus"]) if "locus" in n else ""
    else:
        c["physical_locus_id"] = ""
    if os.path.exists(p["leaf_map"]):
        lm = read_tsv(p["leaf_map"]); lm = lm[lm.copy_id.notna()]
        c["subset_id"] = c.copy_id.map(lm.groupby("copy_id").subset_id.agg(lambda s: ";".join(sorted(set(s)))))
    else:
        c["subset_id"] = np.nan
    for k in ("physical_locus_id", "subset_id", "description", "gene_id", "orthogroup", "reasons", "seq_id"):
        if k not in c:
            c[k] = ""
        c[k] = c[k].fillna("")
    c["plotted"] = c.membership_state.isin(["supported", "candidate"])
    return c


# ------------------------------------------------------------------ assignments (versioned files of the tree lane)
def assignment_runs(p):
    """the files that give groups. Rule: the run of record is the folder named in p['assignment_run'], or else the newest folder
    of the assignment root that is not a test / diagnostic folder (config.TEST_RUN_PREFIXES). Subsets that the run of record
    does not hold are taken from the per-subset test runs made after the node fix (B4fix_<subset>), and say so."""
    fam = p["family"]; root = p["assignment_root"]; seen = set(); rec = []; tests = []
    for f in sorted(glob.glob(os.path.join(root, "*", f"B4_copies_{fam}.tsv"))):
        k = os.path.normcase(os.path.abspath(f))
        if k in seen:
            continue
        seen.add(k); name = os.path.basename(os.path.dirname(f))
        if p.get("assignment_run"):
            (rec if name == p["assignment_run"] else tests).append((name, f))
        elif name.startswith(C.TEST_RUN_PREFIXES):
            tests.append((name, f))
        else:
            rec.append((name, f))
    rec.sort(key=lambda x: (os.path.exists(os.path.join(os.path.dirname(x[1]), f"B4_group_provenance_{fam}.tsv")), os.path.getmtime(x[1]))); rec = rec[-1:]   # 2026-12-01: newest run WITH the provenance table first, else newest
    tests = [] if p.get("of_record") else [t for t in tests if t[0].startswith("B4fix_") and os.path.getsize(t[1]) > 0]      # V01: a run of record is never completed from test runs
    return [(n, "run of record", f) for n, f in rec] + [(n, "test run after the node fix (not the run of record)", f) for n, f in tests]


def _support(folder, fam):
    """member set -> stability scores of the group, from the stability table of the same run"""
    f = os.path.join(folder, f"B4_stability_groups_{fam}.tsv"); out = {}
    if os.path.exists(f):
        s = read_tsv(f)
        for r in s.itertuples():
            key = (r.subset_id, str(r.level), frozenset(str(r.members).split(";")))
            out[key] = f"member set {r.state}: overall {r.overall_score}, root {r.root_score}, topology {r.topology_score}, taxon panel {r.panel_score}, repertoire {r.repertoire_score}"
    return out


def _provenance(folder, fam, d, run):
    """(subset_id, level, group) -> row of B4_group_provenance_<FAM>.tsv (L08, 2026-12-01), read as text. Join keys: the group of
    B4_copies at its primary level, and column group_<L> at another level L. Returns (dict, log line). Absent file: empty dict and
    the log says so (earlier runs). A provenance row whose key is not in B4_copies is counted and named in the log, never used."""
    fp = os.path.join(folder, f"B4_group_provenance_{fam}.tsv")
    if not os.path.exists(fp):
        return {}, f"provenance {fam} | run {run}: B4_group_provenance_{fam}.tsv ABSENT (run made before the 2026-12-01 B4 code); group_root_node_id and node_cut_support keep the earlier text"
    pv = read_tsv(fp, dtype=str, keep_default_na=False)
    keys = {(str(s), str(l), str(g)) for s, l, g in zip(d.subset_id, d.level, d.group) if not pd.isna(g) and str(g) not in ("", "NOT_ASSESSABLE")}
    for col in [c for c in d.columns if c.startswith("group_") and c != "group_stability"]:
        for s, g in zip(d.subset_id.astype(str), d[col]):
            if not pd.isna(g) and str(g) not in ("", "NOT_ASSESSABLE"):
                keys.add((s, col[len("group_"):], str(g)))
    prov = {}; bad = []; dup = 0
    for r in pv.itertuples(index=False):
        k = (r.subset_id, r.level, r.group)
        if k not in keys:
            bad.append(k)
        elif k in prov:
            dup += 1
        else:
            prov[k] = r
    msg = (f"provenance {fam} | run {run}: {len(pv)} rows read from {fp}; {len(prov)} joined to B4_copies; {len(bad)} NOT joined (subset, level, group not in B4_copies)"
           + (": " + "; ".join("|".join(k) for k in bad[:10]) + (" ..." if len(bad) > 10 else "") if bad else "") + (f"; {dup} duplicate key rows not used (first row kept)" if dup else ""))
    return prov, msg


def _residual_fallback(p, fam, run, has_column):
    """set of (subset_id, level, copy_id) in residual groups, from the list the tree lane wrote for the CHECK runs. Used only when
    the run has no group_kind / group_flags column AND is a check run (the list belongs to those runs). Returns (set or None, log line)."""
    f = p.get("residual_copies", C.SCHEMA["residual_copies_fallback"])
    if has_column:
        return None, f"residual kind {fam} | run {run}: read from the column(s) {C.SCHEMA['columns']['group_kind']} / {C.SCHEMA['columns']['group_flags']} of B4_copies"
    if not (str(run).startswith("L14_CHECK_") or p.get("residual_copies")) or not f or not os.path.exists(f):
        return None, f"residual kind {fam} | run {run}: column absent and no residual-copies list applies to this run: residual kind NOT RECORDED (groups drawn without the residual mark; counted in the audit)"
    t = read_tsv(f, dtype=str, keep_default_na=False); t = t[t.family == fam]
    return {(a, b, c) for a, b, c in zip(t.subset_id, t.level, t.copy_id)}, f"residual kind {fam} | run {run}: FALLBACK, column absent; {len(t)} copy rows read from {f}"


def load_assignments(p):
    """one row per catalogue copy that an assignment file holds. Status vocabulary: config.STATUS.
    Provenance (2026-12-01): when the run folder holds B4_group_provenance_<FAM>.tsv, group_root_node_id and node_cut_support are
    filled from it; otherwise they keep the earlier text. One line per run folder goes to p['run_log'] and is printed."""
    fam = p["family"]; rows = []; have = set(); log = p.setdefault("run_log", []); copy_states = None
    for run, kind, f in assignment_runs(p):
        d = read_tsv(f)
        if d.empty:
            continue
        folder = os.path.dirname(f); ver = C.version_of(f); sup = _support(folder, fam)
        prov, msg = _provenance(folder, fam, d, run); log.append(msg); print(msg, flush=True)
        na = set()
        fa = os.path.join(folder, f"B4_level_assessability_{fam}.tsv")
        if os.path.exists(fa):
            a = read_tsv(fa)
            a = a[a.configuration.astype(str).str.contains("the tree as delivered", regex=False) & (a.level_requested == PRIMARY_LEVEL) & (a.state == "NOT_ASSESSABLE")]
            na = set(a.subset_id)
        d = d.drop_duplicates(["subset_id", "copy_id"]); members = d[d.group.notna() & (d.group != "")].groupby(["subset_id", "group"]).copy_id.agg(frozenset).to_dict()
        SC = C.SCHEMA["columns"]; has = {k: (v in d.columns) for k, v in SC.items()}; resid, rmsg = _residual_fallback(p, fam, run, has["group_kind"] or has["group_flags"])
        p.setdefault("schema_log", []).append(rmsg + " | columns of the config block found in B4_copies: " + (", ".join(v for k, v in SC.items() if has[k]) or "none"))
        for r in d.itertuples():
            if kind != "run of record" and r.subset_id in have:
                continue
            g = "" if pd.isna(r.group) else str(r.group); lev = str(r.level); note = ""
            if r.subset_id in na or lev != PRIMARY_LEVEL or g == "NOT_ASSESSABLE":
                status = "level_not_assessable"; note = f"primary level {PRIMARY_LEVEL} is not a node of the species tree pruned to the taxa of this subset tree"; g = ""
            elif r.state == "assigned" and g:
                status = "residual_singleton" if len(members[(r.subset_id, g)]) == 1 else "assigned"
            elif r.state == "unresolved_by_root":
                status = "unresolved_by_root"; g = ""
            elif r.state == "excluded_interval":
                status = "excluded_interval"; g = ""
            elif r.state in ("residual_clade", "residual_singleton"):
                status = r.state
            else:
                status = "unresolved"; note = f"state in the assignment file: {r.state}"; g = ""
            ncs = sup.get((r.subset_id, lev, members.get((r.subset_id, g), frozenset())), "") if g else ""
            grn = f"species-tree node {lev}; gene-tree node not written by the run (group defined over every root)" if g else ""
            pr = prov.get((str(r.subset_id), lev, g)) if g else None
            if pr is not None:                                  # 2026-12-01: node and branch support from the provenance table; the stability text is kept after it
                grn = pr.gene_tree_node_id
                ncs = f"SH-aLRT {pr.SH_aLRT} / UFBoot {pr.UFBoot} ({pr.meets_high_confidence})" + (f"; {ncs}" if ncs else "")
            raw = {k: ("" if (not has[k] or pd.isna(getattr(r, SC[k]))) else str(getattr(r, SC[k]))) for k in SC}; fb = []
            if has["assignment_state"] and raw["assignment_state"]:          # the state column of the run decides, through the vocabulary of the config block
                status2 = C.SCHEMA["state_values"].get(raw["assignment_state"].strip().lower(), "state_not_in_vocabulary")
                if status2 == "assigned" and not g:
                    status2 = "state_not_in_vocabulary"
                if status2 == "unresolved":                         # the cause column names the kind; else the kind read from the earlier columns is kept
                    status2 = C.SCHEMA["cause_values"].get(raw.get("assignment_cause", "").strip().lower(), status if status in ("unresolved_by_root", "level_not_assessable", "unresolved") else "unresolved")
                if status2 != "assigned" or status not in ("assigned", "residual_singleton"):
                    status = status2
                if status not in ("assigned", "residual_singleton"):
                    g = ""
            elif not has["assignment_state"]:
                fb.append("assignment_state: column absent, state read from column state")
            if raw["assignment_state"].strip().lower() == "leaf_excluded_from_assignment" and "excluded_assembly_interval" not in raw["reason_code"]:
                status = "excluded_from_assignment"; g = ""            # V04: the masked-interval words only for that recorded reason
            if status in ("assigned", "residual_singleton"):          # V02: the residual kind is read BEFORE the member count
                if has["group_kind"] or has["group_flags"]:
                    toks = {t.strip().lower() for t in (raw["group_kind"] + ";" + raw["group_flags"]).replace(",", ";").split(";") if t.strip()}
                    res = "yes" if toks & set(C.SCHEMA["residual_values"]) else "no"
                elif resid is not None:
                    res = "yes" if (str(r.subset_id), lev, str(r.copy_id)) in resid else "no"; fb.append("group_kind: column absent, residual groups read from the residual-copies list of the check run")
                else:
                    res = "not_recorded"; fb.append("group_kind: column absent and no residual list for this run (residual kind not recorded)")
                if res == "yes":
                    status = "assigned_residual"
                elif has["group_kind"] and raw["group_kind"].strip().lower() in ("singleton", "hog"):
                    status = "residual_singleton" if raw["group_kind"].strip().lower() == "singleton" else "assigned"
            else:
                res = ""
            rows.append(dict(group_residual=res, group_kind_source=raw["group_kind"], group_flags=raw["group_flags"], reason_code_run=raw["reason_code"], discovery_source_run=raw["discovery_source"],
                             fallbacks_run="; ".join(fb), copy_id=r.copy_id, subset_id=r.subset_id, scheme=r.scheme, taxonomic_level=lev, assignment_status=status, group_id=g,
                             group_kind=("HOG" if str(r.scheme).startswith("MLREC") else "clade") if g else "",
                             group_stability="" if pd.isna(r.group_stability) else r.group_stability,
                             node_cut_support=ncs,
                             group_root_node_id=grn,
                             assignment_note=note, assignment_file=f, assignment_version=ver, assignment_run=run, assignment_run_kind=kind))
        if kind == "run of record":
            have |= set(d.subset_id)
            fs = os.path.join(folder, C.SCHEMA["copy_states_table"].format(fam=fam))
            if os.path.exists(fs):
                copy_states = read_tsv(fs, dtype=str, keep_default_na=False).drop_duplicates("copy_id").set_index("copy_id")
                p.setdefault("schema_log", []).append(f"copy states {fam} | run {run}: {len(copy_states)} rows read from {fs} (B4_copy_states: state, reason and discovery source of every catalogue copy)")
            else:
                p.setdefault("schema_log", []).append(f"copy states {fam} | run {run}: {os.path.basename(fs)} ABSENT: reasons and discovery routes of copies outside the trees come from the catalogue (fallback)")
    a = pd.DataFrame(rows, columns=["copy_id", "subset_id", "scheme", "taxonomic_level", "assignment_status", "group_id", "group_kind", "group_stability", "node_cut_support",
                                    "group_root_node_id", "assignment_note", "assignment_file", "assignment_version", "assignment_run", "assignment_run_kind",
                                    "group_residual", "group_kind_source", "group_flags", "reason_code_run", "discovery_source_run", "fallbacks_run"])
    if copy_states is not None:
        p["copy_states_source"] = "per-copy states table of the assignment run"
    elif p.get("copy_states_from"):                          # V06: the current per-copy record of the assignment code, read from another run folder (named in the footer)
        fs = os.path.join(p["assignment_root"], p["copy_states_from"], C.SCHEMA["copy_states_table"].format(fam=fam))
        if os.path.exists(fs):
            copy_states = read_tsv(fs, dtype=str, keep_default_na=False).drop_duplicates("copy_id").set_index("copy_id"); p["copy_states_source"] = f"per-copy states table of {p['copy_states_from']} (not the run that gives the groups)"
            p.setdefault("schema_log", []).append(f"copy states {fam}: {len(copy_states)} rows read from {fs} (requested with copy_states_from; reasons, states of copies outside the trees and discovery sources)")
    p.setdefault("copy_states_source", "catalogue text of 29 Nov (fallback)")
    a.attrs["copy_states"] = copy_states
    dup = a[a.duplicated("copy_id", keep=False)]
    for cid, d in dup.groupby("copy_id"):                      # a copy in two subset trees: kept only if they agree, else unresolved
        if d.group_id.nunique() > 1 or d.assignment_status.nunique() > 1:
            a.loc[a.copy_id == cid, ["assignment_status", "group_id", "group_kind", "assignment_note"]] = ["unresolved", "", "", "different groups in two subset trees: " + ";".join(d.subset_id)]
    out = a.drop_duplicates("copy_id").reset_index(drop=True); out.attrs["copy_states"] = copy_states
    return out


def annotate(cat, asg):
    """catalogue x assignments -> one row per catalogue copy with an explicit assignment status (never a silent group)"""
    states = asg.attrs.get("copy_states") if hasattr(asg, "attrs") else None
    c = cat.rename(columns={"subset_id": "subset_of_tree_input"}).merge(asg, on="copy_id", how="left")
    c["subset_id"] = c["subset_id"].where(c["subset_id"].notna() & (c["subset_id"] != ""), c.get("subset_of_tree_input", ""))
    no = c.assignment_status.isna()
    tin = c.tree_state.astype(str) == "tree_input"
    c.loc[no & tin, "assignment_status"] = "assignment_pending"
    c.loc[no & tin, "assignment_note"] = "copy is in a subset tree input; no assignment file holds it yet"
    el = c.get("eligible", pd.Series(False, index=c.index)).astype(str).str.lower().isin(["true", "1"])
    c.loc[no & ~tin & ~el, "assignment_status"] = "not_tree_eligible"
    c.loc[no & ~tin & el, "assignment_status"] = "not_in_a_tree"
    c.loc[no & ~tin, "assignment_note"] = c.loc[no & ~tin, "reasons"].astype(str)
    ex = c.get("excluded", pd.Series(False, index=c.index)).astype(str).str.lower().isin(["true", "1"])
    c.loc[ex, ["assignment_status", "group_id", "group_kind"]] = ["excluded_interval", "", ""]
    keep_x = None
    for k in ("group_id", "group_kind", "taxonomic_level", "group_root_node_id", "node_cut_support", "group_stability", "assignment_note", "scheme", "assignment_file",
              "assignment_version", "assignment_run", "assignment_run_kind", "subset_id", "group_residual", "group_kind_source", "group_flags", "reason_code_run",
              "discovery_source_run", "fallbacks_run"):
        if k not in c:
            c[k] = ""
        c[k] = c[k].fillna("")
    if states is not None:                                   # the per-copy companion table of the run: state of the copies outside the trees, reason and route of every copy
        SCc = C.SCHEMA["columns"]; inx = c.copy_id.isin(states.index).to_numpy(); look = lambda col: c.copy_id.map(states[col]).fillna("") if col in states.columns else pd.Series("", index=c.index)
        raw_st = look(SCc["assignment_state"]).str.strip().str.lower(); raw_rc = look(SCc["reason_code"])
        st2 = raw_st.map(lambda v: C.SCHEMA["state_values"].get(v, "state_not_in_vocabulary") if v else "")
        st2 = st2.where(~((raw_st == "leaf_excluded_from_assignment") & ~raw_rc.str.contains("excluded_assembly_interval")), "excluded_from_assignment")
        m = no.to_numpy() & inx & (st2 != "").to_numpy() & ~st2.isin(["assigned"]).to_numpy()
        c.loc[m, "assignment_status"] = st2[m]
        c["reason_code_run"] = np.where((c.reason_code_run == "") & inx, look(SCc["reason_code"]), c.reason_code_run)
        c["discovery_source_run"] = np.where((c.discovery_source_run == "") & inx, look(SCc["discovery_source"]), c.discovery_source_run)
    c = _reasons_and_routes(c)
    bad = c[c.assignment_status.isin(C.GROUPED) & ((c.group_id == "") | (c.assignment_file == ""))]
    if len(bad):
        raise ValueError(f"{len(bad)} copies are 'assigned' without a group id or an assignment file: {list(bad.copy_id[:5])}")
    return c


def check_run_of_record(p):
    """V01: the reasons (list of texts; empty = accepted) why the run named in p['assignment_run'] cannot be declared the run of record"""
    import json
    name = str(p.get("assignment_run") or ""); fam = p["family"]; why = []
    if not name or name != name.strip():
        return [f"no run named, or the name has leading / trailing spaces ('{name}')"]
    if C.run_is_refused_as_record(name) or name.lower().startswith(tuple(x.lower() for x in C.NEVER_OF_RECORD)):
        why.append(f"'{name}' is a check run, a test run or a run of earlier code")
    folder = os.path.join(p["assignment_root"], name); f = os.path.join(folder, f"B4_copies_{fam}.tsv")
    if not os.path.isdir(folder) or name not in os.listdir(p["assignment_root"]) or not os.path.exists(f):
        return why + [f"no folder '{name}' with B4_copies_{fam}.tsv under {p['assignment_root']}"]
    ri = os.path.join(folder, f"B4_run_info_{fam}.json"); ver = ""
    try:
        ver = str(json.load(open(ri, encoding="utf-8")).get("gfcgraph_version", ""))
        ok = tuple(int(x) for x in ver.split(".")[:3]) >= C.MIN_GFCGRAPH_OF_RECORD
    except Exception:
        ok = False
    if not ok:
        why.append(f"B4_run_info_{fam}.json does not give gfcgraph_version >= {'.'.join(map(str, C.MIN_GFCGRAPH_OF_RECORD))} (found '{ver}')")
    cols = list(read_tsv(f, nrows=0).columns); SC = C.SCHEMA["columns"]
    miss = [SC[k] for k in ("group_kind", "assignment_state") if SC[k] not in cols]
    if miss:
        why.append(f"B4_copies_{fam}.tsv has no column " + " / ".join(miss))
    if not os.path.exists(os.path.join(folder, C.SCHEMA["copy_states_table"].format(fam=fam))):
        why.append(C.SCHEMA["copy_states_table"].format(fam=fam) + " is absent")
    return why


def reason_code_of(text):
    """fallback only: code of a reason TEXT written by the pipeline (catalogue column `reasons`), by the prefixes of the config block"""
    t = str(text).strip()
    if not t:
        return "nr"
    parts = []; depth = 0; cur = ""                          # V05: split on ';' only outside parentheses
    for ch in t:
        depth += ch == "("; depth -= (ch == ")" and depth > 0)
        if ch == ";" and depth == 0:
            parts.append(cur); cur = ""
        else:
            cur += ch
    parts = [x.strip() for x in parts + [cur] if x.strip()]; codes = []
    for x in parts:
        for pre, code in C.SCHEMA["reason_fallback"]:
            if x.lower().startswith(pre):
                codes.append(code); break
        else:
            codes.append("ot")
    return "+".join(dict.fromkeys(codes))


def _reasons_and_routes(c):
    """reason_code (copies not in a tree), discovery_source (every copy), assignment_state (final class), orthogroup, fallbacks.
    Source order: column of the run's copy table, column of the catalogue, documented fallback. Never from the sequence."""
    SC = C.SCHEMA["columns"]; fb = [[x] if x else [] for x in c.fallbacks_run.astype(str)]
    not_tree = c.assignment_status.isin(["not_tree_eligible", "not_in_a_tree", "excluded_from_assignment"]).to_numpy()
    cat_rc = c[SC["reason_code"]].fillna("").astype(str) if SC["reason_code"] in c.columns else None
    cat_ds = c[SC["discovery_source"]].fillna("").astype(str) if SC["discovery_source"] in c.columns else None
    fcol = C.SCHEMA["discovery_fallback_column"]; rc = []; ds = []
    reasons = c.reasons.fillna("").astype(str) if "reasons" in c.columns else pd.Series("", index=c.index)
    fvals = c[fcol].fillna("").astype(str) if fcol in c.columns else pd.Series("", index=c.index)
    for i, (run_rc, run_ds, txt, fv) in enumerate(zip(c.reason_code_run.astype(str), c.discovery_source_run.astype(str), reasons, fvals)):
        code = run_rc or (cat_rc.iloc[i] if cat_rc is not None else "")
        if not_tree[i] and not code:
            code = reason_code_of(txt); fb[i].append("reason_code: column absent, code from the text of catalogue column reasons")
        if code:                                                # values of the upstream table -> the two-letter codes of the figure
            code = "+".join(dict.fromkeys(C.SCHEMA["reason_long"].get(t.strip().lower(), t.strip() if t.strip() in C.REASON_CODES else "ot") for t in code.replace("+", ";").split(";") if t.strip()))
        rc.append(code if not_tree[i] else "")
        route = run_ds or (cat_ds.iloc[i] if cat_ds is not None else "")
        if route:
            toks = [t.strip() for t in route.replace(",", ";").split(";") if t.strip()]
        else:
            toks = [t.strip() for t in fv.split(";") if t.strip()]
            fb[i].append(f"discovery_source: column absent, routes from catalogue column {fcol}")
        known = set(C.DISCOVERY_CODES)
        ds.append(";".join(dict.fromkeys(t if t in known else C.SCHEMA["discovery_tokens"].get(t.lower(), "?") for t in toks)))
    c["reason_code"] = rc; c["reason_text"] = np.where(not_tree, reasons, ""); c["discovery_source"] = ds
    c["assignment_state"] = c.assignment_status.map(C.STATE_CLASS).fillna("state not in the vocabulary")
    og = C.SCHEMA["orthogroup_column"]; c["orthogroup"] = c[og].fillna("").astype(str) if og in c.columns else ""
    c["fallbacks"] = ["; ".join(x) for x in fb]
    return c


# ------------------------------------------------------------------ legend lookup (colour + short label; separate from biology)
_CURATED = ["#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02", "#a6761d", "#1f78b4", "#b2182b", "#35978f", "#c51b7d", "#4d4d4d",
            "#fb8072", "#80b1d3", "#bc80bd", "#b3de69"]


def _colour(i):
    if i < len(_CURATED):
        return _CURATED[i]
    j = i - len(_CURATED); h = (0.11 + j * 0.61803398875) % 1.0; tier = (j // 7) % 3
    r, g, b = colorsys.hls_to_rgb(h, (0.42, 0.60, 0.33)[tier], (0.70, 0.55, 0.85)[tier])
    return "#%02x%02x%02x" % (round(r * 255), round(g * 255), round(b * 255))


def group_legend(p, ann, write=True):
    """stable lookup group id -> short label (H1.. for groups cut at a species-tree node by reconciliation, C1.. for ordinary
    clades) and colour. The file is kept between runs: a group keeps its label and colour, new groups are appended."""
    fam = p["family"]; path = os.path.join(p["results"], "legend", f"LEGEND_groups_{fam}.tsv")
    cols = ["group_id", "short_label", "group_kind", "taxonomic_level", "level_reader_name", "colour_hex", "subset_id", "scheme", "assignment_version", "first_seen"]
    old = pd.read_csv(path, sep="	", skiprows=1, dtype=str).fillna("") if os.path.exists(path) else pd.DataFrame(columns=cols)      # colours start with #: no comment character here
    g = ann[(ann.group_id != "") & ann.assignment_status.isin(["assigned", "assigned_residual", "residual_singleton", "residual_clade"])].drop_duplicates("group_id").sort_values(["subset_id", "group_id"])
    used = set(old.colour_hex); n = {"HOG": 0, "clade": 0}
    for k, pre in (("HOG", "H"), ("clade", "C")):
        x = old[old.group_kind == k].short_label.str[1:]
        n[k] = int(x.astype(int).max()) if len(x) else 0
    new = []; ci = 0
    for r in g[~g.group_id.isin(set(old.group_id))].itertuples():
        while _colour(ci) in used:
            ci += 1
        col = _colour(ci); used.add(col); n[r.group_kind] += 1
        new.append(dict(group_id=r.group_id, short_label=("H" if r.group_kind == "HOG" else "C") + str(n[r.group_kind]), group_kind=r.group_kind, taxonomic_level=r.taxonomic_level,
                        level_reader_name=C.LEVEL_NAME.get(r.taxonomic_level, "stated ancestral level"), colour_hex=col, subset_id=r.subset_id, scheme=r.scheme,
                        assignment_version=r.assignment_version, first_seen=C.DATE))
    leg = pd.concat([old, pd.DataFrame(new, columns=cols)], ignore_index=True) if new else old
    if write and (new or not os.path.exists(path)):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w", encoding="utf-8", newline="") as f:
            f.write("# Legend lookup of order F-C10: group id of the assignment files -> short figure label and colour. Not biological data. A group keeps its row between runs.\n")
            leg.to_csv(f, sep="\t", index=False)
    return leg, path


def status_legend():
    return pd.DataFrame([dict(assignment_status=k, reader_words=v[0], glyph=v[1], filled_with_group_colour=v[2]) for k, v in C.STATUS.items()])


# ------------------------------------------------------------------ regions and locus pairs
def regions(ann):
    """physical regions of the plotted copies: same chromosome, neighbouring copies at most REGION_GAP apart"""
    out = []
    for (hap, ch), d in ann[ann.plotted].groupby(["hap", "chrom"]):
        d = d.sort_values("start"); cur = None
        for r in d.itertuples():
            if cur is None or r.start - cur["end"] > REGION_GAP:
                if cur:
                    out.append(cur)
                cur = dict(hap=hap, chrom=ch, start=int(r.start), end=int(r.end), copies=0)
            cur["end"] = max(cur["end"], int(r.end)); cur["copies"] += 1
        out.append(cur)
    return pd.DataFrame(out)


def load_oto(p):
    o = read_tsv(p["oto_pairs"])
    k = f"class_{OTO_WINDOW}"; pk = f"pos_class_{OTO_WINDOW}"
    if os.path.exists(p["oto_position"]):
        q = read_tsv(p["oto_position"]); o = o.merge(q[["gar_id", "mac_id", pk]], on=["gar_id", "mac_id"], how="left")
    elif pk not in o:
        o[pk] = np.where(o[k] == "supported", "position-supported", o[k])
    o["supported"] = (o[k] == "supported") & (o[pk] == "position-supported")
    o["oto_class"] = o[pk].fillna(o[k])
    return o[["gar_id", "mac_id", "gar_chrom", "gar_start", "gar_end", "gar_strand", "mac_chrom", "mac_start", "mac_end", "mac_strand", "supported", "oto_class"]]


def _pad(lo, hi):
    return max(150_000, int(0.12 * (hi - lo)))


def _partner_window(o, a, b, ch, lo, hi):
    """window on haplotype b that holds the one-to-one partners of the neighbours of [lo, hi] on haplotype a (a, b in gar / mac)"""
    n = o[(o[f"{a}_chrom"] == ch) & (o[f"{a}_end"] > lo - NEIGHBOUR_REACH) & (o[f"{a}_start"] < hi + NEIGHBOUR_REACH) & o.supported]
    if len(n) < 3:
        return None
    bch = n[f"{b}_chrom"].mode().iloc[0]; n = n[n[f"{b}_chrom"] == bch]
    inner = n[(n[f"{a}_end"] > lo - 300_000) & (n[f"{a}_start"] < hi + 300_000)]
    use = inner if len(inner) >= 3 else n
    med = use[f"{b}_start"].median(); use = use[(use[f"{b}_start"] - med).abs() <= (hi - lo) + 2_000_000]
    if len(use) < 3:
        return None
    rho = np.corrcoef(use[f"{a}_start"].rank(), use[f"{b}_start"].rank())[0, 1] if use[f"{b}_start"].nunique() > 1 else 1.0
    return dict(chrom=bch, start=int(use[f"{b}_start"].min()), end=int(use[f"{b}_end"].max()), reversed=bool(rho < 0), n_neighbour_pairs=len(use))


def locus_pairs(p, ann, oto):
    """every region with >= REGION_MIN plotted copies, with the corresponding window of the other haplotype found from the
    supported one-to-one pairs of its NEIGHBOURS (never from the family copies, never from group membership)."""
    reg = regions(ann); big = reg[reg.copies >= REGION_MIN].sort_values("copies", ascending=False); rows = []; covered = {"Gar": [], "Mac": []}
    side = {"Gar": "gar", "Mac": "mac"}
    for lead in ("Gar", "Mac"):
        other = "Mac" if lead == "Gar" else "Gar"
        for r in big[big.hap == lead].itertuples():
            if any(ch == r.chrom and s < r.end and e > r.start for ch, s, e in covered[lead]):
                continue
            w = _partner_window(oto, side[lead], side[other], r.chrom, r.start, r.end)
            pa = _pad(r.start, r.end); la = (r.chrom, max(0, r.start - pa), r.end + pa)
            if w is None:
                rows.append(dict(lead=lead, **{f"{lead}_chrom": la[0], f"{lead}_start": la[1], f"{lead}_end": la[2]}, **{f"{other}_chrom": "", f"{other}_start": 0, f"{other}_end": 0},
                                 reversed=False, n_neighbour_pairs=0, state="no corresponding locus found from one-to-one neighbours")); covered[lead].append(la); continue
            m = reg[(reg.hap == other) & (reg.chrom == w["chrom"]) & (reg.start < w["end"] + 200_000) & (reg.end > w["start"] - 200_000)]
            lo = min([w["start"]] + list(m.start)); hi = max([w["end"]] + list(m.end)); cap = 3 * (r.end - r.start) + 1_500_000
            if hi - lo > cap:
                lo, hi = w["start"], w["end"]
            pb = _pad(lo, hi); lb = (w["chrom"], max(0, lo - pb), hi + pb)
            rows.append(dict(lead=lead, **{f"{lead}_chrom": la[0], f"{lead}_start": la[1], f"{lead}_end": la[2]}, **{f"{other}_chrom": lb[0], f"{other}_start": lb[1], f"{other}_end": lb[2]},
                             reversed=w["reversed"], n_neighbour_pairs=w["n_neighbour_pairs"], state="corresponding locus found from one-to-one neighbours"))
            covered[lead].append(la); covered[other].append(lb)
    d = pd.DataFrame(rows)
    if d.empty:
        return d
    pl = ann[ann.plotted]
    for h in ("Gar", "Mac"):
        d[f"{h}_copies"] = [int(((pl.hap == h) & (pl.chrom == r[f"{h}_chrom"]) & (pl.end > r[f"{h}_start"]) & (pl.start < r[f"{h}_end"])).sum()) for _, r in d.iterrows()]
    d = d.sort_values(["Gar_copies", "Mac_copies"], ascending=False).reset_index(drop=True)
    d.insert(0, "locus_pair_id", [f"{p['family']}_P{i + 1:02d}" for i in range(len(d))])
    d["catalogue_version"] = C.version_of(p["catalogue"])
    return d


# ------------------------------------------------------------------ one locus pair
def _in(d, ch, lo, hi, s="start", e="end", c="chrom"):
    return d[(d[c] == ch) & (d[e] > lo) & (d[s] < hi)]


def _label(base, desc):
    """gene symbol (italic) or, for an identifier without a symbol, a shortened description (upright)"""
    if not str(base).startswith(("LOC", "si:", "zgc:", "im:")):
        return str(base), True
    d = str(desc)
    if not d or d.lower().startswith("uncharacterized"):
        return "unchar.", False
    d = re.sub(r"^(protein|probable|putative) ", "", d, flags=re.I)
    if len(d) > 20:
        w = d.split(); d = w[0]
        for x in w[1:]:
            if len(d) + 1 + len(x) > 18:
                break
            d += " " + x
        d = d[:18] + "\u2026"
    return d, False


def build_pair(p, ann, oto, pair, legend):
    """tables of one locus pair: copies (plot table; copies in the windows and copies elsewhere), neighbours, links, sd, outline, meta"""
    fam = p["family"]; pid = pair["locus_pair_id"]; W = {h: (pair[f"{h}_chrom"], int(pair[f"{h}_start"]), int(pair[f"{h}_end"])) for h in ("Gar", "Mac")}
    pl = ann[ann.plotted].copy(); pl["role"] = "elsewhere in the genome"
    for h in ("Gar", "Mac"):
        ix = _in(pl[pl.hap == h], *W[h]).index; pl.loc[ix, "role"] = "in the plotted neighbourhood"
    inw = pl[pl.role == "in the plotted neighbourhood"]
    # ---- neighbours: annotated genes of the windows that are not plotted copies
    nb = []
    for h in ("Gar", "Mac"):
        g = _in(load_genes(p, h), *W[h]); cp = inw[inw.hap == h]; ids = set(cp.gene_id)
        for r in g.itertuples():
            if r.gid in ids or r.base in ids or ((cp.start < r.end) & (cp.end > r.start) & ((np.minimum(cp.end, r.end) - np.maximum(cp.start, r.start)) >= 0.5 * (r.end - r.start))).any():
                continue
            lab, ital = _label(r.base, r.desc)
            nb.append(dict(haplotype=h, chromosome=r.chrom, start=r.start, end=r.end, strand=r.strand, gene_id=r.gid, description=r.desc, label=lab, label_is_symbol=ital,
                           neighbour_class="other gene", inside_cluster_outline=False))
    nb = pd.DataFrame(nb, columns=["haplotype", "chromosome", "start", "end", "strand", "gene_id", "description", "label", "label_is_symbol", "neighbour_class", "inside_cluster_outline"])
    # ---- outline: span of the plotted copies of each window that sit in regions with >= REGION_MIN copies
    reg = regions(ann); outline = []
    for h in ("Gar", "Mac"):
        m = _in(reg[(reg.hap == h) & (reg.copies >= REGION_MIN)], *W[h])
        for r in m.itertuples():
            outline.append(dict(haplotype=h, chromosome=r.chrom, start=r.start, end=r.end, copies=r.copies, what="cluster: neighbouring family copies at most 500 kb apart, 3 or more"))
            ix = nb[(nb.haplotype == h) & (nb.start < r.end) & (nb.end > r.start)].index; nb.loc[ix, "inside_cluster_outline"] = True
    outline = pd.DataFrame(outline, columns=["haplotype", "chromosome", "start", "end", "copies", "what"])
    # ---- links
    def owner(h, ch, s, e):
        c = inw[(inw.hap == h) & (inw.chrom == ch) & (inw.start < e) & (inw.end > s)]
        if len(c):
            return "copy", c.assign(ov=np.minimum(c.end, e) - np.maximum(c.start, s)).sort_values("ov").iloc[-1].copy_id
        n = nb[(nb.haplotype == h) & (nb.chromosome == ch) & (nb.start < e) & (nb.end > s)]
        if len(n):
            return "neighbour", n.assign(ov=np.minimum(n.end, e) - np.maximum(n.start, s)).sort_values("ov").iloc[-1].gene_id
        return "", ""
    links = []
    og = _in(oto, *W["Gar"], s="gar_start", e="gar_end", c="gar_chrom"); om = _in(oto, *W["Mac"], s="mac_start", e="mac_end", c="mac_chrom")
    both = og.index.intersection(om.index)
    for r in oto.loc[og.index.union(om.index)].itertuples():
        kg, ig = owner("Gar", r.gar_chrom, r.gar_start, r.gar_end); km, im = owner("Mac", r.mac_chrom, r.mac_start, r.mac_end)
        drawn = r.Index in both and bool(ig) and bool(im)
        links.append(dict(link_type="one_to_one_supported" if r.supported else "one_to_one_not_supported", evidence=f"one-to-one orthologue pair; class at +-5 genes: {r.oto_class}",
                          gar_kind=kg, gar_id=ig, mac_kind=km, mac_id=im, gar_chrom=r.gar_chrom, gar_mid=(r.gar_start + r.gar_end) / 2, mac_chrom=r.mac_chrom, mac_mid=(r.mac_start + r.mac_end) / 2,
                          in_both_windows=bool(r.Index in both), drawable=drawn, source_version=C.version_of(p["oto_pairs"])))
    if os.path.exists(p["position_edges"]):
        if "pos" not in p.setdefault("_cache", {}):
            e = read_tsv(p["position_edges"]); p["_cache"]["pos"] = e[e.kind == "genespace_pangene"]
        e = p["_cache"]["pos"]
        s2c = pl[pl.seq_id != ""].drop_duplicates("seq_id").set_index("seq_id")
        e = e[e.seq_a.isin(s2c.index) & e.seq_b.isin(s2c.index)]
        deg = pd.concat([e.seq_a, e.seq_b]).value_counts()
        for r in e.itertuples():
            a, b = s2c.loc[r.seq_a], s2c.loc[r.seq_b]
            if a.hap == b.hap:
                continue
            if a.hap == "Mac":
                a, b = b, a
            ina = a.role == "in the plotted neighbourhood"; inb = b.role == "in the plotted neighbourhood"
            if not (ina or inb):
                continue
            amb = deg[r.seq_a] > 1 or deg[r.seq_b] > 1
            links.append(dict(link_type="ambiguous_many" if amb else "gene_based_pair", evidence=f"gene-based synteny (GENESPACE pan-gene row: {r.detail}); partners of the two copies: {deg[r.seq_a]} and {deg[r.seq_b]}",
                              gar_kind="copy", gar_id=a.copy_id, mac_kind="copy", mac_id=b.copy_id, gar_chrom=a.chrom, gar_mid=(a.start + a.end) / 2, mac_chrom=b.chrom, mac_mid=(b.start + b.end) / 2,
                              in_both_windows=bool(ina and inb), drawable=bool(ina and inb), source_version=C.version_of(p["position_edges"])))
    lcols = ["link_id", "locus_pair_id", "link_type", "evidence", "gar_kind", "gar_id", "mac_kind", "mac_id", "gar_chrom", "gar_mid", "mac_chrom", "mac_mid", "in_both_windows", "drawable", "source_version"]
    links = pd.DataFrame(links); links = links.drop_duplicates(["link_type", "gar_id", "mac_id", "gar_mid", "mac_mid"]).reset_index(drop=True) if len(links) else links
    links["locus_pair_id"] = pid; links["link_id"] = [f"{pid}_K{i + 1:03d}" for i in range(len(links))]; links = links.reindex(columns=lcols)
    # neighbour classes from the one-to-one links
    for h, k in (("Gar", "gar"), ("Mac", "mac")):
        x = links[links[f"{k}_kind"] == "neighbour"]
        ok = set(x[(x.link_type == "one_to_one_supported") & x.drawable][f"{k}_id"]); anyl = set(x[f"{k}_id"])
        m = nb.haplotype == h
        nb.loc[m & nb.gene_id.isin(anyl), "neighbour_class"] = "one-to-one partner outside the window or not supported"
        nb.loc[m & nb.gene_id.isin(ok), "neighbour_class"] = "supported one-to-one partner in the window"
    # ---- copies: plot table
    lt = {}
    for r in links.itertuples():
        for kind, i in ((r.gar_kind, r.gar_id), (r.mac_kind, r.mac_id)):
            if kind == "copy":
                lt.setdefault(i, []).append(r.link_type)
    nsup = int(((links.link_type == "one_to_one_supported") & links.drawable & (links.gar_kind == "neighbour") & (links.mac_kind == "neighbour")).sum()) if len(links) else 0
    nany = int((nb[nb.haplotype == "Gar"].neighbour_class != "other gene").sum())
    base_ev = f"locus pair joined by {nsup} supported one-to-one pairs of neighbouring genes ({nany} Cgar neighbours of the window have a one-to-one partner)"
    out = pd.DataFrame(dict(
        family=fam, locus_pair_id=pid, role=pl.role, species=pl.hap.map(C.SPECIES), assembly=C.ASSEMBLY, haplotype=pl.hap, chromosome=pl.chrom, start=pl.start, end=pl.end, strand=pl.strand,
        copy_id=pl.copy_id, gene_id=pl.gene_id, description=pl.description, broad_family_id=fam + " broad repertoire (" + C.version_of(p["catalogue"]) + ")", physical_locus_id=pl.physical_locus_id,
        copy_status=pl.copy_class.map(C.COPY_STATUS).fillna("unannotated"), copy_class=pl.copy_class, membership_state=pl.membership_state,
        group_id=pl.group_id, group_kind=pl.group_kind, taxonomic_level=pl.taxonomic_level, group_root_node_id=pl.group_root_node_id, node_cut_support=pl.node_cut_support,
        group_stability=pl.group_stability, assignment_status=pl.assignment_status, assignment_note=pl.assignment_note, subset_id=pl.subset_id, scheme=pl.scheme,
        assignment_file=pl.assignment_file, assignment_run=pl.assignment_run, assignment_run_kind=pl.assignment_run_kind,
        locus_match_id=np.where(pl.role == "in the plotted neighbourhood", pid, ""),
        synteny_evidence=[("; ".join(sorted(set(lt[c]))) + "; " if c in lt else "no copy-level link; ") + (base_ev if ro == "in the plotted neighbourhood" else "outside the plotted locus pair") for c, ro in zip(pl.copy_id, pl.role)],
        dna_anchor_evidence="not measured for this copy (DNA anchors exist only for the inspected one-to-one pairs)",
        link_type=[";".join(sorted(set(lt[c]))) if c in lt else "none" for c in pl.copy_id],
        source_version="catalogue " + C.version_of(p["catalogue"]) + pl.assignment_version.map(lambda v: "; assignment " + v if v else "; no assignment file"),
        group_residual=pl.group_residual, group_kind_source=pl.group_kind_source, group_flags=pl.group_flags, assignment_state=pl.assignment_state, reason_code=pl.reason_code,
        reason_text=pl.reason_text, discovery_source=pl.discovery_source, orthogroup=pl.orthogroup, fallbacks=pl.fallbacks)).reindex(columns=PLOT_COLUMNS)
    out = out.sort_values(["role", "haplotype", "chromosome", "start"], ascending=[False, True, True, True]).reset_index(drop=True)
    # ---- SD bars
    sd = []
    if os.path.exists(p["sd_copies"]):
        s = read_tsv(p["sd_copies"])
        for h in ("Gar", "Mac"):
            x = _in(s[s.haplotype == h], *W[h])
            sd += [dict(haplotype=h, chromosome=r.chrom, start=r.start, end=r.end, sd_copy_id=r.copy_id, sd_group_id=r.group_id, source_version=C.version_of(p["sd_copies"])) for r in x.itertuples()]
    sd = pd.DataFrame(sd, columns=["haplotype", "chromosome", "start", "end", "sd_copy_id", "sd_group_id", "source_version"])
    meta = dict(family=fam, family_name=C.FAMILY_NAME.get(fam, fam), locus_pair_id=pid, windows=W, reversed=bool(pair["reversed"]), lead=pair.get("lead", "Gar"),
                n_supported_neighbour_pairs=nsup, n_gar_neighbours_with_partner=nany, catalogue=p["catalogue"], catalogue_version=C.version_of(p["catalogue"]),
                rejected_not_plotted={h: int(len(_in(ann[(ann.hap == h) & ~ann.plotted], *W[h]))) for h in ("Gar", "Mac")},
                reason_source=p.get("copy_states_source", "catalogue text of 29 Nov (fallback)"), integration=integration(p, W), level=PRIMARY_LEVEL, level_name=C.LEVEL_NAME.get(PRIMARY_LEVEL, "stated ancestral level"),
                of_record=bool(p.get("of_record", False)), label_prefix=C.label_prefix(p.get("of_record", False), PRIMARY_LEVEL, PRIMARY_LEVEL),
                assignment_runs=sorted(set(pl.assignment_run) - {""}), results=p.get("results", ""),
                paths={k: p.get(k, "") for k in ("genes_Gar", "genes_Mac", "fasta_Gar", "fasta_Mac", "gene_cache")})
    return dict(copies=out, neighbours=nb, links=links, sd=sd, outline=outline, meta=meta, legend=legend)


def _iv(s):
    lo, hi = re.split(r"[-–]", str(s)); return float(lo) * 1e6, float(hi) * 1e6


def integration(p, W):
    """what the other analyses of the project already establish about this locus pair (looked up by coordinates):
    the copies counted for main-figure panel A, and the correspondence class of the cluster pair between the haplotypes."""
    out = dict(panel_A=[], correspondence=[], legacy_flank=[]); kw = C.LEGACY_KEYWORDS.get(p["family"], ())
    def mostly_in(a, b, w):
        return (min(b, w[2]) - max(a, w[1])) >= 0.5 * (b - a)
    f = p.get("legacy_clusters", "")
    if f and os.path.exists(f):
        s = read_tsv(f); fl = read_tsv(p["legacy_flanks"]).set_index("fam") if os.path.exists(p.get("legacy_flanks", "")) else None
        for r in s.itertuples():
            try:
                g = _iv(r.Gar_new_interval_Mb); m = _iv(r.Mac_new_interval_Mb)
            except Exception:
                continue
            if any(k in str(r.fam).lower() for k in kw) and "C_gar_" + str(r.Gar_new_chrom) == W["Gar"][0] and mostly_in(g[0], g[1], W["Gar"]) and "C_mac_" + str(r.Mac_new_chrom) == W["Mac"][0] and mostly_in(m[0], m[1], W["Mac"]):
                out["panel_A"].append(dict(family_label=r.fam, Gar_copies=int(r.Gar_new_copies), Mac_copies=int(r.Mac_new_copies), Gar_interval=f"{W['Gar'][0]}:{g[0]:.0f}-{g[1]:.0f}", Mac_interval=f"{W['Mac'][0]}:{m[0]:.0f}-{m[1]:.0f}"))
                if fl is not None and r.fam in fl.index:
                    out["legacy_flank"].append(dict(family_label=r.fam, share_within_2Mb=float(fl.A_2Mb[r.fam]), n_flanks=int(fl.A_2Mb_n[r.fam]), label="legacy flank measure (transferred identifier within 2 Mb); not a microsynteny-support estimate"))
    f = p.get("cluster_pairs", "")
    if f and os.path.exists(f):
        c = read_tsv(f)
        def ov(loc, w):
            m = re.match(r"(.+):(\d+)-(\d+)$", str(loc))
            return bool(m) and m.group(1) == w[0] and int(m.group(2)) < w[2] and int(m.group(3)) > w[1]
        for i, r in c.iterrows():
            if any(k in str(r["family"]).lower() for k in kw) and ov(r["Gar_locus"], W["Gar"]) and ov(r["Mac_locus"], W["Mac"]):
                out["correspondence"].append(dict(family_label=r["family"], Gar_copies=int(r["Gar_copies"]), Mac_copies=int(r["Mac_copies"]), pair_class=str(r["class"]),
                                                  class_detail=str(r.get("class_detail", "")), largest=bool(r["Gar_is_largest"] and r["Mac_is_largest"])))
    return out


def write_tables(tabs, outdir, stem):
    os.makedirs(outdir, exist_ok=True); m = tabs["meta"]; paths = {}
    head = (f"# Order F-C10 source data | {m['family_name']} | locus pair {m['locus_pair_id']} | Cgar {m['windows']['Gar'][0]}:{m['windows']['Gar'][1]}-{m['windows']['Gar'][2]} | "
            f"Cmac {m['windows']['Mac'][0]}:{m['windows']['Mac'][1]}-{m['windows']['Mac'][2]} | Cmac track reversed in the drawing: {m['reversed']} | {C.ASSEMBLY} | {C.VERSION}\n"
            "# PROVISIONAL: the catalogue is not frozen and the assignment runs are method validation; group ids come only from the assignment file named in each row. No colour or figure label in this table.\n")
    for k, name in (("copies", "copies"), ("neighbours", "neighbours"), ("links", "links"), ("sd", "SD"), ("outline", "cluster_outline")):
        f = os.path.join(outdir, f"{stem}_{name}.tsv"); paths[k] = f
        with open(f, "w", encoding="utf-8", newline="") as fh:
            fh.write(head); tabs[k].to_csv(fh, sep="\t", index=False)
    return paths

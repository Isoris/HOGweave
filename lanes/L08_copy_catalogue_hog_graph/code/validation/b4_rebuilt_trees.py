"""B4 (addendum 5, items I26 / I27; registry HOG.FC03.I093): ONE command for the rebuilt subset trees.

    python -B validation/b4_rebuilt_trees.py --trees-dir DIR [--family TRIM|CTL] [--label NAME]
    python -B validation/b4_rebuilt_trees.py --make-test-trees DIR      # historical build-2 trees cut to the subsets (test of the command only)

DIR holds, per subset, `<subset_id>*.treefile` (ML tree, leaves = the leaf ids of the subset FASTA, two support values SH-aLRT / UFBoot)
and optionally `<subset_id>*.contree` (UFBoot consensus: read with UFBoot >= 95 only, as an alternative topology).
Per family the command: builds the copy graph from the frozen cut -> imports every tree (leaf id -> physical copy through the subset
leaf map) -> root ensemble (stored scheme since 0.7.7: every fewest-duplication root, ties kept [--root-rule]; sensitivity: fewest-duplication roots, loss-aware roots, midpoint, outgroup; none picked) ->
nested groups at N0 and at the Gar-Mac ancestor N12 under SH-aLRT >= 80 and UFBoot >= 95 -> stability (root, topology, 17 / 13
taxa, repertoire; microsynteny support reported) -> stores the scheme and sets it of record -> comparisons through the
node-equivalence check (7-species N2 HOGs, DendroBLAST N8 groups at N12; original orthogroups and the revised PROPOSAL layer at N0)
-> conservative and inclusive views -> end-to-end table per copy with the microsynteny columns -> figure DATA tables.
B4 node fix (2026-11-30): a requested level (N0, N12) that is not a node of the species tree pruned to the taxa of a subset tree is
written NOT_ASSESSABLE for that subset (column group_<level> of the copies table, column levels_not_assessable of the tree table,
table B4_level_assessability_<FAM>.tsv with the reason and the missing taxa); the other level is still assigned. A stability
configuration (13-taxon panel, repertoire, consensus topology) whose own pruned species tree lacks the level gives no partition and
is listed in the same table; the run no longer stops. Rule: gfcgraph.reconcile.resolve_level.
Group provenance (2026-12-01): new table B4_group_provenance_<FAM>.tsv (one row per stored group x level: defining gene-tree node,
SH-aLRT and UFBoot of the branch above it, high-confidence test, roots, substitution model, tree file and md5; columns =
gfcgraph.b4.PROVENANCE_COLUMNS after subset_id). The model is read from the IQ-TREE report `<tree file prefix>.iqtree` found beside
the tree file, in --model-reports-dir, or in ..\\stage2\\<prefix>\\ of the trees folder, and only when the tree file beside that
report has the md5 of the tree that was read; otherwise it is written not_recorded. No existing table changes.
Residual kind, root set, per-copy state (2026-12-01; change request of L28, decisions 33 / 39; author input section D 2-4):
  - the stored scheme = groups identical under every LOSS-AWARE root (min_dup_min_loss ties + outgroup where applicable); the
    earlier full root set (min_dup ties + min_dup_min_loss ties + midpoint + outgroup) is run beside it as a sensitivity:
    table B4_root_set_sensitivity_<FAM>.tsv, columns state_full_root_set / group_full_root_set of B4_copies,
    root_stable_under_full_root_set of the group tables. No tied root is picked.
  - a group that is 'residual' in any rooted reading run (an unresolved duplication at or above the level inside it: it may
    hold more than one ancestral gene) has group_kind = residual, its group_flags (';'-separated) and the state text
    "residual: may hold > 1 ancestral gene" in group_stability / state / stability; it is never written stable. Columns
    group_kind and group_flags: B4_copies, B4_stability_groups, B4_end_to_end, B4_group_provenance, B4_figure_leaves,
    B4_figure_colour_keys, B4_copy_states.
  - B4_copy_states_<FAM>.tsv (new): one row per catalogue copy of the family with assignment_state (closed vocabulary
    gfcgraph.b4.ASSIGNMENT_STATES), assignment_cause, reason_code + the reason text as recorded and the step that recorded it
    (catalogue exclusion, subset definition table <FAM>_not_in_any_tree.tsv, broad eligibility of this run; 'not_recorded'
    when no step recorded one), and discovery_source (evidence sources of the catalogue copy) with the candidate tables and
    their source texts passed through. The same columns are appended to B4_end_to_end and (for leaves) to B4_copies.
  Existing columns keep their names; new columns are appended.
Fix round of 2026-12-01 (gfcgraph 0.7.1; verifier findings F1-F9, coordinator decisions H1 / H7):
  - residual scope of the stored scheme = core_roots_all_configs (residual in a loss-aware reading of the tree as delivered OR of
    another configuration: taxon panel, tree type, repertoire); table B4_residual_scopes_<FAM>.tsv gives the residual groups and
    copies under the three scopes; the same rule for stored and non-stored member sets of B4_stability_groups;
  - the scheme id carries the root set, the residual scope and the package version;
  - one column usable alone: state_with_kind (B4_copies, B4_figure_leaves), group_state_with_kind (B4_end_to_end, B4_copy_states);
    group_kind in B4_views; group_N0_kind beside group_N0;
  - the note gfcgraph.b4.ONE_TO_ONE_NOTE is printed and written with the count of 1 Gar + 1 Mac groups.
Outputs: RESULTS\\rebuilt_trees_TRIM_CTL_2026-11-29\\<label>\\. Cost: per tree as B1 (8-40 s per setting at 450 leaves; 4-5 settings).
"""
import argparse, glob, hashlib, json, os, re, sys, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); sys.path.insert(0, CODE); sys.path.insert(0, HERE)
import gfcgraph as G
from gfcgraph.model import read_tsv, write_tsv
from gfcgraph import b4 as P4, ognet as O
import b2_family_repertoire as B2
import b1_regression as B1

LANE = os.path.dirname(CODE); SUB = os.path.join(B2.OUT, "subsets"); NET = os.path.join(LANE, "RESULTS", "og_network_TRIM_CTL_2026-11-29")
OUT = os.path.join(LANE, "RESULTS", "rebuilt_trees_TRIM_CTL_2026-11-29"); SCR = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L08_b4_scratch"
HAPSP = {"Clarias_gariepinus": "Gar", "Clarias_macrocephalus": "Mac"}; OUTGROUP = "Trichomycterus_rosablanca"
LABEL = "PROVISIONAL: method validation on an unfrozen catalogue (real_bounded), not production and not family counts. "


def relabel(text, lab):
    """leaf ids -> 'Species|leaf id|subset' (the form import_tree parses); a leaf id that is not in the leaf map stops the run"""
    seen = set()
    def f(m):
        if m.group(2) not in lab:
            raise ValueError(f"leaf {m.group(2)} is not in the subset leaf map")
        seen.add(m.group(2)); return m.group(1) + lab[m.group(2)]
    return re.sub(r"([(,])([A-Za-z][A-Za-z0-9_.]*)(?=[:,)])", f, text), seen


def _md5(path):
    with open(path, "rb") as f:
        return hashlib.md5(f.read()).hexdigest()


def find_model(tree_path, extra_dir=None):
    """substitution model of one delivered tree file -> (model, source text). Looks for the IQ-TREE report <prefix>.iqtree beside
    the tree file, in extra_dir (flat or <prefix>\\), then in stage2\\<prefix>\\ next to the trees folder or one level up. The model
    is taken only when the tree file beside the report has the same md5 as the tree that is read (so the model is the model of
    THIS tree); if no report qualifies the model is '' and the source text says what was looked for."""
    d = os.path.dirname(os.path.abspath(tree_path)); prefix = os.path.splitext(os.path.basename(tree_path))[0]; up = os.path.dirname(d); md5 = _md5(tree_path); tried = []
    cands = [os.path.join(d, prefix + ".iqtree")] + ([os.path.join(extra_dir, prefix + ".iqtree"), os.path.join(extra_dir, prefix, prefix + ".iqtree")] if extra_dir else []) + \
            [os.path.join(up, "stage2", prefix, prefix + ".iqtree"), os.path.join(os.path.dirname(up), "stage2", prefix, prefix + ".iqtree")]
    for c in cands:
        if not os.path.exists(c):
            continue
        tf = c[:-len(".iqtree")] + ".treefile"
        if os.path.abspath(tf) != os.path.abspath(tree_path) and (not os.path.exists(tf) or _md5(tf) != md5):
            tried.append(f"{c}: the tree file beside it is absent or has another md5, not used"); continue
        with open(c, encoding="utf-8", errors="replace") as f:
            txt = f.read()
        m = re.search(r"^Model of substitution:\s*(\S+)", txt, re.M) or re.search(r"^Best-fit model according to \w+:\s*(\S+)", txt, re.M)
        if m:
            how = "ModelFinder best-fit model by " + re.search(r"^Best-fit model according to (\w+):", txt, re.M).group(1) if re.search(r"^Best-fit model according to (\w+):", txt, re.M) else "model as given to the run"
            return m.group(1), f"{c} (md5 {_md5(c)}; {how}; tree file beside the report has the md5 of the tree read)"
        tried.append(f"{c}: no model line found")
    return "", "no IQ-TREE report usable for this tree file: " + ("; ".join(tried) if tried else f"{prefix}.iqtree not found beside the tree file" + (", in the model reports folder" if extra_dir else "") + " or in stage2\\" + prefix)


def make_test_trees(out_dir):
    """historical build-2 ML trees (and the CTL consensus) pruned to the leaves of each subset and renamed to the subset leaf ids"""
    os.makedirs(out_dir, exist_ok=True); n = {}
    for name in sorted(B1.FAM):
        fam = B1.Family(name); lm = read_tsv(os.path.join(SUB, f"{name}_subset_leaf_map.tsv")); src = {fam.F["carrier"]: "treefile"}
        if fam.F["carrier"] + "_consensus" in fam.trees:
            src[fam.F["carrier"] + "_consensus"] = "contree"
        for sid in sorted({r["subset_id"] for r in lm}):
            leaf = {r["seq_id"]: r["leaf_id"] for r in lm if r["subset_id"] == sid}
            for t, ext in src.items():
                gt0 = G.gene_tree_from_newick(fam.trees[t]); drop = [gt0.label[i] for i in gt0.leaf if gt0.label[i].split("|")[1] not in leaf]
                if len(gt0.leaf) - len(drop) < 4:
                    continue
                gt = G.gene_tree_from_newick(fam.trees[t], drop_leaves=drop)
                with open(os.path.join(out_dir, f"{sid}_T1_17taxa.{ext}"), "w", encoding="utf-8") as f:
                    f.write(P4.write_newick(gt, lambda i: leaf[gt.label[i].split("|")[1]]) + "\n")
                n[sid] = n.get(sid, 0) + 1
    return n


ROOT_RULE = P4.ROOT_RULE_DEFAULT          # 0.7.6: set by --root-rule; the stored scheme of the run (default: the author's rule, every fewest-duplication root)


def run_family(name, trees_dir, out, scratch, model_reports_dir=None, pipeline=None):
    # 0.7.2 (L58): subset and network tables are read from the folders of the family definition (TRIM / CTL: the module folders SUB / NET, as before)
    SUB = B2.FAMREG.subsets_dir(name); NET = B2.FAMREG.results_dir(name, "og_network")
    t0 = time.time(); os.makedirs(out, exist_ok=True); os.makedirs(scratch, exist_ok=True); fix = os.path.join(CODE, "fixtures", B2.FAMILIES[name]["fix"])
    # 0.7.5 (L64 fix round, F2): the explicit pipeline settings (definition file, or `pipeline` = overrides of the call) go to the b2 step of b4
    # as they go to b2 and b5; they are written into B4_run_info when one of them differs from the settings of gfcgraph 0.7.3.
    g, el, man = B2.run_family(name, fix, os.path.join(scratch, "b2_" + name), outgroups=False, multik=False, pipeline=pipeline); N = g.nodes
    with open(os.path.join(fix, "trees", "species_tree_17sp_ASTRAL_collapsed.nwk"), encoding="utf-8") as f:
        st_txt = f.read()
    st = G.SpeciesTree(st_txt); lm = read_tsv(os.path.join(SUB, f"{name}_subset_leaf_map.tsv")); subs = read_tsv(os.path.join(SUB, f"{name}_subsets.tsv"))
    rev = {r["seq_id"]: r for r in read_tsv(os.path.join(NET, f"{name}_revised_layer.tsv"))}
    cat = {r["seq_id"]: r for r in el if r.get("catalogue") and r.get("copy_id") and r["copy_id"] in N and not r["seq_id"].startswith(("L13|", "H1|", "ADD|"))}
    seq_of_copy = {r["copy_id"]: s for s, r in cat.items()}
    # the revised grouping layer and the original orthogroups enter the graph as LAYERS (the revised one is a PROPOSAL, never of record)
    ver = O.attach_to_graph(g, f"REV|{name}|v1", [dict(hap=r["hap"], id=r["copy_id"], revised_group=rev[s]["revised_group"], change=rev[s]["change"]) for s, r in cat.items() if s in rev and rev[s]["revised_group"]])
    pang = set(); partner = {}                  # GENESPACE pangene pairs (Gar-referenced table): the positional evidence of the microsynteny columns
    for (ha, ga_), (hb, gb_), k, fl in B2.pangene_pairs(fix):
        a, b = g.resolve(ha, ga_), g.resolve(hb, gb_)
        if a and b:
            pang.add((a, b) if a < b else (b, a)); partner.setdefault(a, set()).add(b); partner.setdefault(b, set()).add(a)
    def pair_support(members):
        ms = sorted(members); pairs = [(a, b) for a in ms for b in ms if a < b and N[a]["hap"] != N[b]["hap"]]
        return len(pairs), sum(1 for a, b in pairs if (a, b) in pang)
    old_leaf = {r["copy_id"] for r in el if r.get("leaf_of_existing_trees")}
    of17 = {c: sorted(N[x]["og_id"] for x in g.targets(c, "in_orthogroup") if N[x]["run"] == "of17") for c in seq_of_copy}
    schemes = {"OrthoFinder 7-species N2 HOG": (G.scheme_partition(g, "OF7_N2"), B1.NODE_OF7_N2),
               "17-species DendroBLAST N8-derived groups (historical)": (G.scheme_partition(g, "DB17_N8_derived"), dict(node="N8 (17-species STAG tree)", below=B1.CLARIIDS5, sampled=sorted(st.leaves)))}
    whole = dict(node="orthogroup (whole panel)", below=sorted(st.leaves), sampled=sorted(st.leaves))
    deep = {"17-species orthogroups (original assignment)": ({c: v[0] for c, v in of17.items() if v}, whole), "revised grouping layer (PROPOSAL, not a HOG scheme)": (G.scheme_partition(g, ver), whole)}
    summary = []; comp = []; allcopies = []; leaves_all = []; nodes_all = []; keys_all = []; stab_g = []; views = []; done = {}; assess = []; prov = []
    scope_rows = []; sens_rows = []; delivered = set(); seen_by = {}                 # 2026-12-01: root-set sensitivity rows; subsets with a tree file; leaf ids read per subset
    nit_path = os.path.join(SUB, f"{name}_not_in_any_tree.tsv"); nit = {}       # reasons RECORDED by the subset definition step, by sequence id
    for r in (read_tsv(nit_path) if os.path.exists(nit_path) else []):
        nit.setdefault(r["seq_id"], []).append(r)
    for srow in subs:
        sid = srow["subset_id"]; files = sorted(glob.glob(os.path.join(trees_dir, sid + "*.treefile")))
        if srow["tree_state"] != "tree_input":
            continue
        if not files:
            summary.append(dict(subset_id=sid, state="no tree file in the trees folder")); continue
        rows = [r for r in lm if r["subset_id"] == sid]; lab = {r["leaf_id"]: f"{r['species']}|{r['leaf_id']}|{sid}" for r in rows}; tdir = os.path.join(scratch, name, sid); os.makedirs(tdir, exist_ok=True)
        with open(os.path.join(tdir, "bridge.tsv"), "w", encoding="utf-8") as f:
            f.write("leaf_id\tgene\n" + "".join(f"{r['leaf_id']}\t{r['copy_id'].split(':', 1)[1]}\n" for r in rows if r["copy_id"] and r["copy_id"] in N))
        def imp(path, tid, labels):
            with open(path, encoding="utf-8") as f:
                txt, seen = relabel(f.read(), lab)
            with open(os.path.join(tdir, tid + ".nwk"), "w", encoding="utf-8") as f:
                f.write(txt)
            G.import_tree(g, dict(tree_id=tid, file=tid + ".nwk", source_lane="subset tree: " + os.path.basename(path), method_label="rebuilt subset tree (file as delivered)", support_labels=labels,
                                  leaf={"sep": "|", "species": 0, "id": 1, "og": 2}, hap_of_species=HAPSP, bridge={"file": "bridge.tsv", "from": "leaf_id", "to": "gene"},
                                  rooting_as_given="unrooted ML tree"), tdir)
            return seen
        seen = imp(files[0], sid, ["SH-aLRT", "UFBoot"]); alt = {}; delivered.add(sid); seen_by[sid] = seen
        for cpath in sorted(glob.glob(os.path.join(trees_dir, sid + "*.contree")))[:1]:
            imp(cpath, sid + "__contree", ["UFBoot"]); alt["consensus (UFBoot >= 95 only; one support value in the file)"] = (sid + "__contree", [95])
        sp_in = {r["species"] for r in rows if r["leaf_id"] in seen}; levels = [x for x in ("N0", "N12")]
        hist_drop = [lab[r["leaf_id"]] for r in rows if r["leaf_id"] in seen and r["copy_id"] in N and r["copy_id"] not in old_leaf]
        og = [OUTGROUP] if OUTGROUP in sp_in else None
        res = P4.process_tree(g, sid, st_txt, levels, outgroup=og, alt_topologies=alt,
                              panels={"13taxa": B2.PROJECTED} if sp_in & set(B2.PROJECTED) else None,
                              repertoires={"copies_of_the_existing_trees_only": hist_drop} if hist_drop and len(hist_drop) < len(seen) - 3 else None, pair_support=pair_support,
                              **P4.root_rule(ROOT_RULE))
        # B4 node fix (2026-11-30): one row per requested level (base tree) and per stability configuration that could not be assessed
        BASE = "ML|all_taxa_of_the_tree|all_leaves"
        for lev in levels:
            ls = res["level_states"][lev]
            assess.append(dict(subset_id=sid, configuration=BASE + " (the tree as delivered)", level_requested=lev, state=ls["state"], node_used=ls["node"], rule=ls["rule"],
                               taxa_below_level_in_this_tree=";".join(ls["taxa_present"]), taxa_missing=";".join(ls["taxa_missing"]), lineages_without_taxon=";".join(ls["lineages_without_taxon"]), reason=ls["reason"]))
        for x in res["not_assessable"]:
            if x["configuration"] != BASE:
                assess.append(dict(subset_id=sid, configuration=x["configuration"] + " (stability configuration: no partition, not used in the scores)", level_requested=x["level"], state=x["state"], node_used="", rule="",
                                   taxa_below_level_in_this_tree="", taxa_missing=";".join(x["taxa_missing"]), lineages_without_taxon="", reason=x["reason"]))
        na_lev = {lev: res["level_states"][lev]["reason"] for lev in levels if res["level_states"][lev]["state"] == G.NOT_ASSESSABLE}
        na_cfg = sorted({f"{x['configuration']} at {x['level']}" for x in res["not_assessable"] if x["configuration"] != BASE})
        if not res["scheme"]:
            summary.append(dict(subset_id=sid, state=res["state"], tree_file=os.path.basename(files[0]))); continue
        # the levels that are nodes of the pruned species tree are assigned; a level that is not is NOT_ASSESSABLE (said, never replaced)
        levels = res["levels_assigned"]
        G.set_scheme_of_record(g, res["scheme"]); done[sid] = res; X = res["primary_level"]; L = res["levels"][X]; stt = {}
        mdl, msrc = find_model(files[0], model_reports_dir)          # group provenance (2026-12-01): one row per stored group x level; reads the result, changes nothing
        prov += [dict(subset_id=sid, **x) for x in P4.group_provenance(g, sid, st_txt, res, outgroup=og, tree_file=os.path.basename(files[0]), tree_file_md5=_md5(files[0]), model=mdl, model_source=msrc)]
        for gr in res["stability"]["groups"]:
            stt[gr["state"]] = stt.get(gr["state"], 0) + 1
            stab_g.append(dict(subset_id=sid, **{k: gr.get(k, "") for k in ("level", "group", "n_members", "state", "overall_score", "root_score", "topology_score", "topology_by_value", "panel_score", "panel_by_value",
                                                                         "repertoire_score", "repertoire_by_value", "microsynteny_pairs", "microsynteny_supported_pairs", "microsynteny_support", "members")},
                               **({"configurations_not_assessable": "; ".join(na_cfg)} if na_cfg else {}),
                               **{k: gr.get(k, "") for k in ("group_kind", "group_flags", "state_by_scores", "readings_with_group", "readings_residual", "root_stable_under_core_roots", "root_stable_under_full_root_set")}))
        sens_rows += [dict(subset_id=sid, **x) for x in res["sensitivity"]]; sX = next(x for x in res["sensitivity"] if x["level"] == X)
        scope_rows += [dict(subset_id=sid, level=X, residual_scope=sc, is_the_scope_of_this_run="yes" if sc == res["residual_scope"] else "no", groups_root_stable=sX["core_groups_root_stable"],
                            copies_in_groups=sX["core_copies_in_groups"], residual_groups=sX[f"residual_groups_{sc}"], copies_in_residual_groups=sX[f"copies_in_residual_groups_{sc}"]) for sc in P4.RESIDUAL_SCOPES]
        summary.append(dict(subset_id=sid, state="scheme stored and set of record", tree_file=os.path.basename(files[0]), leaves_in_tree=len(seen), leaves_expected=len(rows), scheme=res["scheme"], levels=";".join(levels),
                            roots_run=L["n_roots"], distinct_partitions_over_roots=L["partitions"], configurations=res["configurations"], groups_root_stable=len(L["groups"]),
                            copies_in_groups=sum(len(x) for x in L["groups"]), copies_unresolved_by_root=len(L["unresolved"]), copies_on_excluded_intervals=sum(1 for c in res["copies"] if c["state"] == "excluded_interval"),
                            member_sets_stable=stt.get("stable", 0), member_sets_conditional=stt.get("conditional", 0), member_sets_unstable=stt.get("unstable", 0),
                            roots_not_applicable="; ".join(sorted({f"{x.get('root')}: {x.get('reason')}" for x in res["skipped"]}))[:300], alternative_topologies="; ".join(alt) or "none",
                            species_removed_by_pruning=";".join(res["species_removed_by_pruning"]),
                            **({"levels_not_assessable": "; ".join(f"{k}: {G.NOT_ASSESSABLE} ({v})" for k, v in na_lev.items())} if na_lev else {}),
                            **({"configurations_not_assessable": "; ".join(na_cfg)} if na_cfg else {}),
                            root_set=res["root_set"], groups_residual=sX["core_groups_residual"], copies_in_residual_groups=sX["core_copies_in_residual_groups"],
                            groups_root_stable_not_residual=sX["core_groups_not_residual"], copies_in_groups_not_residual=sX["core_copies_in_groups_not_residual"],
                            groups_residual_under_core_roots=sX["core_groups_residual_under_core_roots"], member_sets_residual=stt.get(P4.RESIDUAL_TEXT, 0),
                            full_root_set_roots_run=sX["full_roots_run"], full_root_set_distinct_partitions=sX["full_distinct_partitions"], full_root_set_groups_root_stable=sX["full_groups_root_stable"],
                            full_root_set_copies_in_groups=sX["full_copies_in_groups"], full_root_set_copies_unresolved_by_root=sX["full_copies_unresolved_by_root"],
                            full_root_set_groups_residual=sX["full_groups_residual"], full_root_set_copies_in_residual_groups=sX["full_copies_in_residual_groups"],
                            residual_scope=res["residual_scope"], **{f"{a}_{sc}": sX[f"{a}_{sc}"] for sc in P4.RESIDUAL_SCOPES for a in ("residual_groups", "copies_in_residual_groups")},
                            groups_one_gar_one_mac_not_residual=sX["groups_one_gar_one_mac_not_residual"], gfcgraph_version=G.__version__))
        pruned = G.prune_species_tree(st, sp_in)[0]
        partX = {c: gid for gid, S in enumerate(L["groups"]) for c in S}; part0 = {c: gid for gid, S in enumerate(res["levels"]["N0"]["groups"]) for c in S} if "N0" in res["levels"] else None
        for lev, reason in na_lev.items():       # no comparison at a level that is not assessable in this subset (one row per scheme, said)
            comp += [dict(subset_id=sid, level=lev, scheme_b=sname, node_equivalence=f"{G.NOT_ASSESSABLE}: {reason}") for sname in (schemes if lev == "N12" else deep)]
        for lev, part, table in ((X, partX, schemes if X == "N12" else {}), ("N0", part0, deep)):
            if part is None:
                continue
            nbind = G.node_binding(pruned, lev)
            for sname, (sp, nd) in table.items():
                spr = {c: v for c, v in sp.items() if c in part}
                try:
                    s, _ = G.compare_partitions_at_nodes(part, nbind, spr, nd, f"root-stable groups at {lev}", sname)
                    comp.append(dict(subset_id=sid, level=lev, scheme_b=sname, node_a=s["node_a"], node_b=s["node_b"], node_equivalence=s["node_equivalence"], copies_in_tree_groups=len(part), shared_copies=s["shared_members"],
                                     groups_a=s["groups_a"], groups_b=s["groups_b"], pairs_together_a=s["pairs_together_a"], pairs_together_b=s["pairs_together_b"], pairs_together_both=s["pairs_together_both"],
                                     groups_identical=s["groups_identical"], groups_incompatible=s["groups_incompatible_a"]))
                except ValueError as e:
                    comp.append(dict(subset_id=sid, level=lev, scheme_b=sname, node_equivalence="REFUSED: " + str(e)))
        info = {lab[r["leaf_id"]]: dict(tag="sister species (C. fuscus / Ch. apus)" if r["tier"] == "B" else "outgroup", leaf_id=r["leaf_id"], seq_id=r["seq_id"], original_orthogroup=r["original_orthogroup"],
                                        revised_group=r["revised_group"], membership_state=r["membership_state"], arch_class=r["arch_class"]) for r in rows}
        lv, nd, key = P4.figure_tables(g, sid, res["copies"], info)
        rk = G.chrom_ranks(g)
        for x in lv:
            x.update(subset_id=sid, rank_on_chromosome=rk[x["copy_id"]][0] if x["copy_id"] in rk else "", locus=cat.get(seq_of_copy.get(x["copy_id"], ""), {}).get("location", ""))
            for k in ("group_kind", "group_flags", "assignment_state", "assignment_cause", "discovery_source", "state_with_kind"):        # columns appended 2026-12-01 go after the existing ones
                x[k] = x.pop(k)
        leaves_all += lv; nodes_all += [dict(subset_id=sid, **x) for x in nd]; keys_all += [dict(subset_id=sid, **x) for x in key]
        for c in res["copies"]:
            allcopies.append(dict(subset_id=sid, **c))
        kind_of_group = {c["group"]: c["group_kind"] for c in res["copies"] if c["group"]}
        for vname, V in G.view_presets(f"R3:{res['scheme']}").items():
            vid = G.build_view(g, V)
            for (grp, hap), n in sorted(G.count_copies(g, vid).items()):
                views.append(dict(subset_id=sid, view=vname, scheme=res["scheme"], group=grp, hap=hap, copies=n, group_kind=kind_of_group.get(grp, "")))
    G.gate(g)
    # ---- end-to-end table: one row per candidate copy, from the evidence to the group and its genomic context
    byc = {r["copy_id"]: r for r in allcopies}; leaf_of = {r["copy_id"]: r for r in lm if r["copy_id"]}; inview = {}
    for v in views:
        inview.setdefault(v["view"], set()).add((v["subset_id"], v["group"]))
    rk = G.chrom_ranks(g); e2e = []
    for s, r in sorted(cat.items(), key=lambda t: (t[1]["hap"], t[1]["chrom"], int(t[1]["start"]))):
        c = r["copy_id"]; a = N[c]; t = byc.get(c, {}); lf = leaf_of.get(c, {}); ps = sorted(partner.get(c, ()))
        pgroups = sorted({byc[p]["group"] for p in ps if p in byc and byc[p]["group"]})
        e2e.append(dict(copy_id=c, hap=a["hap"], chrom=a["chrom"], start=a["start"], end=a["end"], strand=a["strand"], rank_on_chromosome=rk[c][0] if c in rk else "", gene_id=r.get("gene_id", ""),
                        description=r.get("description", ""), evidence_sources=a["sources"], n_sources=a["n_sources"], agreement_class=a["agreement_class"], copy_class=a["copy_class"], flags=a["flags"],
                        excluded_interval=a["excluded"], membership_state=r["membership_state"], membership_reason=r["membership_reason"], original_orthogroup=";".join(of17.get(c, [])),
                        revised_group=rev.get(s, {}).get("revised_group", ""), revised_change=rev.get(s, {}).get("change", ""), subset_id=lf.get("subset_id", ""), leaf_id=lf.get("leaf_id", ""),
                        tree_state=("leaf of a subset tree" if c in byc else "tree input, no tree delivered" if lf else "not a tree input (network only)"),
                        group_scheme=t.get("scheme", ""), group_level=t.get("level", ""), group=t.get("group", ""), group_state=t.get("state", ""), group_stability=t.get("group_stability", ""),
                        group_N0=t.get("group_N0", ""), locus_class=r.get("location", ""), genespace_pangene_partners=";".join(ps), partner_groups=";".join(pgroups),
                        microsynteny_vs_group=("no pangene partner" if not ps else "partner not in a group" if not pgroups else "partner in the same group" if t.get("group") in pgroups else "partner in another group"),
                        hog_7sp_N2=r.get("hog_7sp_N2", ""), group_DB17_N8=r.get("group_DB17_N8", "")))
        # ---- per-copy state (2026-12-01): pass-through of what the pipeline recorded; nothing is inferred from a sequence
        if c in byc:
            ps_ = dict(assignment_state=t["assignment_state"], assignment_cause=t["assignment_cause"], reason_code=t["reason_code"],
                       reason_recorded_text=P4.exclusion_reason(a.get("exclusion_names"))[1] if t["state"] == "excluded_interval" else "", reason_recorded_at=P4.AT_CATALOGUE if t["state"] == "excluded_interval" else "")
        else:
            sub_ = lf.get("subset_id", ""); in_file = lf.get("leaf_id") in seen_by.get(sub_, set())
            # a tree input: no tree file -> analysis not completed; tree read without this leaf, or leaf read and not mapped -> not in a tree, reason not recorded;
            # tree read with the leaf and no scheme stored -> no requested level assessable. Not a tree input: the reasons recorded by the catalogue / subset / eligibility steps
            ps_ = P4.state_outside_trees(excluded=a["excluded"], exclusion_names=a.get("exclusion_names"), subset_reasons=[x["reasons"] for x in nit.get(s, [])], broad_reasons=r.get("reasons") or [],
                                         tree_input_subset=sub_, subset_tree_delivered=sub_ in delivered, subset_scheme_stored=(sub_ in done) or not in_file)
        e2e[-1].update(group_kind=t.get("group_kind", ""), group_flags=t.get("group_flags", ""), group_stability_by_scores=t.get("group_stability_by_scores", ""), **ps_,
                       broad_eligibility_reasons="; ".join(r.get("reasons") or []), state_full_root_set=t.get("state_full_root_set", ""), group_full_root_set=t.get("group_full_root_set", ""),
                       discovery_source=";".join(a["sources"]), discovery_linked_sources=";".join(a.get("linked_sources") or []), discovery_candidate_tables="; ".join(r.get("candidate_origins") or []),
                       discovery_records=" || ".join(r.get("candidate_record_sources") or []),
                       group_state_with_kind=t.get("state_with_kind", ""), group_N0_kind=t.get("group_N0_kind", ""))
    w = lambda fn, rows, com: write_tsv(os.path.join(out, fn), rows, list(max(rows, key=len)) if rows else [], LABEL + com)
    w(f"B4_level_assessability_{name}.tsv", assess, "B4 node fix 2026-11-30. One row per subset tree and requested ancestral level: present (same node name, same taxa below it), mapped_equivalent (another node name with the same taxa below it on the shared sampling) or NOT_ASSESSABLE (the level is not a node of the species tree pruned to the taxa of this tree: reason and missing taxa). Further rows: stability configurations that give no partition for the same reason. No group is made at a level that is NOT_ASSESSABLE and no other node replaces it.")
    write_tsv(os.path.join(out, f"B4_group_provenance_{name}.tsv"), prov, ["subset_id"] + P4.PROVENANCE_COLUMNS, LABEL + "Group provenance (2026-12-01). One row per stored group x level (the groups of B4_copies: column group at the primary level, column group_<level> at the other levels). gene_tree_node_id = the branch side of the UNROOTED tree that holds every leaf of the group and the fewest leaves (tree id : first 12 of node_leaf_set_md5 = md5 of its sorted leaf labels); node_index_in_tree_file joins B4_figure_nodes.node_index. SH_aLRT / UFBoot = the values on the branch above that node; meets_high_confidence = SH-aLRT >= 80 AND UFBoot >= 95 (a group of one leaf sits on a terminal branch: not applicable). cut_above_group_over_roots = the node whose call separated the group, per root. No root is picked: stable_under_roots / roots_with_group say under which roots the group exists. substitution_model from the IQ-TREE report of the same tree file (model_source), else not_recorded.")
    SC = ["copy_id", "hap", "chrom", "start", "end", "strand", "gene_id", "copy_class", "membership_state", "excluded_interval", "subset_id", "leaf_id", "tree_state", "assignment_state", "assignment_cause", "reason_code",
          "reason_recorded_text", "reason_recorded_at", "broad_eligibility_reasons", "group_scheme", "group_level", "group", "group_kind", "group_flags", "group_stability", "group_stability_by_scores",
          "state_full_root_set", "group_full_root_set", "discovery_source", "discovery_linked_sources", "discovery_candidate_tables", "discovery_records", "group_state_with_kind", "group_N0", "group_N0_kind"]
    write_tsv(os.path.join(out, f"B4_copy_states_{name}.tsv"), e2e, SC, LABEL + "Per-copy state (2026-12-01), one row per CATALOGUE copy of the family (the rows of B4_end_to_end). assignment_state (closed vocabulary): " + " | ".join(P4.ASSIGNMENT_STATES) +
              ". assignment_cause: " + " | ".join(x for x in P4.ASSIGNMENT_CAUSES if x) + ". reason_code (copies in no tree; ';'-joined, in the recorded order): " + " | ".join(P4.REASON_VOCABULARY) +
              ". A reason is the reason RECORDED by the step that left the copy out (reason_recorded_text verbatim, reason_recorded_at = the step); not_recorded = no step recorded one; nothing is inferred from a sequence. "
              "broad_eligibility_reasons = the reasons of the broad eligibility step of this run, shown beside (the subset step decides the tree inputs). discovery_source = evidence sources of the catalogue copy "
              "(lifton, braker3, lifton_pseudogene, candidate, wl06_h1, ...; how the copy entered the catalogue); discovery_candidate_tables / discovery_records = the candidate tables that list the copy and their source texts, verbatim "
              "(W38 route letters as written there). discovery_source is the ANNOTATION EVIDENCE of the catalogue row, not the recovery method (a copy with braker3;lifton was not 'found by BRAKER3'). group_kind: hog | singleton | residual; a residual group may hold more than one ancestral gene and is never stable. state_full_root_set / group_full_root_set = the same copy under the full root set (sensitivity).")
    w(f"B4_root_set_sensitivity_{name}.tsv", sens_rows, "Root-set sensitivity (2026-12-01), one row per subset tree and assigned level. core_* = the stored scheme = the root set named in the column core_root_set (0.7.6: root rule " + ROOT_RULE + ": " + P4.ROOT_RULES[ROOT_RULE]["label"] + "; until 0.7.5 the loss-aware roots); full_* = the sensitivity root set (min_dup ties + min_dup_min_loss ties + midpoint + outgroup), reported beside and never stored. core_groups_residual counts stored groups that are residual in any reading run; core_groups_residual_under_core_roots those residual in a reading of the core roots. No tied root is picked in either set.")
    w(f"B4_trees_{name}.tsv", summary, "One row per subset tree: import, root ensemble, stored scheme, stability counts. No tied root is picked: a copy whose group changes with the root is unresolved_by_root.")
    w(f"B4_copies_{name}.tsv", allcopies, "Group of every catalogue copy that is a leaf, under the scheme of record of its subset tree. READERS: use state_with_kind (or assignment_state / group_kind), not state alone: a copy of a residual group keeps state = assigned for compatibility, and a residual group may hold more than one ancestral gene. " + P4.ONE_TO_ONE_NOTE + ".")
    tot = [dict(subset_id="ALL SUBSETS", level="primary", residual_scope=sc, is_the_scope_of_this_run="yes" if sc == P4.RESIDUAL_SCOPE else "no", **{k: sum(int(x[k]) for x in scope_rows if x["residual_scope"] == sc) for k in ("groups_root_stable", "copies_in_groups", "residual_groups", "copies_in_residual_groups")}) for sc in P4.RESIDUAL_SCOPES]
    w(f"B4_residual_scopes_{name}.tsv", tot + scope_rows, "Residual groups and copies of the stored scheme (primary level) under the three residual scopes; the first three rows are the totals of the family. core_roots_all_configs (the scope of the stored kind, coordinator decision H1) = residual in a loss-aware reading of the tree as delivered or of another configuration (taxon panel, tree type, repertoire); core_roots = the tree as delivered only; any_reading = also the sensitivity roots (min_dup, midpoint). Membership of the groups is the same under every scope.")
    w(f"B4_stability_groups_{name}.tsv", stab_g, "Every member set seen in a configuration (root x topology x taxon panel x repertoire), with scores per dimension and the microsynteny support (reported, never changes a group).")
    w(f"B4_scheme_comparison_at_nodes_{name}.tsv", comp, "Root-stable groups against the other schemes, each comparison allowed only at equivalent nodes, on the shared copies; nothing is merged. The revised layer is a PROPOSAL layer.")
    w(f"B4_views_{name}.tsv", views, "Copies per group and haplotype in the conservative and the inclusive view (PROPOSAL presets) under each scheme of record. Raw counts; no difference is computed. group_kind (0.7.1): a row with group_kind = residual counts copies of a group that may hold more than one ancestral gene; count such groups apart.")
    w(f"B4_end_to_end_{name}.tsv", e2e, "End to end, one row per candidate copy: evidence -> physical copy -> membership -> orthogroup (original / revised) -> subset -> leaf -> group and stability -> locus -> GENESPACE pangene partner and its group (microsynteny figure DATA).")
    w(f"B4_figure_leaves_{name}.tsv", leaves_all, "Figure DATA (tables only): leaves in the order of the tree file, tags, group and colour key under the scheme of record, stability, position. No root is chosen: the drawing roots the tree for display.")
    w(f"B4_figure_nodes_{name}.tsv", nodes_all, "Figure DATA: every node with its parent as serialised, branch length, support values and class (high confidence = SH-aLRT >= 80 and UFBoot >= 95).")
    w(f"B4_figure_colour_keys_{name}.tsv", keys_all, "Figure DATA: colour key index per group and tree, with the stability state of the group.")
    info = dict(family=name, seconds=round(time.time() - t0, 1), trees_dir=trees_dir, subsets_with_a_tree=len(done), trees=summary, schemes_of_record=g.meta.get("r3_schemes_of_record", []),
                proposal_layer=ver, catalogue_digest=G.catalogue_digest(g), ledger_hog_settings=g.ledgers.get("hog_settings", []), end_to_end_rows=len(e2e),
                end_to_end_by_tree_state={k: sum(1 for r in e2e if r["tree_state"] == k) for k in sorted({r["tree_state"] for r in e2e})},
                microsynteny_vs_group={k: sum(1 for r in e2e if r["microsynteny_vs_group"] == k and r["group"]) for k in sorted({r["microsynteny_vs_group"] for r in e2e})},
                b4_code="2026-12-08 root rule by name (0.7.6); outgroup root in the sensitivity set of the author's rule (0.7.7); residual kind + per-copy state of 2026-12-01 (gfcgraph.b4)", gfcgraph_version=G.__version__, residual_scope=P4.RESIDUAL_SCOPE,
                root_rule=ROOT_RULE, root_rule_note=P4.ROOT_RULES[ROOT_RULE]["note"], root_set=P4.ROOT_RULES[ROOT_RULE]["label"], sensitivity_root_set=P4.ROOT_SET_FULL,
                copies_by_assignment_state={k: sum(1 for r in e2e if r["assignment_state"] == k) for k in P4.ASSIGNMENT_STATES},
                copies_not_in_tree_by_reason_code={k: sum(1 for r in e2e if r["assignment_state"] == "not_in_tree" and k in r["reason_code"].split(";")) for k in P4.REASON_VOCABULARY},
                primary_level_totals={k: sum(int(x[k] or 0) for x in sens_rows if x["level_is_primary"] == "yes") for k in ("core_groups_root_stable", "core_copies_in_groups", "core_copies_unresolved_by_root", "core_groups_residual",
                                      "core_copies_in_residual_groups", "core_groups_residual_under_core_roots", "core_copies_in_groups_residual_under_core_roots", "full_groups_root_stable", "full_copies_in_groups",
                                      "full_copies_unresolved_by_root", "full_groups_residual", "full_copies_in_residual_groups")},
                subset_reason_table=dict(path=nit_path, md5=_md5(nit_path) if os.path.exists(nit_path) else "absent"),
                residual_by_scope={x["residual_scope"]: dict(residual_groups=x["residual_groups"], copies_in_residual_groups=x["copies_in_residual_groups"]) for x in tot},
                groups_one_gar_one_mac_not_residual=sum(int(x["groups_one_gar_one_mac_not_residual"]) for x in sens_rows if x["level_is_primary"] == "yes"), note_one_gar_one_mac_groups=P4.ONE_TO_ONE_NOTE,
                scheme_id_format="<prefix>|<tree>~<md5>|<root set>|species_overlap|s<support>|residual_<scope>|gfcgraph_<version>")
    PS = getattr(g, "pipeline_settings", None) or {}
    if B2.FAMREG.pipeline_differs(PS):               # a run with the settings of 0.7.3 (TRIM / CTL record) keeps the keys its run info had; an absent key = those settings (gfcgraph.runcheck)
        info["pipeline_settings"] = dict(PS)
    with open(os.path.join(out, f"B4_run_info_{name}.json"), "w", encoding="utf-8") as f:
        json.dump(info, f, indent=1, default=str)
    return info


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--trees-dir"); ap.add_argument("--family", choices=sorted(B2.FAMILIES), help="default: " + ", ".join(B2.default_families())); ap.add_argument("--label", default="rebuilt"); ap.add_argument("--make-test-trees")
    ap.add_argument("--out-root", help="0.7.2 (L58): root of the run folders; default RESULTS/rebuilt_trees_<tag of the family definition> (TRIM / CTL: rebuilt_trees_TRIM_CTL_2026-11-29, as before)")
    ap.add_argument("--root-rule", default=P4.ROOT_RULE_DEFAULT, choices=sorted(P4.ROOT_RULES), help="0.7.6: root rule of the stored scheme (default: the author's rule; H19_loss_aware_2026-12-01 = the scheme of 0.7.0 - 0.7.5, for comparisons)")
    ap.add_argument("--model-reports-dir", help="optional folder with the IQ-TREE reports <prefix>.iqtree (flat or one folder per prefix), read for the substitution model of the provenance table")
    ap.add_argument("--canonical-anchor", choices=("on", "off"), help="0.7.5: copy-builder switch for the b2 step of this run (default: the definition file, else off)")
    ap.add_argument("--set", action="append", default=[], metavar="KEY=VALUE", help="0.7.5: explicit pipeline setting for this run (keys: " + ", ".join(sorted(B2.FAMREG.PIPELINE_DEFAULTS)) + "); "
                    "a run whose settings differ from the definition file needs --out-root (never the folder of the family)")
    a = ap.parse_args(); ROOT_RULE = a.root_rule
    if (a.canonical_anchor or a.set) and not a.family:
        sys.exit("STOPPED: a switch is given per family: name it with --family. Nothing was written.")
    try:
        OV = B2.FAMREG.pipeline_overrides(a.set, a.canonical_anchor)
    except B2.FAMREG.FamilyDefinitionError as e:
        sys.exit(f"STOPPED: {e}. Nothing was written.")
    if a.family and a.trees_dir:
        B2.FAMREG.refuse_comparison_run_into_family_folder(B2.FAMILIES[a.family], B2.FAMREG.pipeline_settings(B2.FAMILIES[a.family], OV)[0], a.out_root or B2.FAMREG.results_dir(a.family, "rebuilt_trees"),
                                                           B2.FAMREG.results_dir(a.family, "rebuilt_trees"), "b4_rebuilt_trees")
    if a.make_test_trees:
        print(json.dumps(make_test_trees(a.make_test_trees)))
    if a.trees_dir:
        B2.FAMREG.preflight([a.family] if a.family else B2.default_families(), "b4_rebuilt_trees", memory=False)          # 0.7.3: orthogroup-run check before the step
        for n in ([a.family] if a.family else B2.default_families()):
            i = run_family(n, a.trees_dir, os.path.join(a.out_root or B2.FAMREG.results_dir(n, "rebuilt_trees"), a.label), os.path.join(SCR, a.label), a.model_reports_dir, OV)
            print(n, json.dumps({k: i[k] for k in ("seconds", "subsets_with_a_tree", "end_to_end_by_tree_state", "microsynteny_vs_group", "primary_level_totals", "residual_by_scope", "copies_by_assignment_state")}))
            print(f"   NOTE ({i['groups_one_gar_one_mac_not_residual']} groups of one Gar + one Mac copy, not residual): " + P4.ONE_TO_ONE_NOTE)
            for t in i["trees"]:
                print("  ", {k: t.get(k) for k in ("subset_id", "state", "leaves_in_tree", "roots_run", "distinct_partitions_over_roots", "groups_root_stable", "groups_residual", "copies_unresolved_by_root", "full_root_set_groups_root_stable", "full_root_set_copies_unresolved_by_root", "member_sets_stable", "member_sets_unstable", "levels_not_assessable", "configurations_not_assessable")})

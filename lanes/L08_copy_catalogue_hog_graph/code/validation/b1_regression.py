"""B1: regression on the HISTORICAL family trees (build 1 / build 2; restricted gene universe) of the two pilot families.

  (i)  reproduce the behaviour of the existing codes: WL05 D2b (build 2) and array-catalogue scripts 21 + 25 (build 1);
  (ii) exercise the root-ensemble and stability code on real trees of 400-450 leaves with many tied roots.

Everything here is "regression on historical trees; restricted universe": NOT family results. No root is chosen.
    python -B validation/b1_regression.py [--family TRIM|CTL] [--out DIR]
Inputs: the frozen cuts fixtures/family_trim, fixtures/family_ctl (trees, L12 leaf table, D2b tables, script-21 summary, groups).
A checkpoint per setting is written to D: (json); a finished setting is not recomputed.
"""
import argparse, json, os, sys, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); sys.path.insert(0, CODE)
import gfcgraph as G
from gfcgraph.model import read_tsv, write_tsv

LANE = os.path.dirname(CODE); OUT = os.path.join(LANE, "RESULTS", "validation_TRIM_CTL_2026-11-29")
CKPT = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L08_validation_checkpoints"
LABEL = "REGRESSION on historical trees; restricted universe; method validation on an unfrozen catalogue: not family counts."
# species trees of WL05 D2 (copied verbatim from d2_common.py, md5 a5cb3106d844e9ff962b0368209a9651; nothing changed)
_CORE = ("((((Silurus_meridionalis,Silurus_aristotelis)Siluridae,{CLAR}Clariidae)SilClar,(Hemibagrus_wyckioides,(Tachysurus_vachellii,Tachysurus_fulvidraco)Tachysurus)Bagridae)SilBag,"
         "(((Ictalurus_furcatus,Ictalurus_punctatus)Ictalurus,Ameiurus_melas)Ictaluridae,Pangasianodon_hypophthalmus)IctPang)Core")
CLAR13 = "((Clarias_macrocephalus,Clarias_fuscus)MacClade,Clarias_gariepinus)"
CLAR16 = "((Clarias_macrocephalus,Clarias_fuscus)MacClade,((Clarias_gariepinus,Channallabes_apus)GarApus,Clarias_dussumieri)GarClade)"
MAIN13 = "(Neoarius_graeffei," + _CORE.format(CLAR=CLAR13) + ")Root;"
SENS17 = "(Trichomycterus_rosablanca,(Plotosus_lineatus,(Neoarius_graeffei," + _CORE.format(CLAR=CLAR16) + ")NeoRest)PloRest)Root;"
PROJECTED = ["Channallabes_apus", "Clarias_dussumieri", "Plotosus_lineatus", "Trichomycterus_rosablanca"]
HAP = {"Clarias_gariepinus": "Gar", "Clarias_macrocephalus": "Mac"}
SEVEN = ["Clarias_dussumieri", "Clarias_fuscus", "Clarias_gariepinus", "Clarias_macrocephalus", "Ictalurus_punctatus", "Silurus_aristotelis", "Tachysurus_fulvidraco"]
CLARIIDS5 = ["Channallabes_apus", "Clarias_dussumieri", "Clarias_fuscus", "Clarias_gariepinus", "Clarias_macrocephalus"]
# nodes of the imported schemes, from the L13 inventory (HOG_METHODOLOGY sections 2-4): taxa below the node, taxa the scheme samples
NODE_OF7_N2 = dict(node="N2 (7-species STAG tree)", below=["Clarias_dussumieri", "Clarias_fuscus", "Clarias_gariepinus", "Clarias_macrocephalus"], sampled=SEVEN, label="OrthoFinder 7-species N2")


def binding(fam, tree, species_tree, level, drop_species=(), drop_leaves=()):
    """node binding of ONE setting: the species tree pruned to the taxa of the gene tree actually read, and the taxa below `level`"""
    gt = fam.gt(tree, drop_species, drop_leaves); st = G.prune_species_tree(species_tree, set(gt.leaf.values()))[0]
    return G.node_binding(st, level, label=f"{tree}@{level}")
FAM = {"TRIM": dict(fix="family_trim", carrier="b2_GFC007", build1="b1_GFC007", others=["b1_GFC008", "b2_GFC009"], unit_labels=["GFC007", "GFC008", "GFC009"],
                    slug={"b2_GFC007": "ubiquitin_protein_ligase_trim16_like", "b1_GFC007": "ubiquitin_protein_ligase_trim16_like", "b1_GFC008": "tripartite_motif_containing_16_like", "b2_GFC009": "ubiquitin_isg15_ligase"}),
       "CTL": dict(fix="family_ctl", carrier="b2_GFC003", build1="b1_GFC003", others=["b2_GFC005", "b2_GFC003_consensus"], unit_labels=["GFC003", "GFC005"],
                   slug={"b2_GFC003": "c_type_lectin_domain", "b1_GFC003": "c_type_lectin_domain", "b2_GFC005": "cd209_antigen_like", "b2_GFC003_consensus": "c_type_lectin_domain"})}


def text(p):
    with open(p, encoding="utf-8") as f:
        return f.read()


class Family:
    def __init__(self, name):
        self.name = name; self.F = FAM[name]; self.dir = os.path.join(CODE, "fixtures", self.F["fix"]); self.trees = {}
        for t in [self.F["carrier"], self.F["build1"]] + self.F["others"]:
            p = os.path.join(self.dir, "trees", t + ".treefile")
            if os.path.exists(p):
                self.trees[t] = text(p)
        self.astral_c = text(os.path.join(self.dir, "trees", "species_tree_17sp_ASTRAL_collapsed.nwk")); self.astral = text(os.path.join(self.dir, "trees", "species_tree_17sp_ASTRAL.nwk"))
        self.gene = {}
        for r in read_tsv(os.path.join(self.dir, "L12_leaf_resolution.cut.tsv")):
            self.gene[r["leaf_id"]] = f"{r['hap']}:{r['gene_id']}"
        mem = read_tsv(os.path.join(self.dir, "membership_genome.cut.tsv"))
        self.members = {f"{r['hap']}:{r['gid']}" for r in mem if r["gfc_id"] in self.F["unit_labels"]}

    def gt(self, tree, drop_species=(), drop_leaves=()):
        return G.gene_tree_from_newick(self.trees[tree], drop_species=drop_species, drop_leaves=drop_leaves)

    def name_of(self, gt):
        return lambda i: self.gene.get(gt.label[i])


def ensemble(fam, tree, species_tree, level, roots, rule="species_overlap", min_support=None, support_index=0, drop_species=(), drop_leaves=(), tag=""):
    """the same extraction under every root of the list -> dict(parts {root key: partition}, info)"""
    ck = os.path.join(CKPT, f"{fam.name}__{tag}.json")
    if os.path.exists(ck):
        with open(ck, encoding="utf-8") as f:
            return json.load(f)
    t0 = time.time(); st = G.SpeciesTree(species_tree); gt = fam.gt(tree, drop_species, drop_leaves); nm = fam.name_of(gt); parts = {}; skipped = []; info = {}
    for spec in roots:
        try:
            rs = G.roots(gt, st, spec, rule)
        except G.RootError as e:
            skipped.append([json.dumps(spec) if isinstance(spec, dict) else spec, str(e)]); continue
        for key, r in rs:
            R = G.Rooted(gt, st, r, rule, min_support, support_index); calls = [n["call"] for n in R.node_table()]
            cls = key.split("#")[0].split(":")[0]
            parts[key] = G.partition_of(R, level, nm)
            info[key] = dict(root_class=cls, duplications=calls.count("duplication"), unresolved=calls.count("unresolved"), dup_calls=R.n_dup_calls, losses=R.losses, groups=len(set(parts[key].values())))
    out = dict(tag=tag, tree=tree, level=level, rule=rule, min_support=min_support, leaves=len(gt.leaf), gar=sum(1 for s in gt.leaf.values() if s == "Clarias_gariepinus"),
               mac=sum(1 for s in gt.leaf.values() if s == "Clarias_macrocephalus"), edges=len(gt.edges), parts=parts, info=info, skipped=skipped, seconds=round(time.time() - t0, 2))
    os.makedirs(CKPT, exist_ok=True)
    with open(ck, "w", encoding="utf-8") as f:
        json.dump(out, f)
    return out


def always_together(parts):
    """pairs of copies grouped together under EVERY root of the ensemble (no root is chosen), and the root-stable ('core') groups"""
    names = sorted(parts); common = set.intersection(*(set(p) for p in parts.values())) if parts else set()
    sets = []
    for n in names:
        g = {}
        for m, k in parts[n].items():
            if m in common:
                g.setdefault(k, set()).add(m)
        sets.append({frozenset(v) for v in g.values()})
    core = set.intersection(*sets) if sets else set()
    pairs = None
    for s in sets:
        p = {(a, b) for grp in s for a in grp for b in grp if a < b}; pairs = p if pairs is None else pairs & p
    return pairs or set(), core, common


def summarize(e):
    pairs, core, common = always_together(e["parts"]); distinct = {frozenset(frozenset(m for m, k in p.items() if k == kk) for kk in set(p.values())) for p in e["parts"].values()}
    gs = [v["groups"] for v in e["info"].values()]; tied = [k for k, v in e["info"].items() if v["root_class"] == "min_dup"]
    return dict(setting=e["tag"], tree=e["tree"], level=e["level"], rule=e["rule"], min_support=json.dumps(e["min_support"]), leaves=e["leaves"], gar_leaves=e["gar"], mac_leaves=e["mac"],
                roots_run=len(e["parts"]), tied_min_dup_roots=len(tied), roots_not_applicable="; ".join(f"{a}: {b}" for a, b in e["skipped"]), copies=len(common),
                groups_min=min(gs) if gs else "", groups_max=max(gs) if gs else "", distinct_partitions=len(distinct), root_stable_groups=len(core),
                copies_in_root_stable_groups=sum(len(c) for c in core), copies_unresolved_by_root=len(common) - sum(len(c) for c in core), pairs_together_under_every_root=len(pairs),
                seconds=e["seconds"])


def legacy_script25(fam, tree, species_tree, min_support=80.0, root_consistency=0.5, presplit=("N0", "N12")):
    """Emulation of scripts 21 + 25 for the regression only: supported duplications mapped to a pre-split node are pooled over ALL
    tied fewest-duplication roots (kept when called under >= root_consistency of them); each gene takes the smallest daughter set."""
    st = G.SpeciesTree(species_tree); gt = fam.gt(tree); rs = G.roots(gt, st, "min_dup"); count = {}; nm = fam.name_of(gt)
    for key, r in rs:
        R = G.Rooted(gt, st, r, "species_overlap", min_support, 0)
        for k in R.order:
            if R.kids[k] and R.call[k] == "duplication" and R.M[k] in presplit:
                ch = [frozenset(R.leaves(c)) for c in R.kids[k]]
                for i in range(len(ch)):
                    for j in range(i + 1, len(ch)):
                        if R.mask[R.kids[k][i]] & R.mask[R.kids[k][j]]:
                            count[frozenset((ch[i], ch[j]))] = count.get(frozenset((ch[i], ch[j])), 0) + 1
    sets = sorted({s for key, c in count.items() if c / len(rs) >= root_consistency for s in key}, key=lambda s: (len(s), sorted(s)))
    part = {}
    for i in sorted(gt.leaf):
        if nm(i):
            hit = next((n for n, s in enumerate(sets) if i in s), None); part[nm(i)] = "root" if hit is None else "set%d" % hit
    return part, len(rs), R.n_dup_calls, len(count)


def run(name, out):
    fam = Family(name); F = fam.F; os.makedirs(out, exist_ok=True); reg = []; t_all = time.time()
    add = lambda check, tree, source, expected, got, note="": reg.append(dict(family=name, check=check, tree=tree, expected_from=source, expected=expected, obtained=got, equal=str(expected) == str(got), note=note))
    # ---------------- (i) regression against WL05 D2b (build 2)
    d2 = {(r["tree"], r["run"]): r for r in read_tsv(os.path.join(fam.dir, "WL05_D2b_family_tree_reconciliation.cut.tsv"))}
    ev = read_tsv(os.path.join(fam.dir, "WL05_D2b_duplication_events_primary_root.cut.tsv"))
    for run_, stx, drop in (("REAL", MAIN13, PROJECTED), ("ALL", SENS17, [])):
        slug = F["slug"][F["carrier"]]; exp = d2[(slug, run_)]; st = G.SpeciesTree(stx); gt = fam.gt(F["carrier"], drop_species=drop); t0 = time.time(); rs = G.roots(gt, st, "min_dup"); R = G.Rooted(gt, st, rs[0][1])
        add(f"D2b {run_}: leaves", F["carrier"], "D2b_family_tree_reconciliation.tsv", exp["leaves"], len(gt.leaf)); add(f"D2b {run_}: candidate roots (edges)", F["carrier"], "same", exp["n_candidate_roots"], len(gt.edges))
        add(f"D2b {run_}: fewest duplication nodes", F["carrier"], "same", exp["min_dup_nodes"], R.n_dup_calls); add(f"D2b {run_}: tied roots", F["carrier"], "same", exp["n_tied_roots"], len(rs))
        add(f"D2b {run_}: losses at the primary root", F["carrier"], "same", exp["losses_primary_root"], R.losses, f"{time.time() - t0:.1f} s for all {len(gt.edges)} roots")
        theirs = sorted((r["gene_tree_node"], r["species_tree_node"]) for r in ev if r["tree"] == slug and r["run"] == run_)
        ours = sorted(("root" if n["node"] == "root" else str(n["tree_index"]), n["species_tree_node"]) for n in R.node_table() if n["call"] == "duplication")
        add(f"D2b {run_}: duplication nodes (node number, species-tree node) at the primary root", F["carrier"], "D2b_duplication_events_primary_root.tsv", len(theirs), len(ours),
            f"identical lists: {theirs == ours}; in both {len(set(theirs) & set(ours))}, only D2b {len(set(theirs) - set(ours))}, only here {len(set(ours) - set(theirs))}" + ("" if theirs == ours else " (another root among equal-loss ties changes the node list)"))
    # ---------------- (i) regression against scripts 21 + 25 (build 1)
    s21 = {r["fam"]: r for r in read_tsv(os.path.join(fam.dir, "script21_reconcile_summary.cut.tsv"))}; slug = F["slug"][F["build1"]]
    st = G.SpeciesTree(fam.astral_c); gt = fam.gt(F["build1"]); rs = G.roots(gt, st, "min_dup"); R = G.Rooted(gt, st, rs[0][1])
    add("script 21: leaves", F["build1"], "reconcile_summary.tsv", s21[slug]["leaves"], len(gt.leaf)); add("script 21: duplications at the best root", F["build1"], "same", s21[slug]["duplications_best_root"], R.n_dup_calls,
        "script 21 counts overlapping child PAIRS, this code counts nodes: equal on a binary tree")
    add("script 21: tied best roots", F["build1"], "same", s21[slug]["best_root_ties"], len(rs))
    part, n_roots, _, n_pooled = legacy_script25(fam, F["build1"], fam.astral_c)
    old = {f"{r['hap']}:{r['gid']}": r["hog"] for r in read_tsv(os.path.join(fam.dir, "hog_ml_build1.cut.tsv")) if r["slug"] == slug}
    s, rows = G.compare_partitions(part, old, "emulation of scripts 21+25 (this code)", "hog_n8_ml_sh80_c0.5_genes.tsv")
    add("script 25 groups (sh80, c0.5, N0 / N12) reproduced on membership", F["build1"], "hog_n8_ml_sh80_c0.5_genes.tsv", f"{s['groups_b']} groups, {s['pairs_together_b']} pairs together", f"{s['groups_a']} groups, {s['pairs_together_a']} pairs together",
        f"shared genes {s['shared_members']}; pairs together in both {s['pairs_together_both']}; identical groups {s['groups_identical']}; incompatible {s['groups_incompatible_a']}; ids differ by design (the old ids are not stable)")
    write_tsv(os.path.join(out, f"B1_regression_existing_methods_{name}.tsv"), reg, ["family", "check", "tree", "expected_from", "expected", "obtained", "equal", "note"], LABEL)
    # ---------------- (ii) root ensembles on real trees: one factor changed at a time from a base setting
    HC = [80, 95]; roots17 = ["min_dup", "midpoint", {"outgroup": ["Trichomycterus_rosablanca"]}]; roots13 = ["min_dup", "midpoint", {"outgroup": ["Neoarius_graeffei"]}]
    # the loss-aware root (fewest duplications, then fewest losses, ties kept) is its own sensitivity setting below (HOG.AUTH.I012)
    nonmem = None
    S = {}
    B = {}
    def E(tag, **k):
        S[tag] = ensemble(fam, tag=tag, **k); B[tag] = binding(fam, k["tree"], k["species_tree"], k["level"], k.get("drop_species", ()), k.get("drop_leaves", ())); return S[tag]
    c = F["carrier"]
    E("base__b2_ASTRALc17_N12_overlap_sh80ufb95", tree=c, species_tree=fam.astral_c, level="N12", roots=roots17, min_support=HC)
    E("support__none", tree=c, species_tree=fam.astral_c, level="N12", roots=roots17, min_support=None)
    E("support__sh80_only", tree=c, species_tree=fam.astral_c, level="N12", roots=roots17, min_support=80)
    E("rule__lca", tree=c, species_tree=fam.astral_c, level="N12", roots=roots17, min_support=HC, rule="lca")
    E("speciestree__ASTRAL_full17", tree=c, species_tree=fam.astral, level="N12", roots=roots17, min_support=HC)
    E("panel__13taxa_MAIN13_Clariidae", tree=c, species_tree=MAIN13, level="Clariidae", roots=roots13, min_support=HC, drop_species=PROJECTED)
    E("panel__17taxa_SENS17_Clariidae", tree=c, species_tree=SENS17, level="Clariidae", roots=roots17, min_support=HC)
    E("root__loss_aware_only", tree=c, species_tree=fam.astral_c, level="N12", roots=["min_dup_min_loss"], min_support=HC)
    E("level__N0_deepest", tree=c, species_tree=fam.astral_c, level="N0", roots=roots17, min_support=HC)
    E("level__N13_Gar_side", tree=c, species_tree=fam.astral_c, level="N13", roots=roots17, min_support=HC)
    E("tree__build1_sh80", tree=F["build1"], species_tree=fam.astral_c, level="N12", roots=roots17, min_support=80)
    # repertoire dimension: the tree without the copies that lie outside the largest cluster (location from the B2 candidate table)
    loc = {}; cp = os.path.join(LANE, "RESULTS", "tree_inputs_TRIM_CTL_2026-11-29", f"{name}_candidates.tsv")
    if os.path.exists(cp):
        loc = {r["copy_id"]: r["location"] for r in read_tsv(cp)}
    gt = fam.gt(c); drop = [gt.label[i] for i in gt.leaf if gt.leaf[i] in HAP and loc.get(fam.gene.get(gt.label[i]), "largest cluster") != "largest cluster"]
    E("repertoire__largest_cluster_only", tree=c, species_tree=fam.astral_c, level="N12", roots=roots17, min_support=HC, drop_leaves=drop)
    E("support__ufb95_only", tree=c, species_tree=fam.astral_c, level="N12", roots=roots17, min_support=[None, 95])
    for o in F["others"]:
        if o in fam.trees and o.endswith("_consensus"):
            # the recovered UFBoot consensus tree carries ONE support value (UFBoot): the 80 / 95 rule cannot be applied to it. It is read with
            # UFBoot >= 95 and compared with the ML tree read under the same rule (support__ufb95_only), so that only the topology differs.
            E(f"tree__{o}__ufb95", tree=o, species_tree=fam.astral_c, level="N12", roots=roots17, min_support=[95])
        elif o in fam.trees:
            E(f"tree__{o}", tree=o, species_tree=fam.astral_c, level="N12", roots=roots17, min_support=HC if o.startswith("b2") else 80)
    summ = [summarize(e) for e in S.values()]
    write_tsv(os.path.join(out, f"B1_settings_{name}.tsv"), summ, list(summ[0]), LABEL + "\nOne row per setting; every setting is an ENSEMBLE of roots (all tied fewest-duplication roots + midpoint + outgroup); no root is chosen.")
    base = S["base__b2_ASTRALc17_N12_overlap_sh80ufb95"]; bp, bcore, bcommon = always_together(base["parts"]); pairs = []; eff = []
    for tag, e in S.items():
        p, core, common = always_together(e["parts"]); sh = bcommon & common
        a = {x for x in bp if x[0] in sh and x[1] in sh}; b = {x for x in p if x[0] in sh and x[1] in sh}
        eq, shared_taxa, ra, rb = G.equivalent(B[base["tag"]]["below"], B[base["tag"]]["sampled"], B[tag]["below"], B[tag]["sampled"])
        row = dict(family=name, setting_a="base", setting_b=tag, node_a=B[base["tag"]]["node"], node_b=B[tag]["node"],
                   node_equivalence=("equivalent on the shared taxa: " + ", ".join(ra)) if eq else f"NOT equivalent ({', '.join(ra)} vs {', '.join(rb)}): comparison refused, counts left empty",
                   shared_copies=len(sh), pairs_always_together_a=len(a), pairs_always_together_b=len(b), in_both=len(a & b) if eq else "",
                   share_of_a_kept_in_b=round(len(a & b) / len(a), 4) if a and eq else "", share_of_b_kept_in_a=round(len(a & b) / len(b), 4) if b and eq else "",
                   jaccard=round(len(a & b) / len(a | b), 4) if (a | b) and eq else "")
        pairs.append(row)
        if tag != base["tag"]:
            eff.append(dict(family=name, factor=tag.split("__")[0], alternative=tag, node_equivalence=row["node_equivalence"], shared_copies=len(sh), jaccard_of_pairs_always_together=row["jaccard"], change=round(1 - row["jaccard"], 4) if row["jaccard"] != "" else ""))
    write_tsv(os.path.join(out, f"B1_setting_pairs_{name}.tsv"), pairs, list(pairs[0]), LABEL + "\nPairs of copies grouped together under EVERY root of a setting, compared with the base setting on shared copies.")
    eff.sort(key=lambda r: -(r["change"] or 0))
    write_tsv(os.path.join(out, f"B1_factor_effect_{name}.tsv"), eff, list(eff[0]), LABEL + "\nHow much one changed choice moves the root-stable pairs (1 - Jaccard against the base setting), largest first.")
    # ---------------- stability table of the base tree: dimensions root / topology / panel / repertoire
    cfgs = []
    def addc(tag, topology, panel, repertoire):
        for key, part in S[tag]["parts"].items():
            cfgs.append(dict(name=f"{tag}|{key}", root=key, topology=topology, panel=panel, repertoire=repertoire, partition=part))
    addc("base__b2_ASTRALc17_N12_overlap_sh80ufb95", "build2_ML", "17taxa", "tree_leaves"); addc("tree__build1_sh80", "build1_ML", "17taxa", "tree_leaves")
    addc("panel__13taxa_MAIN13_Clariidae", "build2_ML", "13taxa", "tree_leaves"); addc("repertoire__largest_cluster_only", "build2_ML", "17taxa", "largest_cluster_only")
    if "tree__b2_GFC003_consensus__ufb95" in S:      # alternative topology (HOG.TREE.I054 / HOG.AUTH.I017); its support rule is UFBoot >= 95 only (one support value in the file)
        addc("tree__b2_GFC003_consensus__ufb95", "build2_consensus (UFBoot >= 95 only)", "17taxa", "tree_leaves")
        addc("support__ufb95_only", "build2_ML (UFBoot >= 95 only)", "17taxa", "tree_leaves")
    t0 = time.time(); res = G.hog_stability(cfgs, {"topology": "build2_ML", "panel": "17taxa", "repertoire": "tree_leaves"}, level="Gar-Mac divergence (N12 / Clariidae)")
    stab_s = round(time.time() - t0, 1)
    gcols = ["level", "group", "n_members", "state", "overall_score", "root_score", "root_configurations", "topology_score", "topology_by_value", "panel_score", "panel_by_value", "repertoire_score",
             "repertoire_by_value", "seen_in_configurations", "evaluable_configurations", "core_members", "unstable_members", "members"]
    write_tsv(os.path.join(out, f"B1_stability_groups_{name}.tsv"), res["groups"], gcols, LABEL + f"\nEvery member set seen in at least one configuration ({len(cfgs)} configurations). Cut-offs (PROPOSAL): {json.dumps(res['cutoffs'])}.")
    write_tsv(os.path.join(out, f"B1_stability_copies_{name}.tsv"), res["copies"], ["level", "copy_id", "primary_state", "primary_group", "always_with_under_all_roots", "n_alternative_groups", "alternative_groups"], LABEL)
    write_tsv(os.path.join(out, f"B1_alternative_partitions_{name}.tsv"), res["partitions"], ["level", "partition", "n_configurations", "share", "n_groups", "n_copies", "topology_values", "panel_values", "repertoire_values", "root_values"], LABEL)
    states = {}
    for g_ in res["groups"]:
        states[g_["state"]] = states.get(g_["state"], 0) + 1
    cstate = {}
    for c_ in res["copies"]:
        cstate[c_["primary_state"]] = cstate.get(c_["primary_state"], 0) + 1
    # ---------------- comparison of the root-stable groups of the base with the other schemes (shared members; nothing merged)
    cand = read_tsv(os.path.join(fam.dir, "L13_candidates.cut.tsv")); comp = []
    core_part = {m: "core%d" % i for i, grp in enumerate(sorted(bcore, key=lambda s: sorted(s))) for m in grp}
    nb = B[base["tag"]]; n17 = dict(node="N8 (17-species STAG tree)", below=CLARIIDS5, sampled=nb["sampled"], label="DendroBLAST N8")
    nodes = {"OrthoFinder 7-species N2 HOG (independent method)": NODE_OF7_N2, "17-species DendroBLAST duplications cut at N8 (historical; not an N-level HOG)": n17,
             "build-1 ML groups of scripts 21 + 25 (historical)": binding(fam, F["build1"], fam.astral_c, "N12")}
    schemes = {"OrthoFinder 7-species N2 HOG (independent method)": {f"{r['hap']}:{r['copy_id']}": r["HOG_N2_OrthoFinder_7sp_DendroBLAST"] for r in cand if r["HOG_N2_OrthoFinder_7sp_DendroBLAST"]},
               "17-species DendroBLAST duplications cut at N8 (historical; not an N-level HOG)": {f"{r['hap']}:{r['copy_id']}": r["group_DendroBLAST_N8_derived"] for r in cand if r["group_DendroBLAST_N8_derived"]},
               "build-1 ML groups of scripts 21 + 25 (historical)": old}
    for sname, sp in schemes.items():
        try:                                    # every scheme comparison goes through the node-equivalence check (AUTH.OGHOG.I002)
            s, rows = G.compare_partitions_at_nodes(core_part, nb, sp, nodes[sname], "root-stable groups, base setting (build 2)", sname); rel = {}
        except ValueError as err:
            comp.append(dict(family=name, scheme_a="root-stable groups, base setting (build 2)", scheme_b=sname, node_a=nb["node"], node_b=nodes[sname]["node"], node_equivalence="REFUSED: " + str(err))); continue
        for r in rows:
            if r["scheme"].startswith("root-stable"):
                rel[r["relation"]] = rel.get(r["relation"], 0) + 1
        comp.append(dict(family=name, scheme_a=s["scheme_a"], scheme_b=sname, node_a=s["node_a"], node_b=s["node_b"], node_equivalence=s["node_equivalence"], n_shared_taxa_sampled=s["n_shared_taxa_sampled"],
                         copies_only_in_a=s["copies_only_in_a"], copies_only_in_b=s["copies_only_in_b"], shared_copies=s["shared_members"], groups_a=s["groups_a"], groups_b=s["groups_b"], pairs_together_a=s["pairs_together_a"],
                         pairs_together_b=s["pairs_together_b"], pairs_together_both=s["pairs_together_both"], share_of_a_pairs_kept_in_b=s["share_of_a_pairs_kept_in_b"],
                         share_of_b_pairs_kept_in_a=s["share_of_b_pairs_kept_in_a"], a_identical=rel.get("identical", 0), a_nested_in_b=rel.get("nested_in", 0), a_split_into_b=rel.get("split_into", 0),
                         a_incompatible=rel.get("incompatible", 0)))
    write_tsv(os.path.join(out, f"B1_scheme_comparison_{name}.tsv"), comp, list(max(comp, key=len)), LABEL + "\nOnly copies that have a root-stable group are compared (copies unresolved by root are left out, not forced).")
    info = dict(family=name, label=LABEL, configurations_in_stability=len(cfgs), stability_seconds=stab_s, group_states=states, copy_primary_states=cstate, distinct_partitions=len(res["partitions"]),
                settings={k: v["seconds"] for k, v in S.items()}, total_seconds=round(time.time() - t_all, 1), regression_checks=len(reg), regression_equal=sum(r["equal"] for r in reg),
                trees_present=sorted(fam.trees), trees_absent=[t for t in [F["carrier"], F["build1"]] + F["others"] if t not in fam.trees])
    with open(os.path.join(out, f"B1_run_info_{name}.json"), "w", encoding="utf-8") as f:
        json.dump(info, f, indent=1)
    run.state = dict(fam=fam, S=S, B=B, old=old, core_part=core_part, schemes=schemes, nodes=nodes, base=base)
    return info, reg, summ, eff, comp


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--family", choices=sorted(FAM)); ap.add_argument("--out", default=OUT); a = ap.parse_args()
    for n in ([a.family] if a.family else sorted(FAM)):
        info, reg, summ, eff, comp = run(n, a.out)
        print(json.dumps(info, indent=1))
        for r in reg:
            print("  ", "ok  " if r["equal"] else "DIFF", r["check"], "| expected", r["expected"], "| obtained", r["obtained"], "|", r["note"][:140])

"""b4: one imported gene tree -> root ensemble -> nested groups -> stability -> stored scheme -> figure data (addendum 5, items
HOG.FC03.I26 / I27; registry HOG.FC03.I093). Used by validation/b4_rebuilt_trees.py for the rebuilt subset trees.

No tied root is picked (author decision): the stored scheme holds the groups that are IDENTICAL under every root of the base
ensemble; a copy whose group changes with the root is stored as `unresolved_by_root` and is in no group. The scheme is a computed
ML-reconciliation scheme (it can be the scheme of record); its root attribute says 'every root of the ensemble'.
Support: SH-aLRT >= 80 and UFBoot >= 95 by default (settings); another rule must be passed explicitly and is written into the scheme.

B4 node fix (2026-11-30). Every requested level is resolved against the species tree pruned to the taxa of the gene tree
(reconcile.resolve_level: two or more descendant lineages of the level sampled AND a node with the same descendant taxa on the
shared sampling). A level that is not a node of the pruned tree is NOT_ASSESSABLE for this tree, with the reason and the missing
taxa; the other levels are still assigned; no group is made at that level and no other node stands in for it. The same holds for
every stability configuration (taxon panel, repertoire, alternative topology): a configuration whose own pruned species tree
lacks the level gives no partition and is listed as NOT_ASSESSABLE (it used to stop the run with 'N12 is not a node').

Group provenance (2026-12-01, for the figure lane): group_provenance() gives one row per stored group x level with the gene-tree
node that defines it, the two support values of the branch above that node, the high-confidence test, the roots under which
the group exists, the tree file and the substitution model. It reads the stored result; it changes nothing in the graph and
nothing in the tables of process_tree / figure_tables.

ROOT SET SINCE 0.7.6 (2026-12-08): the stored scheme holds the groups identical under every FEWEST-DUPLICATION root (author's rule; CORE_ROOTS =
AUTHOR_ROOTS = min_dup, every tie kept; since 0.7.7 WITHOUT the outgroup root, which is a sensitivity root). Point 1 below describes 0.7.0 - 0.7.5, where the loss-aware roots were the stored scheme; they
are now run inside the sensitivity set (DEFAULT_ROOTS) and stay selectable with root_rule('H19_loss_aware_2026-12-01').

Residual kind and root set (2026-12-01; change request of L28, coordinator decisions 33 and 39).
 1. ROOT SET. The stored scheme holds the groups identical under every LOSS-AWARE root: CORE_ROOTS = min_dup_min_loss (the
    fewest-duplication roots with the fewest losses, every tie kept) + the outgroup root where it can be applied. The root set
    used until now (DEFAULT_ROOTS = min_dup ties + min_dup_min_loss ties + midpoint, + outgroup) is run beside it as a
    SENSITIVITY output: per level `levels[L]["full_root_set"]`, per copy the columns state_full_root_set / group_full_root_set,
    per group root_stable_under_full_root_set. It decides nothing in the stored scheme except the caution flag of point 2.
    No tied root is picked (unchanged). The name DEFAULT_ROOTS and its value are unchanged because the L28 and L14 scripts
    import it as "the B4 root set as run"; the default of process_tree is CORE_ROOTS.
 2. RESIDUAL. reconcile.Rooted.hogs calls a group 'residual' when an unresolved duplication (support under the rule) at or
    above the level lies inside it: the group may hold more than one ancestral gene. A stored group whose member set is
    residual in ANY core-root reading of ANY configuration (the tree as delivered and the other stability configurations; scope
    'core_roots_all_configs', the default since 0.7.1, coordinator decision H1; 0.7.0 used 'core_roots' = the tree as delivered only) is stored with kind 'residual', its flags, and the state text RESIDUAL_TEXT; it is never reported as stable (the
    score-based state stays in stability_state_by_scores). The flags also say where else it was residual, without changing the
    kind: residual_under_sensitivity_roots (a reading of the full root set), residual_in_other_configuration (another
    topology, taxon panel or repertoire). Scope 'any_reading' makes these two count as well (more groups residual; on the
    planted cell with low support on other branches it returns correct groups as residual: reported, not the default).
 3. PER-COPY STATE (pass-through, no new method): assignment_state from the closed vocabulary ASSIGNMENT_STATES,
    assignment_cause, and discovery_source (the evidence sources of the catalogue copy, as the catalogue recorded them).
    copy_states() gives the same for EVERY catalogue copy, with reason_code for the copies that are in no tree, taken from the
    records of the pipeline step that dropped the copy (never from the look of a sequence; 'not_recorded' when no step
    recorded a reason).
"""
import hashlib, importlib
R = importlib.import_module(__package__ + ".reconcile")        # the package also exports a function named reconcile
from .stability import configurations_from_trees, hog_stability, recovered
from .integrate import catalogue_digest
from .trees import _support
from .version import __version__ as GFCGRAPH_VERSION

KIND = "ML-tree reconciliation (computed here)"
DEFAULT_ROOTS = ("min_dup", "min_dup_min_loss", "midpoint")     # the FULL root set (the B4 root set as run until 2026-12-01); now the sensitivity set
# 0.7.6 (2026-12-08; author decision ROOTRULE.SWITCH.TIMING, receipt of 8 Dec): the PRIMARY root set of the stored scheme is the author's rule of
# 29 Nov 2026: every fewest-duplication root, ties kept (0.7.6 only: + outgroup root; 0.7.7: outgroup root in the sensitivity set). The loss-aware roots (0.7.0 - 0.7.5: the stored scheme, coordinator
# decisions 33 / H19) are now part of the sensitivity set only. 'core' in every name below (CORE_ROOTS, core_roots_all_configs, residual_under_core_roots,
# core_* columns) means 'the primary root set of the stored scheme', whatever that set is; the tables name the roots that were run (root_set).
LOSS_AWARE_ROOTS = ("min_dup_min_loss",)                         # the fewest-duplication roots with the fewest losses: the stored scheme until 0.7.5
AUTHOR_ROOTS = ("min_dup",)                                      # every fewest-duplication root, ties kept: the stored scheme since 0.7.6
CORE_ROOTS = AUTHOR_ROOTS
SENSITIVITY_ROOTS = DEFAULT_ROOTS
ROOT_SET_LOSS_AWARE = "loss-aware roots (min_dup_min_loss, every tie kept; + outgroup root where applicable)"
# 0.7.7 (2026-12-08, verify fix 1): the outgroup root is NOT part of the primary set of the author's rule ("loss-aware, midpoint and informative-outgroup roots as
# sensitivity"); in 0.7.6 it still was (scheme token every_fewest_duplication_root+outgroup). It is run inside the sensitivity set.
ROOT_SET_AUTHOR = "fewest-duplication roots (min_dup, every tie kept)"
ROOT_SET_CORE = ROOT_SET_AUTHOR
ROOT_SET_FULL = "full root set (min_dup ties + min_dup_min_loss ties + midpoint; + outgroup root where applicable): sensitivity"
# Root rules by name. 'author_2026-11-29' is the author's rule (29 Nov, confirmed 3 Dec 2026: "all duplication-minimizing roots, ties kept, are the primary
# set; loss-aware, midpoint and informative-outgroup roots are sensitivity comparisons") and the DEFAULT since 0.7.6. The earlier scheme stays selectable
# for comparisons: process_tree(..., **root_rule("H19_loss_aware_2026-12-01")).
ROOT_RULES = {"H19_loss_aware_2026-12-01": dict(roots=LOSS_AWARE_ROOTS, sensitivity_roots=DEFAULT_ROOTS, label=ROOT_SET_LOSS_AWARE, outgroup_primary=True,
                                                 note="stored scheme of gfcgraph 0.7.0 - 0.7.5 (coordinator decision H19): loss-aware roots primary"),
              "author_2026-11-29": dict(roots=AUTHOR_ROOTS, sensitivity_roots=DEFAULT_ROOTS, label=ROOT_SET_AUTHOR, outgroup_primary=False,
                                        note="author rule: every fewest-duplication root is primary, ties kept; loss-aware and midpoint roots are sensitivity")}
ROOT_RULE_DEFAULT = "author_2026-11-29"
FROM_ROOT_RULE = "roots of the default root rule"          # default of process_tree(roots=...): resolved when the function is called


def root_rule(name=None):
    """-> dict(roots=..., sensitivity_roots=...) for process_tree(**root_rule(name)); no name = the default rule at the time of the call"""
    name = name or ROOT_RULE_DEFAULT
    if name not in ROOT_RULES:
        raise KeyError(f"unknown root rule {name!r}; known: {sorted(ROOT_RULES)}")
    return dict(roots=ROOT_RULES[name]["roots"], sensitivity_roots=ROOT_RULES[name]["sensitivity_roots"], outgroup_primary=ROOT_RULES[name]["outgroup_primary"])


def root_set_label(rspecs, sensitivity=False):
    """the text written in the tables for the roots that were RUN (until 0.7.5 the loss-aware text was written whatever the roots were)"""
    core = tuple(r for r in rspecs if isinstance(r, str))
    if sensitivity:
        return ROOT_SET_FULL if core == DEFAULT_ROOTS else "sensitivity root set (" + " + ".join(core) + "; + outgroup root where applicable)"
    if core == LOSS_AWARE_ROOTS:
        return ROOT_SET_LOSS_AWARE
    if core == AUTHOR_ROOTS:
        return ROOT_SET_AUTHOR + ("" if len(core) == len(rspecs) else " + outgroup root (as run in 0.7.6)")
    if core == DEFAULT_ROOTS:
        return ROOT_SET_FULL.replace(": sensitivity", "")
    return "roots " + " + ".join(core) + " (every tie kept; + outgroup root where applicable)"
RESIDUAL_TEXT = "residual: may hold > 1 ancestral gene"
# Residual scope (fix round of 2026-12-01, verifier F1 / F2 / F5, coordinator decision H1). Which rooted readings make a member set 'residual':
#   core_roots_all_configs  DEFAULT: a core-root (loss-aware) reading of ANY configuration: the tree as delivered AND the other stability
#                           configurations (taxon panel, tree type / topology, repertoire), which are all run under the core roots;
#   core_roots              the tree as delivered under the core roots only (the default of 0.7.0);
#   any_reading             the above and the readings of the sensitivity roots (min_dup, midpoint).
# The sensitivity roots never change the kind under the default: they stay a flag (residual_under_sensitivity_roots) and a table.
# The other configurations exist at the PRIMARY level only (stability is computed there), so at a deeper level (N0) the default
# and core_roots give the same kind. The same rule is applied to stored and to non-stored member sets (B4_stability_groups).
RESIDUAL_SCOPES = ("core_roots_all_configs", "core_roots", "any_reading")
RESIDUAL_SCOPE = "core_roots_all_configs"   # any_reading is not the default: on planted cell B4-7 it returns a correct two-group answer as residual in 11 of 20 replicates
ONE_TO_ONE_NOTE = ("a group of one Gar and one Mac copy, kind hog, is ONE GROUP IN THE GENE TREE, not proof of one ancestral gene: after reciprocal loss of two "
                   "older paralogues (each kept on one side only) the gene tree is a speciation pattern and no tree method can tell the two cases apart (planted cell LIMIT-1)")
RESIDUAL_SOURCE_FLAGS = ("residual_under_core_roots", "residual_under_sensitivity_roots", "residual_in_other_configuration")
# closed vocabulary of the per-copy assignment state (author requirement of 2026-12-01, section D points 2-4)
ASSIGNMENT_STATES = ("assigned_root_stable_group",      # in a group identical under every core root, kind hog / singleton
                     "in_residual_group",               # in a group identical under every core root that is residual (may hold > 1 ancestral gene)
                     "unresolved_after_analysis",       # the analysis ran and gave no group: assignment_cause says why
                     "leaf_excluded_from_assignment",   # a leaf of the tree whose copy is excluded (assembly interval / rule): no group by rule
                     "not_in_tree",                     # not a leaf of any delivered tree: reason_code says why (as recorded by the pipeline)
                     "analysis_not_completed")          # a tree input whose subset tree was not delivered: temporary state, not a result
ASSIGNMENT_CAUSES = ("", "unresolved_by_root", "gar_mac_level_not_assessable", "not_grouped_at_this_level", "unresolved_duplication_inside_group_support_below_rule",
                     "excluded_copy", "no_tree_file_delivered_for_the_subset", "no_requested_level_assessable", "see_reason_code")


def state_with_kind(state, group_kind=""):
    """ONE column that a reader can use alone (verifier F6): the old `state` with the kind of the group written into it, so that
    a copy of a residual group is never read as a copy of a resolved ancestral gene"""
    if state != "assigned":
        return state
    return {"residual": "assigned: residual group (may hold > 1 ancestral gene)", "hog": "assigned: group of kind hog", "singleton": "assigned: group of kind singleton"}.get(group_kind, "assigned: group kind not recorded")


def root_set_token(rspecs):
    """the root set as one token of the scheme id (no '|' and no ':')"""
    names = [r if isinstance(r, str) else "outgroup" for r in rspecs]; core = [n for n in names if n != "outgroup"]
    base = "every_loss_aware_root" if tuple(core) == LOSS_AWARE_ROOTS else "every_fewest_duplication_root" if tuple(core) == AUTHOR_ROOTS else "every_root_of_the_full_set" if tuple(core) == DEFAULT_ROOTS else "every_root_of_" + ("+".join(core) or "no_named_root")
    return base + ("+outgroup" if "outgroup" in names else "")


def root_specs(roots, outgroup=None):
    return list(roots or ()) + ([{"outgroup": list(outgroup)}] if outgroup else [])


def group_kind_over(S, configs):
    """kind of the member set S over the configurations in which the copies of S that are present form ONE WHOLE group (the
    'recovered' rule of stability): -> dict(kind, flags (sorted union of the reconcile flags), kinds {kind: n readings},
    n_readings, residual_in [configuration names]). 'residual' in ANY such reading makes the set residual."""
    S = frozenset(S); kinds = {}; flags = set(); res = []; n = 0
    for c in configs:
        gk = c.get("group_kinds"); p = c["partition"]
        if gk is None:
            continue
        by = c.get("_by_anchor")
        if by is None:
            by = {}
            for m, a in p.items():
                by.setdefault(a, set()).add(m)
            c["_by_anchor"] = by
        here = {m for m in S if m in p}
        if not here:
            continue
        a = p[next(iter(here))]
        if by[a] != here:
            continue
        k, fl = gk.get(a, ("", ())); kinds[k] = kinds.get(k, 0) + 1; flags |= set(fl); n += 1
        if k == "residual":
            res.append(c["name"])
    kind = "residual" if res else ("singleton" if len(S) == 1 else "hog")
    return dict(kind=kind, flags=sorted(flags), kinds=kinds, n_readings=n, residual_in=res)


def assignment_state(state, group_kind="", primary_level_assessable=True):
    """closed-vocabulary state of a copy that IS a leaf of a processed tree, from the columns of the copies table
    -> (assignment_state, assignment_cause)"""
    if state == "excluded_interval":
        return "leaf_excluded_from_assignment", "excluded_copy"
    if not primary_level_assessable:
        return "unresolved_after_analysis", "gar_mac_level_not_assessable"
    if state == "assigned":
        return ("in_residual_group", "unresolved_duplication_inside_group_support_below_rule") if group_kind == "residual" else ("assigned_root_stable_group", "")
    if state == "unresolved_by_root":
        return "unresolved_after_analysis", "unresolved_by_root"
    return "unresolved_after_analysis", "not_grouped_at_this_level"


# ---------------------------------------------------------------------------------------------- per-copy state (2026-12-01, pass-through)
# reason_code = a fixed code for a reason text that a pipeline step RECORDED (the text itself is kept verbatim beside it). The
# table maps the beginning of the recorded text to the code; a recorded text that is not in the table gets
# 'recorded_reason_without_code' (the text is still shown), and a copy for which no step recorded anything gets 'not_recorded'.
# Nothing here looks at a sequence. Recording steps: catalogue (copies.build_copies: exclusion BED, long-alignment rule),
# broad eligibility (eligibility.tree_eligibility), subset definition (subsets.select_sequences / export_subsets).
REASON_CODES = (
    ("rule:long_spliced_alignment", "long_spliced_alignment_rule"),
    ("excluded by rule long_spliced_alignment", "long_spliced_alignment_rule"),          # 0.7.4 (L64): wording of eligibility.exclusion_reasons for a row excluded by the rule
    ("copy in an excluded assembly interval", "excluded_assembly_interval"),
    ("duplicate record of one physical copy", "duplicate_record_of_one_copy"),
    ("isoform not chosen", "isoform_not_chosen"),
    ("membership rejected", "membership_rejected"),
    ("no protein sequence", "no_protein_sequence"),
    ("internal stop codon in the protein", "internal_stop_codon"),
    ("more than", "unknown_residues_above_limit"),
    ("low-complexity sequence only", "low_complexity_sequence"),
    ("fragment: length", "fragment_below_length_limit"),
    ("length outlier", "length_outlier_above_limit"),
    ("no family-defining domain", "no_family_domain_in_annotation"),
    ("no supported candidate and no family domain", "subset_without_supported_candidate_or_family_domain"),
    ("no eligible Gar / Mac copy", "subset_without_eligible_gar_mac_copy"),
    ("fewer than", "subset_below_minimum_tree_size"),
    ("in no revised group", "in_no_revised_group"),
)
REASON_NOT_RECORDED = "not_recorded"; REASON_NO_CODE = "recorded_reason_without_code"
REASON_VOCABULARY = tuple(dict.fromkeys(c for _, c in REASON_CODES)) + (REASON_NO_CODE, REASON_NOT_RECORDED)


def split_reasons(text):
    """a recorded reasons cell ('a; b (x; y); c') -> ['a', 'b (x; y)', 'c']: split on '; ' outside parentheses only"""
    out, cur, depth = [], "", 0; text = str(text or "")
    i = 0
    while i < len(text):
        ch = text[i]
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth = max(0, depth - 1)
        if ch == ";" and depth == 0 and text[i + 1:i + 2] == " ":
            out.append(cur.strip()); cur = ""; i += 2; continue
        cur += ch; i += 1
    if cur.strip():
        out.append(cur.strip())
    return [x for x in out if x]


def reason_codes(texts):
    """recorded reason texts (list, or one cell) -> list of codes in the recorded order, without repeats"""
    if isinstance(texts, str):
        texts = split_reasons(texts)
    out = []
    for x in texts or []:
        code = next((c for pre, c in REASON_CODES if str(x).startswith(pre)), REASON_NO_CODE)
        if code not in out:
            out.append(code)
    return out


def exclusion_reason(exclusion_names):
    """exclusion recorded by the catalogue for one copy -> (codes, text as recorded)"""
    names = [str(x) for x in (exclusion_names if isinstance(exclusion_names, (list, tuple, set)) else [exclusion_names] if exclusion_names else [])]
    codes = []
    for n in names:
        c = "long_spliced_alignment_rule" if n.startswith("rule:long_spliced_alignment") else "excluded_assembly_interval"
        if c not in codes:
            codes.append(c)
    return codes or ["excluded_assembly_interval"], "excluded by the catalogue: " + ("; ".join(names) if names else "interval name not recorded")


AT_CATALOGUE = "catalogue step (gfcgraph.copies.build_copies: exclusion BED / long spliced alignment rule; exclusion ledger)"
AT_SUBSETS = "subset definition step (gfcgraph.subsets.select_sequences / export_subsets; table <FAM>_not_in_any_tree.tsv)"
AT_BROAD = "broad eligibility step (gfcgraph.eligibility.tree_eligibility of this run; table <FAM>_eligibility.tsv)"
AT_NONE = "no step recorded a reason for this copy"


def state_outside_trees(excluded=False, exclusion_names=(), subset_reasons=(), broad_reasons=(), tree_input_subset="", subset_tree_delivered=False, subset_scheme_stored=True):
    """State of a catalogue copy that is NOT a leaf of a processed tree, from what the pipeline recorded. Pure function.
    excluded / exclusion_names: the copy node of the catalogue; subset_reasons: the recorded reason cells of the subset step for
    this copy (list of texts); broad_reasons: the reasons of the broad eligibility step of this run (list); tree_input_subset:
    the subset whose T1 input holds the copy ('' if none); subset_tree_delivered: a tree file of that subset was read;
    subset_scheme_stored: that tree gave a scheme (False = no requested level is a node of its pruned species tree).
    -> dict(assignment_state, assignment_cause, reason_code (';'-joined), reason_recorded_text, reason_recorded_at)"""
    if tree_input_subset:
        if not subset_tree_delivered:
            return dict(assignment_state="analysis_not_completed", assignment_cause="no_tree_file_delivered_for_the_subset", reason_code="",
                        reason_recorded_text=f"tree input of {tree_input_subset}; no tree file of this subset was delivered to this run", reason_recorded_at="this run (B4 command: trees folder)")
        if not subset_scheme_stored:
            return dict(assignment_state="unresolved_after_analysis", assignment_cause="no_requested_level_assessable", reason_code="",
                        reason_recorded_text=f"tree of {tree_input_subset} read; no requested level is a node of its pruned species tree (see B4_level_assessability)", reason_recorded_at="this run (B4 command)")
        return dict(assignment_state="not_in_tree", assignment_cause="see_reason_code", reason_code=REASON_NOT_RECORDED,
                    reason_recorded_text=f"tree input of {tree_input_subset}, absent from the leaves mapped in the delivered tree", reason_recorded_at=AT_NONE + " (a leaf left out between the T1 FASTA and the tree file is not reported to L08)")
    codes, texts, at = [], [], []
    if excluded:
        c, x = exclusion_reason(exclusion_names); codes += c; texts.append(x); at.append(AT_CATALOGUE)
    sub = [y for x in (subset_reasons or []) for y in split_reasons(x)]
    if sub:
        codes += [c for c in reason_codes(sub) if c not in codes]; texts += [x for x in dict.fromkeys(sub)]; at.append(AT_SUBSETS)
    elif broad_reasons and not excluded:
        br = list(broad_reasons) if not isinstance(broad_reasons, str) else split_reasons(broad_reasons)
        codes += [c for c in reason_codes(br) if c not in codes]; texts += br; at.append(AT_BROAD)
    if not codes:
        return dict(assignment_state="not_in_tree", assignment_cause="see_reason_code", reason_code=REASON_NOT_RECORDED, reason_recorded_text="", reason_recorded_at=AT_NONE)
    return dict(assignment_state="not_in_tree", assignment_cause="see_reason_code", reason_code=";".join(codes), reason_recorded_text=" | ".join(texts), reason_recorded_at=" + ".join(at))


def write_newick(gt, name_of=None):
    """unrooted Newick of a (pruned) reconcile.GeneTree: support labels and branch lengths kept; leaf names through name_of"""
    name_of = name_of or (lambda i: gt.label[i]); start = next((i for i in sorted(gt.nbr) if i not in gt.leaf), None)
    if start is None:
        return "(" + ",".join(name_of(i) for i in sorted(gt.leaf)) + ");"
    def sub(u, p):
        k = frozenset((u, p)); ln = f":{gt.len.get(k, 0.0):.10g}"
        if u in gt.leaf:
            return name_of(u) + ln
        sup = gt.sup.get(k); lab = "/".join(f"{x:g}" for x in sup) if sup else ""
        return "(" + ",".join(sub(w, u) for w in sorted(gt.nbr[u]) if w != p) + ")" + lab + ln
    return "(" + ",".join(sub(w, start) for w in sorted(gt.nbr[start])) + ");"


def _core(parts):
    """groups identical under every partition of the list, over the copies present in all of them -> (core sets, unresolved copies)"""
    common = set.intersection(*(set(p) for p in parts)) if parts else set(); sets = []
    for p in parts:
        g = {}
        for m, k in p.items():
            if m in common:
                g.setdefault(k, set()).add(m)
        sets.append({frozenset(v) for v in g.values()})
    core = set.intersection(*sets) if sets else set()
    return sorted(core, key=lambda s: sorted(s)), sorted(common - {m for s in core for m in s})


def _n_partitions(cfg):
    return len({frozenset(frozenset(m for m, k in c["partition"].items() if k == kk) for kk in set(c["partition"].values())) for c in cfg})


def process_tree(graph, tree_id, species_tree, levels, roots=FROM_ROOT_RULE, outgroup=None, min_support=R.FROM_SETTINGS, alt_topologies=None, panels=None, repertoires=None,
                 pair_support=None, max_tied=None, prefix="MLREC", sensitivity_roots=SENSITIVITY_ROOTS, residual_scope=RESIDUAL_SCOPE, outgroup_primary=None):
    """levels: species-tree nodes, deepest first; the LAST one is the primary comparative level (the Gar-Mac ancestor).
    roots: the root set of the STORED scheme (default CORE_ROOTS = the fewest-duplication roots since 0.7.6; the outgroup root is added when `outgroup` is given);
    sensitivity_roots: the root set run beside it as a reported sensitivity (default the full root set DEFAULT_ROOTS; None or ()
    = not run); it never changes the membership of a stored group.
    residual_scope: which rooted readings can make a stored group 'residual' (RESIDUAL_SCOPES; default RESIDUAL_SCOPE). The flags
    residual_under_core_roots / residual_under_sensitivity_roots / residual_in_other_configuration are written under either scope.
    alt_topologies: {label: (tree_id, min_support)} other imported trees with the same leaves; panels: {label: [species dropped]};
    repertoires: {label: [leaf labels dropped]}; pair_support: optional function(members) -> (pairs, supported pairs) (microsynteny).
    Returns dict(scheme, levels {level: dict(groups, unresolved, n_roots, partitions, kinds {member set: dict(kind, flags, ...)},
    full_root_set dict(groups, unresolved, n_roots, partitions))}, stability (hog_stability result at the primary level; every
    group row also carries group_kind, group_flags, state_by_scores, and state = RESIDUAL_TEXT for a residual member set),
    skipped roots, copies table, root_specs, sensitivity_root_specs, sensitivity (one row per level: both root sets side by
    side)). Stores the scheme (nested levels) in the graph.
    Also returned: level_states {requested level: reconcile.resolve_level result}, levels_assigned (requested levels that are nodes
    of the pruned species tree, same order), primary_level (the last assigned level; equal to primary_level_requested unless that
    one is NOT_ASSESSABLE, which the copies table then says in its column group_<level>), not_assessable (rows: the levels of this
    tree and the stability configurations that could not be assessed, each with its reason and missing taxa)."""
    if residual_scope not in RESIDUAL_SCOPES:
        raise ValueError(f"residual_scope must be one of {RESIDUAL_SCOPES}")
    N = graph.nodes; T = N[f"TR|{tree_id}"]; ms = R.resolve_min_support(graph, min_support, f"b4.process_tree({tree_id})")
    if isinstance(roots, str) and roots == FROM_ROOT_RULE:          # 0.7.6: no roots named = the roots of the default root rule, read at call time
        roots = ROOT_RULES[ROOT_RULE_DEFAULT]["roots"]
        if outgroup_primary is None:
            outgroup_primary = ROOT_RULES[ROOT_RULE_DEFAULT]["outgroup_primary"]
    if outgroup_primary is None:                                    # roots named by the caller without the switch: the outgroup root is primary, as before 0.7.7
        outgroup_primary = True
    rspecs = root_specs(roots, outgroup if outgroup_primary else None); sspecs = root_specs(sensitivity_roots, outgroup) if sensitivity_roots else []
    ROOT_SET_CORE = root_set_label(rspecs); ROOT_SET_FULL = root_set_label(sspecs, sensitivity=True)          # local names: the labels of the roots of THIS call (same texts as before for the default roots)
    st_full = R.SpeciesTree(species_tree) if not isinstance(species_tree, R.SpeciesTree) else species_tree
    gt = R.gene_tree_from_graph(graph, tree_id); st, removed, collapsed = R.prune_species_tree(st_full, set(gt.leaf.values()))
    taxa = set(gt.leaf.values()); lstate = {x: R.resolve_level(st_full, x, st, taxa) for x in levels}; requested = list(levels)
    missing = [x for x in requested if lstate[x]["state"] == R.NOT_ASSESSABLE]; levels = [x for x in requested if x not in missing]
    na = [dict(tree_id=tree_id, configuration="ML|all_taxa_of_the_tree|all_leaves", level=x, state=R.NOT_ASSESSABLE, reason=lstate[x]["reason"], taxa_missing=lstate[x]["taxa_missing"]) for x in missing]
    if not levels:
        return dict(scheme="", state=f"level(s) {missing} do not exist in the species tree pruned to the taxa of this tree (species removed: {removed}): no group can be cut at them", levels={}, stability=None, skipped=[],
                    level_states=lstate, levels_assigned=[], primary_level="", primary_level_requested=requested[-1], not_assessable=na)
    base = dict(topology="ML", panel="all_taxa_of_the_tree", repertoire="all_leaves")
    def spec(level_tree=tree_id, **k):
        d = dict(topology="ML", tree_id=level_tree, species_tree=st_full.text, panel="all_taxa_of_the_tree", repertoire="all_leaves", roots=rspecs, min_support=ms, max_tied=max_tied); d.update(k); return d
    out_levels = {}; skipped = []; cfg_core = {}; cfg_sens = {}
    for X in levels:
        cfg, sk = configurations_from_trees(graph, [spec()], X); skipped = sk; cfg_core[X] = cfg
        core, unres = _core([c["partition"] for c in cfg]); out_levels[X] = dict(groups=core, unresolved=unres, n_roots=len(cfg), partitions=_n_partitions(cfg))
        # sensitivity: the SAME extraction under the full root set (reported beside; never stored as the scheme)
        scfg, ssk = configurations_from_trees(graph, [spec(roots=sspecs)], X) if sspecs else ([], []); cfg_sens[X] = scfg
        fcore, funres = _core([c["partition"] for c in scfg]) if scfg else ([], [])
        out_levels[X]["full_root_set"] = dict(run=bool(scfg), groups=fcore, unresolved=funres, n_roots=len(scfg), partitions=_n_partitions(scfg) if scfg else 0,
                                              roots_not_applicable=[x for x in ssk if x.get("state") != R.NOT_ASSESSABLE])
    X = levels[-1]; specs = [spec()]
    for lab, (tid, tms) in sorted((alt_topologies or {}).items()):
        specs.append(spec(tid, topology=lab, min_support=tms))
    for lab, drop in sorted((panels or {}).items()):
        specs.append(spec(panel=lab, drop_species=list(drop)))
    for lab, drop in sorted((repertoires or {}).items()):
        specs.append(spec(repertoire=lab, drop_leaves=list(drop)))
    cfgs, sk2 = configurations_from_trees(graph, specs, X); stab = hog_stability(cfgs, base, micro=pair_support, level=X)
    isbase = lambda c: all(c[d] == base[d] for d in base); other = [c for c in cfgs if not isbase(c)]
    # ---- kind and flags of every stored group: residual in ANY reading in which the member set is one whole group
    def kind_of(S, L):
        kc = group_kind_over(S, cfg_core[L]); ks = group_kind_over(S, cfg_sens[L]); ko = group_kind_over(S, other) if L == X else dict(kind="", flags=[], kinds={}, n_readings=0, residual_in=[])
        src = [f for f, k in zip(RESIDUAL_SOURCE_FLAGS, (kc, ks, ko)) if k["residual_in"]]
        by_scope = {"core_roots": bool(kc["residual_in"]), "core_roots_all_configs": bool(kc["residual_in"] or ko["residual_in"]), "any_reading": bool(src)}
        kind = "residual" if by_scope[residual_scope] else ("singleton" if len(S) == 1 else "hog")
        # flags: the reconcile flags of the readings of the scope (so 'unresolved_node_inside' appears only on a group of kind residual),
        # then the flags that say where the member set was residual (written under either scope)
        rf = set(kc["flags"]) | (set(ko["flags"]) if residual_scope != "core_roots" else set()) | (set(ks["flags"]) if residual_scope == "any_reading" else set())
        rf = (rf | {"unresolved_node_inside", "low_support_inside"}) if kind == "residual" else rf - {"unresolved_node_inside"}
        return dict(kind=kind, flags=sorted(rf) + src, residual_by_scope=by_scope,
                    kind_under_core_roots=kc["kind"], core_readings=kc["n_readings"], core_readings_residual=len(kc["residual_in"]),
                    sensitivity_readings_with_group=ks["n_readings"], sensitivity_readings_residual=len(ks["residual_in"]),
                    other_configurations_with_group=ko["n_readings"], other_configurations_residual=len(ko["residual_in"]),
                    root_stable_under_full_root_set=("not_run" if not cfg_sens[L] else "yes" if frozenset(S) in {frozenset(g) for g in out_levels[L]["full_root_set"]["groups"]} else "no"),
                    full_root_set_share_of_roots_with_group=(round(sum(1 for c in cfg_sens[L] if recovered(frozenset(S), c["partition"])) / len(cfg_sens[L]), 4) if cfg_sens[L] else ""))
    for L in levels:
        out_levels[L]["kinds"] = {frozenset(S): kind_of(S, L) for S in out_levels[L]["groups"]}
    fset = {frozenset(g) for g in out_levels[X]["full_root_set"]["groups"]}
    for gr in stab["groups"]:                    # every member set seen at the primary level (stored or not): same rule
        # the SAME scope for stored and non-stored member sets (verifier F5): core_roots = the tree as delivered under the core roots;
        # core_roots_all_configs = every configuration (all run under the core roots); any_reading = these and the sensitivity roots
        scope_cfgs = [c for c in cfgs if isbase(c)] if residual_scope == "core_roots" else cfgs + (cfg_sens[X] if residual_scope == "any_reading" else [])
        k = group_kind_over(gr["members"], scope_cfgs); stored = out_levels[X]["kinds"].get(frozenset(gr["members"])); kall = group_kind_over(gr["members"], cfgs + cfg_sens[X])
        gr["group_kind"] = stored["kind"] if stored else k["kind"]
        gr["group_flags"] = list(stored["flags"]) if stored else (k["flags"] + (["residual_in_a_configuration"] if k["residual_in"] else []) + (["residual_outside_the_scope"] if kall["residual_in"] and not k["residual_in"] else []))
        gr["readings_with_group"] = k["n_readings"]; gr["readings_residual"] = len(k["residual_in"]); gr["state_by_scores"] = gr["state"]
        gr["root_stable_under_core_roots"] = "yes" if stored else "no"
        gr["root_stable_under_full_root_set"] = "not_run" if not cfg_sens[X] else "yes" if frozenset(gr["members"]) in fset else "no"
        if gr["group_kind"] == "residual":
            gr["state"] = RESIDUAL_TEXT          # a residual member set is never reported as stable; the score-based state stays in state_by_scores
    # ---- store: nested groups identical under every core root; ids from the member set (reproducible)
    sup = "none" if ms is None else "+".join("x" if m is None else f"{m:g}" for m in ms) if isinstance(ms, (list, tuple)) else f"{ms:g}"
    # scheme id (fix round 2026-12-01, verifier F3): it carries the root set, the residual scope and the package version, so a scheme of an
    # earlier run (full root set, id '...|every_root_of_the_ensemble|species_overlap|s80+95') and of this code never share one string
    scheme = f"{prefix}|{tree_id}~{T['md5'][:8]}|{root_set_token(rspecs)}|species_overlap|s{sup}|residual_{residual_scope}|gfcgraph_{GFCGRAPH_VERSION}"; R.drop_scheme(graph, scheme); dig = catalogue_digest(graph)
    common = dict(scheme=scheme, tree_id=tree_id, tree_md5=T["md5"], root="every root of the ensemble (no root chosen): " + ", ".join(str(r) for r in rspecs), rule="species_overlap", min_support=ms,
                  species_tree_md5=st.md5, method="gfcgraph.b4 root-stable groups of reconcile.Rooted.hogs", status="PROVISIONAL", catalogue_digest=dig)
    state_of = {c["copy_id"]: c for c in stab["copies"]}; gstate = {tuple(g["members"]): g for g in stab["groups"]}; node_of = {}
    for li, L in enumerate(levels):
        for S in out_levels[L]["groups"]:
            hid = f"{L}.g{hashlib.md5(';'.join(sorted(S)).encode()).hexdigest()[:8]}"; node = f"HG|{scheme}|{hid}"; gs = gstate.get(tuple(sorted(S)), {}) if L == X else {}
            kd = out_levels[L]["kinds"][frozenset(S)]; sbs = gs.get("state_by_scores", "")
            graph.add_node(node, "hog", hog_id=hid, kind=kd["kind"], level=L, ancestral_node=L, n_copies=len(S), flags=list(kd["flags"]),
                           stability_state=RESIDUAL_TEXT if kd["kind"] == "residual" else sbs, stability_state_by_scores=sbs,
                           root_stable_under_full_root_set=kd["root_stable_under_full_root_set"],
                           stability_scores={d: gs.get(f"{d}_score", "") for d in ("root", "topology", "panel", "repertoire")} if gs else {}, **common)
            for m in S:
                node_of[(L, m)] = node
                if L == X:
                    graph.add_edge("in_hog", m, node, evkey=scheme, scheme=scheme, assignment="primary", evidence_source=scheme, method_version=common["method"])
            if li > 0:
                up = {node_of.get((levels[li - 1], m)) for m in S} - {None}
                if len(up) == 1:
                    graph.add_edge("hog_nested_in", node, up.pop(), evidence_source=scheme, method_version=common["method"])
    na += [dict(tree_id=x.get("tree_id", tree_id), configuration=f"{x['topology']}|{x['panel']}|{x['repertoire']}", level=x["level"], state=x["state"], reason=x["reason"].split(": ", 1)[1], taxa_missing=x["taxa_missing"])
           for x in sk2 if x.get("state") == R.NOT_ASSESSABLE]
    nres = lambda L: [S for S in out_levels[L]["groups"] if out_levels[L]["kinds"][frozenset(S)]["kind"] == "residual"]
    graph.meta.setdefault("hog_schemes", {})[scheme] = dict(common, levels=list(levels), levels_requested=requested, levels_not_assessable={x: lstate[x]["reason"] for x in missing}, kind_of_scheme=KIND, n_roots_of_this_rule=out_levels[X]["n_roots"], species_tree_pruned=True,
                                                           species_removed_by_pruning=removed, species_tree_nodes_collapsed=collapsed, roots_not_applicable=skipped,
                                                           copies_unresolved_by_root=out_levels[X]["unresolved"], root_set=ROOT_SET_CORE, root_specs=[str(r) for r in rspecs],
                                                           sensitivity_root_set=ROOT_SET_FULL if sspecs else "not run", sensitivity_root_specs=[str(r) for r in sspecs],
                                                           residual_scope=residual_scope, residual_rule="a stored group that is residual (reconcile.Rooted.hogs) in a rooted reading of the scope (residual_scope) in which it is one whole group is stored with kind residual and is never reported as stable",
                                                           residual_groups={L: len(nres(L)) for L in levels}, gfcgraph_version=GFCGRAPH_VERSION)
    fgrp = {m: S for S in out_levels[X]["full_root_set"]["groups"] for m in S}; fun = set(out_levels[X]["full_root_set"]["unresolved"]); frun = out_levels[X]["full_root_set"]["run"]
    prim_ok = X == requested[-1]; copies = []
    for e in graph.edges_of("leaf_is_copy"):
        if N[e["src"]]["tree_id"] != tree_id:
            continue
        c = e["dst"]; s = state_of.get(c, {}); grp = node_of.get((X, c)); excl = N[c]["excluded"] or not e["eligible"]
        state = "excluded_interval" if excl else "assigned" if grp else "unresolved_by_root" if c in out_levels[X]["unresolved"] else "not_grouped_at_this_level"
        a_state, a_cause = assignment_state(state, N[grp]["kind"] if grp else "", prim_ok); fS = fgrp.get(c)
        other_levels = [L for L in requested if L != X]
        copies.append(dict(copy_id=c, leaf=N[e["src"]]["label_as_given"], scheme=scheme, level=X, state=state,
                           group=N[grp]["hog_id"] if grp else "", group_stability=N[grp]["stability_state"] if grp else "", n_alternative_groups=s.get("n_alternative_groups", ""),
                           **{f"group_{L}": R.NOT_ASSESSABLE if L in missing else N[node_of[(L, c)]]["hog_id"] if (L, c) in node_of else "" for L in requested if L != X},
                           group_kind=N[grp]["kind"] if grp else "", group_flags=";".join(N[grp]["flags"]) if grp else "", group_stability_by_scores=N[grp]["stability_state_by_scores"] if grp else "",
                           assignment_state=a_state, assignment_cause=a_cause, reason_code=";".join(exclusion_reason(N[c].get("exclusion_names"))[0]) if excl else "", discovery_source=";".join(N[c].get("sources") or []), root_set=ROOT_SET_CORE,
                           state_full_root_set=("not_run" if not frun else "excluded_interval" if excl else "assigned" if fS is not None else "unresolved_by_root" if c in fun else "not_grouped_at_this_level"),
                           group_full_root_set=(f"{X}.g{hashlib.md5(';'.join(sorted(fS)).encode()).hexdigest()[:8]}" if fS is not None and frun and not excl else ""),
                           # appended in the fix round (0.7.1): one column usable alone; the kind of the group at the other levels
                           state_with_kind=state_with_kind(state, N[grp]["kind"] if grp else ""),
                           **{f"group_{L}_kind": "" if L in missing or (L, c) not in node_of else N[node_of[(L, c)]]["kind"] for L in other_levels}))
    sens = []
    for L in levels:
        o = out_levels[L]; f = o["full_root_set"]; res = nres(L); cs = {frozenset(g) for g in o["groups"]}; fs = {frozenset(g) for g in f["groups"]}
        sens.append(dict(tree_id=tree_id, level=L, level_is_primary="yes" if L == X else "no",
                         core_root_set=ROOT_SET_CORE, core_roots_run=o["n_roots"], core_distinct_partitions=o["partitions"], core_groups_root_stable=len(o["groups"]), core_copies_in_groups=sum(len(g) for g in o["groups"]),
                         core_copies_unresolved_by_root=len(o["unresolved"]), core_groups_residual=len(res), core_copies_in_residual_groups=sum(len(g) for g in res),
                         core_groups_not_residual=len(o["groups"]) - len(res), core_copies_in_groups_not_residual=sum(len(g) for g in o["groups"]) - sum(len(g) for g in res),
                         core_groups_residual_under_core_roots=sum(1 for g in res if "residual_under_core_roots" in o["kinds"][frozenset(g)]["flags"]),
                         core_copies_in_groups_residual_under_core_roots=sum(len(g) for g in res if "residual_under_core_roots" in o["kinds"][frozenset(g)]["flags"]),
                         full_root_set=ROOT_SET_FULL if f["run"] else "not run", full_roots_run=f["n_roots"], full_distinct_partitions=f["partitions"], full_groups_root_stable=len(f["groups"]) if f["run"] else "",
                         full_copies_in_groups=sum(len(g) for g in f["groups"]) if f["run"] else "", full_copies_unresolved_by_root=len(f["unresolved"]) if f["run"] else "",
                         full_groups_residual=sum(1 for g in f["groups"] if group_kind_over(g, cfg_sens[L])["residual_in"]) if f["run"] else "",
                         full_copies_in_residual_groups=sum(len(g) for g in f["groups"] if group_kind_over(g, cfg_sens[L])["residual_in"]) if f["run"] else "",
                         groups_in_both=len(cs & fs) if f["run"] else "", groups_core_only=len(cs - fs) if f["run"] else "", groups_full_only=len(fs - cs) if f["run"] else "",
                         copies_assigned_core_unresolved_full=len({m for g in o["groups"] for m in g} & set(f["unresolved"])) if f["run"] else "",
                         copies_unresolved_core_assigned_full=len(set(o["unresolved"]) & {m for g in f["groups"] for m in g}) if f["run"] else "",
                         # appended in the fix round (0.7.1), after the columns of 0.7.0
                         **{f"{a}_{sc}": (len(x) if a == "residual_groups" else sum(len(g) for g in x)) for sc in RESIDUAL_SCOPES
                            for x in [[g for g in o["groups"] if o["kinds"][frozenset(g)]["residual_by_scope"][sc]]] for a in ("residual_groups", "copies_in_residual_groups")},
                         groups_one_gar_one_mac_not_residual=sum(1 for g in o["groups"] if g not in res and len(g) == 2 and sorted(N[m]["hap"] for m in g) == ["Gar", "Mac"])))
    for c in [x for v in list(cfg_core.values()) + list(cfg_sens.values()) for x in v] + cfgs:
        c.pop("_by_anchor", None)                # cache of group_kind_over
    return dict(scheme=scheme, state="stored", levels=out_levels, stability=stab, skipped=skipped + sk2, copies=copies, configurations=len(cfgs), min_support=ms,
                species_removed_by_pruning=removed, level_states=lstate, levels_assigned=list(levels), primary_level=X, primary_level_requested=requested[-1], not_assessable=na,
                root_specs=rspecs, sensitivity_root_specs=sspecs, root_set=ROOT_SET_CORE, sensitivity=sens, residual_scope=residual_scope, gfcgraph_version=GFCGRAPH_VERSION)


def figure_tables(graph, tree_id, copies_rows=None, leaf_info=None, high=(80, 95)):
    """plot-ready tables of one imported tree (tables only; nothing is drawn, no root is chosen: the node table is the tree as
    serialised, the drawing worker roots it for display). leaves: order as serialised, tags, group and colour key; nodes: parent,
    branch length, support values and support class (high confidence = SH-aLRT >= 80 and UFBoot >= 95).
    2026-12-01: leaves and colour keys also carry group_kind / group_flags (a residual group has kind 'residual' and the
    stability text RESIDUAL_TEXT, never 'stable'); leaves carry assignment_state / assignment_cause / discovery_source."""
    N = graph.nodes; nodes = sorted((n for n in graph.nodes_of("tree_node") if N[n]["tree_id"] == tree_id), key=lambda n: N[n]["index"])
    par = {e["src"]: e["dst"] for e in graph.edges_of("tree_edge") if N[e["src"]]["tree_id"] == tree_id}; kids = {}
    for c, p in par.items():
        kids.setdefault(p, []).append(c)
    nl = {}
    for n in reversed(nodes):
        nl[n] = 1 if N[n]["is_leaf"] else sum(nl[c] for c in kids.get(n, []))
    cp = {e["src"]: e["dst"] for e in graph.edges_of("leaf_is_copy") if N[e["src"]]["tree_id"] == tree_id}
    by_copy = {r["copy_id"]: r for r in (copies_rows or [])}; order = []; stack = [nodes[0]] if nodes else []
    while stack:                                 # depth-first, children in file order
        n = stack.pop()
        if N[n]["is_leaf"]:
            order.append(n)
        stack.extend(sorted(kids.get(n, []), key=lambda x: -N[x]["index"]))
    keys = sorted({r["group"] for r in (copies_rows or []) if r.get("group")}); ck = {g: i + 1 for i, g in enumerate(keys)}; leaves = []
    for i, n in enumerate(order):
        a = N[n]; c = cp.get(n, ""); r = by_copy.get(c, {}); info = (leaf_info or {}).get(a["label_as_given"], {})
        leaves.append(dict(tree_id=tree_id, leaf_order=i + 1, node_index=a["index"], leaf_label=a["label_as_given"], species=a.get("species", ""), hap=a.get("hap", ""),
                           tag="Gar" if a.get("hap") == "Gar" else "Mac" if a.get("hap") == "Mac" else info.get("tag", "outgroup"), copy_id=c, state=r.get("state", "" if c else "not a catalogue copy"),
                           group=r.get("group", ""), colour_key=ck.get(r.get("group", ""), ""), group_stability=r.get("group_stability", ""),
                           chrom=N[c]["chrom"] if c else "", start=N[c]["start"] if c else "", end=N[c]["end"] if c else "", **{k: v for k, v in info.items() if k != "tag"},
                           group_kind=r.get("group_kind", ""), group_flags=r.get("group_flags", ""), assignment_state=r.get("assignment_state", ""), assignment_cause=r.get("assignment_cause", ""),
                           discovery_source=r.get("discovery_source", ""), state_with_kind=r.get("state_with_kind", "" if c else "not a catalogue copy")))
    rows = []
    for n in nodes:
        a = N[n]; s = a.get("support") or []
        cls = "leaf" if a["is_leaf"] else "no support value" if not s else ("high confidence" if len(s) >= 2 and s[0] >= high[0] and s[1] >= high[1] else "uncertain" if len(s) >= 2 else "one support value only (rule not applicable)")
        rows.append(dict(tree_id=tree_id, node_index=a["index"], parent_index=N[par[n]]["index"] if n in par else "", is_leaf=a["is_leaf"], branch_length=a.get("length", ""), label_as_given=a["label_as_given"],
                         support_1=s[0] if s else "", support_2=s[1] if len(s) > 1 else "", support_class=cls, n_leaves_below_as_serialised=nl[n]))
    first = {}
    for r in (copies_rows or []):
        if r.get("group"):
            first.setdefault(r["group"], r)
    key = [dict(tree_id=tree_id, colour_key=i, group=g, n_copies=sum(1 for r in copies_rows if r.get("group") == g), stability=first[g]["group_stability"],
                group_kind=first[g].get("group_kind", ""), group_flags=first[g].get("group_flags", ""), stability_by_scores=first[g].get("group_stability_by_scores", "")) for g, i in ck.items()]
    return leaves, rows, key


# ---------------------------------------------------------------------------------------------- group provenance (2026-12-01)
PROVENANCE_COLUMNS = ["tree_id", "scheme", "level", "level_is_primary", "group", "n_copies", "copies", "gene_tree_node_id", "node_definition", "node_index_in_tree_file", "node_label_in_tree_file", "node_side",
                      "node_leaf_set_md5", "node_n_leaves", "node_leaves_not_in_group", "node_is_smallest_side_holding_the_copies", "branch_above_node", "SH_aLRT", "UFBoot", "meets_high_confidence", "high_confidence_rule",
                      "n_roots_run", "n_roots_with_group", "stable_under_roots", "roots_with_group", "node_is_reconciliation_anchor_in_n_roots", "anchors_over_roots", "group_kind_over_roots",
                      "cut_above_group_over_roots", "group_stability", "min_support_of_the_scheme", "substitution_model", "model_source", "tree_file", "tree_file_md5", "tree_md5_as_imported",
                      "species_tree_md5_pruned", "catalogue_digest", "consistency",
                      # appended 2026-12-01 (residual kind, root set); the columns above are unchanged in name and order
                      "group_kind", "group_flags", "group_stability_by_scores", "root_set", "kind_under_core_roots", "core_readings_residual", "sensitivity_root_set", "n_sensitivity_roots_run",
                      "n_sensitivity_roots_with_group", "sensitivity_readings_residual", "root_stable_under_full_root_set", "other_configurations_with_group", "other_configurations_residual"]


def group_provenance(graph, tree_id, species_tree, result, roots=None, outgroup=None, max_tied=None, high=(80, 95), tree_file="", tree_file_md5="", model="", model_source=""):
    """One row per stored group x level of process_tree's `result` (same tree_id, species_tree, roots, outgroup, max_tied as that
    call). Columns: PROVENANCE_COLUMNS. Nothing is stored and no root is picked.

    Defining gene-tree node (node_definition says which case applies; a node is named by a branch of the UNROOTED tree and the
    side of it that holds the group, so the name does not depend on a root):
      1. the anchor of the reconciliation, when it is the same branch under every root: the node at which the group was opened
         at this level (reconcile.Rooted.hogs: the child of a supported duplication, or of a speciation above the level). Its
         side holds the leaves of the group's copies and, at a level deeper than the Gar-Mac ancestor, the leaves of the other
         species of that group;
      2. the whole tree, when the anchor is the root of every reading (one group holds everything: no branch above it);
      3. otherwise (the anchor differs between roots, see anchors_over_roots): the branch side that holds every leaf of the
         group's copies and the fewest leaves in all (ties: lowest node index).
    gene_tree_node_id = '<tree_id>:<first 12 of node_leaf_set_md5>'; node_leaf_set_md5 = md5 of the sorted leaf labels of that
    side joined by ';' (labels as imported); node_index_in_tree_file / node_label_in_tree_file = the node of the tree file
    that carries the branch (join key to the figure node table: node_index); node_side says whether the side is the subtree
    below that node as serialised or the rest of the tree. node_leaves_not_in_group counts the leaves of the side that are
    not leaves of the group's copies (other species, leaves that are not catalogue copies, copies not eligible).
    node_is_smallest_side_holding_the_copies: yes when no smaller branch side holds all the copies of the group.
    Support = the two values written on that branch in the tree file (SH-aLRT, UFBoot, by the tree's support_labels); a
    terminal branch (group of one leaf) has none. meets_high_confidence: yes / no (both values against `high`), or
    not_applicable_terminal_branch / not_applicable_whole_tree / no_support_value. This is the support of the branch above
    the group. The node whose call separated the group from its neighbours is its parent, which differs by root: it is in
    cut_above_group_over_roots ('<call> at <node> (<its supports>) x<number of roots>').
    Roots: the root ensemble of the base configuration is run again exactly as stability.configurations_from_trees runs it;
    roots_with_group lists the root keys under which a group with exactly these copies exists; anchors_over_roots gives the
    anchor under each root. consistency = ok when the group exists under every root run and the number of roots equals the
    one stored by process_tree.
    2026-12-01: the roots run here are the roots of the STORED scheme (result["root_specs"]: loss-aware roots + outgroup where
    applicable); `roots` / `outgroup` are used only for a result that does not carry them. n_roots_run, roots_with_group,
    anchors_over_roots, group_kind_over_roots and cut_above_group_over_roots therefore describe the core roots. Appended columns:
    group_kind / group_flags (as stored: residual in any reading run), group_stability_by_scores, root_set, and the sensitivity
    counts of process_tree (full root set; other stability configurations)."""
    if not result.get("scheme"):
        return []
    N = graph.nodes; T = N[f"TR|{tree_id}"]; ms = result["min_support"]; scheme = result["scheme"]; X = result["primary_level"]
    rspecs = list(result["root_specs"]) if result.get("root_specs") is not None and roots is None else root_specs(ROOT_RULES[ROOT_RULE_DEFAULT]["roots"] if roots is None else roots, outgroup)
    st_full = R.SpeciesTree(species_tree) if not isinstance(species_tree, R.SpeciesTree) else species_tree
    gt = R.gene_tree_from_graph(graph, tree_id); st = R.prune_species_tree(st_full, set(gt.leaf.values()))[0]
    copy_of = {N[e["src"]]["index"]: e["dst"] for e in graph.edges_of("leaf_is_copy") if N[e["src"]]["tree_id"] == tree_id and e["eligible"] and not N[e["dst"]]["excluded"]}
    leaves_of = {}
    for i, c in copy_of.items():
        leaves_of.setdefault(c, set()).add(i)
    rooted = []
    for spec in rspecs:                              # as configurations_from_trees: every tied root is one reading; a root that cannot be applied is skipped
        try:
            rs = R.roots(gt, st, spec, "species_overlap")
        except R.RootError:
            continue
        for key, r in (rs[:max_tied] if max_tied and len(rs) > max_tied else rs):
            rooted.append((key, R.Rooted(gt, st, r, "species_overlap", ms, 0)))
    tn = {N[n]["index"]: N[n] for n in graph.nodes_of("tree_node") if N[n]["tree_id"] == tree_id}
    fpar = {N[e["src"]]["index"]: N[e["dst"]]["index"] for e in graph.edges_of("tree_edge") if N[e["src"]]["tree_id"] == tree_id}
    sides = sorted(((len(s), v, u, s) for u, v, s in ((a, b, frozenset(gt.leaves_beyond(a, b))) for x, y in gt.edges for a, b in ((x, y), (y, x)))), key=lambda t: t[:3])
    labs = list(T.get("support_labels") or []); ia = labs.index("SH-aLRT") if "SH-aLRT" in labs else None; ib = labs.index("UFBoot") if "UFBoot" in labs else None
    fmt = lambda s: "/".join(f"{x:g}" for x in s) if s else "no support value"
    dig = catalogue_digest(graph); rows = []
    for L in result["levels_assigned"]:
        node = result["level_states"][L]["node"]; per_root = []
        for key, rt in rooted:
            d = {}
            for g in rt.hogs(node):
                cs = frozenset(copy_of[i] for i in g["leaves"] if i in copy_of)
                if cs:
                    d[cs] = g
            per_root.append((key, rt, d))
        for S in result["levels"][L]["groups"]:
            S = frozenset(S); hid = f"{L}.g{hashlib.md5(';'.join(sorted(S)).encode()).hexdigest()[:8]}"; hn = f"HG|{scheme}|{hid}"
            kd = result["levels"][L].get("kinds", {}).get(S, {}); fr = result["levels"][L].get("full_root_set", {})
            gl = set().union(*[leaves_of.get(c, set()) for c in S])
            keys = []; anchors = {}; kinds = {}; cuts = {}
            for key, rt, d in per_root:
                g = d.get(S)
                if g is None:
                    continue
                keys.append(key); an = g["anchor"]; anchors[an] = anchors.get(an, 0) + 1; kinds[g["kind"]] = kinds.get(g["kind"], 0) + 1
                p = rt.par.get(an); cut = "none: the root of this reading is the group's anchor" if p is None else f"{rt.call[p]} at {p} ({fmt(rt.sup[p])})"
                cuts[cut] = cuts.get(cut, 0) + 1
            n_small, sv, su, small = next(t for t in sides if gl <= t[3])           # fewest leaves first: the smallest side that holds the copies of the group
            whole = False
            if len(anchors) == 1 and "root" not in anchors and len(keys) == len(rooted):
                u, v = (int(x) for x in next(iter(anchors))[1:].split("-")); side = frozenset(gt.leaves_beyond(u, v)); defn = "reconciliation anchor, the same branch under every root"
            elif set(anchors) == {"root"} and len(keys) == len(rooted):
                whole = True; u = v = None; side = frozenset(gt.leaf); defn = "whole tree: the group's anchor is the root of every reading (no branch above it)"
            else:
                u, v, side = su, sv, small; defn = "anchor differs between roots (see anchors_over_roots): smallest branch side that holds every leaf of the group's copies"
            n_side = len(side); same = sum(n for an, n in anchors.items() if not whole and an == f"e{u}-{v}")
            if whole:
                below = True; carrier = ""; lab = ""; sup = None; terminal = False
            else:
                below = fpar.get(v) == u; carrier = v if below else u; lab = tn[carrier]["label_as_given"]; sup = gt.sup.get(frozenset((u, v))); terminal = v in gt.leaf
            sh = sup[ia] if sup and ia is not None and len(sup) > ia else ""; uf = sup[ib] if sup and ib is not None and len(sup) > ib else ""
            hc = "not_applicable_whole_tree" if whole else "not_applicable_terminal_branch" if terminal else "no_support_value" if sh == "" or uf == "" else "yes" if sh >= high[0] and uf >= high[1] else "no"
            lmd5 = hashlib.md5(";".join(sorted(gt.label[i] for i in side)).encode()).hexdigest()
            cnt = lambda d: "; ".join(f"{k} x{n}" for k, n in sorted(d.items(), key=lambda t: (-t[1], t[0])))
            stored = result["levels"][L]["n_roots"]
            ok = "ok" if len(keys) == len(rooted) == stored else f"CHECK: group seen under {len(keys)} of {len(rooted)} roots run here; process_tree stored {stored} roots"
            rows.append(dict(tree_id=tree_id, scheme=scheme, level=L, level_is_primary="yes" if L == X else "no", group=hid, n_copies=len(S), copies=";".join(sorted(S)),
                             gene_tree_node_id=f"{tree_id}:{lmd5[:12]}", node_definition=defn, node_index_in_tree_file=carrier, node_label_in_tree_file=lab,
                             node_side="whole tree" if whole else "subtree below the node as serialised" if below else "the rest of the tree (everything outside the subtree of the node as serialised)",
                             node_leaf_set_md5=lmd5, node_n_leaves=n_side, node_leaves_not_in_group=n_side - len(gl & side), node_is_smallest_side_holding_the_copies="yes" if n_side == n_small else "no",
                             branch_above_node="none (whole tree)" if whole else "terminal branch (one leaf: no support value exists)" if terminal else "internal branch", SH_aLRT=sh, UFBoot=uf, meets_high_confidence=hc,
                             high_confidence_rule=f"SH-aLRT >= {high[0]:g} AND UFBoot >= {high[1]:g}", n_roots_run=len(rooted), n_roots_with_group=len(keys),
                             stable_under_roots="every root of the base ensemble" if len(keys) == len(rooted) else "some roots only", roots_with_group="; ".join(keys),
                             node_is_reconciliation_anchor_in_n_roots=same, anchors_over_roots=cnt(anchors), group_kind_over_roots=cnt(kinds), cut_above_group_over_roots=cnt(cuts),
                             group_stability=N[hn]["stability_state"] if hn in N else "", min_support_of_the_scheme="none" if ms is None else "/".join(f"{m:g}" for m in ms) if isinstance(ms, (list, tuple)) else f"{ms:g}",
                             substitution_model=model or "not_recorded", model_source=model_source, tree_file=tree_file or T.get("source_file", ""), tree_file_md5=tree_file_md5, tree_md5_as_imported=T["md5"],
                             species_tree_md5_pruned=st.md5, catalogue_digest=dig, consistency=ok,
                             group_kind=kd.get("kind", N[hn]["kind"] if hn in N else ""), group_flags=";".join(kd.get("flags", N[hn]["flags"] if hn in N else [])),
                             group_stability_by_scores=N[hn].get("stability_state_by_scores", "") if hn in N else "", root_set=result.get("root_set", "; ".join(str(r) for r in rspecs)),
                             kind_under_core_roots=kd.get("kind_under_core_roots", ""), core_readings_residual=kd.get("core_readings_residual", ""),
                             sensitivity_root_set=(ROOT_SET_FULL if result.get("sensitivity_root_specs") else "not run"), n_sensitivity_roots_run=fr.get("n_roots", ""),
                             n_sensitivity_roots_with_group=kd.get("sensitivity_readings_with_group", ""), sensitivity_readings_residual=kd.get("sensitivity_readings_residual", ""),
                             root_stable_under_full_root_set=kd.get("root_stable_under_full_root_set", ""), other_configurations_with_group=kd.get("other_configurations_with_group", ""),
                             other_configurations_residual=kd.get("other_configurations_residual", "")))
    return rows

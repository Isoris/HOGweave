"""The author rule of 3 Dec 2026, applied when a table of tree groups is read:

    "I would prefer an unresolved but genomically characterized group over an apparently resolved group obtained solely by
     minimizing hypothetical losses. We should not confuse computational resolution with biological confidence."

What the B4 tables of gfcgraph 0.7.x hold: the stored scheme = the groups identical under every LOSS-AWARE root
(min_dup_min_loss, ties kept; + outgroup), and beside it, per copy, the reading of the FULL root set (min_dup ties +
min_dup_min_loss ties + midpoint; + outgroup) in the columns state_full_root_set / group_full_root_set. The full root set is a
superset of the author's primary set (every fewest-duplication root, ties kept).

Since gfcgraph 0.7.6 (8 Dec 2026) the stored scheme IS the author's rule (every fewest-duplication root, ties kept; scheme id
token `every_fewest_duplication_root`; since 0.7.7 without the outgroup root in the primary set; a 0.7.6 table, token
`...+outgroup`, is read the same way and named in `stored_scheme_rule`): for such a table the stored state is the reading, and the full root set is only a
sensitivity note (`differs_under_sensitivity_roots`). The rule below is applied to tables of 0.7.0 - 0.7.5 (token
`every_loss_aware_root`), which hold the loss-aware scheme.

What this module does (no tree is read, nothing is recomputed): one reading per copy, in which a group that exists ONLY under
the loss-minimised roots is not released as a group:

  reading                     condition                                                                  link written by the export
  root_stable_group           state assigned_root_stable_group AND the full root set gives 'assigned'        member_of_tree_group
  residual_group              state in_residual_group AND the full root set gives 'assigned'                 member_of_residual_group
  unresolved_root_dependent   a group under the loss-aware roots, 'unresolved_by_root' in the full set       none (state, reason, locus evidence)
  unresolved                  unresolved_after_analysis                                                  none
  not_assessed                not a leaf, tree not delivered, excluded leaf                               none
  root_set_not_recorded       no full-root-set column in the table                                        as the stored scheme, flagged

A residual group is never an ancestral gene, and a tree group is never called orthology: the relation names say what the
group is. Layer 3 (microsynteny) and layer 4 (genomic sequence evidence) are carried beside the reading as columns; they
never move a copy into a group."""

READINGS = ("root_stable_group", "residual_group", "unresolved_root_dependent", "unresolved", "not_assessed", "root_set_not_recorded")
RULE = ("unresolved over loss-minimised groups (author, 3 Dec 2026): a group that exists only under the loss-aware roots and not under "
        "the full root set is reported as unresolved, with its locus evidence")
NOT_ASSESSED_STATES = ("not_in_tree", "analysis_not_completed", "leaf_excluded_from_assignment")


AUTHOR_TOKEN, LOSS_AWARE_TOKEN = "every_fewest_duplication_root", "every_loss_aware_root"


def scheme_rule(group_scheme):
    """which root rule made the stored scheme of a B4 row (from the scheme id): 'author' (gfcgraph >= 0.7.7: fewest-duplication roots only) |
    'author + outgroup root in the primary set (gfcgraph 0.7.6)' | 'loss_aware' | 'not recorded'"""
    g = group_scheme or ""
    if AUTHOR_TOKEN + "+outgroup" in g:
        return "author + outgroup root in the primary set (gfcgraph 0.7.6)"
    return "author" if AUTHOR_TOKEN in g else "loss_aware" if LOSS_AWARE_TOKEN in g else "not recorded"


def reading(assignment_state, state_full_root_set, group, group_kind="", has_full_set_column=True, rule="loss_aware"):
    """-> (reading, group id or '', relation or '', reason). Inputs are the B4 columns of one copy; rule = scheme_rule() of the row."""
    a = (assignment_state or "").strip()
    full = (state_full_root_set or "").strip()
    g = (group or "").strip()
    if a in NOT_ASSESSED_STATES or (not a and not g):
        return "not_assessed", "", "", "not assessed: " + (a.replace("_", " ") if a else "no tree-group state recorded for the copy")
    if a == "unresolved_after_analysis":
        return "unresolved", "", "", "unresolved: the analysis ran and gave no group at this node"
    if a not in ("assigned_root_stable_group", "in_residual_group"):
        return "not_assessed", "", "", "not assessed: state %r is not in the vocabulary of the B4 tables" % a
    stable = a == "assigned_root_stable_group"
    rel = "member_of_tree_group" if stable else "member_of_residual_group"
    if rule == "author":                                    # the stored scheme is the author's rule: its groups are released as stored
        return ("root_stable_group" if stable else "residual_group"), g, rel, (
            ("group" if stable else "residual group (may hold more than one ancestral gene),") + " identical under every fewest-duplication root (author's rule)"
            + ("; differs under the sensitivity roots (loss-aware or midpoint)" if full == "unresolved_by_root" else ""))
    if not has_full_set_column:
        return "root_set_not_recorded", g, rel, "group of the stored scheme (loss-aware roots); the reading of the full root set is not in the table"
    if full == "assigned":
        return ("root_stable_group" if stable else "residual_group"), g, rel, (
            "group identical under every root of the full root set" if stable else
            "residual group (may hold more than one ancestral gene), identical under every root of the full root set")
    if full == "unresolved_by_root":
        return "unresolved_root_dependent", "", "", ("unresolved: root-dependent; the %s %s exists under the loss-aware roots only, "
                                                      "not under every root of the full root set" % ("group" if stable else "residual group", g))
    return "not_assessed", "", "", "not assessed: full-root-set state %r" % full


def apply(b4_rows):
    """B4_end_to_end rows -> {copy_id: dict(reading, tree_group, relation, reason, group_of_the_stored_scheme, group_kind, ...)}"""
    out = {}
    for r in b4_rows:
        has = "state_full_root_set" in r
        rule = scheme_rule(r.get("group_scheme"))
        rd, g, rel, why = reading(r.get("assignment_state"), r.get("state_full_root_set"), r.get("group"), r.get("group_kind"), has,
                                  "author" if rule.startswith("author") else "loss_aware")
        if rd == "unresolved" and (r.get("assignment_cause") or "") == "unresolved_by_root":
            rd, why = "unresolved_root_dependent", "unresolved: root-dependent; the copy has no group that is identical under every root of the stored scheme"
        out[r["copy_id"]] = dict(stored_scheme_rule=rule, reading=rd, tree_group=g, relation=rel, reason=why, group_of_the_stored_scheme=r.get("group", ""),
                                 group_kind=r.get("group_kind", ""), group_level=r.get("group_level", ""),
                                 microsynteny_vs_group=r.get("microsynteny_vs_group", ""), locus_class=r.get("locus_class", ""),
                                 interval_source=r.get("evidence_sources", ""))
    return out


def tally(readings):
    c = {k: 0 for k in READINGS}
    for d in readings.values():
        c[d["reading"]] += 1
    return c

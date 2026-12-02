"""Membership state and TREE-ELIGIBILITY of candidate copies, and export of the tree-input set.

Two separate decisions (author 2026-11-29: inclusion in the network is distinct from eligibility for the alignment):
 membership state  supported | candidate | rejected (with the reason), from the evidence LAYERS a candidate carries. Nothing is
                   deleted: a rejected candidate stays in the network with its reason.
 tree eligibility  one row per candidate sequence (and per outgroup-taxon sequence): eligible yes / no and every reason. An
                   ineligible copy stays in the network with state not_in_tree and the reason.
Every number below is a PROPOSAL constant (the author fixed no number); each run writes the values it used into its manifest.
"""
import hashlib, json, os, statistics

ELIGIBILITY_RULES = {
    # membership (layers: label, orthogroup_17sp, orthogroup_genespace, domain, tree_leaf, alignment_route, de_novo_model, local_tree_tip)
    "supported_rule": "catalogue label of the family unit only (author 2026-11-29: the Pfam screen of L13 is one candidate-discovery route with an unapproved domain rule; it never sets membership)",
    "candidate_rule": "any other single or combined layer",
    "rejected_rule": "no layer besides a non-counted single-route window without a gene model",
    # tree eligibility
    "min_length_fraction_of_median": 0.5,     # shorter than this share of the median length of supported full models = fragment
    "max_length_fraction_of_median": 1.8,     # longer = length outlier (multi-domain protein or possible fused model): not cut into segments, ineligible
    "max_unknown_residue_fraction": 0.2,      # share of X
    "low_complexity_max_single_residue_share": 0.5,
    "low_complexity_min_distinct_residues": 8,
    "domain_rule": "when a domain annotation exists for the copy, at least one family-defining domain must be present",
    "outgroup_scope": "all panel proteins of the orthogroups (17-species run) that hold a supported candidate",
}


def membership_state(layers, single_route_window=False):
    """layers: set of layer names. -> (state, reason)"""
    L = set(layers)
    if "label" in L:
        return "supported", "catalogue label (name / orthogroup rule of the family)"
    if single_route_window and not L - {"alignment_route"}:
        return "rejected", "single non-counted alignment-route window without a gene model"
    if L:
        return "candidate", "layers: " + ", ".join(sorted(L))
    return "rejected", "no evidence layer"


def _low_complexity(seq, R):
    if not seq:
        return False
    top = max(seq.count(a) for a in set(seq)) / len(seq)
    return top > R["low_complexity_max_single_residue_share"] or len(set(seq)) < R["low_complexity_min_distinct_residues"]


EXCLUDED_INTERVAL = "copy in an excluded assembly interval"          # a row inside a masked interval of the exclusion BED (and the wording of every excluded row of the TRIM / CTL record)
EXCLUDED_BY_RULE = "excluded by rule "                               # + the rule name and its own reason, e.g. 'long_spliced_alignment (span 49447 bp > 30000): a long spliced alignment is not a copy'
RULE_TEXT = {"long_spliced_alignment": "a long spliced alignment is not a copy (gfcgraph.copies rule f)"}


def exclusion_reasons(row):
    """reasons of an excluded row, naming what excluded it (0.7.4, lane L64). The catalogue records per copy the names of the
    BED intervals it overlaps and, for a row excluded by a rule, 'rule:<name> (<detail>)' (node attribute exclusion_names).
    A row that carries `exclusion_names` gets EXCLUDED_INTERVAL when an interval is named (or nothing is named) and one
    'excluded by rule <name> (<detail>): <text>' per rule. A row WITHOUT the key (rows of a family of record built as before)
    gets EXCLUDED_INTERVAL alone, the wording stored in the TRIM / CTL record."""
    names = row.get("exclusion_names")
    if names is None:
        return [EXCLUDED_INTERVAL]
    names = [str(n) for n in names]; rules = [n[len("rule:"):] for n in names if n.startswith("rule:")]; out = []
    if len(rules) < len(names) or not names:
        out.append(EXCLUDED_INTERVAL)
    for r in rules:
        out.append(EXCLUDED_BY_RULE + r + ": " + RULE_TEXT.get(r.split(" ")[0], "excluded by a rule of the catalogue step"))
    return out


def reference_median(rows, min_length_aa=0):
    """reference of the length rule (fragment / length outlier): the median protein length of the supported catalogue models
    (not excluded, not flagged merge_split_ambiguous, without an internal stop). -> (median or None, n models used, n supported
    models left out because they are shorter than min_length_aa).
    min_length_aa = 0 (rules of <= 0.7.4 and of the TRIM / CTL record): every such model counts. 0.7.5 (fix round after the
    verifier, F4): OPTIONAL rule reference_min_length_aa = n leaves out models under n residues, so that the reference does not move
    when 15- to 71-residue models become 'supported' (NLR: 857 -> 803 with them; about 879 -> 875 without them)."""
    ref = [len(r["sequence"]) for r in rows if r.get("catalogue") and r.get("sequence") and r.get("membership_state") == "supported"
           and not r.get("excluded") and "merge_split_ambiguous" not in (r.get("flags") or []) and "*" not in r["sequence"].rstrip("*")]
    use = [x for x in ref if x >= (min_length_aa or 0)]
    return (statistics.median(use) if use else None), len(use), len(ref) - len(use)


def tree_eligibility(rows, family_domains=(), rules=None):
    """rows: dicts with seq_id, species, catalogue (bool: a copy of the catalogue haplotypes), copy_id, sequence ('' if none),
    excluded (bool), copy_class, flags (list), domains (list, or None when no annotation exists), membership_state,
    duplicate_of (seq_id of the record kept for the same physical copy, or ''), isoform_of (seq_id of the chosen isoform, or '').
    Returns the same rows with eligible (bool), reasons (list), length, and the reference median length. Order of the checks is
    fixed; all reasons that apply are listed."""
    R = dict(ELIGIBILITY_RULES); R.update(rules or {})
    med = reference_median(rows, R.get("reference_min_length_aa", 0))[0]; out = []; drop = tuple(R.get("exclude_flag_prefixes") or ())
    for r in rows:
        why = []; seq = (r.get("sequence") or "").rstrip("*"); r = dict(r); r["length"] = len(seq)
        if r.get("excluded"):
            why += exclusion_reasons(r)
        if drop:                                    # 0.7.5 (F1): OPTIONAL rule; without it a flag such as long_model_over_30kb is reported and does not touch the tree input
            hit = sorted(f for f in (r.get("flags") or []) if str(f).startswith(drop))
            if hit:
                why.append("flag excluded from the tree input by setting (" + ", ".join(hit) + ")")
        if r.get("duplicate_of"):
            why.append(f"duplicate record of one physical copy (kept: {r['duplicate_of']})")
        if r.get("isoform_of"):
            why.append(f"isoform not chosen (kept: {r['isoform_of']})")
        if r.get("membership_state") == "rejected":
            why.append("membership rejected")
        if not seq:
            why.append("no protein sequence (" + (r.get("copy_class") or "no model") + ")")
        else:
            if "*" in seq:
                why.append("internal stop codon in the protein")
            if seq.count("X") / len(seq) > R["max_unknown_residue_fraction"]:
                why.append(f"more than {R['max_unknown_residue_fraction']:g} unknown residues")
            if _low_complexity(seq, R):
                why.append("low-complexity sequence only")
            if med and len(seq) < R["min_length_fraction_of_median"] * med:
                why.append(f"fragment: length {len(seq)} < {R['min_length_fraction_of_median']:g} x median {med:g}")
            if med and len(seq) > R["max_length_fraction_of_median"] * med:
                why.append(f"length outlier: length {len(seq)} > {R['max_length_fraction_of_median']:g} x median {med:g} (multi-domain protein or possible fused model; no rule supports a cut into segments)")
            if family_domains and r.get("domains") is not None and not set(r["domains"]) & set(family_domains):
                why.append("no family-defining domain in the domain annotation of the copy")
        if "merge_split_ambiguous" in (r.get("flags") or []) and r.get("catalogue"):
            r["note"] = "another model spans this copy and a neighbour (flag merge_split_ambiguous): the copy's own model is used, the spanning model is not a tree input"
        r["eligible"] = not why; r["reasons"] = why; r["tree_state"] = "tree_input" if not why else "not_in_tree"; out.append(r)
    return out, med, R


def export_tree_inputs(rows, out_dir, family, scopes, leaf_prefix="L"):
    """rows: output of tree_eligibility. scopes: {scope name: set of species kept}. Writes, per scope, <family>_<scope>.faa with
    leaf ids that encode nothing (prefix + running number, the same id in every scope), <family>_leaf_map.tsv (leaf id -> sequence
    id, copy id, species, source, membership state, location, sequence md5), <family>_eligibility.tsv (every row, eligible or not,
    with the reasons) and <family>_manifest.json. Returns the manifest."""
    os.makedirs(out_dir, exist_ok=True)
    el = sorted((r for r in rows if r["eligible"]), key=lambda r: (r["species"], r["seq_id"]))
    for i, r in enumerate(el):
        r["leaf_id"] = f"{leaf_prefix}{i + 1:06d}"
    cols = ["leaf_id", "seq_id", "copy_id", "species", "catalogue", "source", "membership_state", "membership_reason", "location", "orthogroup", "length", "sequence_md5"]
    with open(os.path.join(out_dir, f"{family}_leaf_map.tsv"), "w", encoding="utf-8", newline="\n") as f:
        f.write("\t".join(cols) + "\n")
        for r in el:
            r["sequence_md5"] = hashlib.md5(r["sequence"].rstrip("*").encode()).hexdigest()
            f.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    ecols = ["seq_id", "copy_id", "species", "catalogue", "source", "copy_class", "membership_state", "membership_reason", "layers", "location", "orthogroup", "length",
             "eligible", "tree_state", "reasons", "flags", "note", "leaf_id"]
    with open(os.path.join(out_dir, f"{family}_eligibility.tsv"), "w", encoding="utf-8", newline="\n") as f:
        f.write("\t".join(ecols) + "\n")
        for r in sorted(rows, key=lambda r: (r["species"], str(r.get("copy_id", "")), r["seq_id"])):
            f.write("\t".join("; ".join(map(str, r[c])) if isinstance(r.get(c), (list, set, tuple)) else str(r.get(c, "")) for c in ecols) + "\n")
    man = dict(family=family, rules=None, scopes={}, files={}, status="PROVISIONAL tree-input set: unfrozen catalogue, method validation")

    def count(rs, key):
        d = {}
        for r in rs:
            d[str(r.get(key, ""))] = d.get(str(r.get(key, "")), 0) + 1
        return dict(sorted(d.items()))
    for scope, keep in scopes.items():
        rs = [r for r in el if r["species"] in keep]; p = os.path.join(out_dir, f"{family}_{scope}.faa")
        with open(p, "w", encoding="utf-8", newline="\n") as f:
            for r in rs:
                f.write(f">{r['leaf_id']}\n{r['sequence'].rstrip('*')}\n")
        with open(p, "rb") as f:
            md5 = hashlib.md5(f.read()).hexdigest()
        man["scopes"][scope] = dict(file=os.path.basename(p), md5=md5, sequences=len(rs), by_species=count(rs, "species"), by_source=count(rs, "source"),
                                    by_membership_state=count(rs, "membership_state"), catalogue_by_location=count([r for r in rs if r.get("catalogue")], "location"))
    bad = [r for r in rows if not r["eligible"]]; reasons = {}
    for r in bad:
        for w in r["reasons"]:
            k = w.split(":")[0].split(" (")[0]; reasons[k] = reasons.get(k, 0) + 1
    man["not_eligible"] = dict(rows=len(bad), catalogue_rows=sum(1 for r in bad if r.get("catalogue")), by_reason=dict(sorted(reasons.items())))
    man["candidates"] = dict(rows=len(rows), catalogue_rows=sum(1 for r in rows if r.get("catalogue")), catalogue_by_membership_state=count([r for r in rows if r.get("catalogue")], "membership_state"))
    for n in (f"{family}_leaf_map.tsv", f"{family}_eligibility.tsv"):
        with open(os.path.join(out_dir, n), "rb") as f:
            man["files"][n] = hashlib.md5(f.read()).hexdigest()
    return man


def write_manifest(man, out_dir, rules, extra=None):
    man["rules"] = rules; man.update(extra or {})
    with open(os.path.join(out_dir, f"{man['family']}_manifest.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(man, f, indent=1, sort_keys=True)
    return man

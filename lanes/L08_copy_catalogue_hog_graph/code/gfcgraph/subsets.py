"""subsets: biologically coherent phylogenetic subsets of one family, their tree-input sequences, and the domain-level input
(addendum 5, 2026-11-29; items HOG.FC03.I12-I19). Replaces 'every protein of all associated orthogroups in one alignment'.

Author table (2026-11-29 evening, PART 2.1) as coded:
  all eligible Gar and Mac copies            tier A: retained, no reduction
  C. fuscus and Ch. apus homologues          tier B: full eligible coverage, no reduction
  more distant homologues                    tier C: every cross-species lineage keeps its sequences; only the two documented
                                             redundancy rules below remove a sequence (PROPOSAL rules, listed per sequence)
  fragments / fused models                   stay in the network; tree eligibility is assessed per subset (length against the
                                             subset's own median, so a multi-domain protein is judged among comparable architectures)
  uncertain candidates                       stay in the network; a tree input only as a member (original or proposed) of a group
The rule 'nearest sequence per species' is NOT used anywhere: `nearest_per_species` exists only as the NEG- comparison of the tests.

Redundancy rules for tier C (PROPOSAL; never applied to tiers A and B):
  R1 species-specific expansion: tier-C sequences of one species whose nearest sequence in the subset (set Jaccard, primary k) is
     a sequence of the SAME species form a chain; of each chain, the members whose nearest sequence belongs to another species are
     kept (they tie the chain to the other lineages); if there is none, the member most similar to any other species is kept.
  R2 congeneric pair: two tier-C sequences of two species of one genus that are each other's nearest sequence outside their own
     species: one is kept (a species with its own annotation before a projected proteome, then alphabetical).
A lineage that has no Gar / Mac member is never removed by these rules (test: the planted ancient paralogous lineage).
"""
import hashlib, json, os, statistics
from collections import Counter, defaultdict
from .eligibility import ELIGIBILITY_RULES, _low_complexity, exclusion_reasons
from .model import write_tsv
from .ognet import arch_relation

SUBSET_SETTINGS = {         # PROPOSAL values (addendum 5)
    "min_tree_leaves": 4,                 # a subset with fewer tree-input sequences is listed, not exported as a tree input
    "min_length_fraction_of_median": ELIGIBILITY_RULES["min_length_fraction_of_median"],
    "max_length_fraction_of_median": ELIGIBILITY_RULES["max_length_fraction_of_median"],
    "inparalog_keep": 1,
    "min_domain_length_fraction_of_median": 0.5,   # a domain hit shorter than this share of the median hit of its class = partial domain
}


def _group_stats(N, groups):
    """best similarity of every member of a group to every other group (primary k): share above the NEG- floor, share at least as
    close as to the own group"""
    import numpy as np
    pk = N.S["primary_k"]; f = N.floor[pk]; idx = {g: np.array([N.pos[s] for s in ms if s in N.pos], int) for g, ms in groups.items()}; out = {}
    own = {}
    for g, ix in idx.items():
        own[g] = N.Jp[np.ix_(ix, ix)].max(axis=1) if len(ix) > 1 else None
    gs = sorted(g for g in groups if len(idx[g]))
    for a in gs:
        for b in gs:
            if a != b:
                bst = N.Jp[np.ix_(idx[a], idx[b])].max(axis=1)
                out[(a, b)] = (float((bst >= f).mean()) if f > 0 else 1.0, None if own[a] is None else float((bst >= np.maximum(own[a], 0)).mean()), float(bst.max()))
    return out


def haplotype_partner_pass(N, groups, pairs, find, par, tierA, hp, report=None):
    """HAPLOTYPE-PARTNER rule (PROPOSAL; a family switches it on in its definition file; 0.7.3 = the rule after the verifier, Y05).
    The orthogroup inference can split one family by haplotype (NLR of A18: one orthogroup holds Gar genes only, another Mac
    genes only); the mixing criterion of the joint rule then fails by construction and the two haplotypes would get separate
    trees, where no Gar-Mac relation can be read.
    A revised group is haplotype-specific when its tier-A members (Gar / Mac copies) are >= min_members and of ONE haplotype.
    A pair of groups is ELIGIBLE when (1) their architectures are comparable, (2) each is related to the other above the NEG-
    floor (criteria i and ii of the joint rule, same thresholds) and (3) they are not parts of one orthogroup split by
    architecture. Score of an eligible pair = (smaller related share, best similarity).
    Two haplotype-specific groups of OPPOSITE haplotypes are joined into one subset when
      (4) each is the other's best eligible partner among ALL groups of the network, mixed groups and same-haplotype groups
          included (a Gar-only group whose closest partner is a mixed group is not joined to a Mac-only group);
      (5) neither best partner is tied: two partners with the same score are a tie, the pair is refused and listed, never
          decided by a name;
      (6) the union of the two joint-rule components they belong to (a join merges whole components) holds at most
          max_sequences sequences (the size check of the family, binding here): a larger union is not made and is listed.
    Every join is listed with its component groups and sizes before and after.
    CONTROL (same criteria 1-5, same thresholds): pairs of the SAME haplotype that are each other's untied best partner
    among all groups; the rule can never join them. Denominators are given (possible opposite / same pairs of
    haplotype-specific groups), so the two rates can be compared.
    pairs: {(a, b): dict(ok1, ok2, blocked, ra, rb, mx, row)} for every pair of groups related above the floor."""
    mn = int(hp.get("min_members", 1)); cap = hp.get("max_sequences"); hap = {}
    for g, ms in groups.items():
        hs = [N.seqs[s].get("hap") or "" for s in ms if tierA(N.seqs[s])]
        if len(hs) >= mn and len(set(hs)) == 1 and hs[0]:
            hap[g] = hs[0]
    elig = {}                                                    # group -> [(score, partner)] over ALL groups
    for (a, b), p in pairs.items():
        if p["ok1"] and p["ok2"] and not p["blocked"]:
            sc = (round(min(p["ra"], p["rb"]), 9), round(p["mx"], 9)); elig.setdefault(a, []).append((sc, b)); elig.setdefault(b, []).append((sc, a))
    best = {}; tied = {}
    for g, lst in elig.items():
        top = max(sc for sc, _ in lst); who = sorted(y for sc, y in lst if sc == top)
        if len(who) == 1:
            best[g] = who[0]
        else:
            tied[g] = who
    def kind(g):
        return hap.get(g) or ("mixed or below min_members" if any(tierA(N.seqs[s]) for s in groups[g]) else "no Gar / Mac member")
    hs_groups = sorted(hap); opp = []; same = []; refused = []
    n_opp_possible = sum(1 for i, a in enumerate(hs_groups) for b in hs_groups[i + 1:] if hap[a] != hap[b]); n_same_possible = sum(1 for i, a in enumerate(hs_groups) for b in hs_groups[i + 1:] if hap[a] == hap[b])
    n_opp_elig = n_same_elig = 0
    for (a, b), p in sorted(pairs.items()):
        if a not in hap or b not in hap or not (p["ok1"] and p["ok2"] and not p["blocked"]):
            continue
        is_opp = hap[a] != hap[b]; n_opp_elig += is_opp; n_same_elig += not is_opp
        if a in tied or b in tied:
            t = a if a in tied else b
            if is_opp:
                refused.append(dict(pair=[a, b], reason=f"tie: {t} is equally related to {', '.join(tied[t])}; not joined (a tie is never decided by a name)"))
            continue
        if best.get(a) == b and best.get(b) == a:
            (opp if is_opp else same).append((a, b))
        elif is_opp and (best.get(a) != b):
            refused.append(dict(pair=[a, b], reason=f"the best partner of {a} is {best.get(a)} ({kind(best.get(a))}), not {b}"))
        elif is_opp:
            refused.append(dict(pair=[a, b], reason=f"the best partner of {b} is {best.get(b)} ({kind(best.get(b))}), not {a}"))
    joined = []; already = []; joins = []
    def comp_of(x):
        r = find(x); gs = sorted(g for g in groups if find(g) == r); return gs, sum(len(groups[g]) for g in gs)
    for a, b in opp:
        p = pairs[(a, b)] if (a, b) in pairs else pairs[(b, a)]; row = p["row"]
        if row["joint"] or find(a) == find(b):
            already.append((a, b)); continue
        ga, na = comp_of(a); gb, nb = comp_of(b)
        if cap and na + nb > int(cap):
            refused.append(dict(pair=[a, b], reason=f"size check: the joined subset would hold {na + nb} sequences > {int(cap)} (components {na} + {nb}); not joined", component_a=ga, component_b=gb, sequences_a=na, sequences_b=nb)); continue
        row["joint"] = True; row["not_joint_because"] = ""
        row["evidence"] += f"; haplotype-partner rule: {a} holds {hap[a]} copies only and {b} holds {hap[b]} copies only, each is the other's best partner among all groups, no tie (one tree subset; PROPOSAL rule)"
        par[find(a)] = find(b); joined.append((a, b))
        joins.append(dict(pair=[a, b], component_a_groups=ga, component_b_groups=gb, sequences_a=na, sequences_b=nb, sequences_after=na + nb, groups_after=len(ga) + len(gb), size_check=cap,
                          note="" if len(ga) + len(gb) == 2 else "the join merges two joint-rule components: groups without a joint-rule link between them now share a subset"))
    if report is not None:
        report.update(rule="haplotype_partner (PROPOSAL; gfcgraph 0.7.3)", enabled=True, min_members=mn, size_check_binding=cap, haplotype_specific_groups={h: sorted(g for g, x in hap.items() if x == h) for h in sorted(set(hap.values()))},
                      possible_opposite_haplotype_pairs=n_opp_possible, opposite_haplotype_pairs_meeting_criteria_1_to_3=n_opp_elig, reciprocal_best_opposite_pairs=[list(x) for x in opp], joined_by_this_rule=[list(x) for x in joined], joins=joins,
                      already_joint_by_the_joint_rule=[list(x) for x in already], not_joined=refused, groups_with_a_tied_best_partner={g: v for g, v in sorted(tied.items()) if g in hap},
                      CONTROL_possible_same_haplotype_pairs=n_same_possible, CONTROL_same_haplotype_pairs_meeting_criteria_1_to_3=n_same_elig, CONTROL_reciprocal_best_same_haplotype_pairs=[list(x) for x in same],
                      control_reading="same criteria and thresholds as the rule (eligible, each other's untied best partner among all groups); the rule never joins same-haplotype pairs. Compare joined / possible opposite pairs with reciprocal-best / possible same pairs: opposite pairs are a haplotype-split signal only if their rate is higher.")
    return joined


def define_subsets(N, rev_rows, tierA=lambda r: bool(r.get("catalogue")), S=None, haplotype_partner=None, report=None):
    """-> (subsets: list of dict(groups, sequences, links), group table). A subset = connected component of revised groups under the
    JOINT rule: (i) comparable architecture (dominant classes 'same' or 'partial', or not assessable), (ii) related in both
    directions (share of members with a best similarity to the other group above the NEG- floor >= joint_min_frac_related) and
    (iii) mixing evidence: members at least as close to the other group as to their own (>= joint_min_frac_closer), or an
    existing-tree / imported-group relation between their orthogroups. Otherwise the groups get separate trees."""
    S = S or N.S; groups = defaultdict(list)
    for r in rev_rows:
        if r["revised_group"] and r["seq_id"] in N.pos:
            groups[r["revised_group"]].append(r["seq_id"])
    st = _group_stats(N, groups); ogs_of = {g: sorted({N.og_of[s] for s in ms if N.og_of.get(s)}) for g, ms in groups.items()}
    dom = {}
    for g, ms in groups.items():
        c = Counter(N.arch[s]["arch_class"] for s in ms if s in N.arch and N.arch[s]["source"] == "positions")
        dom[g] = (c.most_common(1)[0][0], next(N.arch[s]["arch_units"] for s in ms if s in N.arch and N.arch[s]["source"] == "positions" and N.arch[s]["arch_class"] == c.most_common(1)[0][0]), c) if c else None
    evo = defaultdict(list)
    for e in N.edges_og:
        if e["kind"] == "evolution" and not (e["metric"] == "old_tree_relation" and e["value"] == "separate_clades"):
            evo[(e["og_a"], e["og_b"])].append(f"{e['metric'].replace('groups_shared_', 'shared groups of ')}: {e['value']}" + (f" in {e['detail'].split(':')[0]}" if e["metric"] == "old_tree_relation" else ""))
    par = {g: g for g in groups}; links = []; near = {}; pairs = {}
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    gl = sorted(groups)
    for i, a in enumerate(gl):
        for b in gl[i + 1:]:
            if (a, b) not in st:
                continue
            ra, ca, mxa = st[(a, b)]; rb, cb, mxb = st[(b, a)]
            if max(mxa, mxb) < N.floor[N.S["primary_k"]]:
                continue
            arel = "not assessable (no domain positions in one group)" if not dom[a] or not dom[b] else arch_relation(dom[a][1], dom[b][1])
            ok1 = arel in ("same", "partial") or arel.startswith("not assessable"); ok2 = min(ra, rb) >= S["joint_min_frac_related"]
            ev = [x for oa in ogs_of[a] for ob in ogs_of[b] for x in evo.get((min(oa, ob), max(oa, ob)), [])] if ogs_of[a] != ogs_of[b] else []
            mix = [f"{c:.2f} of {x} at least as close to {y} as to its own group" for c, x, y in ((ca, a, b), (cb, b, a)) if c is not None and c >= S["joint_min_frac_closer"]]
            same_og = bool(set(ogs_of[a]) & set(ogs_of[b]))           # parts of one split orthogroup: the split is architecture-based, no joint tree by default
            ok3 = bool(mix or ev)
            why = f"architecture {arel}; related shares {ra:.2f} / {rb:.2f}; mixing: {'; '.join(mix + ev[:3]) or 'none'}"
            joint = ok1 and ok2 and ok3 and not (same_og and arel not in ("same",))
            links.append(dict(group_a=a, group_b=b, joint=joint, architecture_relation=arel, related_share_a_to_b=round(ra, 3), related_share_b_to_a=round(rb, 3),
                              closer_share_a_to_b="NA" if ca is None else round(ca, 3), closer_share_b_to_a="NA" if cb is None else round(cb, 3), evidence=why,
                              not_joint_because="" if joint else "; ".join(x for x, ok in (("architectures are not comparable", ok1), ("fewer than the required share of members are related above the NEG- floor", ok2),
                                                                                         ("no mixing evidence (sequence or existing trees / groups)", ok3)) if not ok)))
            if joint:
                par[find(a)] = find(b)
            pairs[(a, b)] = dict(ok1=ok1, ok2=ok2, blocked=same_og and arel not in ("same",), ra=ra, rb=rb, mx=max(mxa, mxb), row=links[-1])
            for x, y, r in ((a, b, ra), (b, a, rb)):
                if x not in near or r > near[x][1]:
                    near[x] = (y, r)
    if haplotype_partner and haplotype_partner.get("enabled"):          # 0.7.2 (L58): off unless the family definition switches it on; with it off nothing above changes
        haplotype_partner_pass(N, groups, pairs, find, par, tierA, haplotype_partner, report)
    elif report is not None:
        report.update(rule="haplotype_partner (PROPOSAL)", enabled=False)
    comp = defaultdict(list)
    for g in gl:
        comp[find(g)].append(g)
    subs = []
    for gs in comp.values():
        seqs = sorted(s for g in gs for s in groups[g]); nA = sum(1 for s in seqs if tierA(N.seqs[s]))
        subs.append(dict(groups=sorted(gs), sequences=seqs, n_tierA=nA, dominant={g: dom[g][0] if dom[g] else "" for g in gs},
                         arch_counts=sum((dom[g][2] for g in gs if dom[g]), Counter())))
    subs.sort(key=lambda x: (-x["n_tierA"], -len(x["sequences"]), x["groups"]))
    return subs, links, groups, near


def sequence_checks(seq, R=None):
    R = R or ELIGIBILITY_RULES; why = []; seq = (seq or "").rstrip("*")
    if not seq:
        return ["no protein sequence"]
    if "*" in seq:
        why.append("internal stop codon in the protein")
    if seq.count("X") / len(seq) > R["max_unknown_residue_fraction"]:
        why.append(f"more than {R['max_unknown_residue_fraction']:g} unknown residues")
    if _low_complexity(seq, R):
        why.append("low-complexity sequence only")
    return why


def select_sequences(N, sub, tier_of, projected=(), S=None):
    """tree-input decision for every sequence of one subset. tier_of(seq row) -> 'A' | 'B' | 'C'.
    -> rows (seq_id, tier, eligible, in_T1, reasons, reduction_rule, kept_instead) and the reference median length."""
    import numpy as np
    S = dict(SUBSET_SETTINGS, **(S or {})); pk = N.S["primary_k"]; rows = {}; pre = []
    for s in sub["sequences"]:
        r = N.seqs[s]; why = sequence_checks(r.get("sequence"))
        if r.get("excluded"):
            why += exclusion_reasons(r)                      # 0.7.4 (L64): names the rule when the row carries the exclusion names of the catalogue
        if r.get("duplicate_of"):
            why.append(f"duplicate record of one physical copy (kept: {r['duplicate_of']})")
        if r.get("catalogue") and r.get("membership_state") == "rejected":
            why.append("membership rejected")
        rows[s] = dict(seq_id=s, tier=tier_of(r), reasons=why, reduction_rule="", kept_instead="")
        if not why:
            pre.append(s)
    ref = [len(N.seqs[s]["sequence"].rstrip("*")) for s in pre if rows[s]["tier"] == "A" and N.seqs[s].get("membership_state") in ("supported", "candidate")] or [len(N.seqs[s]["sequence"].rstrip("*")) for s in pre]
    med = statistics.median(ref) if ref else None
    for s in pre:
        L = len(N.seqs[s]["sequence"].rstrip("*"))
        if med and L < S["min_length_fraction_of_median"] * med:
            rows[s]["reasons"].append(f"fragment: length {L} < {S['min_length_fraction_of_median']:g} x median {med:g} of the subset")
        if med and L > S["max_length_fraction_of_median"] * med:
            rows[s]["reasons"].append(f"length outlier in this subset: length {L} > {S['max_length_fraction_of_median']:g} x median {med:g} (architectures not comparable; domain-level input instead)")
    el = [s for s in pre if not rows[s]["reasons"]]
    for s in rows:
        rows[s]["eligible"] = not rows[s]["reasons"]; rows[s]["in_T1"] = rows[s]["eligible"]
    if len(el) > 1:
        ix = np.array([N.pos[s] for s in el], int); J = N.Jp[np.ix_(ix, ix)].copy(); np.fill_diagonal(J, -1.0); sp = [N.seqs[s]["species"] for s in el]; spa = np.array(sp)
        nn = J.argmax(axis=1); other = np.where(spa[:, None] != spa[None, :], J, -1.0); nno = other.argmax(axis=1); besto = other.max(axis=1)
        tC = [i for i, s in enumerate(el) if rows[s]["tier"] == "C"]; par = {i: i for i in tC}
        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]; x = par[x]
            return x
        for i in tC:
            j = int(nn[i])
            if sp[j] == sp[i] and j in par and J[i, j] > 0:
                par[find(i)] = find(j)
        ch = defaultdict(list)
        for i in tC:
            ch[find(i)].append(i)
        dropped = set()
        for c in ch.values():
            if len(c) < 2:
                continue
            bridge = [i for i in c if sp[int(nn[i])] != sp[i]]
            keep = bridge or sorted(c, key=lambda i: (-besto[i], el[i]))[:S["inparalog_keep"]]
            for i in c:
                if i not in keep:
                    dropped.add(i); rows[el[i]].update(in_T1=False, reduction_rule="R1 species-specific expansion", kept_instead=";".join(el[k] for k in sorted(keep, key=lambda k: el[k])[:5]))
        genus = lambda x: x.split("_")[0]
        for i in tC:
            j = int(nno[i])
            if i in dropped or j in dropped or j not in par or besto[i] <= 0:
                continue
            if genus(sp[i]) == genus(sp[j]) and sp[i] != sp[j] and int(nno[j]) == i and i < j:
                a, b = sorted((i, j), key=lambda k: (sp[k] in projected, sp[k], el[k]))
                dropped.add(b); rows[el[b]].update(in_T1=False, reduction_rule="R2 congeneric pair", kept_instead=el[a])
    return [rows[s] for s in sub["sequences"]], med


def nearest_per_species(N, sub, anchors, tier_of):
    """NEG- comparison ONLY (never used for an export): per tier-C species, the single sequence most similar to any anchor (tier A)."""
    pk = N.S["primary_k"]; best = {}
    for s in sub["sequences"]:
        if tier_of(N.seqs[s]) == "C":
            v = max((N.sim.j(s, a, pk) for a in anchors), default=0.0); sp = N.seqs[s]["species"]
            if sp not in best or (v, s) > best[sp]:
                best[sp] = (v, s)
    return sorted(s for _, s in best.values())


def domain_sequences(N, classes, subset_of=None, state_of=None, S=None):
    """individual domain sequences of every protein with domain positions, for the classes given (e.g. ['CTLD']): the domain-level
    tree input, separate from the whole-protein input. One row per domain hit; the protein, its architecture and its physical copy
    stay attached. A hit shorter than min_domain_length_fraction_of_median of its class is kept in the table, not in the FASTA."""
    S = dict(SUBSET_SETTINGS, **(S or {})); rows = []
    for s in sorted(N.arch):
        a = N.arch[s]; r = N.seqs.get(s)
        if a["source"] != "positions" or not r or not r.get("sequence"):
            continue
        hits = [(st, en, c) for st, en, c in a["slots"] if set(c.split("/")) & set(classes)]
        for i, (st, en, c) in enumerate(hits):
            seg = r["sequence"][st - 1:en]
            rows.append(dict(seq_id=s, copy_id=r.get("copy_id", ""), species=r.get("species", ""), orthogroup=N.og_of.get(s, ""), domain_class=c, ordinal=i + 1, n_in_protein=len(hits),
                             start=st, end=en, length=len(seg), protein_length=len(r["sequence"]), arch_class=a["arch_class"], arch_ordered=a["arch_ordered"],
                             whole_protein_subset=(subset_of or {}).get(s, ""), whole_protein_tree_state=(state_of or {}).get(s, ""), membership_state=r.get("membership_state", ""),
                             excluded=bool(r.get("excluded")), exclusion_names=r.get("exclusion_names"), sequence=seg))
    med = {c: statistics.median(x["length"] for x in rows if x["domain_class"] == c) for c in {x["domain_class"] for x in rows}}
    for x in rows:
        why = []
        if x["length"] < S["min_domain_length_fraction_of_median"] * med[x["domain_class"]]:
            why.append(f"partial domain: {x['length']} residues < {S['min_domain_length_fraction_of_median']:g} x median {med[x['domain_class']]:g}")
        if x["excluded"]:
            why += exclusion_reasons(x)
        if x["membership_state"] == "rejected":
            why.append("membership rejected")
        if "*" in x["sequence"] or "X" in x["sequence"]:
            why.append("stop or unknown residue inside the domain")
        x["eligible"] = not why; x["reasons"] = why; x.pop("exclusion_names", None)          # the key served the reason only: the domain table keeps its columns
    return rows, med


def in_family(N, sub, family_classes=None):
    """a subset is a FAMILY tree input only if it holds a supported candidate, or a Gar / Mac member with a family-defining domain
    class. Otherwise its members are uncertain candidates: they stay in the network and are not forced into a tree."""
    if any(N.seqs[s].get("membership_state") == "supported" for s in sub["sequences"]):
        return True
    return not family_classes or any(N.seqs[s].get("catalogue") and s in N.arch and N.arch[s]["classes"] & set(family_classes) for s in sub["sequences"])


def _fa(path, recs):
    h = hashlib.md5()
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        for i, s in recs:
            t = f">{i}\n{s}\n"; f.write(t); h.update(t.encode())
    return h.hexdigest()


def export_subsets(N, subs, links, near, rev_rows, tier_of, out_dir, family, leaf_ids=None, projected=(), domain_classes=(), cost=None, S=None, family_classes=None, max_sequences=None):
    """writes the subset definition table, per subset the T1 FASTA (17-taxon; and the 13-taxon variant when it differs), one leaf map
    and one manifest per family, the reduction list, the list of sequences in no tree, and the domain-level FASTA + map."""
    S2 = dict(SUBSET_SETTINGS, **(S or {})); os.makedirs(out_dir, exist_ok=True); leaf_ids = dict(leaf_ids or {}); n_new = 0
    rev = {r["seq_id"]: r for r in rev_rows}; table = []; leafmap = []; reduced = []; notree = []; files = {}; subset_of = {}; state_of = {}; k = 0
    for sub in subs:
        sel, med = select_sequences(N, sub, tier_of, projected, S); t1 = [r for r in sel if r["in_T1"]]; nA = sum(1 for r in t1 if r["tier"] == "A")
        fam_ok = in_family(N, sub, family_classes)
        ok = len(t1) >= S2["min_tree_leaves"] and nA >= 1 and fam_ok
        sid = ""
        if ok:
            k += 1; sid = f"{family}_S{k:02d}"
        state = ("tree_input" if ok else "no supported candidate and no family domain in a Gar / Mac member: network only (uncertain candidates are not forced into a tree)" if not fam_ok
                 else "no eligible Gar / Mac copy: network only" if nA == 0 else f"fewer than {S2['min_tree_leaves']} tree-input sequences: network only")
        hapn = Counter(N.seqs[r["seq_id"]].get("hap", "") for r in t1 if r["tier"] == "A"); mx = max(hapn.values(), default=0)
        for r in sel:
            s = r["seq_id"]; q = N.seqs[s]; subset_of[s] = sid or "none"
            st = "tree_input" if (ok and r["in_T1"]) else "reduced (redundant distant sequence)" if (ok and r["eligible"]) else "not_in_tree"
            state_of[s] = st
            if st == "tree_input":
                if s not in leaf_ids:
                    n_new += 1; leaf_ids[s] = f"M{n_new:06d}"
                leafmap.append(dict(subset_id=sid, leaf_id=leaf_ids[s], seq_id=s, copy_id=q.get("copy_id", ""), species=q["species"], tier=r["tier"], in_13taxa=q["species"] not in projected,
                                    original_orthogroup=N.og_of.get(s, ""), revised_group=rev[s]["revised_group"], change=rev[s]["change"], membership_state=q.get("membership_state", ""), flags=";".join(q.get("flags") or []), position_check=q.get("position_check", ""),
                                    arch_class=N.arch[s]["arch_class"] if s in N.arch else "", domain_source=N.arch[s]["source"] if s in N.arch else "no domain table",
                                    length=len(q["sequence"].rstrip("*")), sequence_md5=hashlib.md5(q["sequence"].rstrip("*").encode()).hexdigest()))
            elif st.startswith("reduced"):
                reduced.append(dict(subset_id=sid, seq_id=s, species=q["species"], original_orthogroup=N.og_of.get(s, ""), rule=r["reduction_rule"], kept_instead=r["kept_instead"],
                                    kept_leaf_ids=";".join(leaf_ids.get(x, "") for x in r["kept_instead"].split(";") if x)))
            else:
                notree.append(dict(subset_id=sid or "none", seq_id=s, copy_id=q.get("copy_id", ""), species=q["species"], tier=r["tier"], original_orthogroup=N.og_of.get(s, ""),
                                   revised_group=rev[s]["revised_group"], membership_state=q.get("membership_state", ""), reasons="; ".join(r["reasons"]) or state))
        jl = [l for l in links if l["joint"] and l["group_a"] in sub["groups"] and l["group_b"] in sub["groups"]]
        nb = max(((near[g][1], near[g][0]) for g in sub["groups"] if g in near and near[g][0] not in sub["groups"]), default=None)
        nbl = next((l for l in links if nb and {l["group_a"], l["group_b"]} & set(sub["groups"]) and nb[1] in (l["group_a"], l["group_b"]) and not l["joint"]), None)
        row = dict(subset_id=sid or "(none)", tree_state=state, revised_groups=";".join(sub["groups"]), original_orthogroups=";".join(sorted({N.og_of[s] for s in sub["sequences"] if N.og_of.get(s)})),
                   architecture_classes="; ".join(f"{a or 'no Pfam hit'} x{n}" for a, n in sub["arch_counts"].most_common(4)) or "no domain positions (no Gar / Mac member with a domain table)",
                   joint_or_separate="joint tree of " + str(len(sub["groups"])) + " groups" if len(sub["groups"]) > 1 else "separate tree (one group)",
                   why=" || ".join(f"{l['group_a']} ~ {l['group_b']}: {l['evidence']}" for l in jl[:6]) + (f" (+{len(jl) - 6} more links)" if len(jl) > 6 else "") if jl else "single group",
                   nearest_other_group=nb[1] if nb else "", not_joined_because=nbl["not_joint_because"] + " [" + nbl["evidence"] + "]" if nbl else "",
                   median_length_reference=med, n_sequences_network=len(sel), n_eligible=sum(1 for r in sel if r["eligible"]),
                   **{f"T1_{t}": sum(1 for r in t1 if r["tier"] == t) for t in "ABC"}, T1_Gar=hapn.get("Gar", 0), T1_Mac=hapn.get("Mac", 0),
                   priority=("" if not ok else "1: two or more copies in one haplotype (a Gar / Mac duplication history to resolve)" if mx >= 2
                             else "2: at most one copy per haplotype (no Gar / Mac duplication to place; tree optional)"),
                   flags_in_T1="; ".join(f"{k} x{v}" for k, v in sorted(Counter(f for r in t1 for f in (N.seqs[r["seq_id"]].get("flags") or [])).items())), n_reduced_tierC=sum(1 for r in sel if r["eligible"] and not r["in_T1"]),
                   T1_17taxa=len(t1), T1_13taxa=sum(1 for r in t1 if N.seqs[r["seq_id"]]["species"] not in projected), n_not_eligible=sum(1 for r in sel if not r["eligible"]))
        if ok:
            recs = sorted((leaf_ids[r["seq_id"]], N.seqs[r["seq_id"]]["sequence"].rstrip("*")) for r in t1)
            f17 = f"{sid}_T1_17taxa.faa"; files[f17] = _fa(os.path.join(out_dir, f17), recs); row["file_17taxa"] = f17
            r13 = sorted((leaf_ids[r["seq_id"]], N.seqs[r["seq_id"]]["sequence"].rstrip("*")) for r in t1 if N.seqs[r["seq_id"]]["species"] not in projected)
            if len(r13) != len(recs) and len(r13) >= S2["min_tree_leaves"]:
                f13 = f"{sid}_T1_13taxa.faa"; files[f13] = _fa(os.path.join(out_dir, f13), r13); row["file_13taxa"] = f13
            else:
                row["file_13taxa"] = "same as 17taxa" if len(r13) == len(recs) else "fewer than the minimum number of leaves"
            if cost:
                row["cost_estimate"] = cost(len(recs), int(med or 0))
            if max_sequences:
                row["size_check"] = (f"within the design constraint ({len(recs)} <= {max_sequences} sequences)" if len(recs) <= max_sequences else
                                     f"LARGER than the design constraint ({len(recs)} > {max_sequences} sequences): one coherent subset, not cut; see the projected time")
        table.append(row)
    for s, r in N.seqs.items():                         # sequences outside every revised group
        if s not in subset_of:
            notree.append(dict(subset_id="none", seq_id=s, copy_id=r.get("copy_id", ""), species=r.get("species", ""), tier=tier_of(r), original_orthogroup=N.og_of.get(s, ""),
                               revised_group=rev.get(s, {}).get("revised_group", ""), membership_state=r.get("membership_state", ""),
                               reasons="no protein sequence" if not r.get("sequence") else "in no revised group (unassigned candidate: stays in the network, no forced tree membership)"))
    cols = ["subset_id", "tree_state", "priority", "joint_or_separate", "revised_groups", "original_orthogroups", "architecture_classes", "why", "nearest_other_group", "not_joined_because", "median_length_reference",
            "n_sequences_network", "n_eligible", "T1_A", "T1_Gar", "T1_Mac", "T1_B", "T1_C", "n_reduced_tierC", "T1_17taxa", "T1_13taxa", "n_not_eligible", "flags_in_T1", "file_17taxa", "file_13taxa", "size_check", "cost_estimate"]
    hdr = f"{family}: PROVISIONAL method-validation table on an unfrozen catalogue (not family counts). "
    write_tsv(os.path.join(out_dir, f"{family}_subsets.tsv"), table, cols, hdr + "One row per coherent phylogenetic subset. T1_A = Gar + Mac copies (all eligible retained); T1_B = C. fuscus + Ch. apus (full eligible coverage); T1_C = other taxa after the two documented redundancy rules. 13-taxon scope = 17 minus the projected proteomes (Ch. apus, C. dussumieri, P. lineatus, T. rosablanca): it keeps every Gar, Mac and C. fuscus sequence of T1; 'full coverage of Ch. apus' applies to the 17-taxon scope only.")
    write_tsv(os.path.join(out_dir, f"{family}_subset_leaf_map.tsv"), leafmap, None if not leafmap else list(leafmap[0]), hdr + "Leaf ids encode nothing; an L id is the id of the same sequence in the broad repertoire files, an M id is new in the subsets.")
    write_tsv(os.path.join(out_dir, f"{family}_reduced.tsv"), reduced, ["subset_id", "seq_id", "species", "original_orthogroup", "rule", "kept_instead", "kept_leaf_ids"], hdr + "Tier-C sequences left out of T1 by rule R1 / R2 (they stay in the network and are the T3 expansion).")
    write_tsv(os.path.join(out_dir, f"{family}_not_in_any_tree.tsv"), notree, ["subset_id", "seq_id", "copy_id", "species", "tier", "original_orthogroup", "revised_group", "membership_state", "reasons"], hdr + "Sequences and candidates that are in the network and in no tree input, with every reason.")
    excl = [dict(subset_id=r["subset_id"], seq_id=r["seq_id"], leaf_id_in_the_broad_repertoire=leaf_ids.get(r["seq_id"], ""), species=r["species"], decision="not a tree input", reason=r["reasons"]) for r in notree if r["subset_id"] != "none"]
    excl += [dict(subset_id=r["subset_id"], seq_id=r["seq_id"], leaf_id_in_the_broad_repertoire=leaf_ids.get(r["seq_id"], ""), species=r["species"], decision="left out of T1 (kept for T3)", reason=f"{r['rule']}; kept instead: {r['kept_instead']}") for r in reduced]
    write_tsv(os.path.join(out_dir, f"{family}_exclusion_list.tsv"), sorted(excl, key=lambda r: (r["subset_id"], r["seq_id"])), ["subset_id", "seq_id", "leaf_id_in_the_broad_repertoire", "species", "decision", "reason"],
              hdr + "Explicit exclusion list for the tree driver: every sequence of a subset's groups that is NOT in its T1 FASTA, with the reason. The T1 FASTA holds only tree inputs; the driver must drop none of them as a side effect of trimming.")
    write_tsv(os.path.join(out_dir, f"{family}_subset_links.tsv"), links, None if not links else list(links[0]), hdr + "Every pair of revised groups related above the NEG- floor, with the joint / separate decision and its evidence.")
    dman = {}
    if domain_classes:
        drows, dmed = domain_sequences(N, domain_classes, subset_of, state_of, S)
        for i, x in enumerate(sorted(drows, key=lambda x: (x["seq_id"], x["start"]))):
            x["domain_id"] = f"D{i + 1:06d}"
        tA = [x for x in drows if x["eligible"]]
        fn = f"{family}_domain_{'_'.join(domain_classes)}_GarMac.faa"; files[fn] = _fa(os.path.join(out_dir, fn), sorted((x["domain_id"], x["sequence"]) for x in tA))
        dc = ["domain_id", "seq_id", "copy_id", "species", "orthogroup", "domain_class", "ordinal", "n_in_protein", "start", "end", "length", "protein_length", "arch_class", "arch_ordered",
              "whole_protein_subset", "whole_protein_tree_state", "membership_state", "eligible", "reasons"]
        write_tsv(os.path.join(out_dir, f"{family}_domain_map.tsv"), sorted(drows, key=lambda x: x["domain_id"]), dc, hdr + "Domain-level tree input (separate from the whole-protein input): one row per domain hit with positions from the domain table.")
        dman = dict(file=fn, domain_classes=list(domain_classes), domain_sequences=len(tA), domain_hits=len(drows), median_domain_length=dmed,
                    proteins=len({x["seq_id"] for x in tA}), proteins_with_2plus_domains=len({x["seq_id"] for x in tA if x["n_in_protein"] > 1}),
                    from_proteins_not_in_a_whole_protein_tree=len({x["seq_id"] for x in tA if x["whole_protein_tree_state"] != "tree_input"}),
                    note="positions exist only for Gar and Mac (InterProScan); other taxa have no domain table with positions: their proteins need a domain scan before they can enter the domain-level alignment")
    man = dict(family=family, status="PROVISIONAL (method validation on an unfrozen catalogue; not production)", settings_ognet={k: v for k, v in N.S.items()}, settings_subsets=S2,
               NEG_floors={str(k): round(v, 5) for k, v in N.floor.items()}, subsets=sum(1 for r in table if r["tree_state"] == "tree_input"), files_md5=files, domain_level=dman,
               sequences_by_state=dict(Counter(state_of.values())), new_leaf_ids=n_new)
    with open(os.path.join(out_dir, f"{family}_subsets_manifest.json"), "w", encoding="utf-8") as f:
        json.dump(man, f, indent=1, sort_keys=True, default=str)
    return table, leafmap, reduced, notree, man

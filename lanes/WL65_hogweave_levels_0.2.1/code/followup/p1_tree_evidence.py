"""Phase 1 of the NLR follow-up (2026-12-07): why do LG12 NLR records have no root-stable tree group?
    python -B -X utf8 p1_tree_evidence.py <B4 run folder> <levels_per_copy_NLR table (0.2.1)> <out folder>

Reads only (no tree is built, no root set is rerun: B4 already ran the root sets):
  * the delivered ML trees and UFBoot consensus trees (work\\b4_trees), their trimmed alignments and IQ-TREE logs
  * B4 tables of the run (copy states, group provenance, stability groups, root-set sensitivity)
  * the levels table of hogweave 0.2.1, the compact LG12 row (81 records), the Pfam domain table of the family
Writes (prefix P1_):
  supported_sister_pairs      ROOT-INDEPENDENT layer: every Gar-Mac sister pair (cherry) of every delivered tree, with SH-aLRT / UFBoot,
                              presence in the consensus tree, and the tree groups of the two copies. 'supported' = SH-aLRT >= 80 AND UFBoot >= 95.
  supported_mixed_clades      every split side that holds Gar and Mac catalogue copies only (both present), with support
  mixed_groups_reconciliation the tree groups that hold copies of both orthogroups of the pair, by kind and by counting scope
  tree_adequacy               limits of each tree (support of the backbone, gappy sequences, composition test, long branches, outgroup sampling)
  LG12_per_record_causes      one row per record of the LG12 row: state class + one evidence column per candidate cause
  LG12_cause_summary          counts per state class and per named cause
A cherry is a property of the unrooted tree (two leaves joined at one node), so it does not depend on the root. The copy names of the two
species carry the same gene symbols for many pairs: that is a second reading of the same annotation history, NOT independent evidence."""
import collections, csv, os, re, statistics, sys
LANE = r"D:\_WL_NLR_HOGweave_EDF_2026-12-07"
TREES = LANE + r"\work\b4_trees"
STAGE2 = r"D:\_WL_tree_rebuild_NLR_2026-12-01\stage2"
S01DIR = LANE + r"\work\trees\NLR_S01_17taxa_T1"
SUBMAP = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\RESULTS\tree_inputs_NLR_2026-12-01\subsets\NLR_subset_leaf_map.tsv"
ROW = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L127_MS2_Fig3_gene_family_promotion\RESULTS\ROW_D2_NLR_LG12_ED_notitle_2026-12-07_VALUES_SHOWN.tsv"
DOM = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\code\fixtures\family_nlr\domains.cut.tsv"
OF17 = r"F:\data\Siluriformes_comparative_v1.0\_orthofinder_galaxy_17sp_dendroblast_2026-10-29"
PAIR = ("OG0000412", "OG0000177")
SH_MIN, UF_MIN = 80.0, 95.0
csv.field_size_limit(10**9)


def rd(p):
    with open(p, encoding="utf-8", newline="") as f:
        return list(csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t"))


def wr(p, rows, head):
    cols = list(rows[0]) if rows else ["empty"]
    with open(p, "w", encoding="utf-8", newline="") as f:
        for h in head:
            f.write("## " + h.replace("#", "no.") + "\n")
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore"); w.writeheader()
        for r in rows:
            w.writerow({k: ("" if v is None else str(v).replace("#", "no.").replace("\t", " ")) for k, v in r.items()})
    print("wrote", p, len(rows), "rows")


def parse(text):
    """newick -> (nodes, root). node = dict(kids, leaves frozenset, label, length, name)"""
    s = text.strip().rstrip(";"); pos = 0; nodes = []

    def tail():
        nonlocal pos
        a = pos
        while pos < len(s) and s[pos] not in ",():":
            pos += 1
        lab = s[a:pos]; ln = None
        if pos < len(s) and s[pos] == ":":
            pos += 1; a = pos
            while pos < len(s) and s[pos] not in ",()":
                pos += 1
            try:
                ln = float(s[a:pos])
            except ValueError:
                ln = None
        return lab, ln

    def node():
        nonlocal pos
        if s[pos] == "(":
            pos += 1; kids = [node()]
            while s[pos] == ",":
                pos += 1; kids.append(node())
            pos += 1; lab, ln = tail()
            nodes.append(dict(kids=kids, leaves=frozenset().union(*[nodes[k]["leaves"] for k in kids]), label=lab, length=ln, name="")); return len(nodes) - 1
        lab, ln = tail(); nodes.append(dict(kids=[], leaves=frozenset([lab]), label="", length=ln, name=lab)); return len(nodes) - 1
    root = node(); return nodes, root


def sup(lab):
    """'99.9/100' -> (99.9, 100.0); '98' (consensus tree: UFBoot only) -> (None, 98.0)"""
    m = re.match(r"^([\d.]+)/([\d.]+)$", lab or "")
    if m:
        return float(m.group(1)), float(m.group(2))
    m = re.match(r"^([\d.]+)$", lab or "")
    return (None, float(m.group(1))) if m else (None, None)


def splits(nodes, root):
    """every internal branch of the unrooted tree once -> list of (side frozenset (the side as serialised), other side, SH, UFBoot)"""
    ALL = nodes[root]["leaves"]; out = []; seen = set()
    for i, n in enumerate(nodes):
        if not n["kids"] or i == root:
            continue
        a, b = n["leaves"], ALL - n["leaves"]
        if len(a) < 2 or len(b) < 2:
            continue
        key = frozenset([a, b])
        if key in seen:
            continue
        seen.add(key); sh, uf = sup(n["label"]); out.append((a, b, sh, uf))
    return out


def cherries(nodes, root):
    """pairs of leaves joined at one node of the unrooted tree -> {frozenset pair: (SH, UFBoot) of the branch that separates the pair from the rest}"""
    out = {}
    for a, b, sh, uf in splits(nodes, root):
        for side in (a, b):
            if len(side) == 2:
                out[frozenset(side)] = (sh, uf)
    return out


def below_rule(sh, uf):
    return sh is None or uf is None or sh < SH_MIN or uf < UF_MIN


def side_test(nodes, root, leaves):
    """smallest side of the unrooted tree that holds every leaf of `leaves` (one side of an internal branch, else the whole tree) and the
    internal branches that lie inside that side -> dict(side, inner=[(sub side, SH, UFBoot)], n_inside, n_below)"""
    ALL = nodes[root]["leaves"]; leaves = frozenset(leaves); sp = splits(nodes, root); best = ALL
    for a, b, sh, uf in sp:
        for side in (a, b):
            if leaves <= side and len(side) < len(best):
                best = side
    inner = []
    for a, b, sh, uf in sp:
        sub = a if a < best else b if b < best else None
        if sub is not None:
            inner.append((sub, sh, uf))
    return dict(side=best, inner=inner, n_inside=len(inner), n_below=sum(1 for x, sh, uf in inner if below_rule(sh, uf)))


def residual_basis(p):
    """under which readings a group is residual (B4 group provenance row) -> text; the 'only under other configurations' label is fixed wording"""
    n = lambda k: int(p.get(k) or 0)
    c, nc, f, nf, o, no = n("core_readings_residual"), n("n_roots_with_group"), n("sensitivity_readings_residual"), n("n_sensitivity_roots_with_group"), n("other_configurations_residual"), n("other_configurations_with_group")
    tail = f"(residual under {c} of {nc} core roots with the group; {f} of {nf} roots of the full set with the group; {o} of {no} other configurations with the group)"
    if c == 0:
        return "residual only under other configurations / sensitivity roots " + tail
    if c == nc and f == nf:
        return "residual under every core root and every root of the full set that has the group " + tail
    return "residual under some roots " + tail


def fasta(p):
    d = {}; k = None
    with open(p, encoding="utf-8") as f:
        for l in f:
            l = l.rstrip("\n")
            if l.startswith(">"):
                k = l[1:].split()[0]; d[k] = []
            elif k:
                d[k].append(l)
    return {k: "".join(v) for k, v in d.items()}


def files_of(sid):
    pre = f"{sid}_17taxa_T1"; d = S01DIR if sid == "NLR_S01" else os.path.join(STAGE2, pre)
    return dict(tree=os.path.join(TREES, pre + ".treefile"), con=os.path.join(TREES, pre + ".contree"), trim=os.path.join(d, pre + ".trim.faa"), log=os.path.join(d, pre + ".log"), iqtree=os.path.join(d, pre + ".iqtree"))


def main():
    b4dir, levp, out = sys.argv[1], sys.argv[2], sys.argv[3]; os.makedirs(out, exist_ok=True)
    p5p = os.path.join(sys.argv[4], "P5_domains_per_copy_2026-12-07.tsv") if len(sys.argv) > 4 else ""
    p5 = {r["copy_id"]: r for r in rd(p5p)} if p5p and os.path.exists(p5p) else {}
    lev = {r["copy_id"]: r for r in rd(levp)}; states = {r["copy_id"]: r for r in rd(os.path.join(b4dir, "B4_copy_states_NLR.tsv"))}
    prov = [r for r in rd(os.path.join(b4dir, "B4_group_provenance_NLR.tsv")) if r["level_is_primary"] == "yes"]; prov_of = {r["group"]: r for r in prov}
    rootsens = {r["subset_id"]: r for r in rd(os.path.join(b4dir, "B4_root_set_sensitivity_NLR.tsv")) if r["level_is_primary"] == "yes"}
    submap = rd(SUBMAP); leafrow = {(r["subset_id"], r["leaf_id"]): r for r in submap}
    row = rd(ROW); lg12 = {r["copy_id"] for r in row}
    copies_of_leaf = collections.defaultdict(list)
    for c, r in states.items():
        if r["leaf_id"]:
            copies_of_leaf[(r["subset_id"], r["leaf_id"])].append(c)
    HEAD = ["B4 run folder: " + b4dir, "levels table: " + levp, f"supported = SH-aLRT >= {SH_MIN:g} AND UFBoot >= {UF_MIN:g} (rule of the tree lane). Node N12 = the Gar-Mac ancestor of the ASTRAL species tree.",
            "family definition NLR (GFC012 + GFC015) is an open author PROPOSAL. No gain or loss of a copy is inferred from any column."]
    sids = sorted({r["subset_id"] for r in states.values() if r["subset_id"] and os.path.exists(files_of(r["subset_id"])["tree"])})
    pairs = []; clades = []; adequacy = []; per_leaf = {}; cherry_of_copy = {}; clade_of_copy = {}; tree_of = {}
    for sid in sids:
        F = files_of(sid); nodes, root = parse(open(F["tree"], encoding="utf-8").read()); ALL = nodes[root]["leaves"]
        cn, cr = parse(open(F["con"], encoding="utf-8").read()) if os.path.exists(F["con"]) else ([], None)
        ch = cherries(nodes, root); chc = cherries(cn, cr) if cn else {}; tree_of[sid] = (nodes, root)

        def hap_of(leaf):
            cs = copies_of_leaf.get((sid, leaf), []); return (cs[0].split(":")[0] if cs else ""), cs
        # ---- alignment, composition test, terminal branches
        aln = fasta(F["trim"]) if os.path.exists(F["trim"]) else {}
        ncol = len(next(iter(aln.values()))) if aln else 0
        comp_fail = set(); pinf = ""
        if os.path.exists(F["log"]):
            for l in open(F["log"], encoding="utf-8", errors="replace"):
                m = re.match(r"^\s*\d+\s+(\S+)\s+[\d.]+%\s+(passed|failed)\s", l)
                if m and m.group(2) == "failed":
                    comp_fail.add(m.group(1))
                m = re.search(r"(\d+) parsimony-informative", l)
                if m:
                    pinf = m.group(1)
        term = {n["name"]: n["length"] for n in nodes if not n["kids"]}
        tl = sorted(v for v in term.values() if v is not None); med_t = statistics.median(tl) if tl else 0
        for leaf in ALL:
            sq = aln.get(leaf, ""); cov = (sum(1 for x in sq if x not in "-?Xx") / ncol) if ncol and sq else None
            per_leaf[(sid, leaf)] = dict(aligned_share=cov, composition_test="failed" if leaf in comp_fail else "passed" if os.path.exists(F["log"]) else "not assessed", terminal_branch=term.get(leaf),
                                         terminal_branch_over_median=(term[leaf] / med_t) if med_t and term.get(leaf) is not None else None)
        sp = splits(nodes, root); inner = [(sh, uf) for a, b, sh, uf in sp if sh is not None]
        gappy = [l for l in ALL if per_leaf[(sid, l)]["aligned_share"] is not None and per_leaf[(sid, l)]["aligned_share"] < 0.5]
        longb = sorted(((v, k) for k, v in term.items() if v is not None), reverse=True)[:1]
        spc = collections.Counter(leafrow.get((sid, l), {}).get("species", "species not recorded") for l in ALL)
        ogc = collections.Counter(leafrow.get((sid, l), {}).get("original_orthogroup", "") or "no orthogroup" for l in ALL)
        adequacy.append(dict(subset_id=sid, n_leaves=len(ALL), n_leaves_Gar_Mac_catalogue=sum(1 for l in ALL if copies_of_leaf.get((sid, l))), alignment_columns=ncol, parsimony_informative_sites=pinf or "not recorded",
                             internal_branches=len(inner), internal_branches_supported=sum(1 for sh, uf in inner if sh >= SH_MIN and uf >= UF_MIN),
                             share_internal_branches_supported=round(sum(1 for sh, uf in inner if sh >= SH_MIN and uf >= UF_MIN) / len(inner), 3) if inner else "",
                             internal_branches_SH_below_50_or_UFBoot_below_60=sum(1 for sh, uf in inner if sh < 50 or uf < 60),
                             n_sequences_more_than_half_gaps=len(gappy), sequences_more_than_half_gaps=";".join(sorted(gappy)) or "none",
                             n_sequences_failing_composition_test=len(comp_fail & ALL), sequences_failing_composition_test=";".join(sorted(comp_fail & ALL)) or "none",
                             longest_terminal_branch=f"{longb[0][1]}: {longb[0][0]:.3f}" if longb else "", median_terminal_branch=round(med_t, 4),
                             leaves_by_species="; ".join(f"{k}: {v}" for k, v in sorted(spc.items(), key=lambda kv: (-kv[1], kv[0]))), leaves_by_orthogroup="; ".join(f"{k}: {v}" for k, v in sorted(ogc.items(), key=lambda kv: (-kv[1], kv[0])))))
        # ---- sister pairs Gar x Mac
        for pr, (sh, uf) in sorted(ch.items(), key=lambda x: sorted(x[0])):
            a, b = sorted(pr); (ha, ca), (hb, cb) = hap_of(a), hap_of(b)
            if {ha, hb} != {"Gar", "Mac"}:
                continue
            if ha == "Mac":
                a, b, ca, cb = b, a, cb, ca
            ufc = chc.get(pr, (None, None))[1] if pr in chc else None
            ok = sh is not None and uf is not None and sh >= SH_MIN and uf >= UF_MIN
            la, lb = lev[ca[0]], lev[cb[0]]
            loc = lambda c: re.sub(r"_\d+$", "", c.split(":", 1)[1])
            d = dict(subset_id=sid, Gar_leaf=a, Mac_leaf=b, Gar_copies=";".join(sorted(ca)), Mac_copies=";".join(sorted(cb)), Gar_orthogroup=la["OG"], Mac_orthogroup=lb["OG"],
                     SH_aLRT=sh, UFBoot=uf, supported="yes" if ok else "no", pair_in_consensus_tree="yes" if pr in chc else "no", UFBoot_in_consensus_tree=ufc if ufc is not None else "not applicable",
                     Gar_tree_group=la["tree_group"], Mac_tree_group=lb["tree_group"], same_tree_group="yes" if la["tree_group"] == lb["tree_group"] and not la["tree_group"].startswith(("not", "unres")) else "no",
                     tree_group_kind=la["tree_group_kind"] if la["tree_group"] == lb["tree_group"] else f"{la['tree_group_kind']} / {lb['tree_group_kind']}",
                     Gar_on_LG12_row="yes" if any(c in lg12 for c in ca) else "no", Mac_on_LG12_row="yes" if any(c in lg12 for c in cb) else "no",
                     Gar_chrom=la["chrom"], Mac_chrom=lb["chrom"], Gar_start=la["start"], Mac_start=lb["start"],
                     same_gene_symbol_second_reading="yes" if loc(ca[0]) == loc(cb[0]) else "no",
                     Gar_aligned_share=round(per_leaf[(sid, a)]["aligned_share"], 3) if per_leaf[(sid, a)]["aligned_share"] is not None else "", Mac_aligned_share=round(per_leaf[(sid, b)]["aligned_share"], 3) if per_leaf[(sid, b)]["aligned_share"] is not None else "")
            pairs.append(d)
            for c in ca + cb:
                cherry_of_copy[c] = d
        # ---- split sides with Gar and Mac catalogue copies only
        for a, b, sh, uf in sp:
            for side in (a, b):
                hs = [hap_of(l)[0] for l in side]
                if all(hs) and "Gar" in hs and "Mac" in hs:
                    ok = sh is not None and sh >= SH_MIN and uf >= UF_MIN
                    cps = sorted(c for l in side for c in copies_of_leaf[(sid, l)])
                    ogs = collections.Counter(lev[c]["OG"] for c in cps)
                    d = dict(subset_id=sid, n_leaves=len(side), n_Gar_leaves=hs.count("Gar"), n_Mac_leaves=hs.count("Mac"), SH_aLRT=sh, UFBoot=uf, supported="yes" if ok else "no",
                             orthogroups="; ".join(f"{k}: {v}" for k, v in sorted(ogs.items(), key=lambda kv: (-kv[1], kv[0]))), n_copies_on_LG12_row=sum(1 for c in cps if c in lg12), copies=";".join(cps))
                    clades.append(d)
                    if ok:
                        for c in cps:
                            if c not in clade_of_copy or clade_of_copy[c]["n_leaves"] > d["n_leaves"]:
                                clade_of_copy[c] = d
    pairs.sort(key=lambda r: (r["subset_id"], r["Gar_copies"])); clades.sort(key=lambda r: (r["subset_id"], r["n_leaves"], r["copies"]))
    wr(os.path.join(out, "P1_supported_sister_pairs_2026-12-07.tsv"), pairs, HEAD + [
        "one row per Gar-Mac sister pair (two leaves joined at one node) of a delivered ML tree: a property of the unrooted tree, independent of the root and of the reconciliation.",
        "same_gene_symbol_second_reading: the two copies carry the same gene symbol in the two annotations; the symbols may derive from one annotation transfer, so this is a second reading, not independent evidence."])
    wr(os.path.join(out, "P1_supported_mixed_clades_2026-12-07.tsv"), clades, HEAD + ["one row per split side of a delivered ML tree that holds catalogue copies of Gar and of Mac and no other leaf (root-independent)."])
    # ---- outgroup sampling of S01 for the tree adequacy table
    og_all = {}
    with open(os.path.join(OF17, "orthogroups2.tsv"), encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["Orthogroup"] in ("OG0000412", "OG0000177", "OG0000062", "OG0020026"):
                og_all[r["Orthogroup"]] = {sp: [x.strip() for x in c.split(",") if x.strip()] for sp, c in r.items() if sp != "Orthogroup" and c}
    s01 = [r for r in submap if r["subset_id"] == "NLR_S01"]; ins = {r["seq_id"] for r in s01}
    samp = []
    for og, m in sorted(og_all.items()):
        for spn, g in sorted(m.items()):
            samp.append(dict(orthogroup=og, species=spn, n_genes_in_the_orthogroup=len(g), n_leaves_in_NLR_S01=sum(1 for x in g if x in ins)))
    for a in adequacy:
        if a["subset_id"] == "NLR_S01":
            for og in ("OG0000177", "OG0000062", "OG0020026"):
                non = [(len(g), sum(1 for x in g if x in ins)) for spn, g in og_all.get(og, {}).items() if spn not in ("Clarias_gariepinus", "Clarias_macrocephalus")]
                a[f"{og}_members_of_other_species_in_the_tree"] = f"{sum(x[1] for x in non)} of {sum(x[0] for x in non)}"
            a["note"] = "the subset samples the members of other species (tiers of the subset rule); this affects rooting and residual calls, not the sister pairs"
        a["root_sets"] = (f"core roots {rootsens[a['subset_id']]['core_roots_run']} run, {rootsens[a['subset_id']]['core_distinct_partitions']} distinct partitions; full root set {rootsens[a['subset_id']]['full_roots_run']} run, "
                          f"{rootsens[a['subset_id']]['full_distinct_partitions']} distinct partitions, {rootsens[a['subset_id']]['full_copies_unresolved_by_root']} copies unresolved by root") if a["subset_id"] in rootsens else "not recorded"
    cols = sorted({k for a in adequacy for k in a}, key=lambda k: (k not in adequacy[0], list(adequacy[0]).index(k) if k in adequacy[0] else 0, k))
    adequacy = [{k: a.get(k, "not applicable") for k in cols} for a in adequacy]
    wr(os.path.join(out, "P1_tree_adequacy_2026-12-07.tsv"), adequacy, HEAD + ["one row per delivered tree: limits to keep beside every statement read from it. The root sets were run by B4 and are not rerun here."])
    wr(os.path.join(out, "P1_S01_outgroup_sampling_2026-12-07.tsv"), samp, HEAD + ["members of the four orthogroups of subset NLR_S01 per species (17-species run) and how many are leaves of the tree"])
    # ---- 1a: groups that hold copies of both orthogroups of the pair
    elig = [r for r in lev.values() if r["count_eligible"] == "yes"]; rec = []
    grp_leaves = collections.defaultdict(set)                     # leaves of every copy of a group (any eligibility) in its tree
    for c, r in lev.items():
        if c in states and states[c]["leaf_id"] and not r["tree_group"].startswith(("not ", "unresolved", "excluded")):
            grp_leaves[r["tree_group"].split(" [")[0]].add((states[c]["subset_id"], states[c]["leaf_id"]))
    gtest = {}
    for gid, ls in grp_leaves.items():
        sid_ = {x[0] for x in ls}
        if len(sid_) == 1 and next(iter(sid_)) in tree_of:
            gtest[gid] = side_test(*tree_of[next(iter(sid_))], [x[1] for x in ls])
    bygrp = collections.defaultdict(list)
    for r in elig:
        if not r["tree_group"].startswith(("not ", "unresolved", "excluded")):
            bygrp[r["tree_group"]].append(r)
    for gname, rs in sorted(bygrp.items(), key=lambda x: -len(x[1])):
        oa = [r for r in rs if r["OG"] == PAIR[0]]; ob = [r for r in rs if r["OG"] == PAIR[1]]
        onlg = [r for r in rs if r["copy_id"] in lg12]
        if not ((oa and ob) or onlg):
            continue
        gid = gname.split(" [")[0]; p = prov_of.get(gid, {})
        chs = [d for d in pairs if d["Gar_tree_group"] == gname and d["Mac_tree_group"] == gname]
        rec.append(dict(tree_group=gid, kind="residual (may hold more than one ancestral gene)" if "[residual" in gname else rs[0]["tree_group_kind"], subset_id=rs[0]["subset"],
                        holds_both_orthogroups_of_the_pair="yes" if oa and ob else "no",
                        n_copies_count_eligible=len(rs), n_Gar=sum(r["hap"] == "Gar" for r in rs), n_Mac=sum(r["hap"] == "Mac" for r in rs), n_OG0000412=len(oa), n_OG0000177=len(ob),
                        n_copies_on_LG12_row=len(onlg), n_LG12_Gar=sum(r["hap"] == "Gar" for r in onlg), n_LG12_Mac=sum(r["hap"] == "Mac" for r in onlg),
                        n_copies_on_other_chromosomes=len(rs) - len(onlg), chromosomes="; ".join(f"{k}: {v}" for k, v in sorted(collections.Counter(r["chrom"] for r in rs).items(), key=lambda kv: (-kv[1], kv[0]))),
                        group_node_SH_aLRT=p.get("SH_aLRT", ""), group_node_UFBoot=p.get("UFBoot", ""), group_node_supported=p.get("meets_high_confidence", ""),
                        group_node_leaves=p.get("node_n_leaves", ""), group_node_leaves_not_in_group=p.get("node_leaves_not_in_group", ""),
                        core_roots_with_group=f"{p.get('n_roots_with_group', '')} of {p.get('n_roots_run', '')}", full_root_set_roots_with_group=f"{p.get('n_sensitivity_roots_with_group', '')} of {p.get('n_sensitivity_roots_run', '')}",
                        root_stable_under_full_root_set=p.get("root_stable_under_full_root_set", ""),
                        residual_basis=residual_basis(p) if "[residual" in gname else "not applicable: not a residual group",
                        tree_test__leaves_of_smallest_side_holding_the_group=len(gtest[gid]["side"]) if gid in gtest else "not assessed: no tree",
                        tree_test__internal_branches_inside_that_side=gtest[gid]["n_inside"] if gid in gtest else "not assessed: no tree",
                        tree_test__internal_branches_inside_below_the_support_rule=gtest[gid]["n_below"] if gid in gtest else "not assessed: no tree", readings_residual_core=p.get("core_readings_residual", ""), readings_residual_full=p.get("sensitivity_readings_residual", ""),
                        other_configurations_with_group=p.get("other_configurations_with_group", ""), other_configurations_residual=p.get("other_configurations_residual", ""),
                        group_level_flags_from_B4_group_flags=p.get("group_flags", "") or "none", event_above_the_group=p.get("cut_above_group_over_roots", ""),
                        n_sister_pairs_inside=len(chs), n_supported_sister_pairs_inside=sum(d["supported"] == "yes" for d in chs), copies=";".join(sorted(r["copy_id"] for r in rs))))
    wr(os.path.join(out, "P1_mixed_groups_reconciliation_2026-12-07.tsv"), rec, HEAD + [
        "one row per tree group at N12 that holds copies of both orthogroups of the pair (OG0000412, OG0000177) OR a record of the LG12 row. Counting scopes are separate columns: "
        "all count-eligible copies of the family (any chromosome) and the 81 records of the LG12 row {definition}.",
        "residual = a duplication at or above N12 lies inside the group under at least one configuration (B4 rule), so the group may hold more than one ancestral gene {definition}. residual_basis says under which readings: "
        "a group that is residual under no core root is labelled 'residual only under other configurations / sensitivity roots'; for such a group the residual call depends on the root or the configuration.",
        "group_level_flags_from_B4_group_flags are flags of the whole group over all configurations, not measured on a record. tree_test__* = measured here on the delivered ML tree: the smallest side of the unrooted tree that holds "
        "every leaf of the group, the internal branches inside it, and how many are below the support rule. With 0 internal branches inside, the flags 'low_support_inside' / 'unresolved_node_inside' cannot hold in this tree."])
    # ---- 1b: per-record causes
    dom = collections.defaultdict(list)
    for r in rd(DOM):
        dom[r["panel_protein_id"]].append(r)
    FX = os.path.dirname(DOM)
    tr_of = {r["panel_protein_id"]: (r["hap"], r["default_id"].replace("rna-", "")) for r in rd(os.path.join(FX, "protein_ids.cut.tsv"))}
    scanned = {(r["hap"], r["transcript"]) for r in rd(os.path.join(FX, "domains_scanned_proteins.cut.tsv"))}
    prot_copies = collections.Counter(r["panel_protein_id"] for r in lev.values() if r["panel_protein_id"].startswith(("Cgari", "Cmacr")))
    s01len = [int(lev[c]["protein_length"]) for (sid, l), cs in copies_of_leaf.items() if sid == "NLR_S01" for c in cs[:1] if int(lev[c]["protein_length"] or 0) > 0]
    medlen = statistics.median(s01len) if s01len else 0
    out_rows = []
    for r in sorted(row, key=lambda x: (x["haplotype"], int(x["start"]))):
        c = r["copy_id"]; l = lev[c]; st = states[c]; sid = st["subset_id"]; leaf = st["leaf_id"]; tg = l["tree_group"]; gid = tg.split(" [")[0]; p = prov_of.get(gid, {})
        if tg.startswith("not assessed: not a tree input"):
            cls = "not assessed: not a tree input"
        elif tg.startswith("not assessed: tree input"):
            cls = "not assessed: no tree for its subset"
        elif tg.startswith("unresolved"):
            cls = "unresolved: no group at N12"
        elif "[residual" in tg:
            cls = "residual group (may hold more than one ancestral gene)"
        elif p.get("root_stable_under_full_root_set") == "yes":
            cls = "root-stable tree group"
        else:
            cls = "tree group, not stable under the full root set" if p.get("root_stable_under_full_root_set") == "no" else "tree group, root stability not recorded"
        isres = cls.startswith("residual"); basis = residual_basis(p) if isres else "not applicable"
        gt = gtest.get(gid) if (isres or cls.startswith(("root-stable", "tree group"))) else None
        path = [(sh, uf) for sub, sh, uf in gt["inner"] if leaf in sub] if gt else []
        pl = per_leaf.get((sid, leaf), {}); ch = cherry_of_copy.get(c); cl = clade_of_copy.get(c)
        ds = sorted(dom.get(l["panel_protein_id"], []), key=lambda x: int(x["start"])); names = [x["name"] for x in ds]
        isprot = l["panel_protein_id"].startswith(("Cgari", "Cmacr")); scan = isprot and tr_of.get(l["panel_protein_id"]) in scanned
        arch = " > ".join(re.sub(r" domain$", "", n) for n in names) or (("scanned, no Pfam row" if scan else "not assessed: protein not in the scanned set of the domain table") if isprot else "no protein")
        has_nacht = any("NACHT" in n for n in names); n_lrr = sum(1 for n in names if "eucine" in n or "LRR" in n)
        d5 = p5.get(c)            # phase 5 domain table (model protein of the copy, genome-wide scan table): replaces the cut domain table when given
        if d5:
            dst = d5["domain_state"]; has_nacht = d5["NACHT__any_member_database"] == "yes"; n_lrr = d5["n_LRR_Pfam_rows"]
            arch = (d5["pfam_architecture"] if d5["pfam_architecture"] not in ("none", "not assessed") else dst) + f" [{d5['architecture_class']}]"
        plen = int(l["protein_length"] or 0)
        causes = []; flags = []
        # support: flags of the whole group (B4 group_flags), then the test on the delivered tree
        if isres:
            for fl, txt in (("low_support_inside", "branch below the support rule inside the group"), ("unresolved_node_inside", "unresolved node inside the group")):
                if fl in (p.get("group_flags") or ""):
                    flags.append(f"group-level flag (from B4 group_flags): {txt}")
        if not gt:
            ttest = "not assessed: no group in a delivered tree"
        elif gt["n_inside"] == 0:
            ttest = "cannot hold in this tree: no internal branch inside the smallest side that holds the group"
        else:
            ttest = (f"holds at group level in this tree: {gt['n_below']} of {gt['n_inside']} internal branches inside the smallest side that holds the group are below the support rule; "
                     f"{sum(1 for sh, uf in path if below_rule(sh, uf))} of {len(path)} of them lie between this record and the group node") if gt["n_below"] else f"does not hold in this tree: 0 of {gt['n_inside']} internal branches inside are below the support rule"
        # root
        if st.get("state_full_root_set") == "unresolved_by_root":
            causes.append("root: no group under the full root set (unresolved by root)")
        if p and p.get("root_stable_under_full_root_set") == "no":
            causes.append("root: group not stable under the full root set")
        # alignment
        frag = (pl.get("aligned_share") is not None and pl["aligned_share"] < 0.5) or (medlen and plen and plen < 0.5 * medlen)
        if frag and not cls.startswith("root-stable"):
            causes.append("alignment coverage: sequence covers less than half of the alignment or is shorter than half the median length")
        if pl.get("composition_test") == "failed":
            causes.append("alignment: sequence fails the composition test")
        # annotation / family boundary / no tree
        if cls == "not assessed: not a tree input":
            causes.append("annotation / subset rule: " + (st.get("reason_code") or st.get("assignment_cause") or "reason not recorded"))
            if not l["panel_protein_id"].startswith(("Cgari", "Cmacr")):
                causes.append("annotation: no protein in the OrthoFinder input")
        if cls == "not assessed: no tree for its subset":
            causes.append("no tree: IQ-TREE refuses the subset (fewer than 4 distinct sequences; short proteins)" if sid == "NLR_S09" else "no tree delivered for the subset")
        if cls.startswith("unresolved"):
            causes.append("no group at N12 after analysis (" + (st.get("assignment_cause") or st.get("assignment_state") or "") + ")")
        notes = []
        if d5:
            if d5["protein"] != "none" and not has_nacht:
                causes.append(f"fragment: domain not assessable (protein of {d5['protein_length']} aa, scanned, no NACHT row)" if d5["short_protein"].startswith("yes")
                              else f"domain: scanned protein of {d5['protein_length']} aa without a NACHT row (domain rows: {d5['architecture_class']})")
            elif d5["protein"] == "none" and d5["domain_state"].startswith("not assessed"):
                causes.append("domain: not assessed, every protein of the gene record was excluded from the scan input by its filter (a missing assessment, not a mechanism)" if "filter" in d5["domain_state"]
                              else "domain: not assessed, " + d5["domain_state"].split(": ", 1)[1] + " (a missing assessment, not a mechanism)")
        elif isprot and not has_nacht and (scan or names):
            causes.append(f"fragment: domain not assessable (protein of {plen} aa, scanned, no NACHT row)" if medlen and plen < 0.5 * medlen else "domain: protein scanned, no NACHT domain row")
        elif isprot and not scan and not names:
            causes.append("domain: not assessed, the protein is not in the scanned set of the domain table (a missing assessment, not a mechanism)")
        if prot_copies.get(l["panel_protein_id"], 0) > 1:
            notes.append(f"annotation: {prot_copies[l['panel_protein_id']]} genomic placements share this protein (one leaf)")
        named = [x for x in causes]
        out_rows.append(dict(
            copy_id=c, hap=l["hap"], chrom=l["chrom"], start=l["start"], end=l["end"], gene_id=l["gene_id"], description=l["description"], OG=l["OG"], subset=l["subset"], leaf_id=leaf or "no leaf",
            state_class=cls, residual_basis=basis, class_definition_not_a_cause="a duplication at or above N12 lies inside the group under at least one configuration" if isres else "not applicable", tree_group=tg, tree_group_any_node=l.get("tree_group_any_node", ""), group_n_copies=p.get("n_copies", "") if p else "no group",
            cause_support__group_node_SH_aLRT=p.get("SH_aLRT", "") if p else "no group", cause_support__group_node_UFBoot=p.get("UFBoot", "") if p else "no group",
            cause_support__group_level_flags_from_B4_group_flags=(p.get("group_flags") or "none") if p else "no group", group_level_flags=" | ".join(flags) or "none",
            cause_support__tested_on_the_delivered_tree=ttest,
            cause_support__internal_branches_inside_the_group_side=gt["n_inside"] if gt else "not assessed", cause_support__internal_branches_inside_below_the_support_rule=gt["n_below"] if gt else "not assessed",
            cause_support__branches_between_record_and_group_node=len(path) if gt else "not assessed", cause_support__branches_between_record_and_group_node_below_the_support_rule=sum(1 for sh, uf in path if below_rule(sh, uf)) if gt else "not assessed", cause_support__event_above_the_group=p.get("cut_above_group_over_roots", "") if p else "no group",
            cause_root__core_roots_with_group=f"{p.get('n_roots_with_group')} of {p.get('n_roots_run')}" if p else "no group",
            cause_root__full_root_set_roots_with_group=f"{p.get('n_sensitivity_roots_with_group')} of {p.get('n_sensitivity_roots_run')}" if p else "no group",
            cause_root__state_under_full_root_set=st.get("state_full_root_set") or "not a tree leaf",
            cause_alignment__aligned_share_of_trimmed_columns=round(pl["aligned_share"], 3) if pl.get("aligned_share") is not None else "not a tree leaf",
            cause_alignment__protein_length=plen or "no protein", cause_alignment__length_over_median_of_S01_Gar_Mac=round(plen / medlen, 2) if plen and medlen else "no protein",
            cause_alignment__composition_test=pl.get("composition_test", "not a tree leaf"), cause_alignment__terminal_branch_over_median=round(pl["terminal_branch_over_median"], 2) if pl.get("terminal_branch_over_median") is not None else "not a tree leaf",
            cause_domain__source=("phase 5 domain table: model protein of the copy, InterProScan genome-wide table (" + d5["protein"] + ", " + str(d5["protein_length"]) + " aa)") if d5 else "family domain table of the earlier lane (panel protein)",
            cause_domain__architecture=arch, cause_domain__NACHT_row=(d5["NACHT__any_member_database"] if d5 else "yes" if has_nacht else "no" if (scan or names) else "not assessed"), cause_domain__n_LRR_rows=n_lrr,
            cause_domain__domain_specific_trees="see P1c tables (NACHT block, LRR block)" if sid == "NLR_S01" else "not assessed: record not in subset NLR_S01",
            cause_conversion__window_screen="see P1d table" if sid == "NLR_S01" else "not assessed: record not in subset NLR_S01",
            cause_family_boundary__description_names_NLR="yes" if re.search(r"NLR|NACHT|NOD", l["description"]) else "no",
            cause_taxon_sampling__leaves_of_other_species_in_group_node=p.get("node_leaves_not_in_group", "") if p else "no group",
            cause_annotation__copy_class=l["copy_class"], cause_annotation__placements_sharing_the_protein=prot_copies.get(l["panel_protein_id"], 0) or "no protein",
            cause_annotation__reason_recorded=st.get("reason_recorded_text") or "none",
            root_independent__sister_pair_partner=(ch["Mac_copies"] if l["hap"] == "Gar" else ch["Gar_copies"]) if ch else "no Gar-Mac sister pair",
            root_independent__sister_pair_SH_aLRT=ch["SH_aLRT"] if ch else "", root_independent__sister_pair_UFBoot=ch["UFBoot"] if ch else "",
            root_independent__sister_pair_supported=ch["supported"] if ch else "no pair", root_independent__partner_on_LG12_row=(ch["Mac_on_LG12_row"] if l["hap"] == "Gar" else ch["Gar_on_LG12_row"]) if ch else "no pair",
            root_independent__smallest_supported_Gar_Mac_clade=f"{cl['n_leaves']} leaves ({cl['n_Gar_leaves']} Gar + {cl['n_Mac_leaves']} Mac; {cl['SH_aLRT']}/{cl['UFBoot']})" if cl else "none",
            discriminating_causes=" | ".join(named) or "none beyond the class definition" if isres else " | ".join(named) or "none", n_discriminating_causes=len(named), notes_not_counted_as_causes=" | ".join(notes) or "none"))
    wr(os.path.join(out, "P1_LG12_per_record_causes_2026-12-07.tsv"), out_rows, HEAD + [
        "one row per record of the LG12 row (39 Gar + 42 Mac). state_class keeps apart: root-stable tree group (root_stable_under_full_root_set = yes in the B4 group provenance); residual group; unresolved (no group at N12); not assessed (not a tree input); not assessed (no tree).",
        "residual_basis: under which readings the group of a residual record is residual. 'residual only under other configurations / sensitivity roots' = residual under no core root; for these records the residual call depends on the root or the configuration.",
        "The class definition is NOT counted as a cause. group_level_flags (from B4 group_flags) are flags of the whole group over all configurations, not measured on the record; cause_support__tested_on_the_delivered_tree gives the test of the flag on the delivered ML tree. "
        "discriminating_causes = causes that tell records apart (root, alignment coverage / fragment, composition test, domain not assessed, reason recorded for a record without a group). A residual record with none is 'none beyond the class definition': it stays residual and is NOT released as resolved.",
        "cause_* columns give the evidence value of each candidate cause. root_independent_* = supported Gar-Mac sister pair / clade of the unrooted ML tree (complementary method).",
        f"median protein length of the Gar / Mac leaves of NLR_S01: {medlen:g} aa. A cause that applies is an observation about the record, not a demonstrated mechanism."])
    # ---- summary
    summ = []
    cc = collections.Counter((r["state_class"], r["hap"]) for r in out_rows)
    for k in sorted({k[0] for k in cc}, key=lambda k: -(cc[(k, "Gar")] + cc[(k, "Mac")])):
        sub = [r for r in out_rows if r["state_class"] == k]
        summ.append(dict(table="state class", item=k, n_Gar=cc[(k, "Gar")], n_Mac=cc[(k, "Mac")], n=len(sub), share_of_81=round(len(sub) / len(out_rows), 3),
                         n_with_a_supported_sister_pair=sum(r["root_independent__sister_pair_supported"] == "yes" for r in sub), n_in_a_supported_Gar_Mac_clade=sum(r["root_independent__smallest_supported_Gar_Mac_clade"] != "none" for r in sub),
                         n_without_a_discriminating_cause=sum(r["n_discriminating_causes"] == 0 for r in sub) if k != "root-stable tree group" else "not applicable"))
    nc = collections.Counter();
    for r in out_rows:
        if r["state_class"] != "root-stable tree group":
            for x in [y for y in r["discriminating_causes"].split(" | ") if not y.startswith("none")] + [y for y in r["group_level_flags"].split(" | ") if y != "none"] + ["note, not a cause: " + y for y in r["notes_not_counted_as_causes"].split(" | ") if y != "none"]:
                nc[(re.sub(r"\d+ genomic placements", "n genomic placements", re.sub(r"scanned protein of \d+ aa", "scanned protein of n aa", re.sub(r"\(protein of \d+ aa", "(protein shorter than half the median", x))), r["hap"])] += 1
    for k in sorted({k[0] for k in nc}, key=lambda k: -(nc[(k, "Gar")] + nc[(k, "Mac")])):
        summ.append(dict(table="group-level flag (not measured on the record)" if k.startswith("group-level") else "note (not counted as a cause)" if k.startswith("note") else "discriminating cause (records without a root-stable group; a record can carry several)", item=k, n_Gar=nc[(k, "Gar")], n_Mac=nc[(k, "Mac")], n=nc[(k, "Gar")] + nc[(k, "Mac")],
                         share_of_81=round((nc[(k, "Gar")] + nc[(k, "Mac")]) / len(out_rows), 3), n_with_a_supported_sister_pair="", n_in_a_supported_Gar_Mac_clade="", n_without_a_discriminating_cause=""))
    E = dict(n_with_a_supported_sister_pair="", n_in_a_supported_Gar_Mac_clade="", n_without_a_discriminating_cause="")
    res = [r for r in out_rows if r["state_class"].startswith("residual")]
    def add(table, item, sub, den=None):
        summ.append(dict(table=table, item=item, n_Gar=sum(r["hap"] == "Gar" for r in sub), n_Mac=sum(r["hap"] == "Mac" for r in sub), n=len(sub), share_of_81=round(len(sub) / (den or len(out_rows)), 3), **E))
    for k in sorted({r["residual_basis"].split(" (")[0] for r in res}):
        add("residual basis (residual records; share of the residual records)", k, [r for r in res if r["residual_basis"].startswith(k)], len(res))
    add("UNEXPLAINED-30 (residual records; share of the residual records)", "discriminating cause found", [r for r in res if r["n_discriminating_causes"]], len(res))
    miss = lambda r: all("missing assessment" in x for x in r["discriminating_causes"].split(" | "))
    add("UNEXPLAINED-30 (residual records; share of the residual records)", "of the records with a discriminating cause: root or alignment coverage", [r for r in res if r["n_discriminating_causes"] and not miss(r)], len(res))
    add("UNEXPLAINED-30 (residual records; share of the residual records)", "of the records with a discriminating cause: only 'domain not assessed' (a missing assessment, not a mechanism)", [r for r in res if r["n_discriminating_causes"] and miss(r)], len(res))
    add("UNEXPLAINED-30 (residual records; share of the residual records)", "none beyond the class definition (stays residual; not released as resolved)", [r for r in res if not r["n_discriminating_causes"]], len(res))
    add("UNEXPLAINED-30, strict reading (a missing assessment is not a cause; residual records; share of the residual records)", "root or alignment-coverage cause found", [r for r in res if r["n_discriminating_causes"] and not miss(r)], len(res))
    add("UNEXPLAINED-30, strict reading (a missing assessment is not a cause; residual records; share of the residual records)", "none beyond the class definition or a missing assessment (stays residual; not released as resolved)", [r for r in res if not r["n_discriminating_causes"] or miss(r)], len(res))
    for k in sorted({r["cause_support__tested_on_the_delivered_tree"].split(":")[0] for r in res}):
        add("group-level support flag tested on the delivered tree (residual records)", k, [r for r in res if r["cause_support__tested_on_the_delivered_tree"].startswith(k)], len(res))
    # family level: groups and copies counted separately (count-eligible copies with a group at N12)
    fam = collections.defaultdict(list)
    for r in elig:
        if not r["tree_group"].startswith(("not ", "unresolved", "excluded")):
            g_ = r["tree_group"].split(" [")[0]; st_ = prov_of.get(g_, {}).get("root_stable_under_full_root_set", "not recorded")
            fam[("residual" if "[residual" in r["tree_group"] else r["tree_group_kind"], st_)].append((g_, r))
    for (kind, st_), v in sorted(fam.items()):
        summ.append(dict(table="family: tree groups at N12, count-eligible copies (groups and copies counted separately)", item=f"kind {kind}; stable under the full root set: {st_}; {len({g for g, r in v})} groups",
                         n_Gar=sum(r["hap"] == "Gar" for g, r in v), n_Mac=sum(r["hap"] == "Mac" for g, r in v), n=len(v), share_of_81="not applicable (family scope)", **E))
    for scope, cl_ in (("across the delivered trees", clades), ("NLR_S01 only", [d for d in clades if d["subset_id"] == "NLR_S01"])):
        summ.append(dict(table="split sides with Gar and Mac catalogue copies only (root-independent)", item=f"{scope}: {len(cl_)} sides, {sum(d['supported'] == 'yes' for d in cl_)} supported",
                         n_Gar="", n_Mac="", n=len(cl_), share_of_81="not applicable (count of split sides)", **E))
    wr(os.path.join(out, "P1_LG12_cause_summary_2026-12-07.tsv"), summ, HEAD + ["counts over the 81 records of the LG12 row, except the rows of the tables 'family: ...' (all count-eligible copies) and 'split sides ...' (trees).",
        "The class definition of a residual group is not a cause. The two support flags are flags of the whole group (B4 group_flags). UNEXPLAINED-30: a residual record without a discriminating cause stays residual; nothing is released as resolved."])
    # ---- print
    print("trees read:", sids)
    print("Gar-Mac sister pairs:", len(pairs), "supported:", sum(d["supported"] == "yes" for d in pairs), "| by subset:", dict(collections.Counter((d["subset_id"], d["supported"]) for d in pairs)))
    pp = [d for d in pairs if {d["Gar_orthogroup"], d["Mac_orthogroup"]} == set(PAIR)]
    print("pairs OG0000412 x OG0000177:", len(pp), "supported", sum(d["supported"] == "yes" for d in pp), "in consensus", sum(d["pair_in_consensus_tree"] == "yes" for d in pp),
          "| same group:", dict(collections.Counter((d["same_tree_group"], d["tree_group_kind"]) for d in pp)), "| both on LG12:", sum(d["Gar_on_LG12_row"] == "yes" and d["Mac_on_LG12_row"] == "yes" for d in pp),
          "| same symbol:", sum(d["same_gene_symbol_second_reading"] == "yes" for d in pp))
    for s in summ:
        print(s["table"][:12], "|", s["item"][:120], "| Gar", s["n_Gar"], "Mac", s["n_Mac"], "| n", s["n"], "| pair", s["n_with_a_supported_sister_pair"], "clade", s["n_in_a_supported_Gar_Mac_clade"], "| no discriminating cause", s["n_without_a_discriminating_cause"])
    for a in adequacy:
        print(a["subset_id"], a["n_leaves"], "leaves", a["alignment_columns"], "cols; supported internal", a["internal_branches_supported"], "of", a["internal_branches"], "; gappy", a["n_sequences_more_than_half_gaps"], "; comp fail", a["n_sequences_failing_composition_test"], ";", a["longest_terminal_branch"])


if __name__ == "__main__":
    main()

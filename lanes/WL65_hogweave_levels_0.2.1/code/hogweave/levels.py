"""Levels of HOGweave 0.2.1 (2026-12-07; 0.2.0 + verify findings F1, F2, F3, F7, F8, F9), written for EVERY family as a default output of run_hogweave:

  L1 sequence network component   (seqnet: all pairs above the NEG- floor, k = 3..8; primary k = 4)
  L2 network community            (seqnet: Louvain at the primary k, seed stability)
  L3 orthogroup                   (OrthoFinder, 17 species, as in the B4 table)
  L3h HOG                         (hoglayer: HOG17r = reconstruction at the focal node of the 17-species run, and deeper nodes;
                                   HOG7 = N-level HOG files of the 7-species run). EXPLICIT LAYER: never a tree group, never a community.
  L4 phylogenetic subset          (subset_id of the B4 table)
  L5 tree group / residual group  (group of the B4 run at the Gar-Mac ancestor; kind hog / singleton / residual)
  L7 genomic locus                (R4 locus of the view inclusive, gap 500 kb, >= 3 members; coordinates of every copy)

Tables (prefix levels_): focal_node_verification, per_copy (the lookup table copy id <-> gene id <-> coordinates <-> every level),
network_nodes, network_components_by_k, network_community_runs, crosswalk_long, crosswalk_summary, orthogroup_pair_tests, checks.
Every level value of a copy is a group id or a STATE TEXT ('not assessed: ...', 'unresolved: ...', 'isolated node ...'): no empty
cell, and a state is never read as a group. Levels are complementary classifications, not a nested hierarchy; where one nests in
another by definition (HOG17r in its orthogroup; a tree group in its subset) the table says so and counts the exceptions.
"""
import collections, json, os, re, statistics, time, urllib.parse
from . import hoglayer as HL, seqnet as SN
from .tables import write_tsv, read_tsv, md5

VIEW = "inclusive_gap500kb_min3"
PANEL_ID = re.compile(r"^[A-Z][a-z]{4}_\d+$")
KS = (3, 4, 5, 6, 7, 8)
FACTORS = (1.0, 2.0, 5.0)
PAIRS = (("OG", "HOG17r"), ("OG", "HOG7"), ("community", "HOG17r"), ("community", "HOG7"), ("HOG17r", "tree_group"), ("HOG7", "tree_group"),
         ("locus", "HOG17r"), ("locus", "HOG7"), ("HOG17r", "HOG7"), ("OG", "component"), ("OG", "community"), ("OG", "subset"), ("OG", "tree_group"),
         ("community", "tree_group"), ("component", "tree_group"), ("subset", "tree_group"), ("locus", "OG"), ("locus", "community"), ("locus", "tree_group"), ("component", "community"))
NESTED_BY_DEFINITION = {("HOG17r", "OG"): "a reconstructed 17-species HOG is a part of ONE orthogroup of that run",
                        ("tree_group", "subset"): "a tree group is read from the tree of ONE phylogenetic subset",
                        ("community", "component"): "a community is a part of ONE connected component (same graph, same k)"}


def tree_group_value(c, level=None):
    """level value of a copy at L5: the group id (a residual group carries its kind in the text) or a state text. With `level`
    (label of the focal node of the run), a group of ANOTHER node is not a group of this column (0.2.1, F8): the copy gets a state."""
    if c["hog"] and level and not str(c["hog"]).startswith(level + "."):
        return (f"unresolved: no group at {level} (group of another node: {c['hog']}" + (", residual" if c["hog_kind"] == "residual" else "")
                + (f"; {c['assignment_state']}" if c.get("assignment_state") else "") + ")")
    if c["hog"]:
        return c["hog"] + (" [residual group: may hold more than one ancestral gene]" if c["hog_kind"] == "residual" else
                           " [kind not recorded]" if c["hog_kind"] not in ("hog", "singleton") else "")
    ax = c["tree_axis"]
    if ax == "excluded_interval":
        return "excluded: copy on a masked interval of the assembly"
    if ax == "pending":
        return "not assessed: tree input, no tree delivered for its subset"
    if ax == "tree_ineligible":
        return "not assessed: not a tree input"
    return "unresolved: leaf of a subset tree without a root-stable group" + (f" ({c['assignment_state']})" if c.get("assignment_state") else "")


def og_pairs_default(rows):
    """pairs of orthogroups of ONE phylogenetic subset where one holds copies of one haplotype only and the other of the other haplotype only"""
    by = collections.defaultdict(lambda: collections.Counter())
    sub = collections.defaultdict(set)
    for r in rows:
        if r["count_eligible"] == "yes" and not HL.is_state(r["OG"]):
            by[r["OG"]][r["hap"]] += 1
            if not HL.is_state(r["subset"]):
                sub[r["subset"]].add(r["OG"])
    out = []
    for s, ogs in sorted(sub.items()):
        gar = sorted(o for o in ogs if by[o]["Gar"] and not by[o]["Mac"]); mac = sorted(o for o in ogs if by[o]["Mac"] and not by[o]["Gar"])
        out += [(a, b) for a in gar for b in mac]
    return out


def write_levels(D, fam, run_dir, copies, members, name, H, info, say, scratch, l08_code, og_pairs=None):
    t0 = time.time(); checks = []; S = dict(family=fam, view=VIEW)

    def check(what, expected, observed, ok, note=""):
        checks.append(dict(family=fam, check=what, expected=expected, observed=observed, verdict="PASS" if ok is True else "FAIL" if ok is False else ok, note=note))
    HX = list(H) + ["LEVELS (hogweave 0.2.1): complementary classifications of the same copies, not a nested hierarchy. HOG = hierarchical orthogroup of an ORTHOGROUP RUN at a named node "
                    "(HOG17r = " + HL.LABEL17 + "; HOG7 = original HOG files of the 7-species OrthoFinder run; the two are never merged); it is a level of its own and is never the tree group (column tree_group; "
                    "the tables of hogweave 0.1.x call that tree group 'HOG' as a level name) and never a network community. A value that starts with 'not assessed', 'unresolved', "
                    "'isolated', 'excluded' or 'not in' is a state, not a group. Nothing in this table is evidence of orthology by itself; no gain or loss of a copy is inferred.",
                    "family definition: " + str(D.B2.FAMILIES[fam].get("status", "")) + (" (PROPOSAL, not decided by the author)" if str(D.B2.FAMILIES[fam].get("status", "")).upper() == "PROPOSAL" else "")
                    + "; unit labels " + " + ".join(D.B2.FAMILIES[fam]["unit_labels"])]
    # ---------------------------------------------------------------- focal node
    fn = HL.verify_focal_nodes(); byt = {r["tree"]: r for r in fn}
    write_tsv(name("levels_focal_node_verification"), fn, ["tree", "role", "file", "focal_node", "member_species", "n_member_species", "path_root_to_focal", "all_species_of_the_tree", "same_member_species_as_ASTRAL17"],
              HX + ["this file: the focal node = most recent common ancestor of Clarias gariepinus and Clarias macrocephalus in each species tree, found from the tree (never from the label). "
                    "The same ancestor carries different labels in different trees {definition: node labels are assigned per tree file}."])
    lvl = info.get("level", "")
    check("level of the B4 run = Gar-Mac ancestor of the ASTRAL species tree", byt["ASTRAL17"]["focal_node"], lvl, lvl == byt["ASTRAL17"]["focal_node"])
    check("focal node of the 17-species OrthoFinder tree has the member species of the ASTRAL focal node", byt["ASTRAL17"]["member_species"], byt["STAG17"]["member_species"],
          byt["STAG17"]["same_member_species_as_ASTRAL17"] == "yes", f"labels: ASTRAL {byt['ASTRAL17']['focal_node']}, OrthoFinder 17 species {byt['STAG17']['focal_node']}, OrthoFinder 7 species {byt['STAG7']['focal_node']}")
    S["focal_nodes"] = {r["tree"]: dict(node=r["focal_node"], member_species=r["member_species"], path=r["path_root_to_focal"]) for r in fn}
    # ---------------------------------------------------------------- sequences and network
    say(fam, "levels: sequence rows of the network step")
    seqs, sinfo = SN.family_sequences(D, fam, scratch, l08_code)
    node_of_copy = {s["copy_id"]: s for s in seqs if s.get("copy_id")}
    netdir = D.B2.FAMREG.results_dir(fam, "og_network") if hasattr(D.B2, "FAMREG") else ""
    man = {}; pm = os.path.join(netdir, f"{fam}_network_manifest.json")
    if os.path.exists(pm):
        with open(pm, encoding="utf-8") as f:
            man = json.load(f)
    floors = {int(k): float(v) for k, v in (man.get("NEG_floors") or {}).items()}
    HN = HX + [f"sequence network: nodes = sequence rows of the network step ({len(seqs)} rows, {sum(1 for s in seqs if s['sequence'])} with a protein); similarity = set Jaccard of exact amino-acid k-mers "
               f"(gfcgraph.ognet.kmer_similarity, KWeave aamultik), all pairs; edge at k = J_set_k >= NEG- floor of k read from {pm} (md5 {md5(pm, 8) if os.path.exists(pm) else 'file not found'}): "
               + ", ".join(f"k{k} {floors.get(k, 'not recorded')}" for k in KS) + f"; primary k = {SN.PRIMARY_K}. Orthogroups are annotations of the nodes, not constraints.",
               f"communities: Louvain ({SN.louvain_engine()}), weight J_set_k{SN.PRIMARY_K}, resolution 1.0, seeds {SN.SEEDS[0]}..{SN.SEEDS[-1]}; reported = highest modularity; "
               f"seed-stable = with the majority of its reported community in >= {SN.STABLE_SHARE:.0%} of the seeds. PROPOSAL parameters."]
    net_ok = bool(floors) and all(floors.get(k, 0) > 0 for k in KS)
    comp_of = {}; comm = None; ids = []; sim = None; J4 = None; e4 = []; comp_rows = []; run_rows = []
    if not net_ok:
        check("NEG- floors of the network manifest found for k = 3..8", "floors > 0", str(floors), False, "components and communities NOT ASSESSED for this family: the network manifest holds no floors for it")
    else:
        say(fam, "levels: all-pairs k-mer similarity")
        sim = SN.similarity(D, seqs); ids = list(sim.ids); n = len(ids)
        stored = os.path.join(netdir, f"{fam}_edges_sequences_multik.tsv.gz")
        if os.path.exists(stored):
            import gzip, csv
            with gzip.open(stored, "rt", encoding="utf-8", newline="") as f:
                srows = list(csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t"))
            a, v, bad, ex = SN.check_stored_pairs(sim, srows)
            check("stored retained pairs reproduced by the recomputed all-pairs matrix (J_set, k = 3, 4, 5)", f"{v} values of {a} pairs, 0 differing", f"{bad} differing", bad == 0 and a > 0,
                  "; ".join(ex) + (f"; {len(srows) - a} stored pairs with a node outside the recomputed set" if len(srows) != a else ""))
            sn = {r["seq_id"] for r in read_tsv(os.path.join(netdir, f"{fam}_nodes_sequences.tsv"))[1] if str(r.get("length", "0")).isdigit() and int(r["length"]) > 0}
            check("nodes with a protein sequence = nodes with a length in the stored network table", len(sn), n, sn == set(ids),
                  f"{len(sn - set(ids))} stored node ids without a recomputed sequence; {len(set(ids) - sn)} recomputed ids not in the stored table" + ("" if sn == set(ids) else "; a difference means that the stored network tables were written from another copy catalogue than the one read here {data version: copy catalogue of the stored network vs the catalogue read by the current gfcgraph}: floors and stored pairs then belong to the older node set"))
        for k in KS:
            J = sim.jaccard(k)
            for fac in (FACTORS if k == SN.PRIMARY_K else (1.0,)):
                ed = SN.edges_at(J, floors[k], fac); cs = SN.components(n, ed)
                if fac == 1.0:
                    comp_of[k] = {}
                    for ci, c in enumerate(cs):
                        for i in c:
                            comp_of[k][ids[i]] = (f"K{k}.c{ci + 1:04d}" if len(c) > 1 else SN.ISOLATED, len(c))
                    if k == SN.PRIMARY_K:
                        J4 = J; e4 = ed
                multi = [c for c in cs if len(c) > 1]
                comp_rows.append(dict(family=fam, k=k, NEG_floor=floors[k], threshold_factor=fac, threshold=round(floors[k] * fac, 5), n_nodes=n, n_edges=len(ed), n_components_of_2_or_more=len(multi),
                                      n_isolated_nodes=n - sum(len(c) for c in multi), largest_component=len(cs[0]) if cs else 0, share_of_nodes_in_largest=round(len(cs[0]) / n, 4) if n else 0,
                                      sizes_top10=";".join(str(len(c)) for c in multi[:10])))
            if k != SN.PRIMARY_K:
                del J
        w4 = [float(J4[i, j]) for i, j in e4]
        say(fam, f"levels: communities ({len(e4)} edges at k{SN.PRIMARY_K})")
        comm = SN.community_levels(n, e4, w4)
        for res in SN.RESOLUTIONS:
            cr = comm if res == 1.0 else SN.community_levels(n, e4, w4, seeds=SN.SEEDS[:5], resolution=res)
            if res != 1.0 and comm["label"]:
                nodes = sorted(comm["label"]); ari = SN.adjusted_rand([comm["label"][i] for i in nodes], [cr["label"].get(i, 0) for i in nodes])
            else:
                ari = 1.0
            run_rows.append(dict(family=fam, k=SN.PRIMARY_K, resolution=res, seeds=len(SN.SEEDS) if res == 1.0 else 5, reported_seed=cr["seed"], n_communities=cr["n_communities"], modularity=round(cr["modularity"], 4),
                                 n_communities_min_max_over_seeds=f"{min(x[1] for x in cr['modularity_by_seed'])}-{max(x[1] for x in cr['modularity_by_seed'])}" if cr["modularity_by_seed"] else "",
                                 ARI_vs_reported_min_over_seeds=round(min(cr["ari_vs_reported"]), 4) if cr["ari_vs_reported"] else "", share_of_nodes_seed_stable=round(sum(cr["stable"].values()) / max(1, len(cr["stable"])), 4),
                                 ARI_vs_reported_partition_of_resolution_1=round(ari, 4), role="reported partition" if res == 1.0 else "sensitivity (resolution)"))
        write_tsv(name("levels_network_components_by_k"), comp_rows, list(comp_rows[0]), HN + ["this file: connected components per k and, at the primary k, per multiple of the floor (threshold stability)"])
        write_tsv(name("levels_network_community_runs"), run_rows, list(run_rows[0]), HN + ["this file: the community runs (seeds and resolutions). ARI = adjusted Rand index."])
    ix = sim.ix if sim is not None else {}

    def net_levels(seq_id, has_seq):
        if not net_ok:
            return dict(component="not assessed: no NEG- floor recorded for the network of this family", community="not assessed: no NEG- floor recorded for the network of this family", community_seed_stable="", **{f"component_k{k}": "" for k in KS})
        if not has_seq or seq_id not in ix:
            return dict(component=SN.NO_SEQ, community=SN.NO_SEQ, community_seed_stable="", **{f"component_k{k}": SN.NO_SEQ for k in KS})
        i = ix[seq_id]; d = {f"component_k{k}": comp_of[k][seq_id][0] for k in KS}
        d["component"] = d[f"component_k{SN.PRIMARY_K}"]
        if i in comm["label"]:
            d["community"] = f"K{SN.PRIMARY_K}.m{comm['label'][i]:03d}"; d["community_seed_stable"] = "yes" if comm["stable"][i] else f"no (with its community in {comm['share'][i]:.0%} of the seeds)"
        else:
            d["community"] = SN.ISOLATED; d["community_seed_stable"] = ""
        return d
    # ---------------------------------------------------------------- HOG layers
    say(fam, "levels: HOG layers")
    L17 = HL.Layer17(); L7 = HL.Layer7()
    prot = {}
    for c in copies:
        s = node_of_copy.get(c["copy_id"]); sid = s["seq_id"] if s else ""
        prot[c["copy_id"]] = sid if PANEL_ID.match(sid or "") and (sid in L17.og_of or sid in L17.unassigned or sid in L7.hog.get(L7.focal, {})) else ""
    L17.preload({L17.og_of[p] for p in prot.values() if p and p in L17.og_of})
    f17, f7 = L17.focal, L7.focal
    HH = HX + [f"HOG17r: {HL.SOURCES['HOG17r']}; run folder {HL.OF17}; duplications at support >= {HL.MIN_SUPPORT}. Two sensitivity columns: "
               f"HOG17r_would_split_only_at_support_below_{HL.MIN_SUPPORT} (co-members change when duplications of EVERY support are used) and HOG17r_split_holds_at_support_{HL.SENS_LOW} "
               f"(co-members change already with duplications of support >= {HL.SENS_LOW}). These flags describe the rule, they are not a count of unresolved copies. "
               "Agreement of the rule with OrthoFinder's own HOG files is measured on the 7-species run (table levels_HOG17r_rule_external_check). " + HL.NEST + ". "
               f"focal node {f17} = MRCA of the two focal species in the species tree of that run (member species {';'.join(L17.focal_species)}); deeper nodes on the path: {';'.join(L17.path[:-1])}. "
               "Ids are labels of member sets (deterministic), not ids of an OrthoFinder file.",
               f"HOG7: {HL.SOURCES['HOG7']}; run folder {HL.OF7}; focal node {f7} (member species {';'.join(L7.focal_species)}); deeper nodes: {';'.join(L7.path[:-1])}. "
               "Its orthogroups are those of the 7-species clustering {definition}: a HOG7 can hold members of two orthogroups of the 17-species run.",
               "17-species OrthoFinder N-level HOG files: not found on disk (no Phylogenetic_Hierarchical_Orthogroups folder, no N*.tsv of that run; gene trees not kept by the Galaxy job) {missing output of the orthogroup run}."]
    memb = {m["copy_id"]: m for m in members.get(VIEW, [])}
    rows = []
    for c in copies:
        s = node_of_copy.get(c["copy_id"]); sid = s["seq_id"] if s else ""; p = prot[c["copy_id"]]
        og17, h17, k17, sens, sens2 = L17.assign(p)
        r = dict(family=fam, copy_id=c["copy_id"], hap=c["hap"], chrom=c["chrom"], start=c["start"], end=c["end"], strand=c["strand"], gene_id=c["gene_id"] or "no gene id (copy without a gene model)",
                 description=urllib.parse.unquote(c["description"] or "") or "no description recorded", copy_class=c["copy_class"], membership_state=c["membership_state"],
                 count_eligible="yes" if c["in_universe"] and not c["rejected"] else "no", excluded_interval="yes" if c["excluded"] else "no",
                 network_seq_id=sid or "not a node of the sequence network", panel_protein_id=p or "no protein in the OrthoFinder input", protein_length=len(s["sequence"]) if s and s["sequence"] else 0,
                 OG=c["og"] or (HL.NO_PROTEIN if not p else HL.NO_OG), OG_from_orthogroup_table=og17, OG_revised_PROPOSAL=c["og_revised"] or "no revised group", revised_change=c["revised_change"] or "none recorded",
                 HOG17r=h17, HOG17r_kind=k17 or "state", HOG7=L7.assign(p))
        r[f"HOG17r_would_split_only_at_support_below_{HL.MIN_SUPPORT}"] = ("not assessed" if not sens else "no" if sens == "no" else "yes" if sens2 == "no" else f"no (the split holds at support {HL.SENS_LOW})")
        r[f"HOG17r_split_holds_at_support_{HL.SENS_LOW}"] = sens2 or "not assessed"
        for lv in L17.path[:-1]:
            r[f"HOG17r_{lv}"] = L17.assign(p, lv)[1]
        for lv in L7.path[:-1]:
            r[f"HOG7_{lv}"] = L7.assign(p, lv)
        r["HOG7_orthogroup_of_the_7_species_run"] = L7.og.get(f7, {}).get(p, HL.NO_HOG7 if p else HL.NO_PROTEIN)
        r.update(net_levels(sid, bool(s and s["sequence"])) if s else dict(component=SN.NOT_NODE, community=SN.NOT_NODE, community_seed_stable="", **{f"component_k{k}": SN.NOT_NODE for k in KS}))
        r["subset"] = c["subset_id"] or "not in a phylogenetic subset (network only or not a tree input)"
        r["tree_state"] = c["tree_state"]; r["tree_group"] = tree_group_value(c, lvl); r["tree_group_kind"] = (c["hog_kind"] or "no group") if not HL.is_state(r["tree_group"]) else "no group"; r["tree_group_level"] = c["level"] or (lvl if not HL.is_state(r["tree_group"]) else "none")
        r["tree_group_any_node"] = c["hog"] or "no group"; r["tree_group_any_node_kind"] = c["hog_kind"] or "no group"
        r["tree_group_parent_N0"] = c["hog_parent"] or "no group at N0"; r["tree_group_stability"] = c["hog_stability"] or "no group"
        r["assignment_state"] = c["assignment_state"] or "not recorded"
        m = memb.get(c["copy_id"])
        r["locus"] = m["locus"] if m else "not in a locus of this view (copy outside the count-eligible universe of the view)"
        r["locus_kind"] = m["locus_kind"] if m else "no locus"; r["locus_n_members"] = m["locus_n_members"] if m else 0; r["locus_component"] = (m["component"] or "no component") if m else "no locus"
        r["imported_hog_7sp_N2_of_the_B4_table"] = ""; r["imported_group_DB17_N8_of_the_B4_table"] = ""
        rows.append(r)
    # imported columns of the B4 table (two routes to the same files): partitions compared, ids are not
    b4 = {r["copy_id"]: r for r in read_tsv(os.path.join(run_dir, f"B4_end_to_end_{fam}.tsv"))[1]}
    for r in rows:
        r["imported_hog_7sp_N2_of_the_B4_table"] = b4[r["copy_id"]].get("hog_7sp_N2", "") or "none"; r["imported_group_DB17_N8_of_the_B4_table"] = b4[r["copy_id"]].get("group_DB17_N8", "") or "none"
    both = [r for r in rows if r["imported_hog_7sp_N2_of_the_B4_table"] != "none" and not HL.is_state(r["HOG7"])]
    diff = [r["copy_id"] for r in both if r["imported_hog_7sp_N2_of_the_B4_table"] != r["HOG7"]]
    check(f"HOG7 at {f7} read here = column hog_7sp_N2 imported by the tree lane (copies with both)", f"{len(both)} copies, 0 differing", f"{len(diff)} differing", not diff, ";".join(diff[:5]))
    only = [r["copy_id"] for r in rows if (r["imported_hog_7sp_N2_of_the_B4_table"] != "none") != (not HL.is_state(r["HOG7"]))]
    check("HOG7: copies with a value in one route only", 0, len(only), "INFO" if only else True, ";".join(only[:5]) + ("; the imported column is filled only for copies with a record of the earlier candidate table of the repertoire step, the value read here comes from the HOG file itself {definition}" if only else ""))
    both = [r for r in rows if r["imported_group_DB17_N8_of_the_B4_table"] != "none" and not HL.is_state(r["HOG17r"])]
    pa = HL.partition_of({r["copy_id"]: r["imported_group_DB17_N8_of_the_B4_table"] for r in both}); pb = HL.partition_of({r["copy_id"]: r["HOG17r"] for r in both})
    diff = [c for c in pa if pa[c] != pb[c]]
    check(f"HOG17r at {f17} (reconstructed here) = the same partition as the imported column group_DB17_N8 (copies with both; ids not compared)", f"{len(both)} copies, 0 in another member set",
          f"{len(diff)} in another member set", ("INFO (reproduces the earlier script)" if not diff else False) if both else "INFO", ";".join(sorted(diff)[:5]) + ("" if both else "no copy carries both values")
          + " | the imported column was built by the same rule from the same Duplications.tsv: this row shows that the code reproduces the earlier script, NOT that the rule matches OrthoFinder (see the external known-answer rows)")
    diff = [r["copy_id"] for r in rows if not HL.is_state(r["OG"]) and not HL.is_state(r["OG_from_orthogroup_table"]) and r["OG"] != r["OG_from_orthogroup_table"]]
    check("orthogroup of the B4 table = orthogroup read from the orthogroup table of the 17-species run (copies with both)", 0, len(diff), not diff, ";".join(diff[:5]))
    cols = list(rows[0])
    write_tsv(name("levels_per_copy"), rows, cols, HH + HN[len(HX):] + [
        "this file: LOOKUP TABLE, one row per catalogue copy of the run (count_eligible = in the universe and membership supported or candidate): copy id <-> gene id <-> coordinates "
        f"(1-based closed, fClaHyb v1.0.2) <-> every level. locus = R4 locus of the view {VIEW}. Copies that are several placements of one gene model share the protein and therefore the protein-based levels."])
    # ---------------------------------------------------------------- network node table
    if net_ok:
        nrows = []
        for s in seqs:
            d = net_levels(s["seq_id"], bool(s["sequence"]))
            nrows.append(dict(family=fam, seq_id=s["seq_id"], copy_id=s.get("copy_id") or "panel protein (not a catalogue copy)", species=s["species"], catalogue="yes" if s["catalogue"] else "no",
                              orthogroup=s["orthogroup"] or "no orthogroup", membership_state=s.get("membership_state") or "panel protein", length=len(s["sequence"] or ""),
                              component=d["component"], component_size=comp_of[SN.PRIMARY_K].get(s["seq_id"], ("", 0))[1], community=d["community"], community_seed_stable=d["community_seed_stable"] or "not applicable",
                              **{f"component_k{k}": d[f"component_k{k}"] for k in KS}))
        write_tsv(name("levels_network_nodes"), nrows, list(nrows[0]), HN + ["this file: one row per node of the sequence network (catalogue copies and panel proteins of all species)"])
    # ---------------------------------------------------------------- crosswalks
    elig = [r for r in rows if r["count_eligible"] == "yes"]; long_rows = []; sum_rows = []
    for a, b in PAIRS:
        cw = HL.crosswalk(elig, a, b)
        for x in cw:
            long_rows.append(dict(family=fam, level_a=a, level_b=b, value_a=x[a], value_b=x[b], value_a_is_a_state="yes" if HL.is_state(x[a]) else "no", value_b_is_a_state="yes" if HL.is_state(x[b]) else "no",
                                  n_copies_Gar=x["n_copies_Gar"], n_copies_Mac=x["n_copies_Mac"], n_copies=x["n_copies"], copy_ids=x["copy_ids"]))
        na, xa, _ = HL.nesting(elig, a, b); nb, xb, _ = HL.nesting(elig, b, a)
        sa = sum(1 for r in elig if HL.is_state(r[a])); sb = sum(1 for r in elig if HL.is_state(r[b])); sab = sum(1 for r in elig if not HL.is_state(r[a]) and not HL.is_state(r[b]))
        sta = collections.Counter(r[a] for r in elig if HL.is_state(r[a])); stb = collections.Counter(r[b] for r in elig if HL.is_state(r[b]))
        sum_rows.append(dict(family=fam, level_a=a, level_b=b, n_copies_count_eligible=len(elig), n_copies_with_a_group_at_both_levels=sab, n_copies_in_a_state_at_level_a=sa, n_copies_in_a_state_at_level_b=sb,
                             n_groups_a=na, n_groups_a_in_more_than_one_value_of_b=xa, n_groups_b=nb, n_groups_b_in_more_than_one_value_of_a=xb,
                             nested_by_definition=NESTED_BY_DEFINITION.get((a, b)) or NESTED_BY_DEFINITION.get((b, a)) or "no",
                             states_at_level_a="; ".join(f"{k}: {v}" for k, v in sta.most_common()) or "none", states_at_level_b="; ".join(f"{k}: {v}" for k, v in stb.most_common()) or "none"))
    write_tsv(name("levels_crosswalk_long"), long_rows, list(long_rows[0]), HH + ["this file: crosswalks between pairs of levels over the count-eligible copies (one row per pair of values; states are rows of their own, "
                                                                                 "flagged value_*_is_a_state). 'in more than one value' counts group ids only; when it counts the values of the other level, the states of that level are included."])
    write_tsv(name("levels_crosswalk_summary"), sum_rows, list(sum_rows[0]), HH + ["this file: one row per pair of levels: how many groups of one level fall in more than one value of the other (one-to-one resolution is not forced)."])
    for (inner, outer), why in NESTED_BY_DEFINITION.items():
        n_, x_, ex = HL.nesting(elig, inner, outer)
        check(f"nesting by definition: every {inner} in one {outer}", f"{n_} groups, 0 in more than one", f"{x_} in more than one", x_ == 0, why + ("; e.g. " + ";".join(ex) if ex else ""))
    # ---------------------------------------------------------------- orthogroup pair tests
    pairs = list(og_pairs) if og_pairs else og_pairs_default(rows); trows = []
    S["orthogroup_pairs_tested"] = [f"{a}:{b}" for a, b in pairs]; S["orthogroup_pair_rule"] = "given on the command line" if og_pairs else "default: one Gar-only and one Mac-only orthogroup (count-eligible copies) in the same phylogenetic subset"

    def T(a, b, test, value, k="", detail=""):
        trows.append(dict(family=fam, orthogroup_a=a, orthogroup_b=b, test=test, k=k, value=value, detail=detail))
    for a, b in pairs:
        ca = [r for r in elig if r["OG"] == a]; cb = [r for r in elig if r["OG"] == b]
        T(a, b, "count-eligible copies (Gar / Mac)", f"{a}: {sum(r['hap'] == 'Gar' for r in ca)} / {sum(r['hap'] == 'Mac' for r in ca)}; {b}: {sum(r['hap'] == 'Gar' for r in cb)} / {sum(r['hap'] == 'Mac' for r in cb)}")
        if net_ok:
            na_ = [s["seq_id"] for s in seqs if s["orthogroup"] == a and s["seq_id"] in ix]; nb_ = [s["seq_id"] for s in seqs if s["orthogroup"] == b and s["seq_id"] in ix]
            ia = [ix[x] for x in na_]; ib = [ix[x] for x in nb_]; sa_, sb_ = set(ia), set(ib)
            T(a, b, "network nodes with a protein (all species)", f"{len(ia)} / {len(ib)}")
            import numpy as np
            for k in KS:
                J = J4 if k == SN.PRIMARY_K else sim.jaccard(k); f = floors[k]
                sub = J[np.ix_(ia, ib)] if ia and ib else np.zeros((0, 0)); hit = sub >= f
                T(a, b, "direct pairs above the floor (of all a x b pairs)", f"{int(hit.sum())} of {hit.size}", k, f"share {hit.mean():.4f}; members of a with such a pair {int(hit.any(axis=1).sum())} of {len(ia)}; of b {int(hit.any(axis=0).sum())} of {len(ib)}" if hit.size else "")
                ca_ = collections.Counter(comp_of[k][x][0] for x in na_); cb_ = collections.Counter(comp_of[k][x][0] for x in nb_)
                shared = [c for c in ca_ if c in cb_ and c != SN.ISOLATED]
                T(a, b, "connected components that hold members of both", len(shared), k,
                  "; ".join(f"{c}: {ca_[c]} of a, {cb_[c]} of b" for c in shared) + f" | members of a in such a component {sum(ca_[c] for c in shared)} of {len(ia)}; of b {sum(cb_[c] for c in shared)} of {len(ib)}")
                # without the direct a-b pairs: still in one component through other nodes?
                ed = [(i, j) for i, j in (e4 if k == SN.PRIMARY_K else SN.edges_at(J, f)) if not ((i in sa_ and j in sb_) or (i in sb_ and j in sa_))]
                cs = SN.components(len(ids), ed); cid = {}
                for ci, c in enumerate(cs):
                    for i in c:
                        cid[i] = ci
                sh = {cid[i] for i in ia} & {cid[i] for i in ib}
                T(a, b, "connected through other nodes when every direct a-b pair is removed", "yes" if sh else "no", k, f"{len(sh)} component(s) hold members of both after the removal")
                # only a and b nodes: connected by their own pairs?
                loc = {x: i for i, x in enumerate(ia + ib)}
                ed2 = [(loc[i], loc[j]) for i, j in (e4 if k == SN.PRIMARY_K else SN.edges_at(J, f)) if i in loc and j in loc]
                cs2 = SN.components(len(loc), ed2); mixed = [c for c in cs2 if any(i < len(ia) for i in c) and any(i >= len(ia) for i in c)]
                T(a, b, "components of the graph restricted to the members of a and b that hold members of both", len(mixed), k, "sizes " + ";".join(str(len(c)) for c in mixed) if mixed else "")
                if k == SN.PRIMARY_K:
                    adj = collections.defaultdict(set)
                    for i, j in e4:
                        adj[i].add(j); adj[j].add(i)
                    br = [i for i in range(len(ids)) if i not in sa_ and i not in sb_ and adj[i] & sa_ and adj[i] & sb_]
                    spc = collections.Counter(next(s["species"] for s in seqs if s["seq_id"] == ids[i]) for i in br); ogc = collections.Counter(next(s["orthogroup"] or "no orthogroup" for s in seqs if s["seq_id"] == ids[i]) for i in br)
                    T(a, b, "nodes outside a and b with a pair above the floor to members of both (bridging nodes)", len(br), k,
                      "by species: " + "; ".join(f"{s_}: {n_}" for s_, n_ in spc.most_common()) + " | by orthogroup: " + "; ".join(f"{s_}: {n_}" for s_, n_ in ogc.most_common(8)))
                    for fac in FACTORS[1:]:
                        cs3 = SN.components(len(ids), SN.edges_at(J4, f, fac)); cid3 = {}
                        for ci, c in enumerate(cs3):
                            for i in c:
                                cid3[i] = ci
                        T(a, b, f"components that hold members of both at {fac:g} x the floor", len({cid3[i] for i in ia} & {cid3[i] for i in ib}), k, f"threshold {f * fac:.4f}")
                    # similarity within and across
                    def off(ii, jj, same):
                        m = J4[np.ix_(ii, jj)]
                        return m[np.triu_indices(len(ii), 1)] if same else m.ravel()
                    for lab, v in (("within a", off(ia, ia, True)), ("within b", off(ib, ib, True)), ("a x b", off(ia, ib, False))):
                        if len(v):
                            T(a, b, f"J_set of all pairs, {lab}: median (5th-95th percentile)", f"{float(np.median(v)):.4f} ({float(np.percentile(v, 5)):.4f}-{float(np.percentile(v, 95)):.4f})", k, f"{len(v)} pairs; floor {f}")
                    # catalogue copies: best partner in the own orthogroup against best partner in the other orthogroup
                    for x, own, oth, lo in ((a, ia, ib, ca), (b, ib, ia, cb)):
                        cc = [ix[node_of_copy[r["copy_id"]]["seq_id"]] for r in lo if r["copy_id"] in node_of_copy and node_of_copy[r["copy_id"]]["seq_id"] in ix]
                        if not cc or not oth:
                            continue
                        bo = []; bx = []
                        for i in cc:
                            o2 = [j for j in own if j != i]; bo.append(float(J4[i, o2].max()) if o2 else 0.0); bx.append(float(J4[i, oth].max()))
                        closer = sum(1 for u, v in zip(bo, bx) if v >= u)
                        T(x, b if x == a else a, "count-eligible copies with a protein: best J_set in the other orthogroup >= best J_set in the own orthogroup", f"{closer} of {len(cc)}", k,
                          f"median best own {statistics.median(bo):.4f}; median best other {statistics.median(bx):.4f}; copies with best other above the floor {sum(v >= f for v in bx)} of {len(cc)}")
            cma = collections.Counter(r["community"] for r in ca); cmb = collections.Counter(r["community"] for r in cb)
            shc = [c for c in cma if c in cmb and not HL.is_state(c)]
            T(a, b, "communities that hold count-eligible copies of both", len(shc), SN.PRIMARY_K, "; ".join(f"{c}: {cma[c]} of a, {cmb[c]} of b" for c in shc) + " | a: " + "; ".join(f"{c}: {n_}" for c, n_ in cma.most_common()) + " | b: " + "; ".join(f"{c}: {n_}" for c, n_ in cmb.most_common()))
        for col, lab in (("HOG17r", f"HOG17r at {f17}"), ("HOG7", f"HOG7 at {f7}"), ("subset", "phylogenetic subsets"), ("tree_group", f"tree groups at {lvl}")) + tuple((f"HOG7_{lv}", f"HOG7 at {lv} (deeper node)") for lv in L7.path[:-1]):
            xa = collections.Counter(r[col] for r in ca); xb = collections.Counter(r[col] for r in cb); sh = [v for v in xa if v in xb and not HL.is_state(v)]
            note = " | by definition 0: a reconstructed 17-species HOG is a part of one orthogroup of that run {definition}" if col == "HOG17r" else ""
            if col.startswith("HOG7"):
                o7a = sorted({r["HOG7_orthogroup_of_the_7_species_run"] for r in ca if not HL.is_state(r["HOG7_orthogroup_of_the_7_species_run"])}); o7b = sorted({r["HOG7_orthogroup_of_the_7_species_run"] for r in cb if not HL.is_state(r["HOG7_orthogroup_of_the_7_species_run"])})
                note = f" | orthogroups of the 7-species run: a in {';'.join(o7a) or 'none'}, b in {';'.join(o7b) or 'none'}" + ("; no orthogroup of that run holds both, so 0 by definition: a HOG is a part of one orthogroup of its run {definition}" if not set(o7a) & set(o7b) else "")
            T(a, b, f"{lab} that hold count-eligible copies of both", len(sh), "", "; ".join(f"{v}: {xa[v]} of a, {xb[v]} of b" for v in sh) + f" | values of a: {len([v for v in xa if not HL.is_state(v)])} groups, {sum(n_ for v, n_ in xa.items() if HL.is_state(v))} copies in a state; "
              f"values of b: {len([v for v in xb if not HL.is_state(v)])} groups, {sum(n_ for v, n_ in xb.items() if HL.is_state(v))} copies in a state" + note)
        for og_ in (a, b):
            sc = L17.species_composition(og_); foc = set(L17.focal_species)
            T(og_, b if og_ == a else a, "species composition of the orthogroup in the 17-species run (genes per species)", sum(sc.values()), "",
              "; ".join(f"{sp_}: {n_}" for sp_, n_ in sorted(sc.items(), key=lambda x: (-x[1], x[0]))) + " | species of the focal clade with genes: " + (";".join(sorted(s_ for s_ in sc if s_ in foc)) or "none")
              + " | species of the focal clade without a gene: " + (";".join(sorted(foc - set(sc))) or "none"))
        T(a, b, "can a HOG layer test whether the two orthogroups hold one lineage", "no", "", HL.NEST)
        mv = sum(1 for r in elig if {r["OG"], r["OG_revised_PROPOSAL"]} == {a, b})
        T(a, b, "copies whose revised group (PROPOSAL layer of the network step) is the other orthogroup of the pair", mv, "", "the revised layer is a proposal and changes no orthogroup")
    if trows:
        write_tsv(name("levels_orthogroup_pair_tests"), trows, list(trows[0]), HH + HN[len(HX):] + [
            "this file: do two orthogroups share network components, direct pairs, communities, HOGs, subsets and tree groups? One row per test (and k). "
            f"Pairs tested: {S['orthogroup_pair_rule']}. A shared component or community is a statement about sequence similarity; it is not evidence of orthology."])
    # ---------------------------------------------------------------- counts, unresolved share, checks
    def share(col):
        st = collections.Counter(r[col] if HL.is_state(r[col]) else "group" for r in elig)
        return dict(n=len(elig), in_a_group=st.get("group", 0), states={k: v for k, v in st.items() if k != "group"})
    S["count_eligible_copies"] = {h: sum(1 for r in elig if r["hap"] == h) for h in ("Gar", "Mac")}
    S["levels"] = {c: share(c) for c in ("OG", "HOG17r", "HOG7", "component", "community", "subset", "tree_group", "locus")}
    S["n_groups"] = {c: len({r[c] for r in elig if not HL.is_state(r[c])}) for c in ("OG", "HOG17r", "HOG7", "component", "community", "subset", "tree_group", "locus")}
    S["HOG17r_copies_would_split_only_at_support_below_0.5"] = sum(1 for r in elig if r[f"HOG17r_would_split_only_at_support_below_{HL.MIN_SUPPORT}"] == "yes")
    S["HOG17r_copies_split_holds_at_support_0.2"] = sum(1 for r in elig if r[f"HOG17r_split_holds_at_support_{HL.SENS_LOW}"] == "yes")
    S["HOG17r_sensitivity_note"] = "flags of the reconstruction rule; not counted as unresolved copies"
    # orthogroup species composition (F3) and the external known-answer check of the reconstruction rule (F1)
    ogs_e = sorted({r["OG"] for r in elig if not HL.is_state(r["OG"])}); foc = set(L17.focal_species); crow = []
    allsp = sorted(L17.tree[2][L17.tree[0]])
    for og_ in ogs_e:
        sc = L17.species_composition(og_); ce = [r for r in elig if r["OG"] == og_]
        crow.append(dict(family=fam, orthogroup=og_, n_count_eligible_Gar=sum(r["hap"] == "Gar" for r in ce), n_count_eligible_Mac=sum(r["hap"] == "Mac" for r in ce), n_genes_all_species=sum(sc.values()), n_species=len(sc),
                         focal_clade_species_with_genes=";".join(sorted(s_ for s_ in sc if s_ in foc)) or "none", focal_clade_species_without_a_gene=";".join(sorted(foc - set(sc))) or "none",
                         composition_class=("Gar only" if set(sc) == {"Clarias_gariepinus"} else "Mac only" if set(sc) == {"Clarias_macrocephalus"} else "Gar and Mac only" if set(sc) == {"Clarias_gariepinus", "Clarias_macrocephalus"} else
                                            "one focal species + species outside the focal clade" if len(set(sc) & foc) == 1 else "several species of the focal clade"),
                         **{sp_: sc.get(sp_, 0) for sp_ in allsp}))
    if crow:
        write_tsv(name("levels_orthogroup_species_composition"), crow, list(crow[0]), HH + ["this file: species composition of every orthogroup (17-species run) that holds count-eligible copies. An orthogroup that holds genes of ONE species of the "
                                                                                            "focal clade only is a clustering outcome of the orthogroup run; it is not a phylogenetic placement, and its separation from another such orthogroup is not a tested split of a lineage."])
        S["orthogroup_composition_classes"] = dict(collections.Counter(r_["composition_class"] for r_ in crow))
    fam7 = {r["HOG7_orthogroup_of_the_7_species_run"] for r in rows if not HL.is_state(r["HOG7_orthogroup_of_the_7_species_run"])}
    try:
        ext = HL.external_rule_check(subset_ogs=fam7)
        for x in ext:
            x["family"] = fam
        write_tsv(name("levels_HOG17r_rule_external_check"), ext, ["family"] + [k_ for k_ in ext[0] if k_ != "family"], HH + [
            "this file: EXTERNAL KNOWN ANSWER for the rule behind HOG17r. The rule is applied to Duplications.tsv of the 7-species run and compared with the HOG file OrthoFinder wrote for the same node "
            "(genes of the two focal species; a gene differs when its set of co-members differs). The rule approximates OrthoFinder HOGs; it does not reproduce them. "
            "The same rule on the 17-species run cannot be compared with an OrthoFinder file: that run delivered no HOG files."])
        for x in ext:
            if x["min_support"] == HL.MIN_SUPPORT:
                check(f"external known answer: reconstruction rule on the 7-species run vs OrthoFinder hogs/{x['node']}.tsv ({x['scope']}; support >= {x['min_support']})", "0 genes in another member set (if the rule reproduced OrthoFinder)",
                      f"{x['n_genes_in_another_member_set']} of {x['n_genes']} genes ({x['n_genes_in_another_member_set'] / x['n_genes']:.1%}); {x['n_orthogroups'] - x['n_orthogroups_same_partition']} of {x['n_orthogroups']} orthogroups differ", "INFO",
                      "the rule is an approximation: state this share with every use of HOG17r")
        S["HOG17r_rule_external_check"] = ext
    except Exception as e:  # the levels tables do not depend on it
        check("external known answer: reconstruction rule on the 7-species run", "table written", f"NOT PRODUCED: {type(e).__name__}: {e}", False)
    S["community_not_seed_stable_copies"] = sum(1 for r in elig if str(r["community_seed_stable"]).startswith("no"))
    S["tree_group_kinds"] = dict(collections.Counter(r["tree_group_kind"] for r in elig))
    S["network"] = dict(nodes_with_protein=len(ids), floors=floors, components=comp_rows, community_runs=run_rows) if net_ok else "not assessed"
    S["checks"] = checks; S["seconds"] = round(time.time() - t0, 1)
    write_tsv(name("levels_checks"), checks, ["family", "check", "expected", "observed", "verdict", "note"], HX + ["this file: checks of the levels step (two routes to the same data, nesting by definition, focal node)"])
    with open(name("levels_summary", "json"), "w", encoding="utf-8") as f:
        json.dump(S, f, indent=1, default=str)
    return S

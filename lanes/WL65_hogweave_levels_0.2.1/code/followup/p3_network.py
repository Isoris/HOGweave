"""Phase 3 of the NLR follow-up (2026-12-07): network stability and direct measures. No community partition is chosen.
    python -B -X utf8 p3_network.py <levels_per_copy_NLR table (0.2.1)> <P1 folder> <out folder> [steps: controls,direct,threshold,coassign,align  default all]

Steps (each saves its tables when it ends):
  controls   pass rate of the edge rule (J_set_k >= NEG- floor x factor) by pair class: NEG- (family node x unrelated protein of the
             NEG- draw; node with NLR domains x scanned node without any), POS+ (supported Gar-Mac sister pairs; pairs inside one
             root-stable tree group), and the family as a whole. Components are never used as evidence.
  direct     MAIN NETWORK EVIDENCE: J_set distributions of direct pairs within and between the two orthogroups, with the same-species
             comparison, and best-hit counts.
  threshold  at which J the two orthogroups stop sharing a component, and whether each breaks up internally first (bridging test).
  coassign   community co-assignment over k = 3..8 x threshold factor 1, 2, 5 x resolution 0.5, 1, 2, 4 x seeds 1..5 (360 Louvain runs,
             igraph): share of settings in which two copies fall in one community. Includes the co-membership of the two orthogroups
             per resolution and the seed stability per setting (the 0.2.0 seed-stability numbers are recomputed here).
  align      direct pairwise protein alignment (parasail Smith-Waterman, BLOSUM62, gap 11 / 1) of the LG12 records: identity,
             coverage in both directions, nearest neighbour in the own and in the other haplotype, reciprocal nearest neighbours.
             Independent of the k-mer network."""
import collections, csv, json, os, random, statistics, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE)); sys.dont_write_bytecode = True
import numpy as np
import p1_tree_evidence as P1
from hogweave import graphlayer as GL, seqnet as SN
PAIR = ("OG0000412", "OG0000177")
KS = (3, 4, 5, 6, 7, 8); FACTORS = (1.0, 2.0, 5.0); RES = (0.5, 1.0, 2.0, 4.0); SEEDS = (1, 2, 3, 4, 5)
NLR_ACC = {"PF05729", "PF14484", "PF17776", "PF17779", "PF13516", "PF02758", "PF00619"}
say = lambda *a: print(time.strftime("%H:%M:%S"), *a, flush=True)


def q(v, p):
    return float(np.percentile(v, p)) if len(v) else float("nan")


def main():
    levp, p1dir, out = sys.argv[1], sys.argv[2], sys.argv[3]; steps = set((sys.argv[4] if len(sys.argv) > 4 else "controls,direct,threshold,coassign,align").split(","))
    os.makedirs(out, exist_ok=True)
    lev = P1.rd(levp); row = {r["copy_id"] for r in P1.rd(P1.ROW)}
    D = GL.deps(); fam = "NLR"
    import b5_og_network_subsets as B5
    fix = os.path.join(GL.L08_CODE, "fixtures", D.B2.FAMILIES[fam]["fix"])
    res = B5.load_family(fam, fix, os.path.join(P1.LANE, "work", "levels_scratch", "b2_scratch_" + fam)); seqs, neg = res[1], res[2]
    man = json.load(open(os.path.join(D.B2.FAMREG.results_dir(fam, "og_network"), f"{fam}_network_manifest.json"), encoding="utf-8"))
    floors = {int(k): float(v) for k, v in man["NEG_floors"].items()}
    real = {s["seq_id"]: s for s in seqs if s["sequence"]}
    say("sequences", len(real), "NEG-", len(neg))
    if D.B2.L07 not in sys.path:
        sys.path.insert(0, D.B2.L07)
    import aamultik
    from gfcgraph import ognet as O
    sim = O.kmer_similarity({k: v["sequence"] for k, v in real.items()}, neg, aamultik=aamultik); ids = list(sim.ids); ix = sim.ix
    R = np.array([i for i, s in enumerate(ids) if s not in sim.neg]); NG = np.array([i for i, s in enumerate(ids) if s in sim.neg])
    rid = [ids[i] for i in R]; rix = {s: n for n, s in enumerate(rid)}; nR = len(R)
    og = [real[s]["orthogroup"] or "" for s in rid]; sp = [real[s]["species"] for s in rid]
    A = np.array([n for n in range(nR) if og[n] == PAIR[0]]); B = np.array([n for n in range(nR) if og[n] == PAIR[1]])
    Bmac = np.array([n for n in B if sp[n] == "Clarias_macrocephalus"]); Agar = np.array([n for n in A if sp[n] == "Clarias_gariepinus"])
    copy_node = {}
    for r in lev:
        if r["network_seq_id"] in rix and r["count_eligible"] == "yes":
            copy_node[r["copy_id"]] = rix[r["network_seq_id"]]
    levof = {r["copy_id"]: r for r in lev}
    HEAD = ["levels table: " + levp, f"similarity: set Jaccard of exact amino-acid k-mers (gfcgraph.ognet.kmer_similarity, KWeave aamultik); {nR} family nodes with a protein, {len(NG)} NEG- proteins ({man['inputs']['NEG'][:200]})",
            "NEG- floor per k (network manifest): " + ", ".join(f"k{k} {floors[k]}" for k in KS) + ". The floor is the 99th percentile, over the family nodes, of the HIGHEST J_set of a node to any NEG- protein.",
            "family definition NLR (GFC012 + GFC015) is an open author PROPOSAL. Sequence similarity is not evidence of orthology; components and communities are never used as a classification here."]
    Jk = {}

    def J(k):
        if k not in Jk:
            Jk[k] = sim.jaccard(k).astype(np.float32)
        return Jk[k]
    iu = np.triu_indices(nR, 1)
    # ------------------------------------------------------------------ controls
    if "controls" in steps:
        dom = collections.defaultdict(set)
        for r in P1.rd(P1.DOM):
            if r["analysis"] == "Pfam":
                dom[r["panel_protein_id"]].add(r["accession"])
        FX = os.path.dirname(P1.DOM); tr_of = {r["panel_protein_id"]: (r["hap"], r["default_id"].replace("rna-", "")) for r in P1.rd(os.path.join(FX, "protein_ids.cut.tsv"))}
        scanned = {(r["hap"], r["transcript"]) for r in P1.rd(os.path.join(FX, "domains_scanned_proteins.cut.tsv"))}
        nlrdom = np.array([n for n, s in enumerate(rid) if dom.get(s, set()) & NLR_ACC], int); nodom = np.array([n for n, s in enumerate(rid) if tr_of.get(s) in scanned and not (dom.get(s, set()) & NLR_ACC)], int)
        pairs = P1.rd(os.path.join(p1dir, "P1_supported_sister_pairs_2026-12-07.tsv"))
        sis = [(copy_node[r["Gar_copies"].split(";")[0]], copy_node[r["Mac_copies"].split(";")[0]]) for r in pairs if r["supported"] == "yes" and r["Gar_copies"].split(";")[0] in copy_node and r["Mac_copies"].split(";")[0] in copy_node]
        grp = collections.defaultdict(set)
        for r in lev:
            if r["copy_id"] in copy_node and r["tree_group_kind"] in ("hog",) and r["tree_group"].startswith("N12."):
                grp[r["tree_group"]].add(copy_node[r["copy_id"]])
        ing = sorted({(min(a, b), max(a, b)) for g in grp.values() for a in g for b in g if a != b})
        crow = []
        for k in KS:
            Jf = sim.jaccard(k); Jr = Jf[np.ix_(R, R)]
            classes = [("family: all pairs of family nodes", Jr[iu]),
                       ("NEG-: family node x NEG- protein (no shared Pfam accession with any node)", Jf[np.ix_(R, NG)].ravel()),
                       ("NEG-: NEG- protein x NEG- protein", Jf[np.ix_(NG, NG)][np.triu_indices(len(NG), 1)]),
                       (f"NEG- (inside the family): node with NLR-class Pfam rows x scanned Gar / Mac node without any ({len(nlrdom)} x {len(nodom)} nodes)", Jr[np.ix_(nlrdom, nodom)].ravel() if len(nodom) and len(nlrdom) else np.zeros(0)),
                       (f"POS+: supported Gar-Mac sister pairs of the trees ({len(sis)} pairs)", np.array([Jr[a, b] for a, b in sis])),
                       (f"POS+: pairs of copies inside one root-stable tree group at N12 ({len(ing)} pairs)", np.array([Jr[a, b] for a, b in ing])),
                       ("pair of orthogroups: OG0000412 x OG0000177 (all species)", Jr[np.ix_(A, B)].ravel())]
            for name, v in classes:
                for fac in (FACTORS if k == 4 else (1.0,)):
                    t = floors[k] * fac
                    crow.append(dict(k=k, threshold_factor=fac, threshold=round(t, 5), pair_class=name, n_pairs=len(v), n_pairs_above=int((v >= t).sum()), share_above=round(float((v >= t).mean()), 5) if len(v) else "no pair",
                                     J_median=round(q(v, 50), 5) if len(v) else "", J_p05=round(q(v, 5), 5) if len(v) else "", J_p95=round(q(v, 95), 5) if len(v) else "", J_max=round(float(v.max()), 5) if len(v) else ""))
            del Jf, Jr
        P1.wr(os.path.join(out, "P3_edge_rule_controls_2026-12-07.tsv"), crow, HEAD + [
            "pass rate of the edge rule by pair class. The NEG- classes estimate how often unrelated proteins pass; the POS+ classes how often pairs with independent tree support pass. "
            "The 'inside the family' NEG- class depends on the PROPOSAL family definition (non-NLR members of the proposal) and on the domain table (scanned Gar / Mac proteins only)."])
        for r in crow:
            if r["k"] == 4:
                say("controls k4 x", r["threshold_factor"], "|", r["pair_class"][:70], "|", r["n_pairs_above"], "of", r["n_pairs"], r["share_above"], "| median", r["J_median"])
    # ------------------------------------------------------------------ direct pairs
    if "direct" in steps:
        J4 = J(4)[np.ix_(R, R)]; drow = []
        gar = lambda idx: np.array([n for n in idx if sp[n] == "Clarias_gariepinus"], int); mac = lambda idx: np.array([n for n in idx if sp[n] == "Clarias_macrocephalus"], int)

        def within(idx):
            return J4[np.ix_(idx, idx)][np.triu_indices(len(idx), 1)] if len(idx) > 1 else np.zeros(0)
        Bother = np.array([n for n in B if sp[n] != "Clarias_macrocephalus"], int)
        sets = [("within OG0000412 (Gar only; the orthogroup holds no other species)", within(A)), ("within OG0000177, Mac copies only (same-species comparison)", within(Bmac)),
                ("OG0000412 Gar x OG0000177 Mac (between species, between orthogroups)", J4[np.ix_(A, Bmac)].ravel()), ("within OG0000177, all species (37 Mac + 40 of other species)", within(B)),
                ("OG0000177 Mac x OG0000177 other species (between species, within the orthogroup)", J4[np.ix_(Bmac, Bother)].ravel()), ("OG0000412 Gar x OG0000177 other species", J4[np.ix_(A, Bother)].ravel()),
                ("OG0000412 x OG0000177, all species", J4[np.ix_(A, B)].ravel())]
        for name, v in sets:
            drow.append(dict(k=4, pair_set=name, n_pairs=len(v), J_median=round(q(v, 50), 4), J_p05=round(q(v, 5), 4), J_p25=round(q(v, 25), 4), J_p75=round(q(v, 75), 4), J_p95=round(q(v, 95), 4), J_min=round(float(v.min()), 4) if len(v) else "",
                             n_pairs_at_or_above_5x_floor=int((v >= 5 * floors[4]).sum()), n_pairs_at_or_above_10x_floor=int((v >= 10 * floors[4]).sum())))
        P1.wr(os.path.join(out, "P3_direct_pair_J_distributions_2026-12-07.tsv"), drow, HEAD + ["J_set at k = 4 of direct pairs, within and between the two orthogroups. The same-species rows are the fair comparison: OG0000177 also holds 40 members of species outside the focal clade."])
        hist = []; edges_ = np.linspace(0, 1, 51)
        for name, v in sets[:3]:
            h, _ = np.histogram(v, edges_)
            for a, b, c in zip(edges_[:-1], edges_[1:], h):
                hist.append(dict(pair_set=name, J_bin_low=round(float(a), 2), J_bin_high=round(float(b), 2), n_pairs=int(c)))
        P1.wr(os.path.join(out, "P3_direct_pair_J_histogram_2026-12-07.tsv"), hist, HEAD + ["histogram (bins of 0.02) of the three same-species pair sets, for the figure"])
        # best hit of each count-eligible copy: own orthogroup vs the other one
        brow = []
        for c, n in sorted(copy_node.items()):
            if og[n] not in PAIR:
                continue
            own = A if og[n] == PAIR[0] else Bmac; oth = Bmac if og[n] == PAIR[0] else A
            o2 = own[own != n]; bo = float(J4[n, o2].max()); bx = float(J4[n, oth].max())
            brow.append(dict(copy_id=c, hap=levof[c]["hap"], OG=og[n], on_LG12_row="yes" if c in row else "no", best_J_own_orthogroup_same_species=round(bo, 4), best_own_node=rid[int(o2[J4[n, o2].argmax()])], best_J_other_orthogroup_other_species=round(bx, 4),
                             best_other_node=rid[int(oth[J4[n, oth].argmax()])], best_is="other orthogroup (other species)" if bx >= bo else "own orthogroup (same species)"))
        P1.wr(os.path.join(out, "P3_best_hit_own_vs_other_orthogroup_2026-12-07.tsv"), brow, HEAD + ["per count-eligible copy of the two orthogroups: best J_set (k = 4) to a same-species member of its own orthogroup and to a member of the other orthogroup in the other species"])
        for g in PAIR:
            b_ = [r for r in brow if r["OG"] == g]; say("best hit", g, sum(r["best_is"].startswith("other") for r in b_), "of", len(b_), "| LG12:", sum(r["best_is"].startswith("other") for r in b_ if r["on_LG12_row"] == "yes"), "of", sum(r["on_LG12_row"] == "yes" for r in b_))
        for r in drow:
            say("direct", r["pair_set"][:60], r["n_pairs"], r["J_median"])
    # ------------------------------------------------------------------ threshold sweep (bridging)
    if "threshold" in steps:
        J4 = J(4)[np.ix_(R, R)]; vals = J4[iu]; trow = []; sa, sb = set(A.tolist()), set(Bmac.tolist()); sball = set(B.tolist())
        order = np.argsort(-vals)
        for t in (0.01866, 0.0373, 0.0933, 0.12, 0.15, 0.18, 0.2, 0.22, 0.24, 0.26, 0.28, 0.3, 0.32, 0.34, 0.36, 0.38, 0.4, 0.45, 0.5, 0.6, 0.7):
            m = vals >= t; ed = list(zip(iu[0][m].tolist(), iu[1][m].tolist())); cs = SN.components(nR, ed); cid = {}
            for ci, c in enumerate(cs):
                for i in c:
                    cid[i] = ci
            ca = collections.Counter(cid[i] for i in A); cb = collections.Counter(cid[i] for i in Bmac); sh = set(ca) & set(cb)
            ed2 = [(i, j) for i, j in ed if not ((i in sa and j in sball) or (i in sball and j in sa))]; cs2 = SN.components(nR, ed2); cid2 = {}
            for ci, c in enumerate(cs2):
                for i in c:
                    cid2[i] = ci
            sh2 = {cid2[i] for i in A} & {cid2[i] for i in Bmac}
            sub = J4[np.ix_(A, Bmac)]
            trow.append(dict(k=4, J_threshold=t, multiple_of_the_floor=round(t / floors[4], 1), n_edges=len(ed), n_components_of_2_or_more=sum(1 for c in cs if len(c) > 1), largest_component=len(cs[0]),
                             OG0000412_Gar_largest_part=f"{ca.most_common(1)[0][1]} of {len(A)}", OG0000412_Gar_n_components=len(ca), OG0000177_Mac_largest_part=f"{cb.most_common(1)[0][1]} of {len(Bmac)}", OG0000177_Mac_n_components=len(cb),
                             components_holding_both=len(sh), copies_in_components_holding_both=f"{sum(ca[c] for c in sh)} of {len(A)} Gar; {sum(cb[c] for c in sh)} of {len(Bmac)} Mac",
                             direct_pairs_between_above=f"{int((sub >= t).sum())} of {sub.size}", Gar_copies_with_a_direct_pair=int((sub >= t).any(axis=1).sum()), Mac_copies_with_a_direct_pair=int((sub >= t).any(axis=0).sum()),
                             still_joined_when_direct_pairs_are_removed="yes" if sh2 else "no"))
        P1.wr(os.path.join(out, "P3_threshold_sweep_bridging_2026-12-07.tsv"), trow, HEAD + [
            "k = 4. For each J threshold: do Gar copies of OG0000412 and Mac copies of OG0000177 share a component, how many direct pairs between them pass, and does each orthogroup break up internally. "
            "A join that needs bridging nodes would show 'components holding both' > 0 with few direct pairs; a join by extensive direct similarity shows many direct pairs and copies with a direct pair."])
        for r in trow:
            say("thr", r["J_threshold"], "| both", r["components_holding_both"], r["copies_in_components_holding_both"], "| direct", r["direct_pairs_between_above"], "| parts", r["OG0000412_Gar_n_components"], r["OG0000177_Mac_n_components"])
    # ------------------------------------------------------------------ co-assignment
    if "coassign" in steps:
        import igraph
        focus = sorted(copy_node.items(), key=lambda x: x[0]); fn = np.array([n for c, n in focus]); nf = len(fn)
        co = np.zeros((nf, nf), np.uint16); co_res = {r_: np.zeros((nf, nf), np.uint16) for r_ in RES}; nset = 0; nset_res = collections.Counter(); srow = []
        fa = np.array([i for i, (c, n) in enumerate(focus) if og[n] == PAIR[0]]); fb = np.array([i for i, (c, n) in enumerate(focus) if og[n] == PAIR[1]])
        lab_store = {}
        for k in KS:
            Jr = sim.jaccard(k)[np.ix_(R, R)]
            for fac in FACTORS:
                t = floors[k] * fac; m = Jr[iu] >= t; e0, e1 = iu[0][m], iu[1][m]; w = Jr[iu][m].astype(float).tolist()
                G = igraph.Graph(n=nR, edges=list(zip(e0.tolist(), e1.tolist())), directed=False)
                for res_ in RES:
                    labs = []
                    for seed in SEEDS:
                        random.seed(seed); igraph.set_random_number_generator(random)
                        vc = G.community_multilevel(weights=w, resolution=res_); mem = np.array(vc.membership); qv = G.modularity(vc.membership, weights=w, resolution=res_)
                        # isolated nodes are their own community in igraph: never co-assigned with anything
                        f = mem[fn]; same = (f[:, None] == f[None, :]); co += same; co_res[res_] += same; nset += 1; nset_res[res_] += 1; labs.append(mem)
                        lab_store[(k, fac, res_, seed)] = f.astype(np.int32)
                        ab = same[np.ix_(fa, fb)]
                        srow.append(dict(k=k, threshold_factor=fac, threshold=round(t, 5), resolution=res_, seed=seed, n_edges=len(w), n_communities_of_2_or_more=int((np.bincount(mem) > 1).sum()), modularity=round(float(qv), 4),
                                         share_of_OG0000412_x_OG0000177_copy_pairs_in_one_community=round(float(ab.mean()), 4), n_communities_with_copies_of_both=len(set(f[fa].tolist()) & set(f[fb].tolist())),
                                         largest_share_of_OG0000412_copies_in_one_community=round(collections.Counter(f[fa].tolist()).most_common(1)[0][1] / len(fa), 3),
                                         largest_share_of_OG0000177_copies_in_one_community=round(collections.Counter(f[fb].tolist()).most_common(1)[0][1] / len(fb), 3), ARI_vs_seed_1=""))
                    for i_, mem in enumerate(labs):
                        srow[-len(SEEDS) + i_]["ARI_vs_seed_1"] = round(SN.adjusted_rand(labs[0].tolist(), mem.tolist()), 4)
                say("coassign k", k, "x", fac, "done;", nset, "runs")
                np.savez_compressed(os.path.join(out, "P3_coassignment_progress.npz"), co=co, nset=nset, ids=np.array([c for c, n in focus]))
            del Jr
        P1.wr(os.path.join(out, "P3_community_runs_all_settings_2026-12-07.tsv"), srow, HEAD + [
            f"one row per Louvain run (igraph {igraph.__version__} community_multilevel, weight J_set_k): k x threshold factor x resolution x seed = {len(srow)} runs. "
            "ARI_vs_seed_1 = adjusted Rand index over all family nodes against seed 1 of the same setting (seed stability). No run is 'the' partition."])
        # per-resolution co-membership of the two orthogroups (settings pooled over k, factor, seeds)
        rrow = []
        for res_ in RES:
            for scope, sel in (("k = 4, floor x 1 (the setting of the 0.2.0 checkpoint)", lambda r: r["k"] == 4 and r["threshold_factor"] == 1.0), ("all k and thresholds", lambda r: True)):
                x = [r for r in srow if r["resolution"] == res_ and sel(r)]
                rrow.append(dict(resolution=res_, scope=scope, n_runs=len(x), n_communities_min_max=f"{min(r['n_communities_of_2_or_more'] for r in x)}-{max(r['n_communities_of_2_or_more'] for r in x)}",
                                 modularity_min_max=f"{min(r['modularity'] for r in x)}-{max(r['modularity'] for r in x)}", ARI_vs_seed_1_min=min(r["ARI_vs_seed_1"] for r in x),
                                 share_of_OG0000412_x_OG0000177_copy_pairs_in_one_community_min=min(r["share_of_OG0000412_x_OG0000177_copy_pairs_in_one_community"] for r in x),
                                 share_median=round(statistics.median(r["share_of_OG0000412_x_OG0000177_copy_pairs_in_one_community"] for r in x), 4),
                                 share_max=max(r["share_of_OG0000412_x_OG0000177_copy_pairs_in_one_community"] for r in x),
                                 runs_with_all_copies_of_both_in_one_community=sum(1 for r in x if r["share_of_OG0000412_x_OG0000177_copy_pairs_in_one_community"] == 1.0),
                                 runs_with_no_community_holding_both=sum(1 for r in x if r["n_communities_with_copies_of_both"] == 0)))
        P1.wr(os.path.join(out, "P3_orthogroup_pair_comembership_by_resolution_2026-12-07.tsv"), rrow, HEAD + ["co-membership of the count-eligible copies of OG0000412 (Gar) and OG0000177 (Mac) per community resolution"])
        for r in rrow:
            say("res", r["resolution"], r["scope"][:22], "| communities", r["n_communities_min_max"], "| pair share min/med/max", r["share_of_OG0000412_x_OG0000177_copy_pairs_in_one_community_min"], r["share_median"], r["share_max"], "| ARI min", r["ARI_vs_seed_1_min"])
        # co-assignment tables
        share = co / float(nset); cids = [c for c, n in focus]
        np.savez_compressed(os.path.join(out, "P3_coassignment_all_count_eligible_copies_2026-12-07.npz"), share=share.astype(np.float32), copy_ids=np.array(cids), n_settings=nset,
                            **{f"share_resolution_{r_}": (co_res[r_] / float(nset_res[r_])).astype(np.float32) for r_ in RES})
        li = [i for i, c in enumerate(cids) if c in row]; li.sort(key=lambda i: (levof[cids[i]]["hap"], int(levof[cids[i]]["start"])))
        with open(os.path.join(out, "P3_coassignment_matrix_LG12_2026-12-07.tsv"), "w", encoding="utf-8", newline="") as f:
            for h in HEAD + [f"community co-assignment of the LG12 records with a protein ({len(li)} of 81): share of the {nset} Louvain runs (k 3..8 x factor 1, 2, 5 x resolution 0.5, 1, 2, 4 x seeds 1..5) in which the two copies are in one community. "
                             "Rows and columns in genomic order, Gar then Mac. Records without a protein are not nodes (not assessed) and are not in the matrix."]:
                f.write("## " + h.replace("#", "no.") + "\n")
            f.write("copy_id\t" + "\t".join(cids[i] for i in li) + "\n")
            for i in li:
                f.write(cids[i] + "\t" + "\t".join(f"{share[i, j]:.3f}" for j in li) + "\n")
        lrow = []
        for x, i in enumerate(li):
            for j in li[x + 1:]:
                a, b = levof[cids[i]], levof[cids[j]]
                lrow.append(dict(copy_a=cids[i], copy_b=cids[j], hap_a=a["hap"], hap_b=b["hap"], OG_a=a["OG"], OG_b=b["OG"], co_assignment_share=round(float(share[i, j]), 4),
                                 **{f"co_assignment_share_resolution_{r_}": round(float(co_res[r_][i, j] / nset_res[r_]), 4) for r_ in RES}))
        P1.wr(os.path.join(out, "P3_coassignment_pairs_LG12_2026-12-07.tsv"), lrow, HEAD + [f"long form of the LG12 co-assignment matrix ({nset} runs)"])
        # summary by pair class (family-wide and LG12)
        srow2 = []
        for scope, idx in (("all count-eligible copies with a protein", list(range(nf))), ("LG12 row", li)):
            idx = np.array(idx); M = share[np.ix_(idx, idx)]; o = [og[fn[i]] for i in idx]; h = [levof[cids[i]]["hap"] for i in idx]; tu = np.triu_indices(len(idx), 1)
            cls = collections.defaultdict(list)
            for a, b in zip(tu[0].tolist(), tu[1].tolist()):
                if {o[a], o[b]} == set(PAIR):
                    key = "OG0000412 x OG0000177"
                elif o[a] == o[b] and o[a] in PAIR:
                    key = "within " + o[a]
                elif o[a] == o[b] and o[a]:
                    key = "within one other orthogroup"
                else:
                    key = "different orthogroups (other than the pair) or no orthogroup"
                cls[key].append(M[a, b])
            for key, v in sorted(cls.items()):
                v = np.array(v)
                srow2.append(dict(scope=scope, pair_class=key, n_pairs=len(v), co_assignment_median=round(q(v, 50), 3), p05=round(q(v, 5), 3), p25=round(q(v, 25), 3), p75=round(q(v, 75), 3), p95=round(q(v, 95), 3),
                                  share_of_pairs_co_assigned_in_at_least_90pct_of_runs=round(float((v >= 0.9).mean()), 3), share_of_pairs_co_assigned_in_at_most_10pct_of_runs=round(float((v <= 0.1).mean()), 3)))
        P1.wr(os.path.join(out, "P3_coassignment_summary_by_pair_class_2026-12-07.tsv"), srow2, HEAD + [f"distribution of the co-assignment share ({nset} runs) by pair class"])
        for r in srow2:
            say("coassign", r["scope"][:10], r["pair_class"][:40], r["n_pairs"], "median", r["co_assignment_median"], "p05-p95", r["p05"], r["p95"])
        try:
            os.remove(os.path.join(out, "P3_coassignment_progress.npz"))
        except OSError:
            pass
    # ------------------------------------------------------------------ direct alignment
    if "align" in steps:
        import parasail
        J4 = J(4)[np.ix_(R, R)]
        seq = {c: real[rid[n]]["sequence"].rstrip("*") for c, n in copy_node.items()}
        lg = sorted((c for c in copy_node if c in row), key=lambda c: (levof[c]["hap"], int(levof[c]["start"])))
        garmac = {h: [c for c in copy_node if levof[c]["hap"] == h] for h in ("Gar", "Mac")}
        cache = {}

        def aln(a, b):
            key = (a, b) if a <= b else (b, a)
            if key not in cache:
                r = parasail.sw_trace_striped_16(seq[key[0]], seq[key[1]], 11, 1, parasail.blosum62); tb = r.traceback
                qa, ra = tb.query, tb.ref; n = len(qa); idn = sum(1 for x, y in zip(qa, ra) if x == y and x != "-")
                cache[key] = (idn, n, sum(1 for x in qa if x != "-"), sum(1 for x in ra if x != "-"), r.score)
            idn, n, la, lb, sc = cache[key]
            if key[0] != a:
                la, lb = lb, la
            return dict(identity=idn / n if n else 0.0, aligned_columns=n, coverage_a=la / len(seq[a]), coverage_b=lb / len(seq[b]), score=sc, global_identity=idn / max(len(seq[a]), len(seq[b])))
        prow = []
        for x, a in enumerate(lg):
            for b in lg[x + 1:]:
                d = aln(a, b)
                prow.append(dict(copy_a=a, copy_b=b, hap_a=levof[a]["hap"], hap_b=levof[b]["hap"], OG_a=levof[a]["OG"], OG_b=levof[b]["OG"], length_a=len(seq[a]), length_b=len(seq[b]), identity_over_aligned_columns=round(d["identity"], 4),
                                 aligned_columns=d["aligned_columns"], coverage_a=round(d["coverage_a"], 4), coverage_b=round(d["coverage_b"], 4), identical_residues_over_the_longer_protein=round(d["global_identity"], 4), score=d["score"],
                                 J_set_k4=round(float(J4[copy_node[a], copy_node[b]]), 4)))
        HA = HEAD + ["direct alignment: parasail " + parasail.__version__ + " Smith-Waterman (local), BLOSUM62, gap open 11, extend 1, with traceback. identity = identical residues / aligned columns; coverage = aligned residues of the protein / its length; "
                     "'identical residues over the longer protein' penalises partial alignments. Independent of the k-mer network. Proteins as in the network step (one protein per gene model; placements of one gene share it)."]
        P1.wr(os.path.join(out, "P3_direct_alignment_pairs_LG12_2026-12-07.tsv"), prow, HA + [f"all pairs of the {len(lg)} LG12 records with a protein"])
        nrow = []; best = {}
        for a in lg:
            d = {}
            for h in ("Gar", "Mac"):
                cand = [c for c in garmac[h] if c != a and seq[c] != "" ]
                cand.sort(key=lambda c: -float(J4[copy_node[a], copy_node[c]])); top = cand[:15]
                sc = [(aln(a, c), c) for c in top]; sc.sort(key=lambda x: (-x[0]["score"], x[1])); d[h] = sc[0] if sc else None
            own, oth = levof[a]["hap"], ("Mac" if levof[a]["hap"] == "Gar" else "Gar"); best[a] = d[oth][1] if d[oth] else None
            nrow.append((a, own, oth, d))
        out_n = []
        for a, own, oth, d in nrow:
            o, x = d[own], d[oth]; bx = x[1] if x else None
            # reciprocal: the best other-haplotype hit of the partner (computed for LG12 records only; else by the same routine)
            if bx is not None and bx not in best:
                cand = [c for c in garmac[own] if c != bx]; cand.sort(key=lambda c: -float(J4[copy_node[bx], copy_node[c]])); sc = [(aln(bx, c), c) for c in cand[:15]]; sc.sort(key=lambda z: (-z[0]["score"], z[1])); best[bx] = sc[0][1] if sc else None
            out_n.append(dict(copy_id=a, hap=own, OG=levof[a]["OG"], protein_length=len(seq[a]),
                              nearest_same_haplotype=o[1] if o else "none", nearest_same_identity=round(o[0]["identity"], 4) if o else "", nearest_same_coverage_self=round(o[0]["coverage_a"], 4) if o else "", nearest_same_coverage_partner=round(o[0]["coverage_b"], 4) if o else "", nearest_same_score=o[0]["score"] if o else "",
                              nearest_other_haplotype=bx or "none", nearest_other_on_LG12_row=("yes" if bx in row else "no") if bx else "", nearest_other_chrom=levof[bx]["chrom"] if bx else "", nearest_other_OG=levof[bx]["OG"] if bx else "",
                              nearest_other_identity=round(x[0]["identity"], 4) if x else "", nearest_other_coverage_self=round(x[0]["coverage_a"], 4) if x else "", nearest_other_coverage_partner=round(x[0]["coverage_b"], 4) if x else "", nearest_other_score=x[0]["score"] if x else "",
                              reciprocal_nearest_across_haplotypes=("yes" if best.get(bx) == a else "no") if bx else "no partner",
                              nearest_overall=("other haplotype" if x and (not o or x[0]["score"] > o[0]["score"]) else "same haplotype" if o else "none"),
                              candidates_rule="nearest by alignment score among the 15 highest J_set (k = 4) count-eligible copies of the haplotype"))
        P1.wr(os.path.join(out, "P3_nearest_neighbours_LG12_2026-12-07.tsv"), out_n, HA + ["one row per LG12 record with a protein: nearest copy in its own haplotype and in the other haplotype (any chromosome, count-eligible copies of the family), by alignment score"])
        c = collections.Counter((r["hap"], r["nearest_overall"]) for r in out_n); say("align nearest overall", dict(c))
        say("reciprocal nearest across haplotypes", dict(collections.Counter((r["hap"], r["reciprocal_nearest_across_haplotypes"]) for r in out_n)), "| partner on LG12", dict(collections.Counter(r["nearest_other_on_LG12_row"] for r in out_n)))
        v = lambda s: [r["identity_over_aligned_columns"] for r in prow if s(r)]
        for name, s in (("Gar x Gar", lambda r: r["hap_a"] == r["hap_b"] == "Gar"), ("Mac x Mac", lambda r: r["hap_a"] == r["hap_b"] == "Mac"), ("Gar x Mac", lambda r: r["hap_a"] != r["hap_b"]),
                        ("OG0000412 x OG0000177", lambda r: {r["OG_a"], r["OG_b"]} == set(PAIR)), ("within OG0000412", lambda r: r["OG_a"] == r["OG_b"] == PAIR[0]), ("within OG0000177", lambda r: r["OG_a"] == r["OG_b"] == PAIR[1])):
            x = v(s); say("identity", name, len(x), "median", round(statistics.median(x), 3) if x else "")
    say("done")


if __name__ == "__main__":
    main()

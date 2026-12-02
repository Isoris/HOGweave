"""B5 (addendum 5, items I01-I19): orthogroup-relationship network -> missing members and boundary proposals -> revised layer ->
coherent phylogenetic subsets with their T1 tree inputs and the domain-level input, for one pilot family from its frozen cut.

    python -B validation/b5_og_network_subsets.py [--family TRIM|CTL]

Outputs: RESULTS\\og_network_TRIM_CTL_2026-11-29\\ (network tables, proposals, revised layer) and
RESULTS\\tree_inputs_TRIM_CTL_2026-11-29\\subsets\\ (subset table, T1 FASTA per subset, leaf map, manifest, reduction list, domain FASTA).
The full retained-pair table goes to D: (large intermediate). Everything is a method-validation run on an unfrozen catalogue.

COST (estimated before coding, per family): about 3,500-5,000 proteins (candidates + panel proteins of every orthogroup that holds a
candidate + 300 NEG-). Shared k-mers of all pairs: one sparse product per k (k = 2..8), sum over k-mers of (sequences holding it)^2
operations = tens of seconds. Retained pairs: <= n x 10 x 3 = about 1e5 pairs through the L07 API (0.3-0.5 ms each) + coverage
proxy = 1-2 min. Orthogroup tables: ~150^2 pairs x 7 k = seconds. Total 2-5 min per family; measured times are printed and stored.
"""
import argparse, csv, gzip, hashlib, json, math, os, random, sys, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); sys.path.insert(0, CODE); sys.path.insert(0, HERE)
import gfcgraph as G
from gfcgraph.model import read_tsv, write_tsv
from gfcgraph import ognet as O, subsets as U, negpool as NP
import b2_family_repertoire as B2

LANE = os.path.dirname(CODE)
NET = os.path.join(LANE, "RESULTS", "og_network_TRIM_CTL_2026-11-29"); SUB = os.path.join(B2.OUT, "subsets")
DDIR = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L08_og_network"
OTO = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L07_multik_protein_matcher\RESULTS\otosynteny_2026-11-29\OTO_pairs_microsynteny_2026-11-29.tsv.gz"
COSTFIT = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L14_tree_rebuild_TRIM_CTL\RESULTS\COST_MODEL_fit_2026-11-29.json"
FULL_COVERAGE = ["Clarias_fuscus", "Channallabes_apus"]                 # author 2026-11-29 evening, PART 2.1
N_NEG = 300; NEG_SEED = 20261129
# 0.7.5 (L64 fix round, coordinator decision H39): Pfam accessions of the C. gariepinus panel proteins for the NEG- pool rule
# pfam_annotated_no_shared_domain. Source: the genome-wide InterProScan table of the Gar haplotype (5.6 GB, read once, one pass) joined
# to the panel ids through ID_MAP (default_id = rna-<transcript>; InterProScan ids end with <transcript>); the per-protein accession
# sets are kept in a small cache table on D: beside the other large intermediates (rebuilt when the size or time of a source changes).
NEG_IPR = r"F:\data\fClaHyb_func_annotation_v1.0\fClaHyb_Gar\fClaHyb_Gar_interpro\fClaHyb_Gar.genomewide.proteins.interproscan.tsv"
NEG_PFAM_CACHE = os.path.join(DDIR, "NEG_pool_Clarias_gariepinus_panel_pfam_sets.tsv")


def gar_panel_pfam(cache=None, ipr=None, id_map=None):
    """{C. gariepinus panel protein id: set of Pfam accessions} for the proteins with at least one Pfam hit; -> (dict, info)"""
    cache = cache or NEG_PFAM_CACHE; ipr = ipr or NEG_IPR; id_map = id_map or os.path.join(B2.PANEL, "ID_MAP.tsv")
    for pth in (ipr, id_map):
        if not os.path.isfile(pth):
            sys.exit(f"STOPPED: NEG- pool rule pfam_annotated_no_shared_domain needs {pth} (not found). Nothing was written.")
    key = dict(ipr=ipr, ipr_bytes=os.path.getsize(ipr), ipr_mtime=os.path.getmtime(ipr), id_map=id_map, id_map_bytes=os.path.getsize(id_map), id_map_mtime=os.path.getmtime(id_map))
    if os.path.isfile(cache) and os.path.isfile(cache + ".json"):
        with open(cache + ".json", encoding="utf-8") as f:
            old = json.load(f)
        if old.get("key") == key:
            with open(cache, encoding="utf-8") as f:
                next(f); pf = {l.split("\t")[0]: set(l.rstrip("\n").split("\t")[1].split(";")) for l in f if l.strip()}
            return pf, dict(source=ipr, cache=cache, cache_reused=True, panel_proteins=old.get("panel_proteins"), with_a_pfam_hit=len(pf))
    x2c = {}
    with open(id_map, encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r.get("species", "Clarias_gariepinus") == "Clarias_gariepinus" and r["id_v4"].startswith("Cgari"):
                x2c[r["default_id"].replace("rna-", "", 1)] = r["id_v4"]
    pf = {}
    with open(ipr, encoding="utf-8", errors="replace") as f:
        for line in f:
            c = line.split("\t", 5)
            if len(c) < 5 or c[3] != "Pfam":
                continue
            t = c[0].rsplit("_", 2); cid = x2c.get("_".join(t[-2:]) if len(t) >= 3 else "")
            if cid:
                pf.setdefault(cid, set()).add(c[4])
    os.makedirs(os.path.dirname(cache), exist_ok=True)
    with open(cache, "w", encoding="utf-8", newline="\n") as f:
        f.write("panel_protein_id\tpfam_accessions\n")
        for k in sorted(pf):
            f.write(k + "\t" + ";".join(sorted(pf[k])) + "\n")
    with open(cache + ".json", "w", encoding="utf-8") as f:
        json.dump(dict(key=key, panel_proteins=len(x2c), with_a_pfam_hit=len(pf)), f, indent=1)
    return pf, dict(source=ipr, cache=cache, cache_reused=False, panel_proteins=len(x2c), with_a_pfam_hit=len(pf))
# 0.7.2 (L58): domain classes and the size check come from the family definition (code/families/<ID>.family.json), per family
# and as switches (--domain-classes OPTION, --max-sequences N). The two dicts below are the DEFAULTS of every registered family,
# kept under their earlier names for readers; TRIM = RING / Bbox / PRY / SPRY, 450 and CTL = CTLD, 600, as before.
FAMREG = B2.FAMREG
DOMAIN_CLASSES = {k: list(v["domain_classes"]["options"][v["domain_classes"]["default"]]) for k, v in B2.FAMILIES.items()}
MAX_SEQUENCES = {k: v["max_sequences"]["default"] for k, v in B2.FAMILIES.items()}       # design constraint of L14 COST_AND_DESIGN_2026-11-29.md (4-hour Galaxy budget); met by biological partitioning only, never by a cap


def net_dir_of(name):
    return FAMREG.results_dir(name, "og_network")


def sub_dir_of(name):
    return FAMREG.subsets_dir(name)
GROUP_SCHEMES = ("hog_7sp_N2", "group_DB17_N8", "og_genespace", "group_ML_build1")


def tier_of(r):
    return "A" if r.get("catalogue") else "B" if r.get("species") in FULL_COVERAGE else "C"


def cost_fn():
    if not os.path.exists(COSTFIT):
        return None
    with open(COSTFIT, encoding="utf-8") as f:
        fit = json.load(f)
    def est(n, cols):
        if n < 4 or cols < 1:
            return ""
        out = []
        for key, lab in (("all_cpu", "CPU h"), ("galaxy_wall_4threads", "Galaxy wall h (4 threads)"), ("local_wall_2threads", "local wall h (2 threads)")):
            c = fit[key]["coef"]; h = math.exp(c[0] + c[1] * math.log(n) + c[2] * math.log(cols)) / 3600; lo, hi = fit[key]["n_range"]
            out.append(f"{lab} {h:.2g}" + ("" if lo <= n <= hi else " (extrapolated)"))
        return "; ".join(out) + f" [L14 COST_MODEL_fit; {n} sequences, {cols} columns assumed = reference median length; ModelFinder + UFBoot + SH-aLRT as build 2]"
    return est


def load_family(name, fixture_dir, scratch, flagged=None, canonical_anchor=None, pipeline=None):
    """-> (graph, sequence rows for the network, NEG- sequences, domains, domain sets, old trees, positions, synteny, info)
    0.7.5: info['NEG_pool'] = the pool rule, its counts and (key _pool_sequences, removed by run()) the pool itself for the floor over seeds."""
    g, el, man = B2.run_family(name, fixture_dir, scratch, outgroups=True, multik=False, flagged=flagged, canonical_anchor=canonical_anchor, pipeline=pipeline); info = {}
    PS = g.pipeline_settings; NAMED = PS["exclusion_reason_rule"] == "named_per_rule"          # 0.7.5 (F2): explicit settings, as in b2.run_family
    seqs = []; have = set(); skipped = {}
    for r in el:
        cc = r.get("copy_class", "")
        if cc.startswith(("candidate record merged", "candidate window that spans", "gene id not in")):
            skipped[cc.split(" (")[0]] = skipped.get(cc.split(" (")[0], 0) + 1; continue
        if r["seq_id"] in have:
            continue
        have.add(r["seq_id"])
        seqs.append(dict(seq_id=r["seq_id"], species=r["species"], catalogue=bool(r.get("catalogue")), hap=r.get("hap", ""), copy_id=r.get("copy_id", ""), sequence=(r.get("sequence") or "").rstrip("*"),
                         orthogroup=(r.get("orthogroup") or "").split(";")[0], all_orthogroups=r.get("orthogroup") or "", membership_state=r.get("membership_state", ""), excluded=bool(r.get("excluded")),
                         copy_class=cc, position_check=r.get("position_check", ""), duplicate_of=r.get("duplicate_of", ""), description=r.get("description", ""), chrom=r.get("chrom", ""), start=r.get("start", ""), end=r.get("end", ""),
                         groups={"hog_7sp_N2": r.get("hog_7sp_N2", ""), "group_DB17_N8": r.get("group_DB17_N8", ""), "og_genespace": r.get("og_genespace", ""), "group_ML_build1": r.get("group_ML_build1", "")}))
        if NAMED and r.get("exclusion_names") is not None:
            seqs[-1]["exclusion_names"] = list(r["exclusion_names"])
    info["rows_not_network_nodes (records of other copies)"] = skipped
    # panel proteins of the orthogroups that hold a candidate but no supported candidate (b2 loaded only the others)
    loaded = {s["orthogroup"] for s in seqs if not s["catalogue"]}; want = {s["orthogroup"] for s in seqs if s["catalogue"] and s["sequence"] and s["orthogroup"]} - loaded
    panel = {}; n_add = 0; checked = []; bed = B2.read_bed(os.path.join(fixture_dir, "exclusion.bed"))
    def fa(sp):
        if sp not in panel:
            panel[sp] = B2.fasta(os.path.join(B2.PANEL, sp + ".faa"))
        return panel[sp]
    cat_sp = set(B2.SPECIES_OF_HAP.values()); hap_of = {v: k for k, v in B2.SPECIES_OF_HAP.items()}
    with open(B2.OG17, encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["Orthogroup"] not in want:
                continue
            for sp, cell in r.items():
                if sp == "Orthogroup" or not cell:
                    continue
                for x in [y.strip() for y in cell.split(",") if y.strip()]:
                    if x in have:
                        continue
                    have.add(x); n_add += 1; cat = sp in cat_sp; ex = False; cid = ""; pc = ""; co = ("", "", "")
                    if cat:                     # HOG.FC03.I095: position of a catalogue protein outside the candidate tables, checked against the exclusion BED
                        pg = B2.panel_gene(x)
                        if pg:
                            hit = B2.in_bed(bed, pg["chrom"], pg["start"], pg["end"]); cid = g.resolve(hap_of[sp], pg["gid"].replace("gene-", "", 1)) or ""; co = (pg["chrom"], int(pg["start"]), int(pg["end"]))
                            ex = bool(hit) or bool(cid and g.nodes[cid]["excluded"]); pc = "exclusion BED checked: " + ("inside " + ";".join(hit) if hit else "outside every excluded interval")
                        else:
                            ex = True; pc = "NOT CHECKED: no gene / coordinates found for this panel protein (not a tree input)"
                        checked.append(dict(seq_id=x, copy_id=cid, chrom=co[0], start=co[1], end=co[2], excluded=ex, position_check=pc))
                    seqs.append(dict(seq_id=x, species=sp, catalogue=cat, hap=hap_of.get(sp, ""), copy_id=cid, sequence=fa(sp).get(x, "").rstrip("*"), orthogroup=r["Orthogroup"], all_orthogroups=r["Orthogroup"],
                                     membership_state="candidate" if cat else "outgroup", excluded=ex, position_check=pc, copy_class="panel protein of an orthogroup that holds a candidate" + (" (catalogue gene absent from the candidate tables)" if cat else ""),
                                     duplicate_of="", description="", chrom=co[0], start=co[1], end=co[2], groups={}))
                    if NAMED and cat and pg:
                        seqs[-1]["exclusion_names"] = sorted(set(hit) | set(g.nodes[cid]["exclusion_names"] if cid else []))
    info["catalogue_panel_proteins_added_and_checked_against_the_exclusion_BED"] = dict(n=len(checked), excluded=[c["seq_id"] for c in checked if c["excluded"]])
    for q in seqs:
        q["flags"] = ["homologous_source_ambiguous"] if q["catalogue"] and q["chrom"] and q["start"] != "" and B2.in_source_interval(q["chrom"], q["start"], q["end"]) else []
    info["catalogue_sequences_flagged_homologous_source_ambiguous"] = sorted(q["seq_id"] for q in seqs if q["flags"])
    info["orthogroups_with_a_supported_candidate"] = len(loaded); info["orthogroups_with_candidates_only"] = len(want); info["panel_proteins_added_for_candidate_only_orthogroups"] = n_add
    dom = {}
    for r in read_tsv(os.path.join(fixture_dir, "domains.cut.tsv")):
        if r["analysis"] == "Pfam":
            dom.setdefault(r["panel_protein_id"], []).append((int(r["start"]), int(r["end"]), r["accession"]))
    scanned = set()
    pid = {r["default_id"].replace("rna-", "", 1): r["panel_protein_id"] for r in read_tsv(os.path.join(fixture_dir, "protein_ids.cut.tsv"))}
    for r in read_tsv(os.path.join(fixture_dir, "domains_scanned_proteins.cut.tsv")):
        if r["transcript"] in pid:
            scanned.add(pid[r["transcript"]])
    for s in scanned:
        dom.setdefault(s, [])                                           # scanned by InterProScan, no Pfam hit
    dom = {k: v for k, v in dom.items() if k in have}
    dsets = {r["panel_protein_id"]: set(x for x in r["pfam_accessions"].split(";") if x) for r in read_tsv(os.path.join(fixture_dir, "domains_cfus_sets.cut.tsv")) if r["found"] == "True" and r["panel_protein_id"] in have}
    info["domain_tables"] = dict(with_positions_Gar_Mac=len(dom), accession_sets_only_C_fuscus=len(dsets), other_species="no per-protein domain table on disk")
    # ---- NEG- sample. Rule all_non_nodes (settings of <= 0.7.4 and of the TRIM / CTL record): the three lines of before, unchanged.
    gar = fa("Clarias_gariepinus")
    if PS["neg_pool_rule"] == "all_non_nodes":
        rng = random.Random(NEG_SEED); pool = sorted(x for x in gar if x not in have and 100 <= len(gar[x]) <= 1500)
        neg = {"NEG|" + x: gar[x].rstrip("*") for x in rng.sample(pool, N_NEG)}
        info["NEG"] = f"{N_NEG} C. gariepinus panel proteins of 100-1500 residues outside every orthogroup of the network, sampled with seed {NEG_SEED} (unrelated by construction of the candidate set, not checked further)"
        pinfo = dict(rule="all_non_nodes", pool_proteins=len(pool))
    else:                                        # 0.7.5 (decision H39): only Pfam-annotated proteins that share no Pfam accession with any network node
        pf, src = gar_panel_pfam(); node_pf = {a for v in dom.values() for _, _, a in v} | {a for v in dsets.values() for a in v}
        pool, pinfo = NP.neg_pool(gar, have, PS["neg_pool_rule"], pf, node_pf); pinfo["pfam_source"] = src
        if len(pool) < N_NEG:
            sys.exit(f"STOPPED: the NEG- pool of rule {PS['neg_pool_rule']} holds {len(pool)} proteins, fewer than the {N_NEG} of one draw. Nothing was written.")
        neg = {"NEG|" + x: gar[x].rstrip("*") for x in NP.draw(pool, N_NEG, NEG_SEED)}
        info["NEG"] = (f"{N_NEG} C. gariepinus panel proteins of 100-1500 residues, drawn with seed {NEG_SEED} from the {len(pool)} proteins that are not network nodes, carry a Pfam hit "
                       f"and share no Pfam accession with any network node (rule {PS['neg_pool_rule']}; coordinator decision H39)")
    info["NEG_pool"] = pinfo
    if PS["neg_floor"] == "median_over_seeds":
        info["_pool_sequences"] = {x: gar[x].rstrip("*") for x in pool}
    trees = {}
    td = os.path.join(fixture_dir, "trees")
    for fn in sorted(os.listdir(td)):
        if fn.endswith(".treefile"):
            with open(os.path.join(td, fn), encoding="utf-8") as f:
                trees[fn[:-9]] = (f.read(), lambda lab: lab.split("|")[1] if "|" in lab else lab)
    by_copy = {s["copy_id"]: s["seq_id"] for s in seqs if s["copy_id"]}
    pos = {}
    for r in G.view_table(g, _view_id(g, name), roles=("member",)):
        s = by_copy.get(r["copy_id"])
        if s:
            pos[s] = dict(locus=r["R4_locus"] if r["R4_locus_kind"] in ("cluster", "below_minimum") and r["R4_n_members"] > 1 else "", rank=r["rank_all"], chrom=r["chrom"], locus_kind=r["R4_locus_kind"])
    syn = []; pg = {}
    gene_seq = {(s["hap"], s["copy_id"].split(":", 1)[1]): s["seq_id"] for s in seqs if s["copy_id"] and s["catalogue"]}
    for ga_, gb_, k, fl in B2.pangene_pairs(fixture_dir):      # Gar-referenced pangene table: one pgID = one syntenic position (the pgID of the L13 table is per haplotype, not comparable)
        if gene_seq.get(ga_) and gene_seq.get(gb_):
            syn.append((gene_seq[ga_], gene_seq[gb_], "genespace_pangene", f"pgID {k} (Gar reference) flags {fl}"))
    n_oto = {"supported": 0, "other": 0}
    if os.path.exists(OTO):
        with gzip.open(OTO, "rt", encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r["gar_id"] in have and r["mac_id"] in have:
                    if r.get("class_W5") == "supported":
                        syn.append((r["gar_id"], r["mac_id"], "one_to_one_microsynteny_supported_W5", f"L07 OTO class_W5 supported, shared_frac {r.get('shared_frac_W5', '')}")); n_oto["supported"] += 1
                    else:
                        n_oto["other"] += 1
    info["synteny"] = dict(genespace_pangene_pairs=sum(1 for x in syn if x[2] == "genespace_pangene"), L07_one_to_one_pairs_supported_W5=n_oto["supported"], L07_one_to_one_pairs_not_supported_not_used_as_edges=n_oto["other"])
    return g, seqs, neg, dom, dsets, trees, pos, syn, info


def _view_id(g, name):
    return next(v for v, d in g.meta["views"].items() if d.get("name") == f"{name}_candidates")


def gz_tsv(path, rows, cols, comment):
    with gzip.open(path, "wt", encoding="utf-8", newline="") as f:
        f.write("# " + comment + "\n"); w = csv.writer(f, delimiter="\t", lineterminator="\n"); w.writerow(cols)
        for r in rows:
            w.writerow([r.get(c, "") for c in cols])


def run(name, net_dir=None, sub_dir=None, ddir=DDIR, fixture_dir=None, domain_classes=None, max_sequences=None, flagged=None, canonical_anchor=None, pipeline=None):
    """0.7.2 (L58): net_dir / sub_dir default to the folders of the family definition (TRIM / CTL: NET and SUB above, as before);
    domain_classes (option name), max_sequences, flagged = switches of the definition (None = its defaults)."""
    sys.path.insert(0, B2.L07); import aamultik
    FAM = B2.FAMILIES[name]; SW = FAMREG.resolve_switches(FAM, domain_classes, max_sequences, flagged, canonical_anchor, pipeline); PS = SW["pipeline"]; net_dir = net_dir or net_dir_of(name); sub_dir = sub_dir or sub_dir_of(name)
    FAMREG.note_in_use(FAM, SW, "b5_og_network_subsets")           # 0.7.4 (L64): the values in use (the NOTE line of the load shows the defaults)
    # 0.7.5 (F2): a run whose settings differ from the definition file never writes into the folders of the family (whatever its status)
    FAMREG.refuse_comparison_run_into_family_folder(FAM, PS, net_dir, net_dir_of(name), "b5_og_network_subsets"); FAMREG.refuse_comparison_run_into_family_folder(FAM, PS, sub_dir, sub_dir_of(name), "b5_og_network_subsets")
    HP = FAM["subset_rules"]["haplotype_partner"]; PROPOSAL = FAM["status"] != "of_record"
    extra_pf = {c: a for c, a in SW["domain_class_pfam"].items() if c not in O.OGNET_SETTINGS["domain_classes"]}
    NS = O.settings({"domain_classes": dict(O.OGNET_SETTINGS["domain_classes"], **extra_pf)}) if extra_pf else None      # None = the settings of the run of record
    T = {}; t0 = time.time(); os.makedirs(net_dir, exist_ok=True); os.makedirs(ddir, exist_ok=True)
    fixture_dir = fixture_dir or os.path.join(CODE, "fixtures", B2.FAMILIES[name]["fix"])
    g, seqs, neg, dom, dsets, trees, pos, syn, info = load_family(name, fixture_dir, os.path.join(ddir, "b2_scratch_" + name), flagged, canonical_anchor, pipeline); T["load"] = time.time() - t0; t = time.time()
    # 0.7.5 (decision H39): with neg_floor = median_over_seeds the floor of the network is the MEDIAN, per k, of the floors of neg_floor_seeds
    # draws (seeds 1..n) of N_NEG proteins from the pool; the distribution goes into the manifest. seed_draw = the floor of the one draw, as before.
    floor = None; pool_seqs = info.pop("_pool_sequences", None)
    if pool_seqs is not None:
        fl = NP.floors_over_seeds({s["seq_id"]: s["sequence"] for s in seqs if s["sequence"]}, pool_seqs, range(1, PS["neg_floor_seeds"] + 1), N_NEG, (NS or O.OGNET_SETTINGS)["null_quantile"], aamultik=aamultik)
        dist = {str(k): NP.summarize(v) for k, v in fl.items()}; import statistics; floor = {k: float(statistics.median(v)) for k, v in fl.items()}
        info["NEG_pool"].update(floor_used="median over the seeds", seeds=f"1..{PS['neg_floor_seeds']}", draw_size=N_NEG, floor_over_seeds_per_k=dist); del pool_seqs, fl
        T["neg_floor_over_seeds"] = time.time() - t; t = time.time()
    sim = O.kmer_similarity({s["seq_id"]: s["sequence"] for s in seqs if s["sequence"]}, neg, aamultik=aamultik); T["shared_kmers_all_pairs"] = time.time() - t; t = time.time()
    N = O.build_network(seqs, sim, dom, dsets, trees, pos, syn, GROUP_SCHEMES, S=NS, floor=floor); T["network"] = time.time() - t; t = time.time()
    if floor is not None:
        info["NEG_pool"]["floor_of_the_one_seeded_draw_per_k"] = {str(k): round(v, 5) for k, v in N.floor_of_the_draw.items()}
    if not FAMREG.pipeline_differs(PS):
        info.pop("NEG_pool", None)                                 # a run with the settings of 0.7.3 writes the manifest keys of before
    cand = O.evaluate_candidates(N); merges, splits = O.propose_boundaries(N); ver, rev = O.revised_layer(N, cand, merges, splits, name); T["proposals"] = time.time() - t; t = time.time()
    hdr = f"{name}: PROVISIONAL method-validation table on an unfrozen catalogue (not family counts; not production). "
    w = lambda fn, rows, cols, com: write_tsv(os.path.join(net_dir, fn), rows, cols, hdr + com)
    w(f"{name}_nodes_orthogroups.tsv", O.og_node_rows(N), None, "One row per orthogroup of the network (17-species OrthoFinder run). within_best_q = the within_range_quantile of the members' best within-group J_set at the primary k.")
    sn = O.seq_node_rows(N); w(f"{name}_nodes_sequences.tsv", sn, list(sn[0]), "One row per network node: candidate copy (with or without a protein) or panel protein.")
    w(f"{name}_edges_orthogroups.tsv", N.edges_og, ["og_a", "og_b", "kind", "metric", "value", "detail"], "Typed orthogroup-pair edges (coverage, domain, evolution, position), one row per metric. No composite score.")
    w(f"{name}_edges_orthogroups_multik.tsv", N.edges_og_multik, None, "Directional multi-k summary per orthogroup pair and k (set Jaccard through the L07 definitions; similarity, never orthology). Pairs whose best J_set at the primary k reaches the NEG- floor.")
    cols = list(N.edges_multik[0]) if N.edges_multik else []
    gz_tsv(os.path.join(ddir, f"{name}_edges_sequences_multik_full.tsv.gz"), N.edges_multik, cols, hdr + "Retained sequence pairs (top neighbours per sequence and k): all L07 measures at k = 2..8 and the k-mer coverage PROXY (no aligner was run).")
    slim = [c for c in cols if not any(c.endswith(f"_k{k}") for k in (2, 6, 7, 8))]
    gz_tsv(os.path.join(net_dir, f"{name}_edges_sequences_multik.tsv.gz"), N.edges_multik, slim, hdr + f"Retained sequence pairs, k = 3, 4, 5 (all k in {ddir}). kmer_cov / kmer_span = containment-based coverage PROXY; no aligner was run.")
    only = O.domain_only_pairs(N)
    gz_tsv(os.path.join(net_dir, f"{name}_edges_sequences_domain.tsv.gz"), N.edges_domain, list(N.edges_domain[0]) if N.edges_domain else [], hdr + "Sequence pairs of different orthogroups (or unassigned) that share a Pfam domain class; domain_level_only = no other relationship (kept, flagged).")
    w(f"{name}_edges_sequences_evolution.tsv", N.edges_evolution, ["seq_a", "seq_b", "og_a", "og_b", "kind", "detail"], "Existing evolutionary evidence between sequences of different orthogroups (imported group shared) and sister leaves of the old trees.")
    gz_tsv(os.path.join(net_dir, f"{name}_edges_sequences_position.tsv.gz"), N.edges_position, ["seq_a", "seq_b", "og_a", "og_b", "kind", "detail", "rank_distance"], hdr + "Same physical locus (baseline gap rule of the candidate view), GENESPACE pangene pairs, L07 one-to-one microsynteny pairs (supported, +-5 genes).")
    w(f"{name}_missing_members.tsv", cand, ["seq_id", "copy_id", "species", "original_orthogroup", "orthogroup", "state", "primary", "kinds_supporting", "probable_cause", "membership_state_in", "length", "tree_note", "evidence"],
      "Candidates evaluated against orthogroups. state: proposed_member / candidate / rejected (PROPOSAL rule in ognet.evaluate_candidates). The original orthogroup is never changed.")
    mc = ["og_a", "og_b", "proposal", "applied_in_revised_layer", "kinds_present", "domain_level_only", "n_a", "n_b", "small_orthogroup", "separate_clades_in"] + [f"evidence_{k}" for k in O.KINDS]
    w(f"{name}_orthogroup_pair_proposals.tsv", merges, mc, "Orthogroup pairs with any relationship: merge / candidate_merge / related_distinct / domain_level_only, with the evidence per kind. Nothing is applied to the orthogroups.")
    w(f"{name}_orthogroup_split_proposals.tsv", splits, ["orthogroup", "proposal", "applied_in_revised_layer", "n_sequences", "parts"] + [f"evidence_{k}" for k in O.KINDS], "Orthogroups that hold distinct architectures or lineages.")
    w(f"{name}_revised_layer.tsv", rev, ["seq_id", "original_orthogroup", "revised_group", "change", "basis"], f"Revised grouping layer {ver}: a NEW versioned layer beside the original orthogroups (which are kept in every row).")
    hp_report = {}
    subs, links, groups, near = U.define_subsets(N, rev, haplotype_partner=dict(HP, max_sequences=SW["max_sequences"]) if HP["enabled"] else None, report=hp_report); T["subsets_define"] = time.time() - t; t = time.time()
    lmp = os.path.join(B2.out_dir(name), f"{name}_leaf_map.tsv")
    leaf_ids = {r["seq_id"]: r["leaf_id"] for r in read_tsv(lmp)} if os.path.exists(lmp) else {}
    table, leafmap, reduced, notree, man = U.export_subsets(N, subs, links, near, rev, tier_of, sub_dir, name, leaf_ids, B2.PROJECTED, SW["domain_classes"], cost_fn(), family_classes=SW["domain_classes"], max_sequences=SW["max_sequences"]); T["subsets_export"] = time.time() - t
    if PROPOSAL or HP["enabled"] or FAM.get("flagged_classes") or FAMREG.pipeline_differs(PS):          # 0.7.2 (L58): switch values and the control of the haplotype-partner rule, one file per family (never written for TRIM / CTL: their folders keep their files)
        with open(os.path.join(sub_dir, f"{name}_family_switches.json"), "w", encoding="utf-8") as f:
            json.dump(dict(family=name, definition=dict(file=FAM["definition_file"], md5=FAM["definition_md5"], status=FAM["status"], unit_labels=FAM["unit_labels"], orthogroup_run=FAM["orthogroups"]["run_id"]),
                           switches=SW["report"], pipeline_settings=PS, haplotype_partner=hp_report, note=FAMREG.PROPOSAL_NOTE,
                           subsets_above_the_size_check=[r["subset_id"] for r in table if str(r.get("size_check", "")).startswith("LARGER")]), f, indent=1, sort_keys=True, default=str)
    from collections import Counter
    summary = dict(family=name, genome_version=B2.GENOME_VERSION, status="PROVISIONAL: method validation on an unfrozen catalogue (real_bounded), not production", revised_layer=ver, inputs=info, seconds={k: round(v, 1) for k, v in T.items()},
                   nodes=dict(sequences=len(N.seqs), with_protein=len(N.real), orthogroups=len(N.ogs), NEG=len(neg)), NEG_floors={str(k): round(v, 5) for k, v in N.floor.items()},
                   edges=dict(sequence_pairs_multik=len(N.edges_multik), sequence_pairs_domain=len(N.edges_domain), sequence_pairs_domain_level_only=len(only), sequence_pairs_evolution=len(N.edges_evolution),
                              sequence_pairs_position=len(N.edges_position), orthogroup_pair_metric_rows=len(N.edges_og), orthogroup_pairs_multik=len(N.multik_pairs)),
                   missing_members=dict(Counter((r["state"], r["probable_cause"]) for r in cand if r.get("primary")).most_common()) and {f"{s} | {c}": n for (s, c), n in Counter((r["state"], r["probable_cause"]) for r in cand if r.get("primary")).most_common()},
                   pair_proposals=dict(Counter(r["proposal"] for r in merges)), split_proposals=dict(Counter(r["proposal"] for r in splits)), revised_changes=dict(Counter(r["change"] for r in rev)),
                   subsets=[{k: r.get(k) for k in ("subset_id", "tree_state", "priority", "revised_groups", "architecture_classes", "T1_A", "T1_Gar", "T1_Mac", "T1_B", "T1_C", "n_reduced_tierC", "T1_17taxa", "T1_13taxa", "size_check", "cost_estimate")} for r in table if r["tree_state"] == "tree_input"],
                   groups_in_no_tree=dict(Counter(r["tree_state"] for r in table if r["tree_state"] != "tree_input")), domain_level=man["domain_level"], settings=N.S,
                   catalogue_digest=G.catalogue_digest(g), full_pair_table=os.path.join(ddir, f"{name}_edges_sequences_multik_full.tsv.gz"))
    with open(os.path.join(net_dir, f"{name}_network_manifest.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=1, sort_keys=True, default=str)
    return N, summary, table


def main():
    ap = argparse.ArgumentParser(allow_abbrev=False); ap.add_argument("--min-free-mb", type=float, default=1000, help="memory stop: no start under this free memory (MB)"); ap.add_argument("--family", choices=sorted(B2.FAMILIES), help="default: " + ", ".join(B2.default_families()))
    ap.add_argument("--domain-classes", help="option name of domain_classes in the family definition (default: its default)"); ap.add_argument("--max-sequences", type=int, help="size check of a subset (default: the definition)")
    ap.add_argument("--flagged", choices=("in", "out"), help="flagged classes of the family definition (default: the definition)")
    ap.add_argument("--canonical-anchor", choices=("on", "off"), help="copy-builder switch canonical_model_anchor (default: the definition file, else off)")
    ap.add_argument("--set", action="append", default=[], metavar="KEY=VALUE", help="explicit pipeline setting for this run (keys: " + ", ".join(sorted(FAMREG.PIPELINE_DEFAULTS)) + "); a run whose settings differ from the definition file is refused (b5 writes into the folders of the family)"); a = ap.parse_args()
    if (a.domain_classes or a.max_sequences or a.flagged or a.canonical_anchor or a.set) and not a.family:
        sys.exit("STOPPED: a switch is given per family: name it with --family")
    try:
        OV = FAMREG.pipeline_overrides(a.set, a.canonical_anchor)
    except FAMREG.FamilyDefinitionError as e:
        sys.exit(f"STOPPED: {e}. Nothing was written.")
    FAMREG.preflight([a.family] if a.family else B2.default_families(), "b5_og_network_subsets", a.min_free_mb)          # 0.7.3: orthogroup-run check, Pfam accession check, memory stop
    for name in ([a.family] if a.family else B2.default_families()):
        if not os.path.isfile(os.path.join(CODE, "fixtures", B2.FAMILIES[name]["fix"], "domains.cut.tsv")):
            sys.exit(f"STOPPED: the frozen cut of family {name} is not complete (domains.cut.tsv not found in fixtures/{B2.FAMILIES[name]['fix']}): run the cut_* steps with --family {name} first. Nothing was written.")
        N, s, table = run(name, domain_classes=a.domain_classes, max_sequences=a.max_sequences, flagged=a.flagged, pipeline=OV)
        print(name, json.dumps({k: s[k] for k in ("seconds", "nodes", "NEG_floors", "edges", "missing_members", "pair_proposals", "split_proposals", "revised_changes", "groups_in_no_tree")}, indent=1))
        for r in s["subsets"]:
            print("  ", r["subset_id"], "P" + r["priority"][:1], r["T1_17taxa"], r["T1_13taxa"], f"A {r['T1_A']} B {r['T1_B']} C {r['T1_C']} reduced {r['n_reduced_tierC']}", "|", r["architecture_classes"][:90], "|", r["revised_groups"][:80])


if __name__ == "__main__":
    main()

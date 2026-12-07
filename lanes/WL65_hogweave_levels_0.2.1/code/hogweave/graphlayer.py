"""Bridge to the existing packages (all imported read-only, nothing patched):
  L08 gfcgraph  : graph of the family (b2_family_repertoire.build_family), views, R4 loci, locus_match edges, R5 components
  L19 gfcrank   : rank-first locus caller (sensitivity only; AD042 open)
  L22 fc10      : neighbour window from supported one-to-one pairs (data._partner_window), regions and locus pairs (crosswalk)
The md5 of every imported file is recorded (L08 and L22 are being edited by other workers on 2026-12-01).
"""
import dataclasses, os, sys
from .tables import md5, read_tsv
from .universe import integrity_class

WL = r"F:\data\_WL_GFC_SD_closure_2026-11-29"
L08_CODE = os.path.join(WL, "L08_copy_catalogue_hog_graph", "code")
L19_CODE = os.path.join(WL, "L19_FC04_rank_first_clusters", "code")
L22_CODE = os.path.join(WL, "L22_FC10_microsynteny_hog_glyphs", "code")
W32 = r"F:\data\manuscript_ready\_worklines_2026-11-26\W32_GENESPACE_all_clusters\RESULTS"
W32_CLUSTERS = os.path.join(W32, "W32_clusters_all_2026-11-27.tsv")
W32_PAIRS = os.path.join(W32, "W32_cluster_pairs_all_2026-11-27.tsv")
GENE_CACHE = os.environ.get("HOGWEAVE_GENE_CACHE", r"D:\_WL_NLR_HOGweave_EDF_2026-12-07\work\gene_cache")          # 0.2.0: own cache folder (0.1.1 wrote into the L35 data folder)
OTO_TYPE = "oto_neighbour_window"          # PROPOSAL: new positional evidence type (neighbours only; never family copies or groups)
W32_TYPES = {"B_support": "genespace_collinearity", "C1_support": "whole_genome_alignment", "C2_support": "flank_kmer_anchor"}
GAP_BP = 500_000                            # legacy M047 gap of record in the text
MIN_MEMBERS = (3, 5)                        # AD043: report both
RANK_GAPS = (1, 2, 3)                       # AD042 open: sensitivity only
LEAD_MIN = 3                                # a locus leads a neighbour-window search from this many copies (L22 REGION_MIN)
GENESPACE_NOTE = ("GENESPACE positional layer = the 5-genome run as it was run, on ORTHOGROUPS (author decision 2026-12-01: no rerun); "
                  "it is never a HOG-based layer; HOGs are read downstream from the B4 tables")
_PINNED = [os.path.join(L08_CODE, "gfcgraph", f) for f in ("views.py", "layers.py", "model.py", "settings.py", "copies.py", "__init__.py")] + \
          [os.path.join(L08_CODE, "validation", "b2_family_repertoire.py")] + \
          [os.path.join(L19_CODE, "gfcrank", f) for f in ("caller.py", "plug.py", "ranks.py")] + \
          [os.path.join(L22_CODE, "fc10", f) for f in ("data.py", "config.py")]


class Deps:
    pass


def deps():
    """import the three packages; -> namespace with G (gfcgraph), B2, RK (gfcrank), FD (fc10.data), FC (fc10.config), pins"""
    sys.dont_write_bytecode = True
    for p in (L22_CODE, L19_CODE, os.path.join(L08_CODE, "validation"), L08_CODE):
        if p not in sys.path:
            sys.path.insert(0, p)
    d = Deps()
    import gfcgraph as G
    import b2_family_repertoire as B2
    import gfcrank as RK
    from gfcrank import caller as RKC, ranks as RKR
    from fc10 import data as FD, config as FC
    d.G, d.B2, d.RK, d.RKC, d.RKR, d.FD, d.FC = G, B2, RK, RKC, RKR, FD, FC
    d.pins = {os.path.relpath(p, WL): md5(p, 12) for p in _PINNED if os.path.exists(p)}
    d.versions = dict(gfcgraph=getattr(G, "__version__", "?"), fc10=getattr(FC, "VERSION", "?"))
    return d


def broad_label(fam):
    return f"{fam}_BROAD"


def build_graph(D, fam, copies, info):
    """graph of the family + the broad label of this lane (so that copies without a catalogue label are not lost) + the B4
    groups of the named run as an R3 scheme of the in-memory graph. The graph on disk and the L08 code are not touched."""
    G, B2 = D.G, D.B2
    fix = os.path.join(L08_CODE, "fixtures", B2.FAMILIES[fam]["fix"])
    g, crec, ga = B2.build_family(fam, fix)
    missing = [c["copy_id"] for c in copies if c["copy_id"] not in g.nodes]
    info["graph"] = dict(fixture=fix, n_graph_copies=len(g.nodes_of("copy")), n_table_copies=len(copies), table_copies_not_in_graph=len(missing),
                         graph_copies_not_in_table=len(set(g.nodes_of("copy")) - {c["copy_id"] for c in copies}), catalogue_digest=G.catalogue_digest(g) if hasattr(G, "catalogue_digest") else "")
    if missing:
        raise ValueError(f"{len(missing)} copies of the B4 table are not copies of the graph built from the frozen cut (e.g. {missing[:3]}): "
                         "the table and the cut are different catalogue versions {data version}")
    for c in copies:
        a = g.nodes[c["copy_id"]]
        c["integrity"] = integrity_class(c["copy_class"], a.get("integrity"))
        c["graph_excluded"] = bool(a["excluded"])
    uni = [c for c in copies if c["in_universe"] and not c["rejected"]]
    n = G.add_memberships(g, [dict(label_id=broad_label(fam), hap=c["hap"], id=c["copy_id"], rule="L35 universe: non-excluded copy, membership supported or candidate") for c in uni], "L35")
    if n != len(uni):
        raise ValueError(f"broad label given to {n} of {len(uni)} universe copies")
    scheme = f"B4|{info['run_name']}|{copies[0]['level'] if copies else 'N12'}"
    grp = {}
    for c in copies:
        if c["hog"] and not c["excluded"]:
            grp[c["hog"]] = c["hog_kind"] or "hog"
    G.add_hogs(g, scheme, [dict(hap=c["hap"], id=c["copy_id"], hog=c["hog"]) for c in copies if c["hog"] and not c["excluded"]],
               groups=[dict(hog=h, kind=k, level=copies[0]["level"]) for h, k in sorted(grp.items())],
               meta=dict(method=f"groups read from B4_end_to_end of run folder {info['run_name']} (label {info.get('label', 'CHECK')})", level=copies[0]["level"] if copies else ""), source="L35")
    g.settings["positional_evidence_types"] = list(g.settings["positional_evidence_types"]) + [OTO_TYPE]
    info["r3_scheme_in_graph"] = scheme
    return g, scheme


def rank_index(D, fam, g=None):
    """genome-wide rank index over the LiftOn protein-coding genes of both haplotypes (ids = '<hap>:<gene id>' = the copy ids of
    annotated copies), masked intervals not ranked. Family copies without a model are positioned between ranks by gfcrank.
    A gene that is a copy of the graph g takes the COORDINATES OF THE COPY (a copy span is the union of its core evidence and can
    differ from the gene span of the GFF; member order and rank order must come from one coordinate set)."""
    p = D.FC.paths(fam, overrides={"gene_cache": GENE_CACHE}); genes = []; moved = 0
    for hap in ("Gar", "Mac"):
        d = D.FD.load_genes(p, hap)
        for r in d.itertuples():
            gid = f"{hap}:{r.gid}"; ch, s, e = r.chrom, int(r.start), int(r.end)
            a = g.nodes.get(gid) if g is not None else None
            if a is not None and a.get("type") == "copy" and (a["chrom"], a["start"], a["end"]) != (ch, s, e):
                ch, s, e = a["chrom"], a["start"], a["end"]; moved += 1
            genes.append(dict(hap=hap, chrom=ch, start=s, end=e, strand=r.strand, gene_id=gid))
    excl = [(ch, s, e, f"masked {hap} {ch}:{s}-{e}") for hap, ch, s, e in D.FC.MASKED]
    rows = D.RKR.build_rank_table(genes, lane="lifton_protein_coding_genome_wide", excluded_intervals=excl, annotation_version=os.path.basename(p["genes_Gar"]))
    return D.RKR.RankIndex(rows), dict(n_genes=len(genes), n_ranked=sum(1 for r in rows if r["ranked"]), n_genes_with_copy_coordinates=moved, gff_Gar=p["genes_Gar"], gff_Mac=p["genes_Mac"])


def view_specs(D, fam, with_rank=True):
    """[(key, preset, rule text, min_members, View, full)] full = the view gets correspondence and the matrices; rank views = loci only"""
    P = D.G.view_presets("R1_label", [broad_label(fam)]); out = []
    for pname in ("inclusive", "conservative"):
        for mn in MIN_MEMBERS:
            v = dataclasses.replace(P[pname], name=f"L35_{fam}_{pname}_gap500kb_min{mn}", locus_source="gap_rule", locus_params={"max_gap_bp": GAP_BP, "min_members": mn}, context=False)
            out.append(dict(key=f"{pname}_gap500kb_min{mn}", preset=pname, rule=f"gap 500 kb >= {mn}", min_members=mn, view=v, full=True, rank_gap=None))
    if with_rank:
        for dr in RANK_GAPS:
            v = dataclasses.replace(P["inclusive"], name=f"L35_{fam}_inclusive_rank_dr{dr}_min3", locus_source="caller", locus_params=None, context=False)
            out.append(dict(key=f"inclusive_rank_dr{dr}_min3", preset="inclusive", rule=f"rank dr{dr} >= 3 (sensitivity)", min_members=3, view=v, full=False, rank_gap=dr))
    return out


def build_view(D, g, spec, index=None):
    if spec["rank_gap"] is not None:
        return D.G.build_view(g, spec["view"], locus_caller=D.RKC.rank_locus_caller(index, spec["rank_gap"], spec["min_members"], universe=spec["key"]))
    return D.G.build_view(g, spec["view"])


def broad_loci(D, g, vid, fam):
    """loci of the broad family universe of a view: [dict(locus, hap, chrom, start, end, kind, n_members)]"""
    lb = "LB|" + broad_label(fam)
    return sorted((dict(locus=l, **{k: g.nodes[l][k] for k in ("hap", "chrom", "start", "end", "kind", "n_members")}) for l in D.G.view_loci(g, vid) if g.nodes[l]["group"] == lb),
                  key=lambda a: (a["hap"], a["chrom"], a["start"]))


def _overlap(loci, hap, chrom, s, e, kinds=None):
    return [a for a in loci if a["hap"] == hap and a["chrom"] == chrom and a["end"] >= s and a["start"] <= e and (kinds is None or a["kind"] in kinds)]


def _interval(txt):
    ch, se = txt.rsplit(":", 1); s, e = se.split("-")
    return ch, int(s), int(e)


def w32_evidence(loci, labels, pairs_path=W32_PAIRS):
    """rows for add_locus_matches from the W32 pair table (pairs of the family's catalogue labels): one row per supported
    positional line (B = GENESPACE collinearity, C1 = whole-genome alignment, C2 = flank k-mer anchors) and per pair of
    CLUSTER loci of the view that overlap the two W32 cluster intervals. -> (rows, relations to non-cluster loci, log)"""
    rows, rel, log = [], [], dict(pairs_of_the_labels=0, pairs_with_a_cluster_locus_on_both_sides=0, pairs_without=0, pairs_hitting_several_loci=0)
    for r in read_tsv(pairs_path)[1]:
        if r["gfc_id"] not in labels:
            continue
        log["pairs_of_the_labels"] += 1
        (gc, gs, ge), (mc, ms, me) = _interval(r["Gar_locus"]), _interval(r["Mac_locus"])
        A, B = _overlap(loci, "Gar", gc, gs, ge), _overlap(loci, "Mac", mc, ms, me)
        Ac, Bc = [a for a in A if a["kind"] == "cluster"], [b for b in B if b["kind"] == "cluster"]
        types = [t for col, t in W32_TYPES.items() if r.get(col) == "True"]
        if not Ac or not Bc:
            log["pairs_without"] += 1
        else:
            log["pairs_with_a_cluster_locus_on_both_sides"] += 1; log["pairs_hitting_several_loci"] += len(Ac) * len(Bc) > 1
        try:
            orient = "reversed" if float(r.get("flank_rho", "")) < 0 else "forward"
        except ValueError:
            orient = "not measured"
        for a in Ac:
            for b in Bc:
                for t in types:
                    rows.append(dict(evidence_type=t, locus_a=a["locus"], locus_b=b["locus"], metric="W32_pair_class", value=f"{r['pair_id']}:{r['class']}",
                                     units=f"orientation={orient}", method_version="W32 step 03 (M126) pair table 2026-11-27; GENESPACE run on orthogroups",
                                     uncertainty="W32 interval overlaps several loci of the view" if len(Ac) * len(Bc) > 1 else ""))
        for a in A:
            for b in B:
                if (a["kind"] != "cluster" or b["kind"] != "cluster") and types:
                    rel.append(dict(locus_a=a["locus"], locus_b=b["locus"], source=f"W32 pair {r['pair_id']} ({r['class']})", evidence_types=types, orientation=orient))
    return rows, rel, log


INNER_REACH = 300_000                        # fc10.data._partner_window: pairs within this distance of the lead locus are its 'inner' pairs
INNER_MIN = 3                               # with fewer inner pairs _partner_window widens to the 1 Mb reach
WIDENED = "window_widened: unresolved"


def inner_pairs(oto, a, b, chrom, lo, hi, target_chrom):
    """number of supported one-to-one pairs within INNER_REACH of the lead locus whose partner lies on the window chromosome
    (the same selection as the 'inner' set of fc10.data._partner_window, recomputed here because the function does not return it)"""
    n = oto[(oto[f"{a}_chrom"] == chrom) & (oto[f"{a}_end"] > lo - INNER_REACH) & (oto[f"{a}_start"] < hi + INNER_REACH) & oto.supported & (oto[f"{b}_chrom"] == target_chrom)]
    return int(len(n))


def oto_evidence(D, loci, oto):
    """for every locus with >= LEAD_MIN copies, in both directions: the window of the other haplotype that holds the supported
    one-to-one partners of its NEIGHBOURS (fc10.data._partner_window: reach 1 Mb, >= 3 pairs; PROPOSAL of L22), then the CLUSTER
    loci of the view overlapping that window.
    GUARD (fix round 2026-12-01, verifier finding F3): when the lead locus has fewer than INNER_MIN supported pairs within
    +-300 kb, _partner_window widens to the 1 Mb reach and the window can reach an ADJACENT family locus. Such a window never
    gives a match by itself: the relation is returned in `rel` with kind 'window_widened: unresolved' (the cluster stays R)
    and becomes an edge only when W32 evidence joins the same two loci (`confirm_widened`).
    -> (rows, windows table, relations: to non-cluster loci and from widened windows)"""
    side = {"Gar": "gar", "Mac": "mac"}; rows, wins, rel = [], [], []
    for a in loci:
        if a["n_members"] < LEAD_MIN:
            continue
        other = "Mac" if a["hap"] == "Gar" else "Gar"
        w = D.FD._partner_window(oto, side[a["hap"]], side[other], a["chrom"], a["start"], a["end"])
        if w is None:
            wins.append(dict(lead_locus=a["locus"], lead_kind=a["kind"], lead_hap=a["hap"], window_hap=other, window_chrom="", window_start="", window_end="", reversed="",
                             n_neighbour_pairs=0, n_inner_pairs="", widened="", n_cluster_loci_in_window=0, n_other_loci_in_window=0,
                             state="no window: fewer than 3 supported one-to-one neighbour pairs within reach"))
            continue
        ni = inner_pairs(oto, side[a["hap"]], side[other], a["chrom"], a["start"], a["end"], w["chrom"]); wide = ni < INNER_MIN
        T = _overlap(loci, other, w["chrom"], w["start"], w["end"]); Tc = [b for b in T if b["kind"] == "cluster"]
        wins.append(dict(lead_locus=a["locus"], lead_kind=a["kind"], lead_hap=a["hap"], window_hap=other, window_chrom=w["chrom"], window_start=w["start"], window_end=w["end"],
                         reversed=w["reversed"], n_neighbour_pairs=w["n_neighbour_pairs"], n_inner_pairs=ni, widened=wide, n_cluster_loci_in_window=len(Tc), n_other_loci_in_window=len(T) - len(Tc),
                         state=(WIDENED + f" ({ni} pairs within 300 kb: window built from the 1 Mb reach; no match from this window alone)") if wide else
                         "window found; cluster locus inside" if Tc else "window found; no cluster locus of the family inside (NOT an absence: no callable-absence evidence)"))
        orient = "reversed" if w["reversed"] else "forward"
        for b in T:
            x, y = (a, b) if a["hap"] == "Gar" else (b, a)
            both = a["kind"] == "cluster" and b["kind"] == "cluster"
            if both and not wide:
                rows.append(dict(evidence_type=OTO_TYPE, locus_a=x["locus"], locus_b=y["locus"], metric=f"supported_one_to_one_neighbour_pairs_lead_{a['hap']}", value=w["n_neighbour_pairs"],
                                 units=f"orientation={orient}", method_version="fc10.data._partner_window (NEIGHBOUR_REACH 1 Mb, >= 3 pairs within 300 kb of the lead locus; PROPOSAL)",
                                 uncertainty="window holds several cluster loci" if len(Tc) > 1 else ""))
            else:
                rel.append(dict(locus_a=x["locus"], locus_b=y["locus"], source=f"one-to-one neighbour window led by {a['hap']} ({w['n_neighbour_pairs']} pairs, {ni} within 300 kb)", evidence_types=[OTO_TYPE],
                                orientation=orient, kind=WIDENED if wide else "relation to a locus below the cluster minimum", both_cluster=both, n_neighbour_pairs=w["n_neighbour_pairs"], lead_hap=a["hap"]))
    return rows, wins, rel


def confirm_widened(w32_rows, rel):
    """widened-window relations between two cluster loci that W32 positional evidence joins as well -> edge rows of the
    neighbour-window type (marked as confirmed by W32). Everything else stays a relation (unresolved)."""
    have = {(r["locus_a"], r["locus_b"]) for r in w32_rows}; out = []; seen = set()
    for r in rel:
        k = (r["locus_a"], r["locus_b"], r.get("lead_hap"))
        if r.get("kind") == WIDENED and r.get("both_cluster") and (r["locus_a"], r["locus_b"]) in have and k not in seen:
            seen.add(k)
            out.append(dict(evidence_type=OTO_TYPE, locus_a=r["locus_a"], locus_b=r["locus_b"], metric=f"supported_one_to_one_neighbour_pairs_lead_{r['lead_hap']}", value=r["n_neighbour_pairs"],
                            units=f"orientation={r['orientation']}", method_version="fc10.data._partner_window, WIDENED window (fewer than 3 pairs within 300 kb); kept because W32 evidence joins the same loci",
                            uncertainty="widened window, confirmed by W32 evidence"))
    return out


COMPONENT_SETS = {"all": None, "W32_only": sorted(W32_TYPES.values()), "oto_only": [OTO_TYPE]}


def add_correspondence(D, g, vid, rows):
    n = D.G.add_locus_matches(g, vid, rows, source="L35")
    comps = {cs: D.G.build_components(g, vid, cs, ev) for cs, ev in COMPONENT_SETS.items()}
    return n, comps


def member_rows(D, g, vid, fam, copies_by_id, component_set="all"):
    """member rows of the broad universe of a view (one per copy), joined to the copy record of the B4 table"""
    out = []
    for r in D.G.view_table(g, vid, component_set, roles=("member",)):
        if r["group"] != broad_label(fam):
            continue
        c = copies_by_id[r["copy_id"]]
        m = dict(c); m.update(locus=r["R4_locus"], locus_kind=r["R4_locus_kind"], locus_n_members=r["R4_n_members"], physical_locus=r["R4_physical_locus"],
                        rank_all=r["rank_all"], component=r["R5_component"], r5_state=r["R5_state"], view=vid, view_flags=r["view_flags"])
        out.append(m)
    return out


def label_rows(D, g, vid, fam):
    """member rows of the catalogue-label loci of the same view (label-only universes, for the acceptance check against W33 / L21)"""
    return [r for r in D.G.view_table(g, vid, "all", roles=("member",)) if r["group"] != broad_label(fam)]


def shapes(D, g, comps):
    out = {}
    for c in comps:
        out[g.nodes[c]["multiplicity"]] = out.get(g.nodes[c]["multiplicity"], 0) + 1
    return dict(sorted(out.items()))


def w32_crosswalk(D, loci, labels=None, clusters_path=W32_CLUSTERS):
    """locus id -> (W32 cluster ids by coordinates, n_hits). All catalogue labels unless labels is given."""
    b = [dict(id=r["cluster_id"], hap=r["hap"], chrom=r["chrom"], start=r["start"], end=r["end"]) for r in read_tsv(clusters_path)[1] if not labels or r["gfc_id"] in labels]
    out = {}
    for r in D.G.crosswalk_clusters([dict(id=a["locus"], hap=a["hap"], chrom=a["chrom"], start=a["start"], end=a["end"]) for a in loci], b):
        if r["id_b"]:
            out.setdefault(r["id_a"], []).append(r["id_b"])
    return {k: (sorted(v), len(v)) for k, v in out.items()}


def l22_pairs(D, fam, copies):
    """regions and locus pairs of L22 (fc10.data.regions / locus_pairs) on THIS universe (plotted = non-excluded, membership
    supported or candidate), for the crosswalk column and the region recount. -> (regions df, pairs df, oto df)"""
    import pandas as pd
    p = D.FC.paths(fam); oto = D.FD.load_oto(p)
    ann = pd.DataFrame([dict(copy_id=c["copy_id"], hap=c["hap"], chrom=c["chrom"], start=c["start"], end=c["end"], plotted=bool(c["in_universe"] and not c["rejected"])) for c in copies])
    reg = D.FD.regions(ann); pairs = D.FD.locus_pairs(p, ann, oto)
    return reg, pairs, oto, dict(oto_pairs=p["oto_pairs"], oto_md5=md5(p["oto_pairs"], 12), n_oto_pairs=len(oto), n_supported=int(oto.supported.sum()))

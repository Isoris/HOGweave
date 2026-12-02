"""B2: the workflow steps that precede tree building, for one pilot family, from its frozen cut (fixtures/family_<x>/).

  combined broad candidate repertoire -> physical copies (graph) -> evidence layers and membership state per copy ->
  tree-eligibility table -> export of the tree-input sets (17- and 13-taxon scopes) + manifest.

    python -B validation/b2_family_repertoire.py            both families, outputs to RESULTS\tree_inputs_TRIM_CTL_2026-11-29\
    python -B validation/b2_family_repertoire.py --no-outgroups --out DIR     catalogue haplotypes only (used by the tests)

Outgroup-taxon proteins are read in place (read-only) from the 17-species OrthoFinder inputs; everything else comes from the cut.
Numbers are method-validation counts on an unfrozen catalogue, not family counts.
"""
import argparse, csv, hashlib, json, os, re, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); sys.path.insert(0, CODE)
import gfcgraph as G
from gfcgraph.evidence import EvidenceRecord as ER
from gfcgraph.model import read_tsv, write_tsv
from gfcgraph import eligibility as E
from gfcgraph import families as FAMREG                 # 0.7.2 (L58): the family is a parameter; one definition file per family

LANE = os.path.dirname(CODE)
OUT = os.path.join(LANE, "RESULTS", "tree_inputs_TRIM_CTL_2026-11-29")
PANEL = r"F:\data\Siluriformes_comparative_v1.0\_panel_annotations_2026-10\orthofinder_inputs_v5_noX"
OG17 = r"F:\data\Siluriformes_comparative_v1.0\_orthofinder_galaxy_17sp_bins_2026-10-29\Orthogroups_global17.tsv"
L07 = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L07_multik_protein_matcher\code"
PROJECTED = ["Channallabes_apus", "Clarias_dussumieri", "Plotosus_lineatus", "Trichomycterus_rosablanca"]      # WL05 d2_common.PROJECTED (projected proteomes)
SPECIES_OF_HAP = {"Gar": "Clarias_gariepinus", "Mac": "Clarias_macrocephalus"}
OFG = r"F:\data\Siluriformes_comparative_v1.0\_hemizygous_arrays_2026-10-30\cache\of_genes_all.tsv"     # panel protein id -> gene and coordinates (read-only)
# SOURCE intervals of the two assembly duplicates (the excluded LG15 intervals are copies of them; names in the exclusion BED):
# a copy inside a source interval is ambiguous with its excluded twin (HOG.FC03.I087). 1-based inclusive.
SOURCE_INTERVALS = [("C_gar_LG03", 7360471, 9593293, "source of the excluded Gar LG15 copy"), ("C_mac_LG11", 861760, 1775243, "source of the excluded Mac LG15 inverted copy")]
_OFG = {}
# assembly of record since 2026-11-29: fClaHyb v1.0.2 (coordinates unchanged; both LG15 duplicate intervals are N). Its mask BED is the
# exclusion of record; the frozen cut holds the 31-Oct BED, which is 1 bp wider at the start of each interval (checked per run below).
GENOME_VERSION = "fClaHyb v1.0.2 (coordinates unchanged from v1.0 / v1.0.1; LG15 duplicate intervals masked); annotation v1.0 (LiftOn), BRAKER3 as cut"
MASK_V102 = r"D:\fClaHyb_v1.0.2_2026-11-29\MASK_INTERVALS_v1.0.2.bed"


def panel_gene(seq_id):
    """gene id and coordinates of a panel protein of a catalogue species (HOG.FC03.I095: a catalogue protein that is in no candidate
    table still has a physical position, which must be checked against the exclusion BED before it can be a tree input)"""
    if not _OFG and os.path.exists(OFG):
        with open(OFG, encoding="utf-8", newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                _OFG[r["id_v4"]] = r
    return _OFG.get(seq_id)


def pangene_pairs(fixture_dir):
    """(hap, gene) pairs Gar x Mac that share a pgID in the Gar-referenced GENESPACE pangene table (cut_pangenes.py) -> list of
    ((hap_a, gene_a), (hap_b, gene_b), pgID, flags). Empty when the cut is absent."""
    p = os.path.join(fixture_dir, "genespace_pangenes_Garref.cut.tsv"); pg = {}; out = []
    if os.path.exists(p):
        for r in read_tsv(p):
            pg.setdefault(r["pgID"], []).append(r)
        for k, v in sorted(pg.items()):
            for a in v:
                for b in v:
                    if a["hap"] == "Gar" and b["hap"] == "Mac":
                        out.append((("Gar", a["gene_id"]), ("Mac", b["gene_id"]), k, f"{a['flag']}/{b['flag']}"))
    return out


def read_bed(path):
    out = []
    with open(path, encoding="utf-8") as f:
        for l in f:
            c = l.rstrip("\n").split("\t")
            if not l.startswith("#") and len(c) >= 3:
                out.append((c[0], int(c[1]), int(c[2]), c[3] if len(c) > 3 else ""))
    return out


def in_bed(bed, chrom, start, end):
    """1-based inclusive gene span against 0-based half-open BED intervals: names of the intervals overlapped"""
    return [n for c, s, e, n in bed if c == chrom and int(start) - 1 < e and int(end) > s]


def mask_check(rows, cut_bed):
    """the exclusion BED of the frozen cut against the v1.0.2 mask BED: same copies excluded under both? (manifest entry)"""
    if not os.path.exists(MASK_V102):
        return dict(path=MASK_V102, state="not found: the BED of the cut was used alone")
    a, b = read_bed(cut_bed), read_bed(MASK_V102); diff = []
    for r in rows:
        if r.get("catalogue") and r.get("chrom") and r.get("start") not in ("", None):
            if bool(in_bed(a, r["chrom"], r["start"], r["end"])) != bool(in_bed(b, r["chrom"], r["start"], r["end"])):
                diff.append(r.get("copy_id") or r["seq_id"])
    return dict(path=MASK_V102, md5=_md5(MASK_V102), intervals=[list(x) for x in b], intervals_of_the_cut=[list(x) for x in a],
                copies_excluded_under_one_bed_only=sorted(diff), state="same copies excluded under both BED files" if not diff else "DIFFERENT exclusion: see the list")


def in_source_interval(chrom, start, end):
    return [n for c, s, e, n in SOURCE_INTERVALS if c == chrom and int(start) <= e and int(end) >= s]
# 0.7.2 (L58): FAMILIES is the live family registry (code/families/<ID>.family.json), no longer a literal of two names. Each value
# still answers ["fix"] and ["unit_labels"] (readers: L35 hogweave, b4, b5). A command without --family loops over default_families()
# (in_default_runs: true = TRIM, CTL); a PROPOSAL family such as NLR runs only when named.
FAMILIES = FAMREG.registry()


def default_families():
    return FAMREG.default_ids()


def out_dir(name):
    """RESULTS/tree_inputs_<tag of the family definition> (TRIM / CTL: the folder OUT above, as before)"""
    return FAMREG.results_dir(name, "tree_inputs")


def flagged_of(sources):
    """ids of the flagged classes named in an L13 'sources' text, and whether EVERY token of it is such a token"""
    toks = [t.strip() for t in sources.split(" | ") if t.strip()]; fl = [t[len("flagged class "):].split(" ")[0] for t in toks if t.startswith("flagged class ")]
    return sorted(set(fl)), bool(toks) and len(fl) == len(toks)


def _md5(path):
    with open(path, "rb") as f:
        return hashlib.md5(f.read()).hexdigest()


def fasta(path):
    out, k = {}, None
    with open(path, encoding="utf-8") as f:
        for l in f:
            if l[0] == ">":
                k = l[1:].split()[0]; out[k] = []
            elif k:
                out[k].append(l.strip())
    return {k: "".join(v) for k, v in out.items()}


def layers_of(sources, unit_labels):
    """evidence layers from the L13 'sources' text (one token per source, separated by ' | ')"""
    L = set(); only_window = True
    for tok in [t.strip() for t in sources.split(" | ") if t.strip()]:
        if tok.startswith("flagged class "):                # 0.7.2 (L58): a flagged class of the family definition (e.g. NLR immune_catalogue_only): a layer of its own, never 'label'
            L.add("flagged_class"); only_window = False
        elif tok.startswith(("W33 crosswalk", "W33 genome member", "W33 TRIM union")):
            lab = re.findall(r"GFC\d+", tok); L.add("label" if (not lab or set(lab) & set(unit_labels)) else "related_label"); only_window = False
        elif tok.startswith("run-1 orthogroup"):
            L.add("orthogroup_17sp"); only_window = False
        elif tok.startswith("GENESPACE orthogroup"):
            L.add("orthogroup_genespace"); only_window = False
        elif tok.startswith("Pfam screen"):
            L.add("domain"); only_window = False
        elif tok.startswith("W38"):
            L.add("alignment_route")
            if "not counted" not in tok:
                only_window = False
        elif tok.startswith("inversion-chapter"):
            L.add("local_tree_tip"); only_window = False
        elif tok.startswith("WL06 H1"):
            L.add("alignment_route")
            if "MISSED_INTACT" in tok or "MISSED_DISRUPTED" in tok:
                only_window = False
        else:
            L.add("other"); only_window = False
    return L, (only_window and bool(L))


def build_family(name, fixture_dir, flagged=None, canonical_anchor=None, pipeline=None):
    """-> (graph, candidate records). Every candidate record of every source becomes evidence; nothing is dropped.
    0.7.5 (L64 fix round, F2): `pipeline` = overrides of the explicit pipeline settings (FAMREG.PIPELINE_DEFAULTS < block
    pipeline_settings of the definition file < this dict); `canonical_anchor` ('on' / 'off' / bool) is the same override for the one
    switch settings['canonical_model_anchor'] of the copy builder (copies.py rule g). None = the definition file; a definition
    without the block (TRIM, CTL) builds exactly as gfcgraph 0.7.3. The status of the family is not read.
    0.7.2 (L58): `flagged` = setting of the flagged classes of the family definition (None = its defaults; 'in' / 'out' / {class: 'in' | 'out'}).
    A candidate row whose ONLY sources are flagged-class tokens of classes set 'out' is left out and counted (graph meta
    'flagged_classes'); every other row is kept and carries its classes. A family without flagged classes is not affected."""
    F = FAMILIES[name]; p = lambda n: os.path.join(fixture_dir, n); ORIGIN = F["l13"]["origin_label"]
    SW = FAMREG.resolve_switches(F, flagged=flagged, canonical_anchor=canonical_anchor, pipeline=pipeline); left_out = {}
    cand = read_tsv(p("L13_candidates.cut.tsv")); extra = read_tsv(p("additional_candidates.cut.tsv")); h1 = read_tsv(p("WL06_H1_missed_copies.cut.tsv"))
    recs = []
    for h in ("Gar", "Mac"):
        recs += G.load_gff_models(p(f"{h}.lifton.cut.gff3"), h, "lifton", "gene_model")
        recs += G.load_gff_models(p(f"{h}.braker3.cut.gff3"), h, "braker3", "de_novo_model")
    crec = []            # candidate records (one per source row) with their own id
    if SW["flagged"]:
        cand_all = cand; cand = []
        for r in cand_all:
            fl, only = flagged_of(r["sources"])
            if only and all(SW["flagged"].get(k) == "out" for k in fl):
                for k in fl:
                    left_out.setdefault(k, []).append(f"{r['hap']}:{r['copy_id']}")
                continue
            cand.append(r)
    for i, r in enumerate(cand):
        rid = f"L13|{r['hap']}|{r['copy_id']}"
        if r["copy_kind"] != "annotated LiftOn gene":
            kind = "pseudogene_record" if r["copy_kind"] == "pseudogene record" else "candidate"
            recs.append(ER("lifton_pseudogene" if kind == "pseudogene_record" else "candidate", rid, r["hap"], r["chrom"], int(r["start"]), int(r["end"]), ".", kind,
                           attrs={"copy_class": r["copy_kind"]}))
        crec.append(dict(record=rid, hap=r["hap"], gene_id=r["copy_id"] if r["copy_kind"] == "annotated LiftOn gene" else "", sources=r["sources"], row=r, origin=ORIGIN))
    genes_gff = {(x.hap, x.parent) for x in recs if x.source == "lifton"}
    for r in extra:
        crec.append(dict(record=f"ADD|{r['hap']}|{r['gene_id']}|{r['label']}", hap=r["hap"], gene_id=r["gene_id"] if (r["hap"], r["gene_id"]) in genes_gff else "",
                         sources=r["source"], row=dict(copy_kind="annotated LiftOn gene" if (r["hap"], r["gene_id"]) in genes_gff else "not in the current LiftOn protein-coding set"),
                         origin="additional candidate (L12)", missing=(r["hap"], r["gene_id"]) not in genes_gff))
    for i, r in enumerate(h1):
        if r["genome"] not in SPECIES_OF_HAP:          # H1 also searched sister genomes (C. fuscus, C. apus): not copies of this catalogue
            continue
        rid = f"H1|{r['genome']}|{r['chrom']}:{r['start']}-{r['end']}"
        if any(c["record"] == rid for c in crec):
            continue
        recs.append(ER("wl06_h1", rid, r["genome"], r["chrom"], int(float(r["start"])), int(float(r["end"])), r["strand"] if r["strand"] in "+-" else ".", "candidate",
                       attrs={"copy_class": "unannotated candidate", "integrity": r["ORF_STATUS"]}))
        crec.append(dict(record=rid, hap=r["genome"], gene_id="", sources=f"WL06 H1 missed copy {r['CLASS']} (identity {r['identity']}, qcov {r['qcov']}, methods {r['N_METHODS']})",
                         row=dict(copy_kind="unannotated candidate"), origin="WL06 H1 merge_missed_copies"))
    S = G.make_settings(dict({"id_anchor_order": ["lifton", "lifton_pseudogene", "braker3", "wl06_h1", "candidate"]}, **({"canonical_model_anchor": True} if SW["canonical_anchor"] else {})))       # the key is named only when ON: the settings block of an OFF build is the one of before
    g = G.Graph(S, dict(name=f"{name}_candidate_repertoire", status="PROVISIONAL", genome_version=GENOME_VERSION, schema=G.SCHEMA_VERSION))
    if SW["flagged"]:
        g.meta["flagged_classes"] = dict(setting=SW["flagged"], rows_left_out={k: sorted(v) for k, v in left_out.items()}, note=FAMREG.PROPOSAL_NOTE)
    bed = G.load_bed(p("exclusion.bed")); g.meta["exclusion_bed"] = {"path": p("exclusion.bed"), "intervals": len(bed)}
    G.build_copies(g, recs, bed)
    mem = read_tsv(p("membership_genome.cut.tsv"))
    G.add_memberships(g, [dict(label_id=r["gfc_id"], hap=r["hap"], id=r["gid"], rule=r["rule"]) for r in mem], "M046 membership_genome (W33)")
    ga = {(r["hap"], r["gid"]): r for r in read_tsv(p("genes_all.cut.tsv"))}
    G.add_orthogroups(g, "of17", [(h, gid, og) for (h, gid), r in ga.items() for og in r["og"].replace(",", ";").split(";") if og.strip()], "17-species OrthoFinder (W33 genes_all)")
    G.add_orthogroups(g, "genespace", [(r["hap"], r["copy_id"], r["OG_run2_GENESPACE"]) for r in cand if r["copy_kind"] == "annotated LiftOn gene" and r["OG_run2_GENESPACE"]], "GENESPACE OrthoFinder (L13 table)")
    ann = [r for r in cand if r["copy_kind"] == "annotated LiftOn gene"]
    G.add_hogs(g, "OF7_N2", [dict(hap=r["hap"], id=r["copy_id"], hog=r["HOG_N2_OrthoFinder_7sp_DendroBLAST"]) for r in ann if r["HOG_N2_OrthoFinder_7sp_DendroBLAST"]],
               meta={"method": "OrthoFinder N-level HOG, 7-species DendroBLAST run, N2 = Clarias ancestor (independent comparison)", "level": "N2"}, source=ORIGIN)
    G.add_hogs(g, "DB17_N8_derived", [dict(hap=r["hap"], id=r["copy_id"], hog=r["group_DendroBLAST_N8_derived"]) for r in ann if r["group_DendroBLAST_N8_derived"]],
               meta={"method": "17-species DendroBLAST duplications cut at N8 by script 15 (historical comparison; NOT an OrthoFinder N-level HOG)", "level": "N8"}, source=ORIGIN)
    ml = {}
    for r in ann:
        for tok in [t for t in r["group_ML_build1_N12"].split(";") if ":" in t]:
            slug, grp = tok.split(":", 1); ml.setdefault(slug, []).append(dict(hap=r["hap"], id=r["copy_id"], hog=grp))
    for slug in sorted(ml):
        G.add_hogs(g, f"ML_b1_script25:{slug}", ml[slug], meta={"method": "build-1 ML tree, scripts 21 + 25 (sh80 c0.5), cut at N12 (historical comparison)", "level": "N12", "tree_id": slug}, source=ORIGIN)
    return g, crec, ga


def run_family(name, fixture_dir, out_dir, outgroups=True, multik=True, flagged=None, canonical_anchor=None, pipeline=None):
    F = FAMILIES[name]; g, crec, ga = build_family(name, fixture_dir, flagged, canonical_anchor, pipeline); N = g.nodes; p = lambda n: os.path.join(fixture_dir, n)
    HAS_FLAGGED = bool(F.get("flagged_classes")); CANON = bool(g.settings.get("canonical_model_anchor"))
    SWP = FAMREG.resolve_switches(F, flagged=flagged, canonical_anchor=canonical_anchor, pipeline=pipeline); PS = SWP["pipeline"]; NONLEGACY = FAMREG.pipeline_differs(PS)          # 0.7.5 (F2): explicit settings; {} = the settings of 0.7.3
    g.pipeline_settings = dict(PS)                                             # read by b5 / b4 (attribute, not graph meta: the manifests of a default run keep their keys)
    # 0.7.4 (L64, FIX 3): rows carry the exclusion names of the catalogue (BED interval names, 'rule:long_spliced_alignment (...)') when the
    # family is not of record or the canonical anchor is on; eligibility / subsets then NAME the rule that excluded a row. Rows of a family of
    # record built as before do not carry them and keep the wording of the record ('copy in an excluded assembly interval' for every excluded row).
    NAMED = PS["exclusion_reason_rule"] == "named_per_rule"          # 0.7.5 (F2): an explicit setting (0.7.4: status != of_record or the switch on)
    fam_dom = sorted(set(re.findall(r"PF\d{5}", " ".join(c["sources"] for c in crec if "Pfam screen" in c["sources"]))))
    pid = {(r["hap"], r["gene_id"]): r for r in read_tsv(p("protein_ids.cut.tsv"))}; prot = fasta(p("proteins.cut.faa"))
    leaf = {}
    for r in read_tsv(p("L12_leaf_resolution.cut.tsv")):
        leaf.setdefault((r["hap"], r["gene_id"]), set()).add(r["tree_id"].replace("|" + r["tree_id"].split("|")[-1], ""))
    # ---- candidate record -> physical copy
    by_copy = {}; rec_rows = []
    for c in crec:
        if c["gene_id"]:
            cid = g.resolve(c["hap"], c["gene_id"]); role = "core" if cid else ""
        else:
            ev = f"EV|{c['hap']}|{'lifton_pseudogene' if c['row'].get('copy_kind') == 'pseudogene record' else 'wl06_h1' if c['record'].startswith('H1|') else 'candidate'}|{c['record']}"
            core = g.targets(ev, "evidence_of") if ev in N else []; alt = g.edges_of("alt_model_of", src=ev) if ev in N else []
            cid = core[0] if core else ""; role = "core" if core else (";".join(sorted({e["role"] for e in alt})) if alt else "")
            c["linked_to"] = sorted(e["dst"] for e in alt)
        c["copy_id"] = cid or ""; c["role"] = role
        if cid:
            by_copy.setdefault(cid, []).append(c)
    # a physical copy for the candidate label of the family: every candidate copy, eligible edge only when supported
    lab = f"CAND_{name}"; g.add_node("LB|" + lab, "label", label_id=lab, label_name=f"{name} broad candidate repertoire (not a membership statement)")
    copies = {}
    for cid, cs in sorted(by_copy.items()):
        L = set(); win = True
        for c in cs:
            l, w = layers_of(c["sources"], F["unit_labels"]); L |= l; win = win and w
        a = N[cid]; gene = a["gene_ids"][0] if a["gene_ids"] else ""
        if (a["hap"], gene) in leaf:
            L.add("tree_leaf")
        if "braker3" in a["sources"] or "braker3" in a["linked_sources"]:
            L.add("de_novo_model")
        state, why = E.membership_state(L - {"de_novo_model", "tree_leaf"} if L - {"de_novo_model", "tree_leaf"} else L, win)
        g.add_edge("member_of_label", cid, "LB|" + lab, evkey="candidate repertoire", evidence_source="; ".join(sorted(L)), eligible=state == "supported",
                   uncertainty="" if state == "supported" else f"{state}: {why}")
        copies[cid] = dict(layers=sorted(L), state=state, reason=why, gene=gene, records=cs)
    view = G.build_view(g, G.View(f"{name}_candidates", "R1_label", scope_labels=[lab], include_ineligible_membership=True))
    vt = [r for r in G.view_table(g, view, roles=("member",)) if r["group"] == lab]; big = {}
    for r in vt:
        if r["R4_locus_kind"] == "cluster":
            big[r["hap"]] = max(big.get(r["hap"], ("", 0)), (r["R4_locus"], r["R4_n_members"]), key=lambda t: t[1])
    loc = {r["copy_id"]: ("largest cluster" if big.get(r["hap"], ("",))[0] == r["R4_locus"] else "other cluster" if r["R4_locus_kind"] == "cluster" else "dispersed (" + r["R4_locus_kind"] + ")", r) for r in vt}
    G.gate(g)
    # ---- one row per candidate copy (catalogue haplotypes)
    rows = []
    for cid, c in sorted(copies.items()):
        a = N[cid]; gene = c["gene"]; pr = pid.get((a["hap"], gene)); seq = prot.get(pr["panel_protein_id"], "") if pr else ""
        gr = ga.get((a["hap"], gene), {}); r13 = next((x["row"] for x in c["records"] if x["origin"].startswith("L13")), {})
        rows.append(dict(seq_id=pr["panel_protein_id"] if pr else f"no_protein|{cid}", copy_id=cid, species=SPECIES_OF_HAP[a["hap"]], catalogue=True, hap=a["hap"], sequence=seq,
                         source="LiftOn panel protein (17-species OrthoFinder input set: " + pr["set"] + ")" if pr else "no protein in the panel",
                         excluded=a["excluded"], copy_class=a["copy_class"], flags=a["flags"], domains=[d for d in gr.get("pfam", "").split(";") if d] if gr.get("pfam") else None,
                         membership_state=c["state"], membership_reason=c["reason"], layers=c["layers"], location=loc.get(cid, ("not in the candidate view",))[0],
                         orthogroup=";".join(sorted({N[x]["og_id"] for x in g.targets(cid, "in_orthogroup") if N[x]["run"] == "of17"})), duplicate_of="", isoform_of="",
                         chrom=a["chrom"], start=a["start"], end=a["end"], strand=a["strand"], gene_id=gene, description=gr.get("desc", r13.get("gene_desc", "")),
                         extra_copy=gr.get("ncopy", "") == "True", n_sources=a["n_sources"], sources_of_copy=a["sources"], linked_sources=a["linked_sources"],
                         agreement_class=a["agreement_class"], n_candidate_records=len(c["records"]), candidate_origins=sorted({x["origin"] for x in c["records"]}),
                         candidate_record_sources=[f"{x['origin']}: {x['sources']}" for x in c["records"]],       # 2026-12-01: source text of every candidate row of this copy, verbatim (per-copy discovery pass-through; in no table of this script)
                         leaf_of_existing_trees=sorted(leaf.get((a["hap"], gene), [])), og_genespace=r13.get("OG_run2_GENESPACE", ""), hog_7sp_N2=r13.get("HOG_N2_OrthoFinder_7sp_DendroBLAST", ""),
                         group_DB17_N8=r13.get("group_DendroBLAST_N8_derived", ""), group_ML_build1=r13.get("group_ML_build1_N12", ""),
                         braker3_overlapping=r13.get("BRAKER3_genes_overlapping", ""), braker3_spans_2plus_copies=r13.get("BRAKER3_model_spanning_2plus_copies", "")))
        if NAMED:
            rows[-1]["exclusion_names"] = list(a["exclusion_names"])
        if HAS_FLAGGED:                           # 0.7.2 (L58): column only for a family whose definition has flagged classes (TRIM / CTL tables unchanged)
            rows[-1]["flagged_class"] = ";".join(sorted({k for x in c["records"] for k in flagged_of(x["sources"])[0]}))
    # candidate records that did not become a copy of their own: kept as rows with the reason
    seen_rec = set()
    for c in crec:
        if c.get("missing"):
            rows.append(dict(seq_id=c["record"], copy_id="", species=SPECIES_OF_HAP[c["hap"]], catalogue=True, hap=c["hap"], sequence="", source=c["origin"], excluded=False,
                             copy_class="gene id not in the current LiftOn protein-coding set", flags=[], domains=None, membership_state="candidate", membership_reason=c["sources"],
                             layers=[], location="", orthogroup="", duplicate_of="", isoform_of=""))
        elif not c["copy_id"]:
            rows.append(dict(seq_id=c["record"], copy_id=";".join(c.get("linked_to", [])), species=SPECIES_OF_HAP[c["hap"]], catalogue=True, hap=c["hap"], sequence="", source=c["origin"],
                             excluded=False, copy_class="candidate window that spans or lies inside other copies (" + (c["role"] or "not placed") + ")", flags=[], domains=None,
                             membership_state="rejected" if "not counted" in c["sources"] else "candidate", membership_reason=c["sources"][:200], layers=[], location="", orthogroup="",
                             duplicate_of="", isoform_of="", note="linked evidence of the copies named in copy_id; not a copy of its own"))
        elif not c["gene_id"] and N[c["copy_id"]]["gene_ids"]:
            key = (c["record"]); seen_rec.add(key)
            rows.append(dict(seq_id=c["record"], copy_id=c["copy_id"], species=SPECIES_OF_HAP[c["hap"]], catalogue=True, hap=c["hap"], sequence="", source=c["origin"], excluded=N[c["copy_id"]]["excluded"],
                             copy_class="candidate record merged into an annotated copy", flags=[], domains=None, membership_state=copies[c["copy_id"]]["state"], membership_reason="same physical copy",
                             layers=[], location="", orthogroup="", duplicate_of=N[c["copy_id"]]["gene_ids"][0], isoform_of=""))
            if NAMED:
                rows[-1]["exclusion_names"] = list(N[c["copy_id"]]["exclusion_names"])
    # ---- outgroup-taxon sequences: panel proteins of the orthogroups that hold a supported candidate
    n_og = 0
    if outgroups:
        ogs = sorted({o for r in rows if r.get("membership_state") == "supported" and r.get("sequence") and not r["excluded"] for o in r["orthogroup"].split(";") if o})
        n_og = len(ogs); want = set(ogs); have = {r["seq_id"] for r in rows}; seqs = {}
        with open(OG17, encoding="utf-8", newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r["Orthogroup"] not in want:
                    continue
                for sp, cell in r.items():
                    if sp == "Orthogroup" or not cell:
                        continue
                    for x in [y.strip() for y in cell.split(",") if y.strip()]:
                        if x in have:
                            continue
                        if sp not in seqs:
                            seqs[sp] = fasta(os.path.join(PANEL, sp + ".faa"))
                        cat = sp in SPECIES_OF_HAP.values(); hap_ = {v: k for k, v in SPECIES_OF_HAP.items()}.get(sp, ""); pos_ = {}; excl_ = False
                        if cat:                 # a catalogue gene absent from the candidate tables: find its gene and position, check the exclusion BED
                            pg = panel_gene(x)
                            if pg:
                                gid_ = pg["gid"].replace("gene-", "", 1); hit = in_bed(read_bed(p("exclusion.bed")), pg["chrom"], pg["start"], pg["end"])
                                pos_ = dict(copy_id=g.resolve(hap_, gid_) or "", gene_id=gid_, chrom=pg["chrom"], start=int(pg["start"]), end=int(pg["end"]), strand=pg["strand"], description=pg.get("desc", ""),
                                            position_check="gene and coordinates from of_genes_all.tsv; exclusion BED checked: " + ("inside " + ";".join(hit) if hit else "outside every excluded interval"))
                                excl_ = bool(hit) or bool(pos_["copy_id"] and N[pos_["copy_id"]]["excluded"])
                                if NAMED:
                                    pos_["exclusion_names"] = sorted(set(hit) | set(N[pos_["copy_id"]]["exclusion_names"] if pos_["copy_id"] else []))
                            else:
                                pos_ = dict(position_check="NOT CHECKED: no gene / coordinates found for this panel protein"); excl_ = True       # not a tree input until its position is known
                        rows.append(dict(dict(seq_id=x, copy_id="", species=sp, catalogue=cat, hap=hap_, sequence=seqs[sp].get(x, ""),
                                         source="17-species OrthoFinder input set (orthofinder_inputs_v5_noX)", excluded=excl_, copy_class="panel protein of a member orthogroup", flags=[], domains=None,
                                         membership_state="candidate" if cat else "outgroup", membership_reason="member of an orthogroup that holds a supported candidate" + (" (catalogue gene absent from the candidate tables: added at export)" if cat else ""),
                                         layers=["orthogroup_17sp"], location="", orthogroup=r["Orthogroup"], duplicate_of="", isoform_of=""), **pos_))
    # ---- raw multi-k similarity (L07 API; a similarity, never a membership decision)
    if multik and os.path.isdir(L07):
        sys.path.insert(0, L07)
        try:
            import aamultik
            sup = [r["sequence"] for r in rows if r.get("catalogue") and r["membership_state"] == "supported" and r["sequence"]]
            for r in rows:
                if r.get("catalogue") and r["sequence"] and r["membership_state"] != "supported":
                    r["multik_max_set_J4_to_supported"] = round(max((aamultik.legacy_j4_distinct_set(r["sequence"], s) for s in sup), default=0.0), 4)
        finally:
            sys.path.remove(L07)
    for r in rows:                              # HOG.FC03.I087: copy in the SOURCE interval of an assembly duplicate = ambiguous with its excluded twin (flag, not an exclusion)
        if r.get("catalogue") and r.get("chrom") and r.get("start") not in ("", None):
            src_ = in_source_interval(r["chrom"], r["start"], r["end"])
            if src_:
                r["flags"] = list(r.get("flags") or []) + ["homologous_source_ambiguous"]; r["source_interval"] = ";".join(src_)
                if r.get("copy_id") and r["copy_id"] in N and "homologous_source_ambiguous" not in N[r["copy_id"]]["flags"]:
                    N[r["copy_id"]]["flags"] = sorted(set(N[r["copy_id"]]["flags"]) | {"homologous_source_ambiguous"})
                    g.ledger("homologous_source_ambiguity").append(dict(copy_id=r["copy_id"], chrom=r["chrom"], start=r["start"], end=r["end"], source_interval=r["source_interval"],
                                                                        note="the excluded interval is a copy of this one: sequence-based evidence for this copy cannot be told from its excluded twin"))
    # 0.7.5 (F4, F1): optional eligibility rules, named only when a setting asks for them (the rules block of a default run is the one of before)
    xr = {}
    if PS["length_reference_min_aa"]:
        xr["reference_min_length_aa"] = PS["length_reference_min_aa"]
    if PS["long_model_tree_input"] == "exclude":
        xr["exclude_flag_prefixes"] = ["long_model_over_"]
    el, med, rules = E.tree_eligibility(rows, fam_dom, xr or None)
    scopes = {"17taxa": {r["species"] for r in el}, "13taxa": {r["species"] for r in el} - set(PROJECTED)}
    os.makedirs(out_dir, exist_ok=True)
    man = E.export_tree_inputs(el, out_dir, name, scopes, leaf_prefix="L")
    cat = [r for r in el if r.get("catalogue") and r.get("copy_id") and not r["seq_id"].startswith(("L13|", "H1|", "ADD|"))]
    ccols = ["copy_id", "hap", "chrom", "start", "end", "strand", "gene_id", "description", "copy_class", "agreement_class", "sources_of_copy", "linked_sources", "n_sources", "flags", "excluded",
             "extra_copy", "membership_state", "membership_reason", "layers", "domains", "orthogroup", "og_genespace", "hog_7sp_N2", "group_DB17_N8", "group_ML_build1", "leaf_of_existing_trees",
             "braker3_overlapping", "braker3_spans_2plus_copies", "multik_max_set_J4_to_supported", "location", "n_candidate_records", "candidate_origins", "seq_id", "length", "eligible", "tree_state", "reasons", "leaf_id", "source_interval"] + (["flagged_class"] if HAS_FLAGGED else [])
    write_tsv(os.path.join(out_dir, f"{name}_candidates.tsv"), cat, ccols,
              f"{name} broad candidate repertoire, one row per PHYSICAL COPY (Gar / Mac). PROVISIONAL method-validation table on an unfrozen catalogue: not family counts.\n"
              "membership_state = supported / candidate / rejected from the evidence layers; eligible = tree-input decision; nothing is deleted.")
    add = [r for r in cat if r["eligible"] and not r["leaf_of_existing_trees"]]
    write_tsv(os.path.join(out_dir, f"{name}_copies_added_by_a_rebuild.tsv"), add, ["copy_id", "hap", "chrom", "start", "end", "gene_id", "description", "membership_state", "location", "orthogroup", "length", "leaf_id"],
              f"{name}: eligible catalogue copies that are a leaf of NO existing family tree = what a rebuilt alignment and tree adds. PROVISIONAL.")
    count = lambda rs, k: {str(v): sum(1 for r in rs if str(r.get(k)) == str(v)) for v in sorted({str(r.get(k)) for r in rs})}
    by = lambda rs: {h: {s: sum(1 for r in rs if r["hap"] == h and r["membership_state"] == s) for s in ("supported", "candidate", "rejected")} for h in ("Gar", "Mac")}
    fused = [r for r in cat if "merge_split_ambiguous" in r["flags"]]
    extra = dict(family_domains_from_the_inventory_screen=fam_dom, median_length_of_supported_models=med, catalogue_copies=len(cat), catalogue_copies_by_state=by(cat),
                 catalogue_copies_eligible={h: sum(1 for r in cat if r["hap"] == h and r["eligible"]) for h in ("Gar", "Mac")},
                 catalogue_copies_by_class=count(cat, "copy_class"), catalogue_copies_by_location=count(cat, "location"), catalogue_copies_by_agreement=count(cat, "agreement_class"),
                 genome_version=GENOME_VERSION, mask_bed_of_record=mask_check(el, p("exclusion.bed")),
                 excluded_interval_copies=sorted(r["copy_id"] for r in cat if r["excluded"]), copies_flagged_merge_split_ambiguous=len(fused),
                 copies_flagged_homologous_source_ambiguous=sorted(r["copy_id"] or r["seq_id"] for r in el if "homologous_source_ambiguous" in (r.get("flags") or [])),
                 catalogue_panel_proteins_outside_the_candidate_tables=[dict(seq_id=r["seq_id"], gene_id=r.get("gene_id", ""), chrom=r.get("chrom", ""), start=r.get("start", ""), end=r.get("end", ""),
                                                                             excluded=r["excluded"], position_check=r.get("position_check", "")) for r in el if r.get("position_check")],
                 eligible_copies_not_in_any_existing_tree={h: sum(1 for r in add if r["hap"] == h) for h in ("Gar", "Mac")},
                 eligible_copies_in_an_existing_tree={h: sum(1 for r in cat if r["hap"] == h and r["eligible"] and r["leaf_of_existing_trees"]) for h in ("Gar", "Mac")},
                 orthogroups_of_supported_candidates=n_og, candidate_records_in=len(crec), candidate_records_by_origin=count(crec, "origin"),
                 graph=dict(copies=len(g.nodes_of("copy")), evidence=len(g.nodes_of("evidence")), digest=g.digest(), catalogue_digest=G.catalogue_digest(g)),
                 inputs={n: _md5(p(n)) for n in sorted(os.listdir(fixture_dir)) if os.path.isfile(p(n))},
                 outgroup_sources=dict(orthogroups=OG17, proteins=PANEL) if outgroups else "not read (catalogue haplotypes only)")
    if F["status"] != "of_record" or HAS_FLAGGED or CANON or NONLEGACY:   # 0.7.2 (L58): a PROPOSAL family carries its definition and switch values in the manifest (the manifests of TRIM / CTL keep their keys)
        extra["family_definition"] = dict(id=F["id"], status=F["status"], file=F["definition_file"], md5=F["definition_md5"], unit_labels=F["unit_labels"], orthogroup_run=F["orthogroups"]["run_id"],
                                          flagged_classes=g.meta.get("flagged_classes", {}), switches=SWP["report"], note=FAMREG.PROPOSAL_NOTE)
        extra["copy_builder"] = dict(canonical_model_anchor="on" if CANON else "off", detail=g.meta.get("canonical_model_anchor", {}),          # 0.7.4 (L64)
                                     copies_flagged_canonical_model_kept=sorted(r["copy_id"] for r in cat if "canonical_model_kept" in r["flags"]),
                                     copies_flagged_long_model=sorted(r["copy_id"] for r in cat if any(str(x).startswith("long_model_over_") for x in r["flags"])),
                                     exclusion_reasons="named per rule (rows carry the exclusion names of the catalogue)" if NAMED else "wording of the record")
        m0, n0, s0 = E.reference_median(rows, 0); m1, n1, s1 = E.reference_median(rows, PS["length_reference_min_aa"])          # 0.7.5 (F4): both values of the reference, once
        long_rows = [r for r in cat if any(str(x).startswith("long_model_over_") for x in r["flags"])]
        extra["pipeline_settings"] = dict(values=PS, source=SWP["pipeline_source"], differ_from_the_settings_of_gfcgraph_0_7_3={k: list(v) for k, v in sorted(NONLEGACY.items())},
                                          note="explicit settings (gfcgraph.families.PIPELINE_DEFAULTS < block pipeline_settings of the definition file < the call); the status of the family is not read")
        extra["length_reference"] = dict(setting_length_reference_min_aa=PS["length_reference_min_aa"], median_used=m1, supported_models_used=n1, supported_models_left_out_as_shorter=s1,
                                         median_over_every_supported_model=m0, supported_models_all=n0)
        extra["long_model_rows"] = dict(setting_long_model_tree_input=PS["long_model_tree_input"],
                                        rule="keep: the flag long_model_over_<n>kb is reported and does NOT take a row out of the tree input; exclude: such a row is not a tree input",
                                        rows=[dict(copy_id=r["copy_id"], span_bp=int(r["end"]) - int(r["start"]) + 1, membership_state=r["membership_state"], tree_input=bool(r["eligible"])) for r in long_rows])
    E.write_manifest(man, out_dir, rules, extra)
    return g, el, man


def main():
    ap = argparse.ArgumentParser(allow_abbrev=False); ap.add_argument("--min-free-mb", type=float, default=1000, help="memory stop: no start under this free memory (MB)"); ap.add_argument("--out", default=None, help="default: RESULTS/tree_inputs_<tag of the family definition> (TRIM / CTL: tree_inputs_TRIM_CTL_2026-11-29, as before)")
    ap.add_argument("--no-outgroups", action="store_true"); ap.add_argument("--family", choices=sorted(FAMILIES), help="default: " + ", ".join(default_families()))
    ap.add_argument("--flagged", choices=("in", "out"), help="flagged classes of the family definition in or out (default: the definition)")
    ap.add_argument("--canonical-anchor", choices=("on", "off"), help="copy-builder switch canonical_model_anchor (copies.py rule g; default: the definition file, else off)")
    ap.add_argument("--set", action="append", default=[], metavar="KEY=VALUE", help="explicit pipeline setting for this run (keys: " + ", ".join(sorted(FAMREG.PIPELINE_DEFAULTS)) + "). "
                    "A run whose settings differ from the definition file is a comparison run and needs --out DIR (never the folder of the family)")
    a = ap.parse_args()
    if (a.flagged or a.canonical_anchor or a.set) and not a.family:
        sys.exit("STOPPED: a switch is given per family: name it with --family. Nothing was written.")
    try:
        OV = FAMREG.pipeline_overrides(a.set, a.canonical_anchor)
    except FAMREG.FamilyDefinitionError as e:
        sys.exit(f"STOPPED: {e}. Nothing was written.")
    if a.family:                                 # 0.7.5 (F2): independent of the status of the family
        FAMREG.refuse_comparison_run_into_family_folder(FAMILIES[a.family], FAMREG.pipeline_settings(FAMILIES[a.family], OV)[0], a.out or out_dir(a.family), out_dir(a.family), "b2_family_repertoire")
    FAMREG.preflight([a.family] if a.family else default_families(), "b2_family_repertoire", a.min_free_mb)          # 0.7.3: orthogroup-run check, Pfam accession check, memory stop
    for name in ([a.family] if a.family else default_families()):
        fix = os.path.join(CODE, "fixtures", FAMILIES[name]["fix"])
        if not os.path.isfile(os.path.join(fix, "L13_candidates.cut.tsv")):
            sys.exit(f"STOPPED: no frozen cut for family {name} ({fix}: L13_candidates.cut.tsv not found). Run first: L13 l13_extend.py --family {name}, then validation/cut_family_fixtures.py --family {name} "
                     f"(and cut_domains.py / cut_pangenes.py --family {name}; cut_7sp_trees.py after b2). Nothing was written.")
        FAMREG.note_in_use(FAMILIES[name], FAMREG.resolve_switches(FAMILIES[name], flagged=a.flagged, pipeline=OV), "b2_family_repertoire")
        g, el, man = run_family(name, fix, a.out or out_dir(name), outgroups=not a.no_outgroups, flagged=a.flagged, pipeline=OV)
        print(name, json.dumps({k: man[k] for k in ("catalogue_copies", "catalogue_copies_by_state", "catalogue_copies_eligible", "eligible_copies_not_in_any_existing_tree", "orthogroups_of_supported_candidates")}))
        for s, v in man["scopes"].items():
            print("  ", s, v["file"], v["sequences"], "sequences", v["md5"], v["by_membership_state"])
        print("   not eligible:", man["not_eligible"])


if __name__ == "__main__":
    main()

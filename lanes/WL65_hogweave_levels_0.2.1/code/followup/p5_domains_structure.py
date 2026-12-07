"""Phase 5 of the NLR follow-up (2026-12-07): domains, gene structure and per-locus variant summary, from EXISTING tables and gene models only.
    python -B -X utf8 p5_domains_structure.py extract   <levels_per_copy_NLR table (0.2.1)> <out folder>
    python -B -X utf8 p5_domains_structure.py domains   <levels_per_copy_NLR table (0.2.1)> <out folder>
    python -B -X utf8 p5_domains_structure.py structure <levels_per_copy_NLR table (0.2.1)> <out folder>
    python -B -X utf8 p5_domains_structure.py identity  <levels_per_copy_NLR table (0.2.1)> <out folder>
    python -B -X utf8 p5_domains_structure.py variants  <levels_per_copy_NLR table (0.2.1)> <out folder>

extract    one pass over each genome-wide InterProScan table (InterProScan 5.78-109.0; about 5 GB per haplotype): the rows of every protein of a
           gene record of the family are kept (P5_interpro_rows_family_proteins). No scan is run here: every protein of the scan input was
           scanned by one method. A gene record whose proteins are not in the scan input stays 'not assessed'.
domains    P5_domains_per_copy (one row per copy of the levels table): model transcript, protein, domain state, Pfam architecture, class flags.
           P5_domain_rows_long (one row per domain row of the model protein, with the method of the row).
structure  5b: P5_gene_structure_per_copy: coding exons (CDS segments) and introns between them, counts and lengths, from the existing GFF only.
           Splice-site and StringTie columns are written as 'not assessed (pending splice layer)'. Key = copy id <hap>:<gene_id>.
identity   domain-specific identity of every pair of LG12 records with a scanned protein (NACHT, NBD region, LRR region, FISNA, PYD, CARD):
           Smith-Waterman on the domain segments (same settings as the direct alignment of phase 3).
transfer   a DIFFERENT METHOD, kept in its own table and never pooled with the scan: for a gene record whose proteins were all excluded
           from the scan input by its filter, the protein of the full proteome file is aligned (Smith-Waterman) to the domain segments of
           the scanned family proteins. Calibrated on the scanned proteins (POS+ = proteins with a row of the class, NEG- = without).
variants   5c: no variant is called. Per-gene values of the existing coding-variation master table (C. gariepinus population data) joined to the LG12 row.

Model transcript of a gene record = the mRNA with the longest CDS (ties: lowest id), the rule of the splice-architecture lane, so that the two
layers describe the same model. Wording: 'not found' is a statement about this table, never about the genome; no gain or loss is inferred."""
import collections, csv, gzip, os, re, statistics, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True
import p1_tree_evidence as P1
FX = os.path.dirname(P1.DOM)
FA = r"F:\data\fClaHyb_func_annotation_v1.0"
IPR = lambda h: FA + rf"\fClaHyb_{h}\fClaHyb_{h}_interpro\fClaHyb_{h}.genomewide.proteins.interproscan.tsv"
P2G = lambda h: FA + rf"\fClaHyb_{h}\fClaHyb_{h}_interpro\fClaHyb_{h}.protein_to_gene.tsv"
FULL = lambda h: FA + rf"\fClaHyb_{h}\fClaHyb_{h}_gene_records_v01\fasta_protein\fClaHyb_{h}.genomewide.proteins.faa"
FILTER = "Met start, no internal stop, no X, CDS divisible by 3"
MIN_COV, MIN_ID, MAX_REF = 0.5, 0.3, 60
READY = lambda h: FA + rf"\fClaHyb_{h}\fClaHyb_{h}_gene_records_v01\fasta_protein\fClaHyb_{h}.genomewide.proteins.interproscan_ready.faa"
SPLICE = r"D:\_WL_splice_architecture_evidence_recovery_2026-12-07\FAMILY_ELIGIBILITY.tsv"
FULLGFF = lambda h: FA + rf"\fClaHyb_{h}\fClaHyb_{h}_genes_lifton\biotype_subsets\fClaHyb_{h}.lifton.protein_coding.gff3"
GENE_MASTER = r"D:\_WL_coding_variation_levels_2026-12-05\RESULTS\GENE_MASTER_2026-12-05.tsv.gz"
METHOD = "InterProScan 5.78-109.0, genome-wide protein table of the haplotype (one method for every scanned protein)"
PENDING = "not assessed (pending splice layer)"
# domain classes: InterPro entries (any member database) and the Pfam accessions used for the architecture string
CLASSES = collections.OrderedDict([
    ("NACHT", dict(ipr={"IPR007111"}, pfam={"PF05729"})),
    ("FISNA", dict(ipr={"IPR029495"}, pfam={"PF14484"})),
    ("NBD_region", dict(ipr={"IPR007111", "IPR029495", "IPR041267", "IPR041075"}, pfam={"PF05729", "PF14484", "PF17776", "PF17779"})),
    ("LRR", dict(ipr={"IPR001611", "IPR032675", "IPR003591"}, pfam={"PF13516", "PF00560", "PF13855", "PF12799", "PF14580"})),
    ("PYD", dict(ipr={"IPR004020"}, pfam={"PF02758"})),
    ("CARD", dict(ipr={"IPR001315"}, pfam={"PF00619"})),
    ("B30.2_SPRY", dict(ipr={"IPR001870", "IPR003877", "IPR006574", "IPR003879"}, pfam={"PF00622", "PF13765"})),
    ("zinc_finger_C2H2", dict(ipr={"IPR013087"}, pfam={"PF00096", "PF13894", "PF13912", "PF12874"})),
])
CORE = ("NACHT", "FISNA", "NBD_region", "LRR", "PYD", "CARD")


def gff(hap):
    """existing gene models of the family fixture -> {gene id: dict(chrom, start, end, strand, source, tx={tx id: dict(cds=[(s, e)], mutation)})}"""
    genes = {}; parent = {}
    for src in ("lifton", "braker3"):
        p = os.path.join(FX, f"{hap}.{src}.cut.gff3")
        if not os.path.exists(p):
            continue
        with open(p, encoding="utf-8") as f:
            for l in f:
                if l.startswith("#") or not l.strip():
                    continue
                c = l.rstrip("\n").split("\t"); at = dict(x.split("=", 1) for x in c[8].split(";") if "=" in x)
                if c[2] == "gene":
                    genes[(src, at["ID"])] = dict(chrom=c[0], start=int(c[3]), end=int(c[4]), strand=c[6], source=src, tx=collections.OrderedDict(), description=at.get("description", ""), file=os.path.basename(p))
                elif c[2] in ("mRNA", "transcript"):
                    parent[(src, at["ID"])] = (src, at["Parent"])
                    if (src, at["Parent"]) in genes:
                        genes[(src, at["Parent"])]["tx"][at["ID"]] = dict(cds=[], mutation=at.get("mutation", "not recorded"), feature=c[2])
                elif c[2] == "CDS":
                    g = parent.get((src, at["Parent"]))
                    if g in genes and at["Parent"] in genes[g]["tx"]:
                        genes[g]["tx"][at["Parent"]]["cds"].append((int(c[3]), int(c[4])))
    return genes


def model_tx(g):
    """mRNA with the longest CDS (ties: lowest id); None when no transcript of the record has a CDS"""
    best = None
    for t, d in sorted(g["tx"].items()):
        n = sum(e - s + 1 for s, e in d["cds"])
        if n and (best is None or n > best[0]):
            best = (n, t)
    return best[1] if best else None


def structure_of(g, t):
    """CDS segments and the introns between them, in transcript order"""
    cds = sorted(set(g["tx"][t]["cds"])); ex = [e - s + 1 for s, e in cds]; it = [cds[i + 1][0] - cds[i][1] - 1 for i in range(len(cds) - 1)]
    if g["strand"] == "-":
        ex, it = ex[::-1], it[::-1]
    return ex, it


def gene_of_copy(r, genes):
    """levels row -> key of the gene record in the existing GFF, or None"""
    k = ("lifton", "gene-" + r["gene_id"])
    if k in genes:
        return k
    if ":braker3:" in r["copy_id"] or r["copy_class"] == "de novo model only":
        for kk, g in genes.items():
            if kk[0] == "braker3" and g["chrom"] == r["chrom"] and g["start"] == int(r["start"]) and g["end"] == int(r["end"]):
                return kk
    return None


def load(levp):
    lev = P1.rd(levp); row = {r["copy_id"] for r in P1.rd(P1.ROW)}
    genes = {h: gff(h) for h in ("Gar", "Mac")}
    p2g = {h: collections.defaultdict(list) for h in ("Gar", "Mac")}
    for h in p2g:
        for r in P1.rd(P2G(h)):
            p2g[h][r["gene_record"]].append(r)
    return lev, row, genes, p2g


_FULL = {}


def full_proteome(h):
    """{(gene record, transcript): (protein id, sequence)} of the full proteome file of the haplotype (the scan input is a filtered subset of it)"""
    if h not in _FULL:
        d = {}; k = None
        with open(FULL(h), encoding="utf-8", errors="replace") as f:
            for l in f:
                if l.startswith(">"):
                    g = re.search(r"gene_id=(\S+)", l); t = re.search(r"transcript=(\S+)", l); k = (g.group(1), t.group(1)) if g and t else None
                    if k:
                        d[k] = [l[1:].split()[0], []]
                elif k:
                    d[k][1].append(l.strip())
        _FULL[h] = {k: (v[0], "".join(v[1]).rstrip("*")) for k, v in d.items()}
    return _FULL[h]


def choose(r, genes, p2g):
    """-> dict(gene_key, tx, protein row of the scan input or None, rule)"""
    h = r["hap"]; gk = gene_of_copy(r, genes[h]); d = dict(gene_key=gk, tx=None, prot=None, rule="no gene model in the existing GFF")
    if not gk:
        return d
    g = genes[h][gk]; t = model_tx(g); d["tx"] = t
    ps = p2g[h].get(gk[1], []) if gk[0] == "lifton" else []
    if t is None:
        d["rule"] = "gene record without a CDS (no protein)"; return d
    hit = [p for p in ps if "rna-" + p["transcript"] == t]
    if hit:
        d["prot"] = hit[0]; d["rule"] = "protein of the model transcript (mRNA with the longest CDS)"
    elif ps:
        d["prot"] = sorted(ps, key=lambda p: (-int(p["aa_len"]), p["protein"]))[0]; d["rule"] = "model transcript not in the scan input: longest scanned protein of the gene record"
    elif gk[0] == "braker3":
        d["rule"] = "not assessed: de novo model; the scan input holds the proteins of the transferred annotation only"
    else:
        fp = full_proteome(h).get((gk[1], t.replace("rna-", "", 1)))
        d["unscanned"] = fp
        d["rule"] = (f"not assessed: every protein of the gene record was excluded from the scan input by its filter ({FILTER})" if fp else "not assessed: no protein of this gene record in the proteome files")
    return d


def extract(levp, out):
    lev, row, genes, p2g = load(levp); want = {"Gar": set(), "Mac": set()}
    for r in lev:
        c = choose(r, genes, p2g)
        if c["gene_key"] and c["gene_key"][0] == "lifton":
            want[r["hap"]] |= {p["protein"] for p in p2g[r["hap"]].get(c["gene_key"][1], [])}
    rows = []; stat = []
    for h in ("Gar", "Mac"):
        t0 = time.time(); n = 0; k = 0; pre = h + "_"
        with open(IPR(h), encoding="utf-8", errors="replace", newline="") as f:
            for l in f:
                n += 1
                if not l.startswith(pre):
                    continue
                i = l.find("\t")
                if l[:i] in want[h]:
                    c = l.rstrip("\r\n").split("\t"); k += 1
                    rows.append(dict(hap=h, protein=c[0], aa_len=c[2], analysis=c[3], accession=c[4], name=c[5], start=c[6], end=c[7], score=c[8], interpro=c[11] if len(c) > 11 else "-", interpro_name=c[12] if len(c) > 12 else "-", method=METHOD))
        stat.append(f"{h}: {n} lines read, {len(want[h])} proteins of family gene records wanted, {len({r['protein'] for r in rows if r['hap'] == h})} with a row, {k} rows kept, {time.time() - t0:.0f} s"); print(stat[-1], flush=True)
    P1.wr(os.path.join(out, "P5_interpro_rows_family_proteins_2026-12-07.tsv"), rows, ["levels table: " + levp, "source: " + IPR("<hap>"), "method of every row: " + METHOD] + stat)


def read_ipr(out):
    d = collections.defaultdict(list)
    for r in P1.rd(os.path.join(out, "P5_interpro_rows_family_proteins_2026-12-07.tsv")):
        r["start"], r["end"] = int(r["start"]), int(r["end"]); d[r["protein"]].append(r)
    return d


def spans(rows, cl, pfam_only=False):
    c = CLASSES[cl]
    return sorted((r["start"], r["end"]) for r in rows if (r["analysis"] == "Pfam" and r["accession"] in c["pfam"]) or (not pfam_only and r["interpro"] in c["ipr"]))


def domains(levp, out):
    lev, row, genes, p2g = load(levp); ipr = read_ipr(out)
    cut = collections.defaultdict(set)
    for r in P1.rd(P1.DOM):
        if r["analysis"] == "Pfam":
            cut[r["ipr_protein"]].add((r["accession"], int(r["start"]), int(r["end"])))
    s01 = [int(r["protein_length"]) for r in lev if r["subset"].startswith("NLR_S01") and int(r["protein_length"] or 0) > 0]
    per = []; long_ = []; agree = collections.Counter()
    for r in sorted(lev, key=lambda x: (x["hap"], x["chrom"], int(x["start"]))):
        c = choose(r, genes, p2g); p = c["prot"]; rs = sorted(ipr.get(p["protein"], []), key=lambda x: (x["start"], x["end"])) if p else []
        pf = [x for x in rs if x["analysis"] == "Pfam"]
        if not c["gene_key"]:
            state = "no gene model: domains not assessable from a protein"
        elif not p:
            state = c["rule"] if c["rule"].startswith("not assessed") else "no protein: " + c["rule"]
        elif not rs:
            state = "scanned, no row of any member database"
        elif not pf:
            state = "scanned, rows of other member databases, no Pfam row"
        else:
            state = "scanned, Pfam rows"
        if p and p["protein"] in cut:
            agree["same Pfam rows as the family domain table" if cut[p["protein"]] == {(x["accession"], x["start"], x["end"]) for x in pf} else "Pfam rows differ from the family domain table"] += 1
        elif p:
            agree["protein not in the family domain table (" + ("with" if pf else "without") + " Pfam rows in the genome-wide table)"] += 1
        d = dict(copy_id=r["copy_id"], hap=r["hap"], chrom=r["chrom"], start=r["start"], end=r["end"], on_LG12_row="yes" if r["copy_id"] in row else "no", count_eligible=r["count_eligible"], copy_class=r["copy_class"],
                 gene_id=r["gene_id"], description=r["description"], OG=r["OG"], gene_model_source=c["gene_key"][0] if c["gene_key"] else "no gene model", model_transcript=c["tx"] or "none",
                 protein=p["protein"] if p else "none", protein_length=int(p["aa_len"]) if p else "no protein", protein_rule=c["rule"],
                 unscanned_protein_of_the_full_proteome=c["unscanned"][0] if c.get("unscanned") else "not applicable", unscanned_protein_length=len(c["unscanned"][1]) if c.get("unscanned") else "not applicable", panel_protein_id=r["panel_protein_id"], panel_protein_length=r["protein_length"],
                 domain_state=state, domain_scan_method=METHOD if p else "not applicable: no scanned protein",
                 pfam_architecture=" > ".join(re.sub(r" domain$", "", x["name"]) for x in pf) or ("none" if p else "not assessed"), n_Pfam_rows=len(pf) if p else "not assessed", n_rows_any_member_database=len(rs) if p else "not assessed")
        for cl in CLASSES:
            if not p:
                d[f"{cl}__Pfam"] = d[f"{cl}__any_member_database"] = "not assessed"; d[f"{cl}__span"] = "not assessed"; continue
            sp_p = spans(rs, cl, True); sp_a = spans(rs, cl)
            d[f"{cl}__Pfam"] = "yes" if sp_p else "no row"; d[f"{cl}__any_member_database"] = "yes" if sp_a else "no row"
            d[f"{cl}__span"] = f"{sp_a[0][0]}-{max(e for s, e in sp_a)}" if sp_a else "no row"
        if p:
            d["n_LRR_Pfam_rows"] = len(spans(rs, "LRR", True))
            core = [cl for cl in ("PYD", "CARD", "FISNA", "NACHT", "LRR") if d[f"{cl}__any_member_database"] == "yes"]
            d["architecture_class"] = (" + ".join(core) if core else "no NLR-class domain row") + ("; B30.2/SPRY" if d["B30.2_SPRY__any_member_database"] == "yes" else "") + ("; C2H2 zinc finger" if d["zinc_finger_C2H2__any_member_database"] == "yes" else "")
            d["short_protein"] = "yes: shorter than half the median of the NLR_S01 Gar / Mac leaves" if s01 and int(p["aa_len"]) < 0.5 * statistics.median(s01) else "no"
        else:
            d["n_LRR_Pfam_rows"] = "not assessed"; d["architecture_class"] = "not assessed: " + state; d["short_protein"] = "not assessed"
        per.append(d)
        for x in rs:
            long_.append(dict(copy_id=r["copy_id"], on_LG12_row=d["on_LG12_row"], protein=p["protein"], protein_length=p["aa_len"], analysis=x["analysis"], accession=x["accession"], name=x["name"], start=x["start"], end=x["end"], score=x["score"],
                              interpro=x["interpro"], interpro_name=x["interpro_name"], classes=";".join(cl for cl in CLASSES if (x["analysis"] == "Pfam" and x["accession"] in CLASSES[cl]["pfam"]) or x["interpro"] in CLASSES[cl]["ipr"]) or "none", domain_scan_method=x["method"]))
    H = ["levels table: " + levp, "family definition NLR (GFC012 + GFC015) is an open author PROPOSAL. No gain or loss of a copy is inferred; 'no row' = no row in this table for this protein.",
         "domain scan method (every row): " + METHOD + ". No protein was scanned in this lane; no second method is mixed in.",
         "model transcript = mRNA with the longest CDS of the gene record (existing GFF); protein = the protein of that transcript in the scan input. The panel protein (orthogroup input) is one protein per gene; placements of a gene have their own protein here.",
         "classes: __Pfam = a Pfam row of the class; __any_member_database = a row of any member database mapped to the InterPro entries of the class ("
         + "; ".join(f"{k}: {'/'.join(sorted(v['ipr']))}, Pfam {'/'.join(sorted(v['pfam']))}" for k, v in CLASSES.items()) + "). __span = first start to last end of those rows (protein residues).",
         f"short protein = shorter than half of {statistics.median(s01):g} aa (median panel protein length of the Gar / Mac copies of subset NLR_S01). For a short protein without a domain row the state is 'fragment: domain not assessable', not a statement about the family boundary.",
         "comparison with the family domain table of the earlier lane (Pfam rows of the same protein): " + "; ".join(f"{k}: {v}" for k, v in sorted(agree.items()))]
    P1.wr(os.path.join(out, "P5_domains_per_copy_2026-12-07.tsv"), per, H + ["one row per copy of the levels table (every membership state)"])
    P1.wr(os.path.join(out, "P5_domain_rows_long_2026-12-07.tsv"), long_, H[:3] + ["one row per InterProScan row of the model protein of a copy"])
    for scope, rs_ in (("all copies", per), ("count-eligible", [d for d in per if d["count_eligible"] == "yes"]), ("LG12 row", [d for d in per if d["on_LG12_row"] == "yes"])):
        print(scope, len(rs_), "| domain state:", dict(collections.Counter(d["domain_state"][:60] for d in rs_)))
        print("   architecture class:", collections.Counter(d["architecture_class"][:60] for d in rs_).most_common(14))
    print("agreement with the family domain table:", dict(agree))


def structure(levp, out):
    lev, row, genes, p2g = load(levp); sp = {}
    if os.path.exists(SPLICE):
        hdr = None
        with open(SPLICE, encoding="utf-8", errors="replace") as f:
            for l in f:
                c = l.rstrip("\n").split("\t")
                if c[0] == "row_type" and len(c) > 2 and c[2] == "copy_id":
                    hdr = c
                elif c[0] == "copy" and hdr:
                    d = dict(zip(hdr, c)); sp[d["copy_id"]] = d
    out_rows = []; chk = collections.Counter(); use = [r for r in sorted(lev, key=lambda x: (x["hap"], x["chrom"], int(x["start"]))) if r["copy_id"] in row or r["count_eligible"] == "yes"]
    # exon features of the model transcripts: one pass over the full annotation file of each haplotype (the fixture cut holds CDS lines only)
    exon = collections.defaultdict(list)
    for h in ("Gar", "Mac"):
        want = {choose(r, genes, p2g)["tx"] for r in use if r["hap"] == h} - {None}
        with open(FULLGFF(h), encoding="utf-8", errors="replace") as f:
            for l in f:
                if "\texon\t" not in l:
                    continue
                c = l.split("\t", 8); m = re.search(r"Parent=([^;\s]+)", c[8])
                if m and m.group(1) in want:
                    exon[(h, m.group(1))].append((int(c[3]), int(c[4])))
    for r in use:
        c = choose(r, genes, p2g); gk = c["gene_key"]; g = genes[r["hap"]][gk] if gk else None; t = c["tx"]
        d = dict(copy_id=r["copy_id"], hap=r["hap"], chrom=r["chrom"], start=r["start"], end=r["end"], strand=r["strand"], on_LG12_row="yes" if r["copy_id"] in row else "no", count_eligible=r["count_eligible"], copy_class=r["copy_class"], gene_id=r["gene_id"],
                 gene_model_source=(gk[0] + " (" + g["file"] + ")") if gk else "no gene model in the existing GFF")
        if g and t:
            ex, it = structure_of(g, t); cds = sum(ex)
            xs = sorted(set(exon.get((r["hap"], t), []))); src = "exon features of the annotation file"
            if not xs:
                xs = sorted(set(g["tx"][t]["cds"])); src = "CDS segments (the de novo model file holds no separate exon feature)" if gk[0] == "braker3" else "CDS segments (no exon feature found for this transcript)"
            xl = [e - s_ + 1 for s_, e in xs]; xi = [xs[i + 1][0] - xs[i][1] - 1 for i in range(len(xs) - 1)]
            if g["strand"] == "-":
                xl, xi = xl[::-1], xi[::-1]
            d.update(model_transcript=t, n_transcripts_of_the_record=len(g["tx"]), annotation_tag_of_the_transcript=g["tx"][t]["mutation"], gene_span_bp=g["end"] - g["start"] + 1,
                     exon_source=src, n_exons=len(xl), exon_lengths_bp=",".join(map(str, xl)), transcript_length_bp=sum(xl), n_introns=len(xi), all_intron_lengths_bp=",".join(map(str, xi)) or "none",
                     shortest_intron_of_the_transcript_bp=min(xi) if xi else "no intron", median_intron_of_the_transcript_bp=statistics.median(xi) if xi else "no intron", longest_intron_of_the_transcript_bp=max(xi) if xi else "no intron",
                     n_coding_exons=len(ex), coding_exon_lengths_bp=",".join(map(str, ex)), cds_bp=cds, cds_multiple_of_3="yes" if cds % 3 == 0 else "no", n_introns_between_coding_exons=len(it), intron_lengths_bp=",".join(map(str, it)) or "none",
                     shortest_intron_bp=min(it) if it else "no intron", median_intron_bp=statistics.median(it) if it else "no intron", longest_intron_bp=max(it) if it else "no intron", n_introns_shorter_than_30_bp=sum(1 for x in it if x < 30),
                     structure_state=("multi-exon model" if len(xl) > 1 else "single-exon model") + ("; one coding exon" if len(ex) == 1 and len(xl) > 1 else ""))
            s = sp.get(r["copy_id"])
            if s:
                same = s.get("model_exons") == str(len(xl)) and s.get("model_introns") == str(len(xi)) and s.get("record_model_tx") == t
                d["same_model_as_the_splice_architecture_lane"] = "yes" if same else f"no: that lane has {s.get('record_model_tx')}, {s.get('model_exons')} exons, {s.get('model_introns')} introns"; chk["same" if same else "differs"] += 1
            else:
                d["same_model_as_the_splice_architecture_lane"] = "copy not in that lane's table"
        else:
            st = "not assessed: no gene model in the existing GFF" if not g else "not assessed: gene record without a CDS"
            d.update(model_transcript="none", n_transcripts_of_the_record=len(g["tx"]) if g else 0, annotation_tag_of_the_transcript="not applicable", gene_span_bp=(g["end"] - g["start"] + 1) if g else "not applicable", exon_source=st, n_exons=st, exon_lengths_bp=st, transcript_length_bp=st, n_introns=st, all_intron_lengths_bp=st,
                     shortest_intron_of_the_transcript_bp=st, median_intron_of_the_transcript_bp=st, longest_intron_of_the_transcript_bp=st, n_coding_exons=st, coding_exon_lengths_bp=st, cds_bp=st,
                     cds_multiple_of_3=st, n_introns_between_coding_exons=st, intron_lengths_bp=st, shortest_intron_bp=st, median_intron_bp=st, longest_intron_bp=st, n_introns_shorter_than_30_bp=st, structure_state=st, same_model_as_the_splice_architecture_lane="not applicable")
        d.update(splice_site_dinucleotides=PENDING, canonical_splice_sites=PENDING, StringTie_intron_chain_match=PENDING, junction_read_support=PENDING,
                 annotation_fragment_vs_short_gene="not assessed: exon counts and lengths alone do not separate an annotation fragment from a short gene; " + PENDING)
        out_rows.append(d)
    H = ["levels table: " + levp, "gene models: " + ", ".join(f"{h}.lifton.cut.gff3 / {h}.braker3.cut.gff3" for h in ("Gar", "Mac")) + " of " + FX + " (cuts of the existing annotation files; features gene, mRNA / transcript, CDS)",
         "exon features: " + FULLGFF("<hap>") + " (the annotation file the fixture was cut from).",
         "key = copy id <hap>:<gene_id>. model transcript = mRNA with the longest CDS (ties: lowest id), the rule of the splice-architecture lane. exon = exon feature of the transcript (UTR exons included); intron = gap between two consecutive exons. "
         "coding exon = CDS segment; the *_between_coding_exons columns are the introns inside the CDS. Lengths in transcript order. A count of exons below the count in another table can come from that difference {definition}.",
         "splice-site, StringTie and junction columns: " + PENDING + ". Nothing was computed for them here. The table of the splice-architecture lane was read only to check that the two layers describe the same model "
         f"(copies in both: {sum(chk.values())}; same transcript, exon and intron count: {chk['same']}; differs: {chk['differs']}).",
         "rows: the 81 records of the LG12 row and every count-eligible copy of the family (PROPOSAL definition GFC012 + GFC015). Introns shorter than 30 bp are counted as a flag of the model, not interpreted."]
    P1.wr(os.path.join(out, "P5b_gene_structure_per_copy_2026-12-07.tsv"), out_rows, H)
    for scope, rs_ in (("LG12 row", [d for d in out_rows if d["on_LG12_row"] == "yes"]), ("count-eligible", [d for d in out_rows if d["count_eligible"] == "yes"])):
        for h in ("Gar", "Mac"):
            x = [d for d in rs_ if d["hap"] == h]; m = [d for d in x if isinstance(d["n_coding_exons"], int)]
            print(scope, h, len(x), "| with a model", len(m), "| multi-exon", sum(d["n_exons"] > 1 for d in m), "| single exon", sum(d["n_exons"] == 1 for d in m), "| median exons", statistics.median([d["n_exons"] for d in m]) if m else "none", "| single coding exon", sum(d["n_coding_exons"] == 1 for d in m), "| median coding exons", statistics.median([d["n_coding_exons"] for d in m]) if m else "none",
                  "| median CDS bp", statistics.median([d["cds_bp"] for d in m]) if m else "none", "| CDS not multiple of 3:", sum(d["cds_multiple_of_3"] == "no" for d in m), "| models with an intron < 30 bp:", sum(d["n_introns_shorter_than_30_bp"] > 0 for d in m),
                  "| tags:", dict(collections.Counter(d["annotation_tag_of_the_transcript"] for d in m)))
    print("check against the splice-architecture lane:", dict(chk))


def global_identity(parasail, sa, sb):
    """(identical residues, columns) of the end-to-end Needleman-Wunsch alignment of two segments (BLOSUM62, gap open 11, extend 1)"""
    tb = parasail.nw_trace_striped_16(sa, sb, 11, 1, parasail.blosum62).traceback
    return sum(1 for x, y in zip(tb.query, tb.ref) if x == y and x != "-"), len(tb.query)


def plant(sq, a, b, kind):
    """planted broken translation of a scanned protein whose class segment is residues a..b (1-based, inclusive). Deterministic, no random draw.
    internal_stops  a '*' replaces every 50th residue of the protein (the translation keeps its frame)
    frameshift      from the midpoint of the segment on, the residues are replaced by the reversed sequence of that tail (out-of-frame decoy)
    truncation      the translation ends at the midpoint of the segment"""
    mid = (a - 1 + b) // 2
    if kind == "internal_stops":
        return "".join("*" if (i + 1) % 50 == 0 else x for i, x in enumerate(sq))
    if kind == "frameshift":
        return sq[:mid] + sq[mid:][::-1]
    if kind == "truncation":
        return sq[:mid]
    raise ValueError(kind)


PLANTED = ("internal_stops", "frameshift", "truncation")
HARD_MIN_LEN = 200


def identity(levp, out):
    import parasail
    lev, row, genes, p2g = load(levp); ipr = read_ipr(out); levof = {r["copy_id"]: r for r in lev}
    per = {r["copy_id"]: r for r in P1.rd(os.path.join(out, "P5_domains_per_copy_2026-12-07.tsv"))}
    lg = sorted((c for c in row if per[c]["protein"] != "none"), key=lambda c: (levof[c]["hap"], int(levof[c]["start"])))
    need = {per[c]["protein"] for c in lg}; seq = {}
    for h in ("Gar", "Mac"):
        for k, v in P1.fasta(READY(h)).items():
            if k in need:
                seq[k] = v.rstrip("*")
    seg = {}
    for c in lg:
        p = per[c]["protein"]; rs = ipr.get(p, [])
        for cl in CORE:
            sp_ = spans(rs, cl)
            if sp_ and p in seq:
                a, b = sp_[0][0], max(e for s, e in sp_); seg[(c, cl)] = seq[p][a - 1:b]
    rows = []; t0 = time.time()
    for i, a in enumerate(lg):
        for b in lg[i + 1:]:
            for cl in CORE:
                sa, sb = seg.get((a, cl)), seg.get((b, cl)); d = dict(copy_a=a, copy_b=b, hap_a=levof[a]["hap"], hap_b=levof[b]["hap"], OG_a=levof[a]["OG"], OG_b=levof[b]["OG"], domain_class=cl,
                                                                  segment_length_a=len(sa) if sa else "no row", segment_length_b=len(sb) if sb else "no row")
                if sa and sb:
                    r = parasail.sw_trace_striped_16(sa, sb, 11, 1, parasail.blosum62); tb = r.traceback; n = len(tb.query); idn = sum(1 for x, y in zip(tb.query, tb.ref) if x == y and x != "-")
                    la = sum(1 for x in tb.query if x != "-"); lb = sum(1 for x in tb.ref if x != "-")
                    gi, gn = global_identity(parasail, sa, sb)
                    d.update(state="assessed", identity_over_aligned_columns=round(idn / n, 4) if n else 0.0, aligned_columns=n, coverage_of_segment_a=round(la / len(sa), 4), coverage_of_segment_b=round(lb / len(sb), 4),
                             identical_residues_over_the_longer_segment=round(idn / max(len(sa), len(sb)), 4), score=r.score,
                             global_identity_over_all_columns_of_the_end_to_end_alignment=round(gi / gn, 4) if gn else 0.0, columns_of_the_end_to_end_alignment=gn)
                else:
                    d.update(state="not assessable: no row of the class in " + ("both proteins" if not sa and not sb else "copy a" if not sa else "copy b"), identity_over_aligned_columns="", aligned_columns="", coverage_of_segment_a="", coverage_of_segment_b="",
                             identical_residues_over_the_longer_segment="", score="", global_identity_over_all_columns_of_the_end_to_end_alignment="", columns_of_the_end_to_end_alignment="")
                rows.append(d)
    H = ["levels table: " + levp, "domain segments: first start to last end of the rows of the class in the model protein (P5_domains_per_copy; InterPro entries of the class, any member database). " + METHOD + ".",
         "alignment: parasail " + parasail.__version__ + " Smith-Waterman (local), BLOSUM62, gap open 11, extend 1, on the two segments. identity_over_aligned_columns = identity over locally aligned SW columns "
         "(identical residues / columns of the local alignment); it describes the aligned part only and must be read with the coverage (aligned residues of the segment / its length). "
         "global_identity = identical residues / all columns (gap columns included) of the end-to-end Needleman-Wunsch alignment of the two whole segments, same matrix and gap costs; "
         "where the segments are covered in part only (LRR region), the local value is higher than the global one. "
         "Proteins: the model protein of each copy (placements of one gene have their own protein), so values can differ from the whole-protein alignment of phase 3, which used one panel protein per gene.",
         f"all pairs of the {len(lg)} records of the LG12 row with a scanned protein x {len(CORE)} classes. 'not assessable' = a protein has no row of the class: an explicit state, never a zero identity. Family definition = open author PROPOSAL."]
    P1.wr(os.path.join(out, "P5_domain_identity_pairs_LG12_2026-12-07.tsv"), rows, H)
    summ = []
    pc = lambda d: "Gar x Mac" if d["hap_a"] != d["hap_b"] else d["hap_a"] + " x " + d["hap_a"]
    for cl in CORE:
        for k in ("Gar x Gar", "Mac x Mac", "Gar x Mac"):
            x = [d for d in rows if d["domain_class"] == cl and pc(d) == k]; v = sorted(d["identity_over_aligned_columns"] for d in x if d["state"] == "assessed")
            cv = [min(d["coverage_of_segment_a"], d["coverage_of_segment_b"]) for d in x if d["state"] == "assessed"]
            q = lambda p: round(v[min(len(v) - 1, int(p * len(v)))], 4) if v else "none"
            gv = [d["global_identity_over_all_columns_of_the_end_to_end_alignment"] for d in x if d["state"] == "assessed"]
            summ.append(dict(domain_class=cl, pair_class=k, n_pairs=len(x), n_assessed=len(v), n_not_assessable=len(x) - len(v), identity_median=round(statistics.median(v), 4) if v else "none", identity_p05=q(0.05), identity_p25=q(0.25), identity_p75=q(0.75), identity_p95=q(0.95),
                             median_of_the_lower_segment_coverage=round(statistics.median(cv), 4) if cv else "none",
                             global_identity_median=round(statistics.median(gv), 4) if gv else "none", identity_kind="identity_* columns: over locally aligned SW columns; global_identity_median: end-to-end alignment of the whole segments"))
    for cl in CORE:                                             # position of the Gar x Mac median relative to the two same-haplotype medians (a description, no test)
        m = {s_["pair_class"]: s_ for s_ in summ if s_["domain_class"] == cl}
        for s_ in m.values():
            for key, col in (("identity_median", "Gar_x_Mac_local_median_relative_to_the_same_haplotype_medians"), ("global_identity_median", "Gar_x_Mac_global_median_relative_to_the_same_haplotype_medians")):
                a_, b_, c_ = (m[k][key] for k in ("Gar x Gar", "Mac x Mac", "Gar x Mac"))
                s_[col] = "not assessable" if "none" in (a_, b_, c_) else "lies between the two same-haplotype medians" if min(a_, b_) <= c_ <= max(a_, b_) else "below both same-haplotype medians" if c_ < min(a_, b_) else "above both same-haplotype medians"
    P1.wr(os.path.join(out, "P5_domain_identity_summary_2026-12-07.tsv"), summ, H + ["distribution of the identity by domain class and pair class. The same-haplotype classes are the comparison for the Gar x Mac class. "
                                                                                         "The position of the Gar x Mac median relative to the two same-haplotype medians is a description of three medians; no test of equality was made."])
    # per record: the other-haplotype record with the highest NBD-region identity, and the identity of every class to it (identity strip of the figure)
    strip = []
    for a in lg:
        best = None
        for d in rows:
            if d["domain_class"] == "NBD_region" and d["state"] == "assessed" and a in (d["copy_a"], d["copy_b"]) and d["hap_a"] != d["hap_b"]:
                k = (d["score"], d["identity_over_aligned_columns"])
                if best is None or k > best[0]:
                    best = (k, d["copy_b"] if d["copy_a"] == a else d["copy_a"])
        e = dict(copy_id=a, hap=levof[a]["hap"], start=levof[a]["start"], other_haplotype_record_with_the_highest_NBD_region_score=best[1] if best else "not assessable: no NBD-region row in this protein or in any protein of the other haplotype")
        for cl in CORE:
            d = next((d for d in rows if best and d["domain_class"] == cl and {d["copy_a"], d["copy_b"]} == {a, best[1]}), None)
            ok = bool(d) and d["state"] == "assessed"; na = d["state"] if d else "not assessable"
            e[f"{cl}__identity"] = d["identity_over_aligned_columns"] if ok else na
            e[f"{cl}__lower_segment_coverage"] = min(d["coverage_of_segment_a"], d["coverage_of_segment_b"]) if ok else na
            e[f"{cl}__global_identity"] = d["global_identity_over_all_columns_of_the_end_to_end_alignment"] if ok else na
        strip.append(e)
    P1.wr(os.path.join(out, "P5_domain_identity_strip_LG12_2026-12-07.tsv"), strip, H + ["one row per record: the record of the other haplotype (LG12 row) with the highest alignment score over the NBD region, and, for each domain class, the identity over locally aligned SW columns to that record (<class>__identity), the lower of the two segment coverages and the global identity. "
                                                                                       "A nearest record by similarity is not an orthologue call."])
    for s in summ:
        print(s["domain_class"], s["pair_class"], "pairs", s["n_pairs"], "assessed", s["n_assessed"], "median", s["identity_median"], "p05-p95", s["identity_p05"], s["identity_p95"], "cov", s["median_of_the_lower_segment_coverage"])
    print("records", len(lg), "seconds", round(time.time() - t0))


def transfer(levp, out):
    """domain segments by alignment for the proteins that the scan input filter excluded (different method; own table)"""
    import parasail
    lev, row, genes, p2g = load(levp); ipr = read_ipr(out); t0 = time.time()
    per = {r["copy_id"]: r for r in P1.rd(os.path.join(out, "P5_domains_per_copy_2026-12-07.tsv"))}
    use = [r for r in lev if r["count_eligible"] == "yes" or r["copy_id"] in row]
    scanned = {}                                                # protein -> (sequence, gene base, copy ids)
    need = {per[r["copy_id"]]["protein"] for r in use} - {"none"}
    for h in ("Gar", "Mac"):
        for k, v in P1.fasta(READY(h)).items():
            if k in need:
                scanned[k] = v.rstrip("*")
    from p6_family_definition_audit import desc_class
    gene_of = {}; dcl = {}
    for r in use:
        if per[r["copy_id"]]["protein"] != "none":
            gene_of[per[r["copy_id"]]["protein"]] = re.sub(r"_\d+$", "", r["gene_id"]); dcl[per[r["copy_id"]]["protein"]] = desc_class(r["description"])
    HARD = ("description names an NLR-type protein", "other description")
    CL = ("NACHT", "FISNA", "LRR", "PYD", "CARD")
    refs = {}; has = collections.defaultdict(set)
    for cl in CL:
        segs = {}
        for p_, sq in sorted(scanned.items()):
            sp_ = spans(ipr.get(p_, []), cl)
            if sp_:
                has[cl].add(p_); sg = sq[sp_[0][0] - 1:max(e for s_, e in sp_)]
                if len(sg) >= 30:
                    segs.setdefault(sg, (p_, gene_of.get(p_, "")))
        allr = sorted(segs.items(), key=lambda kv: kv[1]); step = max(1, -(-len(allr) // MAX_REF)); refs[cl] = allr[::step]

    def best(q, cl, skip_gene=None):
        b = None
        for sg, (p_, g_) in refs[cl]:
            if skip_gene and g_ == skip_gene:
                continue
            sc = parasail.sw_striped_16(q, sg, 11, 1, parasail.blosum62).score
            if b is None or sc > b[0]:
                b = (sc, sg, p_)
        if b is None:
            return None
        r_ = parasail.sw_trace_striped_16(q, b[1], 11, 1, parasail.blosum62); tb = r_.traceback; n = len(tb.query); idn = sum(1 for x, y in zip(tb.query, tb.ref) if x == y and x != "-")
        lr = sum(1 for x in tb.ref if x != "-"); lq = sum(1 for x in tb.query if x != "-")
        return dict(reference_protein=b[2], reference_segment_length=len(b[1]), score=b[0], identity=round(idn / n, 4) if n else 0.0, coverage_of_the_reference_segment=round(lr / len(b[1]), 4),
                    query_start=r_.end_query - lq + 2, query_end=r_.end_query + 1)
    call = lambda d: d is not None and d["coverage_of_the_reference_segment"] >= MIN_COV and d["identity"] >= MIN_ID
    # calibration on the scanned proteins: references of the same gene are left out
    cal = []; usable = {}; why = {}
    for cl in CL:
        pos = neg = tp = fp = hneg = hfp = 0; pl = collections.Counter(); hard_called = []
        for p_, sq in sorted(scanned.items()):
            if not any(x["analysis"] == "Pfam" for x in ipr.get(p_, [])):
                continue                                       # NEG- needs a protein with a positive scan result of another kind
            d = best(sq, cl, skip_gene=gene_of.get(p_)); c_ = call(d)
            if p_ in has[cl]:
                pos += 1; tp += c_
                sp_ = spans(ipr.get(p_, []), cl); a_, b_ = sp_[0][0], max(e for s_, e in sp_)
                for kind in PLANTED:                           # planted broken translations of the same POS+ protein
                    pl[kind] += call(best(plant(sq, a_, b_, kind), cl, skip_gene=gene_of.get(p_)))
            else:
                neg += 1; fp += c_
                if len(sq) >= HARD_MIN_LEN and dcl.get(p_) in HARD:
                    hneg += 1; hfp += c_
                    if c_:
                        hard_called.append(p_)
        usable[cl] = bool(pos) and tp / pos >= 0.75 and (not neg or fp / neg <= 0.1) and (not hneg or hfp / hneg <= 0.1)
        why[cl] = f"POS+ {tp} of {pos}, NEG- {fp} of {neg}, hard NEG- {hfp} of {hneg}"
        cal.append(dict(domain_class=cl, usable_for_this_class="yes" if usable[cl] else f"no: the rule fails its calibration ({why[cl]}); rows of this class are 'not assessed'",
                        usable_rule="POS+ share found >= 0.75, NEG- share found <= 0.1 and hard NEG- subset share found <= 0.1 (PROPOSAL)", n_reference_segments=len(refs[cl]), reference_rule=f"unique segments of at least 30 residues, sorted by protein id, every n-th so that at most {MAX_REF} remain (no random draw)",
                        POS_proteins_with_a_scan_row_of_the_class=pos, POS_found_by_alignment=tp, POS_share_found=round(tp / pos, 3) if pos else "none",
                        NEG_scanned_proteins_with_Pfam_rows_and_no_row_of_the_class=neg, NEG_found_by_alignment=fp, NEG_share_found=round(fp / neg, 3) if neg else "none",
                        NEG_hard_subset_n=hneg, NEG_hard_subset_found_by_alignment=hfp, NEG_hard_subset_share_found=round(hfp / hneg, 3) if hneg else "none", NEG_hard_subset_proteins_found=";".join(hard_called) or "none",
                        NEG_hard_subset_rule=f"NEG- proteins of at least {HARD_MIN_LEN} residues whose gene description class is 'description names an NLR-type protein' or 'other description' (classes of the family-definition audit)",
                        **{f"POS_planted_{k}_found_by_alignment": pl[k] for k in PLANTED}, **{f"POS_planted_{k}_share_found": round(pl[k] / pos, 3) if pos else "none" for k in PLANTED},
                        planted_rule="planted broken translations of each POS+ protein: internal_stops = '*' at every 50th residue; frameshift = from the midpoint of the class segment on, the tail is replaced by its reversed sequence; "
                                     "truncation = the translation ends at the midpoint of the class segment. Deterministic, no random draw; references of the same gene left out",
                        rule=f"found by alignment = coverage of the reference segment >= {MIN_COV} and identity >= {MIN_ID} (PROPOSAL)"))
        print("calibration", cl, "refs", len(refs[cl]), "POS+", tp, "of", pos, "NEG-", fp, "of", neg, "| hard NEG-", hfp, "of", hneg, hard_called, "| planted", dict(pl), "of", pos, round(time.time() - t0), "s", flush=True)
    rows = []
    for r in sorted(use, key=lambda x: (x["hap"], x["chrom"], int(x["start"]))):
        c = choose(r, genes, p2g)
        if not c.get("unscanned"):
            continue
        pid, sq = c["unscanned"]
        for cl in CL:
            d = best(sq, cl) if len(sq) >= 20 else None
            rows.append(dict(copy_id=r["copy_id"], hap=r["hap"], on_LG12_row="yes" if r["copy_id"] in row else "no", count_eligible=r["count_eligible"], protein=pid, protein_length=len(sq), domain_class=cl,
                             state=(f"not assessed: the alignment rule fails its calibration for this class ({why[cl]})" if not usable[cl] else "segment found by alignment" if call(d) else "no segment found by alignment") if d else "not assessed: protein shorter than 20 residues",
                             **({k: d[k] for k in d} if d else dict(reference_protein="", reference_segment_length="", score="", identity="", coverage_of_the_reference_segment="", query_start="", query_end="")),
                             method="DIFFERENT METHOD: parasail Smith-Waterman alignment to domain segments of scanned family proteins (not a domain scan; never pooled with the InterProScan rows)"))
    H = ["levels table: " + levp, "DIFFERENT METHOD from the domain scan. These rows are kept in this table only; the per-copy domain table keeps these copies as 'not assessed'. Counts of the two methods are never added without naming both.",
         f"why: every protein of these gene records was excluded from the InterProScan input by its filter ({FILTER}); the protein used here is the one of the full proteome file (model transcript). "
         "InterProScan and HMMER / Pfam models are not installed on this machine, so the same method could not be run here.",
         "method: parasail " + parasail.__version__ + f" Smith-Waterman, BLOSUM62, gap open 11, extend 1; query = whole protein; references = domain segments (first start to last end of the rows of the class) of the scanned family proteins, {MAX_REF} at most per class.",
         f"rule (PROPOSAL): 'segment found by alignment' = the best reference segment is covered over >= {MIN_COV} of its length at identity >= {MIN_ID}. Calibration on scanned proteins: table P5_domain_alignment_calibration; a class whose calibration fails (POS+ share found < 0.75, or NEG- share found > 0.1, or hard NEG- subset share found > 0.1) is written 'not assessed' for every protein. "
         "A segment found by alignment is similarity to an annotated domain segment of a family member, not a domain call; 'no segment found' is not evidence that the domain is missing from the gene.",
         "limits of the calibration: POS+ and NEG- are scan-input proteins (translations that pass the filter), while the proteins assessed in the per-protein table are translations that the filter excluded "
         "{definition: the calibration population is not the target population}. Two controls address this in the calibration table: (1) the NEG- hard subset (most NEG- proteins belong to unrelated description classes and are easy to tell apart); "
         "(2) planted broken translations of every POS+ protein (internal stops, a frameshift at the midpoint of the class segment, a truncation at that midpoint). With the rule of coverage >= "
         f"{MIN_COV} a segment cut at its midpoint is at the limit of the rule, so a low share found for the frameshift and truncation plants shows that 'no segment found' for a truncated or frameshifted translation is not informative."]
    P1.wr(os.path.join(out, "P5_domain_alignment_unscanned_proteins_2026-12-07.tsv"), rows, H)
    P1.wr(os.path.join(out, "P5_domain_alignment_calibration_2026-12-07.tsv"), cal, H)
    for scope, f in (("count-eligible", lambda x: x["count_eligible"] == "yes"), ("LG12 row", lambda x: x["on_LG12_row"] == "yes")):
        x = [d for d in rows if f(d)]
        print(scope, "unscanned proteins", len({d["copy_id"] for d in x}), "|", {cl: sum(1 for d in x if d["domain_class"] == cl and d["state"].startswith("segment found")) for cl in CL})
    print("seconds", round(time.time() - t0))


def variants(levp, out):
    lev, row, genes, p2g = load(levp); gm = {}
    with gzip.open(GENE_MASTER, "rt", encoding="utf-8", newline="") as f:
        for r in csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t"):
            gm[r["gene"]] = r
    out_rows = []
    fl = lambda x: "" if x in ("", "nan", "NaN") else (int(float(x)) if float(x) == int(float(x)) else round(float(x), 4))
    for r in sorted((r for r in lev if r["copy_id"] in row), key=lambda x: (x["hap"], int(x["start"]))):
        d = dict(copy_id=r["copy_id"], hap=r["hap"], chrom=r["chrom"], start=r["start"], end=r["end"], gene_id=r["gene_id"])
        g = gm.get("gene-" + r["gene_id"]) if r["hap"] == "Gar" else None
        if r["hap"] == "Mac":
            st = "not assessed: the existing variant tables are C. gariepinus population data; no C. macrocephalus population data"
        elif not g:
            st = "not assessed: record not in the per-gene table (no protein-coding gene model with a CDS in that table)"
        else:
            st = "existing per-gene values (no variant called here)"
        d["variant_state"] = st
        for k, name in (("cds_len", "cds_bp"), ("callable_cds_bp", "callable_cds_bp"), ("n_PA", "n_protein_altering_sites"), ("n_SYN", "n_synonymous_sites"), ("n_LoF", "n_stop_start_splice_site_calls"), ("n_PA_arr_diff", "n_protein_altering_sites_differing_between_arrangements"),
                        ("n_DELLY_DEL_CDS", "n_DELLY_deletion_calls_over_CDS_not_validated"), ("n_DELLY_DUP_CDS", "n_DELLY_duplication_calls_over_CDS_not_validated")):
            d[name] = fl(g[k]) if g else "not assessed"
        d["callable_share_of_cds"] = round(float(g["callable_cds_bp"]) / float(g["cds_len"]), 3) if g and float(g["cds_len"] or 0) else "not assessed"
        d["flag_of_the_source_table"] = (g["resolvability_flag"] or "none") if g else "not assessed"; d["inversion_interval"] = (g["inversion"] or "none") if g else "not assessed"
        out_rows.append(d)
    H = ["levels table: " + levp, "source: " + GENE_MASTER + " (per-gene coding-variation master table of the coding-variation lane, 5 Dec 2026; 216 fish; callable mask of the population statistics; longest-CDS transcript). No variant was called in this lane.",
         "Every record of the LG12 row carries the flag of the source table where it applies ('cluster/SD copy: short-read placement uncertain'): counts in clustered paralogues describe reads placed on the copy, not copy-specific variation. Low callable share = few sites assessed, not few variants.",
         "No per-site table of the locus is drawn here: the per-gene table is the existing per-locus source found; C. macrocephalus records are 'not assessed'. Family definition = open author PROPOSAL."]
    P1.wr(os.path.join(out, "P5c_variant_summary_LG12_2026-12-07.tsv"), out_rows, H)
    print("5c:", dict(collections.Counter((d["hap"], d["variant_state"][:40]) for d in out_rows)))
    g = [d for d in out_rows if d["variant_state"].startswith("existing")]
    print("Gar records with values", len(g), "| callable share >= 0.5:", sum(1 for d in g if d["callable_share_of_cds"] != "not assessed" and d["callable_share_of_cds"] >= 0.5), "| with >= 1 protein-altering site:", sum(1 for d in g if d["n_protein_altering_sites"] not in ("", "not assessed") and d["n_protein_altering_sites"] > 0),
          "| flags:", dict(collections.Counter(d["flag_of_the_source_table"][:50] for d in g)))


if __name__ == "__main__":
    step, levp, out = sys.argv[1], sys.argv[2], sys.argv[3]; os.makedirs(out, exist_ok=True)
    dict(extract=extract, domains=domains, structure=structure, identity=identity, variants=variants, transfer=transfer)[step](levp, out)

"""comparative: readers of the outputs of comparative programs run on a species panel (lane WL142 MS25; ports of lane code from
WL12 / L78 and the lanes named per command). No program is run here: the outputs of a finished run are read, checked and summarised.

  hogweave comparative cafe-branches  --run base_t1=DIR [--run ...] --branches BRANCHES.tsv [--rule-runs ...] --out OUT
        CAFE5 5.x outputs: model table per run; per family x declared branch: change, branch P, BH q over EVERY family of the run (families
        with family-wide P >= 0.05 enter with P = 1, because CAFE5 writes branch P only below 0.05), family P, count at the node;
        a declared rule over several runs (supported expansion / contraction = significant with the same sign in every rule run)
  hogweave comparative miniprot-loci  --gff GENOME=miniprot.gff [...] --queries Q.tsv --out OUT
        miniprot alignments of declared query proteins: counted hits (coverage and identity rule), loci (overlapping counted hits of one
        orthogroup on one target sequence), intact loci, annotated / new loci, flags; counts per genome x orthogroup
Every branch, genome, species and orthogroup comes from the declared tables: nothing about a panel is written in the code."""
import collections
import glob
import os
import re

from . import contract as K
from . import portcommon as PC
from . import newick as NW

NAME = "hogweave.comparative"
VERSION = "0.1.0.dev0"            # WL142 MS25 ports; not released
CONTRACT = K.CONTRACT
LEVELS_WRITTEN = ["orthogroup"]
__version__ = VERSION


def _fail(e):
    from . import family as F
    return F._fail(e)


def bh(ps):
    """Benjamini-Hochberg q values, in the input order"""
    n = len(ps)
    order = sorted(range(n), key=lambda i: ps[i])
    q = [0.0] * n
    run = 1.0
    for rank in range(n, 0, -1):
        i = order[rank - 1]
        run = min(run, ps[i] * n / rank)
        q[i] = min(run, 1.0)
    return q


# --------------------------------------------------------------------------------------------- CAFE5 (L78 a03_read_cafe.py)
def _tab(path):
    rows, cols = [], None
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            f = line.rstrip("\r\n").split("\t")
            if cols is None:
                cols = [c.lstrip("#") for c in f]
                continue
            if line.strip():
                rows.append(dict(zip(cols, f)))
    return rows, cols


def _num(v):
    try:
        x = float(str(v).replace("+", ""))
    except ValueError:
        return None
    return x if x == x else None


def node_ids(asr_path, branches):
    """branch -> CAFE node label ('<k>') of the stem of the declared tip set, from the first tree of <model>_asr.tre; None when the
    tips present do not form a clade; 'not assessed' when fewer than two of them are in the tree"""
    txt = open(asr_path, encoding="utf-8").read()
    m = re.search(r"TREE\s+\S+\s*=\s*(\(.*?;)", txt)
    if not m:
        raise PC.PortError("%s: no TREE line" % asr_path)
    t = NW.parse(re.sub(r"(<\d+>)\*?_[0-9]+", r"\1", m.group(1)))
    tip = {x: re.sub(r"<\d+>$", "", x.name) for x in t.leaves()}
    names = set(tip.values())
    out = {}
    for b, tips in branches.items():
        ts = {s for s in tips if s in names}
        if len(ts) < 2:
            out[b] = "not assessed: fewer than two tips of the branch in the tree"
            continue
        best = None
        for n in t.nodes():
            tn = {tip[x] for x in n.leaves()}
            if ts <= tn and (best is None or len(tn) < len(best[1])):
                best = (n, tn)
        if best[1] != ts:
            out[b] = None
            continue
        k = re.search(r"<\d+>", best[0].name or "")
        out[b] = k.group(0) if k else "not assessed: node without a CAFE label"
    return out


def read_cafe_run(run, folder, branches, model_filter=None):
    """-> (model rows, per-family rows)"""
    models, per = [], []
    for res in sorted(glob.glob(os.path.join(folder, "*_results.txt"))):
        M = os.path.basename(res)[:-len("_results.txt")]
        if M.endswith(("_family", "_clade")) or (model_filter and M not in model_filter):
            continue
        txt = open(res, encoding="utf-8").read()

        def g(pat):
            x = re.search(pat, txt)
            return x.group(1) if x else ""
        models.append(dict(run=run, model=M, lnL=g(r"\(-lnL\):\s*([-0-9.eE+]+)"), lambda_=g(r"Lambda:\s*([-0-9.eE+]+)"), epsilon=g(r"Epsilon:\s*([-0-9.eE+]+)"),
                           alpha=g(r"Alpha:\s*([-0-9.eE+]+)"), folder=folder))
        fam, fcols = _tab(os.path.join(folder, M + "_family_results.txt"))
        fid, pcol = fcols[0], fcols[1]
        famP = {r[fid]: _num(r[pcol]) for r in fam}
        bp, bcols = _tab(os.path.join(folder, M + "_branch_probabilities.tab"))
        ch, ccols = _tab(os.path.join(folder, M + "_change.tab"))
        ct, tcols = _tab(os.path.join(folder, M + "_count.tab"))
        bpi = {r[bcols[0]]: r for r in bp}
        chi = {r[ccols[0]]: r for r in ch}
        cti = {r[tcols[0]]: r for r in ct}
        ids = node_ids(os.path.join(folder, M + "_asr.tre"), branches)
        for b, nid in ids.items():
            if nid is None or str(nid).startswith("not assessed"):
                models[-1]["branch:" + b] = "not a clade in this tree" if nid is None else nid
                continue

            def col(cols):
                c = [x for x in cols if x == nid] or [x for x in cols if x.endswith(nid) and not re.search(r"[A-Za-z]" + re.escape(nid) + "$", x)]
                return c[0] if c else None
            c_bp, c_ch, c_ct = col(bcols), col(ccols), col(tcols)
            models[-1]["branch:" + b] = nid if c_bp else "no column %s in the branch probabilities" % nid
            if not c_bp:
                continue
            fams = sorted(famP)
            p_eff = [(_num(bpi.get(f, {}).get(c_bp, "")) if famP[f] is not None and famP[f] < 0.05 else None) for f in fams]
            p_eff = [1.0 if p is None else p for p in p_eff]
            qs = bh(p_eff)
            for f, q in zip(fams, qs):
                per.append(dict(run=run, model=M, branch=b, cafe_node=nid, family_id=f, family_P=famP[f], branch_P=_num(bpi.get(f, {}).get(c_bp, "")),
                                branch_q=q, change=_num(chi.get(f, {}).get(c_ch, "")) if c_ch else None, count_at_node=_num(cti.get(f, {}).get(c_ct, "")) if c_ct else None,
                                families_in_run=len(fams)))
    return models, per


def cmd_cafe_branches(a):
    try:
        runs = PC.parse_hap_paths(a.run, "--run")
        if not runs:
            raise PC.PortError("--run NAME=FOLDER is required (a finished CAFE5 output folder)")
        br, bcols, _, _ = K.read_tsv(a.branches, with_meta=True)
        if not {"branch", "tip"} <= set(bcols):
            raise PC.PortError("%s: branch table needs branch, tip [, role]" % a.branches)
        branches, role = collections.defaultdict(set), {}
        for r in br:
            branches[r["branch"]].add(r["tip"])
            role[r["branch"]] = r.get("role", "") or "declared"
        models, per = [], []
        for run, folder in runs.items():
            m, p = read_cafe_run(run, folder, branches, set(a.model) if a.model else None)
            models += m
            per += p
        if not per:
            raise PC.PortError("no family x branch row: no model file or no declared branch found as a clade")
    except (PC.PortError, OSError, ValueError, KeyError, NW.NewickError) as e:
        return _fail(e)
    for r in per:
        r["branch_role"] = role.get(r["branch"], "declared")
    summ = []
    keys = sorted({(r["run"], r["model"], r["branch"]) for r in per})
    for k in keys:
        rs = [r for r in per if (r["run"], r["model"], r["branch"]) == k]
        sig = [r for r in rs if r["family_P"] is not None and r["family_P"] < a.alpha and r["branch_q"] < a.alpha]
        raw = [r for r in rs if r["family_P"] is not None and r["family_P"] < a.alpha and r["branch_P"] is not None and r["branch_P"] < a.alpha]
        summ.append(dict(run=k[0], model=k[1], branch=k[2], branch_role=role.get(k[2], ""), families=len(rs), significant_q=len(sig),
                         expansions_q=sum(1 for r in sig if (r["change"] or 0) > 0), contractions_q=sum(1 for r in sig if (r["change"] or 0) < 0),
                         significant_change0_q=sum(1 for r in sig if r["change"] == 0), change_not_read=sum(1 for r in rs if r["change"] is None),
                         expansions_rawP=sum(1 for r in raw if (r["change"] or 0) > 0), contractions_rawP=sum(1 for r in raw if (r["change"] or 0) < 0)))
    rule = []
    if a.rule_runs:
        rr = [x.strip() for x in a.rule_runs.split(",") if x.strip()]
        rescue = dict(x.split("=", 1) for x in (a.rescue or []))
        idx = {(r["run"], r["model"], r["branch"], r["family_id"]): r for r in per}
        cand = sorted({r["family_id"] for r in per if r["branch"] == a.rule_branch and r["run"] in rr and r["change"] not in (None, 0)} | set(a.focus_family or []))
        for f in cand:
            rec = dict(family_id=f, branch=a.rule_branch, model=a.rule_model)
            signs, qs, ok = [], [], True
            for run in rr:
                x = idx.get((run, a.rule_model, a.rule_branch, f))
                used = run
                if x is None and run in rescue:
                    x, used = idx.get((rescue[run], a.rule_model, a.rule_branch, f)), rescue[run]
                if x is None:
                    rec[run] = "not in input"
                    ok = False
                    qs.append(1.0)
                    continue
                sig = x["family_P"] is not None and x["family_P"] < a.alpha and x["branch_q"] < a.alpha
                rec[run] = "%s: change %s, family P %.2g, branch P %s, q %.2g" % (used, x["change"], x["family_P"] if x["family_P"] is not None else float("nan"),
                                                                                  "%.2g" % x["branch_P"] if x["branch_P"] is not None else "not written", x["branch_q"])
                qs.append(x["branch_q"] if x["family_P"] is not None and x["family_P"] < a.alpha else 1.0)
                signs.append((x["change"] or 0) > 0 and 1 or ((x["change"] or 0) < 0 and -1 or 0))
                ok = ok and sig
            rec["max_q_over_rule_runs"] = max(qs)
            rec["rule_runs_found"] = "%d of %d" % (len(signs), len(rr))
            rec["supported_expansion"] = ok and len(signs) == len(rr) and all(s > 0 for s in signs)
            rec["supported_contraction"] = ok and len(signs) == len(rr) and all(s < 0 for s in signs)
            rule.append(rec)
    params = dict(runs=sorted(runs), alpha=a.alpha, model=a.model, rule_runs=a.rule_runs, rescue=a.rescue, rule_branch=a.rule_branch, rule_model=a.rule_model, version=VERSION)
    from . import family as F
    S = F.Step(a.out, "cafe-branches", a.guard_config, False, [a.branches] + [x for x in (a.sampling,) if x], params, module="comparative")
    S.ask([])
    neg = sorted(b for b, r in role.items() if r.upper().startswith("NEG"))
    head = [PC.sampling_line(a.sampling), "CAFE5 outputs read, not run: %s" % "; ".join("%s = %s" % kv for kv in sorted(runs.items())),
            "branch = stem of the most recent common ancestor of the declared tips; tips missing from a tree are left out; a tip set that is not a clade gets no row (model table says so)",
            "branch q = Benjamini-Hochberg over EVERY family of the run for that branch; CAFE5 writes branch P only for families with family P < 0.05, the others enter with P = 1",
            "NEG control branches (role NEG...): %s; their significant counts are the background of the rule, not results" % (", ".join(neg) or "none declared"),
            "significance: family P < %g and branch q < %g; raw counts (branch P < %g, no correction) beside them" % (a.alpha, a.alpha, a.alpha)]
    mcols = ["run", "model", "lnL", "lambda_", "epsilon", "alpha", "folder"] + sorted({k for m in models for k in m if k.startswith("branch:")})
    S.write("cafe_models.tsv", models, mcols, head)
    S.write("cafe_family_branches.tsv", per, ["run", "model", "branch", "branch_role", "cafe_node", "family_id", "family_P", "branch_P", "branch_q", "change",
                                               "count_at_node", "families_in_run"], head)
    S.write("cafe_branch_summary.tsv", summ, ["run", "model", "branch", "branch_role", "families", "significant_q", "expansions_q", "contractions_q",
                                               "significant_change0_q", "change_not_read", "expansions_rawP", "contractions_rawP"], head)
    if rule:
        rr = [x.strip() for x in a.rule_runs.split(",") if x.strip()]
        S.write("cafe_rule.tsv", rule, ["family_id", "branch", "model"] + rr + ["max_q_over_rule_runs", "rule_runs_found", "supported_expansion", "supported_contraction"],
                head + ["declared rule: significant with the same sign in every rule run (%s) on branch %s, model %s; rescue %s" % (a.rule_runs, a.rule_branch, a.rule_model, a.rescue or "none")])
    S.finish()
    print("cafe-branches: %d models; %d family x branch rows" % (len(models), len(per)))
    return 0


# --------------------------------------------------------------------------------------------- miniprot (L78 b03_read_miniprot.py)
def read_hits(path):
    """miniprot GFF with ##PAF lines (--gff output): one hit per ##PAF line; identity, frameshift and stop from the next mRNA line"""
    hits, cur = [], None
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("##PAF"):
                f = line.rstrip("\n").split("\t")[1:]
                tags = {}
                for t in f[12:]:
                    p = t.split(":")
                    if len(p) >= 3:
                        tags[p[0]] = p[-1]
                cur = dict(query=f[0], qlen=int(f[1]), qs=int(f[2]), qe=int(f[3]), strand=f[4], target=f[5], ts=int(f[7]), te=int(f[8]),
                           AS=int(tags.get("AS", 0)), fs=int(tags.get("fs", 0)), st=int(tags.get("st", 0)), identity=None)
                hits.append(cur)
            elif cur is not None and "\tmRNA\t" in line:
                m = re.search(r"Identity=([0-9.]+)", line)
                if m and cur["identity"] is None:
                    cur["identity"] = float(m.group(1))
                m2, m3 = re.search(r"Frameshift=(\d+)", line), re.search(r"StopCodon=(\d+)", line)
                if m2:
                    cur["fs"] = max(cur["fs"], int(m2.group(1)))
                if m3:
                    cur["st"] = max(cur["st"], int(m3.group(1)))
                cur = None
    return hits


def merge_loci(hits):
    """overlapping hits of one target sequence (either strand) -> locus index per hit (PAF target coordinates: 0-based half-open)"""
    out, k, lt, le = [], -1, None, -1
    for h in sorted(hits, key=lambda h: (h["target"], h["ts"], h["te"])):
        if h["target"] != lt or h["ts"] >= le:
            k += 1
            lt, le = h["target"], h["te"]
        else:
            le = max(le, h["te"])
        h["locus"] = k
        out.append(h)
    return out


def _match_own(cand):
    """maximum bipartite matching of own proteins (keys) to loci (values: sets)"""
    match = {}

    def aug(q, seen):
        for l in sorted(cand[q]):
            if l in seen:
                continue
            seen.add(l)
            if l not in match or aug(match[l], seen):
                match[l] = q
                return True
        return False
    for q in sorted(cand):
        aug(q, set())
    return match


def cmd_miniprot_loci(a):
    try:
        gffs = PC.parse_hap_paths(a.gff, "--gff")
        if not gffs:
            raise PC.PortError("--gff GENOME=GFF is required")
        species = dict(x.split("=", 1) for x in (a.genome_species or []))
        qr, qcols, _, _ = K.read_tsv(a.queries, with_meta=True)
        if not {"query", "orthogroup", "query_species", "protein_id"} <= set(qcols):
            raise PC.PortError("%s: query table needs query, orthogroup, query_species, protein_id [, role]" % a.queries)
        Q = {r["query"]: r for r in qr}
        ann = collections.defaultdict(list)
        if a.annotated_genes:
            for r in K.read_tsv(a.annotated_genes):
                ann[(r["genome"], r["contig"])].append((int(r["start0"]), int(r["end"]), r["gene_id"], r.get("orthogroup", "")))
        counts_decl = {}
        if a.annotated_counts:
            for r in K.read_tsv(a.annotated_counts):
                counts_decl[(r["genome"], r["orthogroup"])] = int(r["n"])
        declared_groups = {x.strip() for x in (a.in_group or "").split(",") if x.strip()}
    except (PC.PortError, OSError, ValueError, KeyError) as e:
        return _fail(e)
    rows, locrows, unknown = [], [], collections.Counter()
    for g in sorted(gffs):
        H = []
        for h in read_hits(gffs[g]):
            q = Q.get(h["query"])
            if q is None:
                unknown[g] += 1
                continue
            if a.role and q.get("role", "member") != a.role:
                continue
            h.update(og=q["orthogroup"], qsp=q["query_species"], qid=q["protein_id"])
            h["cov"] = (h["qe"] - h["qs"]) / h["qlen"] if h["qlen"] else 0.0
            H.append(h)
        best = collections.defaultdict(float)
        for h in H:
            if h["identity"] is not None:
                best[h["query"]] = max(best[h["query"]], h["identity"])
        sp = species.get(g, "")
        own_best = {}
        for h in sorted((h for h in H if sp and h["qsp"] == sp), key=lambda h: -h["AS"]):
            own_best.setdefault(h["qid"], h)
        C = [h for h in H if h["cov"] >= a.min_cov and h["identity"] is not None and h["identity"] >= best[h["query"]] - a.identity_drop]
        for h in C:
            h["intact"] = h["cov"] >= a.intact_cov and h["fs"] == 0 and h["st"] == 0
        for o in sorted({h["og"] for h in H}):
            c = merge_loci([h for h in C if h["og"] == o])
            key = lambda h: (h["qid"], h["target"], h["ts"], h["te"])
            own = [h for h in own_best.values() if h["og"] == o]
            ck = {key(h): h["locus"] for h in c}
            annl = {ck[key(h)] for h in own if key(h) in ck}
            own_lost = sum(1 for h in own if key(h) not in ck)
            cand = collections.defaultdict(set)
            for h in c:
                if sp and h["qsp"] == sp and h["identity"] >= a.own_identity and h["cov"] >= a.own_cov:
                    cand[h["qid"]].add(h["locus"])
            match = _match_own(cand)
            any_own = set().union(*cand.values()) if cand else set()
            by = collections.defaultdict(list)
            for h in c:
                by[h["locus"]].append(h)
            L = []
            for lid in sorted(by):
                hs = sorted(by[lid], key=lambda h: -h["AS"])
                s0, e = min(h["ts"] for h in hs), max(h["te"] for h in hs)
                r = dict(genome=g, orthogroup=o, locus=lid, target=hs[0]["target"], start0=s0, end=e, strand=hs[0]["strand"], best_query=hs[0]["query"],
                         best_cov=round(max(h["cov"] for h in hs), 4), best_identity=max(h["identity"] for h in hs), intact=any(h["intact"] for h in hs),
                         n_queries=len({h["qid"] for h in hs}), annotated=lid in annl, annotated_matched=lid in match, own_protein_ge=lid in any_own,
                         span_kb=round((e - s0) / 1000, 3), flag_span_gt=(e - s0) > a.span_flag)
                if declared_groups:
                    r["from_in_group_query"] = any(h["qsp"] in declared_groups for h in hs)
                    r["from_other_query"] = any(h["qsp"] not in declared_groups for h in hs)
                if (g, r["target"]) in ann or a.annotated_genes:
                    gg = [x for x in ann.get((g, r["target"]), []) if x[0] < e and x[1] > s0]
                    r.update(n_genes_overlapped=len(gg), genes_overlapped=";".join(x[2] for x in gg), genes_overlapped_og=";".join(x[3] for x in gg))
                else:
                    r.update(n_genes_overlapped="not assessed: no annotated gene table", genes_overlapped="", genes_overlapped_og="")
                L.append(r)
            locrows += L
            new = [r for r in L if not r["annotated"]]
            n_ann = counts_decl.get((g, o))
            if n_ann is None:
                n_ann = len({q["protein_id"] for q in qr if q["orthogroup"] == o and sp and q["query_species"] == sp}) if sp else "not assessed: no species of the genome"
            ok_ann = bool(a.annotated_genes)
            rows.append(dict(genome=g, species=sp or "not declared", orthogroup=o, annotated_members=n_ann, loci=len(L), loci_intact=sum(1 for r in L if r["intact"]),
                             annotated_loci_found=sum(1 for r in L if r["annotated"]) if sp else "not assessed: no species of the genome",
                             own_members_whose_best_hit_failed_rule=own_lost if sp else "not assessed: no species of the genome",
                             new_loci=len(new) if sp else "not assessed: no species of the genome", new_loci_intact=sum(1 for r in new if r["intact"]) if sp else "",
                             annotated_loci_matched=len(match), loci_without_own_protein_ge=sum(1 for r in L if not r["own_protein_ge"]),
                             loci_best_identity_ge_cut=sum(1 for r in L if r["best_identity"] >= a.identity_report),
                             loci_best_identity_lt_cut=sum(1 for r in L if r["best_identity"] < a.identity_report),
                             new_loci_overlapping_other_annotated_gene=sum(1 for r in new if isinstance(r["n_genes_overlapped"], int) and r["n_genes_overlapped"] > 0) if ok_ann else "not assessed: no annotated gene table",
                             loci_flag_span=sum(1 for r in L if r["flag_span_gt"]),
                             loci_overlapping_ge2_annotated_genes=sum(1 for r in L if isinstance(r["n_genes_overlapped"], int) and r["n_genes_overlapped"] >= 2) if ok_ann else "not assessed: no annotated gene table"))
    params = {k: getattr(a, k) for k in ("min_cov", "identity_drop", "intact_cov", "own_identity", "own_cov", "span_flag", "identity_report", "role", "in_group")}
    params["version"] = VERSION
    from . import family as F
    S = F.Step(a.out, "miniprot-loci", a.guard_config, False, [a.queries] + list(gffs.values()) + [x for x in (a.annotated_genes, a.annotated_counts, a.sampling) if x], params, module="comparative")
    S.ask([])
    head = [PC.sampling_line(a.sampling),
            "counted hit: query coverage >= %g and identity >= best identity of that query in that genome - %g; locus = overlapping counted hits of one orthogroup on one target sequence (either strand)" % (a.min_cov, a.identity_drop),
            "intact locus: >= 1 counted hit with coverage >= %g, no frameshift, no in-frame stop; annotated locus = holds the best hit of a protein of the genome's own species (declared --genome-species)" % a.intact_cov,
            "own proteins matched one-to-one to loci where they align with identity >= %g and coverage >= %g (maximum bipartite matching)" % (a.own_identity, a.own_cov),
            "a locus is a candidate copy, not a gene: 'new' = no own protein's best hit in it; 'not found' is never 'absent' (a genome without hits has no row)",
            "hits of queries not in the query table: %s" % (", ".join("%s %d" % kv for kv in sorted(unknown.items())) or "none")]
    S.write("miniprot_counts.tsv", rows, list(rows[0].keys()) if rows else ["genome"], head)
    lcols = ["genome", "orthogroup", "locus", "target", "start0", "end", "strand", "best_query", "best_cov", "best_identity", "intact", "n_queries", "annotated",
             "annotated_matched", "own_protein_ge", "span_kb", "flag_span_gt"] + (["from_in_group_query", "from_other_query"] if declared_groups else []) + \
        ["n_genes_overlapped", "genes_overlapped", "genes_overlapped_og"]
    S.write("miniprot_loci.tsv", locrows, lcols, head)
    S.finish()
    print("miniprot-loci: %d genome x orthogroup rows; %d loci" % (len(rows), len(locrows)))
    return 0


# --------------------------------------------------------------------------------------------- command line
def _common(x):
    x.add_argument("--out", required=True)
    x.add_argument("--guard-config", default="", help="weave_guard.json (default: WEAVE_GUARD_CONFIG ...; 'none' = no guard)")
    x.add_argument("--sampling", default="", help="declared sampling table (what, value): panel, selection rule")
    x.set_defaults(guarded_by_step=True)
    return x


EXTRA = []          # (name, module) of further comparative commands, added in the order of the port ledger


def add_subparser(subparsers):
    p = subparsers.add_parser("comparative", help="readers of comparative program outputs on a species panel (CAFE5, miniprot, ...); no program is run")
    sub = p.add_subparsers(dest="comparative_command")
    c = _common(sub.add_parser("cafe-branches", help="CAFE5 outputs: model table, change / branch P / BH q per family and declared branch, declared rule over runs"))
    c.add_argument("--run", action="append", help="NAME=FOLDER of a finished CAFE5 run (repeat)")
    c.add_argument("--branches", required=True, help="table branch, tip [, role]: the stem of the MRCA of the tips; role NEG... = control branch")
    c.add_argument("--model", action="append", help="read only these models (default every *_results.txt)")
    c.add_argument("--alpha", type=float, default=0.05)
    c.add_argument("--rule-runs", default="", help="comma list of runs of a declared rule (supported = significant, same sign, in every rule run)")
    c.add_argument("--rule-branch", default="", help="branch of the rule")
    c.add_argument("--rule-model", default="Base")
    c.add_argument("--rescue", action="append", help="RUN=OTHER: a family missing from RUN is read from OTHER (declared amendment)")
    c.add_argument("--focus-family", action="append", help="family always listed in the rule table")
    c.set_defaults(func=cmd_cafe_branches)
    m = _common(sub.add_parser("miniprot-loci", help="miniprot alignments of declared queries: counted hits, loci, intact, annotated / new loci per genome x orthogroup"))
    m.add_argument("--gff", action="append", help="GENOME=miniprot GFF (with ##PAF lines) of one genome (repeat)")
    m.add_argument("--queries", required=True, help="table query, orthogroup, query_species, protein_id [, role]")
    m.add_argument("--role", default="member", help="use only queries of this role ('' = all)")
    m.add_argument("--genome-species", action="append", help="GENOME=SPECIES: the own species of a genome (annotated / new loci)")
    m.add_argument("--in-group", default="", help="comma list of query species of the in-group (flags loci found by in-group / other queries)")
    m.add_argument("--annotated-genes", default="", help="genome, contig, start0, end, gene_id [, orthogroup]: genes overlapped by a locus")
    m.add_argument("--annotated-counts", default="", help="genome, orthogroup, n: annotated members (default: own-species queries)")
    m.add_argument("--min-cov", type=float, default=0.50)
    m.add_argument("--identity-drop", type=float, default=0.10)
    m.add_argument("--intact-cov", type=float, default=0.80)
    m.add_argument("--own-identity", type=float, default=0.98)
    m.add_argument("--own-cov", type=float, default=0.90)
    m.add_argument("--span-flag", type=int, default=20_000)
    m.add_argument("--identity-report", type=float, default=0.70)
    m.set_defaults(func=cmd_miniprot_loci)
    from . import subsettrees, subloci, locusoutcomes
    for mod in EXTRA + [subsettrees, subloci, locusoutcomes]:
        (getattr(mod, "add_comparative", None) or mod.add_commands)(sub, _common)
    p.set_defaults(func=lambda a: (p.print_help() or 2))
    return p

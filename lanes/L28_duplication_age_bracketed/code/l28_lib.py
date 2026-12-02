"""L28 duplication age, simple model: speciation-bracketed duplication nodes from the existing subset trees.

Reuses (read-only import, nothing edited) the L08 package gfcgraph.reconcile:
  SpeciesTree, prune_species_tree, resolve_level, gene_tree_from_newick, roots (the same root ensemble as B4:
  min_dup (all tied roots), min_dup_min_loss, midpoint, outgroup Trichomycterus_rosablanca where present) and Rooted
  (species-overlap node call; duplication / speciation / unresolved; support rule SH-aLRT >= 80 AND UFBoot >= 95 from
  gfcgraph.settings; every node mapped to M = lowest species-tree node holding all species below it).
Bracket of a duplication node mapped to M (species-overlap / LCA reading as in L08): the duplication happened on the
species-tree branch that ends at M, i.e. AFTER the speciation at parent(M) (older bound) and BEFORE the speciation at M
(younger bound). M a tip species -> younger bound = present (one-sided). M the root of the pruned species tree -> no older
bound inside the sampled species (one-sided). No date: names of species-tree nodes only (no dated tree on disk).
"""
import os, sys, re, csv, json, glob, hashlib, math
sys.dont_write_bytecode = True
L08CODE = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\code"
if L08CODE not in sys.path:
    sys.path.insert(0, L08CODE)
import importlib
R = importlib.import_module("gfcgraph.reconcile")
from gfcgraph.settings import DEFAULTS as GSET

WL = r"F:\data\_WL_GFC_SD_closure_2026-11-29"
L08 = os.path.join(WL, "L08_copy_catalogue_hog_graph")
SUB = os.path.join(L08, "RESULTS", "tree_inputs_TRIM_CTL_2026-11-29", "subsets")
B4ROOT = os.path.join(L08, "RESULTS", "rebuilt_trees_TRIM_CTL_2026-11-29")
SPTREE = os.path.join(L08CODE, "fixtures", "family_trim", "trees", "species_tree_17sp_ASTRAL_collapsed.nwk")
SPTREE_FULL = os.path.join(L08CODE, "fixtures", "family_trim", "trees", "species_tree_17sp_ASTRAL.nwk")
GENE_CACHE = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L22_cache"
SD_COPIES = os.path.join(WL, "L04_SD_pair_groups", "RESULTS", "D09_SD_copies_2026-11-29.tsv")
LOCUS_PAIRS = os.path.join(WL, "L22_FC10_microsynteny_hog_glyphs", "RESULTS", "LOCUS_PAIRS_{fam}_2026-11-30.tsv")
D1_PAIRS = r"F:\data\manuscript_ready\_worklanes_2026-11-10_night\D1_dup_modes\tables\D1_pairs_modes.tsv"
ORTH_KS = r"F:\data\Siluriformes_comparative_v1.0\_orthogroup_discovery_2026-10-29\E4_Ks_dNdS\ortholog_kaks.tsv"
LIFTON_FIX = os.path.join(L08CODE, "fixtures", "family_{fam}", "{hap}.lifton.cut.gff3")
OUTGROUP = "Trichomycterus_rosablanca"
HAPSP = {"Clarias_gariepinus": "Gar", "Clarias_macrocephalus": "Mac"}
SPLIT = "N12"
REGION_GAP_BP = 500_000          # family-copy region rule of W32 / L22 (copies at most 500 kb apart); not a new threshold
FAMS = {"TRIM": "trim", "CTL": "ctl"}
FAMNAME = {"TRIM": "TRIM16-like", "CTL": "C-type lectin"}
# 2026-12-01 (lane L58): the family is a parameter. Families of the L08 registry (L08 code\families\<ID>.family.json) that are not in
# the two literals above are added from it; folders per family through sub_dir / b4_root / trees_dir (TRIM / CTL: SUB, B4ROOT, as before).
FAMREG = importlib.import_module("gfcgraph.families")
for _k, _d in FAMREG.registry().items():
    FAMS.setdefault(_k, _d["fixture"].replace("family_", "", 1)); FAMNAME.setdefault(_k, _d.label("l28", _d["name"]))
DEFAULT_FAMILIES = tuple(FAMREG.ordered_default_ids())          # ("TRIM", "CTL")


def sub_dir(fam):
    return FAMREG.subsets_dir(fam) if fam in FAMREG.registry() else SUB


def b4_root(fam):
    return FAMREG.results_dir(fam, "rebuilt_trees") if fam in FAMREG.registry() else B4ROOT


def trees_dir(fam):
    return os.path.join(FAMREG.work_root(fam), "b4_trees")


def run_label_and_tag(fams, date, record):
    """label line and file tag of an l28_run call (2026-12-01 fix round, verifier Y10 step 8). The default pair TRIM,CTL keeps the
    names of before (<date> for a record run, <date>_TEST otherwise). Any other family list puts its ids into the tag, so its
    files can never take the names of the TRIM / CTL tables. A family that is not of record is never labelled RUN OF RECORD."""
    fams = list(fams); label = "RUN OF RECORD" if record else "TEST TREES, NOT THE RUN OF RECORD"; tag = date + ("" if record else "_TEST")
    prop = [f for f in fams if f not in FAMREG.registry() or FAMREG.get(f)["status"] != "of_record"]
    if fams != list(DEFAULT_FAMILIES):
        tag = "_".join(fams) + "_" + tag
    if prop:
        label = f"PROPOSAL family run ({', '.join(prop)}: definition not decided by the author)" + ("" if record else "; TEST TREES"); tag = tag + ("_PROPOSAL" if record else "")
    return label, tag


def read_tsv(path):
    with open(path, encoding="utf-8") as f:
        lines = [l for l in f if not l.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def write_tsv(path, rows, header_comment, cols=None):
    cols = cols or (list(rows[0].keys()) if rows else [])
    with open(path, "w", encoding="utf-8", newline="") as f:
        for line in header_comment.strip().splitlines():
            f.write("# " + line + "\n")
        w = csv.DictWriter(f, cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r.get(k) is None else r.get(k)) for k in cols})


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


# ------------------------------------------------------------------------------------------------ species tree helpers
def species_tree():
    with open(SPTREE, encoding="utf-8") as f:
        return R.SpeciesTree(f.read())


def taxa_of(st, node):
    return sorted(s for s in st.leaves if st.bit[s] & st.mask[node])


def side_sets(st_full):
    """species on the Gar side and on the Mac side of the Gar-Mac split N12 (full reference tree)"""
    kids = sorted(k for k, p in st_full.parent.items() if p == SPLIT)
    sides = {k: set(taxa_of(st_full, k)) for k in kids}
    gar = next(v for v in sides.values() if "Clarias_gariepinus" in v)
    mac = next(v for v in sides.values() if "Clarias_macrocephalus" in v)
    return gar, mac


# ------------------------------------------------------------------------------------------------ trees
LEAF_RE = re.compile(r"([(,])([A-Za-z][A-Za-z0-9_.]*)(?=[:,)])")


def relabel(text, lab):
    """leaf ids of the subset FASTA -> 'Species|leaf id|subset' (as L08 b4_rebuilt_trees.relabel; an unknown leaf stops)"""
    def f(m):
        if m.group(2) not in lab:
            raise ValueError(f"leaf {m.group(2)} is not in the subset leaf map")
        return m.group(1) + lab[m.group(2)]
    return LEAF_RE.sub(f, text)


def min_support():
    return list((GSET["r3_min_support"])["high_confidence"])


_WARNED = set()


def b4_run_version(b4_dir):
    """gfcgraph_version of a B4 run folder ('' for a run made before 0.7.0, which wrote no such key). PATCH 2026-12-01 (L08 fix round,
    verifier F4, decision H7; backup beside this file: l28_lib.py.bak_before_L08_fixround_2026-12-01)."""
    out = set()
    for p in glob.glob(os.path.join(b4_dir, "B4_run_info_*.json")):
        with open(p, encoding="utf-8") as f:
            out.add(json.load(f).get("gfcgraph_version") or "")
    return "/".join(sorted(out)) if out else ""


def stored_group_kinds(b4_dir, fam):
    """{copy_id: group_kind} read from the STORED table B4_copies_<FAM>.tsv of a run made with gfcgraph >= 0.7.0, or None (with a
    printed warning) for an older run, whose tables hold no kind. Residual groups of a 0.7.x run are read here; they are never
    recounted with the full root ensemble of root_specs()."""
    p = os.path.join(b4_dir, f"B4_copies_{fam}.tsv"); rows = read_tsv(p) if os.path.exists(p) else []
    if rows and "group_kind" in rows[0]:
        return {r["copy_id"]: r["group_kind"] for r in rows}
    if ("kinds", b4_dir, fam) not in _WARNED:
        _WARNED.add(("kinds", b4_dir, fam)); print(f"WARNING (l28_lib): {b4_dir} holds no stored group_kind for {fam} (run made before gfcgraph 0.7.0): residual groups are not marked in its tables", flush=True)
    return None


def root_specs(taxa):
    """the FULL root ensemble (min_dup ties, min_dup_min_loss ties, midpoint, outgroup) used for the duplication brackets; the
    loss-aware subset is taken from it by loss_aware_keys(). Unchanged. Since gfcgraph 0.7.0 this is NOT the root set of the
    stored B4 scheme (loss-aware roots): group kinds (residual) come from stored_group_kinds(), not from a recount with this set."""
    if "root_specs" not in _WARNED:
        _WARNED.add("root_specs"); print("NOTE (l28_lib.root_specs): full root ensemble (sensitivity set of a gfcgraph >= 0.7.0 B4 run); residual kinds are read from the stored tables (stored_group_kinds), not recounted here", flush=True)
    return ["min_dup", "min_dup_min_loss", "midpoint"] + ([{"outgroup": [OUTGROUP]}] if OUTGROUP in taxa else [])


def reconcile_ensemble(newick, st_full, ms=None):
    """-> dict(gt, st (pruned), removed, collapsed, readings [(root key, Rooted)], skipped [(spec, reason)], split_state)"""
    gt = R.gene_tree_from_newick(newick)
    taxa = set(gt.leaf.values())
    st, removed, collapsed = R.prune_species_tree(st_full, taxa)
    ms = min_support() if ms is None else ms
    readings, skipped, seen = [], [], {}
    for spec in root_specs(taxa):
        try:
            for key, rt in R.roots(gt, st, spec):
                if rt in seen:                     # the same root edge named by two specifications (min_dup / min_dup_min_loss): one reading
                    seen[rt][0] += "+" + key; continue
                seen[rt] = [key]
                readings.append((seen[rt], R.Rooted(gt, st, rt, "species_overlap", ms, 0)))
        except R.RootError as e:
            skipped.append((str(spec), str(e)))
    readings = [(k[0], rd) for k, rd in readings]
    split_state = R.resolve_level(st_full, SPLIT, st, taxa)
    return dict(gt=gt, st=st, removed=removed, collapsed=collapsed, readings=readings, skipped=skipped, split_state=split_state, taxa=taxa)


def node_events(ens):
    """one record per clade (leaf-label set) that is called duplication or unresolved in at least one rooted reading.
    Per clade: per reading call / M / support; children clades from the first reading where it is a duplication-type node."""
    gt = ens["gt"]; out = {}; nread = len(ens["readings"])
    for ri, (key, rd) in enumerate(ens["readings"]):
        for k in rd.order:
            if not rd.kids[k]:
                continue
            leaves = frozenset(gt.label[i] for i in rd.leaves(k))
            rec = out.get(leaves)
            call = rd.call[k]
            if rec is None:
                if call not in ("duplication", "unresolved"):
                    # remember speciation calls only for clades that are already known; collected in a second pass
                    continue
                rec = out[leaves] = dict(leaves=leaves, calls={}, M={}, sup=None, children=None, is_root={})
            rec["calls"][key] = call; rec["M"][key] = rd.M[k]; rec["is_root"][key] = (k == "root")
            if call in ("duplication", "unresolved") and rec["children"] is None:
                rec["children"] = [frozenset(gt.label[i] for i in rd.leaves(c)) for c in rd.kids[k]]
                rec["sup"] = rd.sup[k]
    # second pass: calls of the same clades in readings where they are speciation (or absent)
    for ri, (key, rd) in enumerate(ens["readings"]):
        for k in rd.order:
            if not rd.kids[k]:
                continue
            leaves = frozenset(gt.label[i] for i in rd.leaves(k))
            if leaves in out and key not in out[leaves]["calls"]:
                out[leaves]["calls"][key] = rd.call[k]; out[leaves]["M"][key] = rd.M[k]; out[leaves]["is_root"][key] = (k == "root")
    for rec in out.values():
        rec["n_readings"] = nread
    return list(out.values())


def speciation_nodes(ens, level, keys=None):
    """clades called speciation and mapped to `level` in EVERY reading (root-stable; readings restricted to `keys` when given), with their children leaf sets"""
    gt = ens["gt"]; per = []
    for key, rd in ens["readings"]:
        if keys is not None and key not in keys:
            continue
        d = {}
        for k in rd.order:
            if rd.kids[k] and rd.call[k] == "speciation" and rd.M[k] == level:
                d[frozenset(gt.label[i] for i in rd.leaves(k))] = [frozenset(gt.label[i] for i in rd.leaves(c)) for c in rd.kids[k]]
        per.append(d)
    if not per:
        return []
    common = set(per[0])
    for d in per[1:]:
        common &= set(d)
    return [(c, per[0][c]) for c in common]


def species_of_label(lab):
    return lab.split("|")[0]


LOSS_AWARE = "loss-aware roots (min_dup_min_loss ties + outgroup where applicable)"
STRICT = "full B4 root ensemble (min_dup ties, min_dup_min_loss ties, midpoint, outgroup)"


def loss_aware_keys(keys):
    return [k for k in keys if "min_dup_min_loss" in k or "outgroup:" in k]


def classify_node(rec, st, st_full, gar_side, mac_side, split_ok, keys=None):
    """state, bracket and age class of one clade record (see module text). keys: the rooted readings that count (default all)."""
    if keys is not None:
        keys = set(keys)
        rec = dict(rec, calls={k: v for k, v in rec["calls"].items() if k in keys}, M={k: v for k, v in rec["M"].items() if k in keys},
                   is_root={k: v for k, v in rec["is_root"].items() if k in keys}, n_readings=len(keys))
    calls = rec["calls"]; n = rec["n_readings"]
    n_dup = sum(1 for v in calls.values() if v == "duplication")
    n_unr = sum(1 for v in calls.values() if v == "unresolved")
    n_spec = sum(1 for v in calls.values() if v == "speciation")
    n_abs = n - len(calls)
    Ms = sorted({m for k, m in rec["M"].items() if calls.get(k) in ("duplication", "unresolved")})
    M = Ms[0] if len(Ms) == 1 else ""
    is_root_any = any(rec["is_root"].values())
    if n == 0 or n_dup + n_unr == 0:
        return dict(state="NOT_CALLED_IN_THESE_READINGS", M="", M_all="", older_bound="", younger_bound="", bracket_kind="", age_class="", n_readings=n,
                    n_dup_supported=0, n_dup_unresolved_support=0, n_speciation=n_spec, n_clade_absent=n_abs)
    if n_dup == n and len(Ms) == 1:
        base = "STABLE_DUPLICATION"
    elif n_unr == n and len(Ms) == 1:
        base = "UNRESOLVED_SUPPORT"
    elif n_dup + n_unr == n and len(Ms) == 1:
        base = "UNRESOLVED_SUPPORT"      # support passes in some rooted readings only (a root edge changes the branch)
    else:
        base = "UNRESOLVED_ROOT"
    older = younger = ""; bracket_kind = ""
    if M:
        par = st.parent.get(M)
        older = par if par else "(above the root of the sampled species)"
        younger = M if M not in st.leaves else "(present: tip species)"
        bracket_kind = "two-sided" if (par and M not in st.leaves) else ("one-sided: after the split at " + par + " (tip)" if par else "one-sided: older than the root split of the sampled species")
    if base == "STABLE_DUPLICATION":
        state = "BRACKETED" if bracket_kind == "two-sided" else ("ONE_SIDED_TIP" if M in st.leaves else "ONE_SIDED_ROOT")
    else:
        state = base
    sp = {species_of_label(x) for x in rec["leaves"]}
    haps = {HAPSP[s] for s in sp if s in HAPSP}
    # age class relative to the Gar-Mac split (only from the mapped node; never forced)
    if not M:
        age = "not assigned (mapping differs between rooted readings)"
    elif not split_ok:
        age = "NOT_ASSESSABLE (N12 is not a node of the pruned species tree)"
    else:
        T = set(taxa_of(st, M))
        if (T & gar_side) and (T & mac_side):
            age = "before the Gar-Mac split"
        elif T <= gar_side:
            age = "after the split, Gar lineage" if "Gar" in haps else "after the split, Gar side, no Gar copy below"
        elif T <= mac_side:
            age = "after the split, Mac lineage" if "Mac" in haps else "after the split, Mac side, no Mac copy below"
        else:
            age = "outside Clariidae (no Clarias copy below)" if not (T & (gar_side | mac_side)) else "other"
    # loss / overlap (children species sets)
    ch = rec["children"] or []
    chsp = [{species_of_label(x) for x in c} for c in ch]
    union = set().union(*chsp) if chsp else set()
    inter = set.intersection(*chsp) if chsp else set()
    overlap = round(len(inter) / len(union), 3) if union else ""
    loss = bool(chsp) and any(s != union for s in chsp)
    sup = rec["sup"] or []
    return dict(state=state, M=M, M_all=";".join(Ms), older_bound=older, younger_bound=younger, bracket_kind=bracket_kind, age_class=age,
                n_readings=n, n_dup_supported=n_dup, n_dup_unresolved_support=n_unr, n_speciation=n_spec, n_clade_absent=n_abs,
                support_shalrt=sup[0] if len(sup) > 0 else "", support_ufboot=sup[1] if len(sup) > 1 else "", root_of_a_reading=is_root_any,
                n_leaves=len(rec["leaves"]), species_below=len(sp), Gar_leaves=sum(1 for x in rec["leaves"] if species_of_label(x) == "Clarias_gariepinus"),
                Mac_leaves=sum(1 for x in rec["leaves"] if species_of_label(x) == "Clarias_macrocephalus"),
                species_overlap_score=overlap, loss_inferred=loss, n_children=len(ch))


# ------------------------------------------------------------------------------------------------ genome context
class Context:
    """copies of one family with coordinates, regions (500-kb rule), gene ranks, SD overlap, pangene partners, D1 dS"""
    def __init__(self, fam, b4_dir, cluster_rule="500kb"):
        self.fam = fam; self.cluster_rule = cluster_rule
        e2e = read_tsv(os.path.join(b4_dir, f"B4_end_to_end_{fam}.tsv"))
        self.copies = {r["copy_id"]: r for r in e2e}
        self.b4_version = b4_run_version(b4_dir); self.group_kind = stored_group_kinds(b4_dir, fam)      # 2026-12-01: kinds as STORED by the run (None for a run before gfcgraph 0.7.0)
        lm = read_tsv(os.path.join(sub_dir(fam), f"{fam}_subset_leaf_map.tsv"))
        self.leafmap = lm
        self.copy_of_label = {f"{r['species']}|{r['leaf_id']}|{r['subset_id']}": r["copy_id"] for r in lm if r["copy_id"]}
        self.genes = {}
        for hap in ("Gar", "Mac"):
            f = sorted(glob.glob(os.path.join(GENE_CACHE, f"genes_{hap}_*.tsv")))[-1]
            rows = read_tsv(f); by = {}
            for g in rows:
                by.setdefault(g["chrom"], []).append((int(g["start"]), int(g["end"]), g["gid"]))
            for c in by:
                by[c].sort()
            self.genes[hap] = by
        self.gene_cache_files = [sorted(glob.glob(os.path.join(GENE_CACHE, f"genes_{h}_*.tsv")))[-1] for h in ("Gar", "Mac")]
        # family copy LOC ids (to subtract family members from intervening loci)
        self.fam_gids = {h: {c.split(":", 1)[1] for c, r in self.copies.items() if r["hap"] == h} for h in ("Gar", "Mac")}
        self._regions()
        self._sd()
        self._pairs()
        self._dS()

    def _regions(self):
        self.region_of = {}; self.regions = {}
        if self.cluster_rule.startswith("rank:"):
            self._rank_regions(int(self.cluster_rule.split(":")[1]))
        for hap in (() if self.cluster_rule.startswith("rank:") else ("Gar", "Mac")):
            by = {}
            for c, r in self.copies.items():
                if r["hap"] == hap and r["excluded_interval"] != "True":
                    by.setdefault(r["chrom"], []).append((int(r["start"]), int(r["end"]), c))
            for chrom, xs in by.items():
                xs.sort(); cur = [xs[0]]; end = xs[0][1]
                def close(cur):
                    rid = f"{self.fam}|{hap}|{chrom}:{cur[0][0]}-{max(x[1] for x in cur)}"
                    self.regions[rid] = dict(region_id=rid, hap=hap, chrom=chrom, start=cur[0][0], end=max(x[1] for x in cur), n_copies=len(cur), copies=[x[2] for x in cur])
                    for x in cur:
                        self.region_of[x[2]] = rid
                for x in xs[1:]:
                    if x[0] - end <= REGION_GAP_BP:
                        cur.append(x); end = max(end, x[1])
                    else:
                        close(cur); cur = [x]; end = x[1]
                close(cur)
        # correspondence (L22 locus pairs): a region belongs to a locus pair when it overlaps that pair's window on its haplotype
        self.locus_pairs = read_tsv(LOCUS_PAIRS.format(fam=self.fam)) if os.path.exists(LOCUS_PAIRS.format(fam=self.fam)) else []
        self.pair_of_region = {}
        for rid, g in self.regions.items():
            for lp in self.locus_pairs:
                c, s, e = lp[f"{g['hap']}_chrom"], int(lp[f"{g['hap']}_start"]), int(lp[f"{g['hap']}_end"])
                if c == g["chrom"] and g["start"] <= e and g["end"] >= s:
                    self.pair_of_region.setdefault(rid, []).append(lp["locus_pair_id"])

    def _rank_regions(self, dr):
        """OPTION (PROPOSAL until AD042): clusters from the L19 rank-first calls (label universe, original lane, delta_r_max = dr)"""
        p = os.path.join(WL, "L19_FC04_rank_first_clusters", "RESULTS", "FC04_candidate_membership_and_boundary_table_2026-11-30.tsv")
        for r in read_tsv(p):
            if r["rank_lane"] != "original" or int(r["delta_r_max"]) != dr:
                continue
            cps = [f"{r['hap']}:{x}" for x in r["copy_ids"].split(";") if f"{r['hap']}:{x}" in self.copies]
            if len(cps) < 2:
                continue
            rid = f"{self.fam}|{r['hap']}|{r['chrom']}:{r['start']}-{r['end']}|dr{dr}"
            self.regions[rid] = dict(region_id=rid, hap=r["hap"], chrom=r["chrom"], start=int(r["start"]), end=int(r["end"]), n_copies=len(cps), copies=cps)
            for c in cps:
                self.region_of[c] = rid

    def _sd(self):
        self.sd = {}
        for r in read_tsv(SD_COPIES):
            self.sd.setdefault((r["haplotype"], r["chrom"]), []).append((int(r["start"]), int(r["end"]), r["group_id"]))
        self.sd_groups_of = {}
        for c, r in self.copies.items():
            s, e = int(r["start"]), int(r["end"])
            self.sd_groups_of[c] = {g for a, b, g in self.sd.get((r["hap"], r["chrom"]), []) if a <= e and b >= s}

    def _pairs(self):
        self.partners = {c: set(x for x in r.get("genespace_pangene_partners", "").split(";") if x) for c, r in self.copies.items()}

    def _dS(self):
        """D1 pair dS (NG86 + JC, D1 lane), keyed by transcript ids -> copy ids through the LiftOn fixture GFF (gene -> mRNA)"""
        self.tx_of = {}
        for hap in ("Gar", "Mac"):
            p = LIFTON_FIX.format(fam=FAMS[self.fam], hap=hap)
            if not os.path.exists(p):
                continue
            with open(p, encoding="utf-8") as f:
                for line in f:
                    t = line.rstrip("\n").split("\t")
                    if len(t) > 8 and t[2] == "mRNA":
                        a = dict(x.split("=", 1) for x in t[8].split(";") if "=" in x)
                        g = a.get("Parent", "").replace("gene-", "")
                        self.tx_of.setdefault(f"{hap}:{g}", set()).add(a["ID"])
        want = {t for s in self.tx_of.values() for t in s}
        self.dS = {}
        if os.path.exists(D1_PAIRS):
            with open(D1_PAIRS, encoding="utf-8") as f:
                rd = csv.DictReader(f, delimiter="\t")
                for r in rd:
                    if r["a"] in want and r["b"] in want and r["dS"] not in ("", "nan"):
                        try:
                            v = float(r["dS"])
                        except ValueError:
                            continue
                        if not math.isnan(v):
                            self.dS[(r["hap"], frozenset((r["a"], r["b"])))] = v

    def pair_dS(self, a, b):
        h = self.copies[a]["hap"]; vals = []
        for ta in self.tx_of.get(a, ()):
            for tb in self.tx_of.get(b, ()):
                v = self.dS.get((h, frozenset((ta, tb))))
                if v is not None:
                    vals.append(v)
        return min(vals) if vals else None

    def between(self, a, b):
        """same-haplotype pair -> dict(same_chrom, bp, intervening_loci, intervening_family, intervening_other)"""
        ra, rb = self.copies[a], self.copies[b]
        if ra["chrom"] != rb["chrom"]:
            return dict(same_chrom=False)
        s1, e1, s2, e2 = int(ra["start"]), int(ra["end"]), int(rb["start"]), int(rb["end"])
        if s1 > s2:
            s1, e1, s2, e2 = s2, e2, s1, e1
        bp = max(0, s2 - e1)
        genes = self.genes[ra["hap"]].get(ra["chrom"], [])
        ids = {a.split(":", 1)[1], b.split(":", 1)[1]}
        inter = [g for g in genes if g[0] > e1 and g[1] < s2 and g[2] not in ids]
        fam = sum(1 for g in inter if g[2] in self.fam_gids[ra["hap"]])
        return dict(same_chrom=True, bp=bp, intervening_loci=len(inter), intervening_family=fam, intervening_other=len(inter) - fam)

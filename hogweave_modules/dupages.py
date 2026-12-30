"""dupages: speciation-bracketed duplication nodes, candidate ages per locus, organisation profiles and permutation tests
(port of lane L28 / WL12, l28_lib.py + l28_run.py; lane WL142 MS25). The code of L28 sat in the repository without a command.

    python -B hogweave_cli.py family dup-ages --units U.tsv --catalogue RUN/catalogue.tsv --species-tree SP.nwk --split-node N12 \
        --genome-species Gar=Clarias_gariepinus --genome-species Mac=Clarias_macrocephalus --leaf-map LEAVES.tsv --trees-dir TREES \
        --calibration CAL.tsv --genes Gar=Gar.gff3 --genes Mac=Mac.gff3 --out AGES

Method (unchanged from L28):
  * every gene tree is reconciled under an ENSEMBLE of roots (--roots: min_dup ties, min_dup_min_loss ties, midpoint, outgroup
    species); a clade (leaf set) called duplication or unresolved in at least one rooted reading is a node record;
  * per ROOT SET (--root-sets; a set of readings, e.g. `min_dup` = the author's rule, every fewest-duplication root; `full` = every
    reading; `loss_aware` = min_dup_min_loss + outgroup readings, as the lane's LA ensemble) a node is STABLE_DUPLICATION when every
    reading of the set calls it a supported duplication mapped to the same species-tree node M; UNRESOLVED_SUPPORT / UNRESOLVED_ROOT
    otherwise;
  * bracket of a stable node (species-overlap / LCA reading): AFTER the speciation at parent(M) (older bound) and BEFORE the speciation
    at M (younger bound); M a tip -> one-sided (younger bound = present); M the root of the pruned species tree -> one-sided;
  * age class relative to the declared split node (--split-node) and the declared genomes (--genome-species): before the split /
    after the split in one genome's lineage; NOT_ASSESSABLE when the split is not sampled in the tree;
  * a date is never given without its bracket: with --calibration (node, age_ma or age_min_ma / age_max_ma, source) every stable node
    gets the CANDIDATE date bracket "younger-bound age to older-bound age" and the source; without it "no calibration declared";
  * organisation of the cross-child same-genome copy pairs of each node (closest pair, intervening genes from --genes, tandem / same
    region / same contig / other contigs, shared declared segmental-duplication group), local amplification (every leaf a copy of one
    genome in one region; described as such, with the note that this pattern is also expected under concerted evolution), the
    conversion flag of the lane (two sister copies in one region whose declared positional partners differ);
  * per locus unit (declared locus pairs, else regions of >= 2 copies): the oldest stable node separating its copies (family
    diversification, with the unresolved count beside), locus establishment (a root-stable speciation node at the split with copies of
    two genomes of the unit on its two sides; with a declared positional pair across it), local amplification nodes;
  * tests: organisation statistics after - before the split, node-level values (mean over a node's genome rows), weight 1 / nodes per
    primary region (weighted and unweighted side by side), label permutation across nodes (B, seed), BH over the tests of the run; NEG
    control: age labels shuffled across nodes, --neg-datasets data sets of --neg-permutations each, share with P < 0.05 reported.
Sampling statement (written in every table): unit = node of a stable duplication with an age class; permutation of the before / after
label across nodes within the run; B and seed as given; NEG datasets as given."""
import collections
import glob
import hashlib
import math
import os
import random
import statistics

from . import contract as K
from . import portcommon as PC
from . import reconcile as R

STABLE = ("BRACKETED", "ONE_SIDED_TIP", "ONE_SIDED_ROOT")
ORG = ("tandem neighbours (no gene between the closest pair)", "same region", "same contig, other region", "different contigs")
STATS = ("fraction tandem neighbours", "fraction same region (incl. tandem)", "median log10(bp + 1) of the closest same-contig pair",
         "fraction sharing a declared segmental-duplication group", "median size of the largest region (copies)")
KEYS = ("tandem", "same_region", "logbp", "sd", "size")
NODE_BASE = ["root_set", "family_unit", "subset_id", "node_id", "state", "M", "M_all", "older_bound", "younger_bound", "bracket_kind", "age_class",
             "candidate_date_bracket", "calibration_source", "n_readings", "n_dup_supported", "n_dup_unresolved_support", "n_speciation", "n_clade_absent",
             "support", "n_leaves", "species_below", "local_amplification", "local_region", "concerted_evolution_note", "conversion_flag", "copies"]
TEST_COLS = ["root_set", "statistic", "weighted", "n_nodes_before", "n_nodes_after", "difference_after_minus_before", "P_perm", "q_BH", "tests_in_run",
             "permutations", "seed", "kind", "NEG_share_P_below_0.05", "NEG_datasets"]


# --------------------------------------------------------------------------------------------- reading the inputs
def read_leaf_map(path):
    rows, cols, _, _ = K.read_tsv(path, with_meta=True)
    miss = [c for c in ("subset_id", "leaf_id", "species", "copy_id") if c not in cols]
    if miss:
        raise PC.PortError("%s: leaf map needs subset_id, leaf_id, species, copy_id (missing %s)" % (path, ", ".join(miss)))
    by = collections.defaultdict(list)
    for r in rows:
        by[r["subset_id"]].append(r)
    return by


def relabel(text, leaves, sid):
    """leaf ids -> 'Species|leaf id|subset'; an unknown leaf stops (as the lane)"""
    import re
    lab = {r["leaf_id"]: "%s|%s|%s" % (r["species"], r["leaf_id"], sid) for r in leaves}

    def f(m):
        if m.group(2) not in lab:
            raise PC.PortError("tree %s: leaf %s is not in the leaf map" % (sid, m.group(2)))
        return m.group(1) + lab[m.group(2)]
    return re.sub(r"([(,])([A-Za-z][A-Za-z0-9_.]*)(?=[:,)])", f, text)


def root_specs(names, taxa):
    out = []
    for n in names:
        if n.startswith("outgroup:"):
            sp = n.split(":", 1)[1].split("+")
            if set(sp) & taxa:
                out.append({"outgroup": sp})
        else:
            out.append(n)
    return out


def reading_sets(keys, wanted):
    """keys of the readings (spec names joined by '+') -> {root set: [keys]}"""
    out = {}
    for w in wanted:
        if w == "full":
            out[w] = list(keys)
        elif w == "min_dup":
            out[w] = [k for k in keys if any(p.startswith("min_dup#") for p in k.split("+"))]
        elif w == "loss_aware":
            out[w] = [k for k in keys if "min_dup_min_loss" in k or "outgroup:" in k]
        elif w == "midpoint":
            out[w] = [k for k in keys if "midpoint" in k]
        else:
            raise PC.PortError("root set %r is not one of full, min_dup, loss_aware, midpoint" % w)
    return out


# --------------------------------------------------------------------------------------------- reconciliation per tree
def ensemble(newick, st_full, spec_names, min_support):
    gt = R.gene_tree_from_newick(newick)
    taxa = set(gt.leaf.values())
    st, removed, collapsed = R.prune_species_tree(st_full, taxa)
    readings, skipped, seen = [], [], {}
    for spec in root_specs(spec_names, taxa):
        try:
            for key, rt in R.roots(gt, st, spec):
                if rt in seen:
                    seen[rt][0] += "+" + key
                    continue
                seen[rt] = [key]
                readings.append((seen[rt], R.Rooted(gt, st, rt, "species_overlap", min_support, 0)))
        except R.RootError as e:
            skipped.append((str(spec), str(e)))
    readings = [(k[0], rd) for k, rd in readings]
    return dict(gt=gt, st=st, removed=removed, readings=readings, skipped=skipped, taxa=taxa)


def node_events(ens):
    gt = ens["gt"]
    out = {}
    for key, rd in ens["readings"]:
        for k in rd.order:
            if not rd.kids[k]:
                continue
            leaves = frozenset(gt.label[i] for i in rd.leaves(k))
            rec = out.get(leaves)
            call = rd.call[k]
            if rec is None:
                if call not in ("duplication", "unresolved"):
                    continue
                rec = out[leaves] = dict(leaves=leaves, calls={}, M={}, sup=None, children=None, is_root={})
            rec["calls"][key] = call
            rec["M"][key] = rd.M[k]
            rec["is_root"][key] = (k == "root")
            if call in ("duplication", "unresolved") and rec["children"] is None:
                rec["children"] = [frozenset(gt.label[i] for i in rd.leaves(c)) for c in rd.kids[k]]
                rec["sup"] = rd.sup[k]
    for key, rd in ens["readings"]:
        for k in rd.order:
            if not rd.kids[k]:
                continue
            leaves = frozenset(gt.label[i] for i in rd.leaves(k))
            if leaves in out and key not in out[leaves]["calls"]:
                out[leaves]["calls"][key] = rd.call[k]
                out[leaves]["M"][key] = rd.M[k]
                out[leaves]["is_root"][key] = (k == "root")
    for rec in out.values():
        rec["n_readings"] = len(ens["readings"])
    return list(out.values())


def speciation_nodes(ens, level, keys):
    gt, per = ens["gt"], []
    for key, rd in ens["readings"]:
        if key not in keys:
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


class Split:
    """the declared split node and the genomes on its sides"""

    def __init__(self, st_full, node, genome_species):
        if node not in st_full.mask:
            raise PC.PortError("split node %s is not a node of the species tree" % node)
        self.node, self.gs = node, genome_species
        self.sides = {k: set(st_full.taxa(k)) for k in st_full.children(node)}
        self.side_genomes = {k: sorted(h for h, s in genome_species.items() if s in v) for k, v in self.sides.items()}
        self.label = " | ".join("+".join(g) or "no declared genome" for g in self.side_genomes.values())

    def before(self):
        return "before the split %s (%s)" % (self.node, self.label)

    def age(self, T, haps):
        hit = [k for k, v in self.sides.items() if T & v]
        if len(hit) >= 2:
            return self.before()
        if len(hit) == 1:
            g = self.side_genomes[hit[0]]
            below = sorted(set(g) & haps)
            if below:
                return "after the split, %s lineage" % "+".join(below)
            return "after the split, %s side, no copy of %s below" % ("+".join(g) or "undeclared", "+".join(g) or "a declared genome")
        return "outside the split clade (no copy of a declared genome below)"


def classify(rec, st, split, split_ok, hap_of_species, keys):
    keys = set(keys)
    calls = {k: v for k, v in rec["calls"].items() if k in keys}
    Mk = {k: v for k, v in rec["M"].items() if k in keys}
    n = len(keys)
    n_dup = sum(1 for v in calls.values() if v == "duplication")
    n_unr = sum(1 for v in calls.values() if v == "unresolved")
    n_spec = sum(1 for v in calls.values() if v == "speciation")
    n_abs = n - len(calls)
    Ms = sorted({m for k, m in Mk.items() if calls.get(k) in ("duplication", "unresolved")})
    M = Ms[0] if len(Ms) == 1 else ""
    base = dict(n_readings=n, n_dup_supported=n_dup, n_dup_unresolved_support=n_unr, n_speciation=n_spec, n_clade_absent=n_abs, M_all=";".join(Ms))
    if n == 0 or n_dup + n_unr == 0:
        return dict(base, state="NOT_CALLED_IN_THESE_READINGS", M="", older_bound="", younger_bound="", bracket_kind="", age_class="")
    if n_dup == n and len(Ms) == 1:
        state = "STABLE_DUPLICATION"
    elif n_dup + n_unr == n and len(Ms) == 1:
        state = "UNRESOLVED_SUPPORT"
    else:
        state = "UNRESOLVED_ROOT"
    older = younger = kind = ""
    if M:
        par = st.parent.get(M)
        older = par if par else "(above the root of the sampled species)"
        younger = M if M not in st.leaves else "(present: tip species)"
        kind = "two-sided" if (par and M not in st.leaves) else ("one-sided: after the split at %s (tip)" % par if par else "one-sided: older than the root split of the sampled species")
    if state == "STABLE_DUPLICATION":
        state = "BRACKETED" if kind == "two-sided" else ("ONE_SIDED_TIP" if M in st.leaves else "ONE_SIDED_ROOT")
    haps = {hap_of_species[x.split("|")[0]] for x in rec["leaves"] if x.split("|")[0] in hap_of_species}
    if not M:
        age = "not assigned (mapping differs between rooted readings)"
    elif not split_ok:
        age = "NOT_ASSESSABLE (the split %s is not sampled in this tree)" % split.node
    else:
        age = split.age(set(st.taxa(M)), haps)
    return dict(base, state=state, M=M, older_bound=older, younger_bound=younger, bracket_kind=kind, age_class=age)


def read_calibration(path):
    if not path:
        return {}, "no calibration declared"
    rows, cols, _, _ = K.read_tsv(path, with_meta=True)
    if "node" not in cols or "source" not in cols or not ({"age_ma"} <= set(cols) or {"age_min_ma", "age_max_ma"} <= set(cols)):
        raise PC.PortError("%s: calibration needs node, source and age_ma (or age_min_ma, age_max_ma)" % path)
    cal = {}
    for r in rows:
        lo = r.get("age_min_ma") or r.get("age_ma")
        hi = r.get("age_max_ma") or r.get("age_ma")
        cal[r["node"]] = (float(lo), float(hi), r["source"])
    return cal, "calibration %s (%s)" % (os.path.basename(path), "; ".join(sorted({v[2] for v in cal.values()})))


def date_bracket(c, cal):
    if not cal:
        return "no calibration declared", ""
    if c["state"] not in STABLE:
        return "no date: node not stable", ""
    yb, ob = c["younger_bound"], c["older_bound"]
    young = (0.0, 0.0, "present") if yb.startswith("(present") else cal.get(yb)
    old = None if ob.startswith("(above") else cal.get(ob)
    if young is None:
        return "no date: younger bound %s not calibrated" % yb, ""
    if old is None:
        return "candidate: older than %.4g Ma (one-sided; older bound %s%s)" % (young[0], ob, "" if ob.startswith("(above") else " not calibrated"), young[2]
    return "candidate: between %.4g and %.4g Ma (after %s, before %s)" % (young[0], old[1], ob, yb), "; ".join(sorted({young[2], old[2]}))


# --------------------------------------------------------------------------------------------- genome context
class Context:
    def __init__(self, cat, genes, regions_by_copy, region_gap, sd, partners, pair_ds):
        self.copies = {c["copy_id"]: c for c in cat if c.get("contig")}
        self.genes = genes
        self.sd, self.partners, self.pair_ds = sd, partners, pair_ds
        self.region_of, self.regions = {}, {}
        if regions_by_copy:
            for c, rid in regions_by_copy.items():
                self.region_of[c] = rid
                self.regions.setdefault(rid, []).append(c)
            self.region_rule = "declared regions"
        else:
            by = collections.defaultdict(list)
            for c, r in self.copies.items():
                by[(r["haplotype"], r["contig"])].append((int(r["start0"]), int(r["end"]), c))
            for (h, ctg), xs in by.items():
                xs.sort()
                cur, end = [xs[0]], xs[0][1]
                for x in xs[1:] + [None]:
                    if x is not None and x[0] - end <= region_gap:
                        cur.append(x)
                        end = max(end, x[1])
                        continue
                    rid = "%s|%s:%d-%d" % (h, ctg, cur[0][0], max(y[1] for y in cur))
                    self.regions[rid] = [y[2] for y in cur]
                    for y in cur:
                        self.region_of[y[2]] = rid
                    if x is not None:
                        cur, end = [x], x[1]
            self.region_rule = "copies at most %d bp apart (gap rule)" % region_gap

    def between(self, a, b):
        ra, rb = self.copies[a], self.copies[b]
        s1, e1, s2, e2 = int(ra["start0"]), int(ra["end"]), int(rb["start0"]), int(rb["end"])
        if s1 > s2:
            s1, e1, s2, e2 = s2, e2, s1, e1
        g = self.genes.get(ra["haplotype"])
        if g is None:
            return None
        inter = [x for x in g.get(ra["contig"], []) if x[0] >= e1 and x[1] <= s2]
        return len(inter)


def organise(ctx, rec, copy_of_label, haps):
    out = {}
    cc = [[copy_of_label.get(x) for x in c] for c in (rec["children"] or [])]
    cc = [[x for x in c if x and x in ctx.copies] for c in cc]
    for h in haps:
        sides = [[x for x in c if ctx.copies[x]["haplotype"] == h] for c in cc]
        pairs = [(a, b) for i in range(len(sides)) for j in range(i + 1, len(sides)) for a in sides[i] for b in sides[j]]
        d = dict(n_pairs=len(pairs))
        if pairs:
            best = None
            for a, b in pairs:
                ra, rb = ctx.copies[a], ctx.copies[b]
                if ra["contig"] == rb["contig"]:
                    s1, e1, s2, e2 = int(ra["start0"]), int(ra["end"]), int(rb["start0"]), int(rb["end"])
                    bp = 0 if (s1 < e2 and s2 < e1) else max(s1, s2) - min(e1, e2)
                    if best is None or bp < best[0]:
                        best = (bp, a, b)
            regs = [set(ctx.region_of.get(x) for x in s) - {None} for s in sides]
            same_region = any(regs[i] & regs[j] for i in range(len(regs)) for j in range(i + 1, len(regs)))
            allr = set().union(*regs)
            d["region_size_max"] = max((len(ctx.regions[r]) for r in allr), default="")
            if ctx.sd is not None:
                sdg = [set().union(*[ctx.sd.get(x, set()) for x in s]) if s else set() for s in sides]
                d["sd_same_group"] = any(sdg[i] & sdg[j] for i in range(len(sdg)) for j in range(i + 1, len(sdg)))
            else:
                d["sd_same_group"] = "not assessed: no segmental-duplication table"
            if best is not None:
                bt = ctx.between(best[1], best[2])
                d.update(min_bp=best[0], closest_pair="%s|%s" % (best[1], best[2]))
                if bt is None:
                    d.update(intervening_genes="not assessed: no gene table", tandem="not assessed: no gene table")
                    d["org_class"] = ORG[1] if same_region else ORG[2]
                else:
                    d.update(intervening_genes=bt, tandem=bt == 0)
                    d["org_class"] = ORG[0] if bt == 0 else ORG[1] if same_region else ORG[2]
            else:
                d.update(min_bp="", tandem=False)
                d["org_class"] = ORG[1] if same_region else ORG[3]
            if ctx.pair_ds is not None:
                ds = [ctx.pair_ds[frozenset((a, b))] for a, b in pairs if frozenset((a, b)) in ctx.pair_ds]
                d.update(dS_median=round(statistics.median(ds), 4) if ds else "", dS_pairs=len(ds))
            d["primary_region"] = ctx.region_of.get(best[1]) if best else (sorted(allr)[0] if allr else "")
        out[h] = d
    leaves = [copy_of_label.get(x) for x in rec["leaves"]]
    if all(leaves) and all(x in ctx.copies for x in leaves):
        hs = {ctx.copies[x]["haplotype"] for x in leaves}
        rs = {ctx.region_of.get(x) for x in leaves}
        out["local_amplification"] = len(hs) == 1 and len(rs) == 1 and None not in rs
        out["local_region"] = next(iter(rs)) if out["local_amplification"] else ""
    else:
        out["local_amplification"], out["local_region"] = False, ""
    conv = ""
    if len(rec["leaves"]) == 2 and all(leaves) and all(x in ctx.copies for x in leaves):
        a, b = leaves
        if ctx.copies[a]["haplotype"] == ctx.copies[b]["haplotype"] and ctx.region_of.get(a) and ctx.region_of.get(a) == ctx.region_of.get(b):
            if ctx.partners is None:
                conv = "not assessed: no positional pair table"
            else:
                pa, pb = ctx.partners.get(a, set()), ctx.partners.get(b, set())
                if pa and pb and not (pa & pb):
                    conv = "tree sisters within one genome, same region, declared positional partners differ (%s / %s)" % (";".join(sorted(pa)), ";".join(sorted(pb)))
                elif pa and pb:
                    conv = "no: positional partners shared"
                else:
                    conv = "not assessable: a positional partner is missing"
    out["conversion_flag"] = conv
    return out


# --------------------------------------------------------------------------------------------- tests
def _wmedian(xs, ws):
    o = sorted(zip(xs, ws))
    tot = sum(w for _, w in o)
    c = 0.0
    for x, w in o:
        c += w
        if c >= tot / 2.0:
            return x
    return o[-1][0]


def collapse(P):
    by = collections.defaultdict(list)
    for p in P:
        by[p["node_id"]].append(p)
    out = []
    for n, rs in by.items():
        def m(k):
            v = [float(r[k]) for r in rs if r[k] is not None]
            return sum(v) / len(v) if v else None
        out.append(dict(node_id=n, after=rs[0]["after"], cluster=rs[0]["cluster"], **{k: m(k) for k in KEYS}))
    cnt = collections.Counter(o["cluster"] for o in out)
    for o in out:
        o["w"] = 1.0 / cnt[o["cluster"]]
    return out


def stat_values(N, labels, weighted):
    vals = []
    for key in KEYS:
        a = [(n[key], n["w"] if weighted else 1.0) for n, l in zip(N, labels) if l and n[key] is not None]
        b = [(n[key], n["w"] if weighted else 1.0) for n, l in zip(N, labels) if not l and n[key] is not None]
        if not a or not b:
            vals.append(None)
        elif key in ("tandem", "same_region", "sd"):
            vals.append(sum(x * w for x, w in a) / sum(w for _, w in a) - sum(x * w for x, w in b) / sum(w for _, w in b))
        else:
            vals.append(_wmedian(*zip(*a)) - _wmedian(*zip(*b)))
    return vals


def perm_test(N, B, rng, weighted):
    lab = [n["after"] for n in N]
    obs = stat_values(N, lab, weighted)
    ge = [0] * len(obs)
    for _ in range(B):
        perm = lab[:]
        rng.shuffle(perm)
        s = stat_values(N, perm, weighted)
        for i, (x, o) in enumerate(zip(s, obs)):
            if x is not None and o is not None and abs(x) >= abs(o) - 1e-12:
                ge[i] += 1
    return obs, [((g + 1) / (B + 1)) if o is not None else None for g, o in zip(ge, obs)]


def bh(ps):
    n = len(ps)
    o = sorted(range(n), key=lambda i: ps[i])
    q, prev = [0.0] * n, 1.0
    for r in range(n - 1, -1, -1):
        prev = min(prev, ps[o[r]] * n / (r + 1))
        q[o[r]] = prev
    return q


# --------------------------------------------------------------------------------------------- command
def _kv(items, what):
    d = {}
    for x in items or []:
        k, sep, v = x.partition("=")
        if not sep:
            raise PC.PortError("%s %r is not KEY=VALUE" % (what, x))
        d[k] = v
    return d


def _pairs_table(path, a="copy_a", b="copy_b"):
    rows, cols, _, _ = K.read_tsv(path, with_meta=True)
    if a not in cols or b not in cols:
        raise PC.PortError("%s: needs columns %s, %s" % (path, a, b))
    return rows


def cmd_dupages(a):
    from . import family as F
    try:
        units, seeded = F.read_units(a.units, F._allow(a))
        cat = F.read_catalogue(a.catalogue)[0] if a.catalogue else []
        with open(a.species_tree, encoding="utf-8") as fh:
            st_full = R.SpeciesTree(fh.read())
        gs = _kv(a.genome_species, "--genome-species")
        if not gs:
            raise PC.PortError("--genome-species HAP=SPECIES is required (at least one declared genome)")
        for h, s in gs.items():
            if s not in st_full.leaves:
                raise PC.PortError("species %s of genome %s is not a leaf of the species tree" % (s, h))
        if a.split_node == st_full.root:
            raise PC.PortError("the split node is the root of the species tree: no lineage before it can be sampled")
        hap_of_species = {s: h for h, s in gs.items()}
        split = Split(st_full, a.split_node, gs)
        lm = read_leaf_map(a.leaf_map)
        unit_copies = {u["copy_id"] for u in units}
        cal, cal_text = read_calibration(a.calibration)
        specs = [x.strip() for x in a.roots.split(",") if x.strip()]
        root_sets = [x.strip() for x in a.root_sets.split(",") if x.strip()]
        reading_sets([], root_sets)
        ms = [float(x) for x in a.min_support.split(",")] if a.min_support.lower() != "none" else None
        regions_by_copy = {r["copy_id"]: r[a.region_col] for r in K.read_tsv(a.regions)} if a.regions else None
        sd = None
        if a.sd_groups:
            sd = collections.defaultdict(set)
            for r in K.read_tsv(a.sd_groups):
                sd[r["copy_id"]].add(r["group_id"])
        partners = None
        if a.positional_pairs:
            partners = collections.defaultdict(set)
            for r in _pairs_table(a.positional_pairs):
                partners[r["copy_a"]].add(r["copy_b"])
                partners[r["copy_b"]].add(r["copy_a"])
        pair_ds = {frozenset((r["copy_a"], r["copy_b"])): float(r["dS"]) for r in _pairs_table(a.pair_ds) if r.get("dS") not in ("", "nan", None)} if a.pair_ds else None
        locus_pairs = collections.defaultdict(list)
        if a.locus_pairs:
            for r in K.read_tsv(a.locus_pairs):
                locus_pairs[r["locus_pair_id"]].append(r["region_id"])
        genes = {h: PC.read_gene_starts(p) for h, p in PC.parse_hap_paths(a.genes, "--genes").items()}
        trees = {}
        for sid in sorted(lm):
            fs = sorted(glob.glob(os.path.join(a.trees_dir, a.tree_glob.format(subset=sid)))) if a.trees_dir else []
            trees[sid] = fs[0] if fs else ""
        for x in a.tree or []:
            sid, _, p = x.partition("=")
            trees[sid] = p
        declared, dcols = PC.declared_confounders(a.confounders)
    except (PC.PortError, F.FamilyError, OSError, ValueError) as e:
        return F._fail(e)
    ctx = Context(cat, genes, regions_by_copy, a.region_gap, sd, partners, pair_ds)
    haps = sorted(gs)
    copy_of_label = {}
    for sid, rows in lm.items():
        for r in rows:
            if r["copy_id"] and r["copy_id"] in unit_copies:
                copy_of_label["%s|%s|%s" % (r["species"], r["leaf_id"], sid)] = r["copy_id"]
    tree_rows, nodes, spec_split = [], [], collections.defaultdict(list)
    for sid in sorted(trees):
        p = trees[sid]
        if not p or not os.path.isfile(p):
            tree_rows.append(dict(subset_id=sid, state="not assessed: no tree file"))
            continue
        with open(p, encoding="utf-8") as fh:
            try:
                nwk = relabel(fh.read(), lm.get(sid, []), sid)
            except PC.PortError as e:
                tree_rows.append(dict(subset_id=sid, state="refused: %s" % e))
                continue
        ens = ensemble(nwk, st_full, specs, ms)
        sstate, sreason = R.level_state(st_full, a.split_node, ens["taxa"])
        split_ok = sstate != R.NOT_ASSESSABLE
        evs = node_events(ens)
        keys = [k for k, _ in ens["readings"]]
        sets = reading_sets(keys, root_sets)
        for rs, ks in sets.items():
            spec_split[rs] += speciation_nodes(ens, a.split_node, set(ks)) if split_ok and ks else []
        tree_rows.append(dict(subset_id=sid, state="read", tree_file=os.path.basename(p), tree_md5=F.md5(p), leaves=len(ens["gt"].leaf), readings=len(keys),
                              root_keys=";".join(keys), roots_not_applicable="; ".join("%s: %s" % x for x in ens["skipped"]),
                              species_removed_by_pruning=";".join(ens["removed"]), split_state=sstate, split_reason=sreason, duplication_type_clades=len(evs),
                              **{"readings_in_%s" % rs: len(ks) for rs, ks in sets.items()}))
        for rec in evs:
            nid = "%s:%s" % (sid, hashlib.md5(";".join(sorted(rec["leaves"])).encode()).hexdigest()[:10])
            o = organise(ctx, rec, copy_of_label, haps) if ctx.copies else None
            copies = [copy_of_label.get(x) for x in sorted(rec["leaves"])]
            for rs, ks in sets.items():
                c = classify(rec, ens["st"], split, split_ok, hap_of_species, ks)
                db, dsrc = date_bracket(c, cal)
                row = dict(root_set=rs, family_unit=";".join(sorted({u["unit_id"] for u in units})), subset_id=sid, node_id=nid, candidate_date_bracket=db,
                           calibration_source=dsrc, support="/".join("%g" % x for x in (rec["sup"] or [])), n_leaves=len(rec["leaves"]),
                           species_below=len({x.split("|")[0] for x in rec["leaves"]}), copies=";".join(x for x in copies if x), _children=rec["children"], **c)
                row["depth_of_M"] = st_full.depth.get(c["M"], "") if c["M"] else ""
                for h in haps:
                    row["%s_leaves" % h] = sum(1 for x in rec["leaves"] if hap_of_species.get(x.split("|")[0]) == h)
                if o is None:
                    row.update(local_amplification="not assessed: no catalogue", local_region="", conversion_flag="not assessed: no catalogue")
                else:
                    row.update(local_amplification=o["local_amplification"], local_region=o["local_region"], conversion_flag=o["conversion_flag"])
                    for h in haps:
                        for k in ("n_pairs", "org_class", "min_bp", "intervening_genes", "tandem", "sd_same_group", "region_size_max", "primary_region", "closest_pair", "dS_median", "dS_pairs"):
                            row["%s_%s" % (h, k)] = o[h].get(k, "")
                        if a.orthologue_ks and o[h].get("dS_median", "") != "":
                            row["%s_Ks_ratio_age_APPROX" % h] = round(o[h]["dS_median"] / a.orthologue_ks, 3)
                row["concerted_evolution_note"] = PC.CONCERTED_NOTE if row.get("local_amplification") is True else ""
                nodes.append(row)
    loci = locus_ages(ctx, nodes, spec_split, copy_of_label, locus_pairs, haps, root_sets)
    profiles, tests = run_tests(nodes, haps, split, root_sets, a)
    for n in nodes:                                     # confounders of a node: span of its closest same-contig pair
        for h in haps:
            cp = n.get("%s_closest_pair" % h, "")
            if cp:
                x, y = cp.split("|")
                rx, ry = ctx.copies[x], ctx.copies[y]
                n.update(haplotype=h, contig=rx["contig"], start0=min(int(rx["start0"]), int(ry["start0"])), end=max(int(rx["end"]), int(ry["end"])),
                         source="+".join(sorted({rx.get("model_source") or rx.get("source", ""), ry.get("model_source") or ry.get("source", "")})), copy_id=x)
                break
    pctx = PC.context_from_args(a, nodes)
    conf = PC.attach_confounders(nodes, pctx, declared, dcols)
    for n in nodes:
        n["org_class_closest"] = n.get("%s_org_class" % n.get("haplotype", ""), "") or "not assessed: no same-genome pair"
    params = dict(roots=specs, root_sets=root_sets, min_support=ms, split_node=a.split_node, genome_species=gs, region_gap=a.region_gap, region_rule=ctx.region_rule,
                  permutations=a.permutations, seed=a.seed, neg_datasets=a.neg_datasets, neg_permutations=a.neg_permutations, calibration=cal_text,
                  species_tree_md5=st_full.md5)
    inputs = [a.units, a.species_tree, a.leaf_map] + [x for x in (a.catalogue, a.calibration, a.regions, a.sd_groups, a.positional_pairs, a.pair_ds, a.locus_pairs,
                                                                   a.confounders, a.sampling) if x] + [p for p in trees.values() if p] + pctx.inputs
    S = F.Step(a.out, "dup-ages", a.guard_config, seeded, inputs, params)
    S.ask(sorted(unit_copies))
    sampling = ("sampling (tests): unit = node of a stable duplication with an age class (one value per node: mean of its genome rows); rule = the before / after "
                "label permuted across nodes of the run; B = %d; seed = %d; NEG = %d label-shuffled data sets of %d permutations" % (a.permutations, a.seed, a.neg_datasets, a.neg_permutations))
    head = PC.standard_header(set(haps), a, dcols, [
        "CANDIDATE ages: a bracket names species-tree nodes; a date appears only beside its bracket and its calibration source (%s)" % cal_text,
        "root ensemble %s; root sets %s (min_dup = every fewest-duplication root, the author's rule; full = every reading; loss_aware = the lane's LA set)" % (",".join(specs), ",".join(root_sets)),
        "support rule: %s (SH-aLRT, UFBoot); a duplication failing it is unresolved" % (ms,), sampling, PC.CONCERTED_NOTE])
    hcols = []
    for h in haps:
        hcols += ["%s_leaves" % h] + ["%s_%s" % (h, k) for k in ("n_pairs", "org_class", "min_bp", "intervening_genes", "tandem", "sd_same_group", "region_size_max",
                                                                   "primary_region", "closest_pair", "dS_median", "dS_pairs", "Ks_ratio_age_APPROX")]
    S.write("dup_trees_read.tsv", tree_rows, ["subset_id", "state", "tree_file", "tree_md5", "leaves", "readings", "root_keys", "roots_not_applicable",
                                              "species_removed_by_pruning", "split_state", "split_reason", "duplication_type_clades"] + ["readings_in_%s" % r for r in root_sets], head)
    nstab = collections.Counter((n["root_set"], n["state"] in STABLE) for n in nodes)
    S.write("dup_nodes.tsv", nodes, NODE_BASE + ["depth_of_M", "org_class_closest"] + hcols + conf, head +
            ["%s: %d stable, %d unresolved or not called" % (rs, nstab[(rs, True)], nstab[(rs, False)]) for rs in root_sets])
    S.write("dup_locus_ages.tsv", loci, LOCUS_COLS, head + ["region rule: %s" % ctx.region_rule])
    S.write("dup_profiles.tsv", profiles, ["root_set", "node_id", "haplotype", "age_class", "after", "tandem", "same_region", "logbp", "sd", "size", "cluster"], head)
    S.write("dup_tests.tsv", tests, TEST_COLS, head + ["weighted = every tree counts once (weight 1 / nodes of the region): quote this row; unweighted, a large tree counts many times",
                                                "descriptive differences with permutation P; NEG: share of P < 0.05 over label-shuffled data sets (expected about 0.05)"] + test_notes(tests, a))
    stab = [n for n in nodes if n["state"] in STABLE]
    S.write("dup_nodes_stratified.tsv", PC.raw_and_stratified(stab, "age_class", "org_class_closest", conf, a.confounder_bins,
                                                              lambda r: not str(r["org_class_closest"]).startswith("not assessed")),
            PC.RS_COLS, head + ["stable nodes of every root set; outcome = organisation class of the closest same-genome pair; raw first, then per confounder stratum"])
    S.write("dup_confounder_association.tsv", PC.association(stab, "age_class", conf), PC.ASSOC_COLS, head)
    S.finish()
    print("dup-ages: %d trees read, %d node rows; %s" % (sum(1 for t in tree_rows if t["state"] == "read"), len(nodes),
                                                         "; ".join("%s %d stable" % (rs, nstab[(rs, True)]) for rs in root_sets)))
    return 0


LOCUS_COLS = ["root_set", "locus_unit", "unit_kind", "regions", "copies_per_genome", "copies_that_are_tree_leaves", "family_diversification_node",
              "family_diversification_state", "family_diversification_older_bound", "family_diversification_younger_bound", "family_diversification_age_class",
              "family_diversification_candidate_date", "unresolved_nodes_separating_locus_copies", "locus_establishment", "split_orthologous_nodes",
              "split_orthologous_nodes_with_positional_pair", "local_amplification_nodes", "local_amplification_unresolved", "concerted_evolution_note"]


def locus_ages(ctx, nodes, spec_split, copy_of_label, locus_pairs, haps, root_sets):
    units = [(lp, regs, True) for lp, regs in sorted(locus_pairs.items())]
    paired = {r for _, rs, _ in units for r in rs}
    for rid in sorted(ctx.regions):
        if rid not in paired and len(ctx.regions[rid]) >= 2:
            units.append((rid, [rid], False))
    leaf_copies = set(copy_of_label.values())
    out = []
    for rs in root_sets:
        N = [n for n in nodes if n["root_set"] == rs]
        for uid, regs, is_pair in units:
            cps = {c for r in regs for c in ctx.regions.get(r, []) if c in ctx.copies}
            byh = {h: {c for c in cps if ctx.copies[c]["haplotype"] == h} for h in haps}
            best, n_unres = None, 0
            for n in N:
                k = sum(1 for c in (n["_children"] or []) if {copy_of_label.get(x) for x in c} & cps)
                if k >= 2:
                    if n["state"] in STABLE:
                        d = n["depth_of_M"] if n["depth_of_M"] != "" else 99
                        if n["state"] == "ONE_SIDED_ROOT":
                            d = -1
                        if best is None or d < best[0]:
                            best = (d, n)
                    elif n["state"].startswith("UNRESOLVED"):
                        n_unres += 1
            fd = best[1] if best else None
            orth = orth_pp = 0
            for clade, ch in spec_split.get(rs, []):
                sides = [{copy_of_label.get(x) for x in c} - {None} for c in ch]
                for i in range(len(sides)):
                    for j in range(len(sides)):
                        if i == j:
                            continue
                        for h1 in haps:
                            for h2 in haps:
                                if h1 != h2 and sides[i] & byh[h1] and sides[j] & byh[h2]:
                                    orth += 1
                                    if ctx.partners and any(m in ctx.partners.get(g, ()) for g in sides[i] & byh[h1] for m in sides[j] & byh[h2]):
                                        orth_pp += 1
            la = [n for n in N if n.get("local_amplification") is True and n.get("local_region") in regs]
            out.append(dict(root_set=rs, locus_unit=uid, unit_kind="declared locus pair" if is_pair else "region without a declared locus pair", regions=";".join(regs),
                            copies_per_genome="; ".join("%s %d" % (h, len(byh[h])) for h in haps), copies_that_are_tree_leaves=len(cps & leaf_copies),
                            family_diversification_node=fd["node_id"] if fd else "",
                            family_diversification_state=fd["state"] if fd else "no stable duplication node separates copies of this unit",
                            family_diversification_older_bound=fd["older_bound"] if fd else "", family_diversification_younger_bound=fd["younger_bound"] if fd else "",
                            family_diversification_age_class=fd["age_class"] if fd else "", family_diversification_candidate_date=fd["candidate_date_bracket"] if fd else "",
                            unresolved_nodes_separating_locus_copies=n_unres,
                            locus_establishment=("before the split (a root-stable speciation node at the split with copies of two genomes of this unit on its two sides); older bound not assessable without outgroup loci"
                                                 if orth else ("not assessable: no declared locus pair" if not is_pair else "no root-stable speciation node at the split joins copies of two genomes (not bracketed)")),
                            split_orthologous_nodes=orth, split_orthologous_nodes_with_positional_pair=orth_pp if ctx.partners is not None else "not assessed: no positional pair table",
                            local_amplification_nodes=";".join(n["node_id"] for n in la if n["state"] in STABLE),
                            local_amplification_unresolved=sum(1 for n in la if n["state"].startswith("UNRESOLVED")),
                            concerted_evolution_note=PC.CONCERTED_NOTE if la else ""))
    return out


def test_notes(tests, a):
    """run_tests: warnings where the draws or the few nodes cannot give a P that passes"""
    T = [t for t in tests if t["P_perm"] != ""]
    n = [math.comb(t["n_nodes_before"] + t["n_nodes_after"], t["n_nodes_after"]) for t in T]
    neg = len(T) * a.neg_datasets
    return (PC.draw_notes("dup-ages tests", a.permutations, len(T), arrangements=n) +
            PC.draw_notes("dup-ages NEG label-shuffled data sets", a.neg_permutations, neg, arrangements=n * a.neg_datasets, corrected=False, strict=True))


def run_tests(nodes, haps, split, root_sets, a):
    rng = random.Random(a.seed)
    profiles, tests, exact = [], [], {}
    for rs in root_sets:
        P = []
        for n in nodes:
            if n["root_set"] != rs or n["state"] not in STABLE:
                continue
            ac = n["age_class"]
            if not (ac == split.before() or (ac.startswith("after the split, ") and ac.endswith(" lineage"))):
                continue
            for h in haps:
                if not n.get("%s_n_pairs" % h):
                    continue
                tan = n.get("%s_tandem" % h)
                sdv = n.get("%s_sd_same_group" % h)
                mb = n.get("%s_min_bp" % h)
                sz = n.get("%s_region_size_max" % h)
                P.append(dict(root_set=rs, node_id=n["node_id"], haplotype=h, age_class=ac, after=ac != split.before(),
                              tandem=(1.0 if tan else 0.0) if isinstance(tan, bool) else None, same_region=1.0 if n.get("%s_org_class" % h) in ORG[:2] else 0.0,
                              logbp=math.log10(mb + 1) if mb != "" else None, sd=(1.0 if sdv else 0.0) if isinstance(sdv, bool) else None,
                              size=float(sz) if sz != "" else None, cluster=n.get("%s_primary_region" % h) or "none:" + n["node_id"]))
        profiles += P
        N = collapse(P)
        nb, na = sum(1 for x in N if not x["after"]), sum(1 for x in N if x["after"])
        for weighted in (True, False):
            if not nb or not na:
                for s in STATS:
                    tests.append(dict(root_set=rs, statistic=s, weighted=weighted, n_nodes_before=nb, n_nodes_after=na,
                                      difference_after_minus_before="not assessed: one age class empty", P_perm="", permutations=a.permutations, seed=a.seed, kind="test"))
                continue
            obs, ps = perm_test(N, a.permutations, rng, weighted)
            neg = [0] * len(STATS)
            for _ in range(a.neg_datasets):
                lab = [x["after"] for x in N]
                rng.shuffle(lab)
                Q = [dict(x, after=l) for x, l in zip(N, lab)]
                _, pn = perm_test(Q, a.neg_permutations, rng, weighted)
                for i, p in enumerate(pn):
                    if p is not None and p < 0.05:
                        neg[i] += 1
            for s, o, p, ng in zip(STATS, obs, ps, neg):
                exact[len(tests)] = p
                tests.append({"root_set": rs, "statistic": s, "weighted": weighted, "n_nodes_before": nb, "n_nodes_after": na,
                              "difference_after_minus_before": round(o, 4) if o is not None else "not assessed: no value in one class",
                              "P_perm": round(p, 5) if p is not None else "", "permutations": a.permutations, "seed": a.seed, "kind": "test",
                              "NEG_share_P_below_0.05": round(ng / a.neg_datasets, 3) if a.neg_datasets else "", "NEG_datasets": a.neg_datasets})
    idx = [i for i, t in enumerate(tests) if t["P_perm"] != ""]
    q = bh([exact[i] for i in idx]) if idx else []
    for i, qq in zip(idx, q):
        tests[i]["q_BH"] = round(qq, 5)
        tests[i]["tests_in_run"] = len(idx)
    return profiles, tests


def add_commands(sub, common):
    s = common(sub.add_parser("dup-ages", help="speciation-bracketed duplication nodes, candidate ages per locus, organisation profiles and permutation tests (port of L28)"))
    s.add_argument("--units", required=True)
    s.add_argument("--catalogue", default="", help="catalogue.tsv (intervals of the copies: organisation, regions, confounders)")
    s.add_argument("--species-tree", required=True, help="Newick with named internal nodes (the declared species panel)")
    s.add_argument("--split-node", required=True, help="species-tree node of the split the age classes refer to")
    s.add_argument("--genome-species", action="append", help="HAP=SPECIES: the species-tree leaf of each genome of the catalogue")
    s.add_argument("--leaf-map", required=True, help="subset_id, leaf_id, species, copy_id (copy_id empty for leaves of other species)")
    s.add_argument("--trees-dir", default="")
    s.add_argument("--tree-glob", default="{subset}_*.treefile", help="file pattern of one subset tree in --trees-dir (first match)")
    s.add_argument("--tree", action="append", help="SUBSET=NEWICK (overrides --trees-dir for that subset)")
    s.add_argument("--roots", default="min_dup,min_dup_min_loss,midpoint", help="root ensemble: min_dup, min_dup_min_loss, midpoint, outgroup:<species>[+<species>]")
    s.add_argument("--root-sets", default="min_dup,full", help="sets of readings reported side by side: min_dup, full, loss_aware, midpoint")
    s.add_argument("--min-support", default="80,95", help="minimum per support value (SH-aLRT, UFBoot); 'none' = no filter")
    s.add_argument("--calibration", default="", help="node, age_ma (or age_min_ma, age_max_ma), source: the calibration source of the candidate dates")
    s.add_argument("--regions", default="", help="copy_id + region column (e.g. cluster_members.tsv); default: gap rule over the catalogue")
    s.add_argument("--region-col", default="cluster_id")
    s.add_argument("--region-gap", type=int, default=500_000)
    s.add_argument("--sd-groups", default="", help="copy_id, group_id of declared segmental-duplication groups")
    s.add_argument("--positional-pairs", default="", help="copy_a, copy_b of declared positional partners (e.g. GENESPACE pangene pairs)")
    s.add_argument("--locus-pairs", default="", help="locus_pair_id, region_id (regions of corresponding loci of the genomes)")
    s.add_argument("--pair-ds", default="", help="copy_a, copy_b, dS of same-genome copy pairs (optional)")
    s.add_argument("--orthologue-ks", type=float, default=0.0, help="median orthologue Ks between the genomes (Ks ratio, APPROX)")
    s.add_argument("--permutations", type=int, default=999)
    s.add_argument("--seed", type=int, default=20261130)
    s.add_argument("--neg-datasets", type=int, default=20)
    s.add_argument("--neg-permutations", type=int, default=99)
    PC.add_context_args(s)
    s.set_defaults(func=cmd_dupages, guarded_by_step=True)
    return [s]

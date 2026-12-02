"""The run: inputs -> paths (L1) -> sequence classes -> modules (L2) -> fingerprints + model (L3) -> homologous comparison
-> overlays -> the output files of spec 11 section 7. Every step saves its tables; the slow steps (alignment per family,
order nulls per cluster) checkpoint per unit and resume after a stop."""
import json
import math
import os
import pickle
import platform
import random
import sys
import time

import numpy as np
import pandas as pd

from . import config as CFG
from . import features as F
from . import homolog as H
from . import inputs as I
from . import modules as M
from . import paths as P
from . import seqclass as S
from . import shape as SH

OUTPUT_FILES = ["cluster_architecture_input_manifest.tsv", "cluster_gene_path.tsv", "sequence_class_membership.tsv",
                "cluster_recurrent_modules.tsv", "cluster_architecture_features.tsv", "cluster_architecture_distance.tsv",
                "cluster_architecture_assignments.tsv", "cluster_architecture_stability.tsv",
                "homologous_cluster_architecture_comparison.tsv", "cluster_architecture_external_annotations.tsv",
                "architecture_control_results.tsv"]


def ck(x):
    return f"{x:g}"


def write_tsv(path, rows, cols=None, header_lines=()):
    df = rows if isinstance(rows, pd.DataFrame) else pd.DataFrame(rows)
    if cols:
        for c in cols:
            if c not in df.columns:
                df[c] = ""
        df = df[cols + [c for c in df.columns if c not in cols]]
    tmp = path + ".part"
    with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
        for h in header_lines:
            fh.write("# " + h + "\n")
        df.to_csv(fh, sep="\t", index=False, lineterminator="\n", float_format="%.6g")
    os.replace(tmp, path)
    return len(df)


class Run:
    def __init__(self, cfg, out_dir, log=print):
        self.cfg, self.out, self.log = cfg, out_dir, log
        os.makedirs(out_dir, exist_ok=True)
        ct = cfg["cluster_table"]
        self.label = f'{ct.get("version_label") or os.path.basename(str(ct["path"]))} | {ct.get("rule_label") or "cluster rule: not stated"}'
        self.head = [f"{CFG.VERSION} | order F-C09 (spec 11 v1.0) | cluster calls: {self.label}",
                     "settings are proposals (config in the manifest); result on these calls only"]
        self.times = {}
        self.grid = [(i, cfg["class_min_coverage"]) for i in cfg["class_identity_grid"]]
        self.alt = (cfg["class_display_identity"], cfg["class_coverage_alt"])
        self.cuts = {ck(i): (i, c) for i, c in self.grid}
        self.alt_key = f"{ck(self.alt[0])}cov{ck(self.alt[1])}"

    def path(self, name):
        return os.path.join(self.out, name)

    def timed(self, name, fn):
        t = time.time()
        r = fn()
        self.times[name] = round(time.time() - t, 1)
        self.log(f"[{name}] {self.times[name]} s")
        return r

    # ------------------------------------------------------------------ step 1: inputs
    def load(self):
        cfg = self.cfg
        self.clusters = I.read_clusters(cfg["cluster_table"])
        self.genes, self.gidx, self.prot, self.pflag = {}, {}, {}, {}
        for hap, g in cfg["genes"].items():
            df = I.read_genes(list(g.get("gff", [])) + list(g.get("pseudogene_gff", [])))
            self.genes[hap] = df
            self.gidx[hap] = P.GeneIndex(df)
            if g.get("protein_fasta"):
                pr, fl = I.gene_proteins(df, I.read_fasta(g["protein_fasta"]))
                self.prot[hap], self.pflag[hap] = pr, fl
            else:
                self.prot[hap], self.pflag[hap] = {}, {}
        self.gaps = {}
        for hap, p in cfg["gaps_bed"].items():
            self.gaps[hap] = I.read_bed(p)
        self.excluded = I.read_bed(cfg.get("excluded_bed"))
        self.fam_of_gene = {}
        for r in self.clusters.itertuples():
            for g in r.members:
                self.fam_of_gene.setdefault((r.hap, g), set()).add(r.family_id)
        self.log(f"cluster rows below the minimum size, not read: {self.clusters.attrs.get('n_below_min_members', 0)}")
        self.log(f"clusters: {len(self.clusters)} ({self.clusters.hap.value_counts().to_dict()}); families: {self.clusters.family_id.nunique()}")

    # ------------------------------------------------------------------ step 2: paths
    def build_paths(self):
        self.units, self.qc = {}, {}
        fog = {}
        for r in self.clusters.to_dict("records"):
            hap = r["hap"]
            if hap not in self.gidx:
                raise ValueError(f"no gene annotation configured for haplotype '{hap}' (cluster {r['cluster_id']})")
            if hap not in fog:
                fog[hap] = {g: f for (h, g), f in self.fam_of_gene.items() if h == hap}
            u, q = P.build_cluster_path(r, self.gidx[hap], self.gaps.get(hap, {}), self.excluded, fog[hap], self.pflag.get(hap, {}))
            self.units[r["cluster_id"]] = u
            q.update(family_id=r["family_id"], hap=hap, n_members_table=r["n_members"])
            self.qc[r["cluster_id"]] = q
        # physical loci: clusters of one haplotype that share half of their members are one locus seen under two family labels
        ids = list(self.units)
        mem = {c: {u["gene_id"] for u in P.members(self.units[c])} for c in ids}
        parent = {c: c for c in ids}

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        by_gene = {}
        for c in ids:
            for g in mem[c]:
                by_gene.setdefault((self.qc[c]["hap"], g), []).append(c)
        for cs in by_gene.values():
            for a in cs[1:]:
                b = cs[0]
                if len(mem[a] & mem[b]) / max(1, len(mem[a] | mem[b])) >= 0.5:
                    parent[find(a)] = find(b)
        comp = {}
        for c in ids:
            comp.setdefault(find(c), []).append(c)
        for cs in comp.values():
            cs.sort(key=lambda c: (-len(mem[c]), c))
            for c in cs:
                self.qc[c]["physical_locus_representative"] = cs[0]
                self.qc[c]["same_locus_other_labels"] = ";".join(x for x in cs if x != c)
        # family blocks for held-out checks: families joined when they share a physical locus
        fp = {}

        def ffind(x):
            fp.setdefault(x, x)
            while fp[x] != x:
                fp[x] = fp[fp[x]]
                x = fp[x]
            return x
        for cs in comp.values():
            for c in cs[1:]:
                fp[ffind(self.qc[c]["family_id"])] = ffind(self.qc[cs[0]]["family_id"])
        self.block = {c: ffind(self.qc[c]["family_id"]) for c in ids}

    # ------------------------------------------------------------------ step 3 + 4: similarity, classes
    def similarity_and_classes(self):
        cfg = self.cfg
        # a gene id is unique per haplotype; pooled ids carry the haplotype
        fam_seqs = {}
        for c, us in self.units.items():
            f, h = self.qc[c]["family_id"], self.qc[c]["hap"]
            for u in P.members(us):
                fam_seqs.setdefault(f, {})[f"{h}|{u['gene_id']}"] = self.prot.get(h, {}).get(u["gene_id"], "")
        self.sim, self.labels, rows, audit = {}, {}, [], []
        n_pairs = sum(len(v) * (len(v) - 1) // 2 for v in fam_seqs.values())
        self.log(f"similarity: {len(fam_seqs)} families, {sum(map(len, fam_seqs.values()))} copies, {n_pairs} pairs")
        done = 0
        t0 = time.time()
        for f in sorted(fam_seqs, key=lambda k: len(fam_seqs[k])):
            s, cached = S.cached_family(fam_seqs[f], cfg["align"], cfg.get("similarity_cache_dir") or (cfg.get("cache_dir") and os.path.join(cfg["cache_dir"], "similarity")), f)
            self.sim[f] = s
            done += len(fam_seqs[f]) * (len(fam_seqs[f]) - 1) // 2
            if not cached and len(fam_seqs[f]) > 100:
                self.log(f"  aligned {f}: {len(fam_seqs[f])} copies; {done}/{n_pairs} pairs; {time.time() - t0:.0f} s")
            for key, (idn, cov) in list(self.cuts.items()) + [(self.alt_key, self.alt)]:
                lab, rr, au = S.classes(s, idn, cov, cfg["class_linkage"])
                self.labels.setdefault(key, {})[f] = lab
                au.update(family_id=f, cutoff_key=key)
                audit.append(au)
                for r in rr:
                    h, g = r["gene_id"].split("|", 1)
                    r.update(family_id=f, hap=h, gene_id=g, cutoff_key=key, similarity_source=s.source)
                    rows.append(r)
        self.class_rows, self.class_audit = rows, audit

    def lab(self, cluster, key):
        f, h = self.qc[cluster]["family_id"], self.qc[cluster]["hap"]
        L = self.labels[key][f]
        return {u["gene_id"]: L.get(f"{h}|{u['gene_id']}", "?") for u in P.members(self.units[cluster])}

    def simfun(self, cluster):
        f, h = self.qc[cluster]["family_id"], self.qc[cluster]["hap"]
        s = self.sim[f]
        return lambda a, b: s.get(f"{h}|{a}", f"{h}|{b}", "sim")

    # ------------------------------------------------------------------ step 5: modules (order nulls; checkpointed)
    def modules(self, nulls=True):
        cfg = self.cfg
        cdir = cfg.get("cache_dir")
        ckp = None
        state = {}
        if cdir:
            os.makedirs(cdir, exist_ok=True)
            key = I.hashlib.sha1(json.dumps([self.label, cfg["module"], cfg["run_test"], cfg["orientation_test"], cfg["spacing_test"], cfg["seed"],
                                             sorted(self.cuts), self.alt_key, cfg["align"], nulls], sort_keys=True, default=str).encode()).hexdigest()[:12]
            ckp = os.path.join(cdir, f"modules_{key}.pkl")
            if os.path.exists(ckp):
                with open(ckp, "rb") as fh:
                    state = pickle.load(fh)
                self.log(f"modules: resumed {len(state)} clusters from {ckp}")
        t0 = time.time()
        todo = [c for c in self.units if c not in state or state[c]["members"] != [u["gene_id"] for u in P.members(self.units[c])]]
        todo.sort(key=lambda c: len(self.units[c]))
        for k, c in enumerate(todo, 1):
            res = {}
            for key in list(self.cuts) + [self.alt_key]:
                rng = random.Random(f'{cfg["seed"]}|{c}|{key}')
                res[key] = M.analyse(self.units[c], self.lab(c, key), rng, cfg, sim=self.simfun(c), nulls=nulls)
            state[c] = dict(members=[u["gene_id"] for u in P.members(self.units[c])], res=res)
            if ckp and (k % 40 == 0 or k == len(todo)):
                with open(ckp + ".part", "wb") as fh:
                    pickle.dump(state, fh)
                os.replace(ckp + ".part", ckp)
                self.log(f"  modules {k}/{len(todo)} clusters; {time.time() - t0:.0f} s")
        self.mod = {c: state[c]["res"] for c in self.units}

    # ------------------------------------------------------------------ step 6: features
    def features(self):
        cfg = self.cfg
        self.table, self.missing, self.table_pseudo, self.w37 = {}, {}, {}, {}
        for c, us in self.units.items():
            rng = random.Random(f'{cfg["seed"]}|{c}|features')
            lbc = {k: self.lab(c, k) for k in list(self.cuts) + [self.alt_key]}
            stc = {k: self.mod[c][k]["statements"] for k in lbc}
            grid = {k: lbc[k] for k in self.cuts}
            v, miss = F.fingerprint(us, grid, self.simfun(c), cfg, rng, statements_by_cut={k: stc[k] for k in grid})
            va, _ = F.fingerprint(us, {self.alt_key: lbc[self.alt_key]}, self.simfun(c), cfg, rng, statements_by_cut={self.alt_key: stc[self.alt_key]})
            for n in F.F_CLASSDEP:
                v[f"{n}@{self.alt_key}"] = va.get(f"{n}@{self.alt_key}", float("nan"))
            vp, _ = F.fingerprint(us, grid, self.simfun(c), cfg, rng, statements_by_cut={k: stc[k] for k in grid}, count_pseudogenes=True)
            for n in ("uninterrupted_step_fraction", "intervening_per_step", "steps_ge2_intervening_fraction", "intervening_unit_fraction"):
                v[f"{n}@pseudogenes_counted"] = vp[n]
            self.table[c], self.missing[c] = v, miss
            dk = ck(cfg["class_display_identity"])
            self.w37[c] = F.w37_features(us, lbc[dk])

    def eligible(self, min_members):
        out, why = [], {}
        for c in self.units:
            q = self.qc[c]
            n = self.table[c]["n_members"]
            if n < min_members:
                why[c] = f"{n} member genes < {min_members}"
            elif q["excluded_interval"]:
                why[c] = "inside an excluded / masked assembly interval"
            elif q["physical_locus_representative"] != c:
                why[c] = f"same physical locus as {q['physical_locus_representative']} (another family label): counted once"
            else:
                out.append(c)
        return out, why

    # ------------------------------------------------------------------ step 7: model
    def model(self):
        cfg = self.cfg
        rng = np.random.default_rng(cfg["seed"])
        fits = {}
        mins = [cfg["shape_min_members"]] + list(cfg["shape_min_members_alt"])
        stab = []
        for mm in mins:
            el, why = self.eligible(mm)
            fit = SH.fit(self.table, el, self.block, cfg, rng)
            fit["why_not"] = why
            fit["min_members"] = mm
            fits[mm] = fit
            self.log(f"model min members {mm}: {len(el)} eligible, {fit['n']} in the model; {fit.get('verdict')}")
            for r in fit.get("stability_rows", []):
                r["model"] = f"minimum {mm} member genes"
                stab.append(r)
        prim = fits[mins[0]]
        self.fits, self.primary = fits, prim
        if "ward" not in prim:
            self.stab_rows = stab
            return
        ids = prim["design"]["ids"]
        ks = sorted(prim["ward"])
        # alternates on the primary set: one identity cut-off instead of the grid median; coverage alternative; pseudogenes counted
        alts = {}
        for key in list(self.cuts) + [self.alt_key]:
            alts[f"sequence classes at identity {self.cuts[key][0]:g}, coverage {self.cuts[key][1]:g}" if key in self.cuts else
                 f"sequence classes at identity {self.alt[0]:g}, coverage {self.alt[1]:g}"] = {n: f"{n}@{key}" for n in F.F_CLASSDEP}
        alts["annotation: pseudogene records counted as intervening genes"] = {n: f"{n}@pseudogenes_counted" for n in
                                                                               ("uninterrupted_step_fraction", "intervening_per_step", "steps_ge2_intervening_fraction", "intervening_unit_fraction")}
        other = dict(cfg, zero_iqr_rule="sd" if cfg.get("zero_iqr_rule", "drop") != "sd" else "drop")
        alts["scaling: features without a robust scale " + ("kept, scaled by their standard deviation" if other["zero_iqr_rule"] == "sd" else "left out")] = None
        for name, swap in alts.items():
            f2 = SH.fit(self.table, self.eligible(mins[0])[0], self.block, other if swap is None else cfg, rng, light=True, swap=swap or {})
            if "ward" not in f2:
                continue
            for k in ks:
                if k in f2["ward"]:
                    a, n = SH.compare_partitions(ids, prim["ward"][k], f2["design"]["ids"], f2["ward"][k])
                    stab.append(dict(model=f"minimum {mins[0]} member genes", dimension="threshold / annotation alternative", configuration=f"{name}; Ward k = {k}",
                                     statistic="adjusted Rand index vs the primary fit on the shared loci", value=a, n_loci=n,
                                     note="features of the model: " + ", ".join(f2["design"]["names"])))
        # the two minimum sizes compared on the loci both hold (D01 / AD043 input-set effect)
        for mm in mins[1:]:
            f2 = fits[mm]
            if "ward" not in f2:
                continue
            for k in ks:
                if k in f2["ward"]:
                    a, n = SH.compare_partitions(ids, prim["ward"][k], f2["design"]["ids"], f2["ward"][k])
                    stab.append(dict(model=f"minimum {mins[0]} vs minimum {mm} member genes", dimension="input set: minimum cluster size (open author decision D01)",
                                     configuration=f"Ward k = {k}", statistic="adjusted Rand index on the loci in both models", value=a, n_loci=n,
                                     note=f"features min {mm}: " + ", ".join(f2["design"]["names"])))
        prim["stability_rows"] = [r for r in stab if r.get("model", "").startswith(f"minimum {mins[0]}")]
        self.stab_rows = stab

    # ------------------------------------------------------------------ step 8: homologous comparison
    def homologs(self):
        cfg = self.cfg
        ct = cfg.get("correspondence_table")
        self.pair_rows, self.cons_rows, self.pairs = [], [], []
        if not ct or not ct.get("path"):
            self.log("homologous comparison: no correspondence table configured (NOT RUN)")
            return
        df = pd.read_csv(ct["path"], sep="\t", comment="#", dtype=str, keep_default_na=False)
        cm = ct["column_map"]
        for r in df.to_dict("records"):
            a, b = r[cm["cluster_a"]], r[cm["cluster_b"]]
            base = dict(pair_id=r.get(cm.get("pair_id", ""), f"{a}__{b}"), cluster_a=a, cluster_b=b,
                        correspondence_class=r.get(cm.get("class", ""), ""), correspondence_support=r.get(cm.get("support", ""), ""),
                        correspondence_source=ct.get("label", os.path.basename(ct["path"])))
            if a not in self.units or b not in self.units:
                self.pair_rows.append(dict(base, cutoff_key="", state="cluster not in the cluster table of this run"))
                continue
            if self.qc[a]["family_id"] != self.qc[b]["family_id"]:
                self.pair_rows.append(dict(base, cutoff_key="", state="different family labels: class labels are not shared, path distance not computed"))
                continue
            self.pairs.append((base, a, b))
            per = []
            for key in self.cuts:
                A = P.signed_tokens(self.units[a], self.lab(a, key))
                B = P.signed_tokens(self.units[b], self.lab(b, key))
                cmpd = H.compare_paths(A, B, cfg["homolog"]["max_alternates"])
                ma, mb = self.mod[a][key], self.mod[b][key]
                ca = [m for m in ma["modules"] if m["called"]]
                cb = [m for m in mb["modules"] if m["called"]]
                if not ma["statements"]["module_tested"] or not mb["statements"]["module_tested"]:
                    mh = "not tested on one or both sides"
                elif ca and cb:
                    mh = "module on both sides, same unit" if _unit_key(ca[0]["unit"]) == _unit_key(cb[0]["unit"]) else "module on both sides, different unit"
                elif ca or cb:
                    mh = "module on one side only"
                else:
                    mh = "no module on either side"
                cmpd.update(module_homology=mh, cutoff_key=key, state="compared")
                per.append(cmpd)
                self.pair_rows.append(dict(base, **cmpd))
            med = {k: float(np.median([p[k] for p in per])) for k in ("d_signed", "d_unsigned", "part_copy_number", "part_class_turnover", "part_reordering",
                                                                      "part_orientation", "class_jaccard", "retained_share_of_smaller")}
            for k in ("neighbours_kept_share", "relative_orientation_kept_share", "retained_same_strand_share"):
                xs = [p[k] for p in per if not math.isnan(p[k])]
                med[k] = float(np.median(xs)) if xs else float("nan")
            ta, tb = self.table[a], self.table[b]
            da, db = ta["intermember_dist_median"], tb["intermember_dist_median"]
            med.update(n_a=per[0]["n_a"], n_b=per[0]["n_b"], cutoff_key="grid_median", state="compared",
                       spacing_log2_ratio_b_over_a=math.log2((db + 1) / (da + 1)) if not (math.isnan(da) or math.isnan(db)) else float("nan"),
                       correspondence_state="; ".join(sorted({p["correspondence_state"].split(" (")[0] for p in per})),
                       module_homology="; ".join(sorted({p["module_homology"] for p in per})))
            self.pair_rows.append(dict(base, **med))
        # which properties stay alike between homologous clusters (one pair per family block; NEG- = random re-pairing)
        best = {}
        for base, a, b in self.pairs:
            if self.qc[a]["excluded_interval"] or self.qc[b]["excluded_interval"]:
                continue
            blk = self.block[a]
            sz = self.table[a]["n_members"] + self.table[b]["n_members"]
            if blk not in best or sz > best[blk][0]:
                best[blk] = (sz, a, b)
        rng = np.random.default_rng(cfg["seed"] + 5)
        self.indep_pairs = [(a, b) for _, a, b in best.values()]
        for subset, sel in (("all independent pairs", lambda a, b: True),
                            ("copy number differs", lambda a, b: self.table[a]["n_members"] != self.table[b]["n_members"]),
                            ("copy number equal", lambda a, b: self.table[a]["n_members"] == self.table[b]["n_members"])):
            fam_feats = list(self.primary["design"]["names"]) if self.primary and "design" in self.primary else list(F.F_SHAPE)
            pv = {n: [(F.transform(n, self.table[a][n]), F.transform(n, self.table[b][n])) for a, b in self.indep_pairs if sel(a, b)] for n in F.F_SHAPE + ["n_members", "span_bp"]}
            for r in H.paired_feature_conservation(pv, rng, cfg["homolog"]["n_perm"]):
                infam = r["feature"] in fam_feats
                r.update(subset=subset, feature_group=F.F_GROUP[r["feature"]], in_test_family=infam, n_tests_in_family=len(fam_feats),
                         bonferroni_limit=0.05 / len(fam_feats),
                         kept_between_haplotypes=bool(infam and r.get("state") == "tested" and r["p_more_alike_than_random_pairs"] <= 0.05 / len(fam_feats)))
                self.cons_rows.append(r)

    # ------------------------------------------------------------------ step 9: overlays (read AFTER the model)
    def external(self):
        cfg = self.cfg
        ext = cfg.get("external", {})
        rows = {c: dict(cluster_id=c, family_id=self.qc[c]["family_id"], hap=self.qc[c]["hap"]) for c in self.units}
        cl = self.clusters.set_index("cluster_id")
        for c in rows:
            r = cl.loc[c]
            rows[c].update(family_name=ext.get("family_names", {}).get(r["family_id"], r["family_name"]), chrom=r["chrom"], start=int(r["start0"]) + 1, end=int(r["end"]),
                           n_members=self.table[c]["n_members"], span_bp=self.table[c]["span_bp"], qc_flags=self.qc[c]["flags"],
                           same_locus_other_labels=self.qc[c]["same_locus_other_labels"])
            for src, name in ext.get("cluster_columns", {}).items():
                rows[c][name] = r.get(src, "")
        sd = ext.get("sd_intervals")
        if sd and sd.get("path"):
            d = pd.read_csv(sd["path"], sep="\t", comment="#")
            by = {}
            for r in d.itertuples(index=False):
                r = r._asdict()
                by.setdefault(r[sd["chrom_col"]], []).append((int(r[sd["start_col"]]), int(r[sd["end_col"]]), str(r.get(sd.get("id_col", ""), ""))))
            for v in by.values():
                v.sort()
            for c in rows:
                q = self.qc[c]
                hits = I.overlaps(by.get(rows[c]["chrom"], []), q["span_start0"], q["span_end"])
                cov, ce = 0, q["span_start0"]
                for s, e, _ in sorted(hits):
                    s = max(s, ce)
                    if e > s:
                        cov += e - s
                        ce = e
                mem = P.members(self.units[c])
                nm = sum(1 for u in mem if any(s < u["end"] and e > u["start0"] for s, e, _ in hits))
                rows[c].update(sd_copies_overlapping=len(hits), sd_bp_fraction_of_span=cov / q["span_bp"] if q["span_bp"] else float("nan"),
                               members_overlapping_sd=nm, members_overlapping_sd_fraction=nm / len(mem) if mem else float("nan"),
                               sd_source=sd.get("label", ""))
        fc = ext.get("family_counts")
        if fc and fc.get("path"):
            d = pd.read_csv(fc["path"], sep="\t", comment="#", dtype=str, keep_default_na=False)
            for k, v in fc.get("filters", {}).items():
                d = d[d[k] == v]
            tot = {(r[fc["family_col"]], r[fc["hap_col"]]): r[fc["value_col"]] for r in d.to_dict("records")}
            haps = sorted({h for _, h in tot})
            for c in rows:
                f = rows[c]["family_id"]
                for h in haps:
                    rows[c][f"family_copies_{h}"] = tot.get((f, h), "")
                rows[c]["family_copies_source"] = fc.get("label", "")
        if self.pairs or self.pair_rows:
            part = {}
            for r in self.pair_rows:
                if r.get("cutoff_key") in ("grid_median", ""):
                    for x, y in ((r["cluster_a"], r["cluster_b"]), (r["cluster_b"], r["cluster_a"])):
                        part.setdefault(x, []).append((y, r.get("correspondence_class", "")))
            for c in rows:
                p = part.get(c, [])
                rows[c]["n_homologous_partners"] = len(p)
                rows[c]["homologous_partners"] = ";".join(x for x, _ in p)
                rows[c]["partner_correspondence_classes"] = ";".join(sorted({y for _, y in p if y}))
        self.ext_rows = rows

    # ------------------------------------------------------------------ writers
    def write(self):
        cfg, head = self.cfg, self.head
        dk = ck(cfg["class_display_identity"])
        # 2 cluster_gene_path
        rows = []
        for c, us in self.units.items():
            lb = {k: self.lab(c, k) for k in self.cuts}
            for u in us:
                r = {k: u.get(k, "") for k in P.PATH_COLUMNS}
                if u["is_core"]:
                    r["label_path"] = lb[dk].get(u["gene_id"], "?")
                    r["label_alt"] = "|".join(f"{k}:{lb[k].get(u['gene_id'], '?')}" for k in self.cuts)
                    r["label_source"] = f"path: sequence class at identity {dk} (display only) | alt: class at every identity cut-off of the grid"
                    r["signed_token"] = f'{r["label_path"]}{u["strand_chrom"]}'
                elif u["unit_kind"] != "assembly_gap":
                    r["label_path"] = u["unit_kind"]
                rows.append(r)
        write_tsv(self.path("cluster_gene_path.tsv"), rows, P.PATH_COLUMNS + ["signed_token"],
                  head + ["one row per unit of each cluster path: member genes, other genes inside the span, pseudogene records, assembly gaps; start0 0-based, end exclusive",
                          "signed_dist_to_prev_bp: start - end of the previous unit (negative = overlap); strand_rel: relative to the majority strand of the members"])
        # 3 sequence_class_membership
        cl_of = {}
        for c, us in self.units.items():
            for u in P.members(us):
                cl_of[(self.qc[c]["family_id"], self.qc[c]["hap"], u["gene_id"])] = c
        for r in self.class_rows:
            r["cluster_id"] = cl_of.get((r["family_id"], r["hap"], r["gene_id"]), "")
        write_tsv(self.path("sequence_class_membership.tsv"), self.class_rows,
                  ["family_id", "hap", "gene_id", "cluster_id", "cutoff_key", "identity_cutoff", "coverage_cutoff", "linkage", "class_label", "class_size",
                   "mean_identity_within", "best_other_class", "mean_identity_best_other", "margin", "n_outside_pairs_passing", "flags", "similarity_source"],
                  head + ["classes inside one family, copies of both haplotypes pooled; one row per copy and cut-off; no cut-off is the default (0.7 = historical candidate only)",
                          "margin = mean identity to the own class - mean identity to the best other class (confidence); class letters are local to a family and a cut-off"])
        write_tsv(self.path("sequence_class_chaining_audit.tsv"), self.class_audit,
                  ["family_id", "cutoff_key", "identity_cutoff", "coverage_cutoff", "n_copies", "n_with_protein", "n_classes_complete", "n_classes_single_linkage",
                   "single_linkage_classes_with_failing_pair", "n_copies_ambiguous"], head + ["complete linkage (used) against single linkage (not used): classes that single linkage would build with at least one failing pair"])
        # 4 modules + statements
        mrows, srows = [], []
        for c in self.units:
            for key in list(self.cuts) + [self.alt_key]:
                res = self.mod[c][key]
                st = dict(res["statements"])
                st.update(cluster_id=c, cutoff_key=key, signed_path=" ".join(res["tokens"][:400]))
                srows.append(st)
                for i, m in enumerate(res["modules"], 1):
                    mrows.append(dict(m, cluster_id=c, cutoff_key=key, module_id=f"{c}|{key}|M{i}", n_members=st["n_members"],
                                      eligibility=f">= {cfg['module']['min_tokens']} member genes and more than one signed class"))
                r = res["statements"]
                if r["longest_run"] >= 2:
                    mrows.append(dict(cluster_id=c, cutoff_key=key, module_id=f"{c}|{key}|R1", kind=M.KINDS["run"], unit=r["longest_run_token"], unit_tokens=1,
                                      unit_genes=1, n_repeats=r["longest_run"], members_in_module=r["longest_run"], coverage=r["longest_run"] / max(1, r["n_members"]),
                                      n_members=r["n_members"], order_p=r["run_p"], called=r["run_supported"], reason=r["run_reason"],
                                      eligibility=f"run statement: >= {cfg['run_test']['min_members']} member genes and more than one signed class",
                                      boundary_uncertainty="longest run only; other runs are in the path"))
        mcols = ["cluster_id", "cutoff_key", "module_id", "kind", "called", "reason", "unit", "unit_tokens", "unit_genes", "n_repeats", "repeats_partial_tokens",
                 "members_in_module", "n_members", "coverage", "span_bp", "span_start0", "span_end", "period_tokens", "period_bp_median", "period_bp_qcd",
                 "sequence_support_partner_sim_median", "sequence_support_n_pairs", "aligned_pairs", "same_label_pairs", "mismatches", "lost_members",
                 "intervening_other_genes", "assembly_gaps_in_span", "boundary_uncertainty", "order_p", "order_draws", "order_score", "order_null_median", "eligibility"]
        write_tsv(self.path("cluster_recurrent_modules.tsv"), mrows, mcols,
                  head + ["one row per repeated block found in a cluster path at one class cut-off; called = order test passed (blocks that failed are kept with the reason)",
                          "kind is a description of the block (single-gene run / two-token alternation / multigene tandem unit / dispersed repeat / inverted block), not an architecture class",
                          "no module is forced: clusters without a row have no repeated block; periodicity of spacing is a separate statement (cluster_path_statements.tsv)"])
        write_tsv(self.path("cluster_path_statements.tsv"), srows, ["cluster_id", "cutoff_key", "n_members", "n_signed_labels", "periodic_module_statement"],
                  head + ["the four separate statements per path and cut-off: run / module / lag / spacing (+ orientation), each with tested, P, supported and the reason when not tested"])
        # 5 features (raw, transformed, scaled)
        prim = getattr(self, "primary", {})
        des = prim.get("design") if prim else None
        zmap = {}
        if des:
            for i, c in enumerate(des["ids"]):
                zmap[c] = {n: des["Z"][i, j] for j, n in enumerate(des["names"])}
        frows = []
        for c in self.units:
            v = self.table[c]
            r = dict(cluster_id=c, in_shape_model=bool(des and c in zmap),
                     not_in_shape_model_reason=(prim.get("why_not", {}).get(c) or (des["not_in_model"].get(c, "") if des else "")) if not (des and c in zmap) else "",
                     qc_flags=self.qc[c]["flags"], callable_span_bp=self.qc[c]["callable_span_bp"], n_other_genes=self.qc[c]["n_other_genes"],
                     n_pseudogene_records=self.qc[c]["n_pseudogene_records"], n_assembly_gaps=self.qc[c]["n_assembly_gaps"],
                     missing_reasons="; ".join(f"{k}: {w}" for k, w in sorted(self.missing[c].items())))
            for n in F.F_NAMES:
                r[f"raw__{n}"] = v[n]
                r[f"t__{n}"] = F.transform(n, v[n])
                if n in F.F_SHAPE:
                    r[f"z__{n}"] = zmap.get(c, {}).get(n, float("nan"))
            for k2, x in v.items():
                if "@" in k2:
                    r[f"raw__{k2}"] = x
            for k2, x in self.w37[c].items():
                r[f"w37__{k2}"] = x
            frows.append(r)
        write_tsv(self.path("cluster_architecture_features.tsv"), frows, None,
                  head + ["raw__ = measured value; t__ = transformed (see the dictionary); z__ = robust-scaled (median / IQR, clipped) value used in the shape model, NaN when the locus or the feature is not in the model",
                          "raw__<feature>@<cutoff> = value at one class cut-off; the fingerprint value of a class-dependent feature is the median over the identity grid",
                          "w37__ = the pilot's features computed by the unchanged pilot code (not in the model); NaN = undefined, reason in missing_reasons; nothing undefined is set to 0"])
        drows = F.dictionary_rows()
        if des:
            lg = {r["feature"]: r for r in des["log"]}
            for r in drows:
                r.update({f"model_{k}": v for k, v in lg.get(r["feature"], {}).items() if k not in ("feature", "feature_group")})
        write_tsv(self.path("cluster_architecture_feature_dictionary.tsv"), drows, None, head + ["feature dictionary: unit, denominator, missingness convention, and what the primary model did with each feature"])
        # QC
        self._write_qc(des)
        # 6 distance (sparse: 15 nearest neighbours; full matrix on the cache drive)
        if des and "D" in prim:
            D = prim["D"]
            ids = des["ids"]
            k = min(15, len(ids) - 1)
            rows = []
            for i, c in enumerate(ids):
                for j in np.argsort(D[i])[1:k + 1]:
                    rows.append(dict(cluster_id=c, neighbour=ids[j], rank=int(np.where(np.argsort(D[i]) == j)[0][0]), distance=D[i, j]))
            full = ""
            if cfg.get("cache_dir"):
                full = os.path.join(cfg["cache_dir"], "cluster_architecture_distance_full.npz")
                np.savez_compressed(full, ids=np.array(ids), D=D)
            write_tsv(self.path("cluster_architecture_distance.tsv"), rows, None,
                      head + [f"documented sparse equivalent: the {k} nearest neighbours of each locus of the shape model; Euclidean distance on the robust-scaled, group-weighted features",
                              f"full square matrix ({len(ids)} x {len(ids)}): {full or 'not written (no cache_dir)'}; homologous path distances are in homologous_cluster_architecture_comparison.tsv, never mixed with this"])
        # 7 assignments
        arows = []
        for mm, fit in self.fits.items():
            if "ward" not in fit:
                continue
            ids = fit["design"]["ids"]
            base = dict(run_version=CFG.VERSION, cluster_calls=self.label, model=f"minimum {mm} member genes")
            for k, lab in fit["ward"].items():
                un = fit.get("uncertainty", {}).get(k)
                for i, c in enumerate(ids):
                    arows.append(dict(base, cluster_id=c, method="Ward on robust-scaled Euclidean", configuration=f"k = {k}", group=int(lab[i]),
                                      uncertainty=float(un[i]) if un is not None else float("nan"), noise=False,
                                      supported_cut=k in fit.get("types_supported_k", [])))
            for k, lab in fit.get("gower", {}).items():
                for i, c in enumerate(ids):
                    arows.append(dict(base, cluster_id=c, method="average linkage on Gower distance", configuration=f"k = {k}", group=int(lab[i]), uncertainty=float("nan"), noise=False, supported_cut=False))
            for mcs, (lab, pr) in fit.get("hdbscan", {}).items():
                for i, c in enumerate(ids):
                    arows.append(dict(base, cluster_id=c, method="HDBSCAN", configuration=f"min_cluster_size {mcs}", group=int(lab[i]), uncertainty=1.0 - float(pr[i]),
                                      noise=bool(lab[i] == -1), supported_cut=False))
            for c, w in {**fit.get("why_not", {}), **fit["design"]["not_in_model"]}.items():
                arows.append(dict(base, cluster_id=c, method="not in the model", configuration="", group="", uncertainty=float("nan"), noise="", supported_cut="", reason=w))
        v = self.primary.get("verdict", "not fitted") if self.primary else "not fitted"
        write_tsv(self.path("cluster_architecture_assignments.tsv"), arows, ["cluster_id", "model", "method", "configuration", "group", "uncertainty", "noise", "supported_cut", "reason", "run_version", "cluster_calls"],
                  head + [f"VERDICT of the primary model: {v}",
                          "groups are numbered by size and carry no name; uncertainty (Ward) = 1 - agreement of the locus's co-assignments between the full fit and the subsamples; HDBSCAN: 1 - membership probability, noise = unassigned",
                          "supported_cut = False for every row when the verdict is 'continuum only': the cuts are then candidate cuts shown for inspection, not types"])
        # 8 stability
        write_tsv(self.path("cluster_architecture_stability.tsv"), self.stab_rows,
                  ["model", "dimension", "configuration", "statistic", "value", "q25", "q75", "min", "reference_median", "reference_q95", "p", "n_draws", "n_loci", "note"],
                  head + [f"VERDICT of the primary model: {v}"])
        # 9 homologous comparison
        write_tsv(self.path("homologous_cluster_architecture_comparison.tsv"), self.pair_rows,
                  ["pair_id", "cluster_a", "cluster_b", "correspondence_class", "correspondence_support", "correspondence_source", "cutoff_key", "state", "n_a", "n_b",
                   "d_signed", "d_unsigned", "part_copy_number", "part_class_turnover", "part_reordering", "part_orientation", "orientation_used", "orientation_tie",
                   "class_jaccard", "retained_copies", "retained_share_of_smaller", "retained_same_strand_share", "neighbours_kept_share", "relative_orientation_kept_share",
                   "spacing_log2_ratio_b_over_a", "module_homology", "n_cooptimal_alignments", "correspondence_state"],
                  head + ["homologous clusters are named by the correspondence table (independent anchors), never by architecture distance; this table does not read any group assignment",
                          "d_signed = Levenshtein / max length of the signed class paths, minimised over whole-locus reversal with sign inversion; d_signed = copy_number + class_turnover + reordering + orientation",
                          "one row per pair and class cut-off, plus a 'grid_median' row; pairs of one family are not independent of each other"])
        write_tsv(self.path("homologous_feature_conservation.tsv"), self.cons_rows, ["subset", "feature", "feature_group", "n_pairs", "state"],
                  head + ["one pair per family block (the pair with most copies); NEG- = the same clusters re-paired at random across families; P = share of re-pairings with a median |difference| at least as small",
                          f"test family (written before the run): the features of the primary shape model, per subset (in_test_family, n_tests_in_family); with {cfg['homolog']['n_perm']} re-pairings the smallest P is {1 / (1 + cfg['homolog']['n_perm']):.4f}, so a feature passes the Bonferroni limit (0.05 / number of model features) only when NO re-pairing is as alike, and only if the family has at most {int(0.05 * (1 + cfg['homolog']['n_perm']))} features; other rows are descriptive"])
        # 10 external
        write_tsv(self.path("cluster_architecture_external_annotations.tsv"), list(self.ext_rows.values()), None,
                  head + ["overlays joined AFTER the model was fitted; none of these columns is a discovery feature; SD columns are provisional until the final SD pairs are frozen"])

    def _write_qc(self, des):
        rows = []
        el = set(des["ids"]) if des else set()
        for n in F.F_NAMES:
            x = np.array([F.transform(n, self.table[c][n]) for c in self.units], dtype=float)
            xe = np.array([F.transform(n, self.table[c][n]) for c in self.units if c in el], dtype=float)
            ok = ~np.isnan(x)
            r = dict(feature=n, feature_group=F.F_GROUP[n], n_loci=len(x), n_defined=int(ok.sum()), missing_share=float(1 - ok.mean()) if len(x) else float("nan"))
            if ok.any():
                r.update(min=float(np.nanmin(x)), q25=float(np.nanpercentile(x, 25)), median=float(np.nanmedian(x)), q75=float(np.nanpercentile(x, 75)), max=float(np.nanmax(x)))
            if len(xe) and (~np.isnan(xe)).any():
                r.update(model_loci=len(xe), model_median=float(np.nanmedian(xe)), model_iqr=float(np.nanpercentile(xe, 75) - np.nanpercentile(xe, 25)))
            rows.append(r)
        write_tsv(self.path("cluster_architecture_qc_features.tsv"), rows, None, self.head + ["QC: distribution and missingness of every feature (transformed scale), all loci and the loci of the primary model"])
        if des:
            from scipy.stats import spearmanr
            rho = spearmanr(des["T"]).statistic if des["T"].shape[1] > 2 else np.array([[1.0]])
            cr = [dict(feature_a=a, feature_b=b, group_a=F.F_GROUP[a], group_b=F.F_GROUP[b], spearman_rho=float(rho[i, j]))
                  for i, a in enumerate(des["names"]) for j, b in enumerate(des["names"]) if i < j]
            write_tsv(self.path("cluster_architecture_qc_correlations.tsv"), cr, None, self.head + ["QC: Spearman correlation between the features of the primary model"])
            if self.primary.get("size_association"):
                write_tsv(self.path("cluster_architecture_qc_size_association.tsv"), self.primary["size_association"], None,
                          self.head + ["QC: Spearman correlation of every model feature and of the first principal components with gene number and span (size is not in the shape model)"])
            pc = self.primary["pca"]
            lr = [dict(feature=n, feature_group=g, **{f"PC{k + 1}": float(pc["loadings"][k, j]) for k in range(min(6, pc["loadings"].shape[0]))}) for j, (n, g) in enumerate(zip(des["names"], des["groups"]))]
            lr.append(dict(feature="explained variance ratio", feature_group="", **{f"PC{k + 1}": float(pc["ratio"][k]) for k in range(min(6, len(pc["ratio"])))}))
            write_tsv(self.path("cluster_architecture_pca_loadings.tsv"), lr, None, self.head + ["PCA of the group-weighted robust-scaled features: an ordination, not a label assignment"])
            sr = [dict(cluster_id=c, **{f"PC{k + 1}": float(pc["scores"][i, k]) for k in range(min(6, pc["scores"].shape[1]))}) for i, c in enumerate(des["ids"])]
            write_tsv(self.path("cluster_architecture_pca_scores.tsv"), sr, None, self.head)
        fam = {}
        for c in self.units:
            q = self.qc[c]
            d = fam.setdefault(q["family_id"], dict(family_id=q["family_id"], n_clusters=0, n_in_model=0, n_members_total=0, haplotypes=set()))
            d["n_clusters"] += 1
            d["n_in_model"] += c in el
            d["n_members_total"] += self.table[c]["n_members"]
            d["haplotypes"].add(q["hap"])
        for d in fam.values():
            d["haplotypes"] = ";".join(sorted(d["haplotypes"]))
        write_tsv(self.path("cluster_architecture_qc_family_representation.tsv"), list(fam.values()), None, self.head + ["QC: clusters per family label, all and in the primary model (family is not a feature)"])
        write_tsv(self.path("cluster_architecture_qc_clusters.tsv"), list(self.qc.values()), None, self.head + ["QC per cluster: span, callable span, assembly gaps, members not found in the annotation, excluded intervals, physical-locus duplicates"])

    def manifest(self, extra_files=()):
        cfg = self.cfg
        rows = [I.file_row("cluster table (versioned input)", cfg["cluster_table"]["path"], self.label)]
        for hap, g in cfg["genes"].items():
            for p in g.get("gff", []):
                rows.append(I.file_row(f"gene annotation {hap} (protein-coding, one locus per gene)", p))
            for p in g.get("pseudogene_gff", []):
                rows.append(I.file_row(f"pseudogene records {hap} (uncertain genes)", p))
            if g.get("protein_fasta"):
                rows.append(I.file_row(f"proteins {hap} (longest per gene)", g["protein_fasta"]))
        for hap, p in cfg["gaps_bed"].items():
            rows.append(I.file_row(f"assembly gaps {hap} (runs of N)", p))
        rows.append(I.file_row("excluded / masked assembly intervals", cfg.get("excluded_bed")))
        if cfg.get("correspondence_table"):
            rows.append(I.file_row("homologous cluster pairs (independent anchors)", cfg["correspondence_table"].get("path"), cfg["correspondence_table"].get("label", "")))
        for k, e in cfg.get("external", {}).items():
            if isinstance(e, dict) and e.get("path"):
                rows.append(I.file_row(f"overlay after discovery: {k}", e["path"], e.get("label", "")))
        here = os.path.dirname(os.path.abspath(__file__))
        for f in sorted(os.listdir(here)):
            if f.endswith(".py"):
                rows.append(I.file_row("code", os.path.join(here, f)))
        for p in extra_files:
            rows.append(I.file_row("config", p))
        import scipy
        import sklearn
        import matplotlib
        try:
            import parasail
            pv = getattr(parasail, "__version__", "?")
        except Exception:
            pv = "not importable"
        soft = f"python {platform.python_version()}; numpy {np.__version__}; scipy {scipy.__version__}; pandas {pd.__version__}; scikit-learn {sklearn.__version__}; matplotlib {matplotlib.__version__}; parasail {pv}"
        with open(self.path("cluster_architecture_config_used.json"), "w", encoding="utf-8") as fh:
            json.dump(dict(version=CFG.VERSION, note=CFG.PROPOSAL_NOTE, config=cfg, seeds=dict(seed=cfg["seed"], per_cluster="random.Random('<seed>|<cluster_id>|<cutoff>')",
                           model="numpy default_rng(seed)"), software=soft, step_seconds=self.times), fh, indent=1, default=str)
        write_tsv(self.path("cluster_architecture_input_manifest.tsv"), rows, ["role", "path", "state", "bytes", "modified", "md5", "note"],
                  self.head + [f"software: {soft}", f"seed {cfg['seed']}; full configuration: cluster_architecture_config_used.json; step seconds: {self.times}"])


def _unit_key(unit):
    """a unit up to rotation and whole-locus reversal"""
    t = unit.split()
    best = None
    for seq in (t, [P.flip(x.split("x")[0]) + ("x" + x.split("x")[1] if "x" in x[1:] and x.split("x")[-1].isdigit() else "") for x in reversed(t)]):
        for i in range(len(seq)):
            r = tuple(seq[i:] + seq[:i])
            if best is None or r < best:
                best = r
    return best


def run(cfg, out_dir, nulls=True, log=print, config_path=None):
    R = Run(cfg, out_dir, log)
    R.timed("inputs", R.load)
    R.timed("paths", R.build_paths)
    R.timed("similarity + classes", R.similarity_and_classes)
    R.timed("modules", lambda: R.modules(nulls=nulls))
    R.timed("features", R.features)
    R.timed("model", R.model)
    R.timed("homologous comparison", R.homologs)
    R.timed("overlays", R.external)
    R.timed("write", R.write)
    R.manifest([config_path] if config_path else [])
    sdir = cfg.get("cache_dir") or out_dir
    os.makedirs(sdir, exist_ok=True)
    spath = os.path.join(sdir, "run_state_" + I.hashlib.sha1(os.path.abspath(out_dir).encode()).hexdigest()[:10] + ".pkl")
    with open(os.path.join(out_dir, "run_state_location.txt"), "w", encoding="utf-8") as fh:
        fh.write(spath + "\n")
    with open(spath, "wb") as fh:
        pickle.dump(dict(units=R.units, qc=R.qc, table=R.table, missing=R.missing, labels=R.labels, fits=R.fits, block=R.block, mod=R.mod,
                         pair_rows=R.pair_rows, cons_rows=R.cons_rows, ext_rows=R.ext_rows, label=R.label, cuts=R.cuts, times=R.times,
                         indep_pairs=getattr(R, "indep_pairs", []), cfg=cfg), fh)
    return R

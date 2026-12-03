"""Write the standard output tree of one run: whole-run tables, then one folder per family, component and cluster."""
import os, json, glob, time, datetime
from collections import defaultdict, OrderedDict
from . import util as U, VERSION
from . import schema as S
from .model import RESIDUAL, NO_TG_CLASS, CP_WORDS

NOTCL = "not in a cluster"
MUDR_KEYS = ("T", "M", "U", "D", "R")


class Exporter:
    def __init__(self, M, out, only=None, force=False, cards=True, log=print):
        self.M, self.out, self.force, self.cards, self.log = M, out, force, cards, log
        self.only = set(only) if only else None
        self.figs = []           # figures_index rows
        self.manifest_src = {}   # rel path -> (source file)
        self.cl = {}             # per-cluster derived values
        self.t0 = time.time()
        os.makedirs(out, exist_ok=True)
        self.header = [f"{VERSION}; run {M.run_id} ({M.kind}); written {datetime.date.today().isoformat()}",
                       "haplotypes: Gar = C. gariepinus haplotype, Mac = C. macrocephalus haplotype of the F1 assembly " + M.P.get("genomes", {}).get("assembly", "") + "; coordinates 1-based, closed"]
        if M.kind != "run of record":
            self.header.append("CHECK RUN, NOT OF RECORD: no number of this table is a result of record")

    # ------------------------------------------------------------------ paths
    def rel(self, p):
        return os.path.relpath(p, self.out).replace("\\", "/")

    def fam_dir(self, fid):
        return os.path.join(self.out, "families", self.M.families[fid]["folder"])

    def comp_dir(self, kid):
        return os.path.join(self.fam_dir(self.M.components[kid]["family_id"]), "components", kid)

    def cl_dir(self, cid):
        c = self.M.clusters[cid]
        return os.path.join(self.comp_dir(c["component_id"]), "clusters", cid)

    def want(self, fid):
        return self.only is None or fid in self.only

    def table(self, name, rows, extra_cols=None, comments=()):
        desc, cols = S.T[name]
        names = [c for c, _ in cols if not c.startswith("<")] + list(extra_cols or [])
        p = U.write_tsv(os.path.join(self.out, "tables", name), rows, names, self.header + [desc] + list(comments))
        txt = [name, "=" * len(name), "", desc, "", "One row = " + desc.split(".")[0].replace("One row per ", "one ").replace("Long form: one row per ", "one ") + ".", "", "Columns", "-------"]
        for c, d in cols:
            txt.append(f"{c}\t{d}")
        txt += [f"{c}\t{S.EXTRA_COLS.get(c, 'not defined')}" for c in (extra_cols or [])]
        rem = sum(str(r.get("state", "")).startswith("not a component") for r in rows) if name == "components.tsv" else 0
        txt += ["", f"Rows in this export: {len(rows)}" + (f" = {len(rows) - rem} components + {rem} remainder row{'s' if rem != 1 else ''} (state 'not a component: remainder row ...', one per family unit: its counted copies outside every cluster)" if rem else ""), "Written by " + VERSION]
        U.write_text(os.path.join(self.out, "tables", name.rsplit(".", 1)[0] + ".README.txt"), "\n".join(txt) + "\n")
        return p

    # ------------------------------------------------------------------ derived values per cluster
    def derive(self):
        M = self.M
        pages_of = defaultdict(list)
        for pg in M.page_rows:
            for c in pg["clusters"]:
                pages_of[c].append(pg)
        self.pages_of = pages_of
        tip_pages = defaultdict(set); self.tips_of = defaultdict(list)
        for uid, T in M.unit_tables.items():
            for t in T["tips"]:
                if t.get("copy_id"):
                    tip_pages[t["copy_id"]].add(int(t["pdf_page"])); self.tips_of[t["copy_id"]].append(dict(t, family_unit=uid))
        self.tip_pages = tip_pages
        for cid, c in M.clusters.items():
            ids = M.members.get(cid, [])
            cps = [M.copies[k] for k in ids]
            unit = c["family_id"] in M.unit_tables or M.families[c["family_id"]]["unit_of_record"] != "none" or any(x["tree_group_id"] for x in cps)          # a label outside the unit's labels whose genes are copies of a family unit carries their tree groups
            tg = {x["tree_group_id"] for x in cps if x["tree_group_id"]}
            res = {x["tree_group_id"] for x in cps if x["group_kind_code"] == "residual"}
            tp = sorted({p for k in ids for p in tip_pages.get(k, ())})
            pg = pages_of.get(cid, [])
            cs = c["counterpart_detail"]          # one rule for flag, component state, card and table (model._counterpart)
            ms = M.mask_state(c["chromosome"], c["start"], c["end"])
            lg15 = ("no" if ms == "no" else ms.replace("inside an interval", "overlaps an interval")) if "LG15" not in c["chromosome"] else ("on LG15; " + ("outside the masked interval" if ms == "no" else ms.replace("inside an interval", "overlaps an interval")))
            self.cl[cid] = dict(n_copies=len(ids), n_copies_counted=sum(x["counted"] == "yes" for x in cps), n_copies_annotated=sum(x["annotated"] == "yes" for x in cps),
                                n_orthogroups=len({x["orthogroup"] for x in cps if x["orthogroup"] != "no orthogroup"}),
                                n_tree_groups=len(tg) if unit else NO_TG_CLASS, n_residual_groups=len(res) if unit else NO_TG_CLASS,
                                n_copies_in_residual_groups=sum(x["group_kind_code"] == "residual" for x in cps) if unit else NO_TG_CLASS,
                                n_copies_without_tree_group=sum(not x["tree_group_id"] for x in cps) if unit else NO_TG_CLASS,
                                counterpart_class=c["counterpart_class"], counterpart_state=cs, LG15_mask=lg15, tree_pages=", ".join(map(str, tp)) if tp else ("no tree page holds a copy of this cluster" if unit else NO_TG_CLASS),
                                locus_map_pages=", ".join(p["page_id"] for p in pg) if pg else "locus map not rendered", unit=unit,
                                organisation="not_computed: organisation layer not read yet")

    # ------------------------------------------------------------------ whole-run tables
    def tables(self):
        M = self.M
        rows = []
        for k, c in M.copies.items():
            rows.append(dict(c, family_labels="; ".join(c["family_labels"]) if c["family_labels"] else "no catalogue label (copy of the family unit outside the catalogue labels)",
                             cluster_id=c["cluster_id"] or NOTCL, all_cluster_ids="; ".join(c["all_clusters"]) or NOTCL, component_id=c["component_id"] or NOTCL,
                             primary_cluster_counted_once=(M.clusters[c["cluster_id"]]["counted_once"] if c["cluster_id"] else NOTCL)))
        self.table("copies.tsv", rows)
        U.write_tsv(os.path.join(self.out, "tables", "cluster_members.tsv"),
                    [dict(cluster_id=cid, rank_in_cluster=i + 1, copy_id=k, primary_cluster_of_the_copy="yes" if M.copies[k]["cluster_id"] == cid else "no", member_start=max(M.mc(cid, k)[0], M.clusters[cid]["start"]), member_end=min(M.mc(cid, k)[1], M.clusters[cid]["end"]),
                          same_interval_as_the_copy_record="yes" if M.mc(cid, k) == (M.copies[k]["start"], M.copies[k]["end"]) else f"no: copy record {M.copies[k]['start']}-{M.copies[k]['end']} (merged record of the family unit)") for cid in M.clusters for i, k in enumerate(M.members.get(cid, []))],
                    ["cluster_id", "rank_in_cluster", "copy_id", "primary_cluster_of_the_copy", "member_start", "member_end", "same_interval_as_the_copy_record"], self.header + ["long form: one row per copy x cluster that lists it, in genomic order inside the cluster (a copy with two family labels, or of a unit and a label, has a row in each cluster)"])
        # tree groups
        g_rows, gm_rows = [], []
        for gid, g in M.groups.items():
            cps = [M.copies[k] for k in g["copies"]]
            cl = sorted({c["cluster_id"] for c in cps if c["cluster_id"]}, key=U.natkey)
            sh = sorted({c["support_SH_aLRT"] for c in cps if c["support_SH_aLRT"]}); uf = sorted({c["support_UFBoot"] for c in cps if c["support_UFBoot"]})
            none = "not applicable: terminal branch" if g["kind_code"] == "singleton" else "not in the tip table of the tree figures"
            tp = sorted({p for k in g["copies"] for p in self.tip_pages.get(k, ())})
            g_rows.append(dict(tree_group=gid, family_id=g["family_id"], subset_tree=g["subset_tree"], kind=g["kind"], copies_Gar=sum(c["haplotype"] == "Gar" for c in cps), copies_Mac=sum(c["haplotype"] == "Mac" for c in cps),
                               copies_total=len(cps), copies_in_clusters=sum(bool(c["cluster_id"]) for c in cps), n_clusters=len(cl), clusters="; ".join(cl) or "none: no copy in a cluster",
                               support_SH_aLRT="; ".join(sh) or none, support_UFBoot="; ".join(uf) or none, group_flags=g["flags"].replace(";", "; "), stability=g["stability"], group_N0=g["group_N0"],
                               tree_pages=", ".join(map(str, tp)) or "no tree page (tree figures not given for this run)"))
            for c in cps:
                gm_rows.append(dict(tree_group=gid, kind=g["kind"], family_id=g["family_id"], copy_id=c["copy_id"], haplotype=c["haplotype"], subset_tree=g["subset_tree"],
                                    support_SH_aLRT=c["support_SH_aLRT"] or none, support_UFBoot=c["support_UFBoot"] or none, cluster_id=c["cluster_id"] or NOTCL))
        self.table("tree_groups.tsv", g_rows, comments=["the tree group of record = the group at the ancestor of the two haplotypes (level N12 of the stored scheme); other stored level: N0 (column group_N0). GENESPACE ran on orthogroups, not on hierarchical orthogroups."])
        self.table("tree_group_membership.tsv", gm_rows)
        # clusters
        rows = []
        for cid, c in M.clusters.items():
            d = self.cl[cid]
            figs = ["cluster card"] if self.cards else []
            rows.append(dict(c, **d, span_bp=c["end"] - c["start"] + 1, partner_clusters=", ".join(c["partner_clusters"]) or "none", figures="; ".join(figs + (["locus map (component folder)"] if self.pages_of.get(cid) else [])) or "none",
                             folder=self.rel(self.cl_dir(cid))))
        self.cluster_rows = rows
        self.table("clusters.tsv", rows, extra_cols=getattr(self, "extra_cluster_cols", []))
        # components
        rows = []
        tm = {uid: M.tmudr(uid) for uid in M.unit_tables}
        for kid, k in M.components.items():
            r = dict(component_id=kid, family_id=k["family_id"], clusters=", ".join(k["clusters"]), n_clusters_Gar=sum(M.clusters[x]["haplotype"] == "Gar" for x in k["clusters"]),
                     n_clusters_Mac=sum(M.clusters[x]["haplotype"] == "Mac" for x in k["clusters"]), haplotypes=" + ".join(k["haplotypes"]), state=k["state"], source_component_id=k["source_component_id"],
                     locus_map_pages=", ".join(sorted({p["page_id"] for x in k["clusters"] for p in self.pages_of.get(x, [])})) or "locus map not rendered", folder=self.rel(self.comp_dir(kid)))
            self._mudr(r, tm.get(k["family_id"], {}).get(kid) if (k["family_id"] in tm and M.unit_tables[k["family_id"]]["lm"]) else None)
            rows.append(r)
        for uid in M.unit_tables:
            if M.unit_tables[uid]["lm"]:
                kid = f"{uid}-K00_outside_clusters"
                r = dict(component_id=kid, family_id=uid, clusters="none: counted copies of the unit outside every cluster", n_clusters_Gar=0, n_clusters_Mac=0, haplotypes="Gar + Mac", state="not a component: remainder row so that the columns add up to the family totals",
                         source_component_id="none", locus_map_pages="not applicable", folder="not applicable")
                self._mudr(r, tm[uid].get(kid, {})); rows.append(r)
        self.component_rows = rows
        self.table("components.tsv", rows)
        self.table("cluster_edges.tsv", M.edges)
        self._presence_absence()
        self._og_counts()
        return self

    def _mudr(self, r, d):
        for st, suf in (("all", ""), ("annotated", "_annotated")):
            for h in ("Gar", "Mac"):
                for k in MUDR_KEYS:
                    r[f"{h}_{k}{suf}"] = "not assessed: no hogweave run for this class" if d is None else d.get((st, h, k), 0)
        if d is None:
            r["T_equals_M_U_D_R"] = "not assessed"
        else:
            r["T_equals_M_U_D_R"] = "yes" if all(d.get((st, h, "T"), 0) == sum(d.get((st, h, k), 0) for k in "MUDR") for st in ("all", "annotated") for h in ("Gar", "Mac")) else "no"

    def row_key(self, fid, copy):
        """row of the presence / absence table for a copy inside a cluster of family fid"""
        if copy["tree_group_id"]:
            return copy["tree_group_id"], copy["group_kind"]
        unit = fid in self.M.unit_tables or self.M.families[fid]["unit_of_record"] != "none"
        if unit:
            return "no tree group | " + copy["orthogroup"], "orthogroup of copies without a tree group"
        return copy["orthogroup"], "orthogroup (class without tree groups of record)"

    def _presence_absence(self):
        M = self.M
        cids = list(M.clusters)
        rows = OrderedDict()
        for fid, F in M.families.items():
            for cid in F["clusters"]:
                for k in M.members.get(cid, []):
                    g, kind = self.row_key(fid, M.copies[k])
                    r = rows.setdefault((fid, g), dict(row_id=f"{fid}|{g}", family_id=fid, group=g, row_kind=kind, cells=defaultdict(list)))
                    r["cells"][cid].append(k)
        self.pa_rows = rows
        fam_of = {cid: c["family_id"] for cid, c in M.clusters.items()}
        d = os.path.join(self.out, "tables"); os.makedirs(d, exist_ok=True)
        desc, cols = S.T["group_presence_absence.tsv"]
        ann = ["row_id", "family_id", "group", "row_kind", "n_clusters", "n_copies_in_clusters", "n_copies_Gar", "n_copies_Mac"]
        with open(os.path.join(d, "group_presence_absence.tsv"), "w", encoding="utf-8", newline="\n") as f1, open(os.path.join(d, "group_presence_absence.Rtab"), "w", encoding="utf-8", newline="\n") as f2, \
                open(os.path.join(d, "group_copy_number.Rtab"), "w", encoding="utf-8", newline="\n") as f3:
            for h in self.header + [desc]:
                f1.write("# " + h + "\n")
            f1.write("\t".join(ann + cids) + "\n"); f2.write("\t".join(["Group"] + cids) + "\n"); f3.write("\t".join(["Group"] + cids) + "\n")
            for (fid, g), r in rows.items():
                allc = [k for v in r["cells"].values() for k in v]
                a = [r["row_id"], fid, g, r["row_kind"], str(len(r["cells"])), str(len(allc)), str(sum(M.copies[k]["haplotype"] == "Gar" for k in allc)), str(sum(M.copies[k]["haplotype"] == "Mac" for k in allc))]
                f1.write("\t".join(a + [", ".join(r["cells"][c]) if c in r["cells"] else ("" if fam_of[c] == fid else "na") for c in cids]) + "\n")
                f2.write("\t".join([r["row_id"]] + ["1" if c in r["cells"] else "0" for c in cids]) + "\n")
                f3.write("\t".join([r["row_id"]] + [str(len(r["cells"].get(c, ()))) for c in cids]) + "\n")
        ntg = defaultdict(int); ntg_in = defaultdict(int)
        comp = []
        seen_groups = {(fid, g) for (fid, g) in rows}
        for (fid, g), r in rows.items():
            allc = [k for v in r["cells"].values() for k in v]
            comp.append(dict(row_id=r["row_id"], family_id=fid, group=g, row_kind=r["row_kind"], residual_group="yes" if r["row_kind"].startswith("residual group") else "no", in_the_table="yes", copies_in_clusters=len(allc)))
        for gid, g in M.groups.items():
            ntg[g["family_id"]] += 1
            if (g["family_id"], gid) in seen_groups:
                ntg_in[g["family_id"]] += 1
            else:
                comp.append(dict(row_id=f"{g['family_id']}|{gid}", family_id=g["family_id"], group=gid, row_kind=g["kind"], residual_group="yes" if g["kind_code"] == "residual" else "no", in_the_table="no: no copy of the group is in a cluster of its family unit", copies_in_clusters=0))
        U.write_tsv(os.path.join(d, "group_presence_absence.rows.tsv"), comp, ["row_id", "family_id", "group", "row_kind", "residual_group", "in_the_table", "copies_in_clusters"],
                    self.header + ["companion of group_presence_absence.tsv / .Rtab / group_copy_number.Rtab: the kind of every row (the .Rtab files carry no annotation column), and the tree groups that are NOT rows because none of their copies is in a cluster"])
        self.pa_note = "Rows = groups with at least one copy in a cluster: " + "; ".join(f"{f} {ntg_in[f]} of {ntg[f]} tree groups" for f in ntg) + ". Tree groups without a clustered copy are not rows; they are listed in group_presence_absence.rows.tsv (in_the_table = no), which also gives row_kind and residual_group for every row of the .Rtab files."
        txt = ["group_presence_absence.tsv / .Rtab / group_copy_number.Rtab", "", desc, "", self.pa_note, "", "Columns"] + [f"{c}\t{x}" for c, x in cols] + [
            "", "group_presence_absence.Rtab: same rows and cluster columns, 1 = at least one copy, 0 = none (also 0 for clusters of another family: use the family_id of the .tsv to restrict).",
            "group_copy_number.Rtab: same, number of copies.", f"Rows: {len(rows)}; cluster columns: {len(cids)}", "Roary correspondence: gene_presence_absence.csv / .Rtab (isolate columns -> cluster columns; gene ids -> copy ids)."]
        U.write_text(os.path.join(d, "group_presence_absence.README.txt"), "\n".join(txt) + "\n")

    def _og_counts(self):
        M = self.M
        d = defaultdict(lambda: defaultdict(int)); fams = defaultdict(set)
        for k, c in M.copies.items():
            og = c["orthogroup"]; h = c["haplotype"]
            d[og][h + "_copies"] += 1; d[og][h + "_annotated"] += c["annotated"] == "yes"; d[og][h + "_counted"] += c["counted"] == "yes"; d[og][h + "_in_clusters"] += bool(c["cluster_id"])
            for f in ([c["family_unit"]] if c["family_unit"] in M.families else []) + c["family_labels"]:
                fams[og].add(f)
        self.og_fams = fams
        of = getattr(self, "of_counts", {})
        rows = []
        for og in sorted(d):
            r = dict(orthogroup=og, family_ids="; ".join(sorted(fams[og])) or "none")
            for h in ("Gar", "Mac"):
                for s in ("copies", "annotated", "counted", "in_clusters"):
                    r[f"{h}_{s}"] = d[og].get(f"{h}_{s}", 0)
                r[f"{h}_genes_in_OrthoFinder"] = of.get(og, {}).get(h, "not read: OrthoFinder table not given" if not of else ("not applicable" if og == "no orthogroup" else 0))
            rows.append(r)
        self.table("orthogroup_x_haplotype_counts.tsv", rows)

    # ------------------------------------------------------------------ families table (after the folders: counts of figures)
    def families_table(self):
        M = self.M; rows = []
        ncards = defaultdict(int); npages = defaultdict(int)
        for f in self.figs:
            if f["kind"] == "cluster card":
                ncards[f["family_id"]] += 1
            if f["kind"].startswith("locus map") and f["path"].endswith(".png"):
                npages[f["family_id"]] += 1
        ncop = defaultdict(lambda: [0, 0, 0])
        for k, c in M.copies.items():
            for f in set(([c["family_unit"]] if c["family_unit"] in M.families else []) + c["family_labels"]):
                ncop[f][0] += 1; ncop[f][1] += c["counted"] == "yes"; ncop[f][2] += bool(c["cluster_id"])
        for fid, F in M.families.items():
            s = F.get("state_row") or {}
            cl = [M.clusters[x] for x in F["clusters"]]
            isunit = fid in M.unit_tables
            if isunit:
                tl = ("tree of record" if M.kind == "run of record" else "check run only") + ": %d subset trees, %d tree groups" % (len(M.unit_tables[fid]["trees"]), sum(g["family_id"] == fid for g in M.groups.values()))
            elif F["unit_of_record"] != "none":
                tl = "covered by the tree groups of the family unit " + F["unit_of_record"]
            else:
                tl = "none (%s)" % ("a check run exists: see check_runs_not_of_record" if s.get("ii_tree_on_check_run", "no").startswith("yes") else NO_TG_CLASS)
            rows.append(dict(family_id=fid, family_name=F["family_name"], family_kind=F["family_kind"], unit_of_record=F["unit_of_record"],
                             clusters_Gar=sum(c["haplotype"] == "Gar" for c in cl), clusters_Mac=sum(c["haplotype"] == "Mac" for c in cl),
                             clusters_Gar_counted_once=sum(c["haplotype"] == "Gar" and c["counted_once"] == "yes" for c in cl), clusters_Mac_counted_once=sum(c["haplotype"] == "Mac" and c["counted_once"] == "yes" for c in cl),
                             components=sum(k["family_id"] == fid for k in M.components.values()), copies=ncop[fid][0], copies_counted=ncop[fid][1], copies_in_clusters=ncop[fid][2], tree_layer=tl,
                             matrix_figure="yes (matrices folder)" if isunit and any(f["family_id"] == fid and f["kind"].startswith("matrix") for f in self.figs) else s.get("iii_cluster_x_group_matrix_figure", "") or "no",
                             architecture_entry=s.get("iv_architecture_entry", "") or "not in the inventory of lane L88", population_layer=s.get("v_population_layer", "") or "not in the inventory of lane L88",
                             in_text=s.get("vi_in_text", "") or "not in the inventory of lane L88", missing=s.get("missing", "") or ("not in the inventory of lane L88" if not isunit else "see the labels of the unit"),
                             locus_map_pages=npages[fid], cluster_cards=ncards[fid], folder=self.rel(self.fam_dir(fid))))
        self.family_rows = rows
        self.table("families.tsv", rows)

    # ------------------------------------------------------------------ folders
    def fig(self, unit_type, unit_id, fid, kind, path, lane, src):
        self.figs.append(dict(unit_type=unit_type, unit_id=unit_id, family_id=fid, kind=kind, path=self.rel(path), source_lane=lane, source_file=src, state="DRAFT, not placed"))
        if src and os.path.exists(str(src)):
            self.manifest_src[self.rel(path)] = src

    def cp(self, src, dst, *figargs):
        if not src or not os.path.exists(src):
            return None
        U.copy_file(src, dst)
        self.manifest_src[self.rel(dst)] = src
        if figargs:
            self.fig(*figargs[:4], dst, figargs[4], src)
        return dst

    def families(self):
        M = self.M
        from . import cardfig
        for fid, F in M.families.items():
            if not self.want(fid):
                continue
            fd = self.fam_dir(fid); os.makedirs(fd, exist_ok=True)
            done = os.path.join(fd, "family.done.json")
            stamp = dict(version=VERSION, card_layout=9, units=getattr(self, "org_units_merged", 0), units_dir=getattr(self, "org_units_dir", ""), organisation=bool(getattr(self, "org", None)), sd=getattr(self, "sd_source", ""), run=M.run_id, clusters=len(F["clusters"]), pages=sorted(p["png"] + str(os.path.getmtime(p["png"]) if os.path.exists(p["png"]) else 0) for p in M.page_rows if p["family"] == fid), cards=self.cards)
            redo = self.force or not os.path.exists(done) or U.read_json(done).get("stamp") != stamp
            figs0 = len(self.figs)
            self._family_unit_figs(fid, F, fd)
            self._components(fid, F, fd, redo, cardfig)
            self._family_card(fid, F, fd)
            U.write_json(done, dict(stamp=stamp, figs=self.figs[figs0:], msrc={k: v for k, v in self.manifest_src.items() if k.startswith(self.rel(fd))}), indent=0)
        self.log(f"families written: {sum(self.want(f) for f in M.families)} ({time.time() - self.t0:.0f} s)")

    def _family_unit_figs(self, fid, F, fd):
        M = self.M; u = F.get("unit")
        if not u:
            return
        T = M.unit_tables[fid]
        # trees
        td = os.path.join(fd, "trees")
        man = []
        if os.path.exists(u.get("tree_pdf", "")):
            self.cp(u["tree_pdf"], os.path.join(td, os.path.basename(u["tree_pdf"])), "family", fid, fid, "tree pages (all subset trees, PDF)", "L88 family trees")
            for k in ("tree_index", "tree_tips"):
                self.cp(u[k], os.path.join(td, os.path.basename(u[k])))
            for f in sorted(glob.glob(os.path.join(u.get("tree_pages_dir", ""), "*.png"))):
                self.cp(f, os.path.join(td, "pages", os.path.basename(f)), "family", fid, fid, "tree page", "L88 family trees")
        else:
            M.not_produced.append(dict(output=f"families/{F['folder']}/trees (tree figures)", unit=fid, missing_input="tree figure pages (L88) for this run"))
        tfd = u.get("tree_files_dir", "")
        for t in T["trees"]:
            sub = t["subset_id"]; tf = t.get("tree_file", "")
            got = []
            if tfd and tf:
                stem = tf.rsplit(".", 1)[0]
                for f in sorted(glob.glob(os.path.join(tfd, stem + ".*"))):
                    self.cp(f, os.path.join(td, "tree_files", os.path.basename(f))); got.append(os.path.basename(f))
            ind = u.get("tree_inputs_dir", "")
            for f in sorted(glob.glob(os.path.join(ind, "subsets", f"{sub}_T1_17taxa.faa"))) if ind else []:
                self.cp(f, os.path.join(td, "tree_files", os.path.basename(f))); got.append(os.path.basename(f))
            aln = []; aln_state = "no alignment folder given for this run (tree_work_dir)"
            twd = u.get("tree_work_dir", "")
            if twd and tf:
                stem = tf.rsplit(".", 1)[0]
                for f in sorted(glob.glob(os.path.join(twd, stem, stem + ".*"))):
                    self.cp(f, os.path.join(td, "alignments", os.path.basename(f))); aln.append(os.path.basename(f))
                tr = os.path.join(twd, stem, stem + ".trim.faa"); tfp = os.path.join(tfd, tf) if tfd else ""
                if os.path.exists(tr) and tfp and os.path.exists(tfp):
                    ids = {l[1:].split()[0] for l in U.lines(tr) if l.startswith(">")}
                    import re as _re
                    leaves = set(_re.findall(r"[(,]([^(),:;]+):", U.read_text(tfp)))
                    aln_state = f"stored alignment of the tree job (as stored; not rebuilt): {len(ids)} sequences; the tree has {len(leaves)} leaves; same sequence set: {'yes' if ids == leaves else 'NO'}"
                    self.aln_mismatch = getattr(self, "aln_mismatch", 0) + (ids != leaves)
                else:
                    aln_state = "no stored alignment found for this subset tree in " + twd
                    M.not_produced.append(dict(output=self.rel(os.path.join(td, "alignments", stem + ".aln.faa")), unit=fid, missing_input="stored alignment of the subset tree job (" + stem + ")"))
            man.append(dict(subset_tree=sub, state=t.get("state", ""), tree_file=tf or "none", files_exported="; ".join(got) or "none: tree files not given for this run",
                            alignment=aln_state, alignment_files="; ".join(aln) or "none",
                            model=next((x.get("substitution_model", "") for x in T["tindex"] if x.get("subset_tree") == sub), "") or "not in the tree page index", leaves_in_tree=t.get("leaves_in_tree", ""),
                            roots_run=t.get("roots_run", ""), groups_root_stable=t.get("groups_root_stable", ""), copies_in_groups=t.get("copies_in_groups", ""), groups_residual=t.get("groups_residual", "") or "0",
                            copies_in_residual_groups=t.get("copies_in_residual_groups", "") or "0", gfcgraph_version=t.get("gfcgraph_version", "") or "see run_info.json"))
        if man:
            U.write_tsv(os.path.join(td, "TREES_MANIFEST.tsv"), man, list(man[0].keys()), self.header + ["one row per subset tree of the unit: state, files exported into tree_files/, model, counts of the stored scheme"])
            if ind and os.path.exists(os.path.join(ind, "subsets", f"{fid}_subset_leaf_map.tsv")):
                self.cp(os.path.join(ind, "subsets", f"{fid}_subset_leaf_map.tsv"), os.path.join(td, "tree_files", f"{fid}_subset_leaf_map.tsv"))
        # matrices and network figures
        fdir = u.get("figure_dir", "")
        if fdir and os.path.isdir(fdir):
            for f in sorted(glob.glob(os.path.join(fdir, f"FIGURE_*_{fid}_*"))):
                b = os.path.basename(f)
                if "layers_orthogroup" in b and "corrected" not in b:
                    continue          # superseded by the corrected version
                kind = "network" if "cluster_network" in b else "matrix"
                dst = os.path.join(fd, "network" if kind == "network" else "matrices", b)
                if b.lower().endswith((".png", ".pdf")):
                    what = ("network of clusters" if kind == "network" else "matrix: " + b.split("FIGURE_")[1].split("_" + fid)[0].replace("_", " ")) + (" (labelled version)" if "labelled" in b else "")
                    self.cp(f, dst, "family", fid, fid, what, "L35 hogweave figures (coordinator)")
                else:
                    self.cp(f, dst)
        ed = [e for e in M.edges if e["family_id"] == fid]
        if ed:
            U.write_tsv(os.path.join(fd, "network", "cluster_edges.tsv"), ed, [c for c, _ in S.T["cluster_edges.tsv"][1]], self.header + ["edges of this family (subset of tables/cluster_edges.tsv)"])

    def _components(self, fid, F, fd, redo, cardfig):
        M = self.M
        kids = [k for k, v in M.components.items() if v["family_id"] == fid]
        ed = [e for e in M.edges if e["family_id"] == fid]
        if ed and fid not in M.unit_tables:
            U.write_tsv(os.path.join(fd, "network", "cluster_edges.tsv"), ed, [c for c, _ in S.T["cluster_edges.tsv"][1]], self.header + ["edges of this family (subset of tables/cluster_edges.tsv)"])
        pdf = None; pdf_path = os.path.join(fd, f"cluster_cards_{fid}.pdf")
        if self.cards and F["clusters"]:
            if redo or not os.path.exists(pdf_path):
                from matplotlib.backends.backend_pdf import PdfPages
                pdf = PdfPages(pdf_path)
            self.fig("family", fid, fid, "cluster cards (all clusters of the family, PDF)", pdf_path, "L93 hogweave_export", "drawn by the exporter")
        crow = {r["component_id"]: r for r in self.component_rows}; clrow = {r["cluster_id"]: r for r in self.cluster_rows}
        ccols = [c for c, _ in S.T["components.tsv"][1]]; kcols = [c for c, _ in S.T["clusters.tsv"][1]] + list(getattr(self, "extra_cluster_cols", [])); pcols = [c for c, _ in S.T["copies.tsv"][1]]
        for kid in kids:
            k = M.components[kid]; kd = self.comp_dir(kid); os.makedirs(kd, exist_ok=True)
            U.write_tsv(os.path.join(kd, "component_card.tsv"), [dict(field=c, value=U.clean(crow[kid].get(c, ""))) for c in ccols], ["field", "value"], self.header + ["the row of tables/components.tsv of this component, one field per line"])
            # locus-map pages: the pages led by a cluster of the component; if none, every page that shows one of its clusters
            pgs = [p for p in M.page_rows if p["family"] == fid and p["lead"] in k["clusters"]] or [p for p in M.page_rows if p["family"] == fid and set(p["clusters"]) & set(k["clusters"])]
            got = []
            for p in pgs:
                for key, ext in (("png", ".png"), ("pdf", ".pdf")):
                    if self.cp(p[key], os.path.join(kd, f"locus_map_{p['page_id']}{ext}"), "component", kid, fid, "locus map (%s)" % p["layer"], p["source"]):
                        got.append(f"locus_map_{p['page_id']}{ext}")
                self.cp(p["values"], os.path.join(kd, f"locus_map_{p['page_id']}_VALUES_SHOWN.tsv"))
            md = [f"# Component {kid}", "", f"Family: {F['family_name']} ({fid}). Run: {M.run_id} ({M.kind}).", "", f"State: {k['state']}.", "", "| cluster | haplotype | position | copies | counterpart state |", "|---|---|---|---|---|"]
            for x in k["clusters"]:
                c = M.clusters[x]
                md.append(f"| {x} | {U.HAPNAME[c['haplotype']]} | {U.lg(c['chromosome'])} {U.mb(c['start'], c['end'])} | {self.cl[x]['n_copies']} | {self.cl[x]['counterpart_state']} |")
            r = crow[kid]
            md += ["", "T = M + U + D + R (counted copies): " + ("; ".join(f"{h}: T {r[h + '_T']} = M {r[h + '_M']} + U {r[h + '_U']} + D {r[h + '_D']} + R {r[h + '_R']}" for h in ("Gar", "Mac")) if r["T_equals_M_U_D_R"] != "not assessed" else "not assessed: no hogweave run for this class") + ".",
                   "", "Locus map: " + (", ".join(got) if got else "locus map not rendered for this component (see tables/outputs_not_produced.tsv)") + ".", "", "DRAFT, not placed."]
            U.write_text(os.path.join(kd, "component_card.md"), "\n".join(md) + "\n")
            if not got:
                M.not_produced.append(dict(output=self.rel(kd) + "/locus_map", unit=kid, missing_input="locus-map page (fc10 renderer) that shows a cluster of this component"))
            for x in k["clusters"]:
                cd = self.cl_dir(x); os.makedirs(cd, exist_ok=True)
                ids = M.members.get(x, [])
                U.write_tsv(os.path.join(cd, "cluster_card.tsv"), [dict(field=c, value=U.clean(clrow[x].get(c, ""))) for c in kcols], ["field", "value"], self.header + ["the row of tables/clusters.tsv of this cluster, one field per line; its copies are in copies.tsv beside this file"])
                rows = [dict(M.copies[i], order_in_cluster=n + 1, family_labels="; ".join(M.copies[i]["family_labels"]) or "no catalogue label", cluster_id=M.copies[i]["cluster_id"] or NOTCL,
                             all_cluster_ids="; ".join(M.copies[i]["all_clusters"]) or NOTCL, component_id=M.copies[i]["component_id"] or NOTCL) for n, i in enumerate(ids)]
                U.write_tsv(os.path.join(cd, "copies.tsv"), rows, ["order_in_cluster"] + pcols, self.header + [f"copies of cluster {x} in genomic order (subset of tables/copies.tsv)"])
                tips = [t for i in ids for t in self.tips_of.get(i, [])]
                tcols = ["copy_id", "pdf_page", "part", "subset_tree", "row_on_page", "drawn_as", "leaf_label", "tree_group", "group_kind", "assignment_state", "group_branch_SH_aLRT", "group_branch_UFBoot", "group_branch_meets_80_95", "run"]
                note = [f"rows of the tree tip table for the copies of cluster {x} (page = page of the family tree PDF in families/<family unit>/trees)"]
                if not tips:
                    note.append("NO ROW: " + (self.cl[x]["tree_pages"] if self.cl[x]["unit"] else NO_TG_CLASS))
                U.write_tsv(os.path.join(cd, "tree_tips.tsv"), tips, tcols, self.header + note)
                if self.cards:
                    png = os.path.join(cd, "cluster_card.png")
                    if redo or not os.path.exists(png) or pdf is not None:
                        cardfig.draw_card(self.card(x), png, pdf)
                    self.fig("cluster", x, fid, "cluster card", png, "L93 hogweave_export", "drawn by the exporter")
        if pdf is not None:
            pdf.close()

    def card(self, cid):
        """the data of one cluster card (also used by the checks)"""
        M = self.M; c = M.clusters[cid]; d = self.cl[cid]; ids = M.members.get(cid, []); fid = c["family_id"]
        from . import cardfig
        k = M.components[c["component_id"]]
        cnt = defaultdict(int); kind = {}
        for x in k["clusters"]:
            for i in M.members.get(x, []):
                g, kc = M.group_key(i); cnt[g] += 1; kind[g] = kc
        order = sorted(cnt, key=lambda g: (-cnt[g], g))
        col = cardfig.assign_colours(order)
        here = defaultdict(int)
        cps = []
        for i in ids:
            p = M.copies[i]; g, kc = M.group_key(i); here[g] += 1
            cps.append(dict(start=M.mc(cid, i)[0], end=M.mc(cid, i)[1], strand=p["strand"], key=g, kind=kc, counted=p["counted"] == "yes", model=p["has_gene_model"] == "yes"))
        unit = d["unit"]
        kw = {"hog": "tree group", "residual": "residual group", "singleton": "single copy at this level", "og": "orthogroup, no tree group" if unit else "orthogroup"}
        krows = [(col[g][0], col[g][1], kind[g], f"{g} · {kw.get(kind[g], kind[g])}" if g != "no orthogroup" else ("no tree group, no orthogroup" if unit else "no orthogroup"), here[g]) for g in sorted(here, key=lambda g: col[g][0])]
        if len(krows) > 16:
            rest = krows[15:]; krows = krows[:15] + [(0, cardfig.GREY, "og", f"{len(rest)} more groups: copies.tsv", sum(r[4] for r in rest))]
        unit = d["unit"]
        nog = sum(1 for p in cps if p["kind"] == "og")
        layer = ("Copies in genomic order (not to scale); colour and number = tree group, or orthogroup for copies without a tree group" if unit and nog and nog < len(cps) else
                 "Copies in genomic order (not to scale); colour and number = tree group" if unit and not nog else
                 "Copies in genomic order (not to scale); colour and number = orthogroup")
        pl = lambda n_, w: f"{n_} {w}" if n_ == 1 else f"{n_} {'copies' if w == 'copy' else w + 's'}"
        text = [f"Coordinates: {c['chromosome']}:{c['start']:,}-{c['end']:,} ({U.HAPNAME[c['haplotype']]}). Copies: {d['n_copies']} listed, {d['n_copies_counted']} counted, {d['n_copies_annotated']} with an annotated gene model.",
                (f"Groups: {pl(d['n_tree_groups'], 'tree group')}, of them {d['n_residual_groups']} residual (may hold more than one ancestral gene) with {pl(d['n_copies_in_residual_groups'], 'copy')}; {pl(d['n_copies_without_tree_group'], 'copy')} without a tree group; {d['n_orthogroups']} orthogroup{'s' if d['n_orthogroups'] != 1 else ''}."
                 if unit else f"Groups: {d['n_orthogroups']} orthogroup{'s' if d['n_orthogroups'] != 1 else ''}; {NO_TG_CLASS}."),
                f"Component {c['component_id']} ({k['state']}). Counterpart: {d['counterpart_state']}.",
                f"Organisation: {d['organisation']}." + ("" if d["LG15_mask"] == "no" else f" LG15: {d['LG15_mask']}."),
                f"Tree pages with its copies: {d['tree_pages']}. Locus map: {d['locus_map_pages']}." + ("" if c["counted_once"] == "yes" else f" Not counted: {c['counted_once_why']}."),
                (f"SD pairs ({d.get('sd_state', 'provisional')}): {d.get('sd_pairs_with_an_end_in_cluster')} with an end in the cluster = {d.get('sd_pairs_one_end_in_cluster')} with one end + {d.get('sd_pairs_both_ends_overlap_span')} with both ends overlapping the span; "
                 f"of these {d.get('sd_pairs_contained_in_span')} contained in the span ({d.get('sd_pairs_contained_in_span_separate_ends')} with separate ends) and {d.get('sd_pairs_both_ends_hold_a_member_copy')} with a member copy at each end (separate ends). SD class (proposal): {d.get('sd_organisation_class_PROPOSAL')}. Source: {d.get('sd_source')}."
                 if str(d.get("sd_pairs_with_an_end_in_cluster", "not")).isdigit() else f"SD pairs: {d.get('sd_pairs_contained_in_span')} contained in the span; other counts not assessed. Source: {d.get('sd_source')}." if str(d.get("sd_pairs_contained_in_span", "not")).isdigit() else "SD pairs: not assessed (no SD intervals given).")]
        colours_note = "Colours are shared by the clusters of one component; the 9th and later groups are grey and keep their number."
        text.append(colours_note)
        masks = [(a, b) for ch, a, b, _ in M.masks if ch == c["chromosome"] and a <= c["end"] and b >= c["start"]]
        fam = M.families[fid]["family_name"]
        return dict(title=f"{cid} · {fam}" + (f" ({fid})" if fid not in fam else ""), subtitle=[f"{U.HAPNAME[c['haplotype']]}, {U.lg(c['chromosome'])} {U.mb(c['start'], c['end'])} · {d['n_copies']} cop{'y' if d['n_copies'] == 1 else 'ies'} · counterpart: {', '.join(c['partner_clusters']) or (', '.join(c['counterpart_on_locus_map']) + ' (locus map; not joined)' if c['counterpart_on_locus_map'] else CP_WORDS[c['counterpart_class']])}"],
                    copies=cps, colours=col, key_rows=krows, layer_note=layer, bar_title="Composition of the cluster (its row of the cluster x group matrix; number = copies)", text=text,
                    footer=f"{M.run_id} · {M.kind} · {VERSION}", span=(U.lg(c["chromosome"]), c["start"], c["end"]), masks=masks, org=self.org_card(cid) if hasattr(self, "org_card") else None,
                    sd=getattr(self, "sd_cards", {}).get(cid), stamp="" if M.kind == "run of record" else "CHECK RUN, not of record")

    def _family_card(self, fid, F, fd):
        M = self.M; s = F.get("state_row") or {}
        cl = [M.clusters[x] for x in F["clusters"]]
        isunit = fid in M.unit_tables
        L = [f"# {F['family_name']} ({fid})", ""] + ([] if M.kind == "run of record" else ["**CHECK RUN, not of record.** Nothing on this card is a result of record.", ""]) + [f"Run {M.run_id} ({M.kind}). Kind of family entry: {F['family_kind']}.", "",
             "## What exists for this family", "",
             f"- Clusters: {sum(c['haplotype'] == 'Gar' for c in cl)} on the C. gariepinus haplotype, {sum(c['haplotype'] == 'Mac' for c in cl)} on the C. macrocephalus haplotype ({sum(c['counted_once'] == 'yes' for c in cl)} counted once); components: {sum(k['family_id'] == fid for k in M.components.values())}.",
             ]
        if isunit:
            T = M.unit_tables[fid]
            ng = [g for g in M.groups.values() if g["family_id"] == fid]
            L += [f"- Tree groups: {len(ng)} at the ancestor of the two haplotypes ({sum(len(g['copies']) for g in ng)} copies), of them {sum(g['kind_code'] == 'residual' for g in ng)} residual groups (may hold more than one ancestral gene; {sum(len(g['copies']) for g in ng if g['kind_code'] == 'residual')} copies). Subset trees: {len(T['trees'])} (trees/TREES_MANIFEST.tsv).",
                  "- Tree figures: " + ("trees/ (PDF, pages, tip table)" if os.path.exists(F["unit"].get("tree_pdf", "")) else "no tree figure given for this run") + ".",
                  "- Matrices (cluster x tree group, cluster x orthogroup) and the network of clusters: matrices/ and network/ " + ("" if os.path.isdir(F["unit"].get("figure_dir", "")) else "(no figure given for this run; the tables are in tables/)") + ".",
                  "- T = M + U + D + R per component: tables/components.tsv." if T["lm"] else "- T = M + U + D + R: not assessed, no hogweave tables for this run."]
        elif F["unit_of_record"] != "none":
            L += [f"- Tree groups: this label is part of the family unit {F['unit_of_record']}; its copies carry the tree groups of that unit (trees, matrices and network figures are in the folder of {F['unit_of_record']}).",
                  "- The clusters here are the clusters of the LABEL in the cluster table of the catalogue labels; the unit has its own cluster calls (with recovered copies)."]
        else:
            L += [f"- Tree groups: {NO_TG_CLASS}. The layer shown is the orthogroup layer.", "- T = M + U + D + R: not assessed, no hogweave run for this class."]
        if s:
            L += [f"- Inventory of lane L88: architecture entry: {s.get('iv_architecture_entry', '')}; population layer: {s.get('v_population_layer', '')}; in the text: {s.get('vi_in_text', '')}; missing: {s.get('missing', '')}."]
        L += ["", "## Components and clusters", "", "| component | clusters | state |", "|---|---|---|"]
        for kid, k in M.components.items():
            if k["family_id"] == fid:
                L.append(f"| {kid} | {', '.join(k['clusters'])} | {k['state']} |")
        if not cl:
            L.append("| none | no cluster of three or more members within 500 kb | not applicable |")
        L += ["", "Figures: one cluster card per cluster (clusters/<id>/cluster_card.png; all cards in cluster_cards_%s.pdf); locus maps in the component folders where a page exists." % fid, "", "DRAFT, not placed."]
        U.write_text(os.path.join(fd, "family_card.md"), "\n".join(L) + "\n")

    # ------------------------------------------------------------------ closing tables
    def close(self, run_info):
        M = self.M
        self.families_table()
        self.table("figures_index.tsv", self.figs)
        np_rows = [dict(output=r["output"], unit="whole run", missing_input=r["missing_input"], note=r["note"]) for r in run_info.get("outputs_plan", []) if r["produced"] == "no"]
        np_rows += [dict(output=r["output"], unit=r["unit"], missing_input=r["missing_input"], note="none") for r in M.not_produced]
        U.write_tsv(os.path.join(self.out, "tables", "outputs_not_produced.tsv"), np_rows, ["output", "unit", "missing_input", "note"],
                    self.header + ["rule OUTPUTS FOLLOW INPUTS: one row per output that could not be made, with the missing input; an output absent from the tree and absent from this table is an error of the exporter"])
        U.write_json(os.path.join(self.out, "run_info.json"), run_info)

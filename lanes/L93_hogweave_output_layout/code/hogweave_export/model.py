"""Build the in-memory model of one run from the tables that exist: copies, clusters, components, tree groups, edges, families.
Nothing is recomputed: every value is read from a table of the run; a layer that does not exist becomes a state in words."""
import os, re, glob, json
from collections import defaultdict, OrderedDict
from . import util as U

RESIDUAL = "residual group (may hold more than one ancestral gene)"
KIND = {"hog": "tree group", "residual": RESIDUAL, "singleton": "single copy at this level"}
NO_TG_CLASS = "no tree group of record for this class"
ASSIGN = {
    "assigned_root_stable_group": "in a tree group",
    "in_residual_group": "in a " + RESIDUAL,
    "analysis_not_completed": "no tree: tree input without a delivered tree",
    "unresolved_after_analysis": "no tree group: unresolved after analysis",
    "not_in_tree": "no tree group: not a tree input",
}
MUDR = {"M": "M: in a cluster with a matched cluster on the other haplotype", "U": "U: in a cluster without a matched cluster", "D": "D: dispersed (not in a cluster)",
        "R": "R: relocated or in a cluster whose only relation goes to a locus below the minimum"}


CP_WORDS = {"counterpart_cluster": "counterpart cluster on the other haplotype", "counterpart_region_placed_no_cluster_of_the_family": "counterpart region placed, no cluster of the family there",
            "counterpart_not_placed": "counterpart not placed"}


def _one(pattern):
    fs = sorted(glob.glob(pattern))
    return fs[-1] if fs else ""


class Model:
    def __init__(self, P, run_id, run, log=print):
        self.P, self.run_id, self.run, self.log = P, run_id, run, log
        self.kind = run.get("kind", "check run, not of record")
        self.copies = OrderedDict()          # copy_id -> dict
        self.clusters = OrderedDict()        # cluster_id (short) -> dict
        self.members = defaultdict(list)     # cluster_id -> [copy_id] in genomic order
        self.copy_clusters = defaultdict(list)
        self.components = OrderedDict()
        self.groups = OrderedDict()          # tree group id -> dict
        self.edges = []
        self.families = OrderedDict()
        self.sources = []                    # (role, path)
        self.unit_tables = {}                # unit id -> dict of raw tables
        self.not_produced = []               # dict(output, unit, missing_input)
        self.masks = self._masks()
        self.flags = {}; self.cat_id = {}
        self.member_coords = {}             # (cluster_id, copy_id) -> (start, end) of the member in the source of THAT cluster call (label clusters: gene record of the catalogue membership table)
        self.page_rows = []                  # locus-map pages: dict(family, page_id, clusters[], png, pdf, values, layer, lead)
        for u in run.get("units", []):
            self._unit(u)
        if run.get("catalogue"):
            self._catalogue(run["catalogue"])
        self._finish()

    # ------------------------------------------------------------------ helpers
    def src(self, role, path):
        if path and os.path.exists(path):
            self.sources.append((role, path))
        return path

    def _masks(self):
        f = self.P.get("genomes", {}).get("masks_bed", "")
        out = []
        if f and os.path.exists(f):
            for l in U.lines(f):
                p = l.rstrip("\n").split("\t")
                if len(p) >= 3 and not l.startswith("#"):
                    out.append((p[0], int(p[1]) + 1, int(p[2]), p[3] if len(p) > 3 else "masked"))
        return out

    def mask_state(self, chrom, start, end):
        for ch, a, b, name in self.masks:
            if ch == chrom and int(start) <= b and int(end) >= a:
                return "inside an interval masked in the assembly (outside every count): %s:%d-%d" % (ch, a, b)
        return "no"

    def mc(self, cid, k):
        """(start, end) of copy k as a member of cluster cid: the coordinates of the cluster's own source (always inside the cluster interval); the copy record of copies.tsv can be longer when a family unit holds a merged record of the same gene"""
        return self.member_coords.get((cid, k), (self.copies[k]["start"], self.copies[k]["end"]))

    def fam(self, fid, name, kind, unit=""):
        if fid not in self.families:
            self.families[fid] = dict(family_id=fid, family_name=name, family_kind=kind, unit_of_record=unit or "none", folder=fid + ("_" + U.slug(name) if U.slug(name) and U.slug(name) != fid else ""),
                                      clusters=[], state_row={})
        return self.families[fid]

    # ------------------------------------------------------------------ a family unit with tree groups (gfcgraph B4 + hogweave)
    def _unit(self, u):
        uid = u["id"]; rec = self.kind == "run of record"
        F = self.fam(uid, u.get("name", uid), "family unit with tree groups (" + self.kind + ")", uid)
        F["labels"] = u.get("labels", []); F["unit"] = u
        b4 = u.get("b4_dir", "")
        e2e = U.read_tsv(self.src("B4_end_to_end " + uid, os.path.join(b4, f"B4_end_to_end_{uid}.tsv"))) if os.path.exists(os.path.join(b4, f"B4_end_to_end_{uid}.tsv")) else []
        b4c = {r["copy_id"]: r for r in U.read_tsv(self.src("B4_copies " + uid, os.path.join(b4, f"B4_copies_{uid}.tsv")))} if os.path.exists(os.path.join(b4, f"B4_copies_{uid}.tsv")) else {}
        trees = U.read_tsv(os.path.join(b4, f"B4_trees_{uid}.tsv")) if os.path.exists(os.path.join(b4, f"B4_trees_{uid}.tsv")) else []
        scopes = U.read_tsv(os.path.join(b4, f"B4_residual_scopes_{uid}.tsv")) if os.path.exists(os.path.join(b4, f"B4_residual_scopes_{uid}.tsv")) else []
        hw = u.get("hogweave_dir", ""); view = self.run.get("rules", {}).get("view", "inclusive_gap500kb_min3")

        def hwt(stem):
            f = _one(os.path.join(hw, f"{stem}_{uid}_*.tsv")) if hw else ""
            return [r for r in U.read_tsv(self.src(f"hogweave {stem} {uid}", f)) if r.get("view", view) == view] if f else []
        lm = {r["copy_id"]: r for r in hwt("locus_membership")}
        nodes = [r for r in hwt("cluster_network_nodes")]
        edges = hwt("cluster_network_edges")
        sdec = hwt("spatial_decomposition")
        tips = U.read_tsv(self.src("tree tip table " + uid, u["tree_tips"])) if os.path.exists(u.get("tree_tips", "")) else []
        tindex = U.read_tsv(self.src("tree page index " + uid, u["tree_index"])) if os.path.exists(u.get("tree_index", "")) else []
        self.unit_tables[uid] = dict(e2e=e2e, b4c=b4c, trees=trees, scopes=scopes, lm=lm, nodes=nodes, sdec=sdec, tips=tips, tindex=tindex, hw_edges=edges)
        if not hw or not lm:
            self.not_produced.append(dict(output="clusters, components, cluster_edges, T = M + U + D + R, cluster cards", unit=uid, missing_input="hogweave tables (locus_membership) of this run"))
        tipsup = {}
        for t in tips:
            if t.get("copy_id"):
                tipsup[t["copy_id"]] = t
        # ---- clusters
        short = {}
        if os.path.exists(u.get("short_ids", "")):
            for r in U.read_tsv(self.src("cluster short ids " + uid, u["short_ids"])):
                short[r["node"]] = r["short"]
        cl_nodes = [n for n in nodes if n["node_kind"] == "cluster_locus"]
        cl_nodes.sort(key=lambda n: (n["hap"], U.natkey(n["chrom"]), int(n["start"])))
        cnt = defaultdict(int)
        node2cid = {}
        for n in cl_nodes:
            cnt[n["hap"]] += 1
            cid = short.get(n["node"]) or f"{uid}-{n['hap'][0]}{cnt[n['hap']]:02d}"
            node2cid[n["node"]] = cid
            self.clusters[cid] = dict(cluster_id=cid, source_cluster_id=n["node"], cluster_set="clusters of the family unit (hogweave view %s)" % view, family_id=uid, family_name=F["family_name"], haplotype=n["hap"],
                                      chromosome=n["chrom"], start=int(n["start"]), end=int(n["end"]), counted_once="yes", counted_once_why="cluster locus of the unit view",
                                      hw_component=n.get("component_id", ""), hw_state=n.get("r5_state", ""), catalogue_cluster_ids_overlapping=n.get("W32_cluster_ids", "").replace(";", "; ") or "none listed",
                                      n_residual_groups_hw=n.get("n_residual_groups_HOG", ""))
            F["clusters"].append(cid)
        self.unit_tables[uid]["node2cid"] = node2cid
        # ---- copies
        for r in e2e:
            cid = r["copy_id"]
            m = lm.get(cid); bc = b4c.get(cid, {})
            gk = r.get("group_kind", "")
            st = r.get("assignment_state", "")
            words = ASSIGN.get(st, st.replace("_", " ") or "state not recorded")
            if st == "not_in_tree":
                words += " (" + (r.get("reason_code", "").replace("_", " ").replace(";", "; ") or "reason not recorded") + ")"
            if st == "unresolved_after_analysis":
                words += " (" + (r.get("assignment_cause", "").replace("_", " ") or "cause not recorded") + ")"
            grp = r.get("group", "") if r.get("group_state", "") == "assigned" else ""
            excl = r.get("excluded_interval", "") == "True"
            ms = r.get("membership_state", "")
            _ms = self.mask_state(r["chrom"], r["start"], r["end"])
            if excl and _ms == "no":
                _ms = "inside an interval masked in the assembly (outside every count)"
            if m is not None:
                counted, why = "yes", "membership " + ms + "; in the view " + view
            elif excl:
                counted, why = "no", "inside an interval masked in the assembly"
            elif ms == "rejected":
                counted, why = "no", "membership rejected (" + (r.get("membership_reason", "")[:120] or "reason not recorded") + ")"
            elif not lm:
                counted, why = "not assessed", "no hogweave view for this run"
            else:
                counted, why = "no", "not in the view " + view + " (membership " + (ms or "not recorded") + ")"
            c = dict(copy_id=cid, gene_id=r.get("gene_id", "") or "no gene model (" + r.get("copy_class", "candidate") + ")", has_gene_model="yes" if r.get("gene_id", "") else "no",
                     haplotype=r["hap"], chromosome=r["chrom"], start=int(r["start"]), end=int(r["end"]), strand=r.get("strand", ".") or ".",
                     description=r.get("description", "") or "none", family_unit=uid, family_labels=[], orthogroup=r.get("original_orthogroup", "") or "no orthogroup",
                     orthogroup_revised=r.get("revised_group", "") or "no revised group",
                     tree_group=grp or ("none: " + words), tree_group_id=grp, subset_tree=r.get("subset_id", "") or "not in a subset tree",
                     group_kind=KIND.get(gk, "") if grp else "none: " + words, group_kind_code=gk if grp else "",
                     counted=counted, counted_why=why, annotated="yes" if r.get("copy_class", "") == "annotated protein-coding" else "no (" + (r.get("copy_class", "") or "class not recorded") + ")",
                     copy_class=r.get("copy_class", "") or "not recorded", membership_state=ms or "not recorded",
                     discovery_route=r.get("discovery_source", "").replace(";", " + ") or "not recorded", assignment_state=words,
                     position_class=MUDR.get(m["MUDR"], m["MUDR"]) if m else "not assessed: copy outside the counted view", mudr=m["MUDR"] if m else "",
                     mask_state=_ms,
                     support_SH_aLRT=tipsup.get(cid, {}).get("group_branch_SH_aLRT", ""), support_UFBoot=tipsup.get(cid, {}).get("group_branch_UFBoot", ""),
                     source_table="B4_end_to_end_" + uid)
            if cid in self.copies:          # a copy carried by two units: keep the first, say so
                self.copies[cid].setdefault("also_in_units", []).append(uid)
                continue
            self.copies[cid] = c
            if m is not None and m.get("R4_locus_kind") == "cluster" and m["R4_locus"] in node2cid:
                k = node2cid[m["R4_locus"]]
                self.members[k].append(cid); self.copy_clusters[cid].append(k)
            if grp:
                g = self.groups.setdefault(grp, dict(tree_group=grp, family_id=uid, subset_tree=r.get("subset_id", ""), kind=KIND.get(gk, gk), kind_code=gk, copies=[], flags=r.get("group_flags", "") or "none",
                                                     stability=r.get("group_stability", "") or "not recorded", group_N0=r.get("group_N0", "") or "none stored", level=r.get("group_level", "")))
                g["copies"].append(cid)
        # ---- edges of the unit network
        for e in edges:
            a, b = node2cid.get(e["node_a"]), node2cid.get(e["node_b"])
            cls = {"positional": "position", "composition_OG": "shared orthogroup", "composition_HOG": "shared tree group", "uncertain_dispersed": "position, uncertain (a dispersed locus)"}.get(e["edge_type"], e["edge_type"])
            self.edges.append(dict(family_id=uid, cluster_a=a or "not a cluster: " + e["node_a"].split("|")[-1], cluster_b=b or "not a cluster: " + e["node_b"].split("|")[-1], edge_class=cls,
                                   edge_detail=e.get("edge_class", "") or e.get("state", "") or "none", evidence_type=e.get("evidence_type", "") or "none", support=e.get("support", "") or "none",
                                   orientation=e.get("orientation", "") or "not recorded", n_shared=e.get("n_shared", "") or "not applicable", shared_groups=e.get("shared_groups", "").replace(";", "; ") or "not applicable",
                                   source=e.get("source", "") or "hogweave cluster_network_edges", both_ends_clusters="yes" if a and b else "no"))
        # ---- locus-map pages
        if os.path.exists(u.get("locus_index", "")):
            for r in U.read_tsv(self.src("locus-map index " + uid, u["locus_index"])):
                self.page_rows.append(dict(family=uid, page_id=r["page_id"], clusters=[x.strip() for x in r.get("clusters_on_page", "").split(";") if x.strip()], lead=r.get("lead_cluster", ""),
                                           png=r.get("png", ""), pdf=r.get("pdf", ""), values=r.get("values_shown", ""), layer=r.get("layer", "tree groups + orthogroup strip"), flags=r.get("flags", ""), source="L90 locus maps", windows={h: r.get(h + "_window", "") for h in ("Gar", "Mac")}))

    # ------------------------------------------------------------------ the catalogue-label cluster table (orthogroup layer)
    def _catalogue(self, c):
        ct = U.read_tsv(self.src("cluster table of record", c["cluster_table"]))
        qc = {r["cluster_id"]: r for r in U.read_tsv(self.src("cluster QC (gfcarch)", c["cluster_qc"]))} if os.path.exists(c.get("cluster_qc", "")) else {}
        fl = {r["cluster_id"]: r for r in U.read_tsv(self.src("cluster pattern flags (gfcarch)", c["cluster_flags"]))} if os.path.exists(c.get("cluster_flags", "")) else {}
        self.flags = fl
        mem = U.read_tsv(self.src("catalogue membership (W33)", c["membership"]))
        state = {r["family_id"]: r for r in U.read_tsv(self.src("families state (L88 inventory)", c["families_state"]))} if os.path.exists(c.get("families_state", "")) else {}
        unit_of = {}
        for fid, F in self.families.items():
            for lab in F.get("labels", []):
                unit_of[lab] = fid
        # genes
        gene = {}
        for r in mem:
            k = r["hap"] + ":" + r["gid"]
            g = gene.setdefault(k, dict(r, labels=[], ogs=[]))
            if r["gfc_id"] not in g["labels"]:
                g["labels"].append(r["gfc_id"])
            for og in re.split(r"[;,| ]+", r.get("og", "")):
                if og and og not in g["ogs"]:
                    g["ogs"].append(og)
            self.fam(r["gfc_id"], r["fam"], "catalogue label" + (" (part of the family unit %s)" % unit_of[r["gfc_id"]] if r["gfc_id"] in unit_of else ""), unit_of.get(r["gfc_id"], ""))
        for k, g in gene.items():
            if k in self.copies:
                self.copies[k]["family_labels"] = list(g["labels"])
                continue
            unit_lab = [unit_of[l] for l in g["labels"] if l in unit_of]
            ms = self.mask_state(g["chrom"], g["start"], g["end"])
            self.copies[k] = dict(copy_id=k, gene_id=g["gid"], has_gene_model="yes", haplotype=g["hap"], chromosome=g["chrom"], start=int(g["start"]), end=int(g["end"]), strand=g.get("strand", ".") or ".",
                                  description="see copy_annotation.tsv", family_unit="none" if not unit_lab else "label of unit %s, copy not in the unit's candidate table" % unit_lab[0], family_labels=list(g["labels"]),
                                  orthogroup=g["ogs"][0] if g["ogs"] else "no orthogroup", orthogroup_revised="not assessed", tree_group="none: " + NO_TG_CLASS, tree_group_id="",
                                  subset_tree="not in a subset tree", group_kind="none: " + NO_TG_CLASS, group_kind_code="",
                                  counted="yes" if ms == "no" else "no", counted_why="member gene of the catalogue label (name + orthogroup rule)" if ms == "no" else "inside an interval masked in the assembly",
                                  annotated="yes", copy_class="annotated protein-coding", membership_state="member gene of the label", discovery_route="annotation name + orthogroup rule (catalogue)",
                                  assignment_state=NO_TG_CLASS, position_class="not assessed: no hogweave run for this class", mudr="", mask_state=ms, support_SH_aLRT="", support_UFBoot="",
                                  source_table="catalogue membership")
        # clusters
        ct.sort(key=lambda r: (r["gfc_id"], r["hap"], U.natkey(r["chrom"]), int(r["start"])))
        cnt = defaultdict(int); self.cat_id = {}
        for r in ct:
            lab = r["gfc_id"]; cnt[(lab, r["hap"])] += 1
            cid = f"{lab}-{r['hap'][0]}{cnt[(lab, r['hap'])]:02d}"
            self.cat_id[r["cluster_id"]] = cid
        for r in ct:
            lab = r["gfc_id"]; cid = self.cat_id[r["cluster_id"]]; q = qc.get(r["cluster_id"], {})
            rep = q.get("physical_locus_representative", r["cluster_id"])
            once = (r["cluster_id"] in fl and fl[r["cluster_id"]].get("counted_once") == "True") if fl else (rep == r["cluster_id"])
            if once:
                why = "one physical locus, counted under this label"
            elif rep != r["cluster_id"]:
                why = "second family label of a physical locus counted once as %s (%s)" % (self.cat_id.get(rep, rep), rep)
            else:
                why = "not in the table of clusters counted once (reason not recorded in the source)"
            F = self.fam(lab, r["family"], "catalogue label" + (" (part of the family unit %s)" % unit_of[lab] if lab in unit_of else ""), unit_of.get(lab, ""))
            self.clusters[cid] = dict(cluster_id=cid, source_cluster_id=r["cluster_id"], cluster_set="cluster table of the catalogue labels (500-kb rule, 3 or more members of one label)", family_id=lab, family_name=r["family"],
                                      haplotype=r["hap"], chromosome=r["chrom"], start=int(r["start"]), end=int(r["end"]), counted_once="yes" if once else "no", counted_once_why=why,
                                      hw_component="", hw_state="", catalogue_cluster_ids_overlapping="is a catalogue cluster", n_residual_groups_hw="")
            F["clusters"].append(cid)
            ids = [r["hap"] + ":" + g for g in r["gids"].split(";") if g]
            ids.sort(key=lambda k: (int(gene[k]["start"]), int(gene[k]["end"])) if k in gene else (0, 0))
            for k in ids:
                if k not in self.copies:
                    continue
                self.members[cid].append(k); self.copy_clusters[k].append(cid)
                self.member_coords[(cid, k)] = (int(gene[k]["start"]), int(gene[k]["end"])) if k in gene else (self.copies[k]["start"], self.copies[k]["end"])
        for fid, F in self.families.items():
            F["state_row"] = state.get(fid, {})
        # pairs -> edges
        if os.path.exists(c.get("cluster_pairs", "")):
            for r in U.read_tsv(self.src("cluster pairs carried from W32", c["cluster_pairs"])):
                a, b = self.cat_id.get(r["cluster_a"]), self.cat_id.get(r["cluster_b"])
                if not a or not b:
                    continue
                self.edges.append(dict(family_id=self.clusters[a]["family_id"], cluster_a=a, cluster_b=b, edge_class="position", edge_detail=r.get("klass", "") or "class not recorded",
                                       evidence_type="cluster pair of the W32 pair table carried to these clusters by member overlap", support="independent anchors: " + (U.yn(r.get("support", "")) or "not recorded"),
                                       orientation="not recorded", n_shared="not applicable", shared_groups="not applicable", source=r.get("source_pair", "") or "W32 pair table", both_ends_clusters="yes"))
        # locus-map pages of the orthogroup layer
        if os.path.exists(c.get("locus_index", "")):
            for r in U.read_tsv(self.src("locus-map index (orthogroup layer)", c["locus_index"])):
                cl = []
                for x in r.get("catalogue_cluster_ids", "").split(";"):
                    if "=" in x:
                        cl.append(self.cat_id.get(x.split("=")[1].strip(), x.split("=")[1].strip()))
                self.page_rows.append(dict(family=r["label"], page_id=r["page_id"], clusters=cl, lead=(cl[0] if cl else ""), png=r.get("png", ""), pdf=r.get("pdf", ""), values=r.get("values_shown", ""),
                                           layer="orthogroup layer only", flags=r.get("flags", ""), source="L90 locus maps (orthogroup layer)", windows={h: r.get(h + "_window", "") for h in ("Gar", "Mac")}))

    # ------------------------------------------------------------------ components, primary cluster, counts
    def _finish(self):
        for cid, ids in self.members.items():
            ids.sort(key=lambda k: self.mc(cid, k) + (k,))
        # components: union-find over position edges between two clusters of one family
        parent = {c: c for c in self.clusters}

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]; x = parent[x]
            return x
        for cid, c in self.clusters.items():          # hogweave components first (as stored)
            pass
        byhw = defaultdict(list)
        for cid, c in self.clusters.items():
            if c["hw_component"]:
                byhw[c["hw_component"]].append(cid)
        for ids in byhw.values():
            for x in ids[1:]:
                parent[find(x)] = find(ids[0])
        for e in self.edges:
            if e["edge_class"] == "position" and e["both_ends_clusters"] == "yes" and e["cluster_a"] in parent and e["cluster_b"] in parent:
                a, b = self.clusters[e["cluster_a"]], self.clusters[e["cluster_b"]]
                if a["family_id"] == b["family_id"] and not a["hw_component"] and not b["hw_component"]:
                    parent[find(e["cluster_a"])] = find(e["cluster_b"])
        comp = defaultdict(list)
        for cid in self.clusters:
            comp[find(cid)].append(cid)
        byfam = defaultdict(list)
        for root, ids in comp.items():
            ids.sort(key=U.natkey)
            byfam[self.clusters[ids[0]]["family_id"]].append(ids)
        for fid, lst in byfam.items():
            lst.sort(key=lambda ids: U.natkey(ids[0]))
            for i, ids in enumerate(lst):
                kid = f"{fid}-K{i + 1:02d}"
                haps = sorted({self.clusters[x]["haplotype"] for x in ids})
                hw = self.clusters[ids[0]]["hw_component"]
                st = "matched: clusters on both haplotypes" if len(haps) == 2 else "to be set"          # a component of one haplotype takes the counterpart state of its clusters (below)
                self.components[kid] = dict(component_id=kid, family_id=fid, clusters=ids, haplotypes=haps, state=st, source_component_id=hw or "none (built from the position pairs of the cluster table)")
                for x in ids:
                    self.clusters[x]["component_id"] = kid
        # partner clusters
        for cid, c in self.clusters.items():
            k = self.components[c["component_id"]]
            c["partner_clusters"] = [x for x in k["clusters"] if x != cid and self.clusters[x]["haplotype"] != c["haplotype"]]
        for cid, c in self.clusters.items():
            c["counterpart_class"], c["counterpart_detail"], c["counterpart_on_locus_map"] = self._counterpart(cid, c)
        for k in self.components.values():
            if k["state"] == "to be set":
                cl = [self.clusters[x]["counterpart_class"] for x in k["clusters"]]
                w = "; ".join(dict.fromkeys(CP_WORDS[x] for x in CP_WORDS if x in cl))
                k["state"] = ("one cluster" if len(k["clusters"]) == 1 else "clusters of one haplotype joined by position") + "; " + w + (": not joined into one component (no pair of the cluster pair table)" if cl.count("counterpart_cluster") else "")
        # primary cluster of a copy
        for k, c in self.copies.items():
            cl = self.copy_clusters.get(k, [])
            c["all_clusters"] = sorted(set(cl), key=U.natkey)
            prim = [x for x in cl if self.clusters[x]["family_id"] == c["family_unit"]] or sorted([x for x in cl if self.clusters[x]["counted_once"] == "yes"], key=U.natkey) or sorted(cl, key=U.natkey)
            c["cluster_id"] = prim[0] if prim else ""
            c["component_id"] = self.clusters[prim[0]]["component_id"] if prim else ""
        self.log(f"model {self.run_id}: {len(self.families)} families, {len(self.components)} components, {len(self.clusters)} clusters, {len(self.copies)} copies, {len(self.groups)} tree groups, {len(self.edges)} edges, {len(self.page_rows)} locus-map pages")

    def _counterpart(self, cid, c):
        """(class, detail in words, counterpart clusters on the locus map) of one cluster, from the tables only. Three classes:
        counterpart_cluster = a cluster of the family on the other haplotype: same component (cluster pair table / hogweave), or shown in the placed region of the locus-map page of this locus;
        counterpart_region_placed_no_cluster_of_the_family = the locus-map index places a region on the other haplotype and no cluster of the family lies in it (not evidence of absence);
        counterpart_not_placed = no region placed (no page, or the index says 'counterpart not placed')."""
        if c["partner_clusters"]:
            return "counterpart_cluster", "matched to " + ", ".join(c["partner_clusters"]), []
        hw = f" (state of the hogweave view: {c['hw_state']})" if c["hw_state"] else ""
        pages = [p for p in self.page_rows if p["lead"] == cid] or [p for p in self.page_rows if cid in p["clusters"]]
        if not pages:
            return "counterpart_not_placed", "counterpart not placed (no matched cluster in the pair table; locus map not rendered)" + hw, []
        lead = pages[0]["lead"] == cid
        fl = " | ".join(p["flags"] for p in pages)
        npl = [x for x in fl.split(" | ") if x.startswith("counterpart not placed")]
        if lead and npl:
            return "counterpart_not_placed", npl[0] + hw, []
        oh = "Mac" if c["haplotype"] == "Gar" else "Gar"
        beyond = lambda a, b: any((a in x or b in x) and "beyond the counterpart window" in x for x in fl.split(" | "))
        on = [x for p in pages for x in p["clusters"] if x in self.clusters and self.clusters[x]["haplotype"] == oh and self.clusters[x]["family_id"] == c["family_id"] and not beyond(x, cid)]
        on = list(dict.fromkeys(on))
        if on:
            return "counterpart_cluster", f"counterpart region shown on the locus map {', '.join(p['page_id'] for p in pages)} with {', '.join(on)} of the family in it; no pair in the cluster pair table, so the clusters stay in two components" + (" (another page of the same cluster: " + "; ".join(x for x in fl.split(" | ") if "counterpart region placed" in x) + ")" if lead and "counterpart region placed" in fl else "") + hw, on
        placed = [x for x in fl.split(" | ") if "counterpart region placed" in x or "counterpart window" in x]
        if lead and (placed or any(re.match(r"\S+:\d+-\d+$", p["windows"].get(oh, "")) for p in pages)):
            t = "; ".join(placed) or "counterpart region shown on the locus map " + pages[0]["page_id"]
            if "no cluster of the" not in t:
                t += "; no cluster of the family in it (not evidence of absence)"
            return "counterpart_region_placed_no_cluster_of_the_family", t + hw, []
        return "counterpart_not_placed", f"counterpart not placed (no matched cluster in the pair table; shown on the locus map {pages[0]['page_id']} of {pages[0]['lead']} only)" + hw, []

    # ------------------------------------------------------------------ views used by the writers
    def group_key(self, copy_id, fam_id=None):
        """(key, label kind) used to colour / tabulate a copy inside a cluster: tree group where one exists, else orthogroup"""
        c = self.copies[copy_id]
        if c["tree_group_id"]:
            return c["tree_group_id"], c["group_kind_code"]
        return (c["orthogroup"] if c["orthogroup"] != "no orthogroup" else "no orthogroup"), "og"

    def tmudr(self, uid):
        """per component and haplotype: counts of the position classes of the counted copies (all = stage recovered; annotated only)"""
        T = self.unit_tables.get(uid, {}); lm = T.get("lm", {}); n2c = T.get("node2cid", {})
        out = defaultdict(lambda: defaultdict(int))
        for cid, m in lm.items():
            k = self.clusters[n2c[m["R4_locus"]]]["component_id"] if (m.get("R4_locus_kind") == "cluster" and m["R4_locus"] in n2c) else f"{uid}-K00_outside_clusters"
            for stage in (("all",) + (("annotated",) if m.get("annotated") == "True" else ())):
                out[k][(stage, m["hap"], m["MUDR"])] += 1
                out[k][(stage, m["hap"], "T")] += 1
        return out

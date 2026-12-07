"""Biological object registry and membership graph (many-to-many, no forced hierarchy).

ObjectGraph holds
    objects : object_id -> dict(level, benchmark, label, attributes...)
    edges   : (child_id, parent_id, relation) -> dict(evidence_kind, source, note)

Rules enforced by add_object / add_edge / check:
    * a level must be one of LEVELS; a relation one of RELATIONS (relation fixes the allowed level pair);
    * an object may have ANY number of parents of any level (many-to-many); nothing requires one parent per level;
    * an OG x locus object is native: it is created by og_x_locus() from the copies that carry both an OG edge and a locus
      edge, and it keeps one edge to the OG and one to the locus;
    * annotation-derived and genome-recovered repertoires are separate attributes (never merged into one count);
    * sequence-based candidate placements keep evidence_kind 'sequence_placement' and never become 'tree_supported'.
"""
from __future__ import annotations

from collections import defaultdict

LEVELS = (
    "family", "subfamily", "OG", "resolved_HOG", "residual_group", "locus_cluster", "locus_block", "locus_interval",
    "OG_x_locus", "OG_x_locus_block", "copy", "equivalence_class", "composite_container", "domain_instance", "domain_type",
    "motif", "junction", "marker_class", "allele",
)

# relation -> (allowed child levels, allowed parent levels)
RELATIONS = {
    "member_of_family": (("copy", "OG", "subfamily", "locus_cluster", "marker_class"), ("family",)),
    "candidate_member_of_family": (("copy",), ("family",)),          # family assignment that rests on sequence placement (A.1, F9)
    "member_of_subfamily": (("copy",), ("subfamily",)),
    "member_of_OG": (("copy",), ("OG",)),
    "member_of_tree_group": (("copy",), ("resolved_HOG", "residual_group")),
    "candidate_placement_in_tree_group": (("copy",), ("resolved_HOG", "residual_group")),
    "tree_group_within_OG": (("resolved_HOG", "residual_group"), ("OG",)),
    "located_in": (("copy", "junction", "locus_block", "locus_interval", "marker_class"), ("locus_cluster", "locus_block", "locus_interval")),
    "intersection_of_OG": (("OG_x_locus", "OG_x_locus_block"), ("OG",)),
    "intersection_of_locus": (("OG_x_locus", "OG_x_locus_block"), ("locus_cluster", "locus_block")),
    "member_of_intersection": (("copy",), ("OG_x_locus", "OG_x_locus_block")),
    "member_of_equivalence_class": (("copy",), ("equivalence_class", "composite_container")),
    "nested_in_record": (("copy",), ("copy",)),
    "domain_of": (("domain_instance",), ("copy",)),
    "instance_of_domain_type": (("domain_instance",), ("domain_type",)),
    "motif_in": (("motif",), ("domain_instance",)),
    "junction_of": (("junction",), ("copy",)),
    "allele_of": (("allele",), ("copy",)),
}

EVIDENCE_KINDS = ("annotation", "orthogroup_inference", "tree_supported", "sequence_placement", "physical_coordinates",
                  "marker_identifiability", "domain_scan", "motif_alignment", "architecture_only_provisional", "definition")

REPERTOIRE_SOURCES = ("annotation_derived", "genome_recovered_candidate", "de_novo_model_only", "pseudogene_record",
                      "not_applicable")


class ObjectGraph:
    def __init__(self):
        self.objects = {}
        self.edges = {}

    # ------------------------------------------------------------------ building
    def add_object(self, object_id, level, benchmark, label="", **attrs):
        if level not in LEVELS:
            raise ValueError(f"unknown level {level!r}")
        if object_id in self.objects:
            old = self.objects[object_id]
            if old["level"] != level:
                raise ValueError(f"{object_id}: level {old['level']} != {level}")
            if benchmark not in old["benchmark"].split(";"):
                old["benchmark"] += ";" + benchmark
            for k, v in attrs.items():
                if v not in (None, "") and old.get(k) in (None, ""):
                    old[k] = v
            return old
        rs = attrs.get("repertoire_source", "not_applicable")
        if rs not in REPERTOIRE_SOURCES:
            raise ValueError(f"{object_id}: repertoire_source {rs!r}")
        o = dict(object_id=object_id, level=level, benchmark=benchmark, label=label or object_id)
        o.update(attrs)
        o.setdefault("repertoire_source", "not_applicable")
        self.objects[object_id] = o
        return o

    def add_edge(self, child, parent, relation, evidence_kind, source, note=""):
        if relation not in RELATIONS:
            raise ValueError(f"unknown relation {relation!r}")
        if evidence_kind not in EVIDENCE_KINDS:
            raise ValueError(f"unknown evidence kind {evidence_kind!r}")
        for x in (child, parent):
            if x not in self.objects:
                raise KeyError(f"edge to an unregistered object: {x}")
        cl, pl = RELATIONS[relation]
        if self.objects[child]["level"] not in cl or self.objects[parent]["level"] not in pl:
            raise ValueError(f"{relation}: {self.objects[child]['level']} -> {self.objects[parent]['level']} not allowed")
        if relation == "member_of_tree_group" and evidence_kind == "sequence_placement":
            raise ValueError("a sequence placement is a candidate_placement_in_tree_group edge, not a membership")
        if relation == "member_of_family" and evidence_kind == "sequence_placement":
            raise ValueError("a family assignment by sequence placement is a candidate_member_of_family edge, not a membership")
        self.edges[(child, parent, relation)] = dict(child_id=child, parent_id=parent, relation=relation,
                                                     evidence_kind=evidence_kind, source=source, note=note)

    # ------------------------------------------------------------------ queries
    def parents(self, child, relation=None, level=None):
        return [p for (c, p, r) in self.edges if c == child and (relation is None or r == relation)
                and (level is None or self.objects[p]["level"] == level)]

    def children(self, parent, relation=None, level=None):
        return [c for (c, p, r) in self.edges if p == parent and (relation is None or r == relation)
                and (level is None or self.objects[c]["level"] == level)]

    def og_x_locus(self, benchmark, og_relation="member_of_OG", locus_level="locus_cluster", level="OG_x_locus", source="hogweave_graph.og_x_locus"):
        """Create the native OG x locus objects of a benchmark: one per (OG, locus) pair that shares >= 1 copy.
        Returns {object_id: [copies]}. Edges: intersection_of_OG, intersection_of_locus, member_of_intersection."""
        pair = defaultdict(list)
        for cid, o in self.objects.items():
            if o["level"] != "copy" or benchmark not in o["benchmark"].split(";"):
                continue
            ogs = self.parents(cid, og_relation)
            locs = self.parents(cid, "located_in", locus_level)
            for g in ogs:
                for l in locs:
                    pair[(g, l)].append(cid)
        out = {}
        for (g, l), cs in sorted(pair.items()):
            oid = f"{'OGxLOCUS' if level == 'OG_x_locus' else 'OGxBLOCK'}:{self.objects[g]['label']}@{self.objects[l]['label']}"
            self.add_object(oid, level, benchmark, label=f"{self.objects[g]['label']} x {self.objects[l]['label']}",
                            n_member_copies=len(cs), definition="copies that are members of the OG and located in the locus")
            self.add_edge(oid, g, "intersection_of_OG", "definition", source)
            self.add_edge(oid, l, "intersection_of_locus", "definition", source)
            for c in cs:
                self.add_edge(c, oid, "member_of_intersection", "definition", source)
            out[oid] = cs
        return out

    # ------------------------------------------------------------------ checks
    def check(self):
        """Structural report (dict). 'many_to_many' lists, per relation family, how many children have > 1 parent and how
        many parents have > 1 child: the graph is not required to be a tree and the report shows where it is not."""
        rep = dict(n_objects=len(self.objects), n_edges=len(self.edges), by_level=defaultdict(int), by_relation=defaultdict(int),
                   children_with_multiple_parent_levels=0, copies_in_more_than_one_grouping_kind=0, isolated=0)
        for o in self.objects.values():
            rep["by_level"][o["level"]] += 1
        plevels = defaultdict(set)
        for (c, p, r) in self.edges:
            rep["by_relation"][r] += 1
            plevels[c].add(self.objects[p]["level"])
        rep["children_with_multiple_parent_levels"] = sum(1 for v in plevels.values() if len(v) > 1)
        linked = set(plevels) | {p for (_, p, _) in self.edges}
        rep["isolated"] = sum(1 for k in self.objects if k not in linked)          # nodes without any edge
        rep["edges_to_missing_objects"] = sum(1 for (c, p, _) in self.edges if c not in self.objects or p not in self.objects)
        # an OG seen in > 1 locus and a locus holding > 1 OG (the reason the hierarchy is not forced)
        og_loci, loc_ogs = defaultdict(set), defaultdict(set)
        for oid, o in self.objects.items():
            if o["level"] == "OG_x_locus":
                g = self.parents(oid, "intersection_of_OG")
                l = self.parents(oid, "intersection_of_locus")
                if g and l:
                    og_loci[g[0]].add(l[0])
                    loc_ogs[l[0]].add(g[0])
        # trivially 0 while every benchmark holds one locus_cluster; informative only once several loci share a graph
        rep["OGs_in_more_than_one_locus"] = sum(1 for v in og_loci.values() if len(v) > 1)
        rep["loci_with_more_than_one_OG"] = sum(1 for v in loc_ogs.values() if len(v) > 1)
        rep["by_level"] = dict(rep["by_level"])
        rep["by_relation"] = dict(rep["by_relation"])
        return rep

    # ------------------------------------------------------------------ tables
    def registry_rows(self):
        return list(self.objects.values())

    def edge_rows(self):
        out = []
        for e in self.edges.values():
            r = dict(e)
            r["child_level"] = self.objects[e["child_id"]]["level"]
            r["parent_level"] = self.objects[e["parent_id"]]["level"]
            out.append(r)
        return out

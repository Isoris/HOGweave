"""Unit tests of hogweave_graph.objects (synthetic data).
Source: the TestGraph class of D:\_WL_HOGweave_KWeave_integrated_upgrade_2026-12-06\tests\test_graph_evidence_crossinfo.py (WL58 phase A),
copied without the KWeave test classes of that file (kweave03 lives in the KWeave repository).
    python -B -m unittest discover -s tests      (from lanes/WL58_hogweave_graph_object_layer)"""
import os
import sys
import unittest

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "code"))
from hogweave_graph import ObjectGraph  # noqa: E402


def small_graph():
    g = ObjectGraph()
    g.add_object("FAM:T", "family", "T")
    for og in ("OG1", "OG2"):
        g.add_object("OG:" + og, "OG", "T", label=og)
    for l in ("L1", "L2"):
        g.add_object("LOCUS:" + l, "locus_cluster", "T", label=l)
    spec = {"c1": ("OG1", "L1"), "c2": ("OG1", "L1"), "c3": ("OG1", "L2"), "c4": ("OG2", "L1")}
    for c, (og, l) in spec.items():
        g.add_object("COPY:" + c, "copy", "T", repertoire_source="annotation_derived")
        g.add_edge("COPY:" + c, "OG:" + og, "member_of_OG", "orthogroup_inference", "test")
        g.add_edge("COPY:" + c, "LOCUS:" + l, "located_in", "physical_coordinates", "test")
    return g


class TestGraph(unittest.TestCase):
    def test_og_x_locus_is_native_and_many_to_many(self):
        g = small_graph()
        x = g.og_x_locus("T")
        self.assertEqual(sorted(len(v) for v in x.values()), [1, 1, 2])
        rep = g.check()
        self.assertEqual(rep["OGs_in_more_than_one_locus"], 1)              # OG1 lies in L1 and L2
        self.assertEqual(rep["loci_with_more_than_one_OG"], 1)              # L1 holds OG1 and OG2
        self.assertEqual(len(g.parents("COPY:c1")), 3)                      # OG, locus, intersection: no single parent
        self.assertEqual(rep["by_level"]["OG_x_locus"], 3)

    def test_relation_level_rules(self):
        g = small_graph()
        with self.assertRaises(ValueError):
            g.add_edge("OG:OG1", "COPY:c1", "member_of_OG", "orthogroup_inference", "test")
        with self.assertRaises(KeyError):
            g.add_edge("COPY:zz", "OG:OG1", "member_of_OG", "orthogroup_inference", "test")
        with self.assertRaises(ValueError):
            g.add_object("X", "not a level", "T")
        with self.assertRaises(ValueError):
            g.add_object("COPY:c1", "OG", "T")

    def test_placement_is_not_membership(self):
        g = small_graph()
        g.add_object("HOG:H1", "residual_group", "T")
        with self.assertRaises(ValueError):
            g.add_edge("COPY:c1", "HOG:H1", "member_of_tree_group", "sequence_placement", "test")
        g.add_edge("COPY:c1", "HOG:H1", "candidate_placement_in_tree_group", "sequence_placement", "test")
        self.assertEqual(g.parents("COPY:c1", "member_of_tree_group"), [])

    def test_repertoire_source_is_an_attribute(self):
        g = small_graph()
        with self.assertRaises(ValueError):
            g.add_object("COPY:c9", "copy", "T", repertoire_source="merged")
        g.add_object("COPY:c9", "copy", "T", repertoire_source="genome_recovered_candidate")
        srcs = {o["repertoire_source"] for o in g.registry_rows() if o["level"] == "copy"}
        self.assertEqual(srcs, {"annotation_derived", "genome_recovered_candidate"})


if __name__ == "__main__":
    unittest.main()

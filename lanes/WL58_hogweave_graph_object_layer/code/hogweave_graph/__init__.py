"""hogweave_graph: the biological object graph as a native layer (WL58 phase A, 6 Dec 2026).

A registry of biological objects (family, subfamily, OG, resolved HOG, residual group, physical locus / cluster, OG x locus,
copy, equivalence class, domain, motif, junction, ...) and a many-to-many membership graph. No level is forced under
another: a copy has edges to its OG, its tree group, its locus, its subfamily; an OG x locus object has edges to both
parents. Annotation-derived and genome-recovered repertoires are separate attributes. Version 0.2.0 (resolution WL88-Q1-versions, 8 Dec 2026).
"""
__version__ = "0.2.0"          # label of the delegated resolution WL88-Q1-versions of 8 Dec 2026 (receipt RECEIPT_WL88_WL89_2026-12-08: "object graph 0.2.0 as approved"); the lane copy said "0.2.0.dev0+phaseA (proposed, not assigned)"
from .objects import ObjectGraph, LEVELS, RELATIONS  # noqa: F401

"""multispecies: per-copy correspondence across species and haplotypes (HOGs at species-tree nodes + GENESPACE pangenes).

A module shaped for HOGweave. It reads existing OrthoFinder N-level HOG tables and existing GENESPACE pangene tables; it runs
neither tool. A slot is a correspondence candidate (evidence kind 'lineage_proposal'); it is never a HOG scheme and it carries
no gain / loss statement. Standard library only."""
NAME = "hogweave.multispecies"
VERSION = "0.1.0.dev0"          # version of this module only; it is not a HOGweave version label (open author question)
DATE = "2026-12-08"
EVIDENCE_KIND = "lineage_proposal"
COORDINATES = "0-based half-open"
CONTRACT = "weave-contract 0.1.0"

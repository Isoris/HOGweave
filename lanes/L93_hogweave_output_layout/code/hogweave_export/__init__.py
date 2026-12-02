"""hogweave_export: the standard output of a HOGweave run (lane L93 of WL12, 2 Dec 2026).

One command writes a fixed, documented output tree (whole-run tables that every user opens first, then one folder per family,
component and cluster) from the tables of an existing HOGweave run. Rule of the layout: OUTPUTS FOLLOW INPUTS (every output
declares the inputs it needs; an output that cannot be made gets a line in tables/outputs_not_produced.tsv, never a silent gap).

  python -B -X utf8 -m hogweave_export                 export the run of record from the default paths
  python -B -X utf8 -m hogweave_export --dry-run       print the plan: inputs found, outputs that will / will not be produced
  python -B -X utf8 -m hogweave_export from-orthofinder   OrthoFinder result + GFF3 -> clusters of every orthogroup
  python -B -X utf8 -m hogweave_export run --dry-run   the whole flow, stage by stage (orchestrator over the lane packages)
"""
VERSION = "hogweave_export 0.1.1 (2026-12-03)"

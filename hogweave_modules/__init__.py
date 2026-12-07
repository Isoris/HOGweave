"""hogweave_modules: the portable layer of HOGweave (review branch of 8 Dec 2026).

What is here
  contract      identifiers, coordinates, feature levels, per-fish value states and the common table form (weave-contract 0.1.0)
  plugin        ONE module interface for family / species modules (IgH now; multispecies when lane WL68 delivers it)
  transcripts   the model-transcript rule (longest CDS, then longest exon sum, then smallest transcript id)
  rootrule      the author rule "unresolved over loss-minimised groups", applied when a table is read for an export
  exports       feature annotations and links: copy -> gene -> cluster -> component -> tree group / HOG / orthogroup -> family
  complexlocus  segment-aware grouping for complex multigene loci (segment type, order along the locus, arrangements)
  igh           the immunoglobulin heavy-chain profile of complexlocus (V / D / J / C)

Standard library only (parasail is optional: one check of the IgH module uses it when it is installed).
No project path is written in this package: paths come from a JSON configuration (folder config/) or from the command line.
All coordinates in the tables written here are 0-based half-open; readers of 1-based tables convert at the reader.
"""
NAME = "hogweave"
VERSION = "0.3.0.dev0"          # PROPOSAL of the review branch review-2026-12-08; not a released version, no tag (author decision open)
DATE = "2026-12-08"
CONTRACT = "weave-contract 0.1.0"
COORDINATES = "0-based half-open"

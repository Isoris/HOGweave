orthogroup_clusters_all: 'OrthoFinder in, clusters out'.
Check-run level, NOT OF RECORD. Made by: python -m hogweave_export from-orthofinder.
tables/orthogroup_clusters.tsv (one row per cluster), tables/orthogroup_presence_absence.tsv + .Rtab (one row per group), tables/COMPARISON_with_record.tsv, summary_statistics.txt.
hogweave_export 0.1.1 (2026-12-03); command from-orthofinder; written 2026-12-03; CHECK-RUN LEVEL, NOT OF RECORD
input: F:\data\_WL_GFC_SD_closure_2026-11-29\L93_hogweave_output_layout\tests\fixture_tiny\Orthogroups.tsv; GFF3: F:\data\_WL_GFC_SD_closure_2026-11-29\L93_hogweave_output_layout\tests\fixture_tiny\toy_Gar.gff3; F:\data\_WL_GFC_SD_closure_2026-11-29\L93_hogweave_output_layout\tests\fixture_tiny\toy_Mac.gff3
rule: one group (orthogroup), one genome, one chromosome; a new cluster starts when start - (running maximum end) - 1 > 500000 bp; kept with >= 3 members; genes inside masked intervals left out
universe: annotated genes that are members of an orthogroup (one transcript per gene in the OrthoFinder input); recovered copies without a gene model are NOT in this universe

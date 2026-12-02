Sequences of run TOY_RUN.
all_copies.protein.faa / .cds.fna: one record per copy with a gene model that has CDS features; the CDS is cut from the genome of record by the GFF3 of record (transcript with the longest CDS), the protein is its translation by the exporter (standard code, phase of the first CDS applied, terminal stop removed). They are NOT the protein files of the annotation release; internal stops are counted in tables/copy_annotation.tsv.
clusters.regions.fna: 3 cluster regions (cluster interval + flank).
Header: >copy_id gene=... | haplotype | chrom:start-end(strand) | orthogroup | tree_group=... | counted=... | state=...
Unpublished assemblies: local output, not for the repository.

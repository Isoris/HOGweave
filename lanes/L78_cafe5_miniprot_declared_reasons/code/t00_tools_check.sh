#!/bin/bash
# L78 tools check (read-only)
for t in cafe5 miniprot mafft iqtree2 r8s seqkit samtools mamba conda Rscript; do command -v "$t" || echo "missing $t"; done
for e in busco550 orthofinder3 genespace eggnog; do
  for t in cafe5 miniprot mafft iqtree2 seqkit Rscript; do
    for base in ~/mambaforge/envs ~/miniforge3/envs; do
      [ -x "$base/$e/bin/$t" ] && echo "$e: $base/$e/bin/$t"
    done
  done
done
ls -d ~/mambaforge ~/miniforge3 2>/dev/null
ps -eo pid,rss,etime,comm --sort=-rss | head -8

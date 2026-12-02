#!/bin/bash
# L78: one separate env for CAFE5 (miniprot already exists in envs busco550 / genespace)
LOG=/mnt/f/data/_WL_GFC_SD_closure_2026-11-29/L78_cafe5_miniprot_declared_reasons/logs/t01_install_cafe.log
{
date
if [ -x ~/mambaforge/envs/l78_cafe/bin/cafe5 ]; then echo "already installed"; else
  nice -n 19 ~/mambaforge/bin/mamba create -y -n l78_cafe -c conda-forge -c bioconda cafe
fi
echo "mamba_exit=$?"
~/mambaforge/envs/l78_cafe/bin/cafe5 --version 2>&1 | head -3
~/mambaforge/envs/genespace/bin/miniprot --version 2>&1
~/mambaforge/envs/busco550/bin/miniprot --version 2>&1
~/mambaforge/bin/conda list -n l78_cafe 2>/dev/null | grep -i cafe
date
} > "$LOG" 2>&1
echo done

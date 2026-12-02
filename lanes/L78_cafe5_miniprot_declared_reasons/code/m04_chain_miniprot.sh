#!/bin/bash
# L78 chain v5 (Part B only, coordinator 2 Dec afternoon): miniprot for the planned genomes not yet finished, one genome at a time
# (b02c: one sequence at a time, memory gate + guard, 3 attempts per sequence). CAFE sensitivity runs are out of scope now.
C=/mnt/f/data/_WL_GFC_SD_closure_2026-11-29/L78_cafe5_miniprot_declared_reasons/code
G=/mnt/f/data/Siluriformes_comparative_v1.0/_panel_genomes/genomes
LOG=/mnt/f/data/_WL_GFC_SD_closure_2026-11-29/L78_cafe5_miniprot_declared_reasons/logs/m04_chain.log
echo "$(date +%F_%T) chain v5 start pid $$" >> $LOG
for pair in Gar:fClaHyb_Gar C_apus:C_apus A_melas:A_melas S_meridionalis:S_meridionalis H_wyckioides:H_wyckioides T_vachellii:T_vachellii I_furcatus:I_furcatus; do
  lab=${pair%%:*}; fa=${pair##*:}
  if [ -s /mnt/d/_WL_GFC_SD_closure_2026-11-29_data/L78_2026-12-02/miniprot/$lab/$lab.all.gff ] && grep -q "finished $lab" /mnt/f/data/_WL_GFC_SD_closure_2026-11-29/L78_cafe5_miniprot_declared_reasons/logs/b02_miniprot_$lab.log 2>/dev/null; then
    echo "$(date +%F_%T) skip $lab (finished)" >> $LOG; continue; fi
  bash $C/b02c_miniprot_genome.sh $lab $G/$fa.fa 50000; echo "$(date +%F_%T) miniprot $lab rc=$?" >> $LOG
done
echo "$(date +%F_%T) chain v5 finished" >> $LOG

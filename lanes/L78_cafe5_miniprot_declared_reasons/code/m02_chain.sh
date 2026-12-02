#!/bin/bash
# L78 master chain v3 (a02c chunked CAFE) (ONE job at a time, sequential): CAFE5 rule runs -> miniprot minimum genome set -> CAFE5 sensitivity runs ->
# remaining genomes. Launched detached: setsid nohup bash m00_chain.sh > logs/m00_chain.out 2>&1 &
# Resumable: every step skips finished work (.done files). Stop: touch D:/.../L78_2026-12-02/cafe/STOP and .../miniprot/STOP
C=/mnt/f/data/_WL_GFC_SD_closure_2026-11-29/L78_cafe5_miniprot_declared_reasons/code
G=/mnt/f/data/Siluriformes_comparative_v1.0/_panel_genomes/genomes
LOG=/mnt/f/data/_WL_GFC_SD_closure_2026-11-29/L78_cafe5_miniprot_declared_reasons/logs/m02_chain.log
echo "$(date +%F_%T) chain start pid $$" >> $LOG
bash $C/a02c_cafe_chunked.sh $C/runlist_main3.tsv
echo "$(date +%F_%T) CAFE rule runs block ended" >> $LOG
for pair in Gar:fClaHyb_Gar Mac:fClaHyb_Mac C_fuscus:C_fuscus I_punctatus:I_punctatus S_aristotelis:S_aristotelis T_fulvidraco:T_fulvidraco P_hypophthalmus:P_hypophthalmus; do
  lab=${pair%%:*}; fa=${pair##*:}
  bash $C/b02b_miniprot_genome.sh $lab $G/$fa.fa 50000; rc=$?
  echo "$(date +%F_%T) miniprot $lab rc=$rc" >> $LOG
  [ $rc -ne 0 ] && { echo "$(date +%F_%T) chain stops (miniprot rc=$rc)" >> $LOG; exit $rc; }
done
bash $C/a02c_cafe_chunked.sh $C/runlist_sens3.tsv
echo "$(date +%F_%T) CAFE sensitivity block ended" >> $LOG
for pair in A_melas:A_melas S_meridionalis:S_meridionalis H_wyckioides:H_wyckioides T_vachellii:T_vachellii I_furcatus:I_furcatus C_apus:C_apus; do
  lab=${pair%%:*}; fa=${pair##*:}
  bash $C/b02b_miniprot_genome.sh $lab $G/$fa.fa 50000; rc=$?
  echo "$(date +%F_%T) miniprot $lab rc=$rc" >> $LOG
  [ $rc -ne 0 ] && { echo "$(date +%F_%T) chain stops (miniprot rc=$rc)" >> $LOG; exit $rc; }
done
echo "$(date +%F_%T) chain finished" >> $LOG

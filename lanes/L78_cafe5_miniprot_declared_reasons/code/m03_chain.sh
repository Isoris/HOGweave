#!/bin/bash
# L78 master chain v4 (ONE job at a time): CAFE5 tree-2 rule runs (chunked) -> miniprot minimum set -> CAFE5 16-taxon runs ->
# two more genomes -> CAFE5 sensitivity (estimation only) -> remaining genomes. Every step resumable (.done files); a step that fails
# is logged and the chain continues with the next independent step.
C=/mnt/f/data/_WL_GFC_SD_closure_2026-11-29/L78_cafe5_miniprot_declared_reasons/code
G=/mnt/f/data/Siluriformes_comparative_v1.0/_panel_genomes/genomes
LOG=/mnt/f/data/_WL_GFC_SD_closure_2026-11-29/L78_cafe5_miniprot_declared_reasons/logs/m03_chain.log
mp() { for pair in "$@"; do lab=${pair%%:*}; fa=${pair##*:}
  bash $C/b02c_miniprot_genome.sh $lab $G/$fa.fa 50000; echo "$(date +%F_%T) miniprot $lab rc=$?" >> $LOG; done; }
echo "$(date +%F_%T) chain v4 start pid $$" >> $LOG
printf 'base_t2_17\t-i counts_17_small.tsv -t tree_t2_17.nwk\tLAMBDA=0.00094538268861142\nbase_t2_12\t-i counts_12_small.tsv -t tree_t2_12.nwk\t\n' > /tmp/l78_rl_a.tsv
bash $C/a02c_cafe_chunked.sh /tmp/l78_rl_a.tsv; echo "$(date +%F_%T) CAFE tree-2 block ended" >> $LOG
mp Gar:fClaHyb_Gar Mac:fClaHyb_Mac C_fuscus:C_fuscus I_punctatus:I_punctatus S_aristotelis:S_aristotelis
printf 'base_t1_16\t-i counts_16_small.tsv -t tree_t1_16.nwk\t\nbase_t2_16\t-i counts_16_small.tsv -t tree_t2_16.nwk\t\n' > /tmp/l78_rl_b.tsv
bash $C/a02c_cafe_chunked.sh /tmp/l78_rl_b.tsv; echo "$(date +%F_%T) CAFE 16-taxon block ended" >> $LOG
mp T_fulvidraco:T_fulvidraco P_hypophthalmus:P_hypophthalmus
bash $C/a02c_cafe_chunked.sh $C/runlist_sens3.tsv; echo "$(date +%F_%T) CAFE sensitivity block ended" >> $LOG
mp A_melas:A_melas S_meridionalis:S_meridionalis H_wyckioides:H_wyckioides T_vachellii:T_vachellii I_furcatus:I_furcatus C_apus:C_apus
echo "$(date +%F_%T) chain v4 finished" >> $LOG

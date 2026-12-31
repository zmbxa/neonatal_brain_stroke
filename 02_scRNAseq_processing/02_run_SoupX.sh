#!/usr/bin/env bash
set -eo pipefail
mapfile -t samples < <(tail -n +2 02_scRNAseq_processing/samples.tsv | cut -f1)
mkdir -p data/raw_data_all/logs

for sample in "${samples[@]}"; do
  echo ${sample}
  nohup Rscript 02_scRNAseq_processing/02_SoupX.R ${sample} | tee data/raw_data_all/logs/${sample}_soupX.log & 
  if [[ $(jobs -p |wc -l) -ge 4 ]]; then
    wait -n 
  fi
done
wait

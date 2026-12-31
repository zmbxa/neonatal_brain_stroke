#!/usr/bin/env bash
set -eo pipefail
mapfile -t samples < <(tail -n +2 02_scRNAseq_processing/samples.tsv | cut -f1)
root="$PWD"
mkdir -p analysis/QC/scrublet/{doubletsUMAP,log}
cd analysis/QC/scrublet

for sample in "${samples[@]}"; do
  path="$root/data/raw_data_all/results/${sample}/outs/filter_matrix/"
  nohup python "$root/02_scRNAseq_processing/03_Scrublet.py" "$path" "$sample" | tee log/${sample}.log & 
  if [[ $(jobs |wc -l) -ge 10 ]]; then
    wait -n 
  fi
done
wait

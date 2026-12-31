#!/usr/bin/env bash
set -eo pipefail
mapfile -t samples < <(tail -n +2 02_scRNAseq_processing/samples.tsv | cut -f1)
ref=${DNBC_REFERENCE:-"$PWD/references/dnbc4tools/mm10"}
cd data/raw_data_all
mkdir -p results logs

for sample in "${samples[@]}"; do
  echo ${sample}
  nohup dnbc4tools rna run --name ${sample} --outdir results/ \
    --fastqs "$PWD/${sample}" \
    --genomeDir "$ref" \
    --threads 20 | tee logs/${sample}.log & 
  if [[ $(jobs -p |wc -l) -ge 4 ]]; then
    wait -n 
  fi
done
wait

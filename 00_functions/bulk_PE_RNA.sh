#!/usr/bin/env bash
# Run from the repository root with "bulk" or "smartseq2".
set -euo pipefail

case "${1:-}" in
    bulk)      work=data/bulk_RNAseq; samples=01_bulk_RNAseq/samples.tsv ;;
    smartseq2) work=data/Immunity/SMARTseq2; samples=05_public_data/metadata.tsv ;;
    *) echo "Usage: bash $0 bulk|smartseq2" >&2; exit 1 ;;
esac

index=${STAR_INDEX:-"$PWD/references/STAR/mm10"}
gtf=${GENE_TE_GTF:-"$PWD/references/mm10_gene_rmsk_TE_no_overlap_with_gene_no_simple_repeats.gtf"}
mapfile -t ids < <(tail -n +2 "$samples" | cut -f3)
cd "$work"
bams=()

# Clean and align each library. Keep the original multimapping parameters.
for sample in "${ids[@]}"; do
    clean="fastq/$sample"
    prefix="te/$sample/$sample"
    mkdir -p "$clean" "te/$sample"

    fastp -i "fastq/${sample}_1.fastq.gz" -I "fastq/${sample}_2.fastq.gz" \
        -o "$clean/${sample}_R1.clean.fastq.gz" -O "$clean/${sample}_R2.clean.fastq.gz" \
        -j "$clean/$sample.fastp.json" -h "$clean/$sample.fastp.html"

    STAR --runThreadN "${STAR_THREADS:-8}" --genomeDir "$index" \
        --readFilesIn "$clean/${sample}_R1.clean.fastq.gz" "$clean/${sample}_R2.clean.fastq.gz" \
        --readFilesCommand zcat --outFileNamePrefix "$prefix." \
        --outSAMtype BAM SortedByCoordinate --quantMode TranscriptomeSAM GeneCounts \
        --winAnchorMultimapNmax 100 --outFilterMultimapNmax 100

    bam="$prefix.Aligned.sortedByCoord.out.bam"
    sambamba flagstat -t 6 "$bam" > "${prefix}_TEstar.flagstat.qc"
    bams+=("$bam")
done

# Count genes and intergenic elements across the selected libraries together.
featureCounts -p -O --primary -T "${COUNT_THREADS:-30}" -a "$gtf" \
    -t gene -f -g gene_id --extraAttributes gene_name -M --fraction \
    -o te/intergenicTE_locus.counts "${bams[@]}"

# RNA sequencing analysis of neonatal cerebral ischemia

Run each command from the repository root. The numbered directories follow the manuscript Methods. Each R script starts a new session. Raw reads, reference files and generated results are kept outside version control.

## Samples and inputs

| Dataset | Sample sheet | Input directory | Comparison |
| --- | --- | --- | --- |
| Cortical bulk RNA-seq | [samples.tsv](01_bulk_RNAseq/samples.tsv) | `data/bulk_RNAseq/fastq/` | P6 ipsilateral versus contralateral cortex, five samples per group |
| Cortical single-cell RNA-seq | [samples.tsv](02_scRNAseq_processing/samples.tsv) | `data/raw_data_all/<sample>/` | P6 at 0, 2, 6 and 24 h, two samples per time point |
| SMART-seq2 | [metadata.tsv](05_public_data/metadata.tsv) | `data/Immunity/SMARTseq2/fastq/` | Contralateral microglia at P6 versus P28, four samples per group from [GSE247394](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE247394) |

Use the manuscript sample labels in the tables. For paired-end data, the third column gives the prefix of `<name>_1.fastq.gz` and `<name>_2.fastq.gz`. For single-cell data, use one dnbc4tools input directory per sample, including the cDNA and oligo reads. Preserve the original cell barcodes.

## Software and references

- Paired-end reads require Bash, fastp 0.23.2, STAR 2.7.10a, sambamba and featureCounts 2.0.3. Set `STAR_INDEX` and `GENE_TE_GTF` to absolute paths or use the defaults in [bulk_PE_RNA.sh](00_functions/bulk_PE_RNA.sh). The mm10 GTF combines genes with intergenic repeats that do not overlap genes and excludes simple repeats. The featureCounts settings require gene records with gene_id and gene_name attributes.
- Single-cell processing uses dnbc4tools 3.1 and an mm10 reference with GENCODE vM25. Set `DNBC_REFERENCE` or use `references/dnbc4tools/mm10`. The Python environment for scoring doublets needs Scrublet 0.2.3, SciPy, pandas, NumPy, matplotlib and umap-learn.
- The original analysis used R 4.2.1, edgeR 3.38.4, SoupX 1.6.2, Seurat 5.1.0, harmony 1.2.3, fgsea 1.22.0, msigdbr 24.1.0 and ggplot2 3.5.1. Install tidyverse, data.table, limma, org.Mm.eg.db, SeuratExtend, ggpubr, ggsci, ggrepel, ggnewscale, patchwork, paletteer, ggrastr, ragg, tidydr and their dependencies. The first msigdbr call may need network access.
- [functions.R](00_functions/functions.R) contains the shared edgeR analysis, PCA and volcano plot functions. The manuscript inputs use gene names. For Ensembl identifiers, the optional ID conversion uses a genes_SYMBOL_mm10.csv or genes_SYMBOL_hg38.csv lookup in `references/` or `ANNOTATION_DIR`.

## 1. Bulk RNA-seq — Fig. 4b

```bash
bash 00_functions/bulk_PE_RNA.sh bulk
Rscript 01_bulk_RNAseq/01_DE_GSEA_Fig4b.R
```

The Bash workflow processes each library with fastp and STAR, then counts all libraries together. To start with existing counts, place the matching featureCounts output in `data/bulk_RNAseq/te/intergenicTE_locus.counts` with the same sample names in its BAM header. The figure uses all ten P6 samples with group as the only predictor. Features are ranked by log2 fold change. The plot shows the 15 GO biological processes with the smallest nominal P values in each direction. See `analysis_bulk_RNAseq/plots/bulkP6_GSEA_IpsiVScontra.pdf`.

## 2. Single-cell processing — Fig. 5b–c

```bash
bash 02_scRNAseq_processing/01_mapping.sh
bash 02_scRNAseq_processing/02_run_SoupX.sh
# Activate the Python environment containing Scrublet for the next command.
bash 02_scRNAseq_processing/03_run_Scrublet.sh
# Use the R environment for the remaining steps.
Rscript 02_scRNAseq_processing/04_Seurat_Harmony.R
Rscript 02_scRNAseq_processing/05_cell_annotation.R
Rscript 02_scRNAseq_processing/06_UMAP_marker_Fig5bc.R
```

To start after mapping, supply `filter_matrix/` and `raw_matrix/` under `data/raw_data_all/results/<sample>/outs/`. Use a high-memory machine for Seurat and allow space for the intermediate R workspaces.

[P6_cell_types.tsv](02_scRNAseq_processing/P6_cell_types.tsv) maps sample-prefixed cell IDs to curated labels from the original integrated analysis. It contains 78,378 P6 cells after quality filtering, including 3,420 marked as Doublet. The figure uses 74,958 cells. Use this table only with the matching libraries and barcodes. Cluster numbers can change on reclustering. Recomputing Harmony on the P6 subset can also change the embedding relative to the original integrated analysis.

## 3. NF-kB scores — Fig. 5e

```bash
Rscript 03_gene_signature/01_NFkB_scoring_Fig5e.R
```

The first panel of `analysis/plots/immune-related_term_scores_separated.pdf` shows the canonical NF-kB signature at 0 and 2 h. Global plots and signature scores combine the endothelial and microglial subpopulations within each major cell type. Module scores depend on the cells used to select control genes.

## 4. Pseudobulk — Fig. 5f–g and Supplementary Fig. 12a–c

```bash
Rscript 04_pseudobulk/01_pseudobulk_edgeR.R
Rscript 04_pseudobulk/02_GSEA.R
Rscript 04_pseudobulk/03_GSEA_Fig5fg.R
Rscript 04_pseudobulk/04_GSEA_SuppFig12.R
```

Counts are aggregated by sample and original population label. The time-course analysis compares all six pairs of time points. The figures use 2 h versus 0 h for Endo, Mgc, Fibro, Macro and Mural. Plots in `analysis/plots/` show up to ten immune-related GO biological processes in each direction ordered by adjusted P value. Intermediate tables are under `analysis/DE_analysis/`.

## 5. Public microglial data — Supplementary Fig. 11b

```bash
bash 00_functions/bulk_PE_RNA.sh smartseq2
Rscript 05_public_data/01_SMARTseq2_SuppFig11b.R
```

The same paired-end workflow produces `data/Immunity/SMARTseq2/te/intergenicTE_locus.counts` for the eight listed libraries. Gene-only ranks are used for GO BP, CC and MF enrichment. Positive scores indicate enrichment at P6. The plot and tables are under `analysis/Immunity/SMARTseq2/`.

## Optional analyses

The `additional_analysis/` directory keeps selected exploratory P6 analyses separate from the figure workflow. These scripts may require the preceding R session or additional packages such as CellChat and clusterProfiler. The optional batch-adjusted bulk branch is exploratory. The shared helper tests coefficient 2, so inspect the design matrix before interpreting a model with covariates.

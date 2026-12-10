# Koala ncRNA analysis — PRJEB21505

Independent analysis of candidate noncoding RNAs and selected genomic-context genes in publicly available koala lymph-node RNA-seq data.

## Data and files

Raw sequencing data: [ENA PRJEB21505](https://www.ebi.ac.uk/ena/browser/view/PRJEB21505), ERR2014766–ERR2014794. Of 29 runs, 22 are included in the analysis according to the source sample annotation: ABC (8), AB (1), AC (1), A (6), N (6). N is the dataset-defined analysis group; it should not be interpreted as equivalent to a negative nested-PCR result. The seven unclassified runs are not analyzed.

- `Accessions and metadata(1).xlsx`: unchanged author-supplied source workbook, including the historical gene-symbol labeling error described below.
- `sample_metadata.csv`: accession-level metadata for all 29 runs, with the original fields, explicit analysis sample IDs, inclusion status and CPM denominator reconstructed from the supplied counts and CPM values. Raw/trimmed read numbers are metadata from the source workbook, not new fastp QC logs.
- `ncRNA_candidates.saf`: 11 genomic intervals for nine candidate ncRNAs, exported from the source workbook (sheet `Sheet3`); locus-specific identifiers and coordinates are preserved.
- `ncRNA_locus_counts.csv`: fractional locus-level counts for the 22 included samples (sheet `Sheet3 (4)`).
- `raw_counts_key_lncRNA.csv`: candidate-level fractional counts (sheet `Sheet3 (6)`).
- `target_ncRNAs_CPM.csv`: candidate-level CPM (sheet `final ncRNA_CPM`). The two loci of URS000063F033_38626 and URS000064027A_38626 are summed; sums were checked against the locus-level data.
- `selected_genes.tsv`: symbols and stable Ensembl IDs for the nine selected genes.
- `Key_genes_CPM_V2.csv`: unchanged author-supplied final nine-gene CPM matrix (22 samples), with FMR1 and FXR2 as distinct genes. The older source workbook contains eight genes and historically labels FMR1 as FXR2; the stable ID ENSPCIG00000022498 identifies FMR1. The newly supplied matrix supersedes that older gene expression table and includes FXR2 (ENSPCIG00000028979).
- `Complete code_DE analysis_expression bar plot_Spearman correlation.R`: author-supplied downstream analysis code, with minimal reproducibility edits (exact sample/group and gene-set validation, FDR heatmap as default, corrected comment, removal of redundant CSV export, added FMR1 scatterplot generated from matched samples, explicit UTF-8 BOM handling for the supplied gene CSV). Statistical tests and adjustment procedures are unchanged.
- `results/`: original author-supplied final DESeq2 ABC-versus-A, Wilcoxon and Spearman result tables. The DESeq2 V2 file was renamed to match the script output filename; all four tables retain their original contents. The historical name `gene_ABC_vs_A_Wilcoxon_BH.csv` is retained, although that table contains three contrasts.

## Read processing and quantification

The original workflow was described by the authors as follows (parameters are documented here; original upstream shell scripts and run logs were not supplied):

- fastp v1.3.6, default adapter trimming and quality filtering.
- HISAT2 v2.2.3, koala assembly phaCin_unsw_v4.1 (GCA_002099425.1), `--dta --rna-strandness RF -p 8`.
- SAMtools v1.24, coordinate sorting and indexing.
- featureCounts v2.1.1, Ensembl release 116 (`koala_phaCin_unsw_v4.1.116.gtf`), exons grouped by `gene_id`; strandedness checked using `-s 0`, `-s 1` and `-s 2`, with `-s 2` retained. Gene counting settings include `-t exon -g gene_id -s 2 -p -B -C`. Individual reads from paired-end libraries were counted (no `--countReadPairs`). Candidate ncRNA counting uses the supplied SAF intervals. Fractional counting settings were `-M --fraction -O`; both unique/unambiguous and fractional matrices were generated. The candidate counts retained here are labeled fractional in the source workbook.
- Candidate CPM = candidate count / total Ensembl gene-assigned counts for the sample × 1,000,000. The reconstructed denominators in `sample_metadata.csv` reproduce the supplied candidate CPM. The full transcriptome-wide count matrix and original per-run fastp, alignment and featureCounts QC reports were not supplied.

Reference annotation: [Ensembl release 116](https://ftp.ensembl.org/pub/release-116/). Reference and FASTQ files are not duplicated here.

## Running the downstream analysis

Use R with DESeq2, ashr, tidyverse, patchwork and svglite. Install dependencies if required:

```r
install.packages(c("BiocManager", "ashr", "tidyverse", "patchwork", "svglite"))
BiocManager::install("DESeq2")
```

From the repository root:

```sh
Rscript "Complete code_DE analysis_expression bar plot_Spearman correlation.R"
```

The script writes DESeq2 outputs to `DESeq2_results/` and expression/correlation tables and plots to `ncRNA_gene_analysis_results_V3/`. It records `sessionInfo()` in both directories. Add the actual session information from the original analysis environment when available; package versions have not been inferred.

DESeq2 rounds the fractional candidate counts to integers, fits `~ group` using the default DESeq2 normalization and dispersion estimation, applies Wald tests and ashr fold-change shrinkage. ABC versus A is the primary comparison; AB/AC contrasts are exploratory. Expression plots show log2(CPM + 1), group means and SEM where estimable. Two-sided Wilcoxon rank-sum tests compare ABC/A, ABC/N and A/N, with BH adjustment jointly across valid comparisons separately for the ncRNA and gene categories. Spearman correlations use untransformed CPM from the 22 matched samples; invariant features give undefined correlations. BH correction covers 72 valid correlations. Use the FDR heatmap for the manuscript; the nominal-p heatmap is exploratory. Pooled correlations do not establish regulatory interactions.

## Verification

All 72 estimable Spearman correlations (coefficients, nominal p-values and BH FDRs), all 27 gene Wilcoxon tests, and all 23 estimable ncRNA Wilcoxon tests (nominal p-values and BH FDRs) were independently recomputed from the supplied CPM matrices and matched the supplied results to numerical precision. Undefined tests also matched. The original result tables and final nine-gene CPM matrix are preserved unchanged. The R/DESeq2 workflow was not re-executed here, and original upstream QC reports and original session information were not supplied.

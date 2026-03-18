# ATAC-seq Heatmaps in R

This README explains how to generate strong ATAC-seq heatmaps in R. ATAC-seq heatmaps often look superficially similar to ChIP-seq heatmaps, but the biological interpretation is different: you are usually visualizing **chromatin accessibility**, not bound protein occupancy.

---

## 1. What ATAC-seq heatmaps are good for

ATAC-seq heatmaps are especially useful for showing:

1. **accessibility around TSS or regulatory elements**
2. **sample or cluster differences across consensus peaks**
3. **motif activity patterns using chromVAR-style deviation scores**
4. **accessibility programs linked to cell type, treatment, or lineage state**

Depending on the question, the “rows” can be:
- genomic regions,
- consensus peaks,
- motifs,
- cell groups or pseudobulk samples.

---

## 2. Three common ATAC-seq heatmap styles

### A. TSS-centered accessibility heatmap
Rows are genes / TSS windows and columns are bins around TSS.

### B. Peak-by-sample accessibility heatmap
Rows are consensus peaks and columns are samples or pseudobulks.

### C. Motif deviation heatmap
Rows are motifs and columns are samples or cell groups.  
This is especially useful with `chromVAR`.

---

## 3. Recommended R packages

A strong package set is:

- `GenomicRanges` and `rtracklayer` for genomic intervals and tracks
- `EnrichedHeatmap` + `ComplexHeatmap` for signal-over-region plots
- `chromVAR` for motif deviation scores
- `motifmatchr` and motif databases (such as JASPAR-backed workflows) for motif annotations
- `SummarizedExperiment` for storing matrices cleanly

If you are doing bulk ATAC-seq, a peak-by-sample heatmap can be handled similarly to ChIP-seq.  
If you are doing single-cell ATAC-seq, it is often better to pseudobulk first or show heatmaps over grouped cells.

---

## 4. Example figure: TSS accessibility heatmap

![ATAC-seq TSS accessibility heatmap](./figures/atacseq_tss_accessibility_heatmap.png)

**What this figure is showing:**  
Accessibility centered on TSSs across a fixed window. Rows are regions, columns are bins, and the center corresponds to the TSS.

This heatmap is useful for:
- general accessibility profiling
- comparing promoter openness
- showing that a subset of genes has strong promoter accessibility
- QC-style summaries when paired with TSS enrichment metrics

---

## 5. Example figure: motif deviation heatmap

![ATAC-seq motif deviation heatmap](./figures/atacseq_motif_deviation_heatmap.png)

This style summarizes **motif-associated accessibility variation** rather than raw peak intensity.

It is one of the most interpretable heatmaps for lineage/state analysis because it can reveal motif programs such as:

- erythroid factors
- myeloid factors
- lymphoid factors
- stress/inflammatory motifs
- architectural factors like CTCF

---

## 6. What matrix should go into an ATAC-seq heatmap?

### For accessibility-over-region heatmaps
Use:
- a normalized accessibility track or insertion signal,
- a region set (TSS, enhancers, peaks, motif-centered windows),
- a binned representation across the region.

### For peak-by-sample heatmaps
Use:
- a consensus peak set,
- counts or accessibility scores,
- normalization appropriate for the assay,
- optional row scaling.

### For motif heatmaps
Use:
- chromVAR deviation Z-scores or deviations,
- grouped cells / pseudobulks / bulk samples,
- motifs filtered to the most variable or biologically relevant subset.

---

## 7. Example workflow: ATAC signal around TSS with EnrichedHeatmap

```r
# BiocManager::install(c(
#   "GenomicRanges", "rtracklayer", "EnrichedHeatmap",
#   "ComplexHeatmap", "circlize"
# ))

library(GenomicRanges)
library(rtracklayer)
library(EnrichedHeatmap)
library(ComplexHeatmap)
library(circlize)

# Accessibility signal track (for example from normalized insertion coverage)
bw <- import("atac_signal.bigWig", as = "GRanges")

# tss_gr should be a GRanges object centered on TSSs
# for example built from a TxDb or EnsDb annotation

mat <- normalizeToMatrix(
  signal = bw,
  target = tss_gr,
  value_column = "score",
  extend = 2000,
  w = 25,
  mean_mode = "absolute",
  empty_value = 0
)

EnrichedHeatmap(
  mat,
  name = "accessibility",
  column_title = "ATAC-seq accessibility around TSS",
  top_annotation = HeatmapAnnotation(
    profile = anno_enriched(gp = gpar(col = "black"))
  ),
  col = colorRamp2(c(0, 0.8, 2), c("white", "#91CF60", "#1A9850"))
)
```

---

## 8. Example workflow: peak-by-sample accessibility heatmap

```r
library(ComplexHeatmap)
library(circlize)

# peak_counts: peaks x samples matrix
# sample_anno: metadata table for columns

mat <- log2(peak_counts + 1)

# keep only the most informative peaks
peak_var <- apply(mat, 1, var)
top_idx <- order(peak_var, decreasing = TRUE)[1:2000]
mat_top <- mat[top_idx, ]

mat_z <- t(scale(t(mat_top)))
mat_z[mat_z >  2.5] <-  2.5
mat_z[mat_z < -2.5] <- -2.5

ha <- HeatmapAnnotation(
  condition = sample_anno$condition,
  lineage   = sample_anno$lineage
)

Heatmap(
  mat_z,
  name = "z-score",
  top_annotation = ha,
  show_row_names = FALSE,
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  column_title = "Accessibility across consensus peaks",
  col = colorRamp2(c(-2.5, 0, 2.5), c("#2166AC", "white", "#B2182B"))
)
```

This is good for bulk ATAC-seq or pseudobulked scATAC-seq samples.

---

## 9. Example workflow: motif deviation heatmap with chromVAR

```r
# BiocManager::install(c("chromVAR", "SummarizedExperiment", "ComplexHeatmap", "circlize"))
library(chromVAR)
library(ComplexHeatmap)
library(circlize)

# dev is a chromVAR deviations object
# rowData(dev) should contain motif names
# colData(dev) can contain sample or group labels

z <- deviationScores(dev)
z_mat <- assay(z)

# keep the most variable motifs
motif_var <- apply(z_mat, 1, var)
top_idx <- order(motif_var, decreasing = TRUE)[1:50]
z_top <- z_mat[top_idx, ]

Heatmap(
  z_top,
  name = "motif z",
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  show_row_names = TRUE,
  show_column_names = TRUE,
  column_title = "chromVAR motif deviations",
  col = colorRamp2(c(-2, 0, 2), c("#2166AC", "white", "#B2182B"))
)
```

---

## 10. Bulk ATAC-seq versus single-cell ATAC-seq

### Bulk ATAC-seq
The natural heatmaps are:
- TSS accessibility over regions
- peak-by-sample matrices
- motif heatmaps across bulk samples

### Single-cell ATAC-seq
Direct cell-by-peak heatmaps are usually too sparse and too large to be useful. Better options are:
- pseudobulk by cluster
- average accessibility by cell type
- chromVAR deviation heatmaps across clusters
- heatmaps of differentially accessible peak modules

This distinction matters. A plot that works for bulk data may be nearly unreadable for single-cell data.

---

## 11. How to choose peaks or motifs for display

### Good choices
- top variable peaks
- differentially accessible peaks
- peaks linked to marker genes
- motifs with the strongest variance or strongest biology

### Avoid
- dumping all peaks into one figure
- showing motifs with almost no variation
- mixing region sets defined under different genome builds without care

---

## 12. Common mistakes

### Mistake 1: confusing accessibility with expression
Accessible promoters often correlate with expression, but they are not the same measurement.

### Mistake 2: plotting sparse single-cell matrices directly
This usually creates noisy blocks rather than interpretable structure.

### Mistake 3: ignoring Tn5/bias-related preprocessing issues
Garbage in, garbage out still applies.

### Mistake 4: using accessibility values with no normalization story
The figure caption should say what the values represent.

### Mistake 5: over-interpreting motif heatmaps
chromVAR-style motif deviations are powerful summaries, but they are still indirect evidence of TF activity.

---

## 13. Good defaults for ATAC-seq heatmaps

### For TSS-centered plots
- window: 1-2 kb up/down for focused promoter views
- bin width: 10-50 bp depending on resolution and noise
- row sorting by central accessibility or average signal
- show average profile if possible

### For peak-by-sample plots
- consensus peaks only
- log2(count + 1) or normalized scores
- keep most variable peaks
- row-scale for display

### For motif heatmaps
- use deviation Z-scores
- keep variable motifs
- aggregate cells into groups if the data are sparse

---

## 14. Recommended figure caption style

> Heatmap of normalized ATAC-seq accessibility centered on transcription start sites across a 4 kb window (-2 kb to +2 kb). Rows represent genes sorted by accessibility at the TSS center, and columns represent genomic bins.

For motif heatmaps:

> Heatmap of chromVAR deviation Z-scores across grouped ATAC-seq samples. Rows represent motifs and columns represent samples. Positive values indicate relatively increased accessibility among peaks containing the motif.

---

## 15. References and package docs

- chromVAR vignette: https://www.bioconductor.org/packages/release/bioc/vignettes/chromVAR/inst/doc/Introduction.html
- chromVAR applications: https://greenleaflab.github.io/chromVAR/articles/Articles/Applications.html
- EnrichedHeatmap package: https://bioconductor.org/packages/release/bioc/html/EnrichedHeatmap.html
- ComplexHeatmap package: https://bioconductor.org/packages/release/bioc/html/ComplexHeatmap.html

---

## 16. One-sentence rule of thumb

For ATAC-seq, the clearest heatmaps usually come from **well-defined region sets or motif summaries, with sparse single-cell data aggregated before plotting**.

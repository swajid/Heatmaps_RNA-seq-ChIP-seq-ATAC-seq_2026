# RNA-seq Heatmaps in R

This README shows how to generate useful, publication-style RNA-seq heatmaps in R. The focus is not just on *drawing* a heatmap, but on choosing the right matrix, scaling strategy, and annotation so the figure answers a real biological question.

---

## 1. What RNA-seq heatmaps are good for

RNA-seq heatmaps are most useful when you want to show one of these:

1. **sample relationships**  
   Are replicates clustering together? Is there a batch effect? Is one sample an outlier?

2. **expression programs**  
   Which genes rise or fall together across conditions, time points, or subtypes?

3. **marker-driven interpretation**  
   Do known markers support the biological story suggested by the differential expression analysis?

4. **pathway-scale summaries**  
   Are interferon genes, cell-cycle genes, EMT genes, or immune genes coherently changing?

A heatmap is almost never the first plot to make from raw counts. It becomes informative **after normalization and transformation**.

---

## 2. Recommended R packages

A strong default stack is:

- `DESeq2` for normalization and variance-stabilizing transformation
- `ComplexHeatmap` for flexible, publication-grade heatmaps
- `circlize` for color mapping
- `matrixStats` for selecting variable genes
- `RColorBrewer` or custom palettes for readable color scales

If you want a very quick heatmap, `pheatmap` is fine, but `ComplexHeatmap` scales better once you need annotations, row splits, column splits, or multiple linked heatmaps.

---

## 3. What matrix should go into the heatmap?

### Best practice
Use a transformed matrix such as:

- `vst(dds)` or `varianceStabilizingTransformation(dds)`
- `rlog(dds)` for smaller datasets
- log-transformed TPM/CPM only when that is the established convention in your workflow

### Avoid
- raw counts directly in a heatmap
- mixing genes with huge count differences and no transformation
- plotting every gene in the experiment

### Typical choices
- top 50-500 most variable genes
- statistically significant DE genes
- genes from a biologically coherent pathway
- curated marker panels

---

## 4. Example figure: top variable genes

![RNA-seq variable gene heatmap](./figures/rnaseq_top_variable_genes_heatmap.png)

**What this figure is showing:**  
A row-scaled heatmap of the most variable genes. Samples are annotated by condition and batch. This is the classic figure for showing whether transcriptional programs separate the biological groups of interest.

**Interpretation tips:**
- row scaling emphasizes *pattern* rather than absolute abundance
- if samples cluster by batch instead of condition, fix design/QC first
- if only a handful of samples drive the pattern, inspect outliers before publishing

---

## 5. Example figure: sample-to-sample distance heatmap

![RNA-seq sample distance heatmap](./figures/rnaseq_sample_distance_heatmap.png)

This is often one of the most useful RNA-seq heatmaps because it answers a simple QC question:  
**Which samples are globally similar to each other?**

A sample-distance heatmap is excellent for:

- replicate QC
- detecting lane/library failures
- spotting mislabeled samples
- diagnosing large batch effects

---

## 6. End-to-end example in R with DESeq2 + ComplexHeatmap

```r
# install.packages("BiocManager")
# BiocManager::install(c("DESeq2", "ComplexHeatmap", "circlize", "matrixStats"))

library(DESeq2)
library(ComplexHeatmap)
library(circlize)
library(matrixStats)

# counts: genes x samples integer matrix
# coldata: sample metadata with rows matching columns of counts
# rownames(coldata) should match colnames(counts)

dds <- DESeqDataSetFromMatrix(
  countData = counts,
  colData   = coldata,
  design    = ~ batch + condition
)

# keep genes with minimal evidence of expression
keep <- rowSums(counts(dds) >= 10) >= 3
dds <- dds[keep, ]

dds <- DESeq(dds)

vsd <- vst(dds, blind = FALSE)
mat <- assay(vsd)

# select top variable genes
rv <- rowVars(mat)
top_idx <- order(rv, decreasing = TRUE)[1:50]
mat_top <- mat[top_idx, ]

# row-scale so each gene highlights relative pattern across samples
mat_z <- t(scale(t(mat_top)))

# optional: cap extreme values for cleaner colors
mat_z[mat_z >  2.5] <-  2.5
mat_z[mat_z < -2.5] <- -2.5

ha <- HeatmapAnnotation(
  condition = coldata$condition,
  batch     = coldata$batch
)

Heatmap(
  mat_z,
  name = "z-score",
  top_annotation = ha,
  show_row_names = TRUE,
  show_column_names = TRUE,
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  column_title = "Top variable genes",
  row_title = "Genes",
  col = colorRamp2(c(-2.5, 0, 2.5), c("#2166AC", "white", "#B2182B"))
)
```

---

## 7. Sample-to-sample distance heatmap in R

```r
library(ComplexHeatmap)
library(circlize)

sample_dists <- dist(t(assay(vsd)))
sample_dists_mat <- as.matrix(sample_dists)

Heatmap(
  sample_dists_mat,
  name = "distance",
  row_names_side = "left",
  column_title = "Sample-to-sample distance",
  col = colorRamp2(
    c(min(sample_dists_mat), median(sample_dists_mat), max(sample_dists_mat)),
    c("white", "#74ADD1", "#313695")
  )
)
```

---

## 8. A pathway or marker-panel heatmap

Sometimes the best RNA-seq heatmap is **not** the top variable genes. A cleaner figure is often a curated set of genes such as:

- interferon response genes
- epithelial/mesenchymal markers
- T-cell exhaustion markers
- cell-cycle genes
- lineage markers
- cytokines / chemokines

Example:

```r
marker_genes <- c("EPCAM", "KRT8", "KRT18", "VIM", "ZEB1", "CD274", "CXCL9", "CXCL10")
marker_genes <- intersect(marker_genes, rownames(mat))

mat_markers <- mat[marker_genes, , drop = FALSE]
mat_markers_z <- t(scale(t(mat_markers)))

Heatmap(
  mat_markers_z,
  name = "z-score",
  top_annotation = ha,
  cluster_rows = FALSE,
  cluster_columns = TRUE,
  show_row_names = TRUE,
  column_title = "Marker panel heatmap"
)
```

This style is particularly good when you already know the biological story and want to support it with an interpretable panel.

---

## 9. Good defaults for RNA-seq heatmaps

### For exploratory analysis
- 50-200 variable genes
- clustering on both rows and columns
- row scaling
- sample annotations for condition, batch, sex, patient, time point

### For manuscript figures
- fewer genes, stronger story
- curated markers or leading-edge genes
- consistent sample ordering
- simplified annotations
- legible row labels

### For large cohorts
- hide most row names
- predefine column order by subtype or metadata
- split columns by cohort / disease class / treatment arm

---

## 10. Common mistakes

### Mistake 1: using raw counts
Raw counts are dominated by mean-variance dependence and sequencing depth. Transform first.

### Mistake 2: plotting too many genes
A heatmap with 15,000 genes is not informative. Select a principled subset.

### Mistake 3: forgetting metadata annotations
Without condition, batch, or subtype bars, the viewer has to guess what the columns mean.

### Mistake 4: over-interpreting clustering
Heatmaps are descriptive, not formal statistical proof.

### Mistake 5: mixing normalized values from incompatible pipelines
Build the matrix from one coherent preprocessing workflow.

---

## 11. How to decide between row scaling and absolute expression

### Use row scaling when:
- you want to compare *patterns* across samples
- genes have very different baseline abundances
- your goal is to show co-regulated programs

### Use unscaled transformed values when:
- you want to preserve magnitude differences
- you are comparing a smaller, interpretable gene panel
- absolute expression level matters biologically

A useful compromise is to show:
1. a row-scaled heatmap for pattern recognition, and  
2. a small boxplot or violin plot for one or two key genes to preserve magnitude.

---

## 12. Recommended figure caption style

> Heatmap of the top 50 most variable genes from variance-stabilized RNA-seq counts. Values were row-wise z-scored across samples. Columns represent samples and rows represent genes. Samples are annotated by condition and batch. Both rows and columns were hierarchically clustered using Euclidean distance.

---

## 13. Minimal checklist before exporting a figure

- transformed matrix used
- low-count genes filtered
- annotations verified
- color scale interpretable
- row labels readable
- no accidental sample mis-ordering
- caption states transformation and scaling

---

## 14. References and package docs

- DESeq2 vignette: https://bioconductor.org/packages/devel/bioc/vignettes/DESeq2/inst/doc/DESeq2.html
- ComplexHeatmap package: https://bioconductor.org/packages/release/bioc/html/ComplexHeatmap.html
- ComplexHeatmap book / FAQ: https://www.bioconductor.org/packages/release/bioc/vignettes/ComplexHeatmap/inst/doc/most_probably_asked_questions.html

---

## 15. One-sentence rule of thumb

For RNA-seq, the most defensible heatmap is usually a **variance-stabilized, well-annotated, row-scaled matrix of a principled subset of genes**.

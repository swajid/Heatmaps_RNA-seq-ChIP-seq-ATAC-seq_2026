# ChIP-seq Heatmaps in R

This README focuses on how to generate biologically meaningful heatmaps for ChIP-seq in R. ChIP-seq heatmaps are different from RNA-seq heatmaps because the most informative matrix is often **genomic signal around a set of anchor regions** rather than a gene-by-sample expression matrix.

---

## 1. What ChIP-seq heatmaps are good for

ChIP-seq heatmaps usually answer questions like:

1. **Where is the mark or factor enriched?**  
   For example, around TSSs, enhancers, peak summits, or differential peaks.

2. **How broad or focal is the signal?**  
   Histone marks such as H3K27ac and H3K4me3 often have characteristic shapes.

3. **How do samples compare across a consensus peak set?**  
   This is useful for differential binding or condition-specific occupancy.

4. **Do subsets of regions show distinct occupancy patterns?**  
   For example, promoter-proximal versus distal regulatory regions.

---

## 2. Two common types of ChIP-seq heatmaps

### A. Signal-over-region heatmap
Rows are genomic regions and columns are bins around an anchor point, such as:

- TSS
- peak summit
- enhancer midpoint
- motif instance

This is the classic **enrichment heatmap**.

### B. Peak-by-sample heatmap
Rows are consensus peaks and columns are samples.  
Each entry is usually a normalized count, score, or occupancy estimate.

Both are useful, and they answer different questions.

---

## 3. Recommended R packages

A good default stack is:

- `GenomicRanges` for genomic intervals
- `rtracklayer` for importing BED/bigWig
- `EnrichedHeatmap` for signal-over-region heatmaps
- `ComplexHeatmap` for flexible plotting
- `ChIPseeker` for annotation-centered summaries
- `DiffBind` if you are building a peak-by-sample differential binding matrix

---

## 4. Example figure: enrichment around TSS

![ChIP-seq TSS enrichment heatmap](./figures/chipseq_tss_enrichment_heatmap.png)

**What this figure is showing:**  
Rows are genes (or target regions), columns are bins spanning -3 kb to +3 kb around the transcription start site, and color represents normalized ChIP signal.

This is ideal for marks like:

- H3K4me3
- H3K27ac
- H3K27me3
- Pol II
- many transcription factors, depending on the anchoring strategy

**What to look for:**
- a narrow focal peak at the center
- broad domains versus sharp summits
- subsets of regions with stronger signal
- signal asymmetry relative to the anchor point

---

## 5. Example figure: peak-by-sample occupancy matrix

![ChIP-seq peak-by-sample heatmap](./figures/chipseq_peak_by_sample_heatmap.png)

This version is closer to an RNA-seq-style matrix heatmap, but the rows are peaks instead of genes.

Use this when you want to show:

- sample clustering based on occupancy
- condition-specific gain/loss of peaks
- differential binding programs
- replicate reproducibility

---

## 6. What matrix should you build?

### For an enrichment heatmap
You need:

- a **signal track** (often bigWig)
- a **target region set** (for example promoters, TSSs, summit-centered peaks, enhancers)
- a binning strategy across upstream / body / downstream windows

### For a peak-by-sample heatmap
You need:

- a consensus peak set
- a count or score matrix
- normalization that makes samples comparable
- optional row scaling

---

## 7. Example workflow: bigWig signal around TSS with EnrichedHeatmap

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

# 1) Import signal track
bw <- import("chip_signal.bigWig", as = "GRanges")

# 2) Define target regions (example: promoter-centered windows)
# txdb + genes could come from TxDb.*, EnsDb.*, or your own annotations
# promoters_gr should be a GRanges object centered on TSSs

# Example:
# promoters_gr <- promoters(genes(txdb), upstream = 3000, downstream = 3000)

# 3) Convert signal-over-region to a matrix
mat <- normalizeToMatrix(
  signal = bw,
  target = promoters_gr,
  value_column = "score",
  extend = 3000,
  mean_mode = "absolute",
  w = 50,
  empty_value = 0
)

# 4) Plot enriched heatmap
EnrichedHeatmap(
  mat,
  name = "signal",
  column_title = "ChIP-seq signal around TSS",
  top_annotation = HeatmapAnnotation(
    enrichment = anno_enriched(gp = gpar(col = "black"))
  ),
  col = colorRamp2(c(0, 1, 2.5), c("white", "#FDB863", "#B2182B"))
)
```

---

## 8. Example workflow: ChIPseeker around TSS

If your goal is a fast annotation-centered summary around TSS, `ChIPseeker` is a good option.

```r
# BiocManager::install(c("ChIPseeker", "TxDb.Hsapiens.UCSC.hg38.knownGene"))
library(ChIPseeker)
library(TxDb.Hsapiens.UCSC.hg38.knownGene)

peak <- readPeakFile("peaks.bed")
txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene

tagMatrix <- getTagMatrix(
  peak,
  TxDb = txdb,
  upstream = 3000,
  downstream = 3000,
  type = "start_site"
)

tagHeatmap(tagMatrix, xlim = c(-3000, 3000), color = "red")
plotAvgProf(tagMatrix, xlim = c(-3000, 3000), conf = 0.95)
```

This is a convenient route when you want both:
- a heatmap of tag enrichment, and
- an average profile plot above or beside it.

---

## 9. Example workflow: peak-by-sample matrix with DiffBind-like logic

```r
# counts_mat: peaks x samples matrix
# sample_anno: data.frame with sample-level metadata

library(ComplexHeatmap)
library(circlize)

# log-transform for readability
mat <- log2(counts_mat + 1)

# keep the most variable peaks
peak_var <- apply(mat, 1, var)
top_idx <- order(peak_var, decreasing = TRUE)[1:1000]
mat_top <- mat[top_idx, ]

# row scaling emphasizes relative occupancy patterns
mat_z <- t(scale(t(mat_top)))
mat_z[mat_z >  2.5] <-  2.5
mat_z[mat_z < -2.5] <- -2.5

ha <- HeatmapAnnotation(
  condition = sample_anno$condition,
  mark = sample_anno$mark
)

Heatmap(
  mat_z,
  name = "z-score",
  top_annotation = ha,
  show_row_names = FALSE,
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  column_title = "Consensus peak occupancy heatmap",
  col = colorRamp2(c(-2.5, 0, 2.5), c("#2166AC", "white", "#B2182B"))
)
```

---

## 10. How to choose anchor regions

The best ChIP-seq heatmap often depends on **what you anchor to**.

### Good anchors for histone marks
- TSS
- promoter centers
- enhancer centers
- differential peak summits

### Good anchors for transcription factors
- motif instances
- peak summits
- target gene TSS (if linking occupancy to transcription)

### Rule of thumb
If you expect a narrow, positional signal, use **peak summits** or **motif centers**.  
If you expect functional interpretation at the gene level, use **TSS/promoters**.

---

## 11. Sorting rows: an underrated decision

Row sorting changes the visual story dramatically.

Common choices:
- sort by mean signal
- sort by central-bin intensity
- sort by cluster membership
- sort by associated RNA-seq fold change
- sort by promoter vs enhancer label

This is not cosmetic. It controls which patterns become visible.

---

## 12. Common mistakes

### Mistake 1: using an unprincipled region set
A heatmap is only as meaningful as the anchors you choose.

### Mistake 2: mixing incompatible signal tracks
Do not compare tracks with different normalization conventions without care.

### Mistake 3: using bins that are too coarse
Narrow TF peaks can disappear if bins are too wide.

### Mistake 4: ignoring replicate structure
Peak-by-sample heatmaps should still reflect replicate QC and experimental design.

### Mistake 5: over-smoothing
Too much smoothing can erase the very shape differences you want to show.

---

## 13. Good defaults for ChIP-seq heatmaps

### Enrichment heatmap defaults
- extend: 2-5 kb around anchor
- bin width: 25-100 bp depending on mark/factor
- rows sorted by mean or central signal
- add an average profile (`anno_enriched`) when possible

### Peak-by-sample matrix defaults
- consensus peaks only
- log2(count + 1) or normalized occupancy
- filter low-information peaks
- row-scale for pattern display
- annotate samples clearly

---

## 14. Recommended figure caption style

> Heatmap of normalized ChIP-seq signal centered on transcription start sites (TSSs), shown across a 6 kb window (-3 kb to +3 kb). Rows represent genes sorted by mean signal intensity, and columns represent genomic bins. The top trace shows the average enrichment profile across all regions.

For a peak-by-sample matrix:

> Heatmap of row-scaled ChIP-seq occupancy across consensus peaks. Rows represent peaks and columns represent samples. Samples are annotated by assay and condition.

---

## 15. References and package docs

- ChIPseeker vignette: https://bioconductor.org/packages/release/bioc/vignettes/ChIPseeker/inst/doc/ChIPseeker.html
- EnrichedHeatmap package: https://bioconductor.org/packages/release/bioc/html/EnrichedHeatmap.html
- EnrichedHeatmap intro: https://jokergoo.github.io/EnrichedHeatmap/articles/EnrichedHeatmap_intro.html
- DiffBind package: https://bioconductor.posit.co/packages/3.20/bioc/html/DiffBind.html
- ComplexHeatmap package: https://bioconductor.org/packages/release/bioc/html/ComplexHeatmap.html

---

## 16. One-sentence rule of thumb

For ChIP-seq, the most informative heatmap is usually a **signal-over-region matrix anchored on biologically meaningful loci, with row sorting chosen to expose occupancy structure**.

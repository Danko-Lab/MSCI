setwd("/local/workdir/bl588/MSCI/hormad1/")

library(GenomicRanges)
library(rtracklayer)
library(EnrichedHeatmap) # https://jokergoo.github.io/EnrichedHeatmap/articles/EnrichedHeatmap_intro.html
library(ComplexHeatmap)
library(circlize)
library(grid)

bed <- import("/workdir/bl588/MSCI/hormad1/Mus_musculus.GRCm38.102_activeTranscripts_LZ_proteinCodingGenes_BED6plus_autosomes_260902.bed")
bed_2 <- import("/workdir/bl588/MSCI/hormad1/Mus_musculus.GRCm38.102_activeTranscripts_LZ_proteinCodingGenes_BED6plus_X_260902.bed")
bw <- import("GSM8163557_B_WT_H1.subKO.bw")

bed
bed_2
bw

seqlevels(bed)
seqlevels(bed_2)
seqlevels(bw)

seqlevelsStyle(bed)
seqlevelsStyle(bed_2)
seqlevelsStyle(bw)

seqlevelsStyle(bed) <- "UCSC"
seqlevelsStyle(bed_2) <- "UCSC"

seqlevels(bed)
seqlevels(bed_2)
seqlevels(bw)

# Generate TSS coordinates 

# Creates a 1-bp TSS while respecting transcript strand
tss <- promoters(
  bed,
  upstream = 0,
  downstream = 1
)
tss

tss_2 <- promoters(
  bed_2,
  upstream = 0,
  downstream = 1
)
tss_2

# Generate HORMAD1 signal matrix 
# +/- 1 kb around TSS, 10-bp bins

mat <- normalizeToMatrix(
  signal = bw,
  target = tss,
  value_column = "score", # Use the "score" metadata column of bw as the signal value
  extend = 1000,
  mean_mode = "weighted", 
  w = 1, # bin size in bp,
  background = 0
)

mat_2 <- normalizeToMatrix(
  signal = bw,
  target = tss_2,
  value_column = "score",
  extend = 1000,
  mean_mode = "weighted",
  w = 1,
  background = 0
)

# EnrichedHeatmap(mat, name = "HORMAD1")
# EnrichedHeatmap(mat_2, name = "HORMAD1")

# Adjust y-axis range and color scale

## Common color scale
all_values <- c(as.vector(mat), as.vector(mat_2))

col_fun <- colorRamp2(
  c(
    0,
    quantile(all_values, 0.5, na.rm = TRUE),
    quantile(all_values, 0.99, na.rm = TRUE)
  ),
  c("white", "white", "darkgreen")
)

## Common y-axis range for metaplot
profile_1 <- colMeans(mat, na.rm = TRUE)
profile_2 <- colMeans(mat_2, na.rm = TRUE)

ylim_common <- c(
  0,
  max(c(profile_1+0.01, profile_2), na.rm = TRUE)
)

## Plot
pdf("metaplot_HORMAD1signal_260914.pdf", width = 2.5, height = 3.5)

EnrichedHeatmap(
  mat,
  name = "HORMAD1",
  col = col_fun,
  axis_name = c("-1 kb", "TSS", "+1 kb"),
  top_annotation = HeatmapAnnotation(
    enriched = anno_enriched(
      ylim = ylim_common,
      gp = gpar(col = "darkgreen")
    )
  )
)

EnrichedHeatmap(
  mat_2,
  name = "HORMAD1",
  col = col_fun,
  axis_name = c("-1 kb", "TSS", "+1 kb"),
  top_annotation = HeatmapAnnotation(
    enriched = anno_enriched(
      ylim = ylim_common,
      gp = gpar(col = "darkgreen")
    )
  )
)

dev.off()

# 여기까지 완료. Autosome과 X로 나눈 플랏도 만들면 끝!

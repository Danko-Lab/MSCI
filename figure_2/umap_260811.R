##### Script for generating the final version of UMAP for the paper #####

setwd("/workdir/bl588/MSCI/figure/figure.2")
#library(Seurat)
library(ggplot2)

# Prepare materials (subset the meta-data) -------------------------------------

# Load meta-data
#load("/workdir/bl588/MSCI/figure/figure.2/ref.query_gc_250922_2.Rda")
#meta.data <- ref.query_gc@meta.data
#save(meta.data, file = "/workdir/bl588/MSCI/figure/figure.2/meta.data_260319.Rda")
load("/workdir/bl588/MSCI/figure/figure.2/meta.data_260319.Rda")
colnames(meta.data)
unique(meta.data$genotype)
unique(meta.data$condition)
unique(meta.data$cell.type_res2.5)
unique(meta.data$project)

# Prepare metadata for Merged WT
meta.data_merged.wt <- meta.data[meta.data[, "condition"] %in% c("Ref", "WT"), ]
meta.data_merged.wt_gc <- meta.data_merged.wt[meta.data_merged.wt[, "cell.type_res2.5"] %in% c("Spermatogonia", 
                                                                                               "Pre-leptotene/leptotene spermatocytes", 
                                                                                               "Zygotene spermatocytes",
                                                                                               "Pachytene spermatocytes", 
                                                                                               "Spermatids", 
                                                                                               "Spermatozoa"), ]
save(meta.data_merged.wt_gc, file = "/workdir/bl588/MSCI/figure/figure.2/meta.data_merged.wt_gc_260319.Rda")

### Sanity check: Whether cell IDs are changed before VS after using raw count matrix ----------
# load("/local/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/cellID_ref_260811.Rda") # These are cells in merged.wt_ref used before & after using raw count matrix, which are exatly identical.
# load("/local/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/cellID_spo11WT_260811.Rda") # These are cells used in merged.wt_spo11 before & after using raw count matrix, which are exatly identical.
# load("/local/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/cellID_hormad1WT_260812.Rda") # These are cells in merged.wt_hormad1 used before & after using raw count matrix, which are exatly identical.
# load("/local/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/cellID_topbp1WT_260812.Rda") # These are cells used in merged.wt_topbp1 before & after using raw count matrix, which are exatly identical.
# head(cellID_ref)
# head(cellID_spo11WT)
# head(cellID_hormad1WT)
# head(cellID_topbp1WT)
# cellID_all <- c(
#   cellID_ref,
#   cellID_spo11WT,
#   cellID_hormad1WT,
#   cellID_topbp1WT
# )
# identical(rownames(meta.data_merged.wt), cellID_all) # Returns TRUE
# meta.data_merged.wt_gc_2 <- meta.data_merged.wt[meta.data_merged.wt[, "cell.type_res2.5"] %in% c("Spermatogonia", 
#                                                                                          "Pre-leptotene/leptotene spermatocytes", 
#                                                                                          "Zygotene spermatocytes",
#                                                                                          "Pachytene spermatocytes", 
#                                                                                          "Spermatids", 
#                                                                                          "Spermatozoa"), ]
# identical(rownames(meta.data_merged.wt_gc_2), rownames(meta.data_merged.wt_gc)) # Returns TRUE
### ----------------------------------------------------------------------------

# Prepare metadata for HORMAD1 dataset

### Sanity check: Whether cell IDs are changed before VS after using raw count matrix ----------
# meta.data_hormad1 <- meta.data[meta.data[, "genotype"] %in% c("Hormad1+/+", "Hormad1-/-"), ]
# unique(meta.data_hormad1$genotype) # Returns "Hormad1+/+" "Hormad1-/-"
# unique(meta.data_hormad1$project) # Returns "HORMAD1"
# load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/cellID_hormad1WT_260812.Rda")
# load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/cellID_hormad1KO_260812.Rda")
# cellID_hormad1 <- c(cellID_hormad1WT, cellID_hormad1KO)
# identical(rownames(meta.data_hormad1), cellID_hormad1) # Returns TRUE
# meta.data_hormad1_gc <- meta.data_hormad1[meta.data_hormad1[, "cell.type_res2.5"] %in% c("Spermatogonia", 
#                                                                  "Pre-leptotene/leptotene spermatocytes", 
#                                                                  "Zygotene spermatocytes",
#                                                                  "Pachytene spermatocytes", 
#                                                                  "Spermatids", 
#                                                                  "Spermatozoa"), ]
# load("/workdir/bl588/MSCI/figure/figure.2/meta.data_gc_hormad1_hormad1KO_260323.Rda")
# identical(rownames(meta.data_hormad1_gc), rownames(meta.data_gc_hormad1_hormad1KO)) # Returns TRUE
### ----------------------------------------------------------------------------

meta.data_gc <- meta.data[meta.data[, "cell.type_res2.5"] %in% c("Spermatogonia", 
                                                                 "Pre-leptotene/leptotene spermatocytes", 
                                                                 "Zygotene spermatocytes",
                                                                 "Pachytene spermatocytes", 
                                                                 "Spermatids", 
                                                                 "Spermatozoa"), ]
meta.data_gc_hormad1 <- meta.data_gc[meta.data_gc[, "project"] %in% "HORMAD1", ]
unique(meta.data_gc_hormad1$genotype)
save(meta.data_gc_hormad1, file = "/workdir/bl588/MSCI/figure/figure.2/meta.data_gc_hormad1_260319.Rda")

# Prepare metadata for SPO11 dataset

### Sanity check: Whether cell IDs are changed before VS after using raw count matrix ----------
# meta.data_spo11 <- meta.data[meta.data[, "genotype"] %in% c("Spo11+/+", "Spo11+/-"), ]
# unique(meta.data_spo11$genotype) # Returns "Spo11+/+" "Spo11+/-"
# unique(meta.data_spo11$project) # Returns "SPO11"
# load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/cellID_spo11WT_260811.Rda")
# load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/cellID_spo11KO_260812.Rda")
# cellID_spo11 <- c(cellID_spo11WT, cellID_spo11KO)
# identical(rownames(meta.data_spo11), cellID_spo11) # Returns TRUE
# meta.data_spo11_gc <- meta.data_spo11[meta.data_spo11[, "cell.type_res2.5"] %in% c("Spermatogonia", 
#                                                                                          "Pre-leptotene/leptotene spermatocytes", 
#                                                                                          "Zygotene spermatocytes",
#                                                                                          "Pachytene spermatocytes", 
#                                                                                          "Spermatids", 
#                                                                                          "Spermatozoa"), ]
# load("/workdir/bl588/MSCI/figure/figure.2/meta.data_gc_spo11_260319.Rda")
# identical(rownames(meta.data_spo11_gc), rownames(meta.data_gc_spo11)) # Returns TRUE
### ----------------------------------------------------------------------------

meta.data_gc_spo11 <- meta.data_gc[meta.data_gc[, "project"] %in% "SPO11", ]
unique(meta.data_gc_spo11$genotype)
save(meta.data_gc_spo11, file = "/workdir/bl588/MSCI/figure/figure.2/meta.data_gc_spo11_260319.Rda")

# ------------------------------------------------------------------------------
# ----------- Load data frame & plotting (you can start from here) -------------
# ------------------------------------------------------------------------------

setwd("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime")
library(ggplot2)
library(ggrastr)

## Merged WT
load("/workdir/bl588/MSCI/figure/figure.2/meta.data_merged.wt_gc_260319.Rda")

### Colored by pseudotime
pdf("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/umap_pseudotime_merged.wt_260813.pdf", width = 5.7, height = 4.1)
ggplot(meta.data_merged.wt_gc, aes(x = umap_1, y = umap_2, color = pseudotime)) +
  rasterise(geom_point(size = 0.8, alpha = 0.5), dpi = 600) +
  theme_minimal() +
  #ggtitle("UMAP Harmony visualization of germ cells with pseudotime (Slingshot)") +
  xlab("UMAP1") +
  ylab("UMAP2") +
  scale_color_viridis_c(option = "plasma") +
  labs(color = "Pseudotime") +
  theme(
    panel.grid.major = element_blank(), 
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black", 
                             arrow = arrow(length = unit(0.2, "cm"), type = "closed")),
    axis.text.x = element_blank(),   # Remove x-axis tick labels
    axis.text.y = element_blank(),   # Remove y-axis tick labels
    axis.title.x = element_text(size = 17, margin = margin(t = 12)),
    axis.title.y = element_text(size = 17, margin = margin(r = 8)),
    legend.title = element_text(size = 17),  # Title size
    legend.text = element_text(size = 16),   # Numbers size
    legend.key.height = unit(0.8, "cm")       # Makes color bar taller
    #legend.key.width = unit(0.5, "cm")       # Makes color bar wider
  )
dev.off()
#### Without legend
# pdf("umap_merged.wt_woLegend_260323.pdf", width = 4.1, height = 4.1)
# ggplot(meta.data_merged.wt_gc, aes(x = umap_1, y = umap_2, color = pseudotime)) +
#   geom_point(size = 0.8, alpha = 0.5) +
#   theme_minimal() +
#   #ggtitle("UMAP Harmony visualization of germ cells with pseudotime (Slingshot)") +
#   xlab("UMAP1") +
#   ylab("UMAP2") +
#   scale_color_viridis_c(option = "plasma") +
#   labs(color = "Pseudotime") +
#   theme(
#     panel.grid.major = element_blank(), 
#     panel.grid.minor = element_blank(),
#     axis.line = element_line(color = "black", 
#                              arrow = arrow(length = unit(0.2, "cm"), type = "closed")),
#     axis.text.x = element_blank(),   # Remove x-axis tick labels
#     axis.text.y = element_blank(),   # Remove y-axis tick labels
#     axis.title.x = element_text(size = 16, margin = margin(t = 12)),
#     axis.title.y = element_text(size = 16, margin = margin(r = 8)),
#     legend.position = "none" # Remove legend
#     #legend.title = element_text(size = 14),  # Title size
#     #legend.text = element_text(size = 14),   # Numbers size
#     #legend.key.height = unit(0.8, "cm")       # Makes color bar taller
#     #legend.key.width = unit(0.5, "cm")       # Makes color bar wider
#   )
# dev.off()

### Colored by cell type
#### With legend: I decided to make legend by myself, but you can still use the below.
pdf("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/umap_cellType_merged.wt_260813.pdf", width = 8.9, height = 4.1)
ggplot(meta.data_merged.wt_gc, aes(x = umap_1, y = umap_2, color = cell.type_res2.5)) +
  rasterise(geom_point(size = 0.8, alpha = 0.5), dpi = 600) +
  theme_minimal() +
  #ggtitle("UMAP Harmony visualization of germ cells with pseudotime (Slingshot)") +
  xlab("UMAP1") +
  ylab("UMAP2") +
  scale_color_viridis_d() +
  labs(color = "Cell type") +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black",
                             arrow = arrow(length = unit(0.2, "cm"), type = "closed")),
    axis.text.x = element_blank(),   # Remove x-axis tick labels
    axis.text.y = element_blank(),   # Remove y-axis tick labels
    axis.title.x = element_text(size = 17, margin = margin(t = 12)),
    axis.title.y = element_text(size = 17, margin = margin(r = 8)),
    legend.title = element_text(size = 17),  # Title size
    legend.text = element_text(size = 17),   # Numbers size
    legend.key.height = unit(0.8, "cm")       # Makes color bar taller
    #legend.key.width = unit(0.5, "cm")       # Makes color bar wider
  ) +
  # This section overrides the legend appearance
  guides(color = guide_legend(override.aes = list(size = 5, alpha = 1)))
dev.off()
#### Without legend
# pdf("umap_merged.wt_cellType_woLegend_260323.pdf", width = 4.1, height = 4.1)
# ggplot(meta.data_merged.wt_gc, aes(x = umap_1, y = umap_2, color = cell.type_res2.5)) +
#   geom_point(size = 0.8, alpha = 0.5) +
#   theme_minimal() +
#   #ggtitle("UMAP Harmony visualization of germ cells with pseudotime (Slingshot)") +
#   xlab("UMAP1") +
#   ylab("UMAP2") +
#   scale_color_viridis_d() +
#   labs(color = "Cell type") +
#   theme(
#     panel.grid.major = element_blank(), 
#     panel.grid.minor = element_blank(),
#     axis.line = element_line(color = "black", 
#                              arrow = arrow(length = unit(0.2, "cm"), type = "closed")),
#     axis.text.x = element_blank(),   # Remove x-axis tick labels
#     axis.text.y = element_blank(),   # Remove y-axis tick labels
#     axis.title.x = element_text(size = 16, margin = margin(t = 12)),
#     axis.title.y = element_text(size = 16, margin = margin(r = 8)),
#     #legend.position = "none" # Remove legend
#     legend.title = element_text(size = 14),  # Title size
#     legend.text = element_text(size = 14),   # Numbers size
#     #legend.key.height = unit(0.8, "cm")       # Makes color bar taller
#     #legend.key.width = unit(0.5, "cm")       # Makes color bar wider
#   ) #+ 
#   # This section overrides the legend appearance
#   #guides(color = guide_legend(override.aes = list(size = 5, alpha = 1)))
# dev.off()

# I copied pdf files generated the above and pasted them in the directory for final version as below:
# cp "/local/workdir/bl588/MSCI/figure/figure.2/umap_merged.wt_cellType_260323.pdf" \
# "/local/workdir/bl588/MSCI/figure/figure.2/umap_merged.wt_cellType_woLegend_260323.pdf" \
# "/local/workdir/bl588/MSCI/figure/figure.2/umap_merged.wt_260323.pdf" \
# "/local/workdir/bl588/MSCI/figure/figure.2/umap_merged.wt_woLegend_260323.pdf" \
# "/local/workdir/bl588/MSCI/figure/figure.2/umap_hormad1_wt_cellType_260323.pdf" \
# "/local/workdir/bl588/MSCI/figure/figure.2/umap_hormad1_ko_cellType_260323.pdf" \
# "/local/workdir/bl588/MSCI/figure/figure.2/umap_spo11_wt_cellType_260323.pdf" \
# "/local/workdir/bl588/MSCI/figure/figure.2/umap_spo11_ko_cellType_260323.pdf" \
# /local/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/

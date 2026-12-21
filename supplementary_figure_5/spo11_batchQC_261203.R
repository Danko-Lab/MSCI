# Three Seurat objects below are basically same
# "/workdir/bl588/MSCI/figure/figure3/ref.query_cellType2.5_260415.Rda" # /workdir/bl588/MSCI/figure/figure3/Spo11Level_spo11Dataset_260415.R
# "/workdir/bl588/MSCI/figure/figure3/ref.query_cellType2.5_260415_2.Rda" # /workdir/bl588/MSCI/figure/figure3/Spo11Level_spo11Dataset_260415.R
# "/workdir/bl588/MSCI/figure/figure.2/ref.query_cellType2.5_260415_2_260522.Rda" # /workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/fig2_rawCounts_matPrep_260521.R

setwd("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_sup_QC")

library(Seurat)
library(ggplot2)
library(ggrastr)

# Generate metadata for SPO11 dataset

load("/workdir/bl588/MSCI/figure/figure.2/ref.query_cellType2.5_260415_2_260522.Rda") # Master Seurat object for the paper
spo11 <- subset(ref.query, project == "SPO11")
meta.data_spo11 <- spo11@meta.data

load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_sup_QC/ref.umap_261204.Rda") # ref.umap from ref.query_cellType2.5_260415.Rda generated in gpu: "/local/workdir/bl588/MSCI/merge.all.datasets/preprocessing_250906.R"
ref.umap_spo11 <- ref.umap[grepl("^spo11_", rownames(ref.umap)), ]
# grepl() is an R function that checks whether each element of a character vector contains a specified pattern. 
## grepl(pattern, x)
### pattern: The pattern you want to search for.
### x: The character vector you want to search within.
identical(rownames(meta.data_spo11), rownames(ref.umap_spo11)) # Returns TRUE

meta.data_spo11 <- cbind(meta.data_spo11, ref.umap_spo11)

# Plotting
# Set the order of samples
meta.data_spo11$orig.ident <- factor(
  meta.data_spo11$orig.ident,
  levels = c("WT_1", "WT_2", "WT_3", "KO_1", "KO_2", "KO_3")
)

range_u1_spo11 <- range(meta.data_spo11$refUMAP_1, na.rm = TRUE)
range_u2_spo11 <- range(meta.data_spo11$refUMAP_2, na.rm = TRUE)

sample_labels <- c(
  "WT_1" = "WT1",
  "WT_2" = "WT2",
  "WT_3" = "WT3",
  "KO_1" = "Het1",
  "KO_2" = "Het2",
  "KO_3" = "Het3"
)

pdf("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_sup_QC/spo11_batchQC_umap_261204.pdf", width = 16.5, height = 11)
ggplot(meta.data_spo11, aes(x = refUMAP_1, y = refUMAP_2, color = cellType)) +
  rasterise(geom_point(size = 1.5, alpha = 0.5)) +
  facet_wrap(~ orig.ident, ncol = 3, nrow = 2, labeller = as_labeller(sample_labels)) +
  theme_minimal() +
  xlab("UMAP1") +
  ylab("UMAP2") +
  scale_color_hue() +
  labs(color = "Cell type") +
  coord_fixed(ratio = 1) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(
      color = "black", 
      linewidth = 0.4,
      arrow = arrow(length = unit(0.3, "cm"), type = "closed")
    ),
    axis.text.x = element_blank(),
    axis.text.y = element_blank(),
    axis.title.x = element_text(size = 22, margin = margin(t = 12)),
    axis.title.y = element_text(size = 22, margin = margin(r = 8)),
    legend.title = element_text(size = 22),
    legend.text = element_text(size = 20),
    legend.key.height = unit(1, "cm"),
    strip.text = element_text(size = 22),
    panel.spacing = unit(1, "cm")
  ) +
  guides(color = guide_legend(
    override.aes = list(size = 6, alpha = 1)
  ))
dev.off()

setwd("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_sup_QC")

library(Seurat)
library(ggplot2)
library(dplyr)

load("/workdir/bl588/MSCI/figure/figure.2/ref.query_cellType2.5_260415_2_260522.Rda")

# Extract metadata
dat <- ref.query@meta.data

# Select SPO11 WT and KO cells and label individual samples
dat_spo11 <- dat %>%
  filter(
    project == "SPO11", # You can use & instead of ,.
    genotype %in% c("Spo11+/+", "Spo11+/-")
  ) %>%
  mutate(
    orig.ident = factor(
      as.character(orig.ident), # The vector you want to convert into a factor
      levels = c("WT_1", "WT_2", "WT_3", "KO_1", "KO_2", "KO_3"),
      labels = c("WT1", "WT2", "WT3", "KO1", "KO2", "KO3")
    ),
    plot_group = if_else( # if_else(condition, true, false)
      genotype == "Spo11+/+",
      "WT",
      "KO"
    )
  )

# Verify sample assignments
table(dat_spo11$orig.ident, dat_spo11$plot_group, useNA = "ifany")

# Some metrics for the paper
## Detected genes per cell: Median = 2048
median(dat_spo11$nFeature_RNA, na.rm = TRUE) # na.rm = TRUE excludes missing (NA) values from the calculation.
## Number of germ cells: 78,651 germ cells
unique(dat_spo11$cellType)
dat_spo11_gc <- dat_spo11[
  dat_spo11$cellType %in% c(
    "Spermatogonia",
    "Pre-leptotene/leptotene spermatocytes",
    "Zygotene spermatocytes",
    "Pachytene spermatocytes",
    "Spermatids",
    "Spermatozoa"
  ),
]
load("/workdir/bl588/MSCI/figure/figure.2/meta.data_gc_spo11_260319.Rda")

pdf("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_sup_QC/QC_spo11_261117.pdf", width = 10, height = 3.5)
ggplot(
  dat_spo11,
  aes(
    x = plot_group,
    y = nFeature_RNA,
    fill = plot_group
  )
) +
  geom_violin(
    width = 0.8,
    trim = TRUE,
    linewidth = 0.35,
    color = "black",
    scale = "width"
  ) +
  
  # Individual cells
  # geom_jitter(
  #   width = 0.15,
  #   height = 0,
  #   size = 0.1,
  #   alpha = 0.1,
  #   color = "black"
  # ) +
  
  # Median line
stat_summary(
  fun = median,
  geom = "crossbar",
  width = 0.3,
  linewidth = 0.4,
  color = "black"
) +
  
  facet_grid(
    ~ orig.ident,
    scales = "free_x",
    space = "free_x"
  ) +
  
  scale_fill_manual(
    values = c(
      "WT"  = "#999999",
      "KO"  = "#DC143C"
    )
  ) +
  
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.05))
  ) +
  
  coord_cartesian(ylim = c(0, NA)) +
  
  labs(
    x = NULL,
    y = "Number of genes"
  ) +
  
  theme_classic(base_size = 18) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(size = 16, face = "bold"),
    axis.line = element_line(linewidth = 0.35, color = "black"),
    axis.ticks = element_line(linewidth = 0.35, color = "black"),
    axis.ticks.length = grid::unit(1.5, "mm"),
    axis.text.x = element_text(color = "black", size = 16),
    axis.text.y = element_text(color = "black", size = 16),
    axis.title.y = element_text(color = "black", size = 18),
    legend.position = "none",
    panel.spacing.x = grid::unit(5, "mm")
  )

ggplot(
  dat_spo11,
  aes(
    x = plot_group,
    y = nCount_RNA,
    fill = plot_group
  )
) +
  geom_violin(
    width = 0.8,
    trim = TRUE,
    linewidth = 0.35,
    color = "black",
    scale = "width"
  ) +
  
  # Individual cells
  # geom_jitter(
  #   width = 0.15,
  #   height = 0,
  #   size = 0.1,
  #   alpha = 0.1,
  #   color = "black"
  # ) +
  
  # Median line
stat_summary(
  fun = median,
  geom = "crossbar",
  width = 0.3,
  linewidth = 0.4,
  color = "black"
) +
  
  facet_grid(
    ~ orig.ident,
    scales = "free_x",
    space = "free_x"
  ) +
  
  scale_fill_manual(
    values = c(
      "WT"  = "#999999",
      "KO"  = "#DC143C"
    )
  ) +
  
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.05))
  ) +
  
  coord_cartesian(ylim = c(0, NA)) +
  
  labs(
    x = NULL,
    y = "UMI counts"
  ) +
  
  theme_classic(base_size = 18) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(size = 16, face = "bold"),
    axis.line = element_line(linewidth = 0.35, color = "black"),
    axis.ticks = element_line(linewidth = 0.35, color = "black"),
    axis.ticks.length = grid::unit(1.5, "mm"),
    axis.text.x = element_text(color = "black", size = 16),
    axis.text.y = element_text(color = "black", size = 16),
    axis.title.y = element_text(color = "black", size = 18),
    legend.position = "none",
    panel.spacing.x = grid::unit(5, "mm")
  )

ggplot(
  dat_spo11,
  aes(
    x = plot_group,
    y = percent.mt,
    fill = plot_group
  )
) +
  geom_violin(
    width = 0.8,
    trim = TRUE,
    linewidth = 0.35,
    color = "black",
    scale = "width"
  ) +
  
  # Individual cells
  # geom_jitter(
  #   width = 0.15,
  #   height = 0,
  #   size = 0.1,
  #   alpha = 0.1,
  #   color = "black"
  # ) +
  
  # Median line
stat_summary(
  fun = median,
  geom = "crossbar",
  width = 0.3,
  linewidth = 0.4,
  color = "black"
) +
  
  facet_grid(
    ~ orig.ident,
    scales = "free_x",
    space = "free_x"
  ) +
  
  scale_fill_manual(
    values = c(
      "WT"  = "#999999",
      "KO"  = "#DC143C"
    )
  ) +
  
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.05))
  ) +
  
  coord_cartesian(ylim = c(0, NA)) +
  
  labs(
    x = NULL,
    y = "Mitochondrial counts (%)"
  ) +
  
  theme_classic(base_size = 18) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(size = 16, face = "bold"),
    axis.line = element_line(linewidth = 0.35, color = "black"),
    axis.ticks = element_line(linewidth = 0.35, color = "black"),
    axis.ticks.length = grid::unit(1.5, "mm"),
    axis.text.x = element_text(color = "black", size = 16),
    axis.text.y = element_text(color = "black", size = 16),
    axis.title.y = element_text(color = "black", size = 18),
    legend.position = "none",
    panel.spacing.x = grid::unit(5, "mm")
  )
dev.off()

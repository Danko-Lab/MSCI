setwd("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_spo11_pseudotime")
library(ggplot2)
library(ggrastr)

## SPO11
load("/workdir/bl588/MSCI/figure/figure.2/meta.data_gc_spo11_260319.Rda")
unique(meta.data_gc_spo11$genotype)
meta.data_gc_spo11_wt <- meta.data_gc_spo11[meta.data_gc_spo11[, "genotype"] %in% "Spo11+/+", ]
unique(meta.data_gc_spo11_wt$genotype)
meta.data_gc_spo11_ko <- meta.data_gc_spo11[meta.data_gc_spo11[, "genotype"] %in% "Spo11+/-", ]
unique(meta.data_gc_spo11_ko$genotype)

### Colored by pseudotime

#### Ensure both plots share the same axis limits
all_umap1_spo11 <- c(meta.data_gc_spo11_wt$umap_1, meta.data_gc_spo11_ko$umap_1)
all_umap2_spo11 <- c(meta.data_gc_spo11_wt$umap_2, meta.data_gc_spo11_ko$umap_2)
range_u1_spo11 <- range(all_umap1_spo11)
range_u2_spo11 <- range(all_umap2_spo11)

#### Get common pseudotime range across WT and KO
pseudotime_lim <- range(
  c(
    meta.data_gc_spo11_wt$pseudotime,
    meta.data_gc_spo11_ko$pseudotime
  ),
  na.rm = TRUE
)
pseudotime_breaks <- pretty(pseudotime_lim, n = 5)
##### pretty() generates convenient rounded values to use as axis or legend ticks.
##### n = 5 requests approximately 5 intervals, but R may return slightly more or fewer values if that gives cleaner numbers.

pdf("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_spo11_pseudotime/umap_spo11_wt_pseudotime_261016.pdf", width = 6, height = 4.1)
ggplot(meta.data_gc_spo11_wt, aes(x = umap_1, y = umap_2, color = pseudotime)) +
  rasterise(geom_point(size = 1.5, alpha = 0.5), dpi = 600) +
  theme_minimal() +
  #ggtitle("UMAP Harmony visualization of germ cells with pseudotime (Slingshot)") +
  xlab("UMAP1") +
  ylab("UMAP2") +
  scale_color_viridis_c(option = "plasma", limits = pseudotime_lim, breaks = pseudotime_breaks) + # The fixed scale comes from limits = pseudotime_lim, not from breaks.
  labs(color = "Pseudotime") +
  coord_cartesian(xlim = range_u1_spo11, ylim = range_u2_spo11) +
  theme(
    panel.grid.major = element_blank(), 
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.4, 
                             arrow = arrow(length = unit(0.3, "cm"), type = "closed")),
    axis.text.x = element_blank(),   # Remove x-axis tick labels
    axis.text.y = element_blank(),   # Remove y-axis tick labels
    axis.title.x = element_text(size = 22, margin = margin(t = 12)),
    axis.title.y = element_text(size = 22, margin = margin(r = 8)),
    legend.title = element_text(size = 22),  # Title size
    legend.text = element_text(size = 20),   # Numbers size
    legend.key.height = unit(1, "cm")       # Makes color bar taller
    #legend.key.width = unit(0.5, "cm")       # Makes color bar wider
  )
dev.off()

pdf("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_spo11_pseudotime/umap_spo11_ko_pseudotime_261016.pdf", width = 6, height = 4.1)
ggplot(meta.data_gc_spo11_ko, aes(x = umap_1, y = umap_2, color = pseudotime)) +
  rasterise(geom_point(size = 1.5, alpha = 0.5), dpi = 600) +
  theme_minimal() +
  #ggtitle("UMAP Harmony visualization of germ cells with pseudotime (Slingshot)") +
  xlab("UMAP1") +
  ylab("UMAP2") +
  scale_color_viridis_c(option = "plasma", limits = pseudotime_lim, breaks = pseudotime_breaks) +
  labs(color = "Pseudotime") +
  coord_cartesian(xlim = range_u1_spo11, ylim = range_u2_spo11) +
  theme(
    panel.grid.major = element_blank(), 
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.4,
                             arrow = arrow(length = unit(0.3, "cm"), type = "closed")),
    axis.text.x = element_blank(),   # Remove x-axis tick labels
    axis.text.y = element_blank(),   # Remove y-axis tick labels
    axis.title.x = element_text(size = 22, margin = margin(t = 12)),
    axis.title.y = element_text(size = 22, margin = margin(r = 8)),
    legend.title = element_text(size = 22),  # Title size
    legend.text = element_text(size = 20),   # Numbers size
    legend.key.height = unit(1, "cm")       # Makes color bar taller
    #legend.key.width = unit(0.5, "cm")       # Makes color bar wider
  )
dev.off()

### Colored by cell type

pdf("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_spo11_pseudotime/umap_spo11_wt_cellType_261016.pdf", width = 9.5, height = 4.1)
ggplot(meta.data_gc_spo11_wt, aes(x = umap_1, y = umap_2, color = cell.type_res2.5)) +
  rasterise(geom_point(size = 1.5, alpha = 0.5), dpi = 600) +
  theme_minimal() +
  #ggtitle("UMAP Harmony visualization of germ cells with pseudotime (Slingshot)") +
  xlab("UMAP1") +
  ylab("UMAP2") +
  scale_color_viridis_d() + # The fixed scale comes from limits = pseudotime_lim, not from breaks.
  labs(color = "Cell type") +
  coord_cartesian(xlim = range_u1_spo11, ylim = range_u2_spo11) +
  theme(
    panel.grid.major = element_blank(), 
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.4, 
                             arrow = arrow(length = unit(0.3, "cm"), type = "closed")),
    axis.text.x = element_blank(),   # Remove x-axis tick labels
    axis.text.y = element_blank(),   # Remove y-axis tick labels
    axis.title.x = element_text(size = 22, margin = margin(t = 12)),
    axis.title.y = element_text(size = 22, margin = margin(r = 8)),
    legend.title = element_text(size = 22),  # Title size
    legend.text = element_text(size = 20),   # Numbers size
    legend.key.height = unit(1, "cm")       # Makes color bar taller
    #legend.key.width = unit(0.5, "cm")       # Makes color bar wider
  ) +
  guides(color = guide_legend(override.aes = list(size = 6, alpha = 1))) # This section overrides the legend appearance
dev.off()

pdf("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_spo11_pseudotime/umap_spo11_ko_cellType_261016.pdf", width = 9.5, height = 4.1)
ggplot(meta.data_gc_spo11_ko, aes(x = umap_1, y = umap_2, color = cell.type_res2.5)) +
  rasterise(geom_point(size = 1.5, alpha = 0.5), dpi = 600) +
  theme_minimal() +
  #ggtitle("UMAP Harmony visualization of germ cells with pseudotime (Slingshot)") +
  xlab("UMAP1") +
  ylab("UMAP2") +
  scale_color_viridis_d() + # The fixed scale comes from limits = pseudotime_lim, not from breaks.
  labs(color = "Cell type") +
  coord_cartesian(xlim = range_u1_spo11, ylim = range_u2_spo11) +
  theme(
    panel.grid.major = element_blank(), 
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.4, 
                             arrow = arrow(length = unit(0.3, "cm"), type = "closed")),
    axis.text.x = element_blank(),   # Remove x-axis tick labels
    axis.text.y = element_blank(),   # Remove y-axis tick labels
    axis.title.x = element_text(size = 22, margin = margin(t = 12)),
    axis.title.y = element_text(size = 22, margin = margin(r = 8)),
    legend.title = element_text(size = 22),  # Title size
    legend.text = element_text(size = 20),   # Numbers size
    legend.key.height = unit(1, "cm")       # Makes color bar taller
    #legend.key.width = unit(0.5, "cm")       # Makes color bar wider
  ) +
  guides(color = guide_legend(override.aes = list(size = 6, alpha = 1))) # This section overrides the legend appearance
dev.off()

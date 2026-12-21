setwd("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_sup_QC")

library(Seurat)
library(ggplot2)
library(dplyr)

load("/workdir/bl588/MSCI/figure/figure.2/ref.query_cellType2.5_260415_2_260522.Rda")

# Extract metadata
dat <- ref.query@meta.data

# Check available columns
colnames(dat)

# Select the groups of interest
dat_plot <- dat %>%
  filter(
    (project == "Ref" & condition == "Ref") |
      (project %in% c("SPO11", "HORMAD1", "TOPBP1") & condition == "WT")
  ) %>%
  mutate( # mutate() creates or modifies a column in a data frame.
    project = factor( # factor() controls both the displayed dataset names and their ordering
      as.character(project),
      levels = c("Ref", "SPO11", "HORMAD1", "TOPBP1"), # levels specifies the original values and their ordering.
      labels = c("WT1", "WT2", "WT3", "WT4") # labels specifies the new names corresponding to those values.
    ),
    plot_group = "WT"
  )
# case_when() works like an if–else statement. It evaluates logical conditions and assigns values based on which condition is satisfied.
## The general syntax is:
# case_when(
#   condition1 ~ value1,
#   condition2 ~ value2,
#   TRUE ~ default_value
# )
## The ~ symbol means "if this condition is TRUE, assign this value."
## TRUE ~ "KO"
### It means: For every cell that did not satisfy the previous condition, assign "KO".

# Verify cell counts
table(dat_plot$project, dat_plot$plot_group)

# Calculate the median for all four WT datasets

dat_plot %>%
  group_by(project) %>%
  summarise(
    median_genes = median(nFeature_RNA, na.rm = TRUE),
    .groups = "drop"
  )

# Plotting
wt_cols <- c(
  WT1 = "#009E73",  
  WT2 = "#0072B2",  
  WT3 = "#D55E00",  
  WT4 = "#CC79A7"   
)

pdf("QC_261116_2.pdf", width = 10, height = 3.5)
ggplot(
  dat_plot,
  aes(
    x = plot_group,
    y = nFeature_RNA,
    fill = project # fill controls the interior color of graphical objects, such as violin plots, boxplots, and bars.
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
    ~ project,
    scales = "free_x",
    space = "free_x"
  ) +
  
  scale_fill_manual(
    values = wt_cols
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
  dat_plot,
  aes(
    x = plot_group,
    y = nCount_RNA,
    fill = project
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
    ~ project,
    scales = "free_x",
    space = "free_x"
  ) +
  
  scale_fill_manual(
    values = wt_cols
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
  dat_plot,
  aes(
    x = plot_group,
    y = percent.mt,
    fill = project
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
    ~ project,
    scales = "free_x",
    space = "free_x"
  ) +
  
  scale_fill_manual(
    values = wt_cols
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

# 위 돌려놨음. 쉬고 와서 플랏 다운받기

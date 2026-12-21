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

# Count all germ cells within each WT dataset ----------------------------------

cell_counts_gc <- dat_spo11 %>%
  filter(
    cellType %in% c("Spermatogonia",
                    "Pre-leptotene/leptotene spermatocytes",
                    "Zygotene spermatocytes",
                    "Pachytene spermatocytes",
                    "Spermatids",
                    "Spermatozoa")
  ) %>%
  mutate(
    cellType = factor(
      as.character(cellType),
      levels = c("Spermatogonia",
                 "Pre-leptotene/leptotene spermatocytes",
                 "Zygotene spermatocytes",
                 "Pachytene spermatocytes",
                 "Spermatids",
                 "Spermatozoa")
    )
  ) %>%
  count(orig.ident, cellType, name = "n_cells", .drop = FALSE) # .drop = FALSE: prevetns dropping combinations that have zero counts.
# count(project, cellType)
## This groups your data by two columns: project & cellType. It then counts the number of rows in each combination.
### Each additional column in count() makes the grouping more specific.
## By default, count() creates a column named n. By specifying name = "n_cells", you rename the resulting count column to n_cells.

# Calculate total early germ cells per WT dataset
total_counts_gc <- cell_counts_gc %>%
  group_by(orig.ident) %>%
  summarise(
    total_cells = sum(n_cells),
    .groups = "drop" # .groups = "drop" means that R removes all grouping information after summarizing the data.
  )

print(total_counts_gc)

# Count early germ cells within each WT dataset --------------------------------

cell_counts_gc_2 <- dat_spo11 %>%
  filter(
    cellType %in% c("Spermatogonia",
                    "Pre-leptotene/leptotene spermatocytes",
                    "Zygotene spermatocytes")
  ) %>%
  mutate(
    cellType = factor(
      as.character(cellType),
      levels = c("Spermatogonia",
                 "Pre-leptotene/leptotene spermatocytes",
                 "Zygotene spermatocytes")
    )
  ) %>%
  count(orig.ident, cellType, name = "n_cells", .drop = FALSE) 
# count(project, cellType)
## This groups your data by two columns: project & cellType. It then counts the number of rows in each combination.
### Each additional column in count() makes the grouping more specific.
## By default, count() creates a column named n. By specifying name = "n_cells", you rename the resulting count column to n_cells.

# Calculate total early germ cells per WT dataset
total_counts_gc_2 <- cell_counts_gc_2 %>%
  group_by(orig.ident) %>%
  summarise(
    total_cells = sum(n_cells),
    .groups = "drop" # .groups = "drop" means that R removes all grouping information after summarizing the data.
  )

print(total_counts_gc_2)

# Plotting ---------------------------------------------------------------------

pdf("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_sup_QC/qc_cellNumber_spo11_261117.pdf", width = 9, height = 3.5)

ggplot(
  cell_counts_gc,
  aes(
    x = orig.ident,
    y = n_cells,
    fill = cellType
  )
) +
  geom_col(
    width = 0.7,
    color = "black",
    linewidth = 0.2
  ) +
  
  # Total number of cells above each bar
  geom_text(
    data = total_counts_gc,
    aes(
      x = orig.ident,
      y = total_cells,
      label = total_cells
    ),
    inherit.aes = FALSE,
    vjust = -0.5,
    size = 4
  ) +
  
  # Cell type colors
  scale_fill_manual(
    values = c(
      "Spermatogonia" = "#440154",
      "Pre-leptotene/leptotene spermatocytes" = "#414487",
      "Zygotene spermatocytes" = "#2A788E",
      "Pachytene spermatocytes" = "#22A884",
      "Spermatids" = "#7AD151",
      "Spermatozoa" = "#FDE725"
    )
  ) +
  
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.12))
  ) +
  
  labs(
    x = NULL,
    y = "Number of cells",
    fill = "Cell type"
  ) +
  
  theme_classic(base_size = 18) +
  theme(
    axis.line = element_line(linewidth = 0.35, color = "black"),
    axis.ticks = element_line(linewidth = 0.35, color = "black"),
    axis.ticks.length = grid::unit(1.5, "mm"),
    axis.text.x = element_text(color = "black", size = 16),
    axis.text.y = element_text(color = "black", size = 14),
    axis.title.y = element_text(color = "black", size = 18),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 14)
  )

ggplot(
  cell_counts_gc_2,
  aes(
    x = orig.ident,
    y = n_cells,
    fill = cellType
  )
) +
  geom_col(
    width = 0.7,
    color = "black",
    linewidth = 0.2
  ) +
  
  # Total number of cells above each bar
  geom_text(
    data = total_counts_gc_2,
    aes(
      x = orig.ident,
      y = total_cells,
      label = total_cells
    ),
    inherit.aes = FALSE,
    vjust = -0.5,
    size = 4
  ) +
  
  # Same cell type colors as the first plot
  scale_fill_manual(
    values = c(
      "Spermatogonia" = "#440154",
      "Pre-leptotene/leptotene spermatocytes" = "#414487",
      "Zygotene spermatocytes" = "#2A788E"
    )
  ) +
  
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.12)),
    breaks = seq(0, 50000, by = 100)
  ) +
  
  labs(
    x = NULL,
    y = "Number of cells",
    fill = "Cell type"
  ) +
  
  theme_classic(base_size = 18) +
  theme(
    axis.line = element_line(linewidth = 0.35, color = "black"),
    axis.ticks = element_line(linewidth = 0.35, color = "black"),
    axis.ticks.length = grid::unit(1.5, "mm"),
    axis.text.x = element_text(color = "black", size = 16),
    axis.text.y = element_text(color = "black", size = 14),
    axis.title.y = element_text(color = "black", size = 18),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 14)
  )

dev.off()

# 여기까지 완료. 쉬고 와서 코드 다시 한 번만 확인 후 플랏 저장하기

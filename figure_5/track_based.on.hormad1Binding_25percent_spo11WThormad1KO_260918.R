setwd("/workdir/bl588/MSCI/hormad1")

library(ggplot2)
library(ggrastr)
library(matrixStats)
library(tidyr)
library(dplyr)
library(patchwork)
library(zoo)

# Load Hormad1 bindng data
load("/workdir/bl588/MSCI/hormad1/hormad1Binding_activeTSS_LZ_sorted_260902.Rda") # HORMAD1 binding signal for active genes in L/Z
colnames(hormad1Binding_LZ_sorted)[1] <- "chromosome"

# Load count matrix
load("/workdir/bl588/MSCI/figure/figure.2/mat_pst_gc_ord_num_sumslide_hormad1KO_win15_260528.Rda") # Hormad1 KO from HORMAD1 dataset (raw counts)
mat_pst_gc_ord_num_sumslide_ko <- mat_pst_gc_ord_num_sumslide
rm(mat_pst_gc_ord_num_sumslide)
load("/workdir/bl588/MSCI/figure/figure.2/mat_pst_gc_ord_num_sumslide_merged.wt_spo11_win15_260527.Rda") # WT from SPO11 dataset (raw counts)
identical(rownames(mat_pst_gc_ord_num_sumslide), rownames(mat_pst_gc_ord_num_sumslide_ko)) # Returns TRUE

## Subset Hormad1 binding data
### Keep genes only existing in mat_pst_gc_ord_num_sumslide
hormad1Binding_LZ_sorted <- hormad1Binding_LZ_sorted[rownames(hormad1Binding_LZ_sorted) %in% rownames(mat_pst_gc_ord_num_sumslide), ]
### Order row by HORMAD1 binding
hormad1Binding_LZ_sorted <- hormad1Binding_LZ_sorted[order(hormad1Binding_LZ_sorted[, "HORMAD1"], decreasing = TRUE), ]
hormad1Binding_LZ_sorted$chromosome <- sub("^chr", "", hormad1Binding_LZ_sorted$chr)

expr <- as.matrix(mat_pst_gc_ord_num_sumslide)
expr_ko <- as.matrix(mat_pst_gc_ord_num_sumslide_ko)

# Generate "the plot" with overall autosomal profile: You can start from here (directly come from line 14)
hormad1Binding_LZ_sorted_auto <- subset(hormad1Binding_LZ_sorted, chromosome %in% c("1", "2", "3", "4", "5", 
                                                                                    "6", "7", "8", "9", "10", 
                                                                                    "11", "12", "13", "14", "15", 
                                                                                    "16", "17", "18", "19"))
hormad1Binding_LZ_sorted_chrX <- subset(hormad1Binding_LZ_sorted, chromosome %in% "X")

## Calculate expression levels for top OR bottom genes for auto OR X
n_auto <- nrow(hormad1Binding_LZ_sorted_auto)
q_auto <- floor(n_auto * 0.25)

n_X <- nrow(hormad1Binding_LZ_sorted_chrX)
q_X <- floor(n_X * 0.25)

top_genes_auto <- rownames(hormad1Binding_LZ_sorted_auto)[1:q_auto]
bottom_genes_auto <- rownames(hormad1Binding_LZ_sorted_auto)[(n_auto - q_auto + 1):n_auto]

top_genes_X <- rownames(hormad1Binding_LZ_sorted_chrX)[1:q_X]
bottom_genes_X <- rownames(hormad1Binding_LZ_sorted_chrX)[(n_X - q_X + 1):n_X]

top_sum_auto <- colSums(expr[top_genes_auto, , drop = FALSE], na.rm = TRUE)
bottom_sum_auto <- colSums(expr[bottom_genes_auto, , drop = FALSE], na.rm = TRUE)
top_sum_auto_ko <- colSums(expr_ko[top_genes_auto, , drop = FALSE], na.rm = TRUE)
bottom_sum_auto_ko <- colSums(expr_ko[bottom_genes_auto, , drop = FALSE], na.rm = TRUE)

top_sum_X <- colSums(expr[top_genes_X, , drop = FALSE], na.rm = TRUE)
bottom_sum_X <- colSums(expr[bottom_genes_X, , drop = FALSE], na.rm = TRUE)
top_sum_X_ko <- colSums(expr_ko[top_genes_X, , drop = FALSE], na.rm = TRUE)
bottom_sum_X_ko <- colSums(expr_ko[bottom_genes_X, , drop = FALSE], na.rm = TRUE)

## Make data frame for autosome

expr_spo11_top.bottom_auto <- data.frame(
  pst_ord_sumslide = as.numeric(mat_pst_gc_ord_num_sumslide[1, ]),
  top = as.numeric(top_sum_auto)/4.037003,
  bottom = as.numeric(bottom_sum_auto)/4.037003
)

expr_spo11_top.bottom_auto_ko <- data.frame(
  pst_ord_sumslide = as.numeric(mat_pst_gc_ord_num_sumslide_ko[1, ]),
  top = as.numeric(top_sum_auto_ko),
  bottom = as.numeric(bottom_sum_auto_ko)
)

expr_spo11_top.bottom_auto_smooth <- expr_spo11_top.bottom_auto %>%
  
  arrange(pst_ord_sumslide) %>%
  # Sort rows by pseudotime so neighboring rows represent neighboring
  # positions along the pseudotime trajectory.
  
  mutate( # mutate() keeps all existing columns and adds these three new columns:
    top_smooth = rollmean(
      top, # Values to smooth: autosomal counts.
      k = 21, # Calculate each mean using 21 neighboring observations.
      fill = NA, # Assign NA where a complete 21-point window is unavailable, such as at the beginning and end of the trajectory.
      align = "center" # Center the 21-point window on the current observation: 10 before + current point + 10 after.
      ## In other words, the rolling mean at a given row is calculated from: 10 observations before + the current observation + 10 observations after = 21 observations
    ),
    
    bottom_smooth = rollmean(
      bottom, # X-chromosome counts
      k = 21,
      fill = NA,
      align = "center"
    )
  )

expr_spo11_top.bottom_auto_ko_smooth <- expr_spo11_top.bottom_auto_ko %>%
  
  arrange(pst_ord_sumslide) %>%
  # Sort rows by pseudotime so neighboring rows represent neighboring
  # positions along the pseudotime trajectory.
  
  mutate( # mutate() keeps all existing columns and adds these three new columns:
    top_smooth = rollmean(
      top, # Values to smooth: autosomal counts.
      k = 21, # Calculate each mean using 21 neighboring observations.
      fill = NA, # Assign NA where a complete 21-point window is unavailable, such as at the beginning and end of the trajectory.
      align = "center" # Center the 21-point window on the current observation: 10 before + current point + 10 after.
      ## In other words, the rolling mean at a given row is calculated from: 10 observations before + the current observation + 10 observations after = 21 observations
    ),
    
    bottom_smooth = rollmean(
      bottom, # X-chromosome counts
      k = 21,
      fill = NA,
      align = "center"
    )
  )

identical(expr_spo11_top.bottom_auto, expr_spo11_top.bottom_auto_smooth[,1:3]) # Returns TRUE
identical(expr_spo11_top.bottom_auto_ko, expr_spo11_top.bottom_auto_ko_smooth[,1:3]) # Returns TRUE

expr_spo11_top.bottom_auto_long <- expr_spo11_top.bottom_auto_smooth %>%
  rename(
    top_raw = top,
    bottom_raw = bottom
  ) %>%
  pivot_longer(
    cols = c(top_raw, bottom_raw, top_smooth, bottom_smooth),
    names_to = c("group", ".value"), # ".value" tells pivot_longer() that the second component ("raw" or "smooth") should become a new value column.
    names_sep = "_" # Use "_" to separate the two components of each original column name
  ) %>%
  mutate(genotype = "WT")

expr_spo11_top.bottom_auto_long_2 <- expr_spo11_top.bottom_auto %>%
  pivot_longer(
    cols = c(top, bottom),
    names_to = "group",
    values_to = "value"
  ) %>%
  mutate(genotype = "WT")

identical(expr_spo11_top.bottom_auto_long$pst_ord_sumslide, expr_spo11_top.bottom_auto_long_2$pst_ord_sumslide) # Returns TRUE
identical(expr_spo11_top.bottom_auto_long$group, expr_spo11_top.bottom_auto_long_2$group) # Returns TRUE
identical(expr_spo11_top.bottom_auto_long$raw, expr_spo11_top.bottom_auto_long_2$value) # Returns TRUE

expr_spo11_top.bottom_auto_long_ko <- expr_spo11_top.bottom_auto_ko_smooth %>%
  rename(
    top_raw = top,
    bottom_raw = bottom
  ) %>%
  pivot_longer(
    cols = c(top_raw, bottom_raw, top_smooth, bottom_smooth),
    names_to = c("group", ".value"), # ".value" tells pivot_longer() that the second component ("raw" or "smooth") should become a new value column.
    names_sep = "_" # Use "_" to separate the two components of each original column name
  ) %>%
  mutate(genotype = "KO")

### Combine WT & KO
expr_all <- bind_rows(
  expr_spo11_top.bottom_auto_long,
  expr_spo11_top.bottom_auto_long_ko
)
expr_all_copy <- expr_all

### Create a color group
expr_all <- expr_all %>%
  mutate(color_group = paste(genotype, group, sep = "_"))
identical(expr_all_copy$pst_ord_sumslide, expr_all$pst_ord_sumslide) # Returns TRUE
identical(expr_all_copy$raw, expr_all$raw) # Returns TRUE
identical(expr_all_copy$smooth, expr_all$smooth) # Returns TRUE
identical(expr_all_copy$genotype, expr_all$genotype) # Returns TRUE

## Make data frame for X chromosome
expr_spo11_top.bottom_X <- data.frame(
  pst_ord_sumslide = as.numeric(mat_pst_gc_ord_num_sumslide[1, ]),
  top = as.numeric(top_sum_X)/3.837372,
  bottom = as.numeric(bottom_sum_X)/3.837372
)

expr_spo11_top.bottom_X_ko <- data.frame(
  pst_ord_sumslide = as.numeric(mat_pst_gc_ord_num_sumslide_ko[1, ]),
  top = as.numeric(top_sum_X_ko),
  bottom = as.numeric(bottom_sum_X_ko)
)

expr_spo11_top.bottom_X_smooth <- expr_spo11_top.bottom_X %>%
  
  arrange(pst_ord_sumslide) %>%
  # Sort rows by pseudotime so neighboring rows represent neighboring
  # positions along the pseudotime trajectory.
  
  mutate( # mutate() keeps all existing columns and adds these three new columns:
    top_smooth = rollmean(
      top, # Values to smooth: autosomal counts.
      k = 21, # Calculate each mean using 21 neighboring observations.
      fill = NA, # Assign NA where a complete 21-point window is unavailable, such as at the beginning and end of the trajectory.
      align = "center" # Center the 21-point window on the current observation: 10 before + current point + 10 after.
      ## In other words, the rolling mean at a given row is calculated from: 10 observations before + the current observation + 10 observations after = 21 observations
    ),
    
    bottom_smooth = rollmean(
      bottom, # X-chromosome counts
      k = 21,
      fill = NA,
      align = "center"
    )
  )

expr_spo11_top.bottom_X_ko_smooth <- expr_spo11_top.bottom_X_ko %>%
  
  arrange(pst_ord_sumslide) %>%
  # Sort rows by pseudotime so neighboring rows represent neighboring
  # positions along the pseudotime trajectory.
  
  mutate( # mutate() keeps all existing columns and adds these three new columns:
    top_smooth = rollmean(
      top, # Values to smooth: autosomal counts.
      k = 21, # Calculate each mean using 21 neighboring observations.
      fill = NA, # Assign NA where a complete 21-point window is unavailable, such as at the beginning and end of the trajectory.
      align = "center" # Center the 21-point window on the current observation: 10 before + current point + 10 after.
      ## In other words, the rolling mean at a given row is calculated from: 10 observations before + the current observation + 10 observations after = 21 observations
    ),
    
    bottom_smooth = rollmean(
      bottom, # X-chromosome counts
      k = 21,
      fill = NA,
      align = "center"
    )
  )

identical(expr_spo11_top.bottom_X, expr_spo11_top.bottom_X_smooth[,1:3]) # Returns TRUE
identical(expr_spo11_top.bottom_X_ko, expr_spo11_top.bottom_X_ko_smooth[,1:3]) # Returns TRUE

expr_spo11_top.bottom_X_long <- expr_spo11_top.bottom_X_smooth %>%
  rename(
    top_raw = top,
    bottom_raw = bottom
  ) %>%
  pivot_longer(
    cols = c(top_raw, bottom_raw, top_smooth, bottom_smooth),
    names_to = c("group", ".value"), # ".value" tells pivot_longer() that the second component ("raw" or "smooth") should become a new value column.
    names_sep = "_" # Use "_" to separate the two components of each original column name
  ) %>%
  mutate(genotype = "WT")

expr_spo11_top.bottom_X_long_2 <- expr_spo11_top.bottom_X %>%
  pivot_longer(
    cols = c(top, bottom),
    names_to = "group",
    values_to = "value"
  ) %>%
  mutate(genotype = "WT")

identical(expr_spo11_top.bottom_X_long$pst_ord_sumslide, expr_spo11_top.bottom_X_long_2$pst_ord_sumslide) # Returns TRUE
identical(expr_spo11_top.bottom_X_long$group, expr_spo11_top.bottom_X_long_2$group) # Returns TRUE
identical(expr_spo11_top.bottom_X_long$raw, expr_spo11_top.bottom_X_long_2$value) # Returns TRUE

expr_spo11_top.bottom_X_long_ko <- expr_spo11_top.bottom_X_ko_smooth %>%
  rename(
    top_raw = top,
    bottom_raw = bottom
  ) %>%
  pivot_longer(
    cols = c(top_raw, bottom_raw, top_smooth, bottom_smooth),
    names_to = c("group", ".value"), # ".value" tells pivot_longer() that the second component ("raw" or "smooth") should become a new value column.
    names_sep = "_" # Use "_" to separate the two components of each original column name
  ) %>%
  mutate(genotype = "KO")

### Combine WT & KO
expr_all_X <- bind_rows(
  expr_spo11_top.bottom_X_long,
  expr_spo11_top.bottom_X_long_ko
)

### Create a color group
expr_all_X <- expr_all_X %>%
  mutate(color_group = paste(genotype, group, sep = "_"))

## Plotting

plot_auto_inset <- ggplot(expr_all,
                    aes(x = pst_ord_sumslide, color = color_group)
) +
  rasterise(geom_point(aes(y = raw), size = 0.8, alpha = 0.3), dpi = 600) +
  geom_line(
    aes(y = smooth),
    linewidth = 0.5,
    na.rm = TRUE
  ) +
  scale_color_manual(
    values = c(
      WT_top = "#08306B",
      WT_bottom = "#6BAED6",
      KO_top = "#67000D",
      KO_bottom = "#FB6A4A"
    )
  ) +
  labs(
    x = NULL,
    y = "Counts",
    color = NULL
  ) +
  theme_minimal() +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0)) +
  coord_cartesian(
    xlim = c(2.092555, 150),
    ylim = c(0, 17500)
  ) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(colour = "black"),
    axis.ticks = element_line(colour = "black"),
    axis.text = element_text(colour = "black", size = 16),
    axis.title.y = element_text(size = 16),
    legend.title = element_blank(),
    legend.position = "none",
    plot.margin = margin(0, 20, 0, 0)
  )
plot_auto_inset

plot_auto_inset_woKO <- ggplot(expr_spo11_top.bottom_auto_long,
                          aes(x = pst_ord_sumslide, color = group)
) +
  rasterise(geom_point(aes(y = raw), size = 0.8, alpha = 0.3), dpi = 600) +
  geom_line(
    aes(y = smooth),
    linewidth = 0.5,
    na.rm = TRUE
  ) +
  scale_color_manual(
    values = c(
      top = "#08306B",
      bottom = "#6BAED6"
    )
  ) +
  labs(
    x = NULL,
    y = "Counts",
    color = NULL
  ) +
  theme_minimal() +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0)) +
  coord_cartesian(
    xlim = c(2.092555, 150),
    ylim = c(0, 17500)
  ) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(colour = "black"),
    axis.ticks = element_line(colour = "black"),
    axis.text = element_text(colour = "black", size = 16),
    axis.title.y = element_text(size = 16),
    legend.title = element_blank(),
    legend.position = "none",
    plot.margin = margin(0, 20, 0, 0)
  )
plot_auto_inset_woKO

plot_X_inset <- ggplot(expr_all_X,
                 aes(x = pst_ord_sumslide, color = color_group)
) +
  rasterise(geom_point(aes(y = raw), size = 0.8, alpha = 0.3), dpi = 600) +
  geom_line(
    aes(y = smooth),
    linewidth = 0.5,
    na.rm = TRUE
  ) +
  scale_color_manual(
    values = c(
      WT_top = "#08306B",
      WT_bottom = "#6BAED6",
      KO_top = "#67000D",
      KO_bottom = "#FB6A4A"
    )
  ) +
  labs(
    x = NULL,
    y = "Counts",
    color = NULL
  ) +
  theme_minimal() +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0)) +
  coord_cartesian(
    xlim = c(2.092555, 150),
    ylim = c(0, max(expr_all_X$raw) + 40)
  ) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(colour = "black"),
    axis.ticks = element_line(colour = "black"),
    axis.text = element_text(colour = "black", size = 16),
    axis.title.y = element_text(size = 16),
    legend.title = element_blank(),
    legend.position = "none",
    plot.margin = margin(0, 20, 0, 0)
  )
plot_X_inset

plot_X_inset_woKO <- ggplot(expr_spo11_top.bottom_X_long,
                       aes(x = pst_ord_sumslide, color = group)
) +
  rasterise(geom_point(aes(y = raw), size = 0.8, alpha = 0.3), dpi = 600) +
  geom_line(
    aes(y = smooth),
    linewidth = 0.5,
    na.rm = TRUE
  ) +
  scale_color_manual(
    values = c(
      top = "#08306B",
      bottom = "#6BAED6"
    )
  ) +
  labs(
    x = NULL,
    y = "Counts",
    color = NULL
  ) +
  theme_minimal() +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0)) +
  coord_cartesian(
    xlim = c(2.092555, 150),
    ylim = c(0, max(expr_all_X$raw) + 40)
  ) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(colour = "black"),
    axis.ticks = element_line(colour = "black"),
    axis.text = element_text(colour = "black", size = 16),
    axis.title.y = element_text(size = 16),
    legend.title = element_blank(),
    legend.position = "none",
    plot.margin = margin(0, 20, 0, 0)
  )
plot_X_inset_woKO

## Marker genes
#load("/workdir/bl588/MSCI/figure/figure.2/marker_260601.Rda")
load("/workdir/bl588/MSCI/hormad1/marker_HORMAD1_apopGene_260701.Rda")
marker_hormad1WTKO <- marker
rm(marker)
cols <- c(
  WT = "#3A6FA1",  
  KO = "#B1352C"
)

# cols_2 <- c(
#   WT = "#6BAED6",  
#   KO = "#FB6A4A"
# )

### Hormad1 expression track
Hormad1_hormad1WTKO <- ggplot(marker_hormad1WTKO, aes(x = pst_ord_sumslide, y = Hormad1)) +
  rasterise(geom_point(aes(color = dataset), size = 0.8, alpha = 0.1), dpi = 600) +  # royal blue = #4169E1
  geom_smooth(aes(color = dataset), method = "loess", se = FALSE, linewidth = 1, span = 0.016) +
  labs(x = NULL, 
       y = "Counts") +  
  theme_minimal() +
  scale_x_continuous(expand = c(0, 0)) + 
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, max(marker_hormad1WTKO$Hormad1)+0.5, by = 13)) + 
  scale_color_manual(
    values = cols  # adjust shape symbols (circle, square, triangle, plus)
  ) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line  = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.ticks = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.text  = element_text(colour = "black", size = 16),
        axis.title.y = element_text(size = 16),
        legend.position = "none") + 
  coord_cartesian(xlim = c(2.092555, 823.8984), 
                  ylim = c(NA, max(marker_hormad1WTKO$Hormad1)+0.5)) + 
  theme(plot.margin = margin(0, 20, 0, 0))
Hormad1_hormad1WTKO
Hormad1_hormad1WTKO_inset <- ggplot(marker_hormad1WTKO, aes(x = pst_ord_sumslide, y = Hormad1)) +
  rasterise(geom_point(aes(color = dataset), size = 0.8, alpha = 0.1), dpi = 600) +  # royal blue = #4169E1
  geom_smooth(aes(color = dataset), method = "loess", se = FALSE, linewidth = 1, span = 0.016) +
  labs(x = NULL, 
       y = "Counts") +  
  theme_minimal() +
  scale_x_continuous(expand = c(0, 0)) + 
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, max(marker_hormad1WTKO$Hormad1)+0.5, by = 13)) + 
  scale_color_manual(
    values = cols  # adjust shape symbols (circle, square, triangle, plus)
  ) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line  = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.ticks = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.text  = element_text(colour = "black", size = 16),
        axis.title.y = element_text(size = 16),
        legend.position = "none") + 
  coord_cartesian(xlim = c(2.092555, 150), 
                  ylim = c(NA, max(marker_hormad1WTKO$Hormad1)+0.5)) + 
  theme(plot.margin = margin(0, 20, 0, 0))
Hormad1_hormad1WTKO_inset

Hormad1_hormad1WT <- ggplot(subset(marker_hormad1WTKO, dataset == "WT"), aes(x = pst_ord_sumslide, y = Hormad1)) +
  rasterise(geom_point(size = 0.8, alpha = 0.1), dpi = 600) +  # royal blue = #4169E1
  geom_smooth(method = "loess", se = FALSE, linewidth = 1, span = 0.016, color = "#808080") +
  labs(x = NULL, 
       y = "Counts") +  
  theme_minimal() +
  scale_x_continuous(expand = c(0, 0)) + 
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, max(marker_hormad1WTKO$Hormad1)+0.5, by = 13)) + 
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line  = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.ticks = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.text  = element_text(colour = "black", size = 16),
        axis.title.y = element_text(size = 16),
        legend.position = "none") + 
  coord_cartesian(xlim = c(2.092555, 823.8984), 
                  ylim = c(NA, max(marker_hormad1WTKO$Hormad1)+0.5)) + 
  theme(plot.margin = margin(0, 20, 0, 0))
Hormad1_hormad1WT
Hormad1_hormad1WT_inset <- ggplot(subset(marker_hormad1WTKO, dataset == "WT"), aes(x = pst_ord_sumslide, y = Hormad1)) +
  rasterise(geom_point(size = 0.8, alpha = 0.3), dpi = 600) +  # royal blue = #4169E1
  geom_smooth(method = "loess", se = FALSE, linewidth = 1, span = 0.016, color = "#808080") +
  labs(x = NULL, 
       y = "Counts") +  
  theme_minimal() +
  scale_x_continuous(expand = c(0, 0)) + 
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, max(marker_hormad1WTKO$Hormad1)+0.5, by = 13)) + 
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line  = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.ticks = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.text  = element_text(colour = "black", size = 16),
        axis.title.y = element_text(size = 16),
        legend.position = "none") + 
  coord_cartesian(xlim = c(2.092555, 150), 
                  ylim = c(NA, max(marker_hormad1WTKO$Hormad1)+0.5)) + 
  theme(plot.margin = margin(0, 20, 0, 0))
Hormad1_hormad1WT_inset

#### Hormad1 from 4 WT datasets
load("/workdir/bl588/MSCI/figure/figure.2/marker_260601.Rda")
wt_cols <- c(
  WT1 = "#009E73",  
  WT2 = "#0072B2",  
  WT3 = "#D55E00",  
  WT4 = "#CC79A7"   
)

Stra8 <- ggplot(marker, aes(x = pst_ord_sumslide, y = Stra8)) +
  rasterise(geom_point(aes(color = dataset), size = 0.8, alpha = 0.1), dpi = 600) +  # royal blue = #4169E1
  geom_smooth(method = "loess", se = FALSE, linewidth = 1, span = 0.003, color = "black") +
  labs(x = NULL, 
       y = "Counts") +  
  theme_minimal() +
  scale_x_continuous(expand = c(0, 0)) + 
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, max(marker$Stra8)+10, by = 200)) + 
  scale_color_manual(
    values = wt_cols  # adjust shape symbols (circle, square, triangle, plus)
  ) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line  = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.ticks = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.text  = element_text(colour = "black", size = 16),
        axis.title.y = element_text(size = 16),
        legend.position = "none") + 
  coord_cartesian(xlim = c(2.092555, 823.8984), 
                  ylim = c(NA, max(marker$Stra8)+10)) + 
  theme(plot.margin = margin(0, 20, 0, 0))
Stra8
Stra8_inset <- ggplot(marker, aes(x = pst_ord_sumslide, y = Stra8)) +
  rasterise(geom_point(aes(color = dataset), size = 0.8, alpha = 0.5), dpi = 600) +  # royal blue = #4169E1
  geom_smooth(method = "loess", se = FALSE, linewidth = 1, span = 0.003, color = "black") +
  labs(x = NULL, 
       y = "Counts") +  
  theme_minimal() +
  scale_x_continuous(expand = c(0, 0)) + 
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, max(marker$Stra8)+10, by = 200)) + 
  scale_color_manual(
    values = wt_cols  # adjust shape symbols (circle, square, triangle, plus)
  ) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line  = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.ticks = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.text  = element_text(colour = "black", size = 16),
        axis.title.y = element_text(size = 16),
        legend.position = "none") + 
  coord_cartesian(xlim = c(2.092555, 150), 
                  ylim = c(NA, max(marker$Stra8)+10)) + 
  theme(plot.margin = margin(0, 20, 0, 0))
Stra8_inset
Gm960 <- ggplot(marker, aes(x = pst_ord_sumslide, y = Gm960)) +
  rasterise(geom_point(aes(color = dataset), size = 0.8, alpha = 0.1), dpi = 600) +  # royal blue = #4169E1
  geom_smooth(method = "loess", se = FALSE, linewidth = 1, span = 0.003, color = "black") +
  labs(x = NULL, 
       y = "Counts") +  
  theme_minimal() +
  scale_x_continuous(expand = c(0, 0)) + 
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, max(marker$Gm960)+1, by = 15)) + 
  scale_color_manual(
    values = wt_cols  # adjust shape symbols (circle, square, triangle, plus)
  ) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line  = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.ticks = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.text  = element_text(colour = "black", size = 16),
        axis.title.y = element_text(size = 16),
        legend.position = "none") + 
  coord_cartesian(xlim = c(2.092555, 823.8984), 
                  ylim = c(NA, max(marker$Gm960)+1)) + 
  theme(plot.margin = margin(0, 20, 0, 0))
Gm960
Gm960_inset <- ggplot(marker, aes(x = pst_ord_sumslide, y = Gm960)) +
  rasterise(geom_point(aes(color = dataset), size = 0.8, alpha = 0.5), dpi = 600) +  # royal blue = #4169E1
  geom_smooth(method = "loess", se = FALSE, linewidth = 1, span = 0.003, color = "black") +
  labs(x = NULL, 
       y = "Counts") +  
  theme_minimal() +
  scale_x_continuous(expand = c(0, 0)) + 
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, max(marker$Gm960)+1, by = 15)) + 
  scale_color_manual(
    values = wt_cols  # adjust shape symbols (circle, square, triangle, plus)
  ) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line  = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.ticks = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.text  = element_text(colour = "black", size = 16),
        axis.title.y = element_text(size = 16),
        legend.position = "none") + 
  coord_cartesian(xlim = c(2.092555, 150), 
                  ylim = c(NA, max(marker$Gm960)+1)) + 
  theme(plot.margin = margin(0, 20, 0, 0))
Gm960_inset
Dazl <- ggplot(marker, aes(x = pst_ord_sumslide, y = Dazl)) +
  rasterise(geom_point(aes(color = dataset), size = 0.8, alpha = 0.1), dpi = 600) +  # royal blue = #4169E1
  geom_smooth(method = "loess", se = FALSE, linewidth = 1, span = 0.003, color = "black") +
  labs(x = NULL, 
       y = "Counts") +  
  theme_minimal() +
  scale_x_continuous(expand = c(0, 0)) + 
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, max(marker$Dazl)+10, by = 250)) + 
  scale_color_manual(
    values = wt_cols  # adjust shape symbols (circle, square, triangle, plus)
  ) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line  = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.ticks = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.text  = element_text(colour = "black", size = 16),
        axis.title.y = element_text(size = 16),
        legend.position = "none") + 
  coord_cartesian(xlim = c(2.092555, 823.8984), 
                  ylim = c(NA, max(marker$Dazl)+10)) + 
  theme(plot.margin = margin(0, 20, 0, 0))
Dazl
Dazl_inset <- ggplot(marker, aes(x = pst_ord_sumslide, y = Dazl)) +
  rasterise(geom_point(aes(color = dataset), size = 0.8, alpha = 0.5), dpi = 600) +  # royal blue = #4169E1
  geom_smooth(method = "loess", se = FALSE, linewidth = 1, span = 0.003, color = "black") +
  labs(x = NULL, 
       y = "Counts") +  
  theme_minimal() +
  scale_x_continuous(expand = c(0, 0)) + 
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, max(marker$Dazl)+10, by = 250)) + 
  scale_color_manual(
    values = wt_cols  # adjust shape symbols (circle, square, triangle, plus)
  ) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line  = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.ticks = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.text  = element_text(colour = "black", size = 16),
        axis.title.y = element_text(size = 16),
        legend.position = "none") + 
  coord_cartesian(xlim = c(2.092555, 150), 
                  ylim = c(NA, max(marker$Dazl)+10)) + 
  theme(plot.margin = margin(0, 20, 0, 0))
Dazl_inset
Id4 <- ggplot(marker, aes(x = pst_ord_sumslide, y = Id4)) +
  rasterise(geom_point(aes(color = dataset), size = 0.8, alpha = 0.1), dpi = 600) +  # royal blue = #4169E1
  geom_smooth(method = "loess", se = FALSE, linewidth = 1, span = 0.003, color = "black") +
  labs(x = NULL, 
       y = "Counts") +  
  theme_minimal() +
  scale_x_continuous(expand = c(0, 0)) + 
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, max(marker$Id4)+10, by = 70)) + 
  scale_color_manual(
    values = wt_cols  # adjust shape symbols (circle, square, triangle, plus)
  ) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line  = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.ticks = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.text  = element_text(colour = "black", size = 16),
        axis.title.y = element_text(size = 16),
        legend.position = "none") + 
  coord_cartesian(xlim = c(2.092555, 823.8984), 
                  ylim = c(NA, max(marker$Id4)+10)) + 
  theme(plot.margin = margin(0, 20, 0, 0))
Id4
Id4_inset <- ggplot(marker, aes(x = pst_ord_sumslide, y = Id4)) +
  rasterise(geom_point(aes(color = dataset), size = 0.8, alpha = 0.5), dpi = 600) +  # royal blue = #4169E1
  geom_smooth(method = "loess", se = FALSE, linewidth = 1, span = 0.003, color = "black") +
  labs(x = NULL, 
       y = "Counts") +  
  theme_minimal() +
  scale_x_continuous(expand = c(0, 0)) + 
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, max(marker$Id4)+10, by = 70)) + 
  scale_color_manual(
    values = wt_cols  # adjust shape symbols (circle, square, triangle, plus)
  ) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line  = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.ticks = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.text  = element_text(colour = "black", size = 16),
        axis.title.y = element_text(size = 16),
        legend.position = "none") + 
  coord_cartesian(xlim = c(2.092555, 150), 
                  ylim = c(NA, max(marker$Id4)+10)) + 
  theme(plot.margin = margin(0, 20, 0, 0))
Id4_inset
Hormad1 <- ggplot(marker, aes(x = pst_ord_sumslide, y = Hormad1)) +
  rasterise(geom_point(aes(color = dataset), size = 0.8, alpha = 0.1), dpi = 600) +  # royal blue = #4169E1
  geom_smooth(method = "loess", se = FALSE, linewidth = 1, span = 0.003, color = "black") +
  labs(x = NULL, 
       y = "Counts") +  
  theme_minimal() +
  scale_x_continuous(expand = c(0, 0)) + 
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, max(marker$Hormad1)+10, by = 300)) + 
  scale_color_manual(
    values = wt_cols  # adjust shape symbols (circle, square, triangle, plus)
  ) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line  = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.ticks = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.text  = element_text(colour = "black", size = 16),
        axis.title.y = element_text(size = 16),
        legend.position = "none") + 
  coord_cartesian(xlim = c(2.092555, 823.8984), 
                  ylim = c(NA, max(marker$Hormad1)+10)) + 
  theme(plot.margin = margin(0, 20, 0, 0))
Hormad1
Hormad1_inset <- ggplot(marker, aes(x = pst_ord_sumslide, y = Hormad1)) +
  rasterise(geom_point(aes(color = dataset), size = 0.8, alpha = 0.5), dpi = 600) +  # royal blue = #4169E1
  geom_smooth(method = "loess", se = FALSE, linewidth = 1, span = 0.003, color = "black") +
  labs(x = NULL, 
       y = "Counts") +  
  theme_minimal() +
  scale_x_continuous(expand = c(0, 0)) + 
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, max(marker$Hormad1)+10, by = 100)) + 
  scale_color_manual(
    values = wt_cols  # adjust shape symbols (circle, square, triangle, plus)
  ) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line  = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.ticks = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.text  = element_text(colour = "black", size = 16),
        axis.title.y = element_text(size = 16),
        legend.position = "none") + 
  coord_cartesian(xlim = c(2.092555, 150), 
                  ylim = c(NA, 310)) + 
  theme(plot.margin = margin(0, 20, 0, 0))
Hormad1_inset

#### Hormad1 from Spo11 WT dataset
marker_spo11WT <- subset(marker, dataset == "WT2")
unique(marker_spo11WT$dataset)

##### For geom_line
marker_spo11WT_smooth <- marker_spo11WT %>%
  
  arrange(pst_ord_sumslide) %>%
  # Sort rows by pseudotime so neighboring rows represent neighboring
  # positions along the pseudotime trajectory.
  
  mutate( # mutate() keeps all existing columns and adds these three new columns:
    Stra8_smooth = rollmean(
      Stra8, # Values to smooth: autosomal counts.
      k = 21, # Calculate each mean using 21 neighboring observations.
      fill = NA, # Assign NA where a complete 21-point window is unavailable, such as at the beginning and end of the trajectory.
      align = "center" # Center the 21-point window on the current observation: 10 before + current point + 10 after.
      ## In other words, the rolling mean at a given row is calculated from: 10 observations before + the current observation + 10 observations after = 21 observations
    ),
    
    Gm960_smooth = rollmean(
      Gm960, # X-chromosome counts
      k = 21,
      fill = NA,
      align = "center"
    ),
    
    Dazl_smooth = rollmean(
      Dazl, # X-chromosome z-score
      k = 21,
      fill = NA,
      align = "center"
    ),
    
    Id4_smooth = rollmean(
      Id4, # X-chromosome z-score
      k = 21,
      fill = NA,
      align = "center"
    ),
    
    Hormad1_smooth = rollmean(
      Hormad1, # X-chromosome z-score
      k = 21,
      fill = NA,
      align = "center"
    )
  )
identical(marker_spo11WT, marker_spo11WT_smooth[,1:16]) # Returns TRUE

Hormad1_spo11WT <- ggplot(marker_spo11WT, aes(x = pst_ord_sumslide, y = Hormad1)) +
  rasterise(geom_point(size = 0.8, alpha = 0.1), dpi = 600) +  # royal blue = #4169E1
  geom_line(data = marker_spo11WT_smooth, aes(x = pst_ord_sumslide, y = Hormad1_smooth), colour = "#808080", linewidth = 0.5) + 
  labs(x = NULL, 
       y = "Counts") +  
  theme_minimal() +
  scale_x_continuous(expand = c(0, 0)) + 
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, 500, by = 240)) + 
  # scale_color_manual(
  #   values = wt_cols  # adjust shape symbols (circle, square, triangle, plus)
  # ) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line  = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.ticks = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.text  = element_text(colour = "black", size = 16),
        axis.title.y = element_text(size = 16),
        legend.position = "none") + 
  coord_cartesian(xlim = c(2.092555, 823.8984), 
                  ylim = c(NA, 500)) + 
  theme(plot.margin = margin(0, 20, 0, 0))
Hormad1_spo11WT
Hormad1_spo11WT_inset <- ggplot(marker_spo11WT, aes(x = pst_ord_sumslide, y = Hormad1)) +
  rasterise(geom_point(size = 0.8, alpha = 0.3), dpi = 600) +  # royal blue = #4169E1
  geom_line(data = marker_spo11WT_smooth, aes(x = pst_ord_sumslide, y = Hormad1_smooth), colour = "#808080", linewidth = 0.5) + 
  labs(x = NULL, 
       y = "Counts") +  
  theme_minimal() +
  scale_x_continuous(expand = c(0, 0)) + 
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, 500, by = 240)) + 
  # scale_color_manual(
  #   values = wt_cols  # adjust shape symbols (circle, square, triangle, plus)
  # ) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line  = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.ticks = element_line(colour = "black"), # You can add lindwidth = 0.4 if you want the line to be thinner.
        axis.text  = element_text(colour = "black", size = 16),
        axis.title.y = element_text(size = 16),
        legend.position = "none") + 
  coord_cartesian(xlim = c(2.092555, 150), 
                  ylim = c(NA, 500)) + 
  theme(plot.margin = margin(0, 20, 0, 0))
Hormad1_spo11WT_inset

# Combined plot
combined.plot_inset <- 
  plot_auto_inset +
  plot_X_inset + 
  Hormad1_spo11WT_inset +
  Hormad1_hormad1WT_inset +
  Hormad1_inset + 
  Stra8_inset +
  Gm960_inset +
  Dazl_inset +
  Id4_inset + 
  plot_layout(ncol = 1, heights = c(3, 3, 1, 1, 1, 1, 1, 1, 1))
pdf("combined.plot_hormad1Binding_spo11WThormad1KO_25percent_Hormad1Level_260929.pdf", width = 6, height = 14)
combined.plot_inset
dev.off()

save(plot_auto_inset, file = "/workdir/bl588/MSCI/hormad1/plot_auto_inset_261118.Rda")
save(plot_X_inset, file = "/workdir/bl588/MSCI/hormad1/plot_X_inset_261118.Rda")
save(Hormad1_spo11WT_inset, file = "/workdir/bl588/MSCI/hormad1/Hormad1_spo11WT_inset_261118.Rda")

# 여기까지 한 번에 돌려도 됨: 확인 완료 on 260922

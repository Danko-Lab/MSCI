# ------------------------------------------------------------------------------
# Scatterplot: HORMAD1 Binding VS Pausing Index---------------------------------
# ------------------------------------------------------------------------------

# Query pausing, elongation, transcriptional acivity, pausing index for active genes in L/Z ----------------------------------------

setwd("/workdir/bl588/MSCI/hormad1")

library(dplyr)
library(ggplot2)
library(ggpointdensity)
library(viridis)
library(scales)

load("/workdir/bl588/MSCI/hormad1/pause_max_txn_260902.Rda")
load("/workdir/bl588/MSCI/hormad1/hormad1Binding_activeTSS_LZ_sorted_260902.Rda") # HORMAD1 binding signal for active genes in L/Z
colnames(hormad1Binding_LZ_sorted) <- c("Chr", "Start", "End", "Gene_id", "Gene_symbol", "Strand", "HORMAD1")    

## Check whether any duplicated gene symbols exist
anyDuplicated(hormad1Binding_LZ_sorted$gene_symbol) # Returns 0

## cbind two data frames
hormad1_pause <- cbind(hormad1Binding_LZ_sorted, pause_max_txn[match(hormad1Binding_LZ_sorted$Gene_symbol, pause_max_txn$gene_name), ])
identical(rownames(hormad1Binding_LZ_sorted), rownames(hormad1_pause)) # Returns TRUE
sum(is.na(hormad1_pause$gene_name)) # Returns 0

## Subset by chromosome
unique(hormad1_pause$Chr)
### Autosome
hormad1_pause_auto <- subset(hormad1_pause, !(Chr %in% c("chrX", "chrY")))
unique(hormad1_pause_auto$Chr)
hormad1_pause_auto <- hormad1_pause_auto[order(hormad1_pause_auto[, "HORMAD1"], decreasing = TRUE), ]

### X
hormad1_pause_X <- subset(hormad1_pause, Chr == "chrX")
unique(hormad1_pause_X$Chr)
hormad1_pause_X <- hormad1_pause_X[order(hormad1_pause_X[, "HORMAD1"], decreasing = TRUE), ]

# Boxplot: Top 25% HORMAD1 binding VS Bottom 25% HORMAD1 binding ---------------

top_cutoff <- quantile(hormad1_pause$HORMAD1, 0.75, na.rm = TRUE)
bottom_cutoff <- quantile(hormad1_pause$HORMAD1, 0.25, na.rm = TRUE)

hormad1_PI_compare <- hormad1_pause %>%
  filter(HORMAD1 >= top_cutoff | HORMAD1 <= bottom_cutoff) %>% # Keep only genes in the top 25% or bottom 25% of HORMAD1 binding. | means OR. 
  mutate( # mutate() creates a new column.
    group = ifelse(HORMAD1 >= top_cutoff,
                   "Top 25%",
                   "Bottom 25%")
  )
hormad1_PI_compare$group <- factor(
  hormad1_PI_compare$group,
  levels = c("Top 25%", "Bottom 25%")
)
table(hormad1_PI_compare$group)

# Autosome
top_cutoff_auto <- quantile(hormad1_pause_auto$HORMAD1, 0.75, na.rm = TRUE)
bottom_cutoff_auto <- quantile(hormad1_pause_auto$HORMAD1, 0.25, na.rm = TRUE)

hormad1_PI_compare_auto <- hormad1_pause_auto %>%
  filter(HORMAD1 >= top_cutoff_auto | HORMAD1 <= bottom_cutoff_auto) %>% # Keep only genes in the top 25% or bottom 25% of HORMAD1 binding. | means OR. 
  mutate( # mutate() creates a new column.
    group = ifelse(HORMAD1 >= top_cutoff_auto,
                   "Top 25%",
                   "Bottom 25%")
  )
hormad1_PI_compare_auto$group <- factor(
  hormad1_PI_compare_auto$group,
  levels = c("Top 25%", "Bottom 25%")
)
table(hormad1_PI_compare_auto$group)

# X
top_cutoff_X <- quantile(hormad1_pause_X$HORMAD1, 0.75, na.rm = TRUE)
bottom_cutoff_X <- quantile(hormad1_pause_X$HORMAD1, 0.25, na.rm = TRUE)

hormad1_PI_compare_X <- hormad1_pause_X %>%
  filter(HORMAD1 >= top_cutoff_X | HORMAD1 <= bottom_cutoff_X) %>% # Keep only genes in the top 25% or bottom 25% of HORMAD1 binding. | means OR. 
  mutate( # mutate() creates a new column.
    group = ifelse(HORMAD1 >= top_cutoff_X,
                   "Top 25%",
                   "Bottom 25%")
  )
hormad1_PI_compare_X$group <- factor(
  hormad1_PI_compare_X$group,
  levels = c("Top 25%", "Bottom 25%")
)
table(hormad1_PI_compare_X$group)

# Statistics
wilcox.test(
  txn.norm ~ group,
  data = hormad1_PI_compare
)

wilcox.test(
  pause.norm ~ group,
  data = hormad1_PI_compare
)

wilcox.test(
  gb.norm ~ group,
  data = hormad1_PI_compare
)

wilcox.test(
  PI ~ group,
  data = hormad1_PI_compare
)

## Autosome
wilcox.test(
  txn.norm ~ group,
  data = hormad1_PI_compare_auto
)

wilcox.test(
  pause.norm ~ group,
  data = hormad1_PI_compare_auto
)

wilcox.test(
  gb.norm ~ group,
  data = hormad1_PI_compare_auto
)

wilcox.test(
  PI ~ group,
  data = hormad1_PI_compare_auto
)

## X
wilcox.test(
  txn.norm ~ group,
  data = hormad1_PI_compare_X
)

wilcox.test(
  pause.norm ~ group,
  data = hormad1_PI_compare_X
)

wilcox.test(
  gb.norm ~ group,
  data = hormad1_PI_compare_X
)

wilcox.test(
  PI ~ group,
  data = hormad1_PI_compare_X
)

# Combine autosome and X for plotting

hormad1_PI_compare_combined <- bind_rows(
  hormad1_PI_compare_auto %>%
    mutate(chromosome_group = "Autosome"),
  
  hormad1_PI_compare_X %>%
    mutate(chromosome_group = "X")
) %>%
  mutate(
    plot_group = interaction( # interaction() combines two (or more) variables into a single categorical variable.
      chromosome_group,
      group,
      sep = "\n"
    ),
    plot_group = factor(
      plot_group,
      levels = c(
        "Autosome\nTop 25%",
        "Autosome\nBottom 25%",
        "X\nTop 25%",
        "X\nBottom 25%"
      )
    )
  )

## (Optional) Sanity check
check <- rbind(hormad1_PI_compare_auto, hormad1_PI_compare_X)
identical(rownames(hormad1_PI_compare_combined), rownames(check)) # Returns TRUE
identical(rownames(hormad1_PI_compare_combined$Gene_id), rownames(check$Gene_id)) # Returns TRUE
identical(rownames(hormad1_PI_compare_combined$pause.norm), rownames(check$pause.norm)) # Returns TRUE

## Plotting
pdf("box_hormad1TopBottom_25percent_260910_Bonferroni_261209.pdf", width = 7, height = 3.2)

### Pause

ymax_combined_0 <- max(hormad1_PI_compare_combined$txn.norm, na.rm = TRUE)

ggplot(
  hormad1_PI_compare_combined,
  aes(
    x = plot_group,
    y = txn.norm,
    fill = group
  )
) +
  geom_boxplot(
    width = 0.55,
    outlier.shape = NA,
    linewidth = 0.35,
    color = "black"
  ) +
  scale_fill_manual(
    values = c(
      "Top 25%" = "#08306B",
      "Bottom 25%" = "#6BAED6"
    )
  ) +
  scale_y_continuous(
    trans = "log10",
    labels = trans_format("log10", math_format(10^.x))
  ) +
  
  # Autosome significance bar
  annotate(
    "segment",
    x = 1, xend = 2,
    y = ymax_combined_0 * 1.8,
    yend = ymax_combined_0 * 1.8,
    linewidth = 0.35
  ) +
  annotate(
    "segment",
    x = 1, xend = 1,
    y = ymax_combined_0 * 1.5,
    yend = ymax_combined_0 * 1.8,
    linewidth = 0.35
  ) +
  annotate(
    "segment",
    x = 2, xend = 2,
    y = ymax_combined_0 * 1.5,
    yend = ymax_combined_0 * 1.8,
    linewidth = 0.35
  ) +
  annotate(
    "text",
    x = 1.5,
    y = ymax_combined_0 * 2.1,
    label = "***",
    size = 7
  ) +
  
  # X-chromosome significance bar
  annotate(
    "segment",
    x = 3, xend = 4,
    y = ymax_combined_0 * 1.8,
    yend = ymax_combined_0 * 1.8,
    linewidth = 0.35
  ) +
  annotate(
    "segment",
    x = 3, xend = 3,
    y = ymax_combined_0 * 1.5,
    yend = ymax_combined_0 * 1.8,
    linewidth = 0.35
  ) +
  annotate(
    "segment",
    x = 4, xend = 4,
    y = ymax_combined_0 * 1.5,
    yend = ymax_combined_0 * 1.8,
    linewidth = 0.35
  ) +
  annotate(
    "text",
    x = 3.5,
    y = ymax_combined_0 * 2.1,
    label = "NS",
    size = 5,
    vjust = 0
  ) +
  
  coord_cartesian(
    ylim = c(NA, ymax_combined_0 * 2.5),
    clip = "off"
  ) +
  labs(
    x = NULL,
    y = "Read density"
  ) +
  theme_classic(base_size = 18) +
  theme(
    axis.line = element_line(
      linewidth = 0.35,
      color = "black"
    ),
    axis.ticks = element_line(
      linewidth = 0.35,
      color = "black"
    ),
    axis.ticks.length = unit(1.5, "mm"),
    axis.text.x = element_text(
      color = "black",
      size = 16,
      margin = margin(t = 6)
    ),
    axis.text.y = element_text(
      color = "black",
      size = 16,
      margin = margin(r = 4)
    ),
    axis.title.y = element_text(
      color = "black",
      size = 18,
      margin = margin(r = 7)
    ),
    legend.position = "none"
  )

ymax_combined <- max(hormad1_PI_compare_combined$pause.norm, na.rm = TRUE)

ggplot(
  hormad1_PI_compare_combined,
  aes(
    x = plot_group,
    y = pause.norm,
    fill = group
  )
) +
  geom_boxplot(
    width = 0.55,
    outlier.shape = NA,
    linewidth = 0.35,
    color = "black"
  ) +
  scale_fill_manual(
    values = c(
      "Top 25%" = "#08306B",
      "Bottom 25%" = "#6BAED6"
    )
  ) +
  scale_y_continuous(
    trans = "log10",
    labels = trans_format("log10", math_format(10^.x))
  ) +
  
  # Autosome significance bar
  annotate(
    "segment",
    x = 1, xend = 2,
    y = ymax_combined * 1.8,
    yend = ymax_combined * 1.8,
    linewidth = 0.35
  ) +
  annotate(
    "segment",
    x = 1, xend = 1,
    y = ymax_combined * 1.5,
    yend = ymax_combined * 1.8,
    linewidth = 0.35
  ) +
  annotate(
    "segment",
    x = 2, xend = 2,
    y = ymax_combined * 1.5,
    yend = ymax_combined * 1.8,
    linewidth = 0.35
  ) +
  annotate(
    "text",
    x = 1.5,
    y = ymax_combined * 2.1,
    label = "***",
    size = 7
  ) +
  
  # X-chromosome significance bar
  annotate(
    "segment",
    x = 3, xend = 4,
    y = ymax_combined * 1.8,
    yend = ymax_combined * 1.8,
    linewidth = 0.35
  ) +
  annotate(
    "segment",
    x = 3, xend = 3,
    y = ymax_combined * 1.5,
    yend = ymax_combined * 1.8,
    linewidth = 0.35
  ) +
  annotate(
    "segment",
    x = 4, xend = 4,
    y = ymax_combined * 1.5,
    yend = ymax_combined * 1.8,
    linewidth = 0.35
  ) +
  annotate(
    "text",
    x = 3.5,
    y = ymax_combined * 2.1,
    label = "***",
    size = 7
  ) +
  
  coord_cartesian(
    ylim = c(NA, ymax_combined * 2.5),
    clip = "off"
  ) +
  labs(
    x = NULL,
    y = "Read density"
  ) +
  theme_classic(base_size = 18) +
  theme(
    axis.line = element_line(
      linewidth = 0.35,
      color = "black"
    ),
    axis.ticks = element_line(
      linewidth = 0.35,
      color = "black"
    ),
    axis.ticks.length = unit(1.5, "mm"),
    axis.text.x = element_text(
      color = "black",
      size = 16,
      margin = margin(t = 6)
    ),
    axis.text.y = element_text(
      color = "black",
      size = 16,
      margin = margin(r = 4)
    ),
    axis.title.y = element_text(
      color = "black",
      size = 18,
      margin = margin(r = 7)
    ),
    legend.position = "none"
  )

### Elongation
ymax_combined_2 <- max(hormad1_PI_compare_combined$gb.norm, na.rm = TRUE)

ggplot(
  hormad1_PI_compare_combined,
  aes(
    x = plot_group,
    y = gb.norm,
    fill = group
  )
) +
  geom_boxplot(
    width = 0.55,
    outlier.shape = NA,
    linewidth = 0.35,
    color = "black"
  ) +
  scale_fill_manual(
    values = c(
      "Top 25%" = "#08306B",
      "Bottom 25%" = "#6BAED6"
    )
  ) +
  scale_y_continuous(
    trans = "log10",
    labels = trans_format("log10", math_format(10^.x))
  ) +
  
  # Autosome significance bar
  annotate(
    "segment",
    x = 1, xend = 2,
    y = ymax_combined_2 * 1.8,
    yend = ymax_combined_2 * 1.8,
    linewidth = 0.35
  ) +
  annotate(
    "segment",
    x = 1, xend = 1,
    y = ymax_combined_2 * 1.5,
    yend = ymax_combined_2 * 1.8,
    linewidth = 0.35
  ) +
  annotate(
    "segment",
    x = 2, xend = 2,
    y = ymax_combined_2 * 1.5,
    yend = ymax_combined_2 * 1.8,
    linewidth = 0.35
  ) +
  annotate(
    "text",
    x = 1.5,
    y = ymax_combined_2 * 2.1,
    label = "***",
    size = 7
  ) +
  
  # X-chromosome significance bar
  annotate(
    "segment",
    x = 3, xend = 4,
    y = ymax_combined_2 * 1.8,
    yend = ymax_combined_2 * 1.8,
    linewidth = 0.35
  ) +
  annotate(
    "segment",
    x = 3, xend = 3,
    y = ymax_combined_2 * 1.5,
    yend = ymax_combined_2 * 1.8,
    linewidth = 0.35
  ) +
  annotate(
    "segment",
    x = 4, xend = 4,
    y = ymax_combined_2 * 1.5,
    yend = ymax_combined_2 * 1.8,
    linewidth = 0.35
  ) +
  annotate(
    "text",
    x = 3.5,
    y = ymax_combined_2 * 2.1,
    label = "NS",
    size = 5,
    vjust = 0
  ) +
  
  coord_cartesian(
    ylim = c(NA, ymax_combined_2 * 2.5),
    clip = "off"
  ) +
  labs(
    x = NULL,
    y = "Read density"
  ) +
  theme_classic(base_size = 18) +
  theme(
    axis.line = element_line(
      linewidth = 0.35,
      color = "black"
    ),
    axis.ticks = element_line(
      linewidth = 0.35,
      color = "black"
    ),
    axis.ticks.length = unit(1.5, "mm"),
    axis.text.x = element_text(
      color = "black",
      size = 16,
      margin = margin(t = 6)
    ),
    axis.text.y = element_text(
      color = "black",
      size = 16,
      margin = margin(r = 4)
    ),
    axis.title.y = element_text(
      color = "black",
      size = 18,
      margin = margin(r = 7)
    ),
    legend.position = "none"
  )

### Pausing index
ymax_combined_3 <- max(hormad1_PI_compare_combined$PI, na.rm = TRUE)

ggplot(
  hormad1_PI_compare_combined,
  aes(
    x = plot_group,
    y = PI,
    fill = group
  )
) +
  geom_boxplot(
    width = 0.55,
    outlier.shape = NA,
    linewidth = 0.35,
    color = "black"
  ) +
  scale_fill_manual(
    values = c(
      "Top 25%" = "#08306B",
      "Bottom 25%" = "#6BAED6"
    )
  ) +
  scale_y_continuous(
    trans = "log10",
    labels = trans_format("log10", math_format(10^.x))
  ) +
  
  # Autosome significance bar
  annotate(
    "segment",
    x = 1, xend = 2,
    y = ymax_combined_3 * 1.8,
    yend = ymax_combined_3 * 1.8,
    linewidth = 0.35
  ) +
  annotate(
    "segment",
    x = 1, xend = 1,
    y = ymax_combined_3 * 1.5,
    yend = ymax_combined_3 * 1.8,
    linewidth = 0.35
  ) +
  annotate(
    "segment",
    x = 2, xend = 2,
    y = ymax_combined_3 * 1.5,
    yend = ymax_combined_3 * 1.8,
    linewidth = 0.35
  ) +
  annotate(
    "text",
    x = 1.5,
    y = ymax_combined_3 * 2.1,
    label = "***",
    size = 7
  ) +
  
  # X-chromosome significance bar
  annotate(
    "segment",
    x = 3, xend = 4,
    y = ymax_combined_3 * 1.8,
    yend = ymax_combined_3 * 1.8,
    linewidth = 0.35
  ) +
  annotate(
    "segment",
    x = 3, xend = 3,
    y = ymax_combined_3 * 1.5,
    yend = ymax_combined_3 * 1.8,
    linewidth = 0.35
  ) +
  annotate(
    "segment",
    x = 4, xend = 4,
    y = ymax_combined_3 * 1.5,
    yend = ymax_combined_3 * 1.8,
    linewidth = 0.35
  ) +
  annotate(
    "text",
    x = 3.5,
    y = ymax_combined_3 * 2.1,
    label = "*",
    size = 7
  ) +
  
  coord_cartesian(
    ylim = c(NA, ymax_combined_3 * 2.5),
    clip = "off"
  ) +
  labs(
    x = NULL,
    y = "Pausing index"
  ) +
  theme_classic(base_size = 18) +
  theme(
    axis.line = element_line(
      linewidth = 0.35,
      color = "black"
    ),
    axis.ticks = element_line(
      linewidth = 0.35,
      color = "black"
    ),
    axis.ticks.length = unit(1.5, "mm"),
    axis.text.x = element_text(
      color = "black",
      size = 16,
      margin = margin(t = 6)
    ),
    axis.text.y = element_text(
      color = "black",
      size = 16,
      margin = margin(r = 4)
    ),
    axis.title.y = element_text(
      color = "black",
      size = 18,
      margin = margin(r = 7)
    ),
    legend.position = "none"
  )

dev.off()

# 여기까지 한 번에 돌려도 됨(확인 완료 on 260902)
# 점심 먹고 와서 처음부터 끝까지 다시 한 번 돌리고 플랏 슬라이드에 붙여넣기

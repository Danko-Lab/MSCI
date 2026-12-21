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
library(purrr)
library(tidyr)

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

# ------------------------------------------------------------------------------
# Match txn level and compare pausing index ------------------------------------
# ------------------------------------------------------------------------------

# Step 1. Define a matching function and data frame ----------------------------

# Match two sets of genes based on transcriptional activity.
# Each row in the output represents ONE matched gene pair.

match_genes <- function(reference, candidates, caliper = 0.15) {
  
  reference <- reference[sample.int(nrow(reference)), , drop = FALSE] # sample.int(nrow(reference)): Randomly rearranges the row numbers.
  
  matches <- list()
  k <- 0
  
  for (i in seq_len(nrow(reference))) { # seq_len(n) generates a sequence of integers from 1 to n.
    
    if (nrow(candidates) == 0) break # break: Immediately exits the entire for loop. --> “If there are no candidate genes left to match, stop the loop.”
    
    # Find the candidate gene with the closest transcriptional activity
    differences <- abs(candidates$log_txn - reference$log_txn[i])
    j <- which.min(differences)
    
    # Skip if transcriptional activities are too different
    if (differences[j] > caliper) next # “If the closest candidate gene is still too different in transcriptional activity, skip the current reference gene and move to the next one.”
    
    # Save the matched pair
    k <- k + 1 # This line increases the number of successfully matched gene pairs by 1.
    
    matches[[k]] <- tibble( # tibble() creates a table (data frame) containing the information you specify.
      reference_gene = reference$Gene_symbol[i],
      matched_gene = candidates$Gene_symbol[j],
      reference_activity = reference$log_txn[i],
      matched_activity = candidates$log_txn[j],
      reference_PI = reference$PI[i],
      matched_PI = candidates$PI[j],
      log_PI_difference = reference$log_PI[i] - candidates$log_PI[j]
    )
    
    # Remove the selected candidate so it cannot be matched again
    candidates <- candidates[-j, , drop = FALSE]
  }
  
  bind_rows(matches)
}

# Prepare data for matching
dat <- hormad1_PI_compare_combined %>%
  filter(
    is.finite(txn.norm),
    txn.norm > 0,
    is.finite(PI),
    PI > 0
  ) %>%
  mutate(
    log_txn = log10(txn.norm),
    log_PI = log10(PI)
  )

# Step 2. Define the two biological comparisons --------------------------------

# Analysis: Top vs Bottom HORMAD1 binding
# Top genes are the reference; Bottom genes are matched to them.

match_binding <- function() {
  
  bind_rows(
    
    "Autosome" = match_genes(
      filter(dat, chromosome_group == "Autosome", group == "Top 25%"),
      filter(dat, chromosome_group == "Autosome", group == "Bottom 25%")
    ),
    
    "X" = match_genes(
      filter(dat, chromosome_group == "X", group == "Top 25%"),
      filter(dat, chromosome_group == "X", group == "Bottom 25%")
    ),
    
    .id = "comparison"
  )
}


# Run analysis
set.seed(123)

matched_binding <- match_binding()

# ------------------------------------------------------------------------------
# Step 3. Prepare matched data for boxplots ------------------------------------
# ------------------------------------------------------------------------------

# Analysis: Top vs Bottom HORMAD1 binding

matched_binding_plot <- matched_binding %>%
  pivot_longer(
    cols = c(reference_PI, matched_PI),
    names_to = "binding_type",
    values_to = "PI"
  ) %>%
  mutate(
    chromosome_group = comparison,
    group = ifelse(
      binding_type == "reference_PI", "Top 25%", "Bottom 25%"
    ),
    plot_group = factor(
      paste(chromosome_group, group, sep = "\n"),
      levels = c(
        "Autosome\nTop 25%",
        "Autosome\nBottom 25%",
        "X\nTop 25%",
        "X\nBottom 25%"
      )
    )
  )

# Statistics

matched_binding %>%
  group_by(comparison) %>%
  summarise(
    n_pairs = n(),
    p_value = wilcox.test(
      reference_PI,
      matched_PI,
      paired = TRUE
    )$p.value
  )

# ------------------------------------------------------------------------------
# Boxplot: Autosome vs X after transcriptional activity matching ---------------
# ------------------------------------------------------------------------------

ymax_binding <- max(matched_binding_plot$PI, na.rm = TRUE)

ggplot(
  matched_binding_plot,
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
  
  # Autosome: Top vs Bottom (p = 3.34e-39)
  annotate(
    "segment",
    x = 1, xend = 2,
    y = ymax_binding * 1.8,
    yend = ymax_binding * 1.8,
    linewidth = 0.35
  ) +
  annotate(
    "segment",
    x = 1, xend = 1,
    y = ymax_binding * 1.5,
    yend = ymax_binding * 1.8,
    linewidth = 0.35
  ) +
  annotate(
    "segment",
    x = 2, xend = 2,
    y = ymax_binding * 1.5,
    yend = ymax_binding * 1.8,
    linewidth = 0.35
  ) +
  annotate(
    "text",
    x = 1.5,
    y = ymax_binding * 2.1,
    label = "***",
    size = 7
  ) +
  
  # X chromosome: Top vs Bottom (p = 3.47e-4)
  annotate(
    "segment",
    x = 3, xend = 4,
    y = ymax_binding * 1.8,
    yend = ymax_binding * 1.8,
    linewidth = 0.35
  ) +
  annotate(
    "segment",
    x = 3, xend = 3,
    y = ymax_binding * 1.5,
    yend = ymax_binding * 1.8,
    linewidth = 0.35
  ) +
  annotate(
    "segment",
    x = 4, xend = 4,
    y = ymax_binding * 1.5,
    yend = ymax_binding * 1.8,
    linewidth = 0.35
  ) +
  annotate(
    "text",
    x = 3.5,
    y = ymax_binding * 2.1,
    label = "***",
    size = 7
  ) +
  
  coord_cartesian(
    ylim = c(NA, ymax_binding * 2.5),
    clip = "off"
  ) +
  labs(
    x = NULL,
    y = "Pausing index"
  ) +
  theme_classic(base_size = 18) +
  theme(
    axis.line = element_line(linewidth = 0.35, color = "black"),
    axis.ticks = element_line(linewidth = 0.35, color = "black"),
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

# 처음부터 끝까지 한 번에 돌려도 됨(확인 완료 on 261118)

# ------------------------------------------------------------------------------
# Prepare raw count matrix for merged.wt_gc ------------------------------------
# ------------------------------------------------------------------------------

setwd("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime")
library(Seurat)

load("/local/workdir/bl588/MSCI/scRNAseq_Hammoud/Hammoud_fullyannotated_0824_BL.Rda")
load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/spo11_250915.Rda")
load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/hormad1_250916.Rda")
load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/topbp1_250915.Rda")
# Copied and pasted from "/workdir/bl588/MSCI/scRNA-seq_Spo11/spo11_250915.Rda" (stored in gpu)
# Copied and pasted from "/workdir/bl588/MSCI/hormad1.mutant.paper/hormad1_250916.Rda" (stored in gpu)
# Copied and pasted from "/workdir/bl588/MSCI/topbp1.paper/topbp1_250915.Rda" (stored in gpu)

Layers(dgev3_qc_sc_unreg[["RNA"]])
Layers(spo11[["RNA"]])
Layers(hormad1[["RNA"]])
Layers(topbp1[["RNA"]])

spo11 <- RenameCells(spo11, add.cell.id = "spo11")
hormad1 <- RenameCells(hormad1, add.cell.id = "hormad1")
topbp1 <- RenameCells(topbp1, add.cell.id = "topbp1")

merged <- merge(
  dgev3_qc_sc_unreg,
  y = c(spo11, hormad1, topbp1),
  project = "MSCI"
)
Layers(merged[["RNA"]])
merged <- JoinLayers(merged, assay = "RNA")
Layers(merged[["RNA"]]) # Returns "scale.data" "data"       "counts"

mat <- GetAssayData(merged, assay  = "RNA", layer  = "counts")
save(mat, file = "/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/mat_allCells_rawCounts_260814.Rda")
mat_copy <- mat
load("/workdir/bl588/MSCI/figure/figure.2/meta.data_merged.wt_gc_260319.Rda")
mat <- mat[,rownames(meta.data_merged.wt_gc)]
identical(colnames(mat), rownames(meta.data_merged.wt_gc)) # Returns TRUE
save(mat, file = "/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/mat_merged.wt_gc_rawCounts_260814.Rda")

# ------------------------------------------------------------------------------
# Divide the count matrix by cell type -----------------------------------------
# ------------------------------------------------------------------------------

setwd("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime")
load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/mat_merged.wt_gc_rawCounts_260814.Rda")
load("/workdir/bl588/MSCI/figure/figure.2/meta.data_merged.wt_gc_260319.Rda")

mat_df <- as.data.frame(as.matrix(mat))
meta.data_merged.wt_gc <- as.data.frame(t(meta.data_merged.wt_gc))
identical(colnames(mat), colnames(meta.data_merged.wt_gc)) # Returns TRUE
identical(colnames(mat_df), colnames(meta.data_merged.wt_gc)) # Returns TRUE
mat_meta.data <- rbind(
  meta.data_merged.wt_gc["cell.type_res2.5", ],
  mat_df
)

# Select each cell type
mat_meta.data_Sg <- mat_meta.data[, mat_meta.data["cell.type_res2.5", ] %in% "Spermatogonia"]
unique(as.character(unlist(mat_meta.data_Sg["cell.type_res2.5", ])))
save(mat_meta.data_Sg, file = "/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/mat_meta.data_Sg_merged.wt_260814.Rda")

mat_meta.data_PLL <- mat_meta.data[, mat_meta.data["cell.type_res2.5", ] %in% "Pre-leptotene/leptotene spermatocytes"]
unique(as.character(unlist(mat_meta.data_PLL["cell.type_res2.5", ])))
save(mat_meta.data_PLL, file = "/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/mat_meta.data_PLL_merged.wt_260814.Rda")

mat_meta.data_Z <- mat_meta.data[, mat_meta.data["cell.type_res2.5", ] %in% "Zygotene spermatocytes"]
unique(as.character(unlist(mat_meta.data_Z["cell.type_res2.5", ])))
save(mat_meta.data_Z, file = "/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/mat_meta.data_Z_merged.wt_260814.Rda")

mat_meta.data_P <- mat_meta.data[, mat_meta.data["cell.type_res2.5", ] %in% "Pachytene spermatocytes"]
unique(as.character(unlist(mat_meta.data_P["cell.type_res2.5", ])))
save(mat_meta.data_P, file = "/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/mat_meta.data_P_merged.wt_260814.Rda")

mat_meta.data_Sd <- mat_meta.data[, mat_meta.data["cell.type_res2.5", ] %in% "Spermatids"]
unique(as.character(unlist(mat_meta.data_Sd["cell.type_res2.5", ])))
save(mat_meta.data_Sd, file = "/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/mat_meta.data_Sd_merged.wt_260814.Rda")

mat_meta.data_Sz <- mat_meta.data[, mat_meta.data["cell.type_res2.5", ] %in% "Spermatozoa"]
unique(as.character(unlist(mat_meta.data_Sz["cell.type_res2.5", ])))
save(mat_meta.data_Sz, file = "/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/mat_meta.data_Sz_merged.wt_260814.Rda")

rm(mat_meta.data, 
   mat_meta.data_Sg,
   mat_meta.data_PLL,
   mat_meta.data_Z,
   mat_meta.data_P,
   mat_meta.data_Sd,
   mat_meta.data_Sz)

# Line 46-89 완료 (260814). 탐사 후 돌아와서 ECDF plot 만들기
# 아래 260825 이후 생성된 결과들 이어서 gpu로 복붙해야 함

# ------------------------------------------------------------------------------
# Prepare data frames for ECDF plots -------------------------------------------
# ------------------------------------------------------------------------------

setwd("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime")

load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/mat_meta.data_Sg_merged.wt_260814.Rda")
load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/mat_meta.data_PLL_merged.wt_260814.Rda")
load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/mat_meta.data_Z_merged.wt_260814.Rda")
load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/mat_meta.data_P_merged.wt_260814.Rda")
load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/mat_meta.data_Sd_merged.wt_260814.Rda")
load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/mat_meta.data_Sz_merged.wt_260814.Rda")

# Make a necessare data frame for Sg -------------------------------------------

mat_gc_ord_sg <- mat_meta.data_Sg[-1,]
rm(mat_meta.data_Sg)

## Get row sum
mat_gc_ord_sg_num <- as.data.frame(lapply(mat_gc_ord_sg, function(x) as.numeric(x)))
rowSum_sg <- rowSums(mat_gc_ord_sg_num)

## Annotate with chromosome
gene <- rownames(mat_gc_ord_sg)
gene_chro <- read.csv("/workdir/bl588/MSCI/figure/figure.2/gene_chro_merged_250923.csv", header = TRUE, stringsAsFactors = FALSE)
chro <- gene_chro$chromosome_name[match(gene, gene_chro$external_gene_name)] # any genes not found will become NA

ecdfByChr_sg <- data.frame(chromosome = chro, expression.level = rowSum_sg)
ecdfByChr_sg <- ecdfByChr_sg[ecdfByChr_sg$chromosome %in% c(as.character(1:19), "X", "Y"), ]
ecdfByChr_sg$chromosome <- factor(ecdfByChr_sg$chromosome, levels = c(as.character(1:19), "X", "Y"))
save(ecdfByChr_sg, file = "/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/ecdfByChr_Sg_260825.Rda")
rm(mat_gc_ord_sg, mat_gc_ord_sg_num)

## Do the same with above for other cell types

### Pre-leptonema / Leptonema
mat_gc_ord_pll <- mat_meta.data_PLL[-1,]
rm(mat_meta.data_PLL)
mat_gc_ord_pll_num <- as.data.frame(lapply(mat_gc_ord_pll, function(x) as.numeric(x)))
rowSum_pll <- rowSums(mat_gc_ord_pll_num)
ecdfByChr_pll <- data.frame(chromosome = chro, expression.level = rowSum_pll)
ecdfByChr_pll <- ecdfByChr_pll[ecdfByChr_pll$chromosome %in% c(as.character(1:19), "X", "Y"), ]
ecdfByChr_pll$chromosome <- factor(ecdfByChr_pll$chromosome, levels = c(as.character(1:19), "X", "Y"))
save(ecdfByChr_pll, file = "/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/ecdfByChr_PLL_260825.Rda")
rm(mat_gc_ord_pll, mat_gc_ord_pll_num)

### Zygonema
mat_gc_ord_z <- mat_meta.data_Z[-1,]
rm(mat_meta.data_Z)
mat_gc_ord_z_num <- as.data.frame(lapply(mat_gc_ord_z, function(x) as.numeric(x)))
rowSum_z <- rowSums(mat_gc_ord_z_num)
ecdfByChr_z <- data.frame(chromosome = chro, expression.level = rowSum_z)
ecdfByChr_z <- ecdfByChr_z[ecdfByChr_z$chromosome %in% c(as.character(1:19), "X", "Y"), ]
ecdfByChr_z$chromosome <- factor(ecdfByChr_z$chromosome, levels = c(as.character(1:19), "X", "Y"))
save(ecdfByChr_z, file = "/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/ecdfByChr_Z_260825.Rda")
rm(mat_gc_ord_z, mat_gc_ord_z_num)

### Pachynema
mat_gc_ord_p <- mat_meta.data_P[-1,]
rm(mat_meta.data_P)
mat_gc_ord_p_num <- as.data.frame(lapply(mat_gc_ord_p, function(x) as.numeric(x)))
rowSum_p <- rowSums(mat_gc_ord_p_num)
ecdfByChr_p <- data.frame(chromosome = chro, expression.level = rowSum_p)
ecdfByChr_p <- ecdfByChr_p[ecdfByChr_p$chromosome %in% c(as.character(1:19), "X", "Y"), ]
ecdfByChr_p$chromosome <- factor(ecdfByChr_p$chromosome, levels = c(as.character(1:19), "X", "Y"))
save(ecdfByChr_p, file = "/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/ecdfByChr_P_260825.Rda")
rm(mat_gc_ord_p, mat_gc_ord_p_num)

### Spermatids
mat_gc_ord_sd <- mat_meta.data_Sd[-1,]
rm(mat_meta.data_Sd)
mat_gc_ord_sd_num <- as.data.frame(lapply(mat_gc_ord_sd, function(x) as.numeric(x)))
rowSum_sd <- rowSums(mat_gc_ord_sd_num)
ecdfByChr_sd <- data.frame(chromosome = chro, expression.level = rowSum_sd)
ecdfByChr_sd <- ecdfByChr_sd[ecdfByChr_sd$chromosome %in% c(as.character(1:19), "X", "Y"), ]
ecdfByChr_sd$chromosome <- factor(ecdfByChr_sd$chromosome, levels = c(as.character(1:19), "X", "Y"))
save(ecdfByChr_sd, file = "/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/ecdfByChr_Sd_260825.Rda")
rm(mat_gc_ord_sd, mat_gc_ord_sd_num)

### Spermatozoa
mat_gc_ord_sz <- mat_meta.data_Sz[-1,]
rm(mat_meta.data_Sz)
mat_gc_ord_sz_num <- as.data.frame(lapply(mat_gc_ord_sz, function(x) as.numeric(x)))
rowSum_sz <- rowSums(mat_gc_ord_sz_num)
ecdfByChr_sz <- data.frame(chromosome = chro, expression.level = rowSum_sz)
ecdfByChr_sz <- ecdfByChr_sz[ecdfByChr_sz$chromosome %in% c(as.character(1:19), "X", "Y"), ]
ecdfByChr_sz$chromosome <- factor(ecdfByChr_sz$chromosome, levels = c(as.character(1:19), "X", "Y"))
save(ecdfByChr_sz, file = "/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/ecdfByChr_Sz_260825.Rda")
rm(mat_gc_ord_sz, mat_gc_ord_sz_num)

# 여기까지 한 번에 돌려도 됨(확인 완료 on 260825)

# ------------------------------------------------------------------------------
# Generate ECDF plots ----------------------------------------------------------
# ------------------------------------------------------------------------------

setwd("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime")

library(ggplot2)
library(viridis)
library(dplyr)

load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/ecdfByChr_Sg_260825.Rda")
load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/ecdfByChr_PLL_260825.Rda")
load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/ecdfByChr_Z_260825.Rda")
load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/ecdfByChr_P_260825.Rda")
load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/ecdfByChr_Sd_260825.Rda")
load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/ecdfByChr_Sz_260825.Rda")

ecdfByChr_sg$chromosome <- factor(ecdfByChr_sg$chromosome, levels = c(as.character(1:19), "Y", "X"))
ecdfByChr_pll$chromosome <- factor(ecdfByChr_pll$chromosome, levels = c(as.character(1:19), "Y", "X"))
ecdfByChr_z$chromosome <- factor(ecdfByChr_z$chromosome, levels = c(as.character(1:19), "Y", "X"))
ecdfByChr_p$chromosome <- factor(ecdfByChr_p$chromosome, levels = c(as.character(1:19), "Y", "X"))
ecdfByChr_sd$chromosome <- factor(ecdfByChr_sd$chromosome, levels = c(as.character(1:19), "Y", "X"))
ecdfByChr_sz$chromosome <- factor(ecdfByChr_sz$chromosome, levels = c(as.character(1:19), "Y", "X"))

# Perform Kolmogorov–Smirnov (KS) test

ecdf_list <- list(
  sg  = ecdfByChr_sg,
  pll = ecdfByChr_pll,
  z   = ecdfByChr_z,
  p   = ecdfByChr_p,
  sd  = ecdfByChr_sd,
  sz  = ecdfByChr_sz
)

ks_results <- lapply(names(ecdf_list), function(stage) {
  
  df <- ecdf_list[[stage]]
  
  # Extract autosomal and X-linked gene expression
  auto <- df$expression.level[df$chromosome %in% 1:19]
  x <- df$expression.level[df$chromosome == "X"]
  
  # Remove non-finite values
  auto <- auto[is.finite(auto)]
  x <- x[is.finite(x)]
  
  # Perform two-sample KS test
  test <- ks.test(
    x,
    auto,
    alternative = "greater", # Q: Is X-linked expression shifted toward lower levels relative to autosomal expression?
    exact = FALSE # # Approximate the p-value using the theoretical null distribution for large sample sizes instead of calculating the exact null distribution.
  )
  
  # Store results
  data.frame(
    stage = stage,
    n_A = length(auto),
    n_X = length(x),
    D_statistic = unname(test$statistic),
    p_value = test$p.value
  )
})
# lapply(X, FUN)
## X: A vector or list containing elements to iterate through
## FUN: A function to apply to each element
## The l in lapply stands for list, because the function always returns a list.
## Here, you are providing lapply() with a function that you define on the spot. This is called an anonymous function.
### By default, a function in R returns the value of its last evaluated expression, even if you do not explicitly use return().

# Combine results and perform Bonferroni correction
ks_results <- bind_rows(ks_results) %>%
  mutate(
    p_adj = p.adjust(p_value, method = "bonferroni")
  )

ks_results

# Calculate Z-scores for the 90th percentile of X-linked gene expression

z_results <- lapply(names(ecdf_list), function(stage) {
  
  df <- ecdf_list[[stage]]
  
  # Calculate the 90th percentile of gene expression for each chromosome
  chr_q90 <- df %>%
    filter(
      chromosome %in% c(as.character(1:19), "X"),
      is.finite(expression.level)
    ) %>%
    group_by(chromosome) %>%
    summarise(
      q90 = quantile(expression.level, probs = 0.90),
      .groups = "drop"
    )
  
  # Extract the 90th percentile values for the 19 autosomes
  auto_q90 <- chr_q90$q90[chr_q90$chromosome %in% 1:19]
  
  # Extract the 90th percentile value for the X chromosome
  x_q90 <- chr_q90$q90[chr_q90$chromosome == "X"]
  
  # Calculate the mean and standard deviation across autosomes
  auto_mean <- mean(auto_q90)
  auto_sd <- sd(auto_q90)
  
  # Calculate the Z-score of the X chromosome
  z_score <- (x_q90 - auto_mean) / auto_sd
  
  # Calculate the one-sided p-value
  # Q: Is the 90th percentile of X-linked gene expression
  # lower than expected based on the autosomal distribution?
  p_value <- pnorm(z_score, lower.tail = TRUE)
  
  # Store results
  data.frame(
    stage = stage,
    n_A = length(auto_q90),
    A_mean_q90 = auto_mean,
    A_sd_q90 = auto_sd,
    X_q90 = x_q90,
    Z_score = z_score,
    p_value = p_value
  )
})

# Combine results and perform Bonferroni correction
z_results <- bind_rows(z_results) %>%
  mutate(
    p_adj = p.adjust(p_value, method = "bonferroni", n = 40)
  )

z_results

# Generate ecdf plots

ecdf_sg <- ggplot(
  ecdfByChr_sg,
  aes(
    x = expression.level,
    color = chromosome,
    group = chromosome
  )
) +
  stat_ecdf(
    geom = "line",
    linewidth = 0.2,
    pad = TRUE
  ) +
  scale_color_manual(
    values = c(
      setNames(
        viridis(19, option = "mako"),
        as.character(1:19)
      ),
      "X" = "red",
      "Y" = "gold1"
    )
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.2),
    expand = expansion(mult = c(0, 0))
  ) +
  coord_cartesian(
    xlim = c(0, 3000) # max(ecdfByChr_sg$expression.level[ecdfByChr_sg$chromosome == "Y"], na.rm = TRUE)
  ) +
  labs(
    x = "Counts",
    y = "Cumulative proportion"
  ) +
  theme_classic(base_size = 20) +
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
      size = 20,
      margin = margin(t = 6)
    ),
    axis.text.y = element_text(
      color = "black",
      size = 20,
      margin = margin(r = 4)
    ),
    axis.title.x = element_text(
      color = "black",
      size = 20,
      margin = margin(t = 8)
    ),
    axis.title.y = element_text(
      color = "black",
      size = 20,
      margin = margin(r = 8)
    ),
    legend.position = "none",
    plot.margin = margin(
      t = 8,
      r = 20,
      b = 8,
      l = 8
    )
  )
ecdf_sg

ecdf_pll <- ggplot(
  ecdfByChr_pll,
  aes(
    x = expression.level,
    color = chromosome,
    group = chromosome
  )
) +
  stat_ecdf(
    geom = "line",
    linewidth = 0.2,
    pad = TRUE
  ) +
  scale_color_manual(
    values = c(
      setNames(
        viridis(19, option = "mako"),
        as.character(1:19)
      ),
      "X" = "red",
      "Y" = "gold1"
    )
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.2),
    expand = expansion(mult = c(0, 0))
  ) +
  coord_cartesian(
    xlim = c(0, 1000) # max(ecdfByChr_sg$expression.level[ecdfByChr_sg$chromosome == "Y"], na.rm = TRUE)
  ) +
  labs(
    x = "Counts",
    y = "Cumulative proportion"
  ) +
  theme_classic(base_size = 20) +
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
      size = 20,
      margin = margin(t = 6)
    ),
    axis.text.y = element_text(
      color = "black",
      size = 20,
      margin = margin(r = 4)
    ),
    axis.title.x = element_text(
      color = "black",
      size = 20,
      margin = margin(t = 8)
    ),
    axis.title.y = element_text(
      color = "black",
      size = 20,
      margin = margin(r = 8)
    ),
    legend.position = "none",
    plot.margin = margin(
      t = 8,
      r = 20,
      b = 8,
      l = 8
    )
  )
ecdf_pll

ecdf_z <- ggplot(
  ecdfByChr_z,
  aes(
    x = expression.level,
    color = chromosome,
    group = chromosome
  )
) +
  stat_ecdf(
    geom = "line",
    linewidth = 0.2,
    pad = TRUE
  ) +
  scale_color_manual(
    values = c(
      setNames(
        viridis(19, option = "mako"),
        as.character(1:19)
      ),
      "X" = "red",
      "Y" = "gold1"
    )
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.2),
    expand = expansion(mult = c(0, 0))
  ) +
  coord_cartesian(
    xlim = c(0, 3000) # max(ecdfByChr_sg$expression.level[ecdfByChr_sg$chromosome == "Y"], na.rm = TRUE)
  ) +
  labs(
    x = "Counts",
    y = "Cumulative proportion"
  ) +
  theme_classic(base_size = 20) +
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
      size = 20,
      margin = margin(t = 6)
    ),
    axis.text.y = element_text(
      color = "black",
      size = 20,
      margin = margin(r = 4)
    ),
    axis.title.x = element_text(
      color = "black",
      size = 20,
      margin = margin(t = 8)
    ),
    axis.title.y = element_text(
      color = "black",
      size = 20,
      margin = margin(r = 8)
    ),
    legend.position = "none",
    plot.margin = margin(
      t = 8,
      r = 20,
      b = 8,
      l = 8
    )
  )
ecdf_z

ecdf_p <- ggplot(
  ecdfByChr_p,
  aes(
    x = expression.level,
    color = chromosome,
    group = chromosome
  )
) +
  stat_ecdf(
    geom = "line",
    linewidth = 0.2,
    pad = TRUE
  ) +
  scale_color_manual(
    values = c(
      setNames(
        viridis(19, option = "mako"),
        as.character(1:19)
      ),
      "X" = "red",
      "Y" = "gold1"
    )
  ) +
  scale_x_continuous(
    breaks = seq(0, 90000, by = 30000),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.2),
    expand = expansion(mult = c(0, 0))
  ) +
  coord_cartesian(
    xlim = c(0, 98000) # max(ecdfByChr_sg$expression.level[ecdfByChr_sg$chromosome == "Y"], na.rm = TRUE)
  ) +
  labs(
    x = "Counts",
    y = "Cumulative proportion"
  ) +
  theme_classic(base_size = 20) +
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
      size = 20,
      margin = margin(t = 6)
    ),
    axis.text.y = element_text(
      color = "black",
      size = 20,
      margin = margin(r = 4)
    ),
    axis.title.x = element_text(
      color = "black",
      size = 20,
      margin = margin(t = 8)
    ),
    axis.title.y = element_text(
      color = "black",
      size = 20,
      margin = margin(r = 8)
    ),
    legend.position = "none",
    plot.margin = margin(
      t = 8,
      r = 20,
      b = 8,
      l = 8
    )
  )
ecdf_p

ecdf_sd <- ggplot(
  ecdfByChr_sd,
  aes(
    x = expression.level,
    color = chromosome,
    group = chromosome
  )
) +
  stat_ecdf(
    geom = "line",
    linewidth = 0.2,
    pad = TRUE
  ) +
  scale_color_manual(
    values = c(
      setNames(
        viridis(19, option = "mako"),
        as.character(1:19)
      ),
      "X" = "red",
      "Y" = "gold1"
    )
  ) +
  scale_x_continuous(
    breaks = seq(0, 140000, by = 70000),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.2),
    expand = expansion(mult = c(0, 0))
  ) +
  coord_cartesian(
    xlim = c(0, 155000) # max(ecdfByChr_sg$expression.level[ecdfByChr_sg$chromosome == "Y"], na.rm = TRUE)
  ) +
  labs(
    x = "Counts",
    y = "Cumulative proportion"
  ) +
  theme_classic(base_size = 20) +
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
      size = 20,
      margin = margin(t = 6)
    ),
    axis.text.y = element_text(
      color = "black",
      size = 20,
      margin = margin(r = 4)
    ),
    axis.title.x = element_text(
      color = "black",
      size = 20,
      margin = margin(t = 8)
    ),
    axis.title.y = element_text(
      color = "black",
      size = 20,
      margin = margin(r = 8)
    ),
    legend.position = "none",
    plot.margin = margin(
      t = 8,
      r = 20,
      b = 8,
      l = 8
    )
  )
ecdf_sd

ecdf_sz <- ggplot(
  ecdfByChr_sz,
  aes(
    x = expression.level,
    color = chromosome,
    group = chromosome
  )
) +
  stat_ecdf(
    geom = "line",
    linewidth = 0.2,
    pad = TRUE
  ) +
  scale_color_manual(
    values = c(
      setNames(
        viridis(19, option = "mako"),
        as.character(1:19)
      ),
      "X" = "red",
      "Y" = "gold1"
    )
  ) +
  scale_x_continuous(
    breaks = seq(0, 80000, by = 40000),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.2),
    expand = expansion(mult = c(0, 0))
  ) +
  coord_cartesian(
    xlim = c(0, 90000) # max(ecdfByChr_sg$expression.level[ecdfByChr_sg$chromosome == "Y"], na.rm = TRUE)
  ) +
  labs(
    x = "Counts",
    y = "Cumulative proportion"
  ) +
  theme_classic(base_size = 20) +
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
      size = 20,
      margin = margin(t = 6)
    ),
    axis.text.y = element_text(
      color = "black",
      size = 20,
      margin = margin(r = 4)
    ),
    axis.title.x = element_text(
      color = "black",
      size = 20,
      margin = margin(t = 8)
    ),
    axis.title.y = element_text(
      color = "black",
      size = 20,
      margin = margin(r = 8)
    ),
    legend.position = "none",
    plot.margin = margin(
      t = 8,
      r = 20,
      b = 8,
      l = 8
    )
  )
ecdf_sz

ecdf_sg_leg <- ggplot(ecdfByChr_sg, aes(x=expression.level, col=chromosome)) + 
  ### stat_ecdf() function is used to plot ECDF plot
  stat_ecdf() +
  labs(y = 'ECDF', x = 'Log normalized counts')  +
  scale_color_manual(
    name = "Chromosome",
    values = c(
      setNames(viridis(19, option = "mako"), as.character(1:19)),
      c("X" = "red", "Y" = "gold1")
    )
  ) +
  theme_bw() + 
  theme(axis.text = element_text(colour = "black", size = 16),
        axis.title.x = element_text(size = 18),
        axis.title.y = element_text(size = 18),
        legend.title = element_text(size = 18),
        legend.text = element_text(size = 16),
        #panel.grid.major = element_blank(),
        #panel.grid.minor = element_blank(),
        #legend.position = "none",
        plot.margin = margin(10, 40, 10, 10)
  )
ecdf_sg_leg

pdf("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/ecdf_pseudobulk_merged.wt_260918.pdf", width = 4.5, height = 4.1)
ecdf_sg
ecdf_pll
ecdf_z
ecdf_p
ecdf_sd
ecdf_sz
ecdf_sg_leg
dev.off()

# pdf("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/ecdf_pseudobulk_merged.wt_260917.pdf", width = 4.5, height = 4.1)
# ecdf_sg
# ecdf_pll
# ecdf_z
# ecdf_p
# ecdf_sd
# ecdf_sz
# ecdf_sg_leg
# dev.off()

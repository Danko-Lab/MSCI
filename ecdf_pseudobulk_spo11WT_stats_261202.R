# ------------------------------------------------------------------------------
# Prepare data frame for ECDF plots --------------------------------------------
# ------------------------------------------------------------------------------

setwd("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_spo11_pseudotime")

#---------- Load dataframe -----------------------------------------------------

load("/workdir/bl588/MSCI/figure/figure3/mat_meta.data_spo11_wt_250925.Rda") #load("/workdir/bl588/MSCI/figure/figure3/mat_meta.data_spo11_ko_250925.Rda") # Spo11 KO

unique(as.character(unlist(mat_meta.data_spo11_wt["genotype", ])))
unique(as.character(unlist(mat_meta.data_spo11_wt["cell.type_res2.5", ])))

load("/workdir/bl588/MSCI/figure/figure.2/mat_meta.data_merged.wt_spo11_260522.Rda") # Raw counts

unique(as.character(unlist(mat_meta.data_merged.wt_spo11["genotype", ])))
unique(as.character(unlist(mat_meta.data_merged.wt_spo11["cellType", ])))

mat_meta.data_merged.wt_spo11 <- mat_meta.data_merged.wt_spo11[ ,colnames(mat_meta.data_spo11_wt)]
identical(colnames(mat_meta.data_spo11_wt), colnames(mat_meta.data_merged.wt_spo11)) # Returns TRUE
identical(as.character(unlist(mat_meta.data_spo11_wt["cell.type_res2.5", ])), 
          as.character(unlist(mat_meta.data_merged.wt_spo11["cellType", ]))) # Returns TRUE

rm(mat_meta.data_spo11_wt)

#---------- Change the name of the data frame for consolidated pipeline (you should choose one of the three)

mat_meta.data <- mat_meta.data_merged.wt_spo11
rm(mat_meta.data_merged.wt_spo11)

# Filter germ cells
germ_cell <- c(
  "Spermatogonia",
  "Pre-leptotene/leptotene spermatocytes",
  "Zygotene spermatocytes",
  "Pachytene spermatocytes",
  "Spermatids",
  "Spermatozoa"
)
mat_meta.data_gc_index <- mat_meta.data["cellType", ] %in% germ_cell
mat_meta.data_gc <- mat_meta.data[, mat_meta.data_gc_index]
rm(mat_meta.data)
unique(as.character(unlist(mat_meta.data_gc["cellType", ])))
unique(as.character(unlist(mat_meta.data_gc["project", ])))
unique(as.character(unlist(mat_meta.data_gc["condition", ])))
unique(as.character(unlist(mat_meta.data_gc["genotype", ])))
mat_meta.data_gc_ord <- mat_meta.data_gc

## Remove meta data except pseudotime
rownames(mat_meta.data_gc_ord)[1:87]
mat_ct_gc_ord <- mat_meta.data_gc_ord[-c(1:80),]

# Make a data frame for ecdf plots ---------------------------------------------

## Select each cell type
mat_ct_gc_ord_sg <- mat_ct_gc_ord[, mat_ct_gc_ord["cellType", ] %in% "Spermatogonia"]
unique(as.character(unlist(mat_ct_gc_ord_sg["cellType", ])))
mat_gc_ord_sg <- mat_ct_gc_ord_sg[-1,]

## Get row sum
mat_gc_ord_sg_num <- as.data.frame(lapply(mat_gc_ord_sg, function(x) as.numeric(x)))
rowSum_sg <- rowSums(mat_gc_ord_sg_num)

## Annotate chromosome
gene <- rownames(mat_gc_ord_sg)
gene_chro <- read.csv("/workdir/bl588/MSCI/figure/figure.2/gene_chro_merged_250923.csv", header = TRUE, stringsAsFactors = FALSE)
chro <- gene_chro$chromosome_name[match(gene, gene_chro$external_gene_name)] # any genes not found will become NA
ecdfByChr_sg <- data.frame(chromosome = chro, expression.level = rowSum_sg)
ecdfByChr_sg <- ecdfByChr_sg[ecdfByChr_sg$chromosome %in% c(as.character(1:19), "X", "Y"), ]
ecdfByChr_sg$chromosome <- factor(ecdfByChr_sg$chromosome, levels = c(as.character(1:19), "X", "Y"))
save(ecdfByChr_sg, file = "/workdir/bl588/MSCI/figure/V2_rawCounts/fig_spo11_pseudotime/ecdfByChr_sg_spo11WT_260827.Rda")

## Do the same with above for other cell types
### Pre-leptonema / Leptonema
mat_ct_gc_ord_pll <- mat_ct_gc_ord[, mat_ct_gc_ord["cellType", ] %in% "Pre-leptotene/leptotene spermatocytes"]
unique(as.character(unlist(mat_ct_gc_ord_pll["cellType", ])))
mat_gc_ord_pll <- mat_ct_gc_ord_pll[-1,]
mat_gc_ord_pll_num <- as.data.frame(lapply(mat_gc_ord_pll, function(x) as.numeric(x)))
rowSum_pll <- rowSums(mat_gc_ord_pll_num)
ecdfByChr_pll <- data.frame(chromosome = chro, expression.level = rowSum_pll)
ecdfByChr_pll <- ecdfByChr_pll[ecdfByChr_pll$chromosome %in% c(as.character(1:19), "X", "Y"), ]
ecdfByChr_pll$chromosome <- factor(ecdfByChr_pll$chromosome, levels = c(as.character(1:19), "X", "Y"))
save(ecdfByChr_pll, file = "/workdir/bl588/MSCI/figure/V2_rawCounts/fig_spo11_pseudotime/ecdfByChr_pll_spo11WT_260827.Rda")

### Zygonema
mat_ct_gc_ord_z <- mat_ct_gc_ord[, mat_ct_gc_ord["cellType", ] %in% "Zygotene spermatocytes"]
unique(as.character(unlist(mat_ct_gc_ord_z["cellType", ])))
mat_gc_ord_z <- mat_ct_gc_ord_z[-1,]
mat_gc_ord_z_num <- as.data.frame(lapply(mat_gc_ord_z, function(x) as.numeric(x)))
rowSum_z <- rowSums(mat_gc_ord_z_num)
ecdfByChr_z <- data.frame(chromosome = chro, expression.level = rowSum_z)
ecdfByChr_z <- ecdfByChr_z[ecdfByChr_z$chromosome %in% c(as.character(1:19), "X", "Y"), ]
ecdfByChr_z$chromosome <- factor(ecdfByChr_z$chromosome, levels = c(as.character(1:19), "X", "Y"))
save(ecdfByChr_z, file = "/workdir/bl588/MSCI/figure/V2_rawCounts/fig_spo11_pseudotime/ecdfByChr_z_spo11WT_260827.Rda")

### Pachynema
mat_ct_gc_ord_p <- mat_ct_gc_ord[, mat_ct_gc_ord["cellType", ] %in% "Pachytene spermatocytes"]
unique(as.character(unlist(mat_ct_gc_ord_p["cellType", ])))
mat_gc_ord_p <- mat_ct_gc_ord_p[-1,]
mat_gc_ord_p_num <- as.data.frame(lapply(mat_gc_ord_p, function(x) as.numeric(x)))
rowSum_p <- rowSums(mat_gc_ord_p_num)
ecdfByChr_p <- data.frame(chromosome = chro, expression.level = rowSum_p)
ecdfByChr_p <- ecdfByChr_p[ecdfByChr_p$chromosome %in% c(as.character(1:19), "X", "Y"), ]
ecdfByChr_p$chromosome <- factor(ecdfByChr_p$chromosome, levels = c(as.character(1:19), "X", "Y"))
save(ecdfByChr_p, file = "/workdir/bl588/MSCI/figure/V2_rawCounts/fig_spo11_pseudotime/ecdfByChr_p_spo11WT_260827.Rda")

# ------------------------------------------------------------------------------
# Generate ECDF plots ----------------------------------------------------------
# ------------------------------------------------------------------------------

setwd("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_spo11_pseudotime")
library(ggplot2)
library(viridis)
library(dplyr)

load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_spo11_pseudotime/ecdfByChr_sg_spo11WT_260827.Rda")
load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_spo11_pseudotime/ecdfByChr_pll_spo11WT_260827.Rda")
load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_spo11_pseudotime/ecdfByChr_z_spo11WT_260827.Rda")
load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_spo11_pseudotime/ecdfByChr_p_spo11WT_260827.Rda")

ecdfByChr_sg$chromosome <- factor(ecdfByChr_sg$chromosome, levels = c(as.character(1:19), "Y", "X"))
ecdfByChr_pll$chromosome <- factor(ecdfByChr_pll$chromosome, levels = c(as.character(1:19), "Y", "X"))
ecdfByChr_z$chromosome <- factor(ecdfByChr_z$chromosome, levels = c(as.character(1:19), "Y", "X"))
ecdfByChr_p$chromosome <- factor(ecdfByChr_p$chromosome, levels = c(as.character(1:19), "Y", "X"))

# Conduct statistcal test

# Perform Kolmogorov–Smirnov (KS) test

ecdf_list <- list(
  sg  = ecdfByChr_sg,
  pll = ecdfByChr_pll,
  z   = ecdfByChr_z,
  p   = ecdfByChr_p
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

# Generate ECDF plots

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
    xlim = c(0, 300) # max(ecdfByChr_sg$expression.level[ecdfByChr_sg$chromosome == "Y"], na.rm = TRUE)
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
    xlim = c(0,300) # max(ecdfByChr_sg$expression.level[ecdfByChr_sg$chromosome == "Y"], na.rm = TRUE)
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
    xlim = c(0, 300) # max(ecdfByChr_sg$expression.level[ecdfByChr_sg$chromosome == "Y"], na.rm = TRUE)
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
    breaks = seq(0, 8000, by = 4000),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.2),
    expand = expansion(mult = c(0, 0))
  ) +
  coord_cartesian(
    xlim = c(0, 8000) # max(ecdfByChr_sg$expression.level[ecdfByChr_sg$chromosome == "Y"], na.rm = TRUE)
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

pdf("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_spo11_pseudotime/ecdf_pseudobulk_spo11WT_260918.pdf", width = 4.5, height = 4.1)
ecdf_sg
ecdf_pll
ecdf_z
ecdf_p
ecdf_sg_leg
dev.off()

# pdf("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_spo11_pseudotime/ecdf_pseudobulk_spo11WT_260917.pdf", width = 4.5, height = 4.1)
# ecdf_sg
# ecdf_pll
# ecdf_z
# ecdf_p
# ecdf_sg_leg
# dev.off()

# pdf("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_spo11_pseudotime/ecdf_pseudobulk_spo11WT_260827.pdf", width = 4.5, height = 4.1)
# ecdf_sg
# ecdf_pll
# ecdf_z
# ecdf_p
# ecdf_sg_leg
# dev.off()

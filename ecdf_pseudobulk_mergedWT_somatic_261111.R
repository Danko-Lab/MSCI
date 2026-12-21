# Worked on the final figures on the GPU server starting August 26, 2026, then switched back to cbsudanko on November 11, 2026, to generate ECDF plots for somatic cells and so on.

# Prepare data frame for merged WT, SPO11, HORMAD1 datasets --------------------

setwd("/workdir/bl588/MSCI/figure/figure.2")

# WT from all four datasets
load("/workdir/bl588/MSCI/figure/figure.2/mat_meta.data_merged.wt_260522.Rda")
unique(as.character(unlist(mat_meta.data_merged.wt["cellType", ])))

## Select somatic cells
mat_meta.data_merged.wt_sc <- mat_meta.data_merged.wt[, mat_meta.data_merged.wt["cellType", ] %in% c("Sertoli cells", "Leydig", "Endothelial cells", "Macrophage", "Myoid cells")]
unique(as.character(unlist(mat_meta.data_merged.wt_sc["cellType", ])))
save(mat_meta.data_merged.wt_sc, file = "/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/mat_meta.data_merged.wt_sc_261111.Rda")

# SPO11 dataset & Select somatic cells
load("/workdir/bl588/MSCI/figure/figure.2/mat_meta.data_spo11_260522.Rda")
unique(as.character(unlist(mat_meta.data_spo11["genotype", ])))
mat_meta.data_spo11_sc <- mat_meta.data_spo11[, mat_meta.data_spo11["cellType", ] %in% c("Sertoli cells", "Leydig", "Endothelial cells", "Macrophage", "Myoid cells")]
unique(as.character(unlist(mat_meta.data_spo11_sc["cellType", ])))
save(mat_meta.data_spo11_sc, file = "/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/mat_meta.data_spo11_sc_261111.Rda")

# HORMAD1 dataset & Select somatic cells
load("/workdir/bl588/MSCI/figure/figure.2/mat_meta.data_hormad1_260522.Rda")
unique(as.character(unlist(mat_meta.data_hormad1["genotype", ])))
mat_meta.data_hormad1_sc <- mat_meta.data_hormad1[, mat_meta.data_hormad1["cellType", ] %in% c("Sertoli cells", "Leydig", "Endothelial cells", "Macrophage", "Myoid cells")]
unique(as.character(unlist(mat_meta.data_hormad1_sc["cellType", ])))
save(mat_meta.data_hormad1_sc, file = "/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/mat_meta.data_hormad1_sc_261111.Rda")

# Subset data frame by cell type (merged WT) -----------------------------------

setwd("/local/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime")

# Merged WT
load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/mat_meta.data_merged.wt_sc_261111.Rda")

## Sertoli cells
mat_meta.data_sr <- mat_meta.data_merged.wt_sc[, mat_meta.data_merged.wt_sc["cellType", ] %in% "Sertoli cells"]
unique(as.character(unlist(mat_meta.data_sr["cellType", ])))
save(mat_meta.data_sr, file = "/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/mat_meta.data_sr_merged.wt_261112.Rda")
## Leydig cells
mat_meta.data_ld <- mat_meta.data_merged.wt_sc[, mat_meta.data_merged.wt_sc["cellType", ] %in% "Leydig"]
unique(as.character(unlist(mat_meta.data_ld["cellType", ])))
save(mat_meta.data_ld, file = "/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/mat_meta.data_ld_merged.wt_261112.Rda")
## Endothelial cells
mat_meta.data_en <- mat_meta.data_merged.wt_sc[, mat_meta.data_merged.wt_sc["cellType", ] %in% "Endothelial cells"]
unique(as.character(unlist(mat_meta.data_en["cellType", ])))
save(mat_meta.data_en, file = "/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/mat_meta.data_en_merged.wt_261112.Rda")
## Macrophage
mat_meta.data_mc <- mat_meta.data_merged.wt_sc[, mat_meta.data_merged.wt_sc["cellType", ] %in% "Macrophage"]
unique(as.character(unlist(mat_meta.data_mc["cellType", ])))
save(mat_meta.data_mc, file = "/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/mat_meta.data_mc_merged.wt_261112.Rda")
## Myoid cells
mat_meta.data_my <- mat_meta.data_merged.wt_sc[, mat_meta.data_merged.wt_sc["cellType", ] %in% "Myoid cells"]
unique(as.character(unlist(mat_meta.data_my["cellType", ])))
save(mat_meta.data_my, file = "/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/mat_meta.data_my_merged.wt_261112.Rda")

# Prepare data frame for ECDF plot ---------------------------------------------

setwd("/local/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime")

load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/mat_meta.data_sr_merged.wt_261112.Rda")
load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/mat_meta.data_ld_merged.wt_261112.Rda")
load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/mat_meta.data_en_merged.wt_261112.Rda")
load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/mat_meta.data_mc_merged.wt_261112.Rda")
load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/mat_meta.data_my_merged.wt_261112.Rda")
rownames(mat_meta.data_sr)[1:90]

# Sertoli cells
mat_gc_ord_sr <- mat_meta.data_sr[-(1:81),]

## Get row sum
mat_gc_ord_sr_num <- as.data.frame(lapply(mat_gc_ord_sr, function(x) as.numeric(x)))
rowSum_sr <- rowSums(mat_gc_ord_sr_num)

## Annotate with chromosome
gene <- rownames(mat_gc_ord_sr)
gene_chro <- read.csv("/workdir/bl588/MSCI/figure/figure.2/gene_chro_merged_250923.csv", header = TRUE, stringsAsFactors = FALSE)
chro <- gene_chro$chromosome_name[match(gene, gene_chro$external_gene_name)] # any genes not found will become NA

ecdfByChr_sr <- data.frame(chromosome = chro, expression.level = rowSum_sr)
ecdfByChr_sr <- ecdfByChr_sr[ecdfByChr_sr$chromosome %in% c(as.character(1:19), "X", "Y"), ]
ecdfByChr_sr$chromosome <- factor(ecdfByChr_sr$chromosome, levels = c(as.character(1:19), "X", "Y"))
save(ecdfByChr_sr, file = "/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/ecdfByChr_sr_261112.Rda")

# Do the same with above for other cell types

## Leydig
mat_gc_ord_ld <- mat_meta.data_ld[-(1:81),]
mat_gc_ord_ld_num <- as.data.frame(lapply(mat_gc_ord_ld, function(x) as.numeric(x)))
rowSum_ld <- rowSums(mat_gc_ord_ld_num)
ecdfByChr_ld <- data.frame(chromosome = chro, expression.level = rowSum_ld)
ecdfByChr_ld <- ecdfByChr_ld[ecdfByChr_ld$chromosome %in% c(as.character(1:19), "X", "Y"), ]
ecdfByChr_ld$chromosome <- factor(ecdfByChr_ld$chromosome, levels = c(as.character(1:19), "X", "Y"))
save(ecdfByChr_ld, file = "/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/ecdfByChr_ld_261112.Rda")

## Endothelial cells
mat_gc_ord_en <- mat_meta.data_en[-(1:81),]
mat_gc_ord_en_num <- as.data.frame(lapply(mat_gc_ord_en, function(x) as.numeric(x)))
rowSum_en <- rowSums(mat_gc_ord_en_num)
ecdfByChr_en <- data.frame(chromosome = chro, expression.level = rowSum_en)
ecdfByChr_en <- ecdfByChr_en[ecdfByChr_en$chromosome %in% c(as.character(1:19), "X", "Y"), ]
ecdfByChr_en$chromosome <- factor(ecdfByChr_en$chromosome, levels = c(as.character(1:19), "X", "Y"))
save(ecdfByChr_en, file = "/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/ecdfByChr_en_261112.Rda")

## Macrophage
mat_gc_ord_mc <- mat_meta.data_mc[-(1:81),]
mat_gc_ord_mc_num <- as.data.frame(lapply(mat_gc_ord_mc, function(x) as.numeric(x)))
rowSum_mc <- rowSums(mat_gc_ord_mc_num)
ecdfByChr_mc <- data.frame(chromosome = chro, expression.level = rowSum_mc)
ecdfByChr_mc <- ecdfByChr_mc[ecdfByChr_mc$chromosome %in% c(as.character(1:19), "X", "Y"), ]
ecdfByChr_mc$chromosome <- factor(ecdfByChr_mc$chromosome, levels = c(as.character(1:19), "X", "Y"))
save(ecdfByChr_mc, file = "/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/ecdfByChr_mc_261112.Rda")

## Myoid cells
mat_gc_ord_my <- mat_meta.data_my[-(1:81),]
mat_gc_ord_my_num <- as.data.frame(lapply(mat_gc_ord_my, function(x) as.numeric(x)))
rowSum_my <- rowSums(mat_gc_ord_my_num)
ecdfByChr_my <- data.frame(chromosome = chro, expression.level = rowSum_my)
ecdfByChr_my <- ecdfByChr_my[ecdfByChr_my$chromosome %in% c(as.character(1:19), "X", "Y"), ]
ecdfByChr_my$chromosome <- factor(ecdfByChr_my$chromosome, levels = c(as.character(1:19), "X", "Y"))
save(ecdfByChr_my, file = "/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/ecdfByChr_my_261112.Rda")

# "Prepare data frame for ECDF plot"부터 여기까지 한 번에 돌려도 됨(확인 완료 on 261112)

# ------------------------------------------------------------------------------
# Generate ECDF plots ----------------------------------------------------------
# ------------------------------------------------------------------------------

setwd("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime")

library(ggplot2)
library(viridis)

load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/ecdfByChr_sr_261112.Rda")
load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/ecdfByChr_ld_261112.Rda")
load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/ecdfByChr_en_261112.Rda")
load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/ecdfByChr_mc_261112.Rda")
load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/ecdfByChr_my_261112.Rda")

ecdfByChr_sr$chromosome <- factor(ecdfByChr_sr$chromosome, levels = c(as.character(1:19), "Y", "X"))
ecdfByChr_ld$chromosome <- factor(ecdfByChr_ld$chromosome, levels = c(as.character(1:19), "Y", "X"))
ecdfByChr_en$chromosome <- factor(ecdfByChr_en$chromosome, levels = c(as.character(1:19), "Y", "X"))
ecdfByChr_mc$chromosome <- factor(ecdfByChr_mc$chromosome, levels = c(as.character(1:19), "Y", "X"))
ecdfByChr_my$chromosome <- factor(ecdfByChr_my$chromosome, levels = c(as.character(1:19), "Y", "X"))

ecdf_sr <- ggplot(
  ecdfByChr_sr,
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
    xlim = c(0, 2000) # max(ecdfByChr_sg$expression.level[ecdfByChr_sg$chromosome == "Y"], na.rm = TRUE)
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
ecdf_sr

ecdf_ld <- ggplot(
  ecdfByChr_ld,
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
    breaks = seq(0, 10000, by = 1000),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.2),
    expand = expansion(mult = c(0, 0))
  ) +
  coord_cartesian(
    xlim = c(0, 2500) # max(ecdfByChr_sg$expression.level[ecdfByChr_sg$chromosome == "Y"], na.rm = TRUE)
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
ecdf_ld

ecdf_en <- ggplot(
  ecdfByChr_en,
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
    breaks = seq(0, 10000, by = 1000),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.2),
    expand = expansion(mult = c(0, 0))
  ) +
  coord_cartesian(
    xlim = c(0, 2500) # max(ecdfByChr_sg$expression.level[ecdfByChr_sg$chromosome == "Y"], na.rm = TRUE)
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
ecdf_en

ecdf_mc <- ggplot(
  ecdfByChr_mc,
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
    #breaks = seq(0, 10000, by = 1000),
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
ecdf_mc

ecdf_my <- ggplot(
  ecdfByChr_my,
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
    #breaks = seq(0, 10000, by = 1000),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.2),
    expand = expansion(mult = c(0, 0))
  ) +
  coord_cartesian(
    xlim = c(0, 30) # max(ecdfByChr_sg$expression.level[ecdfByChr_sg$chromosome == "Y"], na.rm = TRUE)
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
ecdf_my

pdf("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/ecdf_pseudobulk_merged.wt_sc_261112.pdf", width = 4.5, height = 4.1)
ecdf_sr
ecdf_ld
ecdf_en
ecdf_mc
ecdf_my
dev.off()

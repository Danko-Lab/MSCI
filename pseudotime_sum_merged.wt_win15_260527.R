# If you're just generating plots, go to line 282.
setwd("/workdir/bl588/MSCI/figure/figure.2")
library(ggplot2)
library(tidyr)
library(viridis)
library(patchwork)

# Copy and paste mat_meta.data_merged.wt for reference -------------------------

# cp "/local/workdir/bl588/MSCI/merge.all.datasets/mat_meta.data_merged.wt_ref_250923.Rda" \
# "/local/workdir/bl588/MSCI/merge.all.datasets/mat_meta.data_merged.wt_spo11_250923.Rda" \
# "/local/workdir/bl588/MSCI/merge.all.datasets/mat_meta.data_merged.wt_hormad1_250923.Rda" \ 
# "/local/workdir/bl588/MSCI/merge.all.datasets/mat_meta.data_merged.wt_topbp1_250923.Rda" \
# /home/bl588/temporary_repository/
  
# mv "/home/bl588/temporary_repository/mat_meta.data_merged.wt_ref_250923.Rda" \
# "/home/bl588/temporary_repository/mat_meta.data_merged.wt_spo11_250923.Rda" \
# "/home/bl588/temporary_repository/mat_meta.data_merged.wt_hormad1_250923.Rda" \ 
# "/home/bl588/temporary_repository/mat_meta.data_merged.wt_topbp1_250923.Rda" \
# /local/workdir/bl588/MSCI/figure/figure.2/
  
# Load one of the four WT dataset ----------------------------------------------

## WT from Ref
load("/workdir/bl588/MSCI/figure/figure.2/mat_meta.data_merged.wt_ref_260601.Rda")
mat_meta.data <- mat_meta.data_merged.wt_ref
rm(mat_meta.data_merged.wt_ref)
load("/workdir/bl588/MSCI/figure/figure.2/mat_meta.data_merged.wt_ref_250923.Rda")
identical(colnames(mat_meta.data), colnames(mat_meta.data_merged.wt_ref)) # Returns FALSE
mat_meta.data <- mat_meta.data[, colnames(mat_meta.data_merged.wt_ref)]
identical(colnames(mat_meta.data), colnames(mat_meta.data_merged.wt_ref)) # Returns TRUE
cellID_ref <- colnames(mat_meta.data)
#save(cellID_ref, file = "/local/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/cellID_ref_260811.Rda") # These are cells in merged.wt_ref used before & after using raw count matrix, which are exatly identical.
pst <- mat_meta.data_merged.wt_ref["pseudotime", ]
mat_meta.data <- rbind(pst, mat_meta.data)
rm(mat_meta.data_merged.wt_ref)

## WT from SPO11
# load("/workdir/bl588/MSCI/figure/figure.2/mat_meta.data_merged.wt_spo11_260522.Rda")
# mat_meta.data <- mat_meta.data_merged.wt_spo11
# rm(mat_meta.data_merged.wt_spo11)
# load("/workdir/bl588/MSCI/figure/figure.2/mat_meta.data_merged.wt_spo11_250923.Rda")
# identical(colnames(mat_meta.data), colnames(mat_meta.data_merged.wt_spo11)) # Returns FALSE
# mat_meta.data <- mat_meta.data[, colnames(mat_meta.data_merged.wt_spo11)]
# identical(colnames(mat_meta.data), colnames(mat_meta.data_merged.wt_spo11)) # Returns TRUE
# cellID_spo11WT <- colnames(mat_meta.data)
# #save(cellID_spo11WT, file = "/local/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/cellID_spo11WT_260811.Rda") # These are cells used in merged.wt_spo11 before & after using raw count matrix, which are exatly identical.
# pst <- mat_meta.data_merged.wt_spo11["pseudotime", ]
# mat_meta.data <- rbind(pst, mat_meta.data)
# rm(mat_meta.data_merged.wt_spo11)

## WT from HORMAD1
# load("/workdir/bl588/MSCI/figure/figure.2/mat_meta.data_merged.wt_hormad1_260522.Rda")
# mat_meta.data <- mat_meta.data_merged.wt_hormad1
# rm(mat_meta.data_merged.wt_hormad1)
# load("/workdir/bl588/MSCI/figure/figure.2/mat_meta.data_merged.wt_hormad1_250923.Rda")
# identical(colnames(mat_meta.data), colnames(mat_meta.data_merged.wt_hormad1)) # Returns FALSE
# mat_meta.data <- mat_meta.data[, colnames(mat_meta.data_merged.wt_hormad1)]
# identical(colnames(mat_meta.data), colnames(mat_meta.data_merged.wt_hormad1)) # Returns TRUE
# cellID_hormad1WT <- colnames(mat_meta.data)
# #save(cellID_hormad1WT, file = "/local/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/cellID_hormad1WT_260812.Rda") # These are cells used in merged.wt_hormad1 before & after using raw count matrix, which are exatly identical.
# pst <- mat_meta.data_merged.wt_hormad1["pseudotime", ]
# mat_meta.data <- rbind(pst, mat_meta.data)
# rm(mat_meta.data_merged.wt_hormad1)

## WT from TOPBP1
# load("/workdir/bl588/MSCI/figure/figure.2/mat_meta.data_merged.wt_topbp1_260522.Rda")
# mat_meta.data <- mat_meta.data_merged.wt_topbp1
# rm(mat_meta.data_merged.wt_topbp1)
# load("/workdir/bl588/MSCI/figure/figure.2/mat_meta.data_merged.wt_topbp1_250923.Rda")
# identical(colnames(mat_meta.data), colnames(mat_meta.data_merged.wt_topbp1)) # Returns FALSE
# mat_meta.data <- mat_meta.data[, colnames(mat_meta.data_merged.wt_topbp1)]
# identical(colnames(mat_meta.data), colnames(mat_meta.data_merged.wt_topbp1)) # Returns TRUE
# cellID_topbp1WT <- colnames(mat_meta.data)
# #save(cellID_topbp1WT, file = "/local/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/cellID_topbp1WT_260812.Rda") # These are cells used in merged.wt_topbp1 before & after using raw count matrix, which are exatly identical.
# pst <- mat_meta.data_merged.wt_topbp1["pseudotime", ]
# mat_meta.data <- rbind(pst, mat_meta.data)
# rm(mat_meta.data_merged.wt_topbp1)

# Filter germ cells ------------------------------------------------------------
germ_cell <- c(
  "Spermatogonia",
  "Pre-leptotene/leptotene spermatocytes",
  "Zygotene spermatocytes",
  "Pachytene spermatocytes",
  "Spermatids",
  "Spermatozoa"
)
mat_meta.data_gc <- mat_meta.data[, mat_meta.data["cellType", ] %in% germ_cell]
rm(mat_meta.data)
unique(as.character(unlist(mat_meta.data_gc["cellType", ])))
unique(as.character(unlist(mat_meta.data_gc["project", ])))
unique(as.character(unlist(mat_meta.data_gc["condition", ])))

# Order columns by pseudotime
mat_meta.data_gc_ord <- mat_meta.data_gc[ ,order(as.numeric(mat_meta.data_gc["pseudotime",]))]
## Sanity check: Row order is not changed after ordering.
identical(rownames(mat_meta.data_gc), rownames(mat_meta.data_gc_ord))
## Extract the ordered cell type row
cell_type_germ_cell_ord <- mat_meta.data_gc_ord["cellType",]
## Remove meta data except pseudotime
rownames(mat_meta.data_gc_ord)[1:86]
mat_pst_gc_ord <- mat_meta.data_gc_ord[-c(2:82),]
## Convert the data frame into numeric for further calculation
mat_pst_gc_ord_num <- as.data.frame(lapply(mat_pst_gc_ord, function(x) as.numeric(x)))
mat_pst_gc_ord_num[1:5, 1:5]

# Calculate the sum for each sliding window of 150 columns
## Define the total number of columns and window size
total_col <- ncol(mat_pst_gc_ord_num)
window_size <- 15
n_window <- total_col - window_size + 1
## Calculate row sums using sapply
mat_pst_gc_ord_num_sumslide <- sapply(1:n_window, function(i) {
  window_index <- i:(i + window_size - 1)
  rowSums(mat_pst_gc_ord_num[, window_index]) # Don't worry - row sequences DO NOT change.
})
mat_pst_gc_ord_num_sumslide <- as.data.frame(mat_pst_gc_ord_num_sumslide)
rownames(mat_pst_gc_ord_num_sumslide) <- rownames(mat_pst_gc_ord)
save(mat_pst_gc_ord_num_sumslide, file = "mat_pst_gc_ord_num_sumslide_merged.wt_ref_win15_260601.Rda")
# save(mat_pst_gc_ord_num_sumslide, file = "mat_pst_gc_ord_num_sumslide_merged.wt_spo11_win15_260527.Rda")
# save(mat_pst_gc_ord_num_sumslide, file = "mat_pst_gc_ord_num_sumslide_merged.wt_hormad1_win15_260527.Rda")
# save(mat_pst_gc_ord_num_sumslide, file = "mat_pst_gc_ord_num_sumslide_merged.wt_topbp1_win15_260527.Rda")

pst_ord_sumslide <- mat_pst_gc_ord_num_sumslide["pseudotime", ]
mat_gc_ord_num_sumslide <- mat_pst_gc_ord_num_sumslide[-1,]

# Annotate with chromosome number
## Gene list from the sumslided matrix
gene <- rownames(mat_gc_ord_num_sumslide)
## Chromosome number
gene_chro <- read.csv("/workdir/bl588/MSCI/figure/figure.2/gene_chro_merged_250923.csv", header = TRUE, stringsAsFactors = FALSE)
chro <- gene_chro$chromosome_name[match(gene, gene_chro$external_gene_name)] # any genes not found will become NA
## Merge chromosome number with mat_meta.data
mat_gc_ord_num_sumslide_chro <- cbind(chromosome = chro, mat_gc_ord_num_sumslide)

# Calculate 95th percentile of gene expression for each chromosome using for loop: 한 번 더 이해하는 것도 좋을 것 같긴 함
## Vector of chromosomes to iterate over, excluding NA and "MT"
chromosome <- c("1", "2", "3", "4", "5", 
                "6", "7", "8", "9", "10", 
                "11", "12", "13", "14", "15", 
                "16", "17", "18", "19", "X", "Y")
## Initialize a list to store results for each chromosome
mat_gc_ord_num_sumslide_chr_sum_list <- list()
## Loop over each chromosome
for (chr in chromosome) {
  # Filter the data for the current chromosome
  mat_gc_ord_num_sumslide_chro_chr <- mat_gc_ord_num_sumslide_chro[mat_gc_ord_num_sumslide_chro[, 1] %in% chr, ]
  # Remove the chromosome column
  mat_gc_ord_num_sumslide_chr <- mat_gc_ord_num_sumslide_chro_chr[, -1]
  # Convert to numeric: Output is the same data frame with all entries converted into numerics.
  mat_gc_ord_num_sumslide_chr <- as.data.frame(lapply(mat_gc_ord_num_sumslide_chr, function(x) as.numeric(x)))
  # Calculate the sum for each column
  mat_gc_ord_num_sumslide_chr_sum <- as.data.frame(lapply(mat_gc_ord_num_sumslide_chr, function(x) sum(x, na.rm = TRUE)))
  # Store the result in the list
  mat_gc_ord_num_sumslide_chr_sum_list[[chr]] <- mat_gc_ord_num_sumslide_chr_sum
}
rm(mat_gc_ord_num_sumslide_chr_sum)

# Calculate 95th percentile of gene expression for the autosome treating all autosomes as one chromosome
autosome <- c("1", "2", "3", "4", "5", 
              "6", "7", "8", "9", "10", 
              "11", "12", "13", "14", "15", 
              "16", "17", "18", "19")
mat_gc_ord_num_sumslide_chro_autosome <- mat_gc_ord_num_sumslide_chro[mat_gc_ord_num_sumslide_chro[, 1] %in% autosome, ]
mat_gc_ord_num_sumslide_autosome <- mat_gc_ord_num_sumslide_chro_autosome[,-1]
## Convert to numeric
mat_gc_ord_num_sumslide_autosome <- as.data.frame(lapply(mat_gc_ord_num_sumslide_autosome, function(x) as.numeric(x)))
## Calculate 95th percentile & median of gene expression on the autosome & X
mat_gc_ord_num_sumslide_autosome_sum <- as.data.frame(lapply(mat_gc_ord_num_sumslide_autosome, function(x) sum(x, na.rm = TRUE)))
## Insert the results into the list
mat_gc_ord_num_sumslide_chr_sum_list[["auto"]] <- mat_gc_ord_num_sumslide_autosome_sum
## rbind all data frames in the list
mat_gc_ord_num_sumslide_chr_sum <- do.call(rbind, mat_gc_ord_num_sumslide_chr_sum_list)

# Calculate Z-score of X[ECDF95]
mat_gc_ord_num_sumslide_x_sum <- mat_gc_ord_num_sumslide_chr_sum[rownames(mat_gc_ord_num_sumslide_chr_sum) == "X", ]
mat_gc_ord_num_sumslide_auto_sum <- mat_gc_ord_num_sumslide_chr_sum[rownames(mat_gc_ord_num_sumslide_chr_sum) %in% autosome, ] 
## Calculate m&sd of autosomes[sum]
mat_gc_ord_num_sumslide_auto_sum_mean <- as.data.frame(colMeans(mat_gc_ord_num_sumslide_auto_sum))
mat_gc_ord_num_sumslide_auto_sum_mean <- as.data.frame(t(mat_gc_ord_num_sumslide_auto_sum_mean))
rownames(mat_gc_ord_num_sumslide_auto_sum_mean) <- c("mean")
mat_gc_ord_num_sumslide_auto_sum_sd <- as.data.frame(lapply(mat_gc_ord_num_sumslide_auto_sum, function(x) sd(x)))
rownames(mat_gc_ord_num_sumslide_auto_sum_sd) <- c("sd")
## Calculate Z-score of X[ECDF95]
mat_gc_ord_num_sumslide_x_sum_z_score <- (mat_gc_ord_num_sumslide_x_sum - mat_gc_ord_num_sumslide_auto_sum_mean)/mat_gc_ord_num_sumslide_auto_sum_sd
rownames(mat_gc_ord_num_sumslide_x_sum_z_score) <- c("x_sum_z_score")

# Generate a final data frame
rownames(pst_ord_sumslide) <- c("pst_ord_sumslide")
identical(colnames(pst_ord_sumslide), colnames(mat_gc_ord_num_sumslide_chr_sum))
mat_gc_ord_num_sumslide_chr_sum <- rbind(pst_ord_sumslide, mat_gc_ord_num_sumslide_chr_sum)
identical(colnames(mat_gc_ord_num_sumslide_x_sum_z_score), colnames(mat_gc_ord_num_sumslide_chr_sum))
mat_gc_ord_num_sumslide_chr_sum <- rbind(mat_gc_ord_num_sumslide_chr_sum, mat_gc_ord_num_sumslide_x_sum_z_score)
mat_gc_ord_num_sumslide_chr_sum <- as.data.frame(t(mat_gc_ord_num_sumslide_chr_sum))
save(mat_gc_ord_num_sumslide_chr_sum, file = "/workdir/bl588/MSCI/figure/figure.2/mat_gc_ord_num_sumslide_chr_sum_ref_260601.Rda")
# save(mat_gc_ord_num_sumslide_chr_sum, file = "/workdir/bl588/MSCI/figure/figure.2/mat_gc_ord_num_sumslide_chr_sum_spo11WT_260527.Rda")
# save(mat_gc_ord_num_sumslide_chr_sum, file = "/workdir/bl588/MSCI/figure/figure.2/mat_gc_ord_num_sumslide_chr_sum_hormad1WT_260527.Rda")
# save(mat_gc_ord_num_sumslide_chr_sum, file = "/workdir/bl588/MSCI/figure/figure.2/mat_gc_ord_num_sumslide_chr_sum_topbp1WT_260527.Rda")

# 여기까지 한 번에 돌려도 됨(확인 완료 on 260527!)

# 여기까지 돌림. 돌아와서 결과 및 콘솔 확인하기

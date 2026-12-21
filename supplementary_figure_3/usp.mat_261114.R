# Generate raw count matrix for unspliced transcripts --------------------------
setwd("/workdir/bl588/MSCI/unspliced.count.matrix")
## Open count matrix and meta-data
load("/workdir/bl588/MSCI/unspliced.count.matrix/usp_merged_subset_251016.Rda")
### Check whether all entries are integers (whole numbers)
all(usp_subset@x %% 1 == 0) # Returns TRUE --> All integers!
#### all(): The all() function returns TRUE only when all elements of a logical vector are TRUE.
#### In R, %% is the modulo operator. It calculates the remainder after division.
##### 5 %% 2 --> 1
##### When you use %% 1, you're dividing by 1 and checking the remainder.
###### 5 %% 1 --> 0

## Append a prefix to colnames
colnames(usp_subset) <- paste0("spo11_", colnames(usp_subset))

## Subset count matrix
load("/local/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/cellID_spo11WT_260811.Rda") # These are cells used in merged.wt_spo11 before & after using raw count matrix, which are exatly identical.
usp_subset <- usp_subset[,cellID_spo11WT]

## Generate a goal matrix
load("/workdir/bl588/MSCI/unspliced.count.matrix/pst_261113.Rda")
identical(colnames(pst), colnames(usp_subset)) # Returns TRUE
usp_subset_df <- as.data.frame(as.matrix(usp_subset))
mat_meta.data <- rbind(pst, usp_subset_df)
save(mat_meta.data, file = "/workdir/bl588/MSCI/unspliced.count.matrix/mat_meta.data_usp_rawCounts_spo11WT_261114.Rda")

# Calculate the sum for each sliding window of 15 columns ----------------------

# Filter germ cells
setwd("/workdir/bl588/MSCI/unspliced.count.matrix")
load("/workdir/bl588/MSCI/unspliced.count.matrix/mat_meta.data_usp_rawCounts_spo11WT_261114.Rda")
load("/workdir/bl588/MSCI/unspliced.count.matrix/cellID_spo11WT_gc_261114.Rda") 
mat_meta.data_gc <- mat_meta.data[,cellID_spo11WT_gc]
identical(cellID_spo11WT_gc, colnames(mat_meta.data_gc)) # Returns TRUE
rm(mat_meta.data)

# Order columns by pseudotime
mat_meta.data_gc_ord <- mat_meta.data_gc[ ,order(as.numeric(mat_meta.data_gc["pseudotime",]))]
## Sanity check: Row order is not changed after ordering.
identical(rownames(mat_meta.data_gc), rownames(mat_meta.data_gc_ord))
## Extract the ordered cell type row
cell_type_germ_cell_ord <- mat_meta.data_gc_ord["cellType",]
## Remove meta data except pseudotime
rownames(mat_meta.data_gc_ord)[1:86]
mat_pst_gc_ord <- mat_meta.data_gc_ord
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
save(mat_pst_gc_ord_num_sumslide, file = "/workdir/bl588/MSCI/unspliced.count.matrix/mat_pst_gc_ord_num_sumslide_merged.wt_spo11_win15_usp_261114.Rda")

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
save(mat_gc_ord_num_sumslide_chr_sum, file = "/workdir/bl588/MSCI/unspliced.count.matrix/mat_gc_ord_num_sumslide_chr_sum_spo11WT_usp_261114.Rda")

# Filter germ cells부터 여기까지 한 번에 돌려도 됨(확인 완료 on 261114)

# Filter germ cells부터 여기까지 돌려놨음. 돌아와서 결과 및 콘솔 확인하기

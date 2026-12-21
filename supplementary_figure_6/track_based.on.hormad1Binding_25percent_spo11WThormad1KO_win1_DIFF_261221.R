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
load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/mat_pst_gc_ord_num_sumslide_hormad1KO_win1_261119.Rda") # Hormad1 KO from HORMAD1 dataset (raw counts/ win1)
mat_pst_gc_ord_num_sumslide_ko <- mat_pst_gc_ord_num_sumslide
rm(mat_pst_gc_ord_num_sumslide)
load("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_mergedWT_pseudotime/mat_pst_gc_ord_num_sumslide_merged.wt_spo11_win1_261119.Rda") # WT from SPO11 dataset (raw counts/ win1)
identical(rownames(mat_pst_gc_ord_num_sumslide), rownames(mat_pst_gc_ord_num_sumslide_ko)) # Returns TRUE

## Subset Hormad1 binding data
### Keep genes only existing in mat_pst_gc_ord_num_sumslide
hormad1Binding_LZ_sorted <- hormad1Binding_LZ_sorted[rownames(hormad1Binding_LZ_sorted) %in% rownames(mat_pst_gc_ord_num_sumslide), ] # After this step, all row names in "hormad1Binding_LZ_sorted" exist in the count matrix "mat_pst_gc_ord_num_sumslide".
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
  top = as.numeric(top_sum_auto),
  bottom = as.numeric(bottom_sum_auto)
)
expr_spo11_top.bottom_auto_ko <- data.frame(
  pst_ord_sumslide = as.numeric(mat_pst_gc_ord_num_sumslide_ko[1, ]),
  top = as.numeric(top_sum_auto_ko),
  bottom = as.numeric(bottom_sum_auto_ko)
)

### Calculate a sizing factor to fit Spo11 WT profile into Hormad1 KO profile. Apply this value to line 63 & 64
auto_top_mean <- mean(expr_spo11_top.bottom_auto$top[expr_spo11_top.bottom_auto$pst_ord_sumslide <= 0.7]) # Returns 12529
auto_top_ko_mean <- mean(expr_spo11_top.bottom_auto_ko$top[expr_spo11_top.bottom_auto_ko$pst_ord_sumslide <= 0.7]) # Returns 3099.351
auto_bottom_mean <- mean(expr_spo11_top.bottom_auto$bottom[expr_spo11_top.bottom_auto$pst_ord_sumslide <= 0.7]) # Returns 6795.784
auto_bottom_ko_mean <- mean(expr_spo11_top.bottom_auto_ko$bottom[expr_spo11_top.bottom_auto_ko$pst_ord_sumslide <= 0.7]) # Returns 1857.956

### Reflect sizing factor to SPO11 WT dataset
expr_spo11_top.bottom_auto <- data.frame(
  pst_ord_sumslide = as.numeric(mat_pst_gc_ord_num_sumslide[1, ]),
  top = as.numeric(top_sum_auto)*auto_top_ko_mean/auto_top_mean,
  bottom = as.numeric(bottom_sum_auto)*auto_bottom_ko_mean/auto_bottom_mean
)






## Calculate a sizing factor to fit Spo11 WT profile into Hormad1 KO profile
auto_mean_wt <- mean(mat_gc_ord_num_sumslide_chr_sum$auto[mat_gc_ord_num_sumslide_chr_sum$pst_ord_sumslide <= 10]) # Returns 156767
x_mean_wt <- mean(mat_gc_ord_num_sumslide_chr_sum$X[mat_gc_ord_num_sumslide_chr_sum$pst_ord_sumslide <= 10]) # Returns 3872.178
auto_mean_ko <- mean(mat_gc_ord_num_sumslide_chr_sum_ko$auto[mat_gc_ord_num_sumslide_chr_sum_ko$pst_ord_sumslide <= 10]) # Returns 38832.53
x_mean_ko <- mean(mat_gc_ord_num_sumslide_chr_sum_ko$X[mat_gc_ord_num_sumslide_chr_sum_ko$pst_ord_sumslide <= 10]) # Returns 1009.07
auto_mean_wt/auto_mean_ko
x_mean_wt/x_mean_ko

mat_gc_ord_num_sumslide_chr_sum$auto_2 <- (mat_gc_ord_num_sumslide_chr_sum$auto/auto_mean_wt)*auto_mean_ko
mat_gc_ord_num_sumslide_chr_sum$X_2 <- (mat_gc_ord_num_sumslide_chr_sum$X/x_mean_wt)*x_mean_ko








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
  top = as.numeric(top_sum_X),#/3.837372,
  bottom = as.numeric(bottom_sum_X)#/3.837372
)

expr_spo11_top.bottom_X_ko <- data.frame(
  pst_ord_sumslide = as.numeric(mat_pst_gc_ord_num_sumslide_ko[1, ]),
  top = as.numeric(top_sum_X_ko),
  bottom = as.numeric(bottom_sum_X_ko)
)

### Calculate a sizing factor to fit Spo11 WT profile into Hormad1 KO profile. Apply this value to line 63 & 64
x_top_mean <- mean(expr_spo11_top.bottom_X$top[expr_spo11_top.bottom_X$pst_ord_sumslide <= 0.7]) # Returns 12529
x_top_ko_mean <- mean(expr_spo11_top.bottom_X_ko$top[expr_spo11_top.bottom_X_ko$pst_ord_sumslide <= 0.7]) # Returns 3099.351
x_bottom_mean <- mean(expr_spo11_top.bottom_X$bottom[expr_spo11_top.bottom_X$pst_ord_sumslide <= 0.7]) # Returns 6795.784
x_bottom_ko_mean <- mean(expr_spo11_top.bottom_X_ko$bottom[expr_spo11_top.bottom_X_ko$pst_ord_sumslide <= 0.7]) # Returns 1857.956

### Reflect sizing factor to SPO11 WT dataset

expr_spo11_top.bottom_X <- data.frame(
  pst_ord_sumslide = as.numeric(mat_pst_gc_ord_num_sumslide[1, ]),
  top = as.numeric(top_sum_X)*x_top_ko_mean/x_top_mean, #/3.837372,
  bottom = as.numeric(bottom_sum_X)*x_bottom_ko_mean/x_bottom_mean #/3.837372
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

# ============================================================
# 4. NEW: Combine autosomal and X-linked data
# ============================================================

expr_combined <- bind_rows(
  expr_all %>%
    mutate(chromosome = "Autosome"),
  
  expr_all_X %>%
    mutate(chromosome = "X")
)

# We use 'raw' rather than 'smooth' for the analysis.
# Each observation represents the summed expression
# of one binding quartile in one cell.


# ============================================================
# 5. NEW: Divide pseudotime into equal-width bins
# ============================================================

pst_min <- 0.03817410
pst_max <- 10

# Number of pseudotime bins
n_bins <- 15 # Original was 30

# Define identical bin boundaries for WT and KO
bin_breaks <- seq(
  pst_min,
  pst_max,
  length.out = n_bins + 1 # length.out specifies how many values seq() should generate/.
)

expr_binned <- expr_combined %>%
  filter(
    is.finite(pst_ord_sumslide),
    is.finite(raw),
    pst_ord_sumslide >= pst_min,
    pst_ord_sumslide <= pst_max
  ) %>%
  mutate(
    bin = cut( 
      pst_ord_sumslide,
      breaks = bin_breaks,
      include.lowest = TRUE, # Ensure that the minimum pseudotime value is included in the first bin.
      labels = FALSE # Assign integer bin numbers (1, 2, ..., 30) instead of interval labels.
    ),
    
    # Midpoint of each bin: bin is created first, and then bin_midpoint is calculated using the newly created bin column.
    bin_midpoint = (
      bin_breaks[bin] + bin_breaks[bin + 1]
    ) / 2
  )
# cut()
## cut() divides continuous numerical values into intervals (bins) and assigns each value to a bin. 
## Each bin is right-closed and left-open, except for the first bin.
## cut() assigns a bin number to every row independently.
identical(expr_combined[1:1046,], expr_binned[1:1046 ,1:7]) # Returns TRUE

# ============================================================
# Calculate WT vs. KO p-values within each pseudotime bin
# ============================================================

expr_bin_pvalues <- expr_binned %>%
  group_by(
    chromosome,
    group,
    bin,
    bin_midpoint
  ) %>%
  summarise( 
    # Number of observations for each genotype
    n_WT = sum(genotype == "WT"),
    n_KO = sum(genotype == "KO"),
    
    # Compare WT and KO expression using Welch's t-test
    p_value_welch = {
      wt <- raw[genotype == "WT"]
      ko <- raw[genotype == "KO"]
      
      if (length(wt) >= 2 && length(ko) >= 2) {
        tryCatch(
          t.test(wt, ko, paired = FALSE, var.equal = FALSE)$p.value,
          error = function(e) {
            message("T-test failed: ", e$message) # If an error occurs during the t-test, R executes these statements (rows) in order:
            NA_real_ # NA_real_ becomes the return value of the error-handling function.
          }
        )
      } else {
        NA_real_
      }
    },
    
    # Compare WT and KO expression using Student's t-test
    p_value_student = {
      wt <- raw[genotype == "WT"]
      ko <- raw[genotype == "KO"]
      
      if (length(wt) >= 2 && length(ko) >= 2) {
        tryCatch(
          t.test(wt, ko, paired = FALSE, var.equal = TRUE)$p.value,
          error = function(e) {
            message("T-test failed: ", e$message) # If an error occurs during the t-test, R executes these statements (rows) in order:
            NA_real_ # NA_real_ becomes the return value of the error-handling function.
          }
        )
      } else {
        NA_real_
      }
    },
    
    # Compare WT and KO expression using the Mann-Whitney U test
    p_value_mw = {
      wt <- raw[genotype == "WT"]
      ko <- raw[genotype == "KO"]
      
      if (length(wt) >= 2 && length(ko) >= 2) {
        tryCatch(
          wilcox.test(wt, ko, paired = FALSE, exact = FALSE)$p.value,
          error = function(e) {
            message("Mann-Whitney test failed: ", e$message)
            NA_real_
          }
        )
      } else {
        NA_real_
      }
    },
    
    .groups = "drop"
  ) %>%
  
  # Correct for multiple comparisons across all bins and groups
  mutate(
    p_adj_welch = p.adjust(p_value_welch, method = "bonferroni"),
    p_adj_student = p.adjust(p_value_student, method = "bonferroni"),
    p_adj_mw = p.adjust(p_value_mw, method = "bonferroni")
  )
# summarise() performs a calculation separately for each group defined by group_by(). 
## You don't need to write a for loop. summarise() automatically applies the calculation to each group.
## .groups = "drop"
### This tells summarise() to remove the grouping structure after completing the calculations.
### Without it, summarise() may retain some grouping information, which could affect subsequent mutate() or summarise() operations.
## mutate() preserves the number of rows, whereas summarise() reduces each group to one row.
# tryCatch() is a built-in R function that allows you to attempt an operation and specify what should happen if an error occurs.
## Its basic syntax is:
### tryCatch( # Attempt to execute code while handling possible errors
###   expression, # The expression R attempts to execute
###   error = function(e) { # Specifies what to do if an error occurs and defines a function that receives the error
###     # What to do if an error occurs
###   }
### )
#### error =
##### This is a named argument of tryCatch().
#### function(e): This creates an anonymous function, meaning a function without a separately assigned name.
##### e is the error object automatically passed to the function when an error occurs. You can give it another name.
###### R creates an error object containing information about what went wrong, including the error message.
#### NA_real_ is R's representation of a missing numeric (double-precision) value.

# Inspect results
print(expr_bin_pvalues, n = 60)


# ============================================================
# 6. NEW: Calculate mean and SD within each bin
# ============================================================

expr_bin_summary <- expr_binned %>%
  group_by(
    chromosome,
    group,
    genotype,
    bin,
    bin_midpoint
  ) %>%
  summarise(
    mean_expr = mean(raw, na.rm = TRUE), # na.rm = TRUE tells R to remove missing values (NA) before performing a calculation.
    sd_expr = sd(raw, na.rm = TRUE),
    n_cells = sum(!is.na(raw)),
    se_expr = sd_expr / sqrt(n_cells),
    .groups = "drop" # Remove all grouping information after calculating the summary statistics.
  ) %>%
  group_by(chromosome, group, bin, bin_midpoint) %>%
  filter(
    n_distinct(genotype) == 2, # n_distinct() counts the number of unique values in a vector.
    all(n_cells >= 2) # all() returns TRUE only when every element satisfies the specified condition.
  ) %>%
  ungroup() %>%
  mutate(
    color_group = paste(genotype, group, sep = "_")
  )

# Inspect cell numbers per bin
# print(
#   expr_bin_summary %>%
#     select(
#       chromosome,
#       group,
#       genotype,
#       bin,
#       n_cells
#     ),
#   n = 60
# )


# ============================================================
# 7. NEW: Calculate genotype differences
# ============================================================

# Place WT and KO measurements in separate columns
expr_difference <- expr_bin_summary %>%
  pivot_wider( # Transforms data from long format to wide format (https://tidyr.tidyverse.org/reference/pivot_wider.html).
    id_cols = c(chromosome, group, bin, bin_midpoint), # id_cols tells R which rows should be combined into a single row.
    names_from = genotype, # Use the values in the 'genotype' column (WT and KO) to create separate columns. It determines the names of the new columns.
    values_from = c( # Determines what data goes into those new columns.
      mean_expr,
      sd_expr,
      n_cells
    )
  ) %>%
  filter(
    !is.na(mean_expr_WT),
    !is.na(mean_expr_KO),
    n_cells_WT >= 2, # Why two? Because calculating the sample standard deviation requires at least two observations.
    n_cells_KO >= 2
  ) %>%
  mutate(
    
    # Absolute-scale difference (KO - WT)
    mean_diff = mean_expr_KO - mean_expr_WT,
    
    # Standard error of difference between means
    se_diff = sqrt( # For two independent variables, Var(X - Y) = Var(X) + Var(Y) 
      sd_expr_KO^2 / n_cells_KO +
        sd_expr_WT^2 / n_cells_WT
    ),
    
    # Log2 fold change
    log2FC = log2(
      (mean_expr_KO + 1) /
        (mean_expr_WT + 1)
    ),
    
    # Approximate SE of log2 fold change
    se_log2FC = sqrt(
      sd_expr_KO^2 /
        (n_cells_KO * (mean_expr_KO + 1)^2) +
        sd_expr_WT^2 /
        (n_cells_WT * (mean_expr_WT + 1)^2)
    ) / log(2)
  )

# Check calculated differences
head(expr_difference)


# ============================================================
# Calculate the difference of genotype differences
# between top and bottom HORMAD1 binding quartiles
# ============================================================

# Step 1. Combine the original cell-level expression data

expr_interaction <- bind_rows(
  expr_spo11_top.bottom_auto %>%
    mutate(chromosome = "Autosome", genotype = "WT"),
  
  expr_spo11_top.bottom_auto_ko %>%
    mutate(chromosome = "Autosome", genotype = "KO"),
  
  expr_spo11_top.bottom_X %>%
    mutate(chromosome = "X", genotype = "WT"),
  
  expr_spo11_top.bottom_X_ko %>%
    mutate(chromosome = "X", genotype = "KO")
)

# Step 2. Assign cells to pseudotime bins

expr_interaction_binned <- expr_interaction %>%
  filter(
    is.finite(pst_ord_sumslide),
    is.finite(top),
    is.finite(bottom),
    pst_ord_sumslide >= pst_min,
    pst_ord_sumslide <= pst_max
  ) %>%
  mutate(
    bin = cut(
      pst_ord_sumslide,
      breaks = bin_breaks,
      include.lowest = TRUE,
      labels = FALSE
    ),
    
    bin_midpoint = (
      bin_breaks[bin] + bin_breaks[bin + 1]
    ) / 2,
    
    # Calculate top - bottom expression for each cell
    diff_top_bottom = top - bottom
  )

# Step 3. Calculate the p-value using Welch's t-test

expr_bin_interaction_pvalues <- expr_interaction_binned %>%
  group_by(
    chromosome,
    bin,
    bin_midpoint
  ) %>%
  summarise(
    
    # Number of cells in each genotype
    n_WT = sum(genotype == "WT"),
    n_KO = sum(genotype == "KO"),
    
    # Mean top - bottom difference in each genotype
    mean_diff_WT = mean(diff_top_bottom[genotype == "WT"]),
    mean_diff_KO = mean(diff_top_bottom[genotype == "KO"]),
    
    # Difference of differences
    diff_of_diff = mean_diff_KO - mean_diff_WT,
    
    # Welch's t-test
    p_value_welch = {
      
      wt <- diff_top_bottom[genotype == "WT"]
      ko <- diff_top_bottom[genotype == "KO"]
      
      if (length(wt) >= 2 && length(ko) >= 2) {
        tryCatch(
          t.test(wt, ko, paired = FALSE, var.equal = FALSE)$p.value,
          error = function(e) {
            message("T-test failed: ", e$message)
            NA_real_
          }
        )
      } else {
        NA_real_
      }
    },
    
    .groups = "drop"
  ) %>%
  mutate(p_adj_welch = p.adjust(p_value_welch, method = "bonferroni")
  )


# ============================================================
# Calculate the difference of log2 fold changes
# between top and bottom HORMAD1 binding quartiles
# ============================================================

expr_bin_ratio_summary <- expr_interaction_binned %>%
  group_by(
    chromosome,
    genotype,
    bin,
    bin_midpoint
  ) %>%
  summarise(
    
    # Number of cells
    n_cells = n(),
    
    # Mean expression of top and bottom quartiles
    mean_top = mean(top),
    mean_bottom = mean(bottom),
    
    # Log2 ratio between top and bottom quartiles
    log2_ratio = log2(
      (mean_top + 1) / (mean_bottom + 1)
    ),
    
    # Variance of the estimated log2 ratio
    # using the delta method
    var_log2_ratio = if (n_cells >= 2) {
      (
        var(top) / (mean_top + 1)^2 +
          var(bottom) / (mean_bottom + 1)^2 -
          2 * cov(top, bottom) /
          ((mean_top + 1) * (mean_bottom + 1))
      ) / (n_cells * log(2)^2)
    } else {
      NA_real_
    },
    
    .groups = "drop"
  )


# ============================================================
# 8. NEW: Define plotting colors and theme
# ============================================================

# Use the original top/bottom quartile colors
group_cols <- c(
  top = "#4A145E",
  bottom = "#A78BFA"
)

expr_difference <- expr_difference %>%
  mutate(
    group = factor(
      group,
      levels = c("top", "bottom")
    )
  )

plot_theme <- theme_minimal() +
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

axis_factor <- 15
scale_axis_labels <- function(x) {
  x * axis_factor
}


# ============================================================
# 9. NEW: Plot absolute difference - Autosome
# ============================================================

plot_auto_absolute <- ggplot(
  subset(expr_difference, chromosome == "Autosome"),
  aes(
    x = bin_midpoint,
    y = mean_diff,
    color = group,
    group = group
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "gray50",
    linewidth = 0.4
  ) +
  geom_errorbar(
    aes(
      ymin = mean_diff - se_diff,
      ymax = mean_diff + se_diff
    ),
    color = "black",
    width = 0.2,
    linewidth = 0.6,
    alpha = 0.5
  ) +
  geom_line(
    linewidth = 0.7
  ) +
  geom_point(
    size = 1.2
  ) +
  scale_color_manual(
    values = group_cols
  ) +
  scale_x_continuous(
    expand = c(0, 0),
    breaks = c(50, 100, 150) / axis_factor,
    labels = scale_axis_labels
  ) + 
  scale_y_continuous(
    breaks = c(-15000, -7500, 0, 7500) / axis_factor,
    labels = scale_axis_labels
  ) +
  labs(
    #title = "Autosomes: Absolute difference",
    x = NULL,
    y = "Counts"
  ) +
  coord_cartesian(
    xlim = c(pst_min, pst_max)
  ) +
  plot_theme


# ============================================================
# 10. NEW: Plot absolute difference - X chromosome
# ============================================================

plot_X_absolute <- ggplot(
  subset(expr_difference, chromosome == "X"),
  aes(
    x = bin_midpoint,
    y = mean_diff,
    color = group,
    group = group
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "gray50",
    linewidth = 0.4
  ) +
  geom_errorbar(
    aes(
      ymin = mean_diff - se_diff,
      ymax = mean_diff + se_diff
    ),
    color = "black",
    width = 0.2,
    linewidth = 0.6,
    alpha = 0.5
  ) +
  geom_line(
    linewidth = 0.7
  ) +
  geom_point(
    size = 1.2
  ) +
  scale_color_manual(
    values = group_cols
  ) +
  scale_x_continuous(
    expand = c(0, 0),
    breaks = c(50, 100, 150) / axis_factor,
    labels = scale_axis_labels
  ) + 
  scale_y_continuous(
    breaks = c(-150, -0, 150, 300) / axis_factor,
    labels = scale_axis_labels
  ) +
  labs(
    #title = "X chromosome: Absolute difference",
    x = NULL,
    y = "Counts"
  ) +
  coord_cartesian(
    xlim = c(pst_min, pst_max)
  ) +
  plot_theme


# ============================================================
# 11. NEW: Plot log2FC - Autosome
# ============================================================

plot_auto_log2FC <- ggplot(
  subset(expr_difference, chromosome == "Autosome"),
  aes(
    x = bin_midpoint,
    y = log2FC,
    color = group,
    group = group
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "gray50",
    linewidth = 0.4
  ) +
  geom_errorbar(
    aes(
      ymin = log2FC - se_log2FC,
      ymax = log2FC + se_log2FC
    ),
    color = "black",
    width = 0.2,
    linewidth = 0.6,
    alpha = 0.5
  ) +
  geom_line(
    linewidth = 0.7
  ) +
  geom_point(
    size = 1.2
  ) +
  scale_color_manual(
    values = group_cols
  ) +
  scale_x_continuous(
    expand = c(0, 0),
    breaks = c(50, 100, 150) / axis_factor,
    labels = scale_axis_labels
  ) + 
  labs(
    #title = "Autosomes: Log2 fold change",
    x = NULL,
    y = expression(log[2]("Ratio"))
  ) +
  coord_cartesian(
    xlim = c(pst_min, pst_max)
  ) +
  plot_theme


# ============================================================
# 12. NEW: Plot log2FC - X chromosome
# ============================================================

plot_X_log2FC <- ggplot(
  subset(expr_difference, chromosome == "X"),
  aes(
    x = bin_midpoint,
    y = log2FC,
    color = group,
    group = group
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "gray50",
    linewidth = 0.4
  ) +
  geom_errorbar(
    aes(
      ymin = log2FC - se_log2FC,
      ymax = log2FC + se_log2FC
    ),
    color = "black",
    width = 0.2,
    linewidth = 0.6,
    alpha = 0.5
  ) +
  geom_line(
    linewidth = 0.7
  ) +
  geom_point(
    size = 1.2
  ) +
  scale_color_manual(
    values = group_cols
  ) +
  scale_x_continuous(
    expand = c(0, 0),
    breaks = c(50, 100, 150) / axis_factor,
    labels = scale_axis_labels
  ) + 
  labs(
    #title = "X chromosome: Log2 fold change",
    x = NULL,
    y = expression(log[2]("Ratio"))
  ) +
  coord_cartesian(
    xlim = c(pst_min, pst_max)
  ) +
  plot_theme

# ============================================================
# 14. NEW: Define colors for binned expression plots
# ============================================================

expression_cols <- c(
  WT_top = "#08306B",
  WT_bottom = "#6BAED6",
  KO_top = "#67000D",
  KO_bottom = "#FB6A4A"
)

plot_auto_binned <- ggplot(
  subset(expr_bin_summary, chromosome == "Autosome"),
  aes(
    x = bin_midpoint,
    y = mean_expr,
    color = color_group,
    group = color_group
  )
) +
  geom_errorbar(
    aes(
      ymin = mean_expr - se_expr,
      ymax = mean_expr + se_expr
    ),
    color = "black",
    width = 0.2,
    linewidth = 0.6,
    alpha = 0.5
  ) +
  geom_line(
    linewidth = 0.7
  ) +
  geom_point(
    size = 1.2
  ) +
  scale_color_manual(
    values = expression_cols
  ) +
  scale_x_continuous(
    expand = c(0, 0),
    breaks = c(50, 100, 150) / axis_factor,
    labels = scale_axis_labels
  ) + 
  scale_y_continuous(
    breaks = c(0, 5000, 10000, 15000, 20000, 25000) / axis_factor,
    labels = scale_axis_labels
  ) +
  labs(
    x = NULL,
    y = "Counts"
  ) +
  coord_cartesian(
    xlim = c(pst_min, pst_max),
    ylim = c(0, 1400)
  ) +
  plot_theme
plot_auto_binned

plot_X_binned <- ggplot(
  subset(expr_bin_summary, chromosome == "X"),
  aes(
    x = bin_midpoint,
    y = mean_expr,
    color = color_group,
    group = color_group
  )
) +
  geom_errorbar(
    aes(
      ymin = mean_expr - se_expr,
      ymax = mean_expr + se_expr
    ),
    color = "black",
    width = 0.2,
    linewidth = 0.6,
    alpha = 0.5
  ) +
  geom_line(
    linewidth = 0.7
  ) +
  geom_point(
    size = 1.2
  ) +
  scale_color_manual(
    values = expression_cols
  ) +
  scale_x_continuous(
    expand = c(0, 0),
    breaks = c(50, 100, 150) / axis_factor,
    labels = scale_axis_labels
  ) + 
  scale_y_continuous(
    breaks = c(0, 200, 400, 600) / axis_factor,
    labels = scale_axis_labels
  ) +
  labs(
    x = NULL,
    y = "Counts"
  ) +
  coord_cartesian(
    xlim = c(pst_min, pst_max),
    ylim = c(0, 40)
  ) +
  plot_theme
plot_X_binned


# ============================================================
# Extract Hormad1 expression from the WT count matrix
# ============================================================

expr_Hormad1 <- data.frame(
  pst_ord_sumslide = as.numeric(mat_pst_gc_ord_num_sumslide["pseudotime", ]),
  raw = as.numeric(mat_pst_gc_ord_num_sumslide["Hormad1", ])
)

# Assign cells to the same pseudotime bins
expr_Hormad1_binned <- expr_Hormad1 %>%
  filter(
    is.finite(pst_ord_sumslide),
    is.finite(raw),
    pst_ord_sumslide >= pst_min,
    pst_ord_sumslide <= pst_max
  ) %>%
  mutate(
    bin = cut(
      pst_ord_sumslide,
      breaks = bin_breaks,
      include.lowest = TRUE,
      labels = FALSE
    ),
    bin_midpoint = (
      bin_breaks[bin] + bin_breaks[bin + 1]
    ) / 2
  )

expr_Hormad1_bin_summary <- expr_Hormad1_binned %>%
  group_by(
    bin,
    bin_midpoint
  ) %>%
  summarise(
    mean_expr = mean(raw, na.rm = TRUE),
    sd_expr = sd(raw, na.rm = TRUE),
    n_cells = sum(!is.na(raw)),
    se_expr = sd_expr / sqrt(n_cells),
    .groups = "drop"
  ) %>%
  group_by(bin, bin_midpoint) %>%
  filter(
    all(n_cells >= 2) # all() returns TRUE only when every element satisfies the specified condition.
  ) %>%
  ungroup() # Remove grouping information after filtering.

plot_Hormad1_binned <- ggplot(
  expr_Hormad1_bin_summary,
  aes(
    x = bin_midpoint,
    y = mean_expr
  )
) +
  geom_errorbar(
    aes(
      ymin = mean_expr - se_expr,
      ymax = mean_expr + se_expr
    ),
    color = "black",
    width = 0.2,
    linewidth = 0.6,
    alpha = 1
  ) +
  geom_line(
    color = "#808080",
    linewidth = 0.7
  ) +
  geom_point(
    color = "#808080",
    size = 1.2
  ) +
  scale_x_continuous(
    expand = c(0, 0),
    breaks = c(50, 100, 150) / axis_factor,
    labels = scale_axis_labels
  ) + 
  scale_y_continuous(
    breaks = c(0, 200, 400) / axis_factor,
    labels = scale_axis_labels
  ) +
  labs(
    x = NULL,
    y = "Counts",
    title = NULL
  ) +
  coord_cartesian(
    xlim = c(pst_min, pst_max)
  ) +
  plot_theme

plot_Hormad1_binned


# ============================================================
# 13. NEW: Combine plots vertically (4 rows x 1 column)
# ============================================================


combined.plot_diff <- 
  plot_auto_binned + 
  plot_auto_absolute + 
  plot_auto_log2FC + 
  plot_Hormad1_binned + 
  plot_X_binned + 
  plot_X_absolute + 
  plot_X_log2FC + 
  plot_Hormad1_binned + 
  plot_layout(
    ncol = 1,
    heights = c(1, 1, 1, 0.5, 1, 1, 1, 0.5)
  )

pdf("/workdir/bl588/MSCI/hormad1/combined.plot_diff_261130.pdf", width = 6, height = 20)
combined.plot_diff
dev.off()  

# 처음부터 여기까지 한 번에 돌려도 됨(확인 완료 on 261124)

# 점심 먹고 돌아와서 새 플랏 만들고 다운받기 --> log p-value

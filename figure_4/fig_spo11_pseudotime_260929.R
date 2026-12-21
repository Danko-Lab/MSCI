# Figure 4 without merged WT LOESS curve

setwd("/workdir/bl588/MSCI/figure/V2_rawCounts/fig_spo11_pseudotime")

library(ggplot2)
library(tidyr)
library(viridis)
library(patchwork)
library(ggrastr)
library(zoo)
library(dplyr)

# Load datasets: You can start from here.

## Spo11 KO
load("/workdir/bl588/MSCI/figure/figure.2/mat_gc_ord_num_sumslide_chr_sum_spo11KO_260528.Rda")
mat_gc_ord_num_sumslide_chr_sum_ko <- mat_gc_ord_num_sumslide_chr_sum
rm(mat_gc_ord_num_sumslide_chr_sum)

## Spo11 WT
load("/workdir/bl588/MSCI/figure/figure.2/mat_gc_ord_num_sumslide_chr_sum_spo11WT_260527.Rda")

## For geom_line
wt_smooth <- mat_gc_ord_num_sumslide_chr_sum %>%
  
  arrange(pst_ord_sumslide) %>%
  # Sort rows by pseudotime so neighboring rows represent neighboring
  # positions along the pseudotime trajectory.
  
  mutate( # mutate() keeps all existing columns and adds these three new columns:
    auto_smooth = rollmean(
      auto, # Values to smooth: autosomal counts.
      k = 21, # Calculate each mean using 21 neighboring observations.
      fill = NA, # Assign NA where a complete 21-point window is unavailable, such as at the beginning and end of the trajectory.
      align = "center" # Center the 21-point window on the current observation: 10 before + current point + 10 after.
      ## In other words, the rolling mean at a given row is calculated from: 10 observations before + the current observation + 10 observations after = 21 observations
    ),
    
    X_smooth = rollmean(
      X, # X-chromosome counts
      k = 21,
      fill = NA,
      align = "center"
    ),
    
    x_sum_z_score_smooth = rollmean(
      x_sum_z_score, # X-chromosome z-score
      k = 21,
      fill = NA,
      align = "center"
    )
  )

ko_smooth <- mat_gc_ord_num_sumslide_chr_sum_ko %>%
  
  arrange(pst_ord_sumslide) %>%
  # Sort rows by pseudotime so neighboring rows represent neighboring
  # positions along the pseudotime trajectory.
  
  mutate( # mutate() keeps all existing columns and adds these three new columns:
    auto_smooth = rollmean(
      auto, # Values to smooth: autosomal counts.
      k = 21, # Calculate each mean using 21 neighboring observations.
      fill = NA, # Assign NA where a complete 21-point window is unavailable, such as at the beginning and end of the trajectory.
      align = "center" # Center the 21-point window on the current observation: 10 before + current point + 10 after.
      ## In other words, the rolling mean at a given row is calculated from: 10 observations before + the current observation + 10 observations after = 21 observations
    ),
    
    X_smooth = rollmean(
      X, # X-chromosome counts
      k = 21,
      fill = NA,
      align = "center"
    ),
    
    x_sum_z_score_smooth = rollmean(
      x_sum_z_score, # X-chromosome z-score
      k = 21,
      fill = NA,
      align = "center"
    )
  )

identical(mat_gc_ord_num_sumslide_chr_sum, wt_smooth[,1:24]) # Returns TRUE
identical(mat_gc_ord_num_sumslide_chr_sum_ko, ko_smooth[,1:24]) # Returns TRUE

# Plot

## Autosome ECDF 95
auto_sum <- ggplot() +
  
  # WT (black)
  rasterise(geom_point(size = 0.8, alpha = 0.1,
             data = mat_gc_ord_num_sumslide_chr_sum,
             aes(x = pst_ord_sumslide, y = auto),
             colour = "black"), dpi = 600) +
  geom_line(
    data = wt_smooth,
    aes(x = pst_ord_sumslide, y = auto_smooth),
    colour = "#555555", linewidth = 0.5
  ) + 
  
  # KO (red)
  rasterise(geom_point(size = 0.8, alpha = 0.1,
             data = mat_gc_ord_num_sumslide_chr_sum_ko,
             aes(x = pst_ord_sumslide, y = auto),
             colour = "#DC143C"), dpi = 600) +
  geom_line(
      data = ko_smooth,
      aes(x = pst_ord_sumslide, y = auto_smooth),
      colour = "#A40000", linewidth = 0.5
    ) + 
  
  labs(x = NULL, y = "Counts") +
  theme_minimal() +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0), 
                     breaks = seq(0, 610000, by = 200000)) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line  = element_line(colour = "black"),
    axis.ticks = element_line(colour = "black"),
    axis.text  = element_text(colour = "black", size = 16),
    axis.title.y = element_text(size = 16),
    legend.title = element_blank(),
    legend.position = "none"
  ) +
  coord_cartesian(xlim = c(2.092555, 823.8984), ylim = c(min(mat_gc_ord_num_sumslide_chr_sum$auto)-20000, 610000)) + 
  theme(plot.margin = margin(0, 20, 0, 0))
auto_sum
auto_sum_inset <- ggplot() +
  
  # WT (black)
  rasterise(geom_point(size = 0.8, alpha = 0.5,
             data = mat_gc_ord_num_sumslide_chr_sum,
             aes(x = pst_ord_sumslide, y = auto),
             colour = "black"), dpi = 600) +
  geom_line(
    data = wt_smooth,
    aes(x = pst_ord_sumslide, y = auto_smooth),
    colour = "#555555", linewidth = 0.5
  ) + 
  
  # KO (red)
  rasterise(geom_point(size = 0.8, alpha = 0.5,
             data = mat_gc_ord_num_sumslide_chr_sum_ko,
             aes(x = pst_ord_sumslide, y = auto),
             colour = "#DC143C"), dpi = 600) +
  geom_line(
    data = ko_smooth,
    aes(x = pst_ord_sumslide, y = auto_smooth),
    colour = "#A40000", linewidth = 0.5
  ) + 
  
  labs(x = NULL, y = "Counts") +
  theme_minimal() +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0), 
                     breaks = seq(0, 610000, by = 200000)) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line  = element_line(colour = "black"),
    axis.ticks = element_line(colour = "black"),
    axis.text  = element_text(colour = "black", size = 16),
    axis.title.y = element_text(size = 16),
    legend.title = element_blank(),
    legend.position = "none"
  ) +
  coord_cartesian(xlim = c(2.092555, 150), ylim = c(min(mat_gc_ord_num_sumslide_chr_sum$auto)-20000, 610000)) + 
  theme(plot.margin = margin(0, 20, 0, 0))
auto_sum_inset

## X chromosome ECDF 95
x_sum <- ggplot() +
  
  # WT (black)
  rasterise(geom_point(size = 0.8, alpha = 0.1,
             data = mat_gc_ord_num_sumslide_chr_sum,
             aes(x = pst_ord_sumslide, y = X),
             colour = "black"), dpi = 600) +
  geom_line(
    data = wt_smooth,
    aes(x = pst_ord_sumslide, y = X_smooth),
    colour = "#555555", linewidth = 0.5
  ) + 
  
  # KO (red)
  rasterise(geom_point(size = 0.8, alpha = 0.1,
             data = mat_gc_ord_num_sumslide_chr_sum_ko,
             aes(x = pst_ord_sumslide, y = X),
             colour = "#DC143C"), dpi = 600) +
  geom_line(
    data = ko_smooth,
    aes(x = pst_ord_sumslide, y = X_smooth),
    colour = "#A40000", linewidth = 0.5
  ) + 
  
  labs(x = NULL, y = "Counts") +
  theme_minimal() +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0),
                     breaks = seq(0, 10000, by = 2500)) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line  = element_line(colour = "black"),
    axis.ticks = element_line(colour = "black"),
    axis.text  = element_text(colour = "black", size = 16),
    axis.title.y = element_text(size = 16),
    legend.title = element_blank(),
    legend.position = "none"
  ) +
  coord_cartesian(xlim = c(2.092555, 823.8984), ylim = c(0, max(mat_gc_ord_num_sumslide_chr_sum_ko$X)+500)) + 
  theme(plot.margin = margin(0, 20, 0, 0))
x_sum
x_sum_inset <- ggplot() +
  
  # WT (black)
  rasterise(geom_point(size = 0.8, alpha = 0.5,
             data = mat_gc_ord_num_sumslide_chr_sum,
             aes(x = pst_ord_sumslide, y = X),
             colour = "black"), dpi = 600) +
  geom_line(
    data = wt_smooth,
    aes(x = pst_ord_sumslide, y = X_smooth),
    colour = "#555555", linewidth = 0.5
  ) + 
  
  # KO (red)
  rasterise(geom_point(size = 0.8, alpha = 0.5,
             data = mat_gc_ord_num_sumslide_chr_sum_ko,
             aes(x = pst_ord_sumslide, y = X),
             colour = "#DC143C"), dpi = 600) +
  geom_line(
    data = ko_smooth,
    aes(x = pst_ord_sumslide, y = X_smooth),
    colour = "#A40000", linewidth = 0.5
  ) + 
  
  labs(x = NULL, y = "Counts") +
  theme_minimal() +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0),
                     breaks = seq(0, 10000, by = 2500)) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line  = element_line(colour = "black"),
    axis.ticks = element_line(colour = "black"),
    axis.text  = element_text(colour = "black", size = 16),
    axis.title.y = element_text(size = 16),
    legend.title = element_blank(),
    legend.position = "none"
  ) +
  coord_cartesian(xlim = c(2.092555, 150), ylim = c(0, max(mat_gc_ord_num_sumslide_chr_sum_ko$X)+500)) + 
  theme(plot.margin = margin(0, 20, 0, 0))
x_sum_inset

## Z-score plot
z.score <- ggplot() +
  
  # WT (black)
  rasterise(geom_point(size = 0.8, alpha = 0.1,
             data = mat_gc_ord_num_sumslide_chr_sum,
             aes(x = pst_ord_sumslide, y = x_sum_z_score),
             colour = "black"), dpi = 600) +
  geom_line(
    data = wt_smooth,
    aes(x = pst_ord_sumslide, y = x_sum_z_score_smooth),
    colour = "#555555", linewidth = 0.5
  ) + 
  
  # KO (red)
  rasterise(geom_point(size = 0.8, alpha = 0.1,
             data = mat_gc_ord_num_sumslide_chr_sum_ko,
             aes(x = pst_ord_sumslide, y = x_sum_z_score),
             colour = "#DC143C"), dpi = 600) +
  geom_line(
    data = ko_smooth,
    aes(x = pst_ord_sumslide, y = x_sum_z_score_smooth),
    colour = "#A40000", linewidth = 0.5
  ) + 
  
  labs(x = NULL, y = "Z-score") +
  theme_minimal() +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0)) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line  = element_line(colour = "black"),
    axis.ticks = element_line(colour = "black"),
    axis.text  = element_text(colour = "black", size = 16),
    axis.title.y = element_text(size = 16),
    legend.title = element_blank(),
    legend.position = "none"
  ) +
  coord_cartesian(xlim = c(2.092555, 823.8984), ylim = c(min(mat_gc_ord_num_sumslide_chr_sum_ko$x_sum_z_score)-0.1, max(mat_gc_ord_num_sumslide_chr_sum_ko$x_sum_z_score)+0.1)) + 
  theme(plot.margin = margin(0, 20, 0, 0))
z.score
z.score_inset <- ggplot() +
  
  # WT (black)
  rasterise(geom_point(size = 0.8, alpha = 0.5,
             data = mat_gc_ord_num_sumslide_chr_sum,
             aes(x = pst_ord_sumslide, y = x_sum_z_score),
             colour = "black"), dpi = 600) +
  geom_line(
    data = wt_smooth,
    aes(x = pst_ord_sumslide, y = x_sum_z_score_smooth),
    colour = "#555555", linewidth = 0.5
  ) + 
  
  # KO (red)
  rasterise(geom_point(size = 0.8, alpha = 0.5,
             data = mat_gc_ord_num_sumslide_chr_sum_ko,
             aes(x = pst_ord_sumslide, y = x_sum_z_score),
             colour = "#DC143C"), dpi = 600) +
  geom_line(
    data = ko_smooth,
    aes(x = pst_ord_sumslide, y = x_sum_z_score_smooth),
    colour = "#A40000", linewidth = 0.5
  ) + 
  
  labs(x = NULL, y = "Z-score") +
  theme_minimal() +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0)) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line  = element_line(colour = "black"),
    axis.ticks = element_line(colour = "black"),
    axis.text  = element_text(colour = "black", size = 16),
    axis.title.y = element_text(size = 16),
    legend.title = element_blank(),
    legend.position = "none"
  ) +
  coord_cartesian(xlim = c(2.092555, 150), ylim = c(min(mat_gc_ord_num_sumslide_chr_sum_ko$x_sum_z_score)-0.1, max(mat_gc_ord_num_sumslide_chr_sum_ko$x_sum_z_score)+0.1)) + 
  theme(plot.margin = margin(0, 20, 0, 0))
z.score_inset

## Stacked bar chart: 다시 한 번 원리 이해하면 좋을 것 같긴 함

### Spo1 KO
load("/workdir/bl588/MSCI/figure/figure3/mat_pst_gc_ord_sumpropslide_x_ecdf95_z_score_spo11_ko_win15_250926.Rda")
mat_pst_gc_ord_sumpropslide_x_ecdf95_z_score_ko <- mat_pst_gc_ord_sumpropslide_x_ecdf95_z_score
rm(mat_pst_gc_ord_sumpropslide_x_ecdf95_z_score)
identical(mat_pst_gc_ord_sumpropslide_x_ecdf95_z_score_ko$pst_ord_sumslide, mat_gc_ord_num_sumslide_chr_sum_ko$pst_ord_sumslide) # Returns TRUE

### Spo1 WT
load("/workdir/bl588/MSCI/figure/figure3/mat_pst_gc_ord_sumpropslide_x_ecdf95_z_score_spo11_wt_win15_250926.Rda")
identical(mat_pst_gc_ord_sumpropslide_x_ecdf95_z_score$pst_ord_sumslide, mat_gc_ord_num_sumslide_chr_sum$pst_ord_sumslide) # Returns TRUE

mat_pst_gc_ord_sumpropslide_x_ecdf95_z_score_long <- 
  mat_pst_gc_ord_sumpropslide_x_ecdf95_z_score %>%
  pivot_longer(cols = c("Spermatogonia",
                        "Pre-leptotene/leptotene spermatocytes",
                        "Zygotene spermatocytes",
                        "Pachytene spermatocytes", 
                        "Spermatids", 
                        "Spermatozoa"),
               names_to = "cell_type", 
               values_to = "proportion")
### Convert cell_type to a factor with the desired order
mat_pst_gc_ord_sumpropslide_x_ecdf95_z_score_long$cell_type <- 
  factor(mat_pst_gc_ord_sumpropslide_x_ecdf95_z_score_long$cell_type, 
         levels = c("Spermatogonia",
                    "Pre-leptotene/leptotene spermatocytes",
                    "Zygotene spermatocytes",
                    "Pachytene spermatocytes", 
                    "Spermatids", 
                    "Spermatozoa"))

mat_pst_gc_ord_sumpropslide_x_ecdf95_z_score_ko_long <- 
  mat_pst_gc_ord_sumpropslide_x_ecdf95_z_score_ko %>%
  pivot_longer(cols = c("Spermatogonia",
                        "Pre-leptotene/leptotene spermatocytes",
                        "Zygotene spermatocytes",
                        "Pachytene spermatocytes", 
                        "Spermatids", 
                        "Spermatozoa"),
               names_to = "cell_type", 
               values_to = "proportion")
### Convert cell_type to a factor with the desired order
mat_pst_gc_ord_sumpropslide_x_ecdf95_z_score_ko_long$cell_type <- 
  factor(mat_pst_gc_ord_sumpropslide_x_ecdf95_z_score_ko_long$cell_type, 
         levels = c("Spermatogonia",
                    "Pre-leptotene/leptotene spermatocytes",
                    "Zygotene spermatocytes",
                    "Pachytene spermatocytes", 
                    "Spermatids", 
                    "Spermatozoa"))
stackbar_no.leg <- ggplot(mat_pst_gc_ord_sumpropslide_x_ecdf95_z_score_long, aes(x = pst_ord_sumslide, y = proportion, fill = cell_type)) +
  # fill: This specifies that the fill color of the bars (or shapes) in the plot will be determined by the cell_type variable. 
  rasterise(geom_area(position = "stack"), dpi = 600) +  
  scale_fill_viridis_d() +       
  labs(x = NULL, y = "Proportion") +  
  theme_minimal() +               # Use a clean theme
  guides(fill = guide_legend(nrow = 6, byrow = TRUE)) +
  theme(legend.position = "none",
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text  = element_text(colour = "black", size = 16),
        axis.title.y = element_text(size = 16)) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, 1, by = 0.5)) + 
  coord_cartesian(xlim = c(2.092555, 823.8984)) + theme(plot.margin = margin(0, 20, 0, 0))
stackbar_no.leg
stackbar_no.leg_inset <- ggplot(mat_pst_gc_ord_sumpropslide_x_ecdf95_z_score_long, aes(x = pst_ord_sumslide, y = proportion, fill = cell_type)) +
  # fill: This specifies that the fill color of the bars (or shapes) in the plot will be determined by the cell_type variable. 
  rasterise(geom_area(position = "stack"), dpi = 600) +  
  scale_fill_viridis_d() +       
  labs(x = NULL, y = "Proportion") +  
  theme_minimal() +               # Use a clean theme
  guides(fill = guide_legend(nrow = 6, byrow = TRUE)) +
  theme(legend.position = "none",
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text  = element_text(colour = "black", size = 16),
        axis.title.y = element_text(size = 16)) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, 1, by = 0.5)) + 
  coord_cartesian(xlim = c(2.092555, 150)) + theme(plot.margin = margin(0, 20, 0, 0))
stackbar_no.leg_inset
# KO
stackbar_no.leg_ko <- ggplot(mat_pst_gc_ord_sumpropslide_x_ecdf95_z_score_ko_long, aes(x = pst_ord_sumslide, y = proportion, fill = cell_type)) +
  # fill: This specifies that the fill color of the bars (or shapes) in the plot will be determined by the cell_type variable. 
  rasterise(geom_area(position = "stack"), dpi = 600) +  
  scale_fill_viridis_d() +       
  labs(x = NULL, y = "Proportion") +  
  theme_minimal() +               # Use a clean theme
  guides(fill = guide_legend(nrow = 6, byrow = TRUE)) +
  theme(legend.position = "none",
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text  = element_text(colour = "black", size = 16),
        axis.title.y = element_text(size = 16)) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, 1, by = 0.5)) + 
  coord_cartesian(xlim = c(2.092555, 823.8984)) + theme(plot.margin = margin(0, 20, 0, 0))
stackbar_no.leg_ko
stackbar_no.leg_ko_inset <- ggplot(mat_pst_gc_ord_sumpropslide_x_ecdf95_z_score_ko_long, aes(x = pst_ord_sumslide, y = proportion, fill = cell_type)) +
  # fill: This specifies that the fill color of the bars (or shapes) in the plot will be determined by the cell_type variable. 
  rasterise(geom_area(position = "stack"), dpi = 600) +  
  scale_fill_viridis_d() +       
  labs(x = NULL, y = "Proportion") +  
  theme_minimal() +               # Use a clean theme
  guides(fill = guide_legend(nrow = 6, byrow = TRUE)) +
  theme(legend.position = "none",
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text  = element_text(colour = "black", size = 16),
        axis.title.y = element_text(size = 16)) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, 1, by = 0.5)) + 
  coord_cartesian(xlim = c(2.092555, 150)) + theme(plot.margin = margin(0, 20, 0, 0))
stackbar_no.leg_ko_inset

## Marker genes
load("/workdir/bl588/MSCI/figure/figure.2/marker_260601.Rda")

### For geom_line
marker_smooth <- marker %>%
  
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
    )
  )
identical(marker, marker_smooth[,1:16]) # Returns TRUE

wt_cols <- c(
  WT1 = "#009E73",  
  WT2 = "#0072B2",  
  WT3 = "#D55E00",  
  WT4 = "#CC79A7"   
)

Stra8 <- ggplot(marker, aes(x = pst_ord_sumslide, y = Stra8)) +
  rasterise(geom_point(aes(color = dataset), size = 0.8, alpha = 0.1), dpi = 600) +  # royal blue = #4169E1
  geom_line(data = marker_smooth, aes(x = pst_ord_sumslide, y = Stra8_smooth), colour = "black", linewidth = 0.5) + 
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
        #axis.text.x = element_blank(),
        axis.title.y = element_text(size = 16),
        legend.position = "none") + 
  coord_cartesian(xlim = c(2.092555, 823.8984), 
                  ylim = c(NA, max(marker$Stra8)+10)) + 
  theme(plot.margin = margin(0, 20, 0, 0))
Stra8
Stra8_inset <- ggplot(marker, aes(x = pst_ord_sumslide, y = Stra8)) +
  rasterise(geom_point(aes(color = dataset), size = 0.8, alpha = 0.5), dpi = 600) +  # royal blue = #4169E1
  geom_line(data = marker_smooth, aes(x = pst_ord_sumslide, y = Stra8_smooth), colour = "black", linewidth = 0.5) + 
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
        #axis.text.x = element_blank(),
        axis.title.y = element_text(size = 16),
        legend.position = "none") + 
  coord_cartesian(xlim = c(2.092555, 150), 
                  ylim = c(NA, max(marker$Stra8)+10)) + 
  theme(plot.margin = margin(0, 20, 0, 0))
Stra8_inset
Gm960 <- ggplot(marker, aes(x = pst_ord_sumslide, y = Gm960)) +
  rasterise(geom_point(aes(color = dataset), size = 0.8, alpha = 0.1), dpi = 600) +  # royal blue = #4169E1
  geom_line(data = marker_smooth, aes(x = pst_ord_sumslide, y = Gm960_smooth), colour = "black", linewidth = 0.5) + 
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
        #axis.text.x = element_blank(),
        axis.title.y = element_text(size = 16),
        legend.position = "none") + 
  coord_cartesian(xlim = c(2.092555, 823.8984), 
                  ylim = c(NA, max(marker$Gm960)+1)) + 
  theme(plot.margin = margin(0, 20, 0, 0))
Gm960
Gm960_inset <- ggplot(marker, aes(x = pst_ord_sumslide, y = Gm960)) +
  rasterise(geom_point(aes(color = dataset), size = 0.8, alpha = 0.5), dpi = 600) +  # royal blue = #4169E1
  geom_line(data = marker_smooth, aes(x = pst_ord_sumslide, y = Gm960_smooth), colour = "black", linewidth = 0.5) + 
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
        #axis.text.x = element_blank(),
        axis.title.y = element_text(size = 16),
        legend.position = "none") + 
  coord_cartesian(xlim = c(2.092555, 150), 
                  ylim = c(NA, max(marker$Gm960)+1)) + 
  theme(plot.margin = margin(0, 20, 0, 0))
Gm960_inset
Dazl <- ggplot(marker, aes(x = pst_ord_sumslide, y = Dazl)) +
  rasterise(geom_point(aes(color = dataset), size = 0.8, alpha = 0.1), dpi = 600) +  # royal blue = #4169E1
  geom_line(data = marker_smooth, aes(x = pst_ord_sumslide, y = Dazl_smooth), colour = "black", linewidth = 0.5) + 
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
        #axis.text.x = element_blank(),
        axis.title.y = element_text(size = 16),
        legend.position = "none") + 
  coord_cartesian(xlim = c(2.092555, 823.8984), 
                  ylim = c(NA, max(marker$Dazl)+10)) + 
  theme(plot.margin = margin(0, 20, 0, 0))
Dazl
Dazl_inset <- ggplot(marker, aes(x = pst_ord_sumslide, y = Dazl)) +
  rasterise(geom_point(aes(color = dataset), size = 0.8, alpha = 0.5), dpi = 600) +  # royal blue = #4169E1
  geom_line(data = marker_smooth, aes(x = pst_ord_sumslide, y = Dazl_smooth), colour = "black", linewidth = 0.5) + 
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
        #axis.text.x = element_blank(),
        axis.title.y = element_text(size = 16),
        legend.position = "none") + 
  coord_cartesian(xlim = c(2.092555, 150), 
                  ylim = c(NA, max(marker$Dazl)+10)) + 
  theme(plot.margin = margin(0, 20, 0, 0))
Dazl_inset
Id4 <- ggplot(marker, aes(x = pst_ord_sumslide, y = Id4)) +
  rasterise(geom_point(aes(color = dataset), size = 0.8, alpha = 0.1), dpi = 600) +  # royal blue = #4169E1
  geom_line(data = marker_smooth, aes(x = pst_ord_sumslide, y = Id4_smooth), colour = "black", linewidth = 0.5) + 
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
        #axis.text.x = element_blank(),
        axis.title.y = element_text(size = 16),
        legend.position = "none") + 
  coord_cartesian(xlim = c(2.092555, 823.8984), 
                  ylim = c(NA, max(marker$Id4)+10)) + 
  theme(plot.margin = margin(0, 20, 0, 0))
Id4
Id4_inset <- ggplot(marker, aes(x = pst_ord_sumslide, y = Id4)) +
  rasterise(geom_point(aes(color = dataset), size = 0.8, alpha = 0.5), dpi = 600) +  # royal blue = #4169E1
  geom_line(data = marker_smooth, aes(x = pst_ord_sumslide, y = Id4_smooth), colour = "black", linewidth = 0.5) + 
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
        #axis.text.x = element_blank(),
        axis.title.y = element_text(size = 16),
        legend.position = "none") + 
  coord_cartesian(xlim = c(2.092555, 150), 
                  ylim = c(NA, max(marker$Id4)+10)) + 
  theme(plot.margin = margin(0, 20, 0, 0))
Id4_inset

## Combine plots
combined.plot <- 
  auto_sum +
  x_sum +
  z.score +
  stackbar_no.leg +
  stackbar_no.leg_ko +
  Stra8 +
  Gm960 +
  Dazl +
  Id4 + 
  plot_layout(ncol = 1, heights = c(3, 3, 3, 1, 1, 1, 1, 1, 1))
pdf("combined.plot_spo11_win15_260929.pdf", width = 6, height = 12)
combined.plot
dev.off()
### Inset
combined.plot_inset <- 
  auto_sum_inset +
  x_sum_inset +
  z.score_inset +
  stackbar_no.leg_inset +
  stackbar_no.leg_ko_inset +
  Stra8_inset +
  Gm960_inset +
  Dazl_inset +
  Id4_inset + 
  plot_layout(ncol = 1, heights = c(3, 3, 3, 1, 1, 1, 1, 1, 1))
pdf("combined.plot_spo11_win15_inset_260929.pdf", width = 6, height = 12)
combined.plot_inset
dev.off()

# 쉬고 와서 combined plot 부분 콘솔 확인 후 플랏 다운받기

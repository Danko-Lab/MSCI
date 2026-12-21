setwd("/workdir/bl588/MSCI/hormad1")

library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(ggrepel)
library(patchwork)

# Read the first sheet

dat <- read_excel(
  "/local/workdir/bl588/MSCI/hormad1/Hormad1_IP_MassSpec_pgen.1009048.s004.xlsx",
  sheet = "original LC-MSMS data",
  skip = 3, # Skip the first 3 rows, which contain the original multi-row Excel headers rather than protein data
  col_names = FALSE
)

colnames(dat) <- c(
  "Accession",
  "Description",
  "AA",
  "MW_kDa",
  "pI",
  "IgG_Score",
  "IgG_PSM",
  "HORMAD1_Score",
  "HORMAD1_PSM",
  "REC8_Score",
  "REC8_PSM",
  "RAD21L_Score",
  "RAD21L_PSM"
)

# Convert IgG_PSM and HORMAD1_PSM to numeric
dat_copy <- dat

dat <- dat %>%
  mutate( # mutate() does both: creates a column if the name is new, modifies it if the name already exists.
    IgG_PSM = replace_na(as.numeric(IgG_PSM), 0), # as.numeric() ensures the PSM columns are treated as numbers, and replace_na(..., 0) treats blank entries as 0 PSMs detected.
    HORMAD1_PSM = replace_na(as.numeric(HORMAD1_PSM), 0)
  )
identical(dat_copy[,1:6], dat[,1:6]) # Returns TRUE

# Convert HORMAD1 identification score to numeric
dat <- dat %>%
  mutate(
    HORMAD1_Score = replace_na(as.numeric(HORMAD1_Score), 0)
  )

# Calculate HORMAD1 vs IgG PSM enrichment
dat <- dat %>%
  mutate(
    
    # Normalize PSM counts while adding 1 raw PSM as a pseudocount
    IgG_PSM_norm_pc =
      (IgG_PSM + 1) / sum(dat$IgG_PSM),
    
    HORMAD1_PSM_norm_pc =
      (HORMAD1_PSM + 1) / sum(dat$HORMAD1_PSM),
    
    # Positive values indicate enrichment in the HORMAD1 IP
    log2FC_PSM =
      log2(HORMAD1_PSM_norm_pc / IgG_PSM_norm_pc),
    
    # Log-transform the HORMAD1 protein identification score
    log10_HORMAD1_Score =
      log10(HORMAD1_Score + 1)
  )

# Add labels for transcription / RNA-processing proteins
dat <- dat %>%
  mutate(
    label = case_when( # case_when() assigns the corresponding short protein name when the answer is TRUE.
      
      # Transcription machinery
      str_detect( # str_detect() asks "Does the Description contain this text?".
        Description,
        regex("activated RNA polymerase II transcriptional coactivator p15",
              ignore_case = TRUE) # ignore_case = TRUE means capitalization doesn't matter
      ) ~ "SUB1", # ~ basically means "then assign".
      # IF Description contains "activated RNA polymerase II transcriptional coactivator p15", THEN assign "SUB1" to the new label column.
      
      str_detect(
        Description,
        regex("RNA polymerase II subunit RPB3",
              ignore_case = TRUE)
      ) ~ "RPB3",
      
      # str_detect(
      #   Description,
      #   regex("RNA polymerase II subunit RPB4",
      #         ignore_case = TRUE)
      # ) ~ "RPB4",
      
      str_detect(
        Description,
        regex("TFIID subunit 2|TATA-binding protein-associated factor 2",
              ignore_case = TRUE)
      ) ~ "TAF2",
      
      str_detect(
        Description,
        regex("TFIID subunit 5|TATA-binding protein-associated factor 5",
              ignore_case = TRUE)
      ) ~ "TAF5",
      
      str_detect(
        Description,
        regex("TFIID subunit 6|TATA-binding protein-associated factor 6",
              ignore_case = TRUE)
      ) ~ "TAF6",
      
      str_detect(
        Description,
        regex("TATA-box-binding protein",
              ignore_case = TRUE)
      ) ~ "TBP",
      
      str_detect(
        Description,
        regex("general transcription factor IIH subunit 4",
              ignore_case = TRUE)
      ) ~ "GTF2H4",
      
      # RNA processing
      str_detect(
        Description,
        regex("splicing factor 3B subunit 1",
              ignore_case = TRUE)
      ) ~ "SF3B1",
      
      str_detect(
        Description,
        regex("splicing factor 3B subunit 2",
              ignore_case = TRUE)
      ) ~ "SF3B2",
      
      str_detect(
        Description,
        regex("splicing factor 3B subunit 3",
              ignore_case = TRUE)
      ) ~ "SF3B3",
      
      str_detect(
        Description,
        regex("splicing factor 3B subunit 4",
              ignore_case = TRUE)
      ) ~ "SF3B4",
      
      str_detect(
        Description,
        regex("pre-mRNA-processing-splicing factor 8",
              ignore_case = TRUE)
      ) ~ "PRPF8",
      
      str_detect(
        Description,
        regex("nuclear cap-binding protein subunit 1",
              ignore_case = TRUE)
      ) ~ "NCBP1",
      
      str_detect(
        Description,
        regex("nuclear cap-binding protein subunit 2",
              ignore_case = TRUE)
      ) ~ "NCBP2",
      
      str_detect(
        Description,
        regex("U1 small nuclear ribonucleoprotein A",
              ignore_case = TRUE)
      ) ~ "SNRPA",
      
      str_detect(
        Description,
        regex("small nuclear ribonucleoprotein-associated protein B",
              ignore_case = TRUE)
      ) ~ "SNRPB",
      
      str_detect(
        Description,
        regex("cleavage and polyadenylation specificity factor subunit 5",
              ignore_case = TRUE)
      ) ~ "CPSF5",
      
      TRUE ~ NA_character_ # if none of the conditions above match, assign NA
    )
  )

# Classify selected proteins into transcription/PIC and RNA-processing groups
dat <- dat %>%
  mutate(
    category = case_when(
      label %in% c(
        "SUB1", "RPB3", #"RPB4",
        "TAF2", "TAF5", "TAF6",
        "TBP", "GTF2H4"
      ) ~ "PIC / transcription",
      
      label %in% c(
        "SF3B1", "SF3B2","SF3B3", "SF3B4","PRPF8",
        "NCBP1", "NCBP2", "SNRPA",
        "SNRPB", "CPSF5"
      ) ~ "RNA processing",
      
      TRUE ~ "Other"
    )
  )
identical(dat_copy[,1:6], dat[,1:6]) # Returns TRUE

pdf("/workdir/bl588/MSCI/hormad1/hormad1IP_massSpec_261015.pdf", width = 3, height = 3)
ggplot(
  dat,
  aes(
    x = log2FC_PSM,
    y = log10_HORMAD1_Score
  )
) +
  
  # ------------------------------------------------------------------
# Background proteins
# ------------------------------------------------------------------
geom_point(
  data = filter(dat, category == "Other"),
  color = "grey75",
  size = 1.2,
  alpha = 0.45
) +
  
  # ------------------------------------------------------------------
# Highlight transcription and RNA-processing proteins
# ------------------------------------------------------------------
geom_point(
  data = filter(dat, category != "Other"),
  aes(color = category),
  size = 2.6,
  alpha = 1
) +
  
  # ------------------------------------------------------------------
# Protein labels
# ------------------------------------------------------------------
geom_text_repel(
  data = filter(dat, category != "Other"),
  aes(
    label = label,
    color = category
  ),
  size = 3.2,
  fontface = "plain", # Use regular font instead of bold/italic
  box.padding = 0.35, # Extra space around each text label when ggrepel tries to prevent label-label overlap
  point.padding = 0.25, # Extra space around the data point itself, so labels are not placed too close to points
  min.segment.length = 0, # Always draw the connecting line between a label and its point, even if the line is very short
  #segment.color = "grey55",
  segment.size = 0.3, # Thickness of the connecting lines between labels and points
  max.overlaps = Inf, # Do not drop labels because of crowding; try to show every selected protein label
  show.legend = FALSE,
  seed = 1 # Fix the label-placement algorithm so the labels appear in the same positions each time you redraw the plot
) +
  
  # ------------------------------------------------------------------
# No enrichment between HORMAD1 and IgG IP
# ------------------------------------------------------------------
geom_vline(
  xintercept = 0,
  linetype = "dashed",
  linewidth = 0.45,
  color = "grey40"
) +
  
  # ------------------------------------------------------------------
# Colors
# ------------------------------------------------------------------
scale_color_manual(
  values = c(
    "PIC / transcription" = "#008C95",
    "RNA processing" = "#D55E00"
  )
) + 
  
  # ------------------------------------------------------------------
# Axis labels
# ------------------------------------------------------------------
labs(
  x = expression(log[2] * "(PSM fold change)"),
  y = expression(log[10] * "(Mascot score)"),
  color = NULL
) +
  
  # ------------------------------------------------------------------
# Clean publication-style theme
# ------------------------------------------------------------------
theme_classic(base_size = 10) +
  
  theme(
    # Axis titles
    axis.title.x = element_text(
      size = 11,
      margin = margin(t = 7)
    ),
    axis.title.y = element_text(
      size = 11,
      margin = margin(r = 7)
    ),
    
    # Axis tick labels
    axis.text = element_text(
      size = 10,
      color = "black"
    ),
    
    # Thin axis lines and ticks
    axis.line = element_line(
      linewidth = 0.5,
      color = "black"
    ),
    axis.ticks = element_line(
      linewidth = 0.5,
      color = "black"
    ),
    axis.ticks.length = unit(2, "mm"),
    
    # Compact legend
    legend.position = "none", # "none" OR "right)
    legend.justification = "left",
    legend.text = element_text(size = 9),
    legend.key.width = unit(4, "mm"),
    legend.key.height = unit(4, "mm"),
    
    # Plot margins
    plot.margin = margin(
      t = 5,
      r = 8,
      b = 5,
      l = 5
    )
  ) +
  
  # Give labels some room near the edges
  scale_x_continuous(
    expand = expansion(mult = c(0.05, 0.12))
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0.04, 0.10))
  )
dev.off()

# pdf("/workdir/bl588/MSCI/hormad1/hormad1IP_massSpec_legend_260930.pdf", width = 4, height = 3)
# ggplot(
#   dat,
#   aes(
#     x = log2FC_PSM,
#     y = log10_HORMAD1_Score
#   )
# ) +
#   
#   # ------------------------------------------------------------------
# # Background proteins
# # ------------------------------------------------------------------
# geom_point(
#   data = filter(dat, category == "Other"),
#   color = "grey75",
#   size = 1.2,
#   alpha = 0.45
# ) +
#   
#   # ------------------------------------------------------------------
# # Highlight transcription and RNA-processing proteins
# # ------------------------------------------------------------------
# geom_point(
#   data = filter(dat, category != "Other"),
#   aes(color = category),
#   size = 2.6,
#   alpha = 1
# ) +
#   
#   # ------------------------------------------------------------------
# # Protein labels
# # ------------------------------------------------------------------
# geom_text_repel(
#   data = filter(dat, category != "Other"),
#   aes(
#     label = label,
#     color = category
#   ),
#   size = 3.2,
#   fontface = "plain", # Use regular font instead of bold/italic
#   box.padding = 0.35, # Extra space around each text label when ggrepel tries to prevent label-label overlap
#   point.padding = 0.25, # Extra space around the data point itself, so labels are not placed too close to points
#   min.segment.length = 0, # Always draw the connecting line between a label and its point, even if the line is very short
#   #segment.color = "grey55",
#   segment.size = 0.3, # Thickness of the connecting lines between labels and points
#   max.overlaps = Inf, # Do not drop labels because of crowding; try to show every selected protein label
#   show.legend = FALSE,
#   seed = 1 # Fix the label-placement algorithm so the labels appear in the same positions each time you redraw the plot
# ) +
#   
#   # ------------------------------------------------------------------
# # No enrichment between HORMAD1 and IgG IP
# # ------------------------------------------------------------------
# geom_vline(
#   xintercept = 0,
#   linetype = "dashed",
#   linewidth = 0.45,
#   color = "grey40"
# ) +
#   
#   # ------------------------------------------------------------------
# # Colors
# # ------------------------------------------------------------------
# scale_color_manual(
#   values = c(
#     "PIC / transcription" = "#008C95",
#     "RNA processing" = "#D55E00"
#   )
# ) +
#   
#   # ------------------------------------------------------------------
# # Axis labels
# # ------------------------------------------------------------------
# labs(
#   x = expression(log[2] * "(FC)"),
#   y = expression(log[10] * "(MS)"),
#   color = NULL
# ) +
#   
#   # ------------------------------------------------------------------
# # Clean publication-style theme
# # ------------------------------------------------------------------
# theme_classic(base_size = 10) +
#   
#   theme(
#     # Axis titles
#     axis.title.x = element_text(
#       size = 11,
#       margin = margin(t = 7)
#     ),
#     axis.title.y = element_text(
#       size = 11,
#       margin = margin(r = 7)
#     ),
#     
#     # Axis tick labels
#     axis.text = element_text(
#       size = 10,
#       color = "black"
#     ),
#     
#     # Thin axis lines and ticks
#     axis.line = element_line(
#       linewidth = 0.5,
#       color = "black"
#     ),
#     axis.ticks = element_line(
#       linewidth = 0.5,
#       color = "black"
#     ),
#     axis.ticks.length = unit(2, "mm"),
#     
#     # Compact legend
#     legend.position = "right", # "none" OR "right)
#     legend.justification = "left",
#     legend.text = element_text(size = 9),
#     legend.key.width = unit(4, "mm"),
#     legend.key.height = unit(4, "mm"),
#     
#     # Plot margins
#     plot.margin = margin(
#       t = 5,
#       r = 8,
#       b = 5,
#       l = 5
#     )
#   ) +
#   
#   # Give labels some room near the edges
#   scale_x_continuous(
#     expand = expansion(mult = c(0.05, 0.12))
#   ) +
#   scale_y_continuous(
#     expand = expansion(mult = c(0.04, 0.10))
#   )
# dev.off()

# 밥 먹고 와서 플랏 다듬기 & X축 의미 파악 & Y 축 하한선 필요?

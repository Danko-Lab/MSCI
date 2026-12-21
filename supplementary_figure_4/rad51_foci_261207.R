setwd("/local/workdir/bl588/MSCI/figure/V2_rawCounts/fig_spo11_pseudotime/")

library(readxl)
library(ggplot2)
library(dplyr)

# Load the second sheet
dat <- read_excel(
  "/local/workdir/bl588/MSCI/figure/V2_rawCounts/fig_spo11_pseudotime/Saloni_Spo11 foci counts_261207.xlsx",
  sheet = 3
)

# Rename columns
colnames(dat) <- c("Genotype", "RAD51_foci")

# Set genotype order
dat$Genotype <- factor(
  dat$Genotype,
  levels = c("WT", "Het")
)

# Descriptive statistics using summarise()
dat %>%
  group_by(Genotype) %>%
  summarise(
    n = n(),
    mean = mean(RAD51_foci),
    median = median(RAD51_foci),
    sd = sd(RAD51_foci)
  )

# Welch's t-test: p-value = 0.02681
t.test(RAD51_foci ~ Genotype, data = dat)

# Draw box plot
pdf("box_rad51_foci_spo11WTvsHet_261207.pdf", width = 3.2, height = 4.3)

ggplot(
  dat,
  aes(
    x = Genotype,
    y = RAD51_foci,
    fill = Genotype
  )
) +
  geom_boxplot(
    width = 0.55,
    outlier.shape = NA,
    linewidth = 0.35,
    color = "black"
  ) +
  
  geom_jitter(
    width = 0.10,
    height = 0,
    size = 2,
    alpha = 0.8,
    color = "black"
  ) +
  
  scale_fill_manual(
    values = c(
      "WT" = "#999999",
      "Het" = "#DC143C"
    )
  ) +
  
  # Significance bar
  annotate(
    "segment",
    x = 1, xend = 2,
    y = 245, yend = 245,
    linewidth = 0.35
  ) +
  annotate(
    "segment",
    x = 1, xend = 1,
    y = 235, yend = 245,
    linewidth = 0.35
  ) +
  annotate(
    "segment",
    x = 2, xend = 2,
    y = 235, yend = 245,
    linewidth = 0.35
  ) +
  annotate(
    "text",
    x = 1.5,
    y = 258,
    label = "***",
    size = 7
  ) +
  
  scale_y_continuous(
    limits = c(0, NA),
    breaks = seq(0, 300, by = 50),
    expand = expansion(mult = c(0, 0.05))
  ) +
  
  coord_cartesian(
    ylim = c(0, 275),
    clip = "off"
  ) +
  
  labs(
    x = NULL,
    y = "RAD51 foci"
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
    axis.ticks.length = grid::unit(1.5, "mm"),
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

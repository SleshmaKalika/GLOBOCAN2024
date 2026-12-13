# Figure 2: Scheme C (independent-MIR) correlation for each site against its HDI-matched null interval.

library(ggplot2)
library(dplyr)

output_dir <- file.path("..", "..", "figures", "output")
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

sub <- read.csv(file.path("..", "..", "tables", "hdi_matched_subsampling.csv"),
                stringsAsFactors = FALSE)

americanize <- function(x) {
  x <- gsub("Oesophagus", "Esophagus", x)
  x <- gsub("Leukaemia", "Leukemia", x)
  x <- gsub("^NHL$", "Non-Hodgkin lymphoma", x)
  x <- gsub("Oth\\. specified", "Other specified", x)
  x
}

dat <- sub %>%
  mutate(
    site_name = americanize(site_name),
    sig = case_when(
      C_p_bh < 0.05 ~ "BH-adjusted p < 0.05",
      C_p_sub < 0.05 ~ "One-sided p < 0.05, not after BH",
      TRUE ~ "p ≥ 0.05"
    ),
    sig = factor(sig, levels = c("BH-adjusted p < 0.05", "One-sided p < 0.05, not after BH", "p ≥ 0.05")),
    site_label = sprintf("%s (%d)", site_name, C_n)
  )

site_order <- dat %>% arrange(C_rho) %>% pull(site_label)
dat$site_label <- factor(dat$site_label, levels = site_order)

p <- ggplot(dat, aes(y = site_label)) +
  geom_segment(aes(x = C_null_ci_lo, xend = C_null_ci_hi, yend = site_label),
               colour = "grey75", linewidth = 2.5, lineend = "round") +
  geom_point(aes(x = C_null_median), colour = "grey55", size = 2, shape = 3, stroke = 0.8) +
  geom_point(aes(x = C_rho, colour = sig, shape = sig), size = 3.5) +
  geom_vline(xintercept = 0, linetype = "dotted", colour = "grey40") +
  scale_colour_manual(
    values = c("BH-adjusted p < 0.05" = "#D7191C", "One-sided p < 0.05, not after BH" = "#FDAE61", "p ≥ 0.05" = "#2166AC"),
    name = NULL
  ) +
  scale_shape_manual(
    values = c("BH-adjusted p < 0.05" = 17, "One-sided p < 0.05, not after BH" = 18, "p ≥ 0.05" = 16),
    name = NULL
  ) +
  scale_x_continuous(breaks = seq(-1, 0.5, 0.25)) +
  labs(
    x = expression(paste("Spearman ", rho, " (MIR vs HDI)")),
    y = NULL
  ) +
  theme_minimal(base_size = 9) +
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 9),
    axis.text.y = element_text(size = 8),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(10, 15, 10, 10)
  )

ggsave(file.path(output_dir, "fig2_dotplot_null.pdf"),
       p, width = 7, height = 9, units = "in")
ggsave(file.path(output_dir, "fig2_dotplot_null.png"),
       p, width = 7, height = 9, units = "in", dpi = 300)
ggsave(file.path(output_dir, "fig2_dotplot_null.tiff"),
       p, width = 7, height = 9, units = "in", dpi = 600, compression = "lzw")


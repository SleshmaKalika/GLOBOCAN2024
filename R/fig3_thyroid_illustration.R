# Figure 3: MIR against HDI for thyroid (A) and breast (B), independent-MIR countries in blue. 

library(ggplot2)
library(dplyr)
library(ggrepel)
library(patchwork)

output_dir <- file.path("..", "..", "figures", "output")
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

merged <- read.csv(file.path("..", "..", "data", "processed", "merged_all_sites.csv"),
                   stringsAsFactors = FALSE)

INC_OBS <- c("1", "2a", "2b")
MORT_OBS <- c("1", "2a", "2b")

format_rho <- function(x) {
  val <- ifelse(abs(x) < 0.005, 0, x)
  s <- sprintf("%.2f", abs(val))
  if (val < 0) paste0("−", s) else s
}

load_site <- function(target_code, site_label) {
  merged %>%
    filter(sex == 0, cancer_code == target_code) %>%
    mutate(
      inc = as.character(incidence_method_code),
      mort = as.character(mortality_method_code),
      independent = inc %in% INC_OBS & mort %in% MORT_OBS,
      mir_type = ifelse(independent, "Independent MIR", "Derived MIR"),
      hdi = as.numeric(hdi_value),
      mir_val = as.numeric(mir),
      site = site_label
    ) %>%
    filter(!is.na(hdi), !is.na(mir_val),
           cases >= 100, asir > 0) %>%
    select(country_code, country_name, hdi, mir_val, mir_type, independent, site)
}

thyroid_data <- load_site(32, "Thyroid")
breast_data  <- load_site(20, "Breast")

# Should match 06_mir_hdi_schemes.py
thyroid_rho_all <- cor(thyroid_data$hdi, thyroid_data$mir_val, method = "spearman")
thyroid_rho_ind <- cor(thyroid_data$hdi[thyroid_data$independent],
                       thyroid_data$mir_val[thyroid_data$independent], method = "spearman")
breast_rho_all  <- cor(breast_data$hdi, breast_data$mir_val, method = "spearman")
breast_rho_ind  <- cor(breast_data$hdi[breast_data$independent],
                       breast_data$mir_val[breast_data$independent], method = "spearman")

stopifnot(
  nrow(thyroid_data) == 130, sum(thyroid_data$independent) == 33,
  nrow(breast_data)  == 173, sum(breast_data$independent)  == 41,
  abs(thyroid_rho_all - (-0.822)) < 0.002,
  abs(thyroid_rho_ind - (-0.004)) < 0.002,
  abs(breast_rho_all  - (-0.837)) < 0.002,
  abs(breast_rho_ind  - (-0.760)) < 0.002
)

cat(sprintf("Thyroid: n_all=%d, n_indep=%d, rho_all=%.3f, rho_indep=%.3f\n",
            nrow(thyroid_data), sum(thyroid_data$independent),
            thyroid_rho_all, thyroid_rho_ind))
cat(sprintf("Breast:  n_all=%d, n_indep=%d, rho_all=%.3f, rho_indep=%.3f\n",
            nrow(breast_data), sum(breast_data$independent),
            breast_rho_all, breast_rho_ind))

thyroid_breast <- bind_rows(thyroid_data, breast_data) %>%
  mutate(mir_type = factor(mir_type, levels = c("Independent MIR", "Derived MIR")))

make_panel <- function(site_data, site_label, use_log_y = FALSE, label_country = NULL) {
  indep <- site_data %>% filter(independent)
  derived <- site_data %>% filter(!independent)

  rho_all <- cor(site_data$hdi, site_data$mir_val, method = "spearman")
  rho_ind <- cor(indep$hdi, indep$mir_val, method = "spearman")

  subtitle <- sprintf(
    "%s\nAll countries: ρ = %s (n = %d)\nIndependent MIR: ρ = %s (n = %d)",
    site_label, format_rho(rho_all), nrow(site_data),
    format_rho(rho_ind), nrow(indep))

  p <- ggplot(site_data, aes(x = hdi, y = mir_val, colour = mir_type, shape = mir_type)) +
    geom_point(data = derived, alpha = 0.7, size = 1.6) +
    geom_point(data = indep, alpha = 0.9, size = 2.2) +
    geom_smooth(data = site_data, aes(group = 1), method = "loess", formula = y ~ x,
                se = FALSE, span = 0.75,
                colour = "grey40", linewidth = 0.6, linetype = "dashed") +
    scale_colour_manual(
      values = c("Independent MIR" = "#2166AC", "Derived MIR" = "grey55"),
      breaks = c("Independent MIR", "Derived MIR"), name = NULL) +
    scale_shape_manual(
      values = c("Independent MIR" = 16, "Derived MIR" = 1),
      breaks = c("Independent MIR", "Derived MIR"), name = NULL) +
    guides(colour = guide_legend(override.aes = list(alpha = 1, size = 2.5))) +
    scale_x_continuous(limits = c(0.3, 1.0)) +
    labs(x = "Human Development Index", y = if (use_log_y) "MIR (log scale)" else "MIR",
         subtitle = subtitle) +
    theme_minimal(base_size = 9) +
    theme(legend.position = "bottom", legend.text = element_text(size = 8),
          plot.subtitle = element_text(size = 8),
          panel.grid.minor = element_blank())

  if (use_log_y) {
    p <- p + scale_y_log10()
  }

  if (!is.null(label_country)) {
    label_data <- site_data %>% filter(country_code == label_country)
    if (nrow(label_data) > 0) {
      p <- p + geom_text_repel(
        data = label_data,
        aes(label = country_name), size = 2.5, colour = "#2166AC",
        nudge_x = 0.04, nudge_y = 0.01, segment.size = 0.3,
        show.legend = FALSE)
    }
  }

  p
}

p_thyroid <- make_panel(filter(thyroid_breast, site == "Thyroid"), "A. Thyroid",
                        use_log_y = TRUE)
p_breast  <- make_panel(filter(thyroid_breast, site == "Breast"),  "B. Breast")

combined <- p_thyroid + p_breast + plot_layout(ncol = 2, guides = "collect") &
  theme(legend.position = "bottom")

ggsave(file.path(output_dir, "fig3_thyroid_illustration.pdf"),
       combined, width = 7.2, height = 3.6, units = "in")
ggsave(file.path(output_dir, "fig3_thyroid_illustration.png"),
       combined, width = 7.2, height = 3.6, units = "in", dpi = 300)
ggsave(file.path(output_dir, "fig3_thyroid_illustration.tiff"),
       combined, width = 7.2, height = 3.6, units = "in", dpi = 600, compression = "lzw")


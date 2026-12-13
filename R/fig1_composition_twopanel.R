# Figure 1: share of global estimated new cases by incidence (A) and mortality (B) estimation method, for each cancer site.

library(ggplot2)
library(tidyr)
library(dplyr)
library(patchwork)

output_dir <- file.path("..", "..", "figures", "output")
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

americanize <- function(x) {
  x <- gsub("Oesophagus", "Esophagus", x)
  x <- gsub("Leukaemia", "Leukemia", x)
  x <- gsub("^NHL$", "Non-Hodgkin lymphoma", x)
  x <- gsub("Oth\\. specified", "Other specified", x)
  x
}

# Panel A: incidence
inc_dat <- read.csv(file.path("..", "..", "tables", "incidence_composition_by_site.csv"),
                    stringsAsFactors = FALSE)
inc_dat$site_name <- americanize(inc_dat$site_name)

method_cols <- c("cases_method_1", "cases_method_2a", "cases_method_2b",
                 "cases_method_3a", "cases_method_3b", "cases_method_3c",
                 "cases_method_4", "cases_method_5")
for (col in method_cols) {
  prop_col <- gsub("cases_method_", "prop_", col)
  inc_dat[[prop_col]] <- inc_dat[[col]] / inc_dat$total_global_cases
}

inc_long <- inc_dat %>%
  select(site_name, observed_frac, starts_with("prop_")) %>%
  pivot_longer(cols = starts_with("prop_"), names_to = "method", values_to = "proportion") %>%
  mutate(
    method = gsub("prop_", "", method),
    method = factor(method,
                    levels = c("1", "2a", "2b", "3a", "3b", "3c", "4", "5"),
                    labels = c("1 (National registry)", "2a (Recent registry)", "2b (Subnational)",
                               "3a (Country M:I)", "3b (HDI-scaled M:I)", "3c (Modeled M:I)",
                               "4 (Regional avg)", "5 (Neighboring)")),
    site_name = reorder(site_name, observed_frac)
  )

inc_colors <- c(
  "1 (National registry)"  = "#08519C", "2a (Recent registry)"  = "#3182BD",
  "2b (Subnational)"       = "#6BAED6", "3a (Country M:I)"      = "#FD8D3C",
  "3b (HDI-scaled M:I)"    = "#E6550D", "3c (Modeled M:I)"      = "#756BB1",
  "4 (Regional avg)"       = "#D62728", "5 (Neighboring)"       = "#7F7F7F"
)

pa <- ggplot(inc_long, aes(x = proportion, y = site_name, fill = method)) +
  geom_bar(stat = "identity", width = 0.75) +
  scale_fill_manual(values = inc_colors, name = NULL) +
  scale_x_continuous(labels = scales::percent_format(), expand = c(0, 0), limits = c(0, 1.005)) +
  labs(x = "Share of global estimated new cases", y = NULL, subtitle = "A. Incidence") +
  theme_minimal(base_size = 8) +
  theme(legend.position = "bottom", legend.text = element_text(size = 6.5),
        legend.key.size = unit(0.3, "cm"), axis.text.y = element_text(size = 7),
        panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        plot.subtitle = element_text(face = "bold", size = 9),
        plot.margin = margin(5, 10, 5, 5)) +
  guides(fill = guide_legend(ncol = 4, byrow = TRUE))

# Panel B: mortality
mort_raw <- read.csv(file.path("..", "..", "data", "processed", "merged_all_sites.csv"),
                     stringsAsFactors = FALSE) %>%
  filter(sex == 0, !cancer_code %in% c(39, 40))
mort_raw$short_label <- americanize(mort_raw$short_label)

mort_sm <- mort_raw %>%
  group_by(short_label, mortality_method_code) %>%
  summarise(cases = sum(cases, na.rm = TRUE), .groups = "drop") %>%
  filter(mortality_method_code %in% c("1", "2a", "2b", "3a", "3b", "3c", "4"))

mort_totals <- mort_sm %>%
  group_by(short_label) %>%
  summarise(site_total = sum(cases), .groups = "drop")

mort_of <- mort_sm %>%
  group_by(short_label) %>%
  summarise(mort_obs = sum(cases[mortality_method_code %in% c("1", "2a", "2b")]) / sum(cases),
            .groups = "drop")

mort_sm <- mort_sm %>%
  left_join(mort_totals, by = "short_label") %>%
  mutate(proportion = cases / site_total) %>%
  left_join(mort_of, by = "short_label") %>%
  mutate(
    method = factor(mortality_method_code,
                    levels = c("1", "2a", "2b", "3a", "3b", "3c", "4"),
                    labels = c("1 (National vital reg)", "2a (Recent vital reg)",
                               "2b (Cancer registry)", "3a (Country I:M)",
                               "3b (HDI-scaled I:M)", "3c (Modeled survival)",
                               "4 (Regional avg)")),
    short_label = reorder(short_label, mort_obs)
  )

mort_colors <- c(
  "1 (National vital reg)"     = "#08519C", "2a (Recent vital reg)"    = "#3182BD",
  "2b (Cancer registry)"       = "#6BAED6", "3a (Country I:M)"         = "#FD8D3C",
  "3b (HDI-scaled I:M)"        = "#E6550D", "3c (Modeled survival)"    = "#756BB1",
  "4 (Regional avg)"           = "#D62728"
)

pb <- ggplot(mort_sm, aes(x = proportion, y = short_label, fill = method)) +
  geom_bar(stat = "identity", width = 0.75) +
  scale_fill_manual(values = mort_colors, name = NULL) +
  scale_x_continuous(labels = scales::percent_format(), expand = c(0, 0), limits = c(0, 1.005)) +
  labs(x = "Share of global estimated new cases", y = NULL, subtitle = "B. Mortality") +
  theme_minimal(base_size = 8) +
  theme(legend.position = "bottom", legend.text = element_text(size = 6.5),
        legend.key.size = unit(0.3, "cm"), axis.text.y = element_text(size = 7),
        panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        plot.subtitle = element_text(face = "bold", size = 9),
        plot.margin = margin(5, 10, 5, 5)) +
  guides(fill = guide_legend(ncol = 4, byrow = TRUE))

combined <- pa + pb + plot_layout(ncol = 1)

ggsave(file.path(output_dir, "fig1_composition_twopanel.pdf"),
       combined, width = 7.2, height = 9.5, units = "in")
ggsave(file.path(output_dir, "fig1_composition_twopanel.png"),
       combined, width = 7.2, height = 9.5, units = "in", dpi = 300)
ggsave(file.path(output_dir, "fig1_composition_twopanel.tiff"),
       combined, width = 7.2, height = 9.5, units = "in", dpi = 600, compression = "lzw")


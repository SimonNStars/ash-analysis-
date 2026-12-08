# Mt. Hood Ash Dispersal -- Sensitivity Analysis (R companion)
#
# Reads the OAT sensitivity CSVs written by tephra2_sensitivity.ipynb
# (oat_plume_height.csv, oat_eruption_mass.csv, oat_diffusion_coef.csv --
# columns: <parameter>, max_mass_kg_m2) and reproduces the same plots/summary
# in R, for comparison against the notebook's PNGs. Each OAT test tracks the
# maximum ash thickness anywhere in a regional grid around the vent (not a
# per-POI value) -- "how much does the peak deposit change when I change this
# parameter?", independent of any single community's location.
# Does not run Tephra2 itself -- purely a downstream visualization/stats
# pass over data the Python notebook already generated.
#
# Run from the same working directory as the notebook's CSV output, e.g.:
#   Rscript sensitivity_analysis.R

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)

param_labels <- c(
  plume_height   = "Plume height (m asl)",
  eruption_mass  = "Eruption mass (kg)",
  diffusion_coef = "Diffusion coefficient (m^2/s)"
)

# Baseline (mid-range) values -- must match tephra2_sensitivity.ipynb's Section 1 exactly, since
# these are only used here to label what was held constant on each OAT plot, not to compute anything.
baselines <- c(
  plume_height   = 12500,
  eruption_mass  = 5e10,
  diffusion_coef = 5e4
)

# Hazard thresholds (kg/m^2) -- Wilson et al. (2014), Jenkins et al. (2015). Drawn as reference
# lines on the OAT and tornado plots, matching tephra2_sensitivity.ipynb.
hazard_thresholds <- c(1, 10, 100, 1000)

# Matches Python's f"{x:.3g}" formatting exactly (3 significant figures, scientific notation for
# the same magnitudes Python would switch at) -- keeps the on-figure text box numbers consistent
# between the Python and R versions of each plot.
fmt_g3 <- function(x) formatC(x, format = "g", digits = 3, width = 1)

# ---------------------------------------------------------------------------
# Load the three OAT sweeps
# ---------------------------------------------------------------------------
oat_files <- c(
  plume_height   = "oat_plume_height.csv",
  eruption_mass  = "oat_eruption_mass.csv",
  diffusion_coef = "oat_diffusion_coef.csv"
)

oat_data <- lapply(oat_files, read_csv, show_col_types = FALSE)

# ---------------------------------------------------------------------------
# Per-parameter plot: single line (peak grid ash thickness vs. swept parameter),
# log-scale y, matching the notebook's plot_oat() -- x-axis log-scaled too if the
# parameter's own values span more than one order of magnitude, since that's how
# they'd have been swept. A text box shows the two held-constant parameter values
# and the resulting output range, readable straight off the figure.
# ---------------------------------------------------------------------------
plot_oat <- function(param_name) {
  df <- oat_data[[param_name]]

  x_range_ratio <- max(df[[param_name]]) / min(df[[param_name]])
  use_log_x <- x_range_ratio > 10

  held <- baselines[setdiff(names(baselines), param_name)]
  held_lines <- paste0("  ", param_labels[names(held)], " = ", fmt_g3(held), collapse = "\n")
  valid <- df$max_mass_kg_m2[is.finite(df$max_mass_kg_m2) & df$max_mass_kg_m2 > 0]
  output_line <- if (length(valid) > 0) {
    paste0("Max ash thickness: ", fmt_g3(min(valid)), "-", fmt_g3(max(valid)), " kg/m^2")
  } else {
    "Max ash thickness: no valid runs"
  }
  box_text <- paste0("Held constant:\n", held_lines, "\n\n", output_line)

  p <- ggplot(df, aes(x = .data[[param_name]], y = max_mass_kg_m2)) +
    geom_hline(yintercept = hazard_thresholds, color = "gray50", linetype = "dotted", linewidth = 0.4) +
    annotate("text", x = max(df[[param_name]]), y = hazard_thresholds,
             label = paste0(hazard_thresholds, " kg/m^2"), hjust = 1, vjust = -0.3,
             size = 2.5, color = "gray40") +
    geom_line(linewidth = 0.6, color = "#d95f02") +
    geom_point(size = 1.6, color = "#d95f02") +
    annotate("label", x = -Inf, y = Inf, label = box_text, hjust = -0.02, vjust = 1.05,
             size = 3, fontface = "plain", family = "mono", label.size = 0.3,
             fill = "white", alpha = 0.9) +
    scale_y_log10() +
    labs(
      x = param_labels[[param_name]],
      y = "Max ash thickness across grid (kg/m^2)",
      title = paste0("OAT sensitivity: ", param_labels[[param_name]]),
      subtitle = "Peak deposit anywhere in the modeled region"
    ) +
    theme_minimal()

  if (use_log_x) p <- p + scale_x_log10()

  ggsave(paste0("R_oat_", param_name, ".png"), p, width = 8, height = 5, dpi = 150)
  p
}

oat_plots <- lapply(names(oat_data), plot_oat)

# ---------------------------------------------------------------------------
# Summary: range (kg/m^2) and max/min ratio of the peak grid ash thickness for
# each parameter's sweep, plus an overall sensitivity rank -- which parameter
# moves the worst-case deposit the most, independent of any single POI.
# ---------------------------------------------------------------------------
summarize_oat <- function(param_name) {
  df <- oat_data[[param_name]]
  values <- df$max_mass_kg_m2[is.finite(df$max_mass_kg_m2) & df$max_mass_kg_m2 > 0]
  min_v <- if (length(values) >= 2) min(values) else NA_real_
  max_v <- if (length(values) >= 2) max(values) else NA_real_
  tibble(
    parameter = param_labels[[param_name]],
    lowest_peak_kg_m2 = min_v,
    highest_peak_kg_m2 = max_v,
    range_kg_m2 = max_v - min_v,
    max_min_ratio = ifelse(!is.na(min_v) && min_v > 0, max_v / min_v, NA_real_)
  )
}

sensitivity_summary <- bind_rows(lapply(names(oat_data), summarize_oat)) %>%
  mutate(rank = rank(-max_min_ratio, ties.method = "min")) %>%
  arrange(rank)

write_csv(sensitivity_summary, "R_sensitivity_summary.csv")
print(sensitivity_summary)

# ---------------------------------------------------------------------------
# Tornado diagram: one bar per parameter, spanning its peak-grid-ash-thickness
# min-max range, sorted by range (widest = most sensitive).
# ---------------------------------------------------------------------------
tornado_data <- sensitivity_summary %>%
  arrange(highest_peak_kg_m2 / pmax(lowest_peak_kg_m2, 1e-12))

tornado_data$parameter <- factor(tornado_data$parameter, levels = tornado_data$parameter)

p_tornado <- ggplot(tornado_data, aes(y = parameter)) +
  geom_vline(xintercept = hazard_thresholds, color = "gray50", linetype = "dotted", linewidth = 0.4) +
  geom_segment(aes(x = lowest_peak_kg_m2, xend = highest_peak_kg_m2, yend = parameter),
               linewidth = 10, color = "#d95f02", alpha = 0.75, lineend = "butt") +
  scale_x_log10() +
  labs(
    x = "Max grid ash thickness range across swept parameter (kg/m^2)",
    y = NULL,
    title = "Tornado diagram: which parameter moves peak ash thickness the most?"
  ) +
  theme_minimal()

ggsave("R_sensitivity_tornado.png", p_tornado, width = 8, height = 4, dpi = 150)

cat("\nWrote: R_oat_plume_height.png, R_oat_eruption_mass.png, R_oat_diffusion_coef.png,\n")
cat("       R_sensitivity_tornado.png, R_sensitivity_summary.csv\n")

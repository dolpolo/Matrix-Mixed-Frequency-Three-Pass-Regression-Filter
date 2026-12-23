# Mandatory AN diagnostic output (not necessarily a paper figure).
# Four distinct plots: row/column histogram and normal Q-Q, each PNG+PDF.
scenario <- "results/monte_carlo/an_pass1/T200_p1100_p2100"
plots <- c("histogram_standardized_error", "qqplot_standardized_error")
axes <- c("row_loadings", "column_loadings")
expected <- unlist(lapply(axes, function(a) unlist(lapply(plots, function(p)
  file.path(scenario, a, paste0(p, c(".png", ".pdf")))))))
if (!all(file.exists(expected))) {
  message("AN figures missing; running the original Pass 1 Monte Carlo experiment.")
  source("scripts/02_monte_carlo/03_an_pass1.R", local=new.env(parent=globalenv()))
}
if (!all(file.exists(expected)))
  stop("AN diagnostics missing after simulation: ", paste(expected[!file.exists(expected)],collapse=", "))
for (ax in axes) {
  dst_dir <- file.path("results/diagnostics/asymptotic_normality", ax)
  dir.create(dst_dir, recursive=TRUE, showWarnings=FALSE)
  for (p in plots) for (ext in c("png", "pdf")) {
    src <- file.path(scenario, ax, paste0(p,".",ext))
    dst <- file.path(dst_dir, basename(src))
    if (!file.copy(src,dst,overwrite=TRUE)) stop("Cannot publish AN diagnostics: ", src)
  }
}
message("Mandatory AN histograms and QQ plots validated (row and column).")


# ==============================================================================
# Pass 2 and Pass 3: targeted factor and U-MIDAS coefficients
# ==============================================================================

scenario_name <- "T200_p1100_p2100"

# The five objects whose marginal asymptotic distributions are examined.
folders <- c(
  targeted_factor = file.path("results", "monte_carlo", "an_pass2",
                              scenario_name, "targeted_factor"),
  intercept = file.path("results", "monte_carlo", "an_pass3",
                        scenario_name, "intercept"),
  beta1 = file.path("results", "monte_carlo", "an_pass3",
                    scenario_name, "beta1"),
  beta2 = file.path("results", "monte_carlo", "an_pass3",
                    scenario_name, "beta2"),
  beta3 = file.path("results", "monte_carlo", "an_pass3",
                    scenario_name, "beta3")
)

expected <- unlist(lapply(folders, function(folder) {
  unlist(lapply(plots, function(plot_name) {
    file.path(folder, paste0(plot_name, c(".png", ".pdf")))
  }))
}), use.names = FALSE)

# Diagnostics require the full 2,000-replication exercise.
# The separate pilot results must not be used as publication outputs.
run_full_an_pass23 <- function() {
  
  old_B <- Sys.getenv("MF_TPRF_AN_REPS", unset = NA_character_)
  
  on.exit({
    if (is.na(old_B)) {
      Sys.unsetenv("MF_TPRF_AN_REPS")
    } else {
      Sys.setenv(MF_TPRF_AN_REPS = old_B)
    }
  }, add = TRUE)
  
  Sys.setenv(MF_TPRF_AN_REPS = "2000")
  
  source("scripts/02_monte_carlo/04_an_pass2_pass3.R",
         local = new.env(parent = globalenv()))
}

if (!all(file.exists(expected))) {
  message("AN Pass 2 or Pass 3 figures missing; running the full experiment.")
  run_full_an_pass23()
}

if (!all(file.exists(expected))) {
  stop("AN diagnostics missing after simulation: ",
       paste(expected[!file.exists(expected)], collapse = ", "))
}

for (parameter in names(folders)) {
  
  dst_dir <- file.path("results", "diagnostics", "asymptotic_normality",
                       parameter)
  dir.create(dst_dir, recursive = TRUE, showWarnings = FALSE)
  
  for (plot_name in plots) {
    for (ext in c("png", "pdf")) {
      
      src <- file.path(folders[[parameter]], paste0(plot_name, ".", ext))
      dst <- file.path(dst_dir, basename(src))
      
      if (!file.copy(src, dst, overwrite = TRUE)) {
        stop("Cannot publish AN diagnostics: ", src)
      }
    }
  }
}

message("Mandatory AN histograms and QQ plots validated (Pass 1, 2 and 3).")


# ==============================================================================
# Combined figures: asymptotic normality in all three passes
# ==============================================================================

library(ggplot2)

# Read the standardized Monte Carlo draws already saved by the simulation
# scripts. No estimation or new simulation is performed in this section.
#
# Layout:
# Row loading     Column loading     Targeted factor
# Beta (M1)       Beta (M2)           Beta (M3)
#
# The individual figures, including the intercept, are retained.

path_an <- file.path("results", "monte_carlo")
path_combined <- file.path("results", "diagnostics",
                           "asymptotic_normality", "combined")

dir.create(path_combined, recursive = TRUE, showWarnings = FALSE)

rds_files <- c(
  row = file.path(path_an, "an_pass1", scenario_name, "row_loadings",
                  "MC_asymptotic_normality.rds"),
  column = file.path(path_an, "an_pass1", scenario_name, "column_loadings",
                     "MC_asymptotic_normality.rds"),
  factor = file.path(path_an, "an_pass2", scenario_name, "monte_carlo.rds"),
  midas = file.path(path_an, "an_pass3", scenario_name, "monte_carlo.rds")
)

if (!all(file.exists(rds_files))) {
  stop("Cannot construct the combined figures: saved Monte Carlo draws missing: ",
       paste(rds_files[!file.exists(rds_files)], collapse = ", "),
       ". The individual figures remain available.")
}

results_R <- readRDS(rds_files[["row"]])
results_C <- readRDS(rds_files[["column"]])
results_F <- readRDS(rds_files[["factor"]])
results_theta <- readRDS(rds_files[["midas"]])

Z_R <- results_R$Z_mc[, results_R$parameters$a_fixed]
Z_C <- results_C$Z_mc[, results_C$parameters$b_fixed]
Z_F <- results_F$Z

Z_beta1 <- results_theta$Z[, "beta1"]
Z_beta2 <- results_theta$Z[, "beta2"]
Z_beta3 <- results_theta$Z[, "beta3"]

# Facet labels use the same coefficient notation as in the paper.
panel_names <- c(
  "'Row loading:'~hat(bold(R))[i%.%phantom(1)]^{(1)}",
  "'Column loading:'~hat(bold(C))[j%.%phantom(1)]^{(1)}",
  "'Targeted factor:'~hat(bold(F))[t]^{plain(TPRF)}",
  "'U-MIDAS coefficient:'~hat(beta)[i]^{(1)}",
  "'U-MIDAS coefficient:'~hat(beta)[i]^{(2)}",
  "'U-MIDAS coefficient:'~hat(beta)[i]^{(3)}"
)

draws <- list(Z_R, Z_C, Z_F, Z_beta1, Z_beta2, Z_beta3)

# Publication figures must be based on the 2,000-replication runs.
stopifnot(
  all(lengths(draws) == 2000L),
  all(vapply(draws, function(z) all(is.finite(z)), logical(1)))
)

plot_data <- do.call(rbind, lapply(seq_along(draws), function(j) {
  data.frame(parameter = panel_names[j], Z = as.numeric(draws[[j]]))
}))

plot_data$parameter <- factor(plot_data$parameter, levels = panel_names)

# Common symmetric axis limits, covering all the simulated observations.
# Use the same limits and histogram bins in every panel.
axis_limit <- max(4, ceiling(2 * max(abs(plot_data$Z))) / 2)
axis_breaks <- pretty(c(-axis_limit, axis_limit), n = 5)
hist_breaks <- seq(-axis_limit, axis_limit, length.out = 61L)

theme_combined <- theme_minimal(base_size = 12) +
  theme(
    # Light grey boxes identify the six estimands without a figure title.
    strip.background = element_rect(fill = "#E8E8E8",
                                    colour = "#B8B8B8",
                                    linewidth = 0.3),
    strip.text = element_text(size = 12, face = "bold",
                              margin = margin(t = 2, r = 3, b = 2, l = 3)),
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 10),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "grey90", linewidth = 0.35),
    panel.spacing.x = grid::unit(0.45, "lines"),
    panel.spacing.y = grid::unit(0.45, "lines"),
    plot.margin = margin(3, 3, 3, 3)
  )

# ------------------------------------------------------------------------------
# 1. Histograms with the standard normal density
# ------------------------------------------------------------------------------

p_hist_all <- ggplot(plot_data, aes(x = Z)) +
  geom_histogram(
    aes(y = after_stat(density)),
    breaks = hist_breaks,
    fill = "#B8C4CE",
    colour = "white",
    linewidth = 0.25
  ) +
  stat_function(fun = dnorm, colour = "#17365D", linewidth = 0.9) +
  geom_vline(xintercept = 0, colour = "grey45", linewidth = 0.4) +
  geom_vline(xintercept = qnorm(c(0.025, 0.975)),
             colour = "#A63D40", linetype = "dashed", linewidth = 0.55) +
  facet_wrap(~ parameter, nrow = 2, ncol = 3, labeller = label_parsed) +
  scale_x_continuous(breaks = axis_breaks) +
  coord_cartesian(xlim = c(-axis_limit, axis_limit)) +
  labs(x = "Standardized estimation error", y = "Density") +
  theme_combined

# ------------------------------------------------------------------------------
# 2. Q-Q plots with a fixed N(0,1) reference line
# ------------------------------------------------------------------------------

p_qq_all <- ggplot(plot_data, aes(sample = Z)) +
  stat_qq(colour = "#394B59", size = 0.85, alpha = 0.65) +
  geom_abline(intercept = 0, slope = 1,
              colour = "#A63D40", linewidth = 0.75) +
  facet_wrap(~ parameter, nrow = 2, ncol = 3, labeller = label_parsed) +
  scale_x_continuous(breaks = axis_breaks) +
  scale_y_continuous(breaks = axis_breaks) +
  coord_cartesian(xlim = c(-axis_limit, axis_limit),
                  ylim = c(-axis_limit, axis_limit)) +
  labs(x = "Theoretical normal quantiles", y = "Monte Carlo quantiles") +
  theme_combined

# ------------------------------------------------------------------------------
# 3. Save both combined figures
# ------------------------------------------------------------------------------

for (ext in c("pdf", "png")) {
  
  ggsave(file.path(path_combined, paste0("histogram_all_passes.", ext)),
         plot = p_hist_all, width = 10.5, height = 5.3,
         dpi = 320, bg = "white")
  
  ggsave(file.path(path_combined, paste0("qqplot_all_passes.", ext)),
         plot = p_qq_all, width = 10.5, height = 5.3,
         dpi = 320, bg = "white")
}

message("Combined AN histograms and Q-Q plots saved in: ", path_combined)

# visualization.R
# Publication-quality figures for FWAS retrospective application.
# Requires: ggplot2, patchwork, scales

library(ggplot2)
library(patchwork)

theme_fwas <- function() {
  theme_bw(base_size = 11) +
    theme(
      plot.title    = element_text(face = "bold", size = 12),
      plot.subtitle = element_text(color = "grey40"),
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "grey95"),
      legend.position  = "bottom"
    )
}

BLUE   <- "#1f77b4"; RED    <- "#d62728"; GREEN  <- "#2ca02c"
ORANGE <- "#ff7f0e"; GREY   <- "#7f7f7f"; PURPLE <- "#9467bd"

# ---------------------------------------------------------------------------
# Figure 1: Threshold comparison — conventional vs FWAS
# ---------------------------------------------------------------------------

make_fig1 <- function(fwas_results_list, z_obs, p_obs) {
  alpha_obs  <- p_obs / 2  # one-sided for comparison
  z_obs_val  <- z_obs

  df <- data.frame(
    Method = c("Conventional\n(alpha = 0.05)",
               "FWAS Base Case\n(pi=0.30, F=0.71)",
               "FWAS Skeptical\n(pi=0.10, F=0.54)",
               "FWAS Optimistic\n(pi=0.45, F=0.88)",
               "Lan-DeMets\nAdjusted (0.04)"),
    alpha  = c(0.05,
               fwas_results_list$base$alpha_star,
               fwas_results_list$skeptical$alpha_star,
               fwas_results_list$optimistic$alpha_star,
               0.04),
    Type   = c("Conventional", "FWAS", "FWAS", "FWAS", "Sequential"),
    stringsAsFactors = FALSE
  )
  df$Method <- factor(df$Method, levels = df$Method)
  df$Reject <- df$alpha >= p_obs

  ggplot(df, aes(x = Method, y = alpha, fill = Type)) +
    geom_col(width = 0.6, color = "white") +
    geom_hline(yintercept = p_obs, linetype = "dashed", color = RED, linewidth = 0.8) +
    annotate("text", x = 0.6, y = p_obs + 0.002,
             label = sprintf("Observed p = %.4f", p_obs),
             color = RED, hjust = 0, size = 3.3) +
    scale_fill_manual(values = c(BLUE, ORANGE, GREY),
                      name = "Method type") +
    scale_y_continuous(labels = scales::percent_format(accuracy = 0.1),
                       limits = c(0, 0.20)) +
    labs(
      title = "Figure 1. Significance Threshold Comparison",
      subtitle = "Van den Berghe 2001: Intensive Insulin Therapy in Surgical ICU",
      x = NULL, y = "Alpha threshold",
      caption = paste0("FWAS: Fidelity-Weighted Adaptive Stringency (Murtaza 2026).\n",
                       "Red dashed line: observed p-value. Bar above dashed line = reject null.")
    ) +
    theme_fwas() +
    geom_text(aes(label = sprintf("alpha = %.3f", alpha)), vjust = -0.5, size = 3)
}

# ---------------------------------------------------------------------------
# Figure 2: Prior plausibility sensitivity
# ---------------------------------------------------------------------------

make_fig2 <- function(pi_sweep, p_obs) {
  ggplot(pi_sweep, aes(x = value, y = alpha_star)) +
    geom_line(color = BLUE, linewidth = 1) +
    geom_point(aes(color = reject), size = 3) +
    geom_hline(yintercept = p_obs, linetype = "dashed", color = RED, linewidth = 0.8) +
    geom_hline(yintercept = 0.05, linetype = "dotted", color = GREY, linewidth = 0.8) +
    annotate("text", x = 0.47, y = p_obs + 0.003,
             label = "Observed p", color = RED, size = 3.2) +
    annotate("text", x = 0.47, y = 0.05 + 0.003,
             label = "alpha = 0.05", color = GREY, size = 3.2) +
    scale_color_manual(values = c("FALSE" = RED, "TRUE" = GREEN),
                       labels = c("FWAS: retain H0", "FWAS: reject H0"),
                       name = NULL) +
    scale_x_continuous(breaks = seq(0.05, 0.50, by = 0.05),
                       labels = sprintf("%.2f", seq(0.05, 0.50, by = 0.05))) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 0.1)) +
    labs(
      title = "Figure 2. FWAS Threshold vs. Prior Plausibility",
      subtitle = "Base fidelity F = 0.71, mu_g = 0.40, tau_g = 0.25",
      x = "Prior plausibility (pi)", y = "FWAS alpha* threshold",
      caption = "Dashed red = observed p-value. Dotted grey = conventional alpha = 0.05."
    ) +
    theme_fwas()
}

# ---------------------------------------------------------------------------
# Figure 3: Two-way sensitivity heatmap (pi × F)
# ---------------------------------------------------------------------------

make_fig3 <- function(twoway_grid) {
  ggplot(twoway_grid, aes(x = F, y = pi, fill = alpha_star)) +
    geom_tile() +
    geom_contour(aes(z = as.numeric(reject)), breaks = 0.5,
                 color = "white", linewidth = 1) +
    scale_fill_gradient2(
      low = BLUE, mid = "white", high = RED,
      midpoint = 0.01,
      labels = scales::percent_format(accuracy = 0.1),
      name = "FWAS alpha*"
    ) +
    scale_x_continuous(breaks = seq(0.4, 0.95, by = 0.1)) +
    scale_y_continuous(breaks = seq(0.05, 0.50, by = 0.05)) +
    labs(
      title = "Figure 3. Two-Way Sensitivity: Prior Plausibility × Fidelity",
      subtitle = "White contour: boundary where FWAS decision changes (observed p = 0.006)",
      x = "Fidelity (F = F_DAG * F_CR)", y = "Prior plausibility (pi)",
      caption = "Above/left of contour: FWAS reject null. Below/right: FWAS retain null.\nBase case shown as blue region (pi=0.30, F=0.71)."
    ) +
    annotate("point", x = 0.7125, y = 0.30, size = 4, color = "black", shape = 18) +
    annotate("text",  x = 0.7125, y = 0.33, label = "Base\ncase", size = 3, color = "black") +
    theme_fwas()
}

# ---------------------------------------------------------------------------
# Figure 4: Monte Carlo distribution of alpha*
# ---------------------------------------------------------------------------

make_fig4 <- function(mc_results, p_obs) {
  pct_reject <- mean(mc_results$reject)
  med_alpha  <- median(mc_results$alpha_star)

  ggplot(mc_results, aes(x = alpha_star)) +
    geom_histogram(aes(fill = reject), bins = 60, color = "white", linewidth = 0.2) +
    geom_vline(xintercept = p_obs, linetype = "dashed", color = RED, linewidth = 1) +
    geom_vline(xintercept = 0.05,  linetype = "dotted", color = GREY, linewidth = 0.8) +
    geom_vline(xintercept = med_alpha, color = BLUE, linewidth = 1) +
    scale_fill_manual(values = c("FALSE" = RED, "TRUE" = GREEN),
                      labels = c("Retain H0", "Reject H0"),
                      name = "FWAS decision") +
    scale_x_continuous(labels = scales::percent_format(accuracy = 0.1),
                       limits = c(0, 0.25)) +
    labs(
      title = "Figure 4. Monte Carlo Distribution of FWAS Alpha* (n = 5,000 simulations)",
      subtitle = sprintf("%.1f%% of parameter draws lead to rejection of null hypothesis",
                         pct_reject * 100),
      x = "FWAS alpha* threshold", y = "Count",
      caption = paste0("Blue vertical: median alpha* = ", sprintf("%.3f", med_alpha),
                       ". Red dashed: observed p. Grey dotted: conventional alpha=0.05.\n",
                       "Parameter distributions: pi~Beta(3,7), F_DAG~Beta(7.5,2.5), etc.")
    ) +
    theme_fwas()
}

# ---------------------------------------------------------------------------
# Figure 5: Forest plot of effect estimates
# ---------------------------------------------------------------------------

make_fig5 <- function() {
  df <- data.frame(
    Outcome = c("ICU mortality (all patients)",
                "ICU mortality (>5 days)",
                "In-hospital mortality",
                "Bloodstream infection",
                "Acute renal failure",
                "Critical-illness polyneuropathy"),
    rr     = c(0.569, 0.525, 0.661, 0.538, 0.586, 0.553),
    ci_low = c(0.380, 0.330, 0.470, 0.350, 0.390, 0.420),
    ci_hi  = c(0.853, 0.835, 0.930, 0.826, 0.880, 0.729),
    p_val  = c(0.006, 0.005, 0.010, 0.003, 0.007, 0.001),
    type   = c("Primary","Subgroup","Secondary","Secondary","Secondary","Secondary"),
    stringsAsFactors = FALSE
  )
  df$Outcome <- factor(df$Outcome, levels = rev(df$Outcome))

  ggplot(df, aes(x = rr, y = Outcome, color = type)) +
    geom_point(size = 3) +
    geom_errorbar(aes(xmin = ci_low, xmax = ci_hi), width = 0.3, linewidth = 0.8,
                  orientation = "y") +
    geom_vline(xintercept = 1, linetype = "dashed", color = "black") +
    scale_color_manual(values = c(Primary=RED, Subgroup=ORANGE, Secondary=BLUE),
                       name = "Outcome type") +
    scale_x_continuous(breaks = seq(0.2, 1.4, by = 0.2),
                       labels = sprintf("%.1f", seq(0.2, 1.4, by = 0.2))) +
    labs(
      title = "Figure 5. Risk Ratios: Van den Berghe 2001",
      subtitle = "Intensive vs. conventional insulin therapy; intensive = treatment",
      x = "Risk ratio (< 1 favours intensive therapy)", y = NULL,
      caption = "Risk ratios independently reconstructed from published counts. Dashed line = RR of 1 (no effect)."
    ) +
    theme_fwas()
}

# ---------------------------------------------------------------------------
# Figure 6: FWAS vs conventional decision regions
# ---------------------------------------------------------------------------

make_fig6 <- function(twoway_grid) {
  twoway_grid$decision_region <- with(twoway_grid, ifelse(
    reject, "Both reject",
    ifelse(alpha_star < 0.05, "Neither rejects",
           "Neither (alpha>0.05 but trial p=0.006 rejects conventional)")
  ))

  ggplot(twoway_grid, aes(x = F, y = pi, fill = reject)) +
    geom_tile() +
    scale_fill_manual(
      values = c("TRUE" = "#2ca02c88", "FALSE" = "#d6272888"),
      labels = c("TRUE" = "Both reject H0 (consistent)",
                 "FALSE" = "FWAS retains H0 (more stringent)"),
      name = NULL, na.value = "grey80"
    ) +
    geom_point(aes(x = 0.7125, y = 0.30), size = 4, color = "black", shape = 18) +
    annotate("text", x = 0.7125, y = 0.335, label = "Base case", size = 3) +
    labs(
      title = "Figure 6. FWAS vs Conventional Decision Regions",
      subtitle = "Green = FWAS rejects (consistent with conventional). Red = FWAS retains (more stringent).",
      x = "Fidelity (F)", y = "Prior plausibility (pi)",
      caption = "Conventional alpha=0.05 always rejects here (observed p=0.006 < 0.05).\nFWAS may require more evidence under skeptical parameter choices."
    ) +
    theme_fwas()
}

# ---------------------------------------------------------------------------
# Save all figures
# ---------------------------------------------------------------------------

save_figures <- function(fig_list) {
  dir.create("figures/png", showWarnings = FALSE, recursive = TRUE)
  dir.create("figures/pdf", showWarnings = FALSE, recursive = TRUE)

  for (nm in names(fig_list)) {
    fn_base <- file.path("figures", nm)
    ggsave(paste0(fn_base, ".png"), fig_list[[nm]], width = 8, height = 5.5,
           dpi = 300, bg = "white")
    ggsave(paste0(fn_base, ".pdf"), fig_list[[nm]], width = 8, height = 5.5)
    cat(sprintf("Saved: %s.{png,pdf}\n", fn_base))
  }
}

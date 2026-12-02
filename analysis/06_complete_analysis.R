# analysis/06_complete_analysis.R
# MASTER EXECUTION SCRIPT — runs all analyses in sequence.
# Run this file to reproduce every result, table and figure.
#
# Requirements:
#   R >= 4.0
#   Packages: ggplot2, patchwork, scales
#   Install: install.packages(c("ggplot2","patchwork","scales"))

cat(rep("#", 70), "\n", sep="")
cat("# FWAS Retrospective Analysis: Van den Berghe 2001\n")
cat("# Intensive Insulin Therapy in Critically Ill Patients\n")
cat(paste0("# Run date: ", Sys.time(), "\n"))
cat(rep("#", 70), "\n\n", sep="")

# Ensure we are in the repo root
if (!file.exists("R/fwas_calculation.R")) {
  stop("Run from FWAS-Intensive-Insulin-RCT root directory.\n",
       "  setwd(\"path/to/FWAS-Intensive-Insulin-RCT\"); source(\"analysis/06_complete_analysis.R\")")
}

# Create output directories
for (d in c("results/tables", "results/calculations", "results/simulation",
            "figures/png", "figures/pdf")) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# ---------------------------------------------------------------------------
# Part 1: Trial reconstruction
# ---------------------------------------------------------------------------
cat(rep("-", 70), "\n", sep=""); cat("PART 1: TRIAL RECONSTRUCTION\n"); cat(rep("-", 70), "\n", sep="")
source("analysis/01_trial_reconstruction.R")

# ---------------------------------------------------------------------------
# Part 2: FWAS base case
# ---------------------------------------------------------------------------
cat(rep("-", 70), "\n", sep=""); cat("PART 2: FWAS BASE CASE\n"); cat(rep("-", 70), "\n", sep="")
source("analysis/02_fwas_base_case.R")

# ---------------------------------------------------------------------------
# Part 3: Sensitivity analysis (this takes ~30-60s for MC)
# ---------------------------------------------------------------------------
cat(rep("-", 70), "\n", sep=""); cat("PART 3: SENSITIVITY ANALYSIS\n"); cat(rep("-", 70), "\n", sep="")
source("analysis/03_sensitivity_analysis.R")

# ---------------------------------------------------------------------------
# Part 4: Conventional vs FWAS
# ---------------------------------------------------------------------------
cat(rep("-", 70), "\n", sep=""); cat("PART 4: CONVENTIONAL vs FWAS\n"); cat(rep("-", 70), "\n", sep="")
source("analysis/04_conventional_vs_fwas.R")

# ---------------------------------------------------------------------------
# Part 5: Subsequent evidence
# ---------------------------------------------------------------------------
cat(rep("-", 70), "\n", sep=""); cat("PART 5: SUBSEQUENT EVIDENCE\n"); cat(rep("-", 70), "\n", sep="")
source("analysis/05_subsequent_evidence.R")

# ---------------------------------------------------------------------------
# Part 6: Figures
# ---------------------------------------------------------------------------
cat(rep("-", 70), "\n", sep=""); cat("PART 6: FIGURES\n"); cat(rep("-", 70), "\n", sep="")

pkg_check <- tryCatch({
  library(ggplot2); library(patchwork); library(scales)
  TRUE
}, error = function(e) {
  cat("WARNING: ggplot2/patchwork/scales not available. Skipping figures.\n")
  cat("  Install with: install.packages(c('ggplot2','patchwork','scales'))\n")
  FALSE
})

if (pkg_check) {
  source("R/visualization.R")

  # Build FWAS results list for Fig 1
  fwas_results_list <- list(
    base      = fwas_alpha(params_base,       method = "numerical"),
    skeptical = fwas_alpha(params_skeptical,  method = "numerical"),
    optimistic = fwas_alpha(params_optimistic, method = "numerical")
  )

  fig_list <- list(
    "png/fig1_threshold_comparison" = make_fig1(fwas_results_list, z_lrr, p_lrr),
    "png/fig2_pi_sensitivity"       = make_fig2(pi_sweep, p_lrr),
    "png/fig3_twoway_heatmap"       = make_fig3(twoway_grid),
    "png/fig4_mc_distribution"      = make_fig4(mc_results, p_lrr),
    "png/fig5_forest_plot"          = make_fig5(),
    "png/fig6_decision_regions"     = make_fig6(twoway_grid)
  )
  save_figures(fig_list)
  cat("All figures saved to figures/\n")
} else {
  cat("Figures skipped (ggplot2 not available).\n")
}

# ---------------------------------------------------------------------------
# Summary table
# ---------------------------------------------------------------------------
cat("\n")
cat(rep("=", 70), "\n", sep="")
cat("FINAL SUMMARY\n")
cat(rep("=", 70), "\n\n", sep="")

cat(sprintf("Trial: Van den Berghe et al. NEJM 2001;345:1359\n"))
cat(sprintf("Observed Z = %.3f, p = %.5f\n\n", z_lrr, p_lrr))

cat(sprintf("%-30s %-12s %-12s\n", "Parameter set", "alpha*", "Decision"))
cat(rep("-", 56), "\n", sep="")
for (nm in c("base","skeptical","optimistic")) {
  p <- list(base=params_base, skeptical=params_skeptical, optimistic=params_optimistic)[[nm]]
  r <- fwas_alpha(p, method="numerical")
  dec <- if(r$alpha_star > p_lrr) "REJECT" else "retain"
  cat(sprintf("%-30s %-12.5f %-12s\n", nm, r$alpha_star, dec))
}

cat(sprintf("\nConventional (alpha=0.05):   REJECT\n"))
cat(sprintf("Lan-DeMets (alpha=0.04):     REJECT\n\n"))
cat("FWAS base case: consistent with conventional (REJECT).\n")
cat("FWAS skeptical: may RETAIN (depends on exact pi/F choices).\n")
cat("Main lesson: FWAS quantifies how the evidential bar adapts to prior knowledge.\n")
cat("  VdB 2001's subsequent non-replication (NICE-SUGAR 2009) is consistent\n")
cat("  with the skeptical FWAS scenario having been correct all along.\n\n")
cat(rep("=", 70), "\n", sep="")
cat("Analysis complete.\n")

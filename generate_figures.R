# generate_figures.R
# Generates all 6 publication figures and saves to figures/
# Run from repository root: Rscript generate_figures.R

source("R/fwas_calculation.R")
source("R/fwas_parameters.R")
source("R/sensitivity_analysis.R")  # provides pi_sweep, twoway_grid, mc_results
source("R/visualization.R")

z_obs <- 2.760
p_obs <- 2 * pnorm(-z_obs)

# FWAS results for all three scenarios
fwas_results_list <- list(
  base      = fwas_alpha(params_base,      "numerical"),
  skeptical = fwas_alpha(params_skeptical, "numerical"),
  optimistic = fwas_alpha(params_optimistic, "numerical")
)

dir.create("figures", showWarnings = FALSE)

fig_list <- list(
  fig1 = make_fig1(fwas_results_list, z_obs, p_obs),
  fig2 = make_fig2(pi_sweep, p_obs),
  fig3 = make_fig3(twoway_grid),
  fig4 = make_fig4(mc_results, p_obs),
  fig5 = make_fig5(),
  fig6 = make_fig6(twoway_grid)
)

save_figures(fig_list)
cat("All figures saved to figures/\n")

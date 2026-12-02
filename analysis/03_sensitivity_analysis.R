# analysis/03_sensitivity_analysis.R
# Runs all sensitivity analyses and saves intermediate results.

source("R/fwas_calculation.R")
source("R/fwas_parameters.R")
source("R/sensitivity_analysis.R")  # runs sweeps, MC simulation

cat("\n--- Saving structured results ---\n")

dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("results/calculations", showWarnings = FALSE, recursive = TRUE)

write.csv(pi_sweep, "results/tables/sensitivity_pi.csv", row.names = FALSE)
write.csv(F_sweep,  "results/tables/sensitivity_F.csv",  row.names = FALSE)
write.csv(mu_sweep, "results/tables/sensitivity_mu.csv", row.names = FALSE)
write.csv(tau_sweep,"results/tables/sensitivity_tau.csv",row.names = FALSE)
write.csv(twoway_grid, "results/tables/sensitivity_twoway.csv", row.names = FALSE)

cat("Saved:\n")
cat("  results/tables/sensitivity_pi.csv\n")
cat("  results/tables/sensitivity_F.csv\n")
cat("  results/tables/sensitivity_mu.csv\n")
cat("  results/tables/sensitivity_tau.csv\n")
cat("  results/tables/sensitivity_twoway.csv\n")
cat("  results/simulation/mc_sensitivity_results.csv (from sensitivity_analysis.R)\n")

cat("\n[Analysis 3 complete]\n")

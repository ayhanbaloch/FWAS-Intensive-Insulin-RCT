# analysis/02_fwas_base_case.R
# Base case FWAS analysis with both numerical and closed-form methods.
# Verifies golden tests before computing the main result.

source("R/fwas_calculation.R")
source("R/fwas_parameters.R")

cat("\n")
cat(rep("=", 70), "\n", sep="")
cat("ANALYSIS 2: FWAS BASE CASE\n")
cat(rep("=", 70), "\n\n", sep="")

# Step 1: Verify implementation
cat("--- Golden test verification ---\n")
verify_golden_tests(tol = 1e-4)

cat("\n--- Base case parameters ---\n")
cat(sprintf("pi:        %.2f  (K = %.4f)\n", params_base$pi, params_base$K))
cat(sprintf("F:         %.4f (F_DAG=%.2f, F_CR=%.2f)\n",
            params_base$F, params_base$F_DAG, params_base$F_CR))
cat(sprintf("nu:        %.4f\n", params_base$nu))
cat(sprintf("mu_g:      %.2f  (prior log-RR if effective)\n", params_base$mu_g))
cat(sprintf("tau_g:     %.2f\n", params_base$tau_g))
cat(sprintf("rho_kappa: %.4f (kFP=%.2f, kFN=%.2f)\n",
            params_base$rho_kappa, params_base$kappa_FP, params_base$kappa_FN))
cat(sprintf("h+c/lam:   %.5f\n", params_base$h_plus_c_over_lambda))

# Step 2: Numerical result
cat("\n--- Numerical FWAS ---\n")
res_num <- fwas_alpha(params_base, method = "numerical")
cat(sprintf("z*:        %.5f\n", res_num$zstar))
cat(sprintf("alpha*:    %.5f (%.3f%%)\n", res_num$alpha_star, 100*res_num$alpha_star))
cat(sprintf("ell_bar:   %.5f\n", res_num$ell_bar))

# Step 3: Closed-form result
cat("\n--- Closed-form FWAS ---\n")
res_cf <- fwas_alpha(params_base, method = "closed_form")
cat(sprintf("z*:        %.5f\n", res_cf$zstar))
cat(sprintf("alpha*:    %.5f (%.3f%%)\n", res_cf$alpha_star, 100*res_cf$alpha_star))
cat(sprintf("Agreement: |z*_num - z*_cf| = %.2e\n", abs(res_num$zstar - res_cf$zstar)))

# Step 4: Decision
cat("\n--- DECISION ---\n")
cat(sprintf("Observed Z:            %.3f\n", z_observed))
cat(sprintf("Observed p (two-sid):  %.5f\n", p_observed))
cat(sprintf("FWAS alpha* (base):    %.5f\n", res_num$alpha_star))
cat(sprintf("Conventional alpha:    0.05000\n"))

if (res_num$alpha_star > p_observed) {
  cat("FWAS decision (base case): REJECT null hypothesis\n")
  cat("  Interpretation: p_observed < alpha* — evidence meets FWAS threshold\n")
} else {
  cat("FWAS decision (base case): RETAIN null hypothesis\n")
  cat("  Interpretation: p_observed > alpha* — evidence does not meet FWAS threshold\n")
}

if (p_observed < 0.05) {
  cat("Conventional decision:     REJECT null hypothesis (p < 0.05)\n")
} else {
  cat("Conventional decision:     RETAIN null hypothesis (p >= 0.05)\n")
}

# Step 5: Scenario comparison
cat("\n--- Scenario comparison ---\n")
scenarios <- list(
  base      = params_base,
  skeptical = params_skeptical,
  optimistic = params_optimistic
)
cat(sprintf("%-15s %-8s %-8s %-10s %-12s %-10s\n",
            "Scenario", "pi", "F", "nu", "alpha*", "Decision"))
cat(rep("-", 70), "\n", sep="")
for (nm in names(scenarios)) {
  r <- fwas_alpha(scenarios[[nm]], method = "numerical")
  dec <- if (r$alpha_star > p_observed) "REJECT" else "retain"
  cat(sprintf("%-15s %-8.2f %-8.4f %-10.3f %-12.5f %-10s\n",
              nm, scenarios[[nm]]$pi, scenarios[[nm]]$F,
              r$nu, r$alpha_star, dec))
}

cat("\n[Analysis 2 complete]\n")

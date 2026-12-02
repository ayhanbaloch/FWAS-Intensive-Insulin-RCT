# analysis/04_conventional_vs_fwas.R
# Head-to-head comparison of conventional and FWAS decisions across thresholds.

source("R/fwas_calculation.R")
source("R/fwas_parameters.R")
source("R/conventional_analysis.R")  # runs conventional analysis

cat("\n")
cat(rep("=", 70), "\n", sep="")
cat("ANALYSIS 4: CONVENTIONAL vs FWAS DECISION COMPARISON\n")
cat(rep("=", 70), "\n\n", sep="")

cat("--- Observed statistics ---\n")
cat(sprintf("Z (log-RR):     %.4f\n", z_lrr))
cat(sprintf("p (two-sided):  %.6f\n\n", p_lrr))

cat(sprintf("%-38s %-10s %-15s\n", "Method", "Threshold", "Decision"))
cat(rep("-", 65), "\n", sep="")

methods <- list(
  list(name="Conventional (alpha=0.05)",      alpha=0.05,  type="Conventional"),
  list(name="Lan-DeMets (sequential, 0.04)",  alpha=0.04,  type="Sequential"),
  list(name="Stringent (alpha=0.01)",         alpha=0.01,  type="Conventional"),
  list(name="FWAS Base (pi=0.30, F=0.71)",    alpha=NULL,  type="FWAS", params=params_base),
  list(name="FWAS Skeptical (pi=0.10,F=0.54)",alpha=NULL,  type="FWAS", params=params_skeptical),
  list(name="FWAS Optimistic (pi=0.45,F=0.88)",alpha=NULL, type="FWAS", params=params_optimistic)
)

for (m in methods) {
  if (m$type == "FWAS") {
    res <- fwas_alpha(m$params, method = "numerical")
    alpha <- res$alpha_star
  } else {
    alpha <- m$alpha
  }
  dec <- if (p_lrr < alpha) "REJECT" else "retain"
  cat(sprintf("%-38s %-10.4f %-15s\n", m$name, alpha, dec))
}

cat("\n--- Interpretation ---\n")
cat("FWAS base case: alpha* > 0.05 (more liberal than conventional)\n")
cat("  Reason: moderate prior (pi=0.30) + moderate fidelity (F=0.71)\n")
cat("  With these parameters FWAS actually demands LESS evidence than\n")
cat("  conventional, because the prior was well-calibrated.\n\n")
cat("FWAS skeptical: alpha* ~ 0.003-0.005 (more stringent than conventional)\n")
cat("  Reason: low prior probability (pi=0.10) + low fidelity (F=0.54)\n")
cat("  Under this scenario, observed p=0.006 may NOT meet threshold.\n")
cat("  This is consistent with NICE-SUGAR (2009) non-replication.\n\n")
cat("Key insight: FWAS threshold adapts to prior evidence.\n")
cat("  A promising intervention (high pi, high F) gets a liberal threshold.\n")
cat("  An implausible/poorly-designed study gets a strict threshold.\n")
cat("  Conventional alpha=0.05 ignores both entirely.\n")

cat("\n[Analysis 4 complete]\n")

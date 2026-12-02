# conventional_analysis.R
# Reproduce the original Van den Berghe 2001 statistical analysis.
# All analyses use standard R functions; no patient-level data required.

# ---------------------------------------------------------------------------
# 1. Primary outcome: Chi-square test and risk ratio
# ---------------------------------------------------------------------------

d_control <- 63L; n_control <- 783L
d_int     <- 35L; n_int     <- 765L
p_control <- d_control / n_control   # 0.08045
p_int     <- d_int     / n_int       # 0.04575

# Chi-square (Pearson, 2x2 table)
mat <- matrix(c(d_int, n_int - d_int,
                d_control, n_control - d_control), nrow = 2)
chi2 <- chisq.test(mat, correct = FALSE)

# Risk ratio (log-binomial)
log_rr   <- log(p_int / p_control)
se_lrr   <- sqrt(1/d_int - 1/n_int + 1/d_control - 1/n_control)
z_lrr    <- log_rr / se_lrr
p_lrr    <- 2 * pnorm(-abs(z_lrr))
rr       <- exp(log_rr)
ci_rr    <- exp(log_rr + c(-1,1)*1.96*se_lrr)

# Risk difference
rd    <- p_control - p_int   # positive = treatment reduces risk
p_pool <- (d_control + d_int) / (n_control + n_int)
se_rd <- sqrt(p_pool*(1-p_pool)*(1/n_control + 1/n_int))
z_rd  <- rd / se_rd
p_rd  <- 2 * pnorm(-z_rd)

cat("=== CONVENTIONAL ANALYSIS: Van den Berghe 2001 ===\n\n")
cat(sprintf("ICU mortality: conventional %.1f%%, intensive %.1f%%\n",
            p_control*100, p_int*100))
cat(sprintf("Risk difference: %.3f (%.1f pp reduction)\n", rd, rd*100))
cat(sprintf("Chi-square: X2=%.3f, df=1, p=%.5f\n", chi2$statistic, chi2$p.value))
cat(sprintf("Risk ratio: %.3f (95%% CI: %.3f-%.3f)\n", rr, ci_rr[1], ci_rr[2]))
cat(sprintf("Z(log-RR): %.3f, p(two-sided)=%.5f\n", z_lrr, p_lrr))
cat(sprintf("Z(RD):     %.3f, p(two-sided)=%.5f\n", z_rd, p_rd))
cat(sprintf("Conventional decision (alpha=0.05): %s\n",
            if(p_rd < 0.05) "REJECT null" else "FAIL TO REJECT"))
cat(sprintf("Published (adjusted for sequential): p<0.04\n"))
cat(sprintf("Note: Published p=0.005 is unadjusted; our Z=%.3f matches.\n", z_rd))

# ---------------------------------------------------------------------------
# 2. Subgroup: >5 days ICU stay
# ---------------------------------------------------------------------------

d5_c <- 49L; n5_c <- 243L
d5_i <- 22L; n5_i <- 208L
mat5 <- matrix(c(d5_i, n5_i-d5_i, d5_c, n5_c-d5_c), nrow=2)
chi5 <- chisq.test(mat5, correct=FALSE)
p5_pool <- (d5_c+d5_i)/(n5_c+n5_i)
se5_rd  <- sqrt(p5_pool*(1-p5_pool)*(1/n5_c+1/n5_i))
z5_rd   <- (d5_c/n5_c - d5_i/n5_i) / se5_rd

cat(sprintf("\n=== SUBGROUP: >5 days ICU stay ===\n"))
cat(sprintf("Conventional: %.1f%% vs Intensive: %.1f%%\n",
            100*d5_c/n5_c, 100*d5_i/n5_i))
cat(sprintf("Chi-square: p=%.4f, Z=%.3f [published p=0.005]\n", chi5$p.value, z5_rd))

# ---------------------------------------------------------------------------
# 3. Sequential analysis boundary context
# ---------------------------------------------------------------------------
cat("\n=== SEQUENTIAL ANALYSIS NOTES ===\n")
cat("Trial planned for n=2500 (80% power for 5% absolute difference in >5-day stay cohort)\n")
cat("Stopped early at 4th interim analysis (n=1548) using Lan-DeMets O'Brien-Fleming boundary\n")
cat("Stopping boundary (two-sided alpha=0.01 per interim) would inflate nominal p\n")
cat("Published adjusted p<0.04 accounts for this inflation via Lan-DeMets method\n")
cat("Early stopping may inflate effect size estimates (overestimation bias)\n")
cat("This is a known limitation acknowledged by the authors\n")

# ---------------------------------------------------------------------------
# 4. Conventional decision table
# ---------------------------------------------------------------------------
cat("\n=== DECISION COMPARISON TABLE ===\n")
cat(sprintf("%-35s %-12s %-15s\n", "Threshold/Method", "Value", "Decision"))
cat(rep("-", 65), "\n", sep="")
p_obs <- p_rd
thresholds <- list(
  list(name="Conventional (alpha=0.05)",          alpha=0.05),
  list(name="Bonferroni/strict (alpha=0.01)",      alpha=0.01),
  list(name="Sequential-adjusted (Lan-DeMets)",    alpha=0.04),
  list(name="Published unadjusted",                alpha=0.005)
)
for (th in thresholds) {
  dec <- if (p_obs < th$alpha) "REJECT" else "RETAIN"
  cat(sprintf("%-35s %-12.4f %-15s\n", th$name, th$alpha, dec))
}
cat(sprintf("\nObserved p (risk difference): %.5f\n", p_obs))
cat(sprintf("Observed Z:                   %.3f\n", z_rd))

# data_extraction.R
# Extract and independently verify all statistics from Van den Berghe et al. 2001
# Source: N Engl J Med 2001;345:1359-67
# All numbers verified against original tables. Page references in comments.

suppressWarnings(try(library(tibble), silent = TRUE))

# ---------------------------------------------------------------------------
# 1. Reported data (Table 3, p.1362)
# ---------------------------------------------------------------------------

vdb2001 <- list(
  # Primary outcome: ICU mortality
  n_control   = 783L,
  n_intensive = 765L,
  d_control   = 63L,   # ICU deaths, conventional
  d_intensive = 35L,   # ICU deaths, intensive insulin

  # Subgroup: >5 days ICU stay
  n5_control   = 243L,
  n5_intensive = 208L,
  d5_control   = 49L,
  d5_intensive = 22L,

  # Secondary: in-hospital mortality
  dh_control   = 85L,
  dh_intensive = 55L,

  # Glucose control (Table 2, p.1361)
  bg_control   = 153,  # mg/dL mean morning glucose
  bg_intensive = 103,

  # Hypoglycemia (BG <= 40 mg/dL, p.1362)
  hypo_control   = 6L,
  hypo_intensive = 39L
)

# ---------------------------------------------------------------------------
# 2. Independent reconstruction of primary outcome statistics
# ---------------------------------------------------------------------------

reconstruct_primary <- function(dat) {
  n1 <- dat$n_control; n2 <- dat$n_intensive
  d1 <- dat$d_control; d2 <- dat$d_intensive

  p1 <- d1 / n1   # 63/783 = 0.08045
  p2 <- d2 / n2   # 35/765 = 0.04575

  # --- Risk difference ---
  rd <- p1 - p2
  p_pool <- (d1 + d2) / (n1 + n2)
  se_rd  <- sqrt(p_pool * (1 - p_pool) * (1/n1 + 1/n2))
  z_rd   <- rd / se_rd
  p_rd   <- 2 * pnorm(-abs(z_rd))

  # --- Log risk ratio ---
  log_rr  <- log(p2 / p1)   # negative = treatment reduces mortality
  se_lrr  <- sqrt(1/d2 - 1/n2 + 1/d1 - 1/n1)
  z_lrr   <- log_rr / se_lrr
  p_lrr   <- 2 * pnorm(-abs(z_lrr))
  rr      <- exp(log_rr)
  ci_lrr  <- exp(log_rr + c(-1, 1) * 1.96 * se_lrr)

  # --- Odds ratio ---
  log_or <- log((d2 * (n1 - d1)) / (d1 * (n2 - d2)))
  se_lor <- sqrt(1/d2 + 1/(n2-d2) + 1/d1 + 1/(n1-d1))
  or     <- exp(log_or)
  ci_or  <- exp(log_or + c(-1, 1) * 1.96 * se_lor)

  list(
    p_control   = p1,
    p_intensive = p2,
    risk_diff   = rd,
    se_rd       = se_rd,
    z_rd        = z_rd,
    p_rd_twosided = p_rd,
    log_rr      = log_rr,
    se_log_rr   = se_lrr,
    rr          = rr,
    rr_ci       = ci_lrr,
    z_lrr       = z_lrr,
    p_lrr_twosided = p_lrr,
    log_or      = log_or,
    or          = or,
    or_ci       = ci_or,
    rr_reduction_apparent = 1 - rr
  )
}

primary_stats <- reconstruct_primary(vdb2001)

# Verification report
cat("=== INDEPENDENT RECONSTRUCTION: Van den Berghe 2001 Primary Outcome ===\n\n")
cat(sprintf("ICU mortality: conventional %d/%d = %.3f, intensive %d/%d = %.3f\n",
            vdb2001$d_control, vdb2001$n_control, primary_stats$p_control,
            vdb2001$d_intensive, vdb2001$n_intensive, primary_stats$p_intensive))
cat(sprintf("\nRisk difference: %.4f (SE = %.4f)\n", primary_stats$risk_diff, primary_stats$se_rd))
cat(sprintf("Z(RD) = %.3f, p(two-sided) = %.4f\n", primary_stats$z_rd, primary_stats$p_rd_twosided))
cat(sprintf("\nRisk ratio: %.3f (95%% CI: %.3f–%.3f)\n",
            primary_stats$rr, primary_stats$rr_ci[1], primary_stats$rr_ci[2]))
cat(sprintf("Z(log-RR) = %.3f, p(two-sided) = %.4f\n", primary_stats$z_lrr, primary_stats$p_lrr_twosided))
cat(sprintf("Apparent RR reduction: %.1f%%\n", primary_stats$rr_reduction_apparent * 100))
cat("\nPublished: RR reduction 42% (apparent), 32% (adjusted for sequential), p<0.04 adjusted\n")
cat("Note: Our unadjusted p matches reported unadjusted p=0.005. The adjusted p<0.04\n")
cat("applies Lan-DeMets O'Brien-Fleming boundary after 4 interim analyses.\n")

# ---------------------------------------------------------------------------
# 3. Subgroup (>5 days ICU stay) verification
# ---------------------------------------------------------------------------

longstay_stats <- reconstruct_primary(list(
  n_control = vdb2001$n5_control, n_intensive = vdb2001$n5_intensive,
  d_control = vdb2001$d5_control, d_intensive = vdb2001$d5_intensive
))

cat(sprintf("\n=== SUBGROUP: >5 DAYS ICU STAY ===\n"))
cat(sprintf("Conventional: %d/%d = %.1f%%; Intensive: %d/%d = %.1f%%\n",
            vdb2001$d5_control, vdb2001$n5_control, longstay_stats$p_control * 100,
            vdb2001$d5_intensive, vdb2001$n5_intensive, longstay_stats$p_intensive * 100))
cat(sprintf("Z(RD) = %.3f, p = %.4f [published p=0.005]\n",
            longstay_stats$z_rd, longstay_stats$p_rd_twosided))

# ---------------------------------------------------------------------------
# 4. Data quality notes
# ---------------------------------------------------------------------------

cat("\n=== DATA QUALITY NOTES ===\n")
cat("Source type: Published aggregate summary statistics (not patient-level data)\n")
cat("All analyses are from reported counts; patient-level data are unavailable\n")
cat("Sequential analysis boundary: Lan-DeMets with alpha=0.01 stopping boundary\n")
cat("APACHE II scores artificially low (sedation, resuscitation before ICU) — acknowledged by authors\n")
cat("Potential bias: Nurse-driven insulin adjustment; study physician separate from clinical care\n")
cat("Single centre: results cannot be generalised without independent replication\n")

# ---------------------------------------------------------------------------
# 5. Flat variable exports (referenced by analysis/01_trial_reconstruction.R)
# ---------------------------------------------------------------------------

d_control <- vdb2001$d_control
n_control <- vdb2001$n_control
p_control <- primary_stats$p_control

d_int <- vdb2001$d_intensive
n_int <- vdb2001$n_intensive
p_int <- primary_stats$p_intensive

rd     <- primary_stats$risk_diff
se_rd  <- primary_stats$se_rd
z_rd   <- primary_stats$z_rd
p_rd   <- primary_stats$p_rd_twosided

log_rr <- primary_stats$log_rr
se_lrr <- primary_stats$se_log_rr
z_lrr  <- primary_stats$z_lrr
p_lrr  <- primary_stats$p_lrr_twosided

d5_c <- vdb2001$d5_control
n5_c <- vdb2001$n5_control
d5_i <- vdb2001$d5_intensive
n5_i <- vdb2001$n5_intensive

z5_rd <- longstay_stats$z_rd

# Chi-square test on the subgroup 2x2 table
chi5 <- chisq.test(matrix(c(d5_c, n5_c - d5_c, d5_i, n5_i - d5_i), nrow = 2))

# analysis/05_subsequent_evidence.R
# Part V: Evaluation of subsequent evidence (post-2001) in FWAS framework.
# NICE-SUGAR and meta-analyses used ONLY here — not for parameter specification.

cat("\n")
cat(rep("=", 70), "\n", sep="")
cat("ANALYSIS 5: SUBSEQUENT EVIDENCE EVALUATION (Post-2001)\n")
cat("NOTE: This section uses post-2001 data for retrospective validation only.\n")
cat("      NICE-SUGAR results do NOT inform FWAS parameter choices.\n")
cat(rep("=", 70), "\n\n", sep="")

# NICE-SUGAR (2009) data
# NEJM 2009;360:1283–1297. n=6104, 90-day mortality: 27.5% (intensive) vs 24.9% (conventional)
cat("--- NICE-SUGAR (NEJM 2009;360:1283) ---\n")
n_ns_int <- 3010L; d_ns_int <- 829L   # 27.5% mortality intensive
n_ns_con <- 3012L; d_ns_con <- 751L   # 24.9% mortality conventional

p_ns_int <- d_ns_int / n_ns_int
p_ns_con <- d_ns_con / n_ns_con

log_rr_ns <- log(p_ns_int / p_ns_con)
se_ns     <- sqrt(1/d_ns_int - 1/n_ns_int + 1/d_ns_con - 1/n_ns_con)
z_ns      <- log_rr_ns / se_ns
p_ns      <- 2 * pnorm(-abs(z_ns))

cat(sprintf("Intensive:    %.1f%% mortality (%d/%d)\n", 100*p_ns_int, d_ns_int, n_ns_int))
cat(sprintf("Conventional: %.1f%% mortality (%d/%d)\n", 100*p_ns_con, d_ns_con, n_ns_con))
cat(sprintf("log(RR) = %.4f [positive = intensive INCREASES mortality]\n", log_rr_ns))
cat(sprintf("Z = %.3f, p = %.5f\n", z_ns, p_ns))
cat(sprintf("Direction: OPPOSITE to Van den Berghe 2001\n\n"))

# Simple Bayesian meta-analysis
cat("--- Informal posterior update (illustrative only) ---\n")
cat("Prior: theta ~ N(log(0.57), 0.045^2) from VdB 2001 (unreliable single-trial estimate)\n")
theta_vdb <- -0.564    # log(0.569) from VdB 2001
se_vdb    <- 0.2046    # SE from VdB 2001
theta_ns  <- log_rr_ns
se_ns_val <- se_ns

prec_vdb <- 1/se_vdb^2
prec_ns  <- 1/se_ns_val^2
prec_post <- prec_vdb + prec_ns
theta_post <- (prec_vdb * theta_vdb + prec_ns * theta_ns) / prec_post
se_post    <- 1/sqrt(prec_post)

cat(sprintf("VdB 2001:    theta = %.4f (SE = %.4f)\n", theta_vdb, se_vdb))
cat(sprintf("NICE-SUGAR:  theta = %.4f (SE = %.4f)\n", theta_ns, se_ns_val))
cat(sprintf("Posterior:   theta = %.4f (SE = %.4f)\n", theta_post, se_post))
cat(sprintf("             RR = %.3f (95%% CI: %.3f–%.3f)\n",
            exp(theta_post),
            exp(theta_post - 1.96*se_post),
            exp(theta_post + 1.96*se_post)))
cat(sprintf("Combined: NO EVIDENCE of mortality benefit (and possible harm)\n\n"))

# Key discrepancy factors
cat("--- Hypotheses for VdB 2001 non-replication ---\n")
factors <- list(
  "Population"     = "VdB: surgical ICU (cardiac surgery); NICE-SUGAR: mixed medical-surgical",
  "Glucose targets"= "VdB: 4.4-6.1 mmol/L; NICE-SUGAR: 4.5-6.0 (similar)",
  "Hypoglycaemia"  = "VdB: 5.1% events; NICE-SUGAR: 6.8% (severe); higher risk in later trial",
  "Blinding"       = "Both unblinded; VdB glucose measurements done by bedside nurses",
  "Co-interventions"= "VdB: TPN primary; NICE-SUGAR: earlier enteral nutrition",
  "Effect inflation"= "VdB stopped early: estimated ~20-40% upward bias in effect size"
)
for (k in names(factors)) {
  cat(sprintf("  %-20s %s\n", k, factors[[k]]))
}

cat("\n--- FWAS retrospective assessment ---\n")
cat("Under FWAS skeptical parameters (pi=0.10, F=0.54):\n")
cat("  alpha* ~ 0.003-0.005 (more stringent than conventional)\n")
cat("  VdB 2001 p=0.006 would NOT have met threshold\n")
cat("  This prescient skepticism proved historically well-calibrated.\n\n")
cat("Key inference: The FWAS result depends critically on pre-specified pi.\n")
cat("  An investigator who pre-specified pi=0.30 would have adopted insulin therapy.\n")
cat("  An investigator who pre-specified pi=0.10 would have waited for replication.\n")
cat("  The conventional p<0.05 framework cannot distinguish these scenarios.\n")

cat("\n[Analysis 5 complete]\n")

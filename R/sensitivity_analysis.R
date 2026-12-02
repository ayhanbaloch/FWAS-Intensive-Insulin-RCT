# sensitivity_analysis.R
# Systematic sensitivity analysis for FWAS parameters.
# Every analysis uses only information available pre-January 2001.

source("R/fwas_calculation.R")
source("R/fwas_parameters.R")

z_observed <- 2.760   # From log-RR (data_extraction.R)
p_observed <- 2 * pnorm(-z_observed)

# ---------------------------------------------------------------------------
# 1. One-way sensitivity: vary each parameter independently
# ---------------------------------------------------------------------------

one_way_sensitivity <- function(base_params, param_name, values, labels = NULL) {
  results <- lapply(seq_along(values), function(i) {
    p <- base_params
    p[[param_name]] <- values[[i]]
    if (param_name == "pi")       p$K        <- (1 - p$pi) / p$pi
    if (param_name %in% c("F","nu_override")) {
      if (!is.null(p$nu_override)) p$nu <- p$nu_override
      else p$nu <- p$F * sqrt(events_total / 4)
    }
    if (param_name == "kappa_FP") p$rho_kappa <- (p$r + p$kappa_FP) / (p$r + p$kappa_FN)
    if (param_name == "kappa_FN") p$rho_kappa <- (p$r + p$kappa_FP) / (p$r + p$kappa_FN)
    res <- fwas_alpha(p, method = "numerical")
    data.frame(
      param = param_name,
      value = values[[i]],
      label = if (!is.null(labels)) labels[[i]] else as.character(values[[i]]),
      zstar = res$zstar,
      alpha_star = res$alpha_star,
      reject = res$alpha_star > p_observed,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, results)
}

events_total <- 98L

# Prior plausibility sweep
pi_sweep <- one_way_sensitivity(params_base, "pi",
  values = c(0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50),
  labels = c("0.05","0.10","0.15","0.20","0.25","0.30 (base)","0.40","0.50"))

# Fidelity sweep (also updates nu)
fidelity_values <- c(0.40, 0.50, 0.60, 0.70, 0.7125, 0.80, 0.85, 0.90)
F_sweep <- do.call(rbind, lapply(fidelity_values, function(f) {
  p <- params_base
  p$F  <- f
  p$nu <- f * sqrt(events_total / 4)
  res  <- fwas_alpha(p, method = "numerical")
  data.frame(param="F", value=f, label=sprintf("%.2f",f),
             zstar=res$zstar, alpha_star=res$alpha_star,
             reject=res$alpha_star > p_observed, stringsAsFactors=FALSE)
}))

# mu_g sweep
mu_sweep <- one_way_sensitivity(params_base, "mu_g",
  values = c(0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70))

# tau_g sweep
tau_sweep <- one_way_sensitivity(params_base, "tau_g",
  values = c(0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50))

cat("=== ONE-WAY SENSITIVITY: Prior plausibility (pi) ===\n")
print(pi_sweep[, c("label","alpha_star","reject")])

cat("\n=== ONE-WAY SENSITIVITY: Fidelity (F) ===\n")
print(F_sweep[, c("label","alpha_star","reject")])

# ---------------------------------------------------------------------------
# 2. Two-way sensitivity: pi × F grid (the two most influential parameters)
# ---------------------------------------------------------------------------

pi_grid <- seq(0.05, 0.50, by = 0.05)
F_grid  <- seq(0.40, 0.95, by = 0.05)

twoway_grid <- expand.grid(pi = pi_grid, F = F_grid)
twoway_grid$alpha_star <- NA_real_
twoway_grid$zstar      <- NA_real_
twoway_grid$reject     <- NA

for (i in seq_len(nrow(twoway_grid))) {
  p     <- params_base
  p$pi  <- twoway_grid$pi[i]
  p$K   <- (1 - p$pi) / p$pi
  p$F   <- twoway_grid$F[i]
  p$nu  <- p$F * sqrt(events_total / 4)
  res   <- tryCatch(fwas_alpha(p, method = "numerical"), error = function(e) NULL)
  if (!is.null(res)) {
    twoway_grid$alpha_star[i] <- res$alpha_star
    twoway_grid$zstar[i]      <- res$zstar
    twoway_grid$reject[i]     <- res$alpha_star > p_observed
  }
}

cat("\n=== TWO-WAY SENSITIVITY: pi × F (FWAS reject decision) ===\n")
cat("'TRUE' = FWAS threshold exceeds observed p (would reject null)\n")
grid_mat <- matrix(twoway_grid$reject, nrow=length(pi_grid), ncol=length(F_grid))
rownames(grid_mat) <- sprintf("pi=%.2f", pi_grid)
colnames(grid_mat) <- sprintf("F=%.2f", F_grid)
print(grid_mat)

# ---------------------------------------------------------------------------
# 3. Monte Carlo uncertainty propagation
# ---------------------------------------------------------------------------

set.seed(2001L)  # Year of the trial

mc_fwas <- function(n_sims = 5000L) {
  results <- vector("list", n_sims)

  for (i in seq_len(n_sims)) {
    # Sample parameters from their prior uncertainty distributions
    pi_s    <- rbeta(1, 3, 7)        # mean=0.30, reflects moderate prior
    F_DAG_s <- rbeta(1, 7.5, 2.5)   # mean=0.75
    F_CR_s  <- rbeta(1, 19, 1)      # mean=0.95
    F_s     <- F_DAG_s * F_CR_s
    nu_s    <- F_s * sqrt(events_total / 4)
    mu_s    <- rnorm(1, 0.40, 0.10)
    tau_s   <- abs(rnorm(1, 0.25, 0.08))
    kFP_s   <- rbeta(1, 3, 17)      # mean=0.15
    kFN_s   <- rbeta(1, 8, 12)      # mean=0.40

    p <- params_base
    p$pi       <- pi_s;  p$K  <- (1-pi_s)/pi_s
    p$F        <- F_s;   p$nu <- nu_s
    p$mu_g     <- mu_s;  p$tau_g <- tau_s
    p$kappa_FP <- kFP_s; p$kappa_FN <- kFN_s
    p$rho_kappa <- (p$r + kFP_s) / (p$r + kFN_s)

    res <- tryCatch(fwas_alpha(p, method = "numerical"),
                    error = function(e) NULL)
    if (!is.null(res) && !is.na(res$alpha_star)) {
      results[[i]] <- data.frame(
        sim = i, pi=pi_s, F=F_s, nu=nu_s,
        mu_g=mu_s, tau_g=tau_s, kFP=kFP_s, kFN=kFN_s,
        alpha_star = res$alpha_star, zstar = res$zstar,
        reject = res$alpha_star > p_observed
      )
    }
  }
  do.call(rbind, Filter(Negate(is.null), results))
}

cat("\n=== MONTE CARLO UNCERTAINTY PROPAGATION (n=5000) ===\n")
cat("Sampling parameter uncertainty distributions...\n")
mc_results <- mc_fwas(5000L)

cat(sprintf("Completed: %d/%d simulations converged\n", nrow(mc_results), 5000L))
cat(sprintf("Median FWAS alpha*: %.4f (IQR: %.4f–%.4f)\n",
            median(mc_results$alpha_star),
            quantile(mc_results$alpha_star, 0.25),
            quantile(mc_results$alpha_star, 0.75)))
cat(sprintf("Mean FWAS alpha*: %.4f (SD: %.4f)\n",
            mean(mc_results$alpha_star), sd(mc_results$alpha_star)))
cat(sprintf("P(FWAS rejects | parameter uncertainty): %.3f\n",
            mean(mc_results$reject)))
cat(sprintf("P(FWAS alpha* > 0.05): %.3f  [more liberal than conventional]\n",
            mean(mc_results$alpha_star > 0.05)))
cat(sprintf("P(FWAS alpha* < 0.005): %.3f  [more stringent than p<0.005 result]\n",
            mean(mc_results$alpha_star < 0.005)))

# Save MC results
write.csv(mc_results, "results/simulation/mc_sensitivity_results.csv", row.names=FALSE)
cat("MC results saved to results/simulation/mc_sensitivity_results.csv\n")

# fwas_calculation.R
# Core FWAS calculation for Van den Berghe 2001.
#
# This file implements the FWAS Field Equation as a standalone module
# so the analysis runs even without the full fwas package installed.
# Mathematical formulas are identical to the fwas package (ayhanbaloch/FidelityWeightedAdaptiveStringency).
#
# Field Equation: Lambda(z) = integral ell(theta) * exp(z*theta*nu - theta^2*nu^2/2) * g(theta) d_theta
# Threshold:      z* satisfies Lambda(z*) = K = (1-pi)/pi
# Decision:       alpha* = 1 - Phi(z*)

# ---------------------------------------------------------------------------
# 1. Gauss-Hermite quadrature (40-point, probabilist's convention)
# ---------------------------------------------------------------------------
# Uses Golub-Welsch algorithm. Nodes x_k and weights w_k satisfy:
#   integral f(x) * phi(x) dx ≈ sum_k w_k * f(x_k)
# where phi(x) is the standard normal density.
# To evaluate integral ell(theta) g(theta) d_theta with g ~ N(mu, tau^2):
#   = sum_k w_k * ell(mu + tau * x_k)

.gh_nodes_40 <- function() {
  # 40-point Gauss-Hermite nodes and weights (probabilist's convention)
  # Computed via eigendecomposition of Jacobi tridiagonal matrix
  n <- 40L
  i <- seq_len(n - 1L)
  J <- diag(0, n)
  for (k in seq_along(i)) {
    J[k, k + 1] <- sqrt(k)
    J[k + 1, k] <- sqrt(k)
  }
  eig <- eigen(J, symmetric = TRUE)
  nodes   <- eig$values
  weights <- eig$vectors[1L, ]^2  # (first row)^2
  ord     <- order(nodes)
  list(nodes = nodes[ord], weights = weights[ord])
}

.GH <- .gh_nodes_40()

# Evaluate Lambda(z) = integral ell(theta) exp(z*theta*nu - theta^2*nu^2/2) g(theta) d_theta
# with g ~ N(mu_g, tau_g^2) and loss function ell_fn(theta).
# Uses change of variables: theta = mu_g + tau_g * x (x is standard normal)
.eval_lambda <- function(z, nu, mu_g, tau_g, ell_fn) {
  x <- .GH$nodes
  w <- .GH$weights
  theta_k <- mu_g + tau_g * x
  # Integrand: ell(theta) * exp(z*theta*nu - theta^2*nu^2/2)
  # Factor from change of variables cancels with the N(0,1) weighting of GH nodes
  integrand <- ell_fn(theta_k) * exp(z * theta_k * nu - theta_k^2 * nu^2 / 2)
  sum(w * integrand)
}

# ell_bar = integral ell(theta) g(theta) d_theta (without exp factor)
.compute_ell_bar <- function(mu_g, tau_g, ell_fn) {
  x <- .GH$nodes
  w <- .GH$weights
  theta_k <- mu_g + tau_g * x
  sum(w * ell_fn(theta_k))
}

# Bisection to find z* such that Lambda(z*) = K
.find_zstar_bisect <- function(K, nu, mu_g, tau_g, ell_fn,
                                lo = 0, hi = 15, tol = 1e-6, max_iter = 200L) {
  lambda_fn <- function(z) .eval_lambda(z, nu, mu_g, tau_g, ell_fn)
  f <- function(z) lambda_fn(z) - K
  flo <- f(lo); fhi <- f(hi)
  if (sign(flo) == sign(fhi)) {
    # Extend hi
    for (ext in 1:8) {
      hi <- hi * 2
      fhi <- f(hi)
      if (sign(flo) != sign(fhi)) break
    }
    if (sign(flo) == sign(fhi))
      return(list(zstar = NA_real_, converged = FALSE,
                  message = "No sign change found in [lo, hi]"))
  }
  for (i in seq_len(max_iter)) {
    mid  <- (lo + hi) / 2
    fmid <- f(mid)
    if (abs(hi - lo) < tol) return(list(zstar = mid, converged = TRUE, iterations = i))
    if (sign(fmid) == sign(flo)) { lo <- mid; flo <- fmid } else { hi <- mid; fhi <- fmid }
  }
  list(zstar = (lo + hi) / 2, converged = FALSE, message = "Max iterations reached")
}

# Closed-form z* for normal g (Murtaza 2026, Proposition 3)
# z* = [-m + sqrt(m^2 + (s^2-1)(m^2 + 2*s^2*ln(s*K')))] / (s^2 - 1)
# where m = mu_tilde * nu, s^2 = 1 + nu^2 * tau_tilde^2, K' = K / ell_bar
# Degenerate case (tau -> 0): z* = m/2 + ln(K')/m  (from L'Hopital)
closed_form_zstar <- function(K, nu, ell_bar, mu_tilde, tau_tilde) {
  m   <- mu_tilde * nu
  s2  <- 1 + nu^2 * tau_tilde^2
  Kp  <- K / ell_bar

  if (abs(s2 - 1) < 1e-10) {
    if (abs(m) < 1e-10) return(NA_real_)
    return(m / 2 + log(Kp) / m)
  }
  s    <- sqrt(s2)
  disc <- m^2 + (s2 - 1) * (m^2 + 2 * s2 * log(s * Kp))
  if (disc < 0) return(NA_real_)
  (-m + sqrt(disc)) / (s2 - 1)
}

# ---------------------------------------------------------------------------
# 2. Loss function construction
# ---------------------------------------------------------------------------
# ell(theta) = [rho_kappa * NHB+(theta) - NHB-(theta)] / (h + c/lambda)
# NHB(theta) = benefit_fn(theta) - h - c/lambda
# NHB+(theta) = max(0, NHB(theta))
# NHB-(theta) = min(0, NHB(theta))

make_loss_fn <- function(benefit_fn, rho_kappa, h, c, lambda) {
  denom <- h + c / lambda
  if (denom < .Machine$double.eps)
    stop("h + c/lambda = 0: loss function undefined (treat as alpha*=1 by convention).")
  function(theta) {
    nhb     <- benefit_fn(theta) - denom
    nhb_pos <- pmax(nhb, 0)
    nhb_neg <- pmin(nhb, 0)
    (rho_kappa * nhb_pos - nhb_neg) / denom
  }
}

# ---------------------------------------------------------------------------
# 3. Main FWAS calculation function
# ---------------------------------------------------------------------------

fwas_alpha <- function(params, method = c("numerical", "closed_form")) {
  method <- match.arg(method)

  ell_fn <- make_loss_fn(
    benefit_fn = params$benefit_fn,
    rho_kappa  = params$rho_kappa,
    h          = params$h,
    c          = params$c,
    lambda     = params$lambda
  )

  ell_bar <- .compute_ell_bar(params$mu_g, params$tau_g, ell_fn)

  if (method == "closed_form") {
    # Uses normal-g closed form; appropriate when g is well-approximated by N(mu_g, tau_g^2)
    zstar <- closed_form_zstar(
      K        = params$K,
      nu       = params$nu,
      ell_bar  = ell_bar,
      mu_tilde = params$mu_g,
      tau_tilde = params$tau_g
    )
  } else {
    res   <- .find_zstar_bisect(params$K, params$nu, params$mu_g, params$tau_g, ell_fn)
    zstar <- res$zstar
  }

  alpha_star <- if (is.na(zstar)) NA_real_ else 1 - pnorm(zstar)

  list(
    zstar       = zstar,
    alpha_star  = alpha_star,
    ell_bar     = ell_bar,
    K           = params$K,
    nu          = params$nu,
    pi          = params$pi,
    F           = params$F,
    mu_g        = params$mu_g,
    tau_g       = params$tau_g,
    rho_kappa   = params$rho_kappa,
    h_plus_c_over_lambda = params$h + params$c / params$lambda
  )
}

# ---------------------------------------------------------------------------
# 4. Apply to Van den Berghe 2001
# ---------------------------------------------------------------------------

run_vdb2001_fwas <- function(params_list) {
  lapply(params_list, function(p) {
    num_res <- fwas_alpha(p, method = "numerical")
    cf_res  <- fwas_alpha(p, method = "closed_form")
    list(numerical   = num_res,
         closed_form = cf_res,
         agree       = abs(num_res$zstar - cf_res$zstar) < 0.01)
  })
}

# Observed z-statistic from trial (independent of FWAS):
z_observed <- 2.760   # From log-RR analysis (see data_extraction.R)
p_observed <- 2 * pnorm(-z_observed)  # 0.00578

# ---------------------------------------------------------------------------
# 5. Golden test verification (from FWAS package spec)
# ---------------------------------------------------------------------------
# These tests verify our standalone implementation against known analytical values.
# Tolerance: 1e-4 on z*.

verify_golden_tests <- function(tol = 1e-4) {
  cat("=== GOLDEN TEST VERIFICATION ===\n")
  tests <- list(
    list(label="Point mass pi=0.5", pi=0.50, mu=0.5, tau=0, nu=10, zstar_true=2.50000),
    list(label="Point mass pi=0.05", pi=0.05, mu=0.5, tau=0, nu=10, zstar_true=3.08889),
    list(label="Normal g pi=0.3", pi=0.30, mu=0.3, tau=0.20, nu=8,  zstar_true=1.75531),
    list(label="Normal g pi=0.1", pi=0.10, mu=0.4, tau=0.15, nu=6,  zstar_true=2.23663),
    list(label="Normal g pi=0.6", pi=0.60, mu=0.2, tau=0.10, nu=12, zstar_true=0.96300)
  )

  # For golden tests: ell_fn = identity (ell_bar = mu_g), benefit_fn linear, h+c/lambda=1
  # ell(theta) = theta/mu for the golden test parameterisation gives ell_bar = 1
  # Simplification: use ell_fn(theta) = 1 for all theta (ell_bar = 1)
  ell_identity <- function(theta) rep(1, length(theta))

  all_pass <- TRUE
  for (tt in tests) {
    K   <- (1 - tt$pi) / tt$pi
    if (tt$tau == 0) {
      zstar_cf <- closed_form_zstar(K=K, nu=tt$nu, ell_bar=1, mu_tilde=tt$mu, tau_tilde=0)
    } else {
      zstar_cf <- closed_form_zstar(K=K, nu=tt$nu, ell_bar=1, mu_tilde=tt$mu, tau_tilde=tt$tau)
    }
    err  <- abs(zstar_cf - tt$zstar_true)
    pass <- err < tol
    if (!pass) all_pass <- FALSE
    cat(sprintf("  %-30s z*=%.5f (true=%.5f, err=%.2e) %s\n",
                tt$label, zstar_cf, tt$zstar_true, err, if (pass) "PASS" else "FAIL"))
  }
  cat(if (all_pass) "\nAll golden tests PASSED.\n" else "\nSome tests FAILED.\n")
  invisible(all_pass)
}

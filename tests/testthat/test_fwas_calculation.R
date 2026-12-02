# tests/testthat/test_fwas_calculation.R
# Unit tests for the standalone FWAS calculation module.
# Run with: testthat::test_file("tests/testthat/test_fwas_calculation.R")
# Or source the file and call test_all() for a simplified runner.

source("R/fwas_calculation.R")

# ---------------------------------------------------------------------------
# 1. GH quadrature properties
# ---------------------------------------------------------------------------

test_gh_integral_of_density <- function() {
  # integral N(x; mu, sigma^2) dx over R = 1
  # Using GH: sum w_k * 1 should = 1 (nodes are std-normal weighted)
  x <- .GH$nodes; w <- .GH$weights
  val <- sum(w)  # = integral phi(x) dx = 1
  if (abs(val - 1) > 1e-10) stop(sprintf("GH weight sum = %.6f != 1", val))
  TRUE
}

test_gh_mean <- function() {
  # E[x] = 0 under N(0,1)
  x <- .GH$nodes; w <- .GH$weights
  val <- sum(w * x)
  if (abs(val) > 1e-10) stop(sprintf("GH E[x] = %.2e != 0", val))
  TRUE
}

test_gh_variance <- function() {
  # E[x^2] = 1 under N(0,1)
  x <- .GH$nodes; w <- .GH$weights
  val <- sum(w * x^2)
  if (abs(val - 1) > 1e-8) stop(sprintf("GH E[x^2] = %.6f != 1", val))
  TRUE
}

# ---------------------------------------------------------------------------
# 2. Field equation properties
# ---------------------------------------------------------------------------

test_lambda_at_zero_nu0 <- function() {
  # With nu=0, exp(z*theta*nu - theta^2*nu^2/2)=1 for all theta,
  # so Lambda(z, nu=0) = integral ell(theta) g(theta) dtheta = ell_bar
  ell_fn <- function(theta) rep(1, length(theta))
  lam0 <- .eval_lambda(0, nu=0, mu_g=0.3, tau_g=0.2, ell_fn)
  elbar <- .compute_ell_bar(0.3, 0.2, ell_fn)
  if (abs(lam0 - elbar) > 1e-10) {
    stop(sprintf("Lambda(0,nu=0)=%.6f != ell_bar=%.6f", lam0, elbar))
  }
  TRUE
}

test_lambda_monotone <- function() {
  # For ell(theta) > 0, Lambda(z) is increasing in z
  ell_fn <- function(theta) rep(1, length(theta))
  zvals <- seq(0, 5, by=0.5)
  lams <- sapply(zvals, function(z) .eval_lambda(z, 5, 0.4, 0.2, ell_fn))
  if (!all(diff(lams) > 0)) stop("Lambda(z) is not monotone increasing")
  TRUE
}

# ---------------------------------------------------------------------------
# 3. Closed-form z* accuracy
# ---------------------------------------------------------------------------

test_golden_zstar_pi05 <- function() {
  # tau=0 case: z* = m/2 + ln(K')/m
  K <- (1-0.5)/0.5; nu <- 10; ell_bar <- 1; mu <- 0.5
  z <- closed_form_zstar(K, nu, ell_bar, mu, tau_tilde=0)
  if (abs(z - 2.5) > 1e-4) stop(sprintf("z*=%.5f, expected 2.5", z))
  TRUE
}

test_golden_zstar_pi005 <- function() {
  K <- (1-0.05)/0.05; nu <- 10; ell_bar <- 1; mu <- 0.5
  z <- closed_form_zstar(K, nu, ell_bar, mu, tau_tilde=0)
  if (abs(z - 3.08889) > 1e-3) stop(sprintf("z*=%.5f, expected ~3.089", z))
  TRUE
}

test_golden_zstar_normal_g <- function() {
  # Analytical closed-form check: K=2.333, nu=8, mu=0.3, tau=0.20
  # m=2.4, s^2=3.56, sK'=1.887*2.333=4.402, ln(sK')=1.482
  # disc=5.76+2.56*(5.76+10.552)=47.52 => z*=(-2.4+6.893)/2.56=1.755
  K <- (1-0.3)/0.3; nu <- 8; ell_bar <- 1; mu <- 0.3; tau <- 0.20
  z <- closed_form_zstar(K, nu, ell_bar, mu, tau)
  expected <- 1.755
  if (abs(z - expected) > 0.01) stop(sprintf("z*=%.5f, expected ~%.3f", z, expected))
  TRUE
}

# ---------------------------------------------------------------------------
# 4. Loss function
# ---------------------------------------------------------------------------

test_loss_fn_zero_at_threshold <- function() {
  # NHB = benefit - (h + c/lambda); at exact threshold NHB=0, ell(theta_thresh)=0
  h <- 0.005; c <- 0.01; lam <- 15
  denom <- h + c/lam
  bf <- function(theta) 0.08 * (1 - exp(-theta)) * lam
  ell_fn <- make_loss_fn(bf, rho_kappa=0.4, h=h, c=c, lambda=lam)
  # Find theta where NHB=0: p_c*(1-exp(-theta))*lam = denom
  theta_thresh <- -log(1 - denom/(0.08*lam))
  val <- ell_fn(theta_thresh)
  if (abs(val) > 1e-8) stop(sprintf("ell(theta_thresh)=%.2e != 0", val))
  TRUE
}

test_loss_fn_positive_for_benefit <- function() {
  h <- 0.005; c <- 0.01; lam <- 15
  bf <- function(theta) 0.08 * (1 - exp(-theta)) * lam
  ell_fn <- make_loss_fn(bf, rho_kappa=0.4, h=h, c=c, lambda=lam)
  # At large theta (large benefit), ell should be positive
  val <- ell_fn(1.0)
  if (val <= 0) stop(sprintf("ell(1.0)=%.4f should be positive", val))
  TRUE
}

# ---------------------------------------------------------------------------
# Runner
# ---------------------------------------------------------------------------

run_all_tests <- function() {
  tests <- list(
    "GH weight sum = 1"         = test_gh_integral_of_density,
    "GH E[x] = 0"               = test_gh_mean,
    "GH E[x^2] = 1"             = test_gh_variance,
    "Lambda(0, nu=0) = ell_bar" = test_lambda_at_zero_nu0,
    "Lambda monotone"           = test_lambda_monotone,
    "z* golden (pi=0.5, tau=0)" = test_golden_zstar_pi05,
    "z* golden (pi=0.05, tau=0)"= test_golden_zstar_pi005,
    "z* golden (normal g)"      = test_golden_zstar_normal_g,
    "loss_fn zero at threshold" = test_loss_fn_zero_at_threshold,
    "loss_fn positive"          = test_loss_fn_positive_for_benefit
  )

  passed <- 0L
  for (nm in names(tests)) {
    result <- tryCatch(tests[[nm]](), error = function(e) e)
    if (isTRUE(result)) {
      cat(sprintf("  PASS: %s\n", nm))
      passed <- passed + 1L
    } else {
      cat(sprintf("  FAIL: %s\n       %s\n", nm, conditionMessage(result)))
    }
  }
  cat(sprintf("\n%d/%d tests passed.\n", passed, length(tests)))
  invisible(passed == length(tests))
}

cat("=== FWAS CALCULATION UNIT TESTS ===\n")
run_all_tests()

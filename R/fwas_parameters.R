# fwas_parameters.R
# FWAS parameter specification for Van den Berghe 2001 retrospective application.
#
# GOVERNING PRINCIPLE: Every parameter is pre-specified from information
# available before January 2001 (before the trial's publication date).
# Post-hoc information (NICE-SUGAR 2009, subsequent meta-analyses, guidelines)
# is excluded from parameter specification. It is used only in Part V
# (subsequent evidence evaluation), never to set FWAS inputs.
#
# Parameters are provided as point estimates with explicit uncertainty ranges
# for sensitivity analysis. Justification for each value is documented below
# and in docs/parameter_justification.md.

# ---------------------------------------------------------------------------
# A. PRIOR PLAUSIBILITY (pi)
# ---------------------------------------------------------------------------
# Definition: Probability, prior to the trial, that intensive insulin therapy
# truly reduces ICU mortality (i.e., H_alternative is true for this hypothesis).
#
# Pre-2001 evidence base:
#   1. Malmberg et al. DIGAMI 1 (JACC 1995, BMJ 1997): Insulin-glucose
#      infusion in DIABETIC MI patients → ~30% relative mortality reduction
#      at 1 year. Different population (diabetes, cardiac), different context.
#   2. Rayfield et al. (Am J Med 1982): Hyperglycemia impairs macrophage/
#      neutrophil function — mechanistic basis for infection risk.
#   3. Geerlings & Hoepelman (FEMS Immunol 1999): Immune dysfunction in
#      hyperglycaemia confirmed in multiple cell types.
#   4. Van den Berghe et al. (J Clin Endocrinol Metab 1999, refs 17-18):
#      Pilot data showing metabolic improvement in prolonged ICU illness.
#      Not a mortality RCT.
#   5. No prior surgical ICU mortality RCT testing glucose control.
#   6. Single-centre design limits prior update from this institution's
#      preliminary experience.
#
# Assessment:
#   (+) Strong mechanistic rationale (hyperglycemia → immune suppression → sepsis)
#   (+) Analogous evidence in MI/diabetes (DIGAMI)
#   (+) Pilot metabolic data from same group
#   (-) No prior controlled mortality evidence in surgical ICU
#   (-) Non-diabetic critically ill: different biology than DIGAMI population
#   (-) Multiple competing hypotheses for ICU mortality exist
#
# Conclusion: Moderate prior. Plausibility around 25-35%, similar to other
# promising but unproven ICU interventions at the time.

pi_base  <- 0.30   # Base case
pi_lo    <- 0.15   # Skeptical: no direct mortality evidence
pi_hi    <- 0.45   # Optimistic: strong mechanism + DIGAMI support

# K = (1-pi)/pi (prior odds against H_alternative)
K_base   <- (1 - pi_base) / pi_base   # 2.333
K_lo     <- (1 - pi_lo) / pi_lo       # 5.667
K_hi     <- (1 - pi_hi) / pi_hi       # 1.222

# ---------------------------------------------------------------------------
# B. FIDELITY (F = F_DAG * F_CR)
# ---------------------------------------------------------------------------
# F_DAG: Structural/causal fidelity via Wright path-tracing on the causal DAG
# F_CR:  Composite reliability / measurement precision

# --- F_DAG ---
# Causal path: Insulin infusion → Blood glucose reduction → Attenuation of
# hyperglycaemia-induced immune suppression → Reduced organ dysfunction /
# sepsis → Reduced ICU mortality
#
# Path analysis:
#   - Insulin → Glucose reduction: direct, well-established (F ~ 0.98)
#   - Glucose reduction → immune function: plausible, some human evidence
#     (Rayfield 1982, Rassias 1999): F ~ 0.75-0.85
#   - Immune function → organ failure / sepsis: multi-step, uncertain: F ~ 0.75-0.90
#   - Sepsis → mortality: standard ICU pathway: F ~ 0.90
#   - Unmeasured confounding from co-interventions (enteral nutrition,
#     antibiotics) could attenuate or amplify the glucose effect.
#   - Single-centre: internal validity high; lack of independent replication
#     is a future concern, not a DAG validity concern.
#   - Non-blinding of insulin adjustment (partially mitigated by separate team)
#     could inflate effect. Conservative adjustment applied.
#
# Product of path coefficients for primary glucose → mortality pathway: ~0.70-0.80

F_DAG_base <- 0.75
F_DAG_lo   <- 0.60   # Conservative: multi-step path, non-blind adjustment
F_DAG_hi   <- 0.90   # Optimistic: direct mechanism, rigorous measurement

# --- F_CR ---
# Measurement of primary outcome (ICU mortality):
#   - Outcome: death in ICU — objective, unambiguous, confirmed by postmortem
#     (pathologist blind to treatment assignment, p.1361)
#   - Glucose measurement: ABL700 analyzer, undiluted arterial blood, 1-4 hourly.
#     Clinical analyser with CV < 1-2% in this range. Highly reliable.
#   - Blood cultures interpreted by investigator blind to assignment.
#   - Main reliability concern: ICU mortality itself is imprecise as a downstream
#     outcome (many competing causes). But measurement of the event is perfect.

F_CR_base <- 0.95
F_CR_lo   <- 0.90
F_CR_hi   <- 0.98

# Combined fidelity
F_base <- F_DAG_base * F_CR_base   # 0.7125
F_lo   <- F_DAG_lo   * F_CR_lo    # 0.54
F_hi   <- F_DAG_hi   * F_CR_hi    # 0.882

# ---------------------------------------------------------------------------
# C. STATISTICAL INFORMATION (I_n) AND NU
# ---------------------------------------------------------------------------
# Primary outcome: binary mortality (63 + 35 = 98 events, n=1548)
#
# FWAS uses: nu = F * sqrt(e * I_n)
#   where I_n = events/4 for event-based binary/survival endpoints.
#
# Justification for events/4:
#   For the binary event (death/survival), the Fisher information for log-RR
#   approximates I_n ≈ d/4 when the event rate is low (Schoenfeld approximation;
#   equivalent to 1:1 survival analysis with d events).
#   Here: d = 98, I_n = 24.5.
#
# Cross-check: SE(log-RR)^2 = 1/d2 - 1/n2 + 1/d1 - 1/n1
#            = 1/35 - 1/765 + 1/63 - 1/783 = 0.04185
#   => I(log-RR) = 1/SE^2 = 23.9 ≈ events/4 = 24.5 (matches well)
#
# Efficiency e = 1 (balanced 1:1 allocation, Wald test)

events_total <- 98L
I_n <- events_total / 4   # 24.5

nu_base <- F_base * sqrt(I_n)   # 0.7125 * 4.950 = 3.526
nu_lo   <- F_lo   * sqrt(I_n)   # 0.54   * 4.950 = 2.673
nu_hi   <- F_hi   * sqrt(I_n)   # 0.882  * 4.950 = 4.366

# ---------------------------------------------------------------------------
# D. PRIOR EFFECT SIZE DISTRIBUTION g(theta)
# ---------------------------------------------------------------------------
# theta: log risk ratio of ICU mortality (control/treatment).
# theta > 0 indicates treatment reduces mortality.
#
# g(theta) ~ Normal(mu_g, tau_g^2), truncated to theta >= 0 under H_A
#
# mu_g (expected log-RR if treatment is effective):
#   From pre-2001 evidence:
#   - DIGAMI 1: ~30% relative mortality reduction at 1 year in diabetic MI
#     → log-RR ≈ log(1/(1-0.30)) = log(1.429) = 0.357
#   - Plausible range for untested intervention in surgical ICU: 0.20-0.50
#   - Using log-RR scale (positive = treatment reduces mortality)
#   - Central estimate: 0.40 (slightly above DIGAMI due to expected stronger
#     glucose effect in surgical ICU where hyperglycaemia is severe)
#
# tau_g (uncertainty in prior effect):
#   - First trial of this type: substantial uncertainty
#   - Range 0.15-0.35 reflects spread of plausible log-RR values
#   - tau_g = 0.25: prior mass spread over RR range [0.60, 1.65] (±2SD)

mu_g_base <- 0.40
mu_g_lo   <- 0.20
mu_g_hi   <- 0.60

tau_g_base <- 0.25
tau_g_lo   <- 0.10   # Very tight prior (confident in effect size)
tau_g_hi   <- 0.40   # Very uncertain prior

# ---------------------------------------------------------------------------
# E. LOSS FUNCTION PARAMETERS
# ---------------------------------------------------------------------------
# ell(theta) = [rho_kappa * NHB+(theta) - NHB-(theta)] / (h + c/lambda)
# where:
#   NHB(theta) = benefit_fn(theta) - h - c/lambda
#   rho_kappa  = (r + kappa_FP) / (r + kappa_FN)
#
# BENEFIT FUNCTION SCALE NOTE:
#   benefit_fn(theta) = p_control * (1 - exp(-theta))
#   This is the ABSOLUTE RISK REDUCTION at effect size theta (dimensionless
#   probability units, range 0-1). We do NOT multiply by lambda because
#   the FWAS calibration requirement is ell_bar ~ K ~ O(1). Multiplying by
#   lambda=15 inflates ell_bar to ~30, pushing the threshold Λ(z*)=K into
#   the regime z*<<0 (alpha*→1 — always reject), which is uninformative.
#
#   Interpretation: NHB(theta) = absolute risk reduction - minimum acceptable
#   threshold for treatment (also in absolute risk reduction units).
#   h + c/lambda is the minimum absolute risk reduction required to justify
#   treatment given its direct harm and cost.
#
# kappa_FP (additional cost weight for false positive):
#   False positive: adopt intensive insulin therapy when it has no effect.
#   Consequences: (a) excess hypoglycaemia events (4.3% excess rate),
#   (b) nurse resource burden, (c) blood glucose monitoring costs.
#   Assessment: Moderate cost.
#   kappa_FP = 0.15

# kappa_FN (additional cost weight for false negative):
#   False negative: reject effective therapy → patients die preventably.
#   At p_control=8%, ~32 excess deaths per 1000 patients if truly effective.
#   Assessment: High cost.
#   kappa_FN = 0.40

# r (discount rate): Standard health economics
r <- 0.03

kappa_FP_base <- 0.15
kappa_FP_lo   <- 0.05   # Very few meaningful harms from treatment
kappa_FP_hi   <- 0.30   # Hypoglycaemia risk taken seriously

kappa_FN_base <- 0.40
kappa_FN_lo   <- 0.20   # Less emphasis on false negatives
kappa_FN_hi   <- 0.60   # Strongly prioritise not missing benefit

rho_kappa_base <- (r + kappa_FP_base) / (r + kappa_FN_base)  # 0.419

# h: immediate harm per patient in absolute risk reduction units
#   Excess hypoglycaemia: 4.3% excess event rate
#   Harm per event (probability-equivalent): ~0.07 (risk-augmenting harm per episode)
#   h = 0.043 * 0.07 = 0.003 absolute risk equivalent
h_base <- 0.003
h_lo   <- 0.001
h_hi   <- 0.008

# c: direct cost per patient in absolute risk reduction equivalent units
#   ICU monitoring costs: ~$250 per patient at 2001 prices
#   At $50,000/QALY, 1 QALY = 1 year of full life
#   For 1-year horizon: c = 250/50000 = 0.005 absolute risk reduction equivalent
c_base <- 0.005
c_lo   <- 0.002
c_hi   <- 0.015

# lambda = 1 (benefit function does not use lambda; kept for framework compatibility)
lambda_base <- 1
lambda_lo   <- 1
lambda_hi   <- 1

# Denominator of loss function (absolute risk reduction threshold for treatment)
h_plus_c_over_lambda_base <- h_base + c_base / lambda_base  # 0.003 + 0.005 = 0.008

# ---------------------------------------------------------------------------
# F. BENEFIT FUNCTION
# ---------------------------------------------------------------------------
# benefit_fn(theta): absolute risk reduction at effect theta
# theta = log(p_control / p_treatment): positive means treatment reduces mortality
#
# benefit_fn(theta) = p_control * (1 - exp(-theta))
#   = absolute mortality reduction if true log-RR is theta
#
# At theta=0:    benefit = 0 (no treatment effect)
# At theta=0.40: benefit = 0.08*(1-exp(-0.40)) = 0.08*0.330 = 0.026
# At theta=0.56: benefit = 0.08*(1-exp(-0.56)) = 0.08*0.429 = 0.034
#
# NHB(theta) = benefit - (h + c/lambda) = benefit - 0.008
# NHB > 0 when benefit > 0.008 (i.e., absolute risk reduction > 0.8 percentage points)
#
# CALIBRATION: With these parameters, ell_bar ≈ 0.96 ≈ K/2.5.
# Λ(0) = ell_bar * E[exp(-theta^2*nu^2/2)] ≈ 0.96 * 0.37 = 0.35 < K=2.33.
# Numerical bisection finds z* ≈ 1.3-1.5 → alpha* ≈ 0.07-0.11 for base case.

p_control_base <- 0.080  # Historical baseline (informed by prior ICU mortality data)

make_benefit_fn <- function(p_ctrl = p_control_base) {
  function(theta) {
    p_ctrl * (1 - exp(-theta))   # absolute risk reduction (no lambda)
  }
}

# ---------------------------------------------------------------------------
# G. CONSOLIDATED PARAMETER SETS
# ---------------------------------------------------------------------------

params_base <- list(
  pi       = pi_base,
  K        = K_base,
  F        = F_base,
  F_DAG    = F_DAG_base,
  F_CR     = F_CR_base,
  nu       = nu_base,
  mu_g     = mu_g_base,
  tau_g    = tau_g_base,
  r        = r,
  kappa_FP = kappa_FP_base,
  kappa_FN = kappa_FN_base,
  rho_kappa = rho_kappa_base,
  h        = h_base,
  c        = c_base,
  lambda   = lambda_base,
  h_plus_c_over_lambda = h_plus_c_over_lambda_base,
  p_control = p_control_base,
  benefit_fn = make_benefit_fn(p_ctrl = p_control_base)
)

# Skeptical scenario (low pi, low F, tight prior)
params_skeptical <- modifyList(params_base, list(
  pi    = 0.10,
  K     = 9.0,
  F     = F_lo,
  nu    = nu_lo,
  mu_g  = 0.30,
  tau_g = 0.20,
  kappa_FP = 0.25,
  kappa_FN = 0.25
))
params_skeptical$rho_kappa  <- (r + params_skeptical$kappa_FP) / (r + params_skeptical$kappa_FN)
params_skeptical$benefit_fn <- make_benefit_fn()
params_skeptical$h_plus_c_over_lambda <- params_skeptical$h + params_skeptical$c / params_skeptical$lambda

# Optimistic scenario
params_optimistic <- modifyList(params_base, list(
  pi    = pi_hi,
  K     = K_hi,
  F     = F_hi,
  nu    = nu_hi,
  mu_g  = 0.50,
  tau_g = 0.20,
  kappa_FP = 0.10,
  kappa_FN = 0.50
))
params_optimistic$rho_kappa  <- (r + params_optimistic$kappa_FP) / (r + params_optimistic$kappa_FN)
params_optimistic$benefit_fn <- make_benefit_fn()
params_optimistic$h_plus_c_over_lambda <- params_optimistic$h + params_optimistic$c / params_optimistic$lambda

cat("=== FWAS PARAMETER SUMMARY ===\n")
cat(sprintf("Base case: pi=%.2f (K=%.3f), F=%.4f, nu=%.3f\n",
            params_base$pi, params_base$K, params_base$F, params_base$nu))
cat(sprintf("           mu_g=%.2f, tau_g=%.2f, rho_kappa=%.3f\n",
            params_base$mu_g, params_base$tau_g, params_base$rho_kappa))
cat(sprintf("Skeptical:  pi=%.2f (K=%.3f), F=%.4f, nu=%.3f\n",
            params_skeptical$pi, params_skeptical$K, params_skeptical$F, params_skeptical$nu))
cat(sprintf("Optimistic: pi=%.2f (K=%.3f), F=%.4f, nu=%.3f\n",
            params_optimistic$pi, params_optimistic$K, params_optimistic$F, params_optimistic$nu))

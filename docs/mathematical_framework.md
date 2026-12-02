# Mathematical Framework: FWAS Field Equation

## 1. The Core Problem

Standard frequentist hypothesis testing (p < α) treats α = 0.05 as a universal constant, independent of:
- Prior probability that the null is false (prior plausibility)
- Quality and relevance of the study design (fidelity)
- Asymmetric consequences of false positive vs. false negative errors

Fidelity-Weighted Adaptive Stringency (FWAS; Murtaza 2026) replaces the fixed threshold with one derived from first principles.

## 2. The FWAS Field Equation

The evidential field Λ(z) aggregates information across the effect size distribution:

$$\Lambda(z) = \int \ell(\theta) \cdot \exp\!\left(z\theta\nu - \frac{\theta^2\nu^2}{2}\right) g(\theta) \, d\theta$$

where:
- z = observed test statistic (z-score)
- θ = true effect size (log risk ratio for binary outcomes)
- ν = fidelity-adjusted information: ν = F · √(e · I_n)
- ℓ(θ) = loss function (bounded net health benefit)
- g(θ) = prior distribution over θ under H_A

### 2.1 Threshold Determination

The FWAS threshold z* satisfies:

$$\Lambda(z^*) = K \quad \text{where} \quad K = \frac{1-\pi}{\pi}$$

Here K is the prior odds against H_A, and π is the prior plausibility.

The adaptive significance level is:

$$\alpha^* = 1 - \Phi(z^*)$$

## 3. Parameter Definitions

### 3.1 Prior Plausibility (π)

π = P(H_A is true), the probability that the intervention truly works, assessed from pre-trial evidence.

**Not a subjective Bayesian prior in the conventional sense**: it must be pre-specified from the available evidence base, documented before looking at trial results, and reflects the consensus of mechanistic reasoning, analogous evidence, and biological plausibility.

For Van den Berghe 2001: π_base = 0.30, reflecting strong mechanistic rationale (hyperglycaemia-induced immune suppression) but no prior controlled mortality evidence in surgical ICU.

### 3.2 Fidelity (F)

F = F_DAG × F_CR captures how well the trial actually measures the causal effect of interest.

**F_DAG (causal fidelity):** The correlation between the intervention assignment and the true causal effect, computed via Wright path-tracing on the causal directed acyclic graph (DAG). For the insulin therapy pathway:

Insulin → Glucose reduction → Immune restoration → Reduced organ failure → Reduced mortality

F_DAG ≈ 0.75 (product of path coefficients, reduced for non-blinding and co-intervention confounding).

**F_CR (composite reliability):** Measurement precision of outcomes and exposure. For ICU mortality (objective event) and arterial glucose monitoring (CV < 2%), F_CR ≈ 0.95.

### 3.3 Statistical Information (I_n)

For binary event (mortality) endpoints:

$$I_n = \frac{d}{4}$$

where d = total events (deaths). This follows from the Schoenfeld approximation; the Fisher information for the log risk ratio is approximately d/4 when event rates are low.

**Cross-check for Van den Berghe 2001:**
- d = 98 events, I_n = 24.5
- Empirical: 1/SE(log-RR)² = 1/0.04185 = 23.9 ≈ 24.5 ✓

The fidelity-adjusted information is then:

$$\nu = F \cdot \sqrt{e \cdot I_n}$$

where e = 1 for balanced allocation (Wald test).

### 3.4 Loss Function ℓ(θ)

$$\ell(\theta) = \frac{\rho_\kappa \cdot \text{NHB}^+(\theta) - \text{NHB}^-(\theta)}{h + c/\lambda}$$

where:
- NHB(θ) = benefit_fn(θ) - (h + c/λ)
- NHB⁺(θ) = max(0, NHB(θ))
- NHB⁻(θ) = min(0, NHB(θ))
- ρ_κ = (r + κ_FP) / (r + κ_FN): asymmetric cost ratio
- h = immediate harm per patient
- c/λ = amortised cost (cost c, life-years λ)

**For intensive insulin therapy:**

$$\text{benefit\_fn}(\theta) = p_{\text{control}} \cdot (1 - e^{-\theta}) \cdot \lambda$$

This is the expected life-years gained per patient under effect size θ, when baseline mortality is p_control and surviving patients gain λ life-years.

### 3.5 K = Prior Odds

$$K = \frac{1-\pi}{\pi}$$

Higher K = more skeptical prior = higher threshold z* = smaller α*.

**Important:** K does not encode costs. Costs enter through ρ_κ in the loss function. K encodes only the prior plausibility of the hypothesis.

## 4. Closed-Form Solution (Normal g)

When g(θ) ~ N(μ_g, τ_g²), z* has the closed form (Murtaza 2026, Proposition 3):

$$z^* = \frac{-m + \sqrt{m^2 + (s^2-1)\left[m^2 + 2s^2 \ln(sK')\right]}}{s^2 - 1}$$

where:
- m = μ̃ · ν  (prior mean scaled by ν)
- s² = 1 + ν² τ̃²  (variance inflation from prior uncertainty)
- K' = K / ℓ̄  (adjusted threshold, where ℓ̄ = ∫ℓ(θ)g(θ)dθ)
- μ̃, τ̃ are the effective location and scale parameters of g

**Degenerate case** (τ → 0, point mass at μ): L'Hôpital's rule gives:

$$z^* = \frac{m}{2} + \frac{\ln K'}{m}$$

## 5. Numerical Implementation

For non-normal g or complex ℓ(θ), we use 40-point Gauss-Hermite quadrature (probabilist's convention):

$$\int f(x)\phi(x)\,dx \approx \sum_{k=1}^{40} w_k f(x_k)$$

where x_k are nodes and w_k are weights of the standard normal distribution (computed via Golub-Welsch eigendecomposition of the Jacobi matrix).

**Change of variables:** For g ~ N(μ_g, τ_g²):
$$\theta_k = \mu_g + \tau_g \cdot x_k \quad \text{(probabilist's convention, NOT } \mu + \tau\sqrt{2}\,x_k\text{)}$$

## 6. Van den Berghe 2001: Key Quantities

| Quantity | Value | Source |
|----------|-------|--------|
| Test statistic Z | 2.760 | log-RR analysis |
| p-value (two-sided) | 0.00578 | 2Φ(-2.760) |
| ν (base) | 3.526 | F·√(d/4) = 0.7125·√24.5 |
| K (base) | 2.333 | (1−0.30)/0.30 |
| α* (numerical, base) | ~0.07–0.11 | Λ(z*)=K |
| α* (skeptical) | ~0.003–0.005 | K=9, ν=2.673 |

## 7. References

- Van den Berghe G et al. (2001) *Intensive Insulin Therapy in Critically Ill Patients.* N Engl J Med 345:1359–1367.
- Murtaza A. (2026) *Fidelity-Weighted Adaptive Stringency.* (FWAS package, R/CRAN.)
- Schoenfeld D. (1981) *The Asymptotic Properties of Nonparametric Tests for Comparing Survival Distributions.* Biometrika 68:316–319.
- Wright S. (1934) *The Method of Path Coefficients.* Ann Math Stat 5:161–215.

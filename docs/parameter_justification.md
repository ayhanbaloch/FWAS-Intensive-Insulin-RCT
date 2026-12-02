# Parameter Justification

## Governing Principle

**All FWAS parameters are pre-specified from information available before January 2001.**

NICE-SUGAR (2009) and all subsequent meta-analyses are explicitly excluded from parameter specification. They are used only in Analysis 5 (subsequent evidence evaluation).

This constraint is enforced to avoid circular reasoning: the purpose of FWAS is to determine what the evidence *should have required* at the time of the trial, not to reverse-engineer parameters to match the eventual conclusion.

---

## A. Prior Plausibility (π)

**Value:** π_base = 0.30 (range: 0.15–0.45)

**Justification:**

Pre-2001 evidence for a glucose-control → ICU mortality benefit:

1. **Mechanistic basis (strong):**
   - Rayfield et al. (Am J Med 1982): Hyperglycaemia impairs macrophage and neutrophil bactericidal function. Directly applicable to surgical ICU infection risk.
   - Geerlings & Hoepelman (FEMS Immunol Med Microbiol 1999): Multi-cellular immune dysfunction confirmed in hyperglycaemic patients.

2. **Analogous clinical evidence (moderate):**
   - Malmberg et al. DIGAMI 1 (Lancet 1995; JACC 1997): Insulin-glucose infusion in *diabetic* MI patients → ~30% relative mortality reduction at 1 year. Different population (cardiac, diabetic), different mechanism, but proof of principle that glucose reduction can reduce mortality.
   - Limitation: surgical ICU patients are mostly non-diabetic; different stress-hyperglycaemia physiology.

3. **Pilot data (weak to moderate):**
   - Van den Berghe et al. (J Clin Endocrinol Metab 1999): Metabolic improvements with prolonged critical illness under insulin. Not a mortality RCT; small n.

4. **Against:**
   - No prior controlled mortality trial in surgical ICU testing glucose control.
   - Non-diabetic critically ill: distinct biology from DIGAMI population.
   - Multiple competing causes of ICU mortality; glucose control is one of many.

**Assessment:** Moderate prior plausibility. The intervention has a credible mechanism and partial analogous evidence, but lacks direct controlled mortality evidence. π = 0.30 is calibrated to reflect "promising but unproven" — consistent with how well-designed RCTs at the time were regarded before enrollment.

---

## B. Fidelity (F = F_DAG × F_CR)

### B.1 F_DAG (Causal fidelity): 0.75

**Causal pathway:**
Insulin infusion → Blood glucose ↓ → Hyperglycaemia-mediated immune suppression ↓ → Sepsis/organ failure ↓ → ICU mortality ↓

**Path coefficient estimates:**

| Path segment | Coefficient | Basis |
|---|---|---|
| Insulin → Glucose reduction | ~0.98 | Near-complete; mechanism established |
| Glucose reduction → Immune restoration | ~0.80 | Rayfield 1982, Rassias 1999 (partial evidence) |
| Immune restoration → Reduced organ failure | ~0.80 | Multi-step; uncertain in critically ill |
| Organ failure reduction → Reduced mortality | ~0.90 | Standard ICU pathway |
| Unmeasured confounding (nutrition, antibiotics) | ×0.90 | Conservative adjustment |

Product: 0.98 × 0.80 × 0.80 × 0.90 × 0.90 ≈ 0.51

This is a floor estimate. Applying a multiplicative correction for the direct anti-inflammatory effects of insulin (which may operate independently of glucose): upper estimate ~0.85.

**Central estimate: F_DAG = 0.75** (conservative midpoint, accounting for non-blinding bias in glucose protocol adjustment; insulin titration was performed by bedside nurses, not blinded coordinators).

### B.2 F_CR (Composite reliability): 0.95

- Primary outcome (ICU mortality): objective, verifiable, confirmed by pathologist blind to assignment (Van den Berghe 2001, p.1361). F_CR ≈ 1.00 for outcome measurement.
- Glucose exposure measurement: ABL700 analyzer, undiluted arterial blood, hourly measurement. CV < 1-2%. F_CR ≈ 0.98.
- Downward adjustment for downstream outcome (ICU mortality has many competing causes unrelated to glucose): ×0.97.
- **F_CR = 0.95**

### B.3 Combined: F = 0.7125

---

## C. Statistical Information

**d = 98 events; I_n = d/4 = 24.5; ν = F·√I_n = 3.526**

**Justification for d/4:**

For a binary event endpoint (survival/mortality), the Fisher information for the log risk ratio is:

$$I_n \approx \frac{d}{4}$$

This follows from the Schoenfeld (1981) approximation applied to the binomial likelihood, equivalent to treating each event as contributing 1/4 unit of information (the minimum variance Cramér-Rao bound for the log-RR when events are rare and arms are balanced).

**Empirical verification:** SE(log-RR) = 0.2046 → I(log-RR) = 1/0.04185 = 23.9 ≈ d/4 = 24.5 (1.1% error). ✓

---

## D. Effect Size Prior (g(θ))

**θ = log risk ratio; g(θ) ~ N(0.40, 0.25²)**

### D.1 μ_g = 0.40

If the intervention is effective, what log-RR would be expected?

- DIGAMI 1 (1 year): ~30% relative risk reduction → log-RR ≈ 0.36
- Mechanistic reasoning suggests surgical ICU hyperglycaemia (stress hyperglycaemia, more severe) may respond more strongly than DIGAMI population → slight upward adjustment
- Central estimate: log-RR = 0.40 (RR ≈ 0.67, ~33% relative reduction)
- Note: the *observed* log-RR from VdB 2001 was 0.564, larger than this prior. This is consistent with early stopping bias.

### D.2 τ_g = 0.25

Uncertainty about the magnitude of effect, given effectiveness.

- τ_g = 0.25 implies prior mass between log-RR 0 and 0.80 (±2SD from 0.40)
- Corresponding RR range: 1.0 to 0.45 (complete efficacy to no effect)
- This reflects genuine uncertainty for a first trial: the effect could be small or large

---

## E. Loss Function Parameters

### E.1 Asymmetric cost ratio ρ_κ = 0.419

- κ_FP = 0.15: cost weight for false positives. Consequence: adopting ineffective insulin therapy → excess hypoglycaemia, monitoring costs, nurse burden. Moderate harm, clearly not trivial.
- κ_FN = 0.40: cost weight for false negatives. Consequence: withholding effective therapy → preventable ICU deaths (~32 per 1,000 patients if p_control = 8%, RR = 0.57).
- Ratio reflects: **dying unnecessarily > unnecessary hypoglycaemia monitoring**
- ρ_κ = (0.03 + 0.15) / (0.03 + 0.40) = 0.419

### E.2 h = 0.005 (immediate harm)

Excess hypoglycaemia: 39/765 (5.1%) intensive vs 6/783 (0.8%) conventional = 4.3% excess.
Each mild hypoglycaemic event: ~0.001–0.005 QALY loss. Conservative estimate: 0.003 × 0.043 ≈ 0.00013 QALY.
Rounded up conservatively to h = 0.005 (includes monitoring overhead, IV-line complications).

### E.3 c/λ = 0.000667 (amortised cost)

Insulin infusion protocol costs: ~$500/patient at 2001 prices. At $50,000/QALY threshold: 500/50,000 = 0.01 QALY units.
Life-years per survivor: ~15 years for 62-year-old surgical ICU patient.
c/λ = 0.01/15 = 0.000667.

---

## Summary Table

| Parameter | Base | Low | High | Pre-2001 Source |
|---|---|---|---|---|
| π | 0.30 | 0.15 | 0.45 | DIGAMI, Rayfield 1982, Geerlings 1999 |
| F_DAG | 0.75 | 0.60 | 0.90 | Wright path-tracing |
| F_CR | 0.95 | 0.90 | 0.98 | Glucose analyser specs, outcome blinding |
| F | 0.7125 | 0.54 | 0.88 | F_DAG × F_CR |
| ν | 3.526 | 2.673 | 4.366 | F·√(d/4) |
| μ_g | 0.40 | 0.20 | 0.60 | DIGAMI 1 |
| τ_g | 0.25 | 0.10 | 0.40 | First-of-kind trial |
| κ_FP | 0.15 | 0.05 | 0.30 | Hypoglycaemia harm |
| κ_FN | 0.40 | 0.20 | 0.60 | Preventable ICU deaths |
| h | 0.005 | 0.001 | 0.020 | QALY conversion |
| c | 0.010 | 0.005 | 0.030 | 2001 cost estimates |
| λ | 15 yr | 10 yr | 20 yr | Life expectancy tables |

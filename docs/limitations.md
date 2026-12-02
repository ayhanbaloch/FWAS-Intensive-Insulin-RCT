# Limitations and Methodological Caveats

## 1. Retrospective Application

This analysis applies FWAS *retrospectively* to a completed trial. While parameter values are drawn exclusively from pre-2001 evidence, the act of choosing which parameters to vary in sensitivity analysis was informed by knowledge of the subsequent literature (NICE-SUGAR 2009). A truly prospective FWAS application would pre-register all parameters before unblinding.

**Mitigation:** Base case parameters are justified from first principles using only pre-2001 sources. Sensitivity ranges are symmetric around the base case and cover the full plausible range, not specifically chosen to bracket either outcome.

## 2. Parameter Uncertainty

FWAS α* is sensitive to π and F, neither of which is directly observable. The Monte Carlo analysis propagates uncertainty through realistic prior distributions, but the distributions themselves reflect judgment.

**Key concern:** The choice π = 0.30 vs π = 0.10 is the single largest determinant of whether FWAS agrees with or contradicts the conventional decision. If the community at the time had assigned π = 0.10, FWAS would have demanded a stricter threshold and the trial would not have cleared it.

## 3. F_DAG Estimation

Wright path-tracing requires causal path coefficients that must be estimated subjectively. The 0.75 base estimate could reasonably range from 0.55 to 0.90. This range maps directly to the two-way sensitivity analysis (Figure 3), which shows that outcomes change materially across this range.

**Limitation of path-tracing:** We assumed independence of path segments, but unmeasured confounding (enteral nutrition changes, antibiotic patterns) may create non-linear interactions along the path.

## 4. Information Metric (d/4)

The I_n = d/4 approximation is derived under the assumption of rare events and balanced arms. With d = 98 and modest event rates (4.6–8.0%), this approximation is accurate. However, the approximation breaks down for endpoints with high event rates (>30%) or severe arm imbalance.

## 5. Benefit Function Form

We model NHB as: p_control × (1 − exp(−θ)) × λ. This assumes:
- Constant baseline mortality (p_control = 8%): reasonable for this population at this time.
- Life-years proportional to mortality reduction: a simplification that ignores long-term functional outcomes.
- λ = 15 years: a population average that obscures individual variation.

A more precise model would use individual patient-level life expectancy and account for post-ICU morbidity.

## 6. Sequential Analysis

The trial was stopped early at the 4th interim analysis. Early stopping on efficacy is known to systematically overestimate the true treatment effect (Pocock 1992; Montori 2005). The estimated ~20–40% inflation in effect size means:
- The true log-RR is likely smaller than the observed 0.564.
- Our prior μ_g = 0.40 is actually *closer* to the true effect than the observed estimate.
- Under the true effect, FWAS with ν = 3.526 would have been closer to the rejection boundary.

This does not change the threshold calculation (which uses ν, not the observed z), but it means the observed Z = 2.76 is an overestimate of the true signal.

## 7. Single-Centre Design

The Van den Berghe 2001 trial was conducted at a single centre (Katholieke Universiteit Leuven). Single-centre trials are known to have larger effect sizes than multi-centre trials (IntHout 2015). This is captured indirectly through F_DAG (non-blinding, local protocol effects), but not fully accounted for.

## 8. Loss Function Symmetry

The rho_kappa parameter introduces asymmetric weighting. The choice κ_FN > κ_FP reflects the judgment that false negatives (preventable deaths) are worse than false positives (unnecessary monitoring). This is a value judgment that reasonable clinicians may make differently. A pure symmetric loss (κ_FP = κ_FN) would shift α* closer to the conventional threshold.

## 9. Historical Information Set

We strictly excluded NICE-SUGAR from parameter specification. This discipline is essential for the analysis to be non-circular. However, it creates an asymmetry: the analysis is explicitly constructed to answer "what would FWAS have concluded in January 2001?" — not "what should we conclude today?"

The subsequent evidence section (Analysis 5) addresses the post-2001 picture but cannot be integrated into the main FWAS calculation without violating the pre-specification principle.

## 10. No Individual Patient Data

This analysis uses published summary statistics. Had individual patient data been available, we could have:
- Estimated I_n more precisely (without the d/4 approximation)
- Incorporated survival time rather than binary mortality
- Modelled treatment heterogeneity across patient subgroups

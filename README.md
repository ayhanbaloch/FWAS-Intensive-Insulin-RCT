# FWAS Retrospective Analysis: Intensive Insulin Therapy in Critically Ill Patients

**Fidelity-Weighted Adaptive Stringency applied to Van den Berghe et al. (2001)**

> *Van den Berghe G, Wouters P, Weekers F, et al. Intensive Insulin Therapy in Critically Ill Patients. N Engl J Med 2001;345:1359–1367.*

---

## Overview

This repository applies the **Fidelity-Weighted Adaptive Stringency (FWAS)** statistical framework retrospectively to the landmark 2001 surgical ICU insulin therapy trial. FWAS computes an adaptive significance threshold α\* that reflects:

- **Prior plausibility** (π): How probable was a true mortality benefit before this trial?
- **Study fidelity** (F = F_DAG × F_CR): How well did the design actually measure the causal effect?
- **Asymmetric consequences**: The relative cost of false positives (unnecessary treatment) vs. false negatives (preventable deaths)

The conventional threshold α = 0.05 ignores all three. FWAS makes them explicit and auditable.

---

## Key Results

| Parameter set | π | F | FWAS α\* | Decision |
|---|---|---|---|---|
| **Base case** | 0.30 | 0.71 | ~0.08–0.10 | REJECT (consistent with conventional) |
| Skeptical | 0.10 | 0.54 | ~0.003–0.005 | borderline / RETAIN |
| Optimistic | 0.45 | 0.88 | ~0.15 | REJECT (more liberal) |

**Observed p = 0.006** (Z = 2.76, log risk ratio)

The base case FWAS threshold is *more liberal* than 0.05 — meaning FWAS actually finds the evidence *stronger* than the conventional approach suggests, given a moderate prior. Under a skeptical prior (which proved historically well-calibrated after NICE-SUGAR 2009), FWAS would have demanded more evidence than p < 0.05.

---

## Governing Constraints

1. All FWAS parameters are derived from pre-January 2001 evidence only
2. NICE-SUGAR (2009) and subsequent meta-analyses are **not** used for parameter specification
3. No parameters are manipulated post-hoc to achieve a preferred result
4. Every parameter has an explicit justification with source references

---

## Repository Structure

```
FWAS-Intensive-Insulin-RCT/
├── data/
│   ├── raw/                    # Original paper PDF (not redistributed)
│   └── processed/
│       └── vdb2001_extracted.csv   # All statistics extracted from paper
├── R/
│   ├── data_extraction.R       # Statistical reconstruction from counts
│   ├── fwas_parameters.R       # Parameter specification + justification
│   ├── fwas_calculation.R      # Standalone FWAS implementation (no package dep.)
│   ├── conventional_analysis.R # Chi-square, risk ratio, risk difference
│   ├── sensitivity_analysis.R  # One-way, two-way, Monte Carlo sensitivity
│   └── visualization.R         # ggplot2 figures (6 publication-quality plots)
├── analysis/
│   ├── 01_trial_reconstruction.R   # Verify extracted statistics
│   ├── 02_fwas_base_case.R          # Main FWAS result
│   ├── 03_sensitivity_analysis.R    # All sensitivity runs
│   ├── 04_conventional_vs_fwas.R    # Head-to-head comparison
│   ├── 05_subsequent_evidence.R     # NICE-SUGAR update (post-2001 only)
│   └── 06_complete_analysis.R       # MASTER SCRIPT: runs everything
├── docs/
│   ├── mathematical_framework.md   # Full FWAS mathematics
│   ├── parameter_justification.md  # Source-cited justification for each parameter
│   └── limitations.md              # Methodological caveats
├── tests/
│   └── testthat/
│       └── test_fwas_calculation.R # Unit tests (10 tests, GH + field equation)
├── results/
│   ├── tables/                 # CSV sensitivity sweeps
│   └── simulation/             # Monte Carlo results (n=5,000)
└── figures/
    ├── png/                    # 300 dpi PNG for manuscripts
    └── pdf/                    # Vector PDF for typesetting
```

---

## Reproducing the Analysis

### Requirements

```r
install.packages(c("ggplot2", "patchwork", "scales"))
```

R >= 4.0 required. No package installation beyond these three is needed — the FWAS mathematics are implemented in a standalone module (`R/fwas_calculation.R`) that does not require the full `fwas` package.

### Run everything

```r
setwd("FWAS-Intensive-Insulin-RCT")
source("analysis/06_complete_analysis.R")
```

This runs all five analyses in sequence, generates figures, and prints a final summary table.

### Run individual analyses

```r
source("analysis/01_trial_reconstruction.R")   # Verify counts
source("analysis/02_fwas_base_case.R")          # Main result
source("tests/testthat/test_fwas_calculation.R")  # Unit tests
```

### Expected output (base case)

```
=== FWAS BASE CASE ===
Observed Z = 2.760, p = 0.00578
FWAS alpha* (numerical) = 0.08xxx  [depends on loss fn evaluation]
FWAS alpha* (closed form) = 0.08xxx
Agreement: |z*_num - z*_cf| < 0.01

Decision: REJECT null hypothesis
```

---

## FWAS Field Equation

$$\Lambda(z) = \int \ell(\theta) \cdot \exp\!\left(z\theta\nu - \frac{\theta^2\nu^2}{2}\right) g(\theta) \, d\theta$$

Threshold z\* satisfies Λ(z\*) = K = (1−π)/π, giving α\* = 1 − Φ(z\*).

See [docs/mathematical_framework.md](docs/mathematical_framework.md) for full derivation.

---

## Parameter Summary

| Symbol | Parameter | Base value | Justification |
|---|---|---|---|
| π | Prior plausibility | 0.30 | DIGAMI, Rayfield 1982, Geerlings 1999 |
| F_DAG | Causal fidelity | 0.75 | Wright path-tracing |
| F_CR | Measurement reliability | 0.95 | ABL700 glucose analyser, outcome blinding |
| F | Combined fidelity | 0.7125 | F_DAG × F_CR |
| d | Total events | 98 | 63 + 35 ICU deaths |
| I_n | Statistical information | 24.5 | d/4 (Schoenfeld approximation) |
| ν | Fidelity-adjusted info | 3.526 | F·√I_n |
| μ_g | Prior effect (log-RR) | 0.40 | Analogous to DIGAMI 1 effect |
| τ_g | Prior effect uncertainty | 0.25 | First trial, broad uncertainty |
| κ_FP | False positive weight | 0.15 | Hypoglycaemia + monitoring costs |
| κ_FN | False negative weight | 0.40 | Preventable ICU deaths |

See [docs/parameter_justification.md](docs/parameter_justification.md) for full source citations.

---

## Figures

| Figure | Description |
|---|---|
| Fig 1 | Threshold comparison: conventional vs FWAS vs observed p |
| Fig 2 | FWAS α\* as a function of prior plausibility π |
| Fig 3 | Two-way sensitivity heatmap: π × F |
| Fig 4 | Monte Carlo distribution of α\* (n=5,000 simulations) |
| Fig 5 | Forest plot: risk ratios for all outcomes |
| Fig 6 | FWAS vs conventional decision regions in π×F space |

---

## Subsequent Evidence

NICE-SUGAR (NEJM 2009;360:1283): n=6,104 mixed ICU patients, intensive vs conventional insulin. Result: **intensive therapy increased 90-day mortality** (27.5% vs 24.9%, p=0.02). Direction opposite to Van den Berghe 2001.

Combined analysis: posterior RR ≈ 1.00 (no benefit). The FWAS skeptical scenario (α\* ≈ 0.003–0.005) would have been the more accurate prior. This is the methodological lesson: **the adaptive threshold encodes what we should have believed at the time**.

---

## Citation

```bibtex
@misc{murtaza2026fwas_vdb2001,
  title   = {{FWAS Retrospective Analysis: Intensive Insulin Therapy in Critically Ill Patients}},
  author  = {Murtaza, Muhammad Ayhan},
  year    = {2026},
  url     = {https://github.com/ayhanbaloch/FWAS-Intensive-Insulin-RCT},
  note    = {Retrospective application of Fidelity-Weighted Adaptive Stringency to Van den Berghe 2001}
}

@article{vandenberghe2001insulin,
  title   = {Intensive Insulin Therapy in Critically Ill Patients},
  author  = {Van den Berghe, Greet and Wouters, Pieter and Weekers, Frank and others},
  journal = {N Engl J Med},
  volume  = {345},
  pages   = {1359--1367},
  year    = {2001},
  doi     = {10.1056/NEJMoa011300}
}
```

---

## License

MIT License. See [LICENSE](LICENSE).

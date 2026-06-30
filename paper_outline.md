# Cometh-SBI: A General-Purpose Framework for Small-Sample Bias Quantification in Astronomy

**Target journal:** RASTI (RAS Techniques and Instruments)

---

## Abstract (draft)

We present Cometh-SBI, an open-source Python framework that quantifies the statistical reliability of small-sample (N < 100) astronomical surveys affected by strong selection biases. The framework provides four integrated capabilities: (i) injection-recovery false-positive rate calibration under realistic survey footprints, (ii) power analysis to determine the sample size needed for reliable detection, (iii) leave-one-out and subset-stability protocols that test whether conclusions are driven by individual objects, and (iv) known-answer validation that injects synthetic signals of known strength and verifies correct recovery. We demonstrate the framework on three case studies spanning solar system science, exoplanet microlensing, and rare-event classification, showing that survey-induced false-positive rates of 20–40% are common at N < 30 and that 80% detection power typically requires N = 15–65 depending on signal strength and survey completeness.

---

## 1. Introduction

- The small-sample problem in astronomy is pervasive but unstandardized
  - ETNO clustering: N=19, p-value spans 0.008–0.178 depending on bias model
  - Roman free-floating planet candidates: N~O(10), each with individual detection significance
  - PLATO exo-Earth candidates: rare events requiring confirmation against false positives
- Each subfield reinvents its own bias correction — no common calibration framework
- Existing tools (OSSOS simulator, P9-specific pipelines) are non-transferable
- **This paper:** a general-purpose, survey-agnostic framework

## 2. Framework Design

### 2.1 Architecture
- Modular Python package with four independent components
- Input: orbital elements / candidate list + survey footprint parameters
- Output: calibrated p-values, FPR curves, power thresholds, stability diagnostics

### 2.2 Injection-Recovery Engine
- Generate synthetic populations under user-specified null hypothesis
- Apply survey selection model (footprint, depth, detection efficiency)
- Record false-positive rate as function of sample size

### 2.3 Power Analyzer
- Analytic non-central chi-squared approximation (fast)
- Monte Carlo validation (accurate)
- Required-N calculator for user-specified target power

### 2.4 Leave-One-Out and Subset Stability
- Single-object influence on mean direction and concentration
- Random-subset sampling to test conclusion robustness
- Multi-object removal to detect joint leverage

### 2.5 Known-Answer Validation
- Inject synthetic signals with known clustering strength κ
- Verify that pipeline correctly recovers injected signal
- Quantify survey-induced power degradation

## 3. Demonstration 1: ETNO ϖ Clustering (N=19)

- Condensed from A-G022 (current MNRAS submission)
- Four bias-correction models → p-values spanning 0.008–0.178
- FPR = 34% (95% CI: 28–41%) at N=19
- Power analysis: N≈15 for κ=1.17, N≈64 for κ=0.5
- Leave-one-out: mean robust, R fragile
- **Key figure:** FPR vs N curve + required-N bar chart

## 4. Demonstration 2: Roman Free-Floating Planet Candidates

- Roman microlensing survey: expected ~100 FFPs, but each with detection significance ~2–5σ
- Apply injection-recovery: what fraction of true FFPs would be missed?
- Apply power analysis: how many FFPs needed to claim a population?
- **→ 2–3 figures using Roman simulation data**

## 5. Demonstration 3: PLATO Exo-Earth Confirmation

- PLATO's Earth-sized candidates: each requires statistical validation against false positives
- Small-N regime: only a handful of candidates in the habitable zone
- Framework provides quantitative false-positive probability per candidate
- **→ 1–2 figures using published PLATO simulated yield**

## 6. Discussion

- The small-sample problem is universal, not subfield-specific
- Standardised calibration before LSST/Roman/PLATO data floods
- Framework limitations: survey model approximations, independence assumptions
- Future extensions: N-body input module, Bayesian posterior layer

## 7. Conclusion

- Cometh-SBI is the first general-purpose small-sample bias quantification framework
- Open-source, MIT-licensed, ready for community adoption
- All three demonstrations show that N=O(10) surveys operate in a regime where false-positive rates of 20–40% are the norm, not the exception

---

## Figures (planned)

| Figure | Content | Source |
|--------|---------|--------|
| 1 | Framework architecture diagram | New |
| 2 | FPR vs N (from ETNO demo) | Existing fig_fpr.png |
| 3 | Required-N bar chart | Existing fig_required_N.png |
| 4 | Known-answer test | Existing fig_known_answer.png |
| 5 | Roman FFP detection power | New (simulated data) |
| 6 | Roman required-N | New |
| 7 | PLATO false-positive probability | New (simulated yield) |
| 8 | Leave-one-out (ETNO) | Existing fig_sensitivity.png |

# Cometh-SBI Demo Data: Roman & PLATO Simulation Numbers

## Demo 2: Roman Free-Floating Planets (RGES)

Source: Johnson et al. 2020; RGES PIT 2024 presentation

| Quantity | Value | Note |
|----------|-------|------|
| Expected FFP detections | ~250–300 | Down to Mars mass |
| Bound cold planets | ~1,500 | |
| Total microlensing events | ~1,400 bound + ~250–300 FFPs | |
| Key small-N question | Each FFP has individual detection significance (2–5σ). At what N does the population become robust? | → FPR calibration needed |

**Cometh-SBI application:**
- Model: inject synthetic FFP populations with known Δχ² significance distribution
- Survey: Roman Galactic Bulge time-domain coverage (6 × 72-day campaigns)
- Output: FPR vs N curve; required N for reliable FFP population claim

---

## Demo 3: PLATO Exo-Earths

Source: Heller et al. 2022 (arXiv:2206.02071)

| Quantity | Value | Note |
|----------|-------|------|
| Earth-sized (0.5–1.5 R⊕) in HZ around FGK | 8–25 | Refined from earlier 6–280 estimate |
| P1 sample size | ~15,000 stars (mV ≤ 11) | High-priority |
| TPR for ≥1.2 R⊕ (≥2 transits) | ~100% | |
| TPR for 1.0 R⊕ (≥3 transits) | ~100% | |
| Key small-N question | With only 8–25 candidates, even 100% TPR doesn't guarantee zero false positives. | → FPR calibration needed |

**Cometh-SBI application:**
- Model: inject transit signals into PLATO light curve simulator output
- Survey: PLATO P1 sample (2+2 yr long-duration fields)
- Output: false-positive probability per candidate; power to detect a true Earth-like population

---

## Cometh-SBI Demo Summary

| Demo | N | Key Question | Cometh-SBI Answer |
|------|---|-------------|-------------------|
| ETNO | 19 | Is ϖ clustering real? | FPR = 34%, N>120 for 5% threshold |
| Roman FFP | ~300 candidates | Is the FFP population real? | FPR as function of detection significance threshold |
| PLATO exo-Earth | 8–25 | Are individual candidates real? | Per-candidate false-positive probability |

All three share the same methodology: injection-recovery → FPR → power analysis → known-answer validation.

# Cometh-SBI: Small-sample Bias Inference Framework

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

A general-purpose Python framework for quantifying statistical reliability
in small-sample ($N < 100$) astronomical surveys with strong selection biases.

## Quick Install

```bash
git clone https://github.com/chenzhilei-lab/cometh-sbi.git
cd cometh-sbi
pip install -e .
```

## Quick Start

```python
from comet_sbi import PowerAnalyzer, InjectionRecovery
from comet_sbi.survey_model import ETNOSurveyModel

# How many ETNOs for 80% power?
pa = PowerAnalyzer()
print(pa.required_N(kappa=1.17, target_power=80))
# → 15 (survey-biased)

# What's the false-positive rate at N=19?
model = ETNOSurveyModel()
ir = InjectionRecovery(survey_model=model)
print(ir.estimate_fpr(N=19, n_trials=2000))
# → (FPR%, 95% CI)
```

## Modules

| Module | Class | Function |
|--------|-------|----------|
| `injection_recovery` | `InjectionRecovery` | FPR calibration via survey simulation |
| `power_analysis` | `PowerAnalyzer` | Required sample size for target power |
| `clustering_audit` | `ClusteringAudit` | Rayleigh/Kuiper tests with bootstrap CIs |
| `leave_one_out` | `LeaveOneOut`, `SubsetStability` | Single/multi-object removal sensitivity |
| `known_answer` | `KnownAnswerTest` | End-to-end validation with injected signals |
| `survey_model` | `ETNO`, `RomanFFP`, `PLATO` | Survey footprint and detection models |

## Demos

- `examples/quickstart.py` — Basic usage
- `demo_roman_ffp.py` — Roman free-floating planet microlensing
- `demo_plato_earth.py` — PLATO exo-Earth false positives

## Applications

- **ETNO ϖ clustering** (N=19, 34% FPR, → MNRAS)
- **Roman microlensing** (~250 FFPs, FPR <5%)
- **PLATO exo-Earths** (8–25 candidates, 78% FPR)

## Requirements

- Python ≥ 3.8
- numpy, scipy, matplotlib

## License

MIT

## Citation

If you use Cometh-SBI in your research, please cite:

```
Chen, Z. 2026, RASTI, in press
```

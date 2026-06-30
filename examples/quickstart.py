"""Cometh-SBI quick-start example."""

from comet_sbi import PowerAnalyzer, InjectionRecovery
from comet_sbi.survey_model import ETNOSurveyModel

# --- Power analysis ---
pa = PowerAnalyzer()

# How many ETNOs needed for 80% power at observed clustering strength?
N_ideal = pa.required_N(kappa=1.17, target_power=80)
N_survey = pa.required_N(kappa=1.17, target_power=80, survey_eff=0.76)
print(f"80% power at κ=1.17: N ≈ {N_ideal} (idealized), N ≈ {N_survey} (survey-biased)")

# For weak signals (κ=0.5)
N_weak = pa.required_N(kappa=0.5, target_power=80)
print(f"80% power at κ=0.5:  N ≈ {N_weak}")

# Analytic power at current sample
power = pa.analytic_power(kappa=1.17, N=19)
print(f"Power at N=19, κ=1.17: {power:.1f}% (idealized upper bound)")

# --- Injection-recovery FPR ---
model = ETNOSurveyModel()
ir = InjectionRecovery(survey_model=model)
fpr, ci = ir.estimate_fpr(N=19, n_trials=2000)
print(f"\nFPR at N=19: {fpr:.1f}% (95% CI: {ci[0]:.1f}–{ci[1]:.1f}%)")

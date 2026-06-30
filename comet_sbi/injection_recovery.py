"""Injection-recovery false-positive rate calibration."""

import numpy as np
from scipy.stats import chi2, binom


def rayleigh_test(angles):
    """Rayleigh test for circular uniformity. Returns (R, p)."""
    sin_sum = np.sum(np.sin(angles))
    cos_sum = np.sum(np.cos(angles))
    N = len(angles)
    R = np.sqrt(sin_sum**2 + cos_sum**2) / N
    p = 1 - chi2.cdf(2 * N * R**2, 2)
    return R, max(p, 1e-15)


class InjectionRecovery:
    """False-positive rate via injection-recovery simulation.

    Parameters
    ----------
    survey_model : SurveyModel
        Survey selection model defining detection probabilities.
    """

    def __init__(self, survey_model=None):
        self.survey_model = survey_model

    def estimate_fpr(self, N=19, n_trials=1000, alpha=0.05, seed=42):
        """Estimate false-positive rate at a given sample size.

        Generates uniform synthetic populations, applies survey selection,
        and measures how often the null is falsely rejected.

        Returns
        -------
        fpr : float
            False-positive rate (percent).
        ci : tuple
            95% Clopper-Pearson binomial confidence interval.
        """
        rng = np.random.default_rng(seed)
        false_positives = 0

        for _ in range(n_trials):
            angles = rng.uniform(0, 2 * np.pi, N)

            if self.survey_model is not None:
                detected = self._apply_survey_selection(angles, rng)
            else:
                detected = angles

            if len(detected) >= 3:
                _, p = rayleigh_test(detected)
                if p < alpha:
                    false_positives += 1

        fpr = false_positives / n_trials
        ci_lo = binom.ppf(0.025, n_trials, fpr) / n_trials
        ci_hi = binom.ppf(0.975, n_trials, fpr) / n_trials
        return fpr * 100, (float(ci_lo * 100), float(ci_hi * 100))

    def fpr_vs_N(self, N_range, n_trials=1000, alpha=0.05, seed=42):
        """Compute FPR curve across sample sizes."""
        results = []
        for N in N_range:
            fpr, ci = self.estimate_fpr(N, n_trials, alpha, seed + N)
            results.append((N, fpr, ci))
        return results

    def _apply_survey_selection(self, angles, rng):
        """Apply survey detection probability to synthetic angles."""
        probs = [self.survey_model.detection_prob(a) for a in angles]
        return np.array([a for a, p in zip(angles, probs) if rng.random() < p])

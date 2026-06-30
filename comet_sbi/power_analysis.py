"""Power analysis for small-sample detection."""

import numpy as np
from scipy.stats import chi2, vonmises
from scipy.special import i0, i1


class PowerAnalyzer:
    """Compute detection power and required sample sizes."""

    @staticmethod
    def analytic_power(kappa, N, alpha=0.05):
        """Analytic power via non-central chi-squared approximation."""
        mu_R = i1(kappa) / i0(kappa)
        ncp = 2 * N * mu_R**2
        crit = chi2.ppf(1 - alpha, 2)
        return float(chi2.sf(crit, 2, ncp) * 100)

    @staticmethod
    def monte_carlo_power(kappa, N, n_trials=5000, alpha=0.05, seed=42):
        """Monte Carlo power for Rayleigh test on von Mises samples."""
        rng = np.random.default_rng(seed)
        crit = chi2.ppf(1 - alpha, 2)
        detections = 0
        for _ in range(n_trials):
            theta = vonmises.rvs(kappa, scale=1, size=N, random_state=rng)
            R = np.abs(np.mean(np.exp(1j * theta)))
            if 2 * N * R**2 > crit:
                detections += 1
        return detections / n_trials * 100

    def required_N(self, kappa, target_power=80, N_max=300,
                   survey_eff=1.0, alpha=0.05):
        """Smallest N achieving target_power for given kappa.

        Parameters
        ----------
        survey_eff : float
            Effective sample size fraction (e.g., 0.76 for survey-biased).
        """
        for N in range(3, N_max + 1):
            Neff = max(3, int(N * survey_eff))
            if self.analytic_power(kappa, Neff, alpha) >= target_power:
                return N
        return None

    def power_curve(self, N, kappa_range, n_trials=2000, seed=42):
        """Power as function of kappa for fixed N."""
        return [self.monte_carlo_power(k, N, n_trials, seed=seed + int(k * 100))
                for k in kappa_range]

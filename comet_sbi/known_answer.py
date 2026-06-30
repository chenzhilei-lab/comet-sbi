"""Known-answer test: inject known signal, verify correct recovery."""

import numpy as np
from scipy.stats import chi2, vonmises, binom


class KnownAnswerTest:
    """End-to-end pipeline validation with synthetic signals of known strength."""

    @staticmethod
    def run(kappa_values, N=19, n_trials=2000, survey_eff=1.0, alpha=0.05, seed=42):
        """Run known-answer test across a range of signal strengths.

        Parameters
        ----------
        kappa_values : list
            Concentration parameters to test (kappa=0 corresponds to null).
        N : int
            Sample size per trial.
        n_trials : int
            Monte Carlo trials per kappa.
        survey_eff : float
            Fraction of objects retained after survey selection.

        Returns
        -------
        results : dict
            {kappa: {'power': %, 'median_p': value}}
        """
        rng = np.random.default_rng(seed)
        crit = chi2.ppf(1 - alpha, 2)
        results = {}

        for kappa in kappa_values:
            detections = 0
            p_values = []
            for _ in range(n_trials):
                if kappa > 0:
                    angles = vonmises.rvs(kappa, scale=1, size=N,
                                          random_state=rng)
                else:
                    angles = rng.uniform(0, 2 * np.pi, N)

                # Apply survey selection
                n_survive = max(3, int(N * survey_eff))
                detected = angles[:n_survive]

                R = np.abs(np.mean(np.exp(1j * detected)))
                p = 1 - chi2.cdf(2 * len(detected) * R**2, 2)
                p_values.append(p)
                if p < alpha:
                    detections += 1

            power = detections / n_trials * 100
            ci = binom.interval(0.95, n_trials, detections / n_trials)
            results[kappa] = {
                'power': float(power),
                'power_ci': (float(ci[0] / n_trials * 100),
                             float(ci[1] / n_trials * 100)),
                'median_p': float(np.median(p_values)),
            }

        return results

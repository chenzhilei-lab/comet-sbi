"""Leave-one-out and subset-stability analysis."""

import numpy as np
from scipy.stats import chi2


def rayleigh_test(angles):
    """Rayleigh test. Returns (R, p)."""
    N = len(angles)
    R = np.abs(np.mean(np.exp(1j * angles)))
    p = 1 - chi2.cdf(2 * N * R**2, 2)
    return float(R), max(float(p), 1e-15)


class LeaveOneOut:
    """Quantify individual-object influence on clustering statistics."""

    @staticmethod
    def compute(angles):
        """Compute leave-one-out shifts in mean direction and R.

        Parameters
        ----------
        angles : array-like
            Circular angles in radians.

        Returns
        -------
        results : list of dict
            Each entry: {'theta_deg', 'delta_mean_deg', 'delta_R_pct'}.
        """
        results = []
        _, R_full = rayleigh_test(angles)
        mean_full = np.angle(np.mean(np.exp(1j * angles)))

        for i, theta in enumerate(angles):
            subset = np.delete(angles, i)
            R_sub, _ = rayleigh_test(subset)
            mean_sub = np.angle(np.mean(np.exp(1j * subset)))

            d_mean = np.degrees(np.abs(np.angle(np.exp(1j * (mean_sub - mean_full)))))
            d_R = (R_sub - R_full) / R_full * 100

            results.append({
                'theta_deg': float(np.degrees(theta)),
                'delta_mean_deg': float(d_mean),
                'delta_R_pct': float(d_R),
            })

        return results


class SubsetStability:
    """Test conclusion robustness to random subsets."""

    @staticmethod
    def compute(angles, k, n_subsets=5000, alpha=0.05, seed=42):
        """Draw random subsets of size k, return fraction significant."""
        rng = np.random.default_rng(seed)
        significant = 0
        for _ in range(n_subsets):
            subset = rng.choice(angles, size=k, replace=False)
            _, p = rayleigh_test(subset)
            if p < alpha:
                significant += 1
        return significant / n_subsets * 100

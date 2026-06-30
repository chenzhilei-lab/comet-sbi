"""Clustering audit: Rayleigh and Kuiper tests with bootstrap CIs."""

import numpy as np
from scipy.stats import chi2


def rayleigh_test(angles):
    """Rayleigh test for circular uniformity. Returns (R, p)."""
    N = len(angles)
    R = np.abs(np.mean(np.exp(1j * angles)))
    p = 1 - chi2.cdf(2 * N * R**2, 2)
    return float(R), max(float(p), 1e-15)


class ClusteringAudit:
    """Compute clustering statistics with bootstrap confidence intervals."""

    @staticmethod
    def rayleigh(angles):
        """Rayleigh test with bootstrap CI on p-value.

        Parameters
        ----------
        angles : array-like
            Circular angles in radians.

        Returns
        -------
        dict with keys: R, p, p_ci
        """
        R, p = rayleigh_test(angles)

        # Bootstrap CI on p-value
        rng = np.random.default_rng(42)
        N = len(angles)
        p_boot = []
        for _ in range(10000):
            idx = rng.integers(0, N, N)
            _, p_i = rayleigh_test(angles[idx])
            p_boot.append(p_i)
        p_ci = (float(np.percentile(p_boot, 2.5)),
                float(np.percentile(p_boot, 97.5)))

        return {'R': R, 'p': p, 'p_95ci': p_ci}

    @staticmethod
    def kuiper(angles):
        """Kuiper test for circular uniformity (V statistic)."""
        # Simplified Kuiper statistic
        sorted_angles = np.sort(angles)
        N = len(angles)
        D_plus = max(np.arange(1, N + 1) / N - sorted_angles / (2 * np.pi))
        D_minus = max(sorted_angles / (2 * np.pi) - np.arange(0, N) / N)
        V = (D_plus + D_minus) * (np.sqrt(N) + 0.155 + 0.24 / np.sqrt(N))
        return {'V': float(V)}

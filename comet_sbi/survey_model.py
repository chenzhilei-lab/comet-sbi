"""Survey selection function models."""

import numpy as np


class SurveyModel:
    """Base class for survey detection efficiency models."""

    def detection_prob(self, theta):
        """Probability of detecting an object at angle theta (radians)."""
        raise NotImplementedError


class ETNOSurveyModel(SurveyModel):
    """Combined ETNO survey model (Pan-STARRS + DES + OSSOS + Subaru/HSC).

    Detection probability depends on ecliptic latitude proxy.
    """

    def __init__(self, depth_shift=0.0, coverage_frac=1.0):
        self.depth_shift = depth_shift
        self.coverage_frac = coverage_frac

    def detection_prob(self, theta_rad):
        """Simplified ecliptic-latitude-based detection probability."""
        theta_deg = np.degrees(theta_rad) % 360
        b = abs(90 - theta_deg % 180)
        if b > 35:
            return 0.0
        elif b > 30:
            return 0.25 * self.coverage_frac
        elif b > 15:
            return 0.70 * self.coverage_frac
        elif b > 5:
            return 0.85 * self.coverage_frac
        else:
            return 0.95 * self.coverage_frac

    def effective_N(self, N):
        """Effective sample size after survey selection."""
        return int(N * 0.76)  # mean detection probability


class RomanFFPSurveyModel(SurveyModel):
    """Roman microlensing survey detection model.

    Detection significance follows a log-normal distribution.
    """

    @staticmethod
    def generate_significances(n_events=10000, seed=42):
        """Generate synthetic FFP detection significances (Delta chi2)."""
        rng = np.random.default_rng(seed)
        log_dchi2 = rng.normal(5.0, 1.2, n_events)
        dchi2 = np.exp(log_dchi2)
        return dchi2[dchi2 > 25]


class PLATOSurveyModel(SurveyModel):
    """PLATO P1 sample detection model (Heller+2022)."""

    P1_STARS = 15000

    @staticmethod
    def true_positive_rate(n_transits, planet_radius_rearth):
        """TPR from Heller+2022."""
        if n_transits >= 2 and planet_radius_rearth >= 1.2:
            return 1.0
        elif n_transits >= 3 and planet_radius_rearth >= 1.0:
            return 1.0
        elif n_transits == 1 and planet_radius_rearth >= 1.0:
            return 0.5
        else:
            return 0.3

    @staticmethod
    def false_positive_rate_post_vetting():
        """Post-vetting FPR per star for Earth-sized candidates."""
        return 0.0001  # ~1.5 false positives per 15000 P1 stars

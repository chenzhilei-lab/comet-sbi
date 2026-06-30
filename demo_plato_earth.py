#!/usr/bin/env python3
"""
Cometh-SBI Demo 3: PLATO Exo-Earth False-Positive Calibration (fast version)
============================================================================
"""

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

print("=" * 60)
print("Cometh-SBI Demo 3: PLATO Exo-Earth")
print("=" * 60)

# PLATO P1 parameters (Heller 2022)
P1_STARS = 15000
YIELD_LOW, YIELD_HIGH, YIELD_MED = 8, 25, 15

print(f"Expected Earth-like yield: {YIELD_LOW}–{YIELD_HIGH}")

# ============================================================
# Fast FPR calculation using binomial statistics
# ============================================================

def fast_fpr(n_real, n_trials=5000, seed=42):
    """
    Fast Monte Carlo: each trial simulates n_real planets + potential false positives.
    False positives modeled as Poisson process across P1 stars.
    """
    rng = np.random.default_rng(seed)
    
    # Detection probabilities per transit count (Heller 2022 TPR)
    # 1 transit: ~50%, 2 transits: ~100%, 3+ transits: ~100%
    transit_dist = np.array([0.2, 0.5, 0.3])  # P(1, 2, 3+ transits)
    tpr_by_transit = np.array([0.5, 1.0, 1.0])  # TPR for each
    
    # False-positive rate after vetting (for Earth-sized candidates)
    # Raw transit false positives ~0.08% per star → ~12 per 15000
    # But after vetting (centroid motion, achromaticity, etc.) only ~10% survive
    # So post-vetting FPR ≈ 1-2 candidates per 15000 stars
    fp_rate_per_star = 0.0001  # post-vetting FPR
    
    total_fp = 0
    for _ in range(n_trials):
        # Real planets detected
        n_transits = rng.choice([1, 2, 3], size=n_real, p=transit_dist)
        detected_real = np.sum(rng.random(n_real) < tpr_by_transit[n_transits - 1])
        
        # False positives
        n_fp = rng.poisson(fp_rate_per_star * P1_STARS)
        
        if n_fp > 0:
            total_fp += 1
    
    return total_fp / n_trials * 100

print("\nComputing FPR vs expected yield (2500 trials per N)...")
N_values = range(5, 55, 5)
fpr_results = []
for N in N_values:
    fpr = fast_fpr(N, n_trials=2500)
    fpr_results.append(fpr)
    print(f"  N_real={N:2d}: FPR={fpr:.1f}%")

# ============================================================
# Population detection power
# ============================================================

def fast_power(n_real, n_trials=3000, seed=42):
    """Power to correctly identify a real exo-Earth population."""
    rng = np.random.default_rng(seed + n_real)
    transit_dist = np.array([0.2, 0.5, 0.3])
    tpr_by_transit = np.array([0.5, 1.0, 1.0])
    fp_rate_per_star = 0.0001  # post-vetting FPR
    
    detections = 0
    for _ in range(n_trials):
        n_transits = rng.choice([1, 2, 3], size=n_real, p=transit_dist)
        detected_real = np.sum(rng.random(n_real) < tpr_by_transit[n_transits - 1])
        n_fp = rng.poisson(fp_rate_per_star * P1_STARS)
        
        if detected_real > 2 * n_fp and detected_real >= 1:
            detections += 1
    
    return detections / n_trials * 100

print("\nPopulation detection power:")
power_results = {}
for N in [8, 10, 15, 20, 25, 50]:
    pwr = fast_power(N)
    power_results[N] = pwr
    print(f"  N_real={N:2d}: power={pwr:.1f}%")

# ============================================================
# Figure
# ============================================================
fig, axes = plt.subplots(1, 2, figsize=(11, 5))

ax = axes[0]
ax.plot(N_values, fpr_results, 'b-', lw=2, marker='s', ms=4)
ax.axvspan(YIELD_LOW, YIELD_HIGH, alpha=0.15, color='orange',
           label=f'Expected yield ({YIELD_LOW}–{YIELD_HIGH})')
ax.axhline(20, color='gray', ls='--', alpha=0.5)
ax.text(50, 21, '20% FPR', fontsize=8, color='gray', ha='right')
ax.set_xlabel('Expected Earth-like candidates', fontsize=10)
ax.set_ylabel('Any false positive (%)', fontsize=10)
ax.set_title('PLATO: probability of ≥1 false positive', fontsize=10)
ax.legend(fontsize=8)
ax.grid(alpha=0.3)

ax = axes[1]
N_list = sorted(power_results.keys())
P_list = [power_results[N] for N in N_list]
ax.bar(range(len(N_list)), P_list, color='steelblue', alpha=0.8)
ax.set_xticks(range(len(N_list)))
ax.set_xticklabels([str(N) for N in N_list], fontsize=9)
ax.axhline(80, color='gray', ls='--')
ax.text(4.2, 81, '80% power', fontsize=8, color='gray')
ax.set_xlabel('Number of real Earth-like planets', fontsize=10)
ax.set_ylabel('Population detection power (%)', fontsize=10)
ax.set_title('Exo-Earth population detection power', fontsize=10)
ax.grid(axis='y', alpha=0.3)

plt.tight_layout()
outpath = '/mnt/d/Papers/Cometh-SBI/fig_plato_earth.png'
plt.savefig(outpath, dpi=200, bbox_inches='tight')
print(f"\n✅ Figure saved: {outpath}")

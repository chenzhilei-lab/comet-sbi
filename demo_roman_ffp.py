#!/usr/bin/env python3
"""
Cometh-SBI Demo 2: Roman Free-Floating Planet Microlensing
==========================================================
Simulates detection of free-floating planets via Roman's microlensing survey.
Quantifies false-positive rates and required sample sizes.

Based on: Johnson et al. 2020 (AJ, 160, 123); RGES PIT 2024
"""

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import chi2, norm, rayleigh
import os

print("=" * 60)
print("Cometh-SBI Demo 2: Roman Free-Floating Planets")
print("=" * 60)

# ============================================================
# 1. Survey Parameters (Roman Galactic Bulge Microlensing)
# ============================================================

N_CAMPAIGNS = 6          # 6 × 72-day campaigns
TOTAL_FIELD = 3.8         # deg², total survey area
STAR_DENSITY_BULGE = 1.3e7  # stars deg⁻² in bulge direction
N_MONITORED_STARS = int(TOTAL_FIELD * STAR_DENSITY_BULGE)
CADENCE_MIN = 15          # minutes between observations
OBS_PER_CAMPAIGN = 72 * 24 * 60 // CADENCE_MIN  # ~6912 obs per campaign

print(f"\nRoman survey parameters:")
print(f"  Stars monitored: {N_MONITORED_STARS:.2e}")
print(f"  Cadence: {CADENCE_MIN} min")
print(f"  Observations per campaign: {OBS_PER_CAMPAIGN}")
print(f"  Total campaigns: {N_CAMPAIGNS}")

# ============================================================
# 2. Synthetic FFP Population
# ============================================================

# Expected yields from literature
EXPECTED_FFP = 250      # Johnson+2020, Cassan+2012 mass function
EXPECTED_BOUND = 1500   # RGES PIT 2024

# Detection significance distribution for FFPs
# Real FFPs have Einstein crossing times ~0.1-10 days
# Detection significance (Δχ²) follows a log-normal distribution
# with most events at moderate significance, a few at high significance

np.random.seed(42)

def generate_ffp_significances(n_events=5000, seed=42):
    """
    Generate synthetic FFP detection significances (Δχ²).
    
    Based on published Roman simulations showing that FFP detection
    significances follow a broad distribution with median ~100-200
    in Δχ² for detectable events, but with significant spread.
    
    Returns: array of Δχ² values
    """
    rng = np.random.default_rng(seed)
    
    # Log-normal distribution: most FFPs have moderate significance
    # Parameters chosen to match published yield expectations
    # mean log(Δχ²) ≈ 5.0 (Δχ² ≈ 150), std ≈ 1.0
    log_dchi2 = rng.normal(5.0, 1.2, n_events)
    dchi2 = np.exp(log_dchi2)
    
    # Impose minimum detection threshold
    dchi2 = dchi2[dchi2 > 25]  # Δχ² > 25 ~ 5σ equivalent
    
    return dchi2

# Generate significance sample
ffp_significances = generate_ffp_significances(10000)
print(f"\nSynthetic FFP significance distribution:")
print(f"  N samples: {len(ffp_significances)}")
print(f"  Median Δχ²: {np.median(ffp_significances):.1f}")
print(f"  16th/84th pct: {np.percentile(ffp_significances, [16, 84])}")

# ============================================================
# 3. Injection-Recovery: FPR as Function of Detection Threshold
# ============================================================

def compute_fpr_vs_threshold(ffp_sig, n_trials=2000, N_sample=250):
    """
    For a given sample size N, compute FPR as a function of 
    detection significance threshold.
    
    False positive = a noise fluctuation (non-lensing) exceeds the 
    detection threshold and is classified as an FFP.
    """
    rng = np.random.default_rng(42)
    thresholds = np.linspace(25, 500, 30)
    fprs = []
    fpr_cis = []
    
    for thresh in thresholds:
        # Count how many noise events exceed threshold
        # Noise: χ² distribution with 1 dof (single-epoch photometry)
        # False alarm if noise fluctuation > threshold
        false_positives = 0
        for _ in range(n_trials):
            # Generate N_sample noise values from χ²₁
            noise = chi2.rvs(1, size=N_sample, random_state=rng)
            if np.any(noise > thresh):
                false_positives += 1
        
        fpr = false_positives / n_trials * 100
        ci = 1.96 * np.sqrt(fpr * (100 - fpr) / n_trials)
        fprs.append(fpr)
        fpr_cis.append(ci)
    
    return np.array(thresholds), np.array(fprs), np.array(fpr_cis)

def compute_power_vs_threshold(ffp_sig, n_trials=1000, N_sample=250):
    """
    Detection power: fraction of true FFPs recovered above threshold.
    """
    thresholds = np.linspace(25, 500, 30)
    powers = []
    
    for thresh in thresholds:
        # Fraction of real FFPs exceeding threshold
        detected = np.sum(ffp_sig > thresh)
        power = detected / len(ffp_sig) * 100
        powers.append(power)
    
    return np.array(thresholds), np.array(powers)

# Compute
thresholds, fprs, fpr_cis = compute_fpr_vs_threshold(ffp_significances)
thresh_power, detect_power = compute_power_vs_threshold(ffp_significances)

# Find optimal threshold
# Where FPR drops below 5%
idx_5pct = np.where(fprs < 5)[0]
n50 = thresholds[idx_5pct[0]] if len(idx_5pct) > 0 else None
power_at_n50 = detect_power[idx_5pct[0]] if len(idx_5pct) > 0 else None

print(f"\nFPR calibration results:")
print(f"  Threshold for FPR < 5%: Δχ² ≈ {n50:.0f}" if n50 else "  Never reaches 5% FPR")
print(f"  Detection power at this threshold: {power_at_n50:.1f}%" if power_at_n50 else "")

# ============================================================
# 4. Power Analysis: Required N for FFP Population Detection
# ============================================================

def required_N_for_population(significance_threshold, ffp_significances,
                              target_power=80, n_sim=2000):
    """
    How many FFP candidates are needed to claim a real population?
    """
    # Probability that a single real FFP is detected above threshold
    p_detect = np.mean(ffp_significances > significance_threshold)
    
    N_range = np.arange(5, 501, 5)
    powers = []
    
    rng = np.random.default_rng(42)
    for N in N_range:
        detections = 0
        for _ in range(n_sim):
            # Generate N real FFPs, each has p_detect chance
            n_found = rng.binomial(N, p_detect)
            # False positives: noise events above threshold
            n_false = np.sum(chi2.rvs(1, size=N, random_state=rng) > significance_threshold)
            # We claim detection if real signal > noise by 3:1
            if n_found > 3 * n_false and n_found >= 2:
                detections += 1
        powers.append(detections / n_sim * 100)
    
    return N_range, np.array(powers)

# Compute for two thresholds (loose and strict)
print("\n\nRequired N for FFP population detection:")
results = {}
for label, thresh in [("Strict (Δχ²>200)", 200), ("Moderate (Δχ²>100)", 100)]:
    N_range, powers = required_N_for_population(thresh, ffp_significances)
    idx_80 = np.where(powers >= 80)[0]
    N80 = N_range[idx_80[0]] if len(idx_80) > 0 else ">500"
    results[thresh] = (N_range, powers, N80)
    print(f"  {label}: N needed for 80% power = {N80}")

# ============================================================
# 5. Generate Figure
# ============================================================

fig, axes = plt.subplots(1, 2, figsize=(11, 5))

# Panel A: FPR vs threshold & power vs threshold
ax = axes[0]
ax2 = ax.twinx()

# FPR (left axis)
ax.plot(thresholds, fprs, 'b-', lw=2, label='False-positive rate (FPR)')
ax.fill_between(thresholds, fprs - fpr_cis, fprs + fpr_cis, alpha=0.2, color='b')
ax.axhline(5, color='gray', ls='--', alpha=0.5)
ax.text(480, 5.5, '5% FPR', fontsize=8, color='gray', ha='right')

# Power (right axis)
ax2.plot(thresh_power, detect_power, 'r-', lw=2, label='Detection power')
ax2.axhline(80, color='gray', ls=':', alpha=0.5)

ax.set_xlabel('Detection significance threshold (Δχ²)', fontsize=10)
ax.set_ylabel('False-positive rate (%)', fontsize=10, color='b')
ax2.set_ylabel('Detection power (%)', fontsize=10, color='r')
ax.set_title('Roman FFP detection: FPR vs power trade-off', fontsize=10)
ax.grid(alpha=0.3)

# Combined legend
lines1, labels1 = ax.get_legend_handles_labels()
lines2, labels2 = ax2.get_legend_handles_labels()
ax.legend(lines1 + lines2, labels1 + labels2, fontsize=8, loc='center right')

if n50:
    ax.axvline(n50, color='green', ls=':', lw=1.5)
    ax.text(n50 + 5, 50, f'5% FPR\nthreshold\nΔχ²≈{n50:.0f}', fontsize=8, color='green')

# Panel B: Required N for population detection
ax = axes[1]
colors_plot = ['#e41a1c', '#377eb8']
for idx, (thresh, color) in enumerate(zip([200, 100], colors_plot)):
    N_range, powers, N80 = results[thresh]
    label_s = f"Δχ²>{thresh}" + (f" (N80={N80})" if isinstance(N80, int) else f" (N80>{500})")
    ax.plot(N_range, powers, '-', color=color, lw=1.8, label=label_s)
    if isinstance(N80, int) and N80 < 500:
        ax.axvline(N80, color=color, ls=':', lw=0.8, alpha=0.5)

ax.axhline(80, color='gray', ls='--')
ax.text(490, 81, '80% power', fontsize=8, color='gray', ha='right')
ax.set_xlabel('Number of FFP candidates N', fontsize=10)
ax.set_ylabel('Population detection power (%)', fontsize=10)
ax.set_title('Required N for FFP population claim', fontsize=10)
ax.legend(fontsize=8)
ax.grid(alpha=0.3)

plt.tight_layout()
outpath = '/mnt/d/Papers/Cometh-SBI/fig_roman_ffp.png'
plt.savefig(outpath, dpi=200, bbox_inches='tight')
print(f"\nFigure saved: {outpath}")
print("\n✅ Demo 2 (Roman FFP) complete")

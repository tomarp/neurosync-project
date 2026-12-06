#!/usr/bin/env python3
"""Simulation behind the alpha safeguards of H2 (section 4 of ../preregistration.md). Synthetic spectra only.

Each simulated participant has a median spectrum (80 segments, 0.1 Hz bins) per block: a 1/f background plus a
Gaussian alpha peak whose frequency (IAF), width and size vary between participants, with periodogram noise. The
alpha peak can be larger in block 1 (power ratio, varying between participants) or shifted in frequency, and a
10 Hz line can be added to block 1. For 38 participants the script reports, over repeated samples, how often

  paired      the one-sided paired t-test of the 10 Hz SNR contrast is significant (alpha = 0.025, Holm worst case)
  supported   ... and the alpha-adjusted intercept is positive (one-sided p < 0.05): H2 supported
  specific    ... and the local frequency-null places 10.0 Hz in the top 5 % of the bins 0.5-3.0 Hz away

with the SNR neighbourhood of the plan (0.3-1.0 Hz) and, for comparison, the first draft's 0.5-1.5 Hz.

Run: python studies/beat_entrainment_psyp/code/simulate_alpha_confound.py   (about 5 minutes)
"""

from __future__ import annotations

import numpy as np
from scipy import stats

RNG = np.random.default_rng(20261206)
F = np.round(np.arange(2.0, 20.0 + 1e-9, 0.1), 1)
K, N, REPS = 80, 38, 200
I10 = int(np.argmin(np.abs(F - 10.0)))
ALPHA_BAND = (F >= 8.0) & (F <= 12.0) & ~((F >= 9.8 - 1e-6) & (F <= 10.2 + 1e-6))
LOCAL = (np.abs(F - 10.0) > 0.5 + 1e-6) & (np.abs(F - 10.0) <= 3.0 + 1e-6)
NULL_IDX = np.where((F >= 7.0 - 1e-6) & (F <= 13.0 + 1e-6))[0]


def spectrum(iaf: float, width: float, amp: float) -> np.ndarray:
    clean = (1 / F) * (1 + amp * np.exp(-0.5 * ((F - iaf) / width) ** 2))
    return np.median(clean[None, :] * RNG.exponential(1.0, (K, len(F))), axis=0)


def snr_curve(s: np.ndarray, inner: float, outer: float) -> np.ndarray:
    a, b = int(round(inner * 10)), int(round(outer * 10))
    out = np.full(len(s), np.nan)
    for i in NULL_IDX:
        nb = np.r_[s[i - b:i - a + 1], s[i + a:i + b + 1]]
        out[i] = 10 * np.log10(s[i] / nb.mean())
    return out


def one_sample(ratio_median: float, ratio_sd_log: float, iaf_sd: float, width: float, shift: float,
               line_db: float, nb: tuple[float, float]) -> tuple[bool, bool, bool]:
    d10, dalpha, curves = [], [], []
    for _ in range(N):
        iaf = RNG.normal(10.0, iaf_sd)
        w = max(0.3, RNG.normal(width, 0.2))
        amp = RNG.uniform(1.0, 4.0)
        ratio = np.exp(RNG.normal(np.log(ratio_median), ratio_sd_log))
        s1, s2 = spectrum(iaf + shift, w, amp * ratio), spectrum(iaf, w, amp)
        s1[I10] *= 10 ** (line_db / 10)
        c = snr_curve(s1, *nb) - snr_curve(s2, *nb)
        curves.append(c)
        d10.append(c[I10])
        dalpha.append(10 * np.log10(s1[ALPHA_BAND].mean() / s2[ALPHA_BAND].mean()))
    d10, dalpha = np.array(d10), np.array(dalpha)
    paired = stats.ttest_1samp(d10, 0.0, alternative="greater").pvalue < 0.025
    x = np.c_[np.ones(N), dalpha]
    beta = np.linalg.lstsq(x, d10, rcond=None)[0]
    resid = d10 - x @ beta
    se = np.sqrt((resid @ resid / (N - 2)) * np.linalg.inv(x.T @ x)[0, 0])
    supported = bool(paired and stats.t.sf(beta[0] / se, N - 2) < 0.05)
    mean_curve = np.full(len(F), np.nan)
    mean_curve[NULL_IDX] = np.array(curves)[:, NULL_IDX].mean(axis=0)
    specific = bool(supported and (mean_curve[LOCAL] >= mean_curve[I10]).mean() <= 0.05)
    return bool(paired), supported, specific


SCENARIOS = [  # label, alpha power ratio (median), between-person SD of log ratio, IAF SD, peak width, shift, line
    ("no line, alpha +50 %, IAF SD 0.5", 1.5, 0.3, 0.5, 0.8, 0.0, 0.0),
    ("no line, alpha x2.5, IAF SD 0.5, narrow peak", 2.5, 0.3, 0.5, 0.6, 0.0, 0.0),
    ("no line, alpha x2.5, IAF SD 0.5, broad peak", 2.5, 0.6, 0.5, 1.2, 0.0, 0.0),
    ("no line, alpha +50 %, IAF SD 0.8", 1.5, 0.3, 0.8, 0.8, 0.0, 0.0),
    ("no line, alpha x2.5, IAF SD 0.8, broad peak", 2.5, 0.6, 0.8, 1.2, 0.0, 0.0),
    ("no line, IAF 0.3 Hz higher in block 1", 1.0, 0.0, 0.5, 0.6, 0.3, 0.0),
    ("no line, IAF 0.3 Hz lower in block 1", 1.0, 0.0, 0.5, 0.6, -0.3, 0.0),
    ("1 dB line, no alpha change", 1.0, 0.3, 0.8, 0.8, 0.0, 1.0),
    ("1 dB line, alpha +50 %", 1.5, 0.3, 0.8, 0.8, 0.0, 1.0),
    ("1 dB line, alpha x2.5", 2.5, 0.3, 0.8, 0.8, 0.0, 1.0),
]


def main() -> int:
    print(f"{N} participants, {REPS} samples per scenario; proportions of samples")
    print(f"{'scenario':48s} {'neighbours':>10s} {'paired':>7s} {'supported':>9s} {'specific':>8s}")
    for label, ratio, sdl, iaf_sd, width, shift, line in SCENARIOS:
        for nb in ((0.3, 1.0), (0.5, 1.5)):
            res = np.array([one_sample(ratio, sdl, iaf_sd, width, shift, line, nb) for _ in range(REPS)])
            p = res.mean(axis=0)
            print(f"{label:48s} {f'{nb[0]}-{nb[1]} Hz':>10s} {p[0]:7.2f} {p[1]:9.2f} {p[2]:8.2f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

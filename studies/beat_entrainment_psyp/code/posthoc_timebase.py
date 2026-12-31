#!/usr/bin/env python3
"""Time base of the Muse recordings: how much a steady spectral line loses when the samples are placed on the
Bluetooth receive timestamps. NOT PRE-REGISTERED.

For each session, task block and channel TP9 (gap-free runs as in the registered pipeline):

  clock rate   least-squares slope of receive time on sample index per run -> sample rate in computer time
               (ppm relative to 256 Hz) and the timestamp residuals around that line (jitter).
  model        predicted retention of a line at f in a 10 s Hann segment placed on the raw timestamps:
               R(f) = |sum_n w_n exp(i 2 pi f r_n)|^2 / (sum_n w_n)^2, r = timestamp residual; loss = -10 log10(mean R).
  empirical    a 2 uV sinusoid at f (sample clock) is added to the real EEG; median spectra are computed with the
               samples (a) on the sample clock, (b) interpolated onto the raw receive timestamps, (c) interpolated
               onto the regression line of receive time on sample index ("dejittered"). Line power at f is the
               power in the target bin minus the mean of the bins 0.3-1.0 Hz away; loss = 10 log10 ratio to (a).
               The SNR of the 50 and 100 Hz mains lines (external, not locked to either clock) is compared the
               same way.

Outputs: results/posthoc/timebase_curve.csv, timebase_clock.csv.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
DS = STUDY.parents[1] / "data/dataset"
OUT = STUDY / "results/posthoc"
sys.path.insert(0, str(HERE))
import beat_spectra as bs  # noqa: E402

FS, N = bs.FS, bs.N_SEG
FREQS = [5.0, 10.0, 20.0, 30.0, 40.0, 50.0, 60.0, 80.0, 100.0, 120.0]
AMP = 2.0
WIN = np.hanning(N)
K = np.arange(N)


def spectra_by_pipeline(t, x, lost, mode):
    """Median spectrum over clean 10 s segments, samples on the sample clock / raw timestamps / regression line."""
    psd = []
    for a, b in bs.contiguous_runs(t, x, lost):
        if b - a < N:
            continue
        y = x[a:b]
        if mode != "clock":
            tt = t[a:b] - t[a]
            idx = np.arange(b - a)
            if mode == "regression":
                tt = np.polyval(np.polyfit(idx, tt, 1), idx)
            grid = np.arange(int(np.floor(tt[-1] * FS)) + 1) / FS
            y = np.interp(grid, tt, y)
        for s in range(0, len(y) - N + 1, bs.N_STEP):
            seg = y[s:s + N]
            if np.max(np.abs(seg)) > bs.ABS_UV or np.std(seg) < bs.FLAT_SD_UV:
                continue
            z = (seg - np.polyval(np.polyfit(K, seg, 1), K)) * WIN
            psd.append(np.abs(np.fft.rfft(z)) ** 2)
    return np.median(np.array(psd), axis=0) if len(psd) >= bs.MIN_CLEAN_SEGMENTS else None


def line_power(P, f):
    d = np.abs(bs.FREQS - f)
    nb = (d >= 0.3 - 1e-9) & (d <= 1.0 + 1e-9)
    return P[int(np.argmin(d))] - P[nb].mean(), 10 * np.log10(P[int(np.argmin(d))] / P[nb].mean())


def main() -> int:
    index = pd.read_csv(DS / "metadata/session_index.csv")
    timeline = pd.read_csv(DS / "metadata/timeline_master.csv")
    rows, clock = [], []
    for s in index.itertuples():
        path = DS / "sessions" / s.session_id / "physiology/eeg.csv"
        if not (s.has_eeg == 1 and path.exists()):
            continue
        eeg = bs.read_eeg(path)
        win = bs.phase_windows(timeline, s.session_id)
        for ph in ("block1", "block2"):
            if ph not in win:
                continue
            a, b = win[ph]
            m = ((eeg.t >= a) & (eeg.t < b)).to_numpy()
            t = eeg.t.to_numpy()[m]
            lost = bs.hidden_losses(t)
            x0 = eeg["TP9"].to_numpy(dtype=float)[m]
            runs = [(r0, r1) for r0, r1 in bs.contiguous_runs(t, x0, lost) if r1 - r0 >= N]
            if not runs:
                continue
            # clock rate and jitter model
            retain = {f: [] for f in FREQS}
            for r0, r1 in runs:
                idx = np.arange(r1 - r0)
                tt = t[r0:r1] - t[r0]
                slope, icpt = np.polyfit(idx, tt, 1)
                resid = tt - (slope * idx + icpt)
                clock.append(dict(session_id=s.session_id, phase=ph, run_sec=(r1 - r0) / FS,
                                  rate_hz=1.0 / slope, ppm=(1.0 / slope / FS - 1) * 1e6,
                                  jitter_sd_ms=resid.std() * 1e3, jitter_maxabs_ms=np.abs(resid).max() * 1e3))
                for st in range(0, r1 - r0 - N + 1, bs.N_STEP):
                    rr = resid[st:st + N] - np.average(resid[st:st + N], weights=WIN)
                    for f in FREQS:
                        retain[f].append(np.abs(np.sum(WIN * np.exp(2j * np.pi * f * rr))) ** 2 / WIN.sum() ** 2)
            n = np.arange(len(x0))
            base = {mode: spectra_by_pipeline(t, x0, lost, mode) for mode in ("clock", "timestamps", "regression")}
            for f in FREQS:
                x = x0 + AMP * np.sin(2 * np.pi * f * n / FS + 0.7)
                Pc = spectra_by_pipeline(t, x, lost, "clock")
                if Pc is None:
                    continue
                lp_c, _ = line_power(Pc, f)
                row = dict(session_id=s.session_id, phase=ph, freq_hz=f,
                           model_loss_db=-10 * np.log10(np.mean(retain[f])))
                for mode in ("timestamps", "regression"):
                    Pm = spectra_by_pipeline(t, x, lost, mode)
                    lp_m, _ = line_power(Pm, f)
                    row[f"loss_db_{mode}"] = 10 * np.log10(max(lp_m, 1e-12) / lp_c)
                rows.append(row)
            for f in (50.0, 100.0):
                row = dict(session_id=s.session_id, phase=ph, freq_hz=f, mains=True)
                for mode in ("clock", "timestamps", "regression"):
                    if base[mode] is not None:
                        row[f"mains_snr_{mode}"] = line_power(base[mode], f)[1]
                rows.append(row)
        print(f"{s.session_id} done", flush=True)
    df = pd.DataFrame(rows)
    inj = df[df.get("mains") != True]  # noqa: E712
    curve = inj.groupby("freq_hz").agg(n=("session_id", "nunique"), model_loss_db=("model_loss_db", "median"),
                                       loss_timestamps_median_db=("loss_db_timestamps", "median"),
                                       loss_timestamps_q25=("loss_db_timestamps", lambda v: v.quantile(.25)),
                                       loss_timestamps_q75=("loss_db_timestamps", lambda v: v.quantile(.75)),
                                       loss_regression_median_db=("loss_db_regression", "median")).reset_index()
    mains = df[df.get("mains") == True]  # noqa: E712
    mrows = mains.groupby("freq_hz")[["mains_snr_clock", "mains_snr_timestamps", "mains_snr_regression"]].mean()
    curve = curve.merge(mrows.reset_index(), on="freq_hz", how="left")
    cl = pd.DataFrame(clock)
    OUT.mkdir(parents=True, exist_ok=True)
    curve.to_csv(OUT / "timebase_curve.csv", index=False)
    summ = pd.DataFrame([dict(runs=len(cl), sessions=cl.session_id.nunique(),
                              ppm_median=cl.ppm.median(), ppm_min=cl.ppm.min(), ppm_max=cl.ppm.max(),
                              jitter_sd_ms_median=cl.jitter_sd_ms.median(),
                              jitter_maxabs_ms_median=cl.jitter_maxabs_ms.median())])
    summ.to_csv(OUT / "timebase_clock.csv", index=False)
    pd.set_option("display.width", 200)
    print(curve.round(2).to_string(index=False))
    print(summ.round(2).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

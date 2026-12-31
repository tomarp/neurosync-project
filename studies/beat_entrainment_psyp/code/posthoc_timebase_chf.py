#!/usr/bin/env python3
"""Characteristic function of the timestamp jitter (NOT PRE-REGISTERED): retention |E exp(i 2 pi f r)|^2 of a steady
line at f when samples are placed on the receive timestamps, r = residual of receive time around the regression on
sample index, pooled over the task-block runs of TP9 in all sessions. Output: results/posthoc/timebase_chf.csv"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
DS = STUDY.parents[1] / "data/dataset"
sys.path.insert(0, str(HERE))
import beat_spectra as bs  # noqa: E402
F = np.arange(5, 125.1, 5.0)
index = pd.read_csv(DS / "metadata/session_index.csv"); timeline = pd.read_csv(DS / "metadata/timeline_master.csv")
acc = np.zeros(len(F), complex); n = 0; sds = []
for s in index.itertuples():
    p = DS / "sessions" / s.session_id / "physiology/eeg.csv"
    if not (s.has_eeg == 1 and p.exists()):
        continue
    eeg = bs.read_eeg(p); w = bs.phase_windows(timeline, s.session_id)
    for ph in ("block1", "block2"):
        if ph not in w:
            continue
        a, b = w[ph]; m = ((eeg.t >= a) & (eeg.t < b)).to_numpy(); t = eeg.t.to_numpy()[m]
        x = eeg.TP9.to_numpy(float)[m]; lost = bs.hidden_losses(t)
        for r0, r1 in bs.contiguous_runs(t, x, lost):
            if r1 - r0 < bs.N_SEG:
                continue
            i = np.arange(r1 - r0); tt = t[r0:r1] - t[r0]; r = tt - np.polyval(np.polyfit(i, tt, 1), i)
            acc += np.exp(2j * np.pi * F[:, None] * r[None, :]).sum(axis=1); n += len(r); sds.append(r.std())
ret = np.abs(acc / n) ** 2
pd.DataFrame(dict(freq_hz=F, retention_db=10 * np.log10(ret), gaussian_prediction_db=10 * np.log10(np.exp(-(2 * np.pi * F * np.median(sds)) ** 2)),
                  jitter_sd_ms=np.median(sds) * 1e3)).to_csv(STUDY / "results/posthoc/timebase_chf.csv", index=False)
print(pd.read_csv(STUDY / "results/posthoc/timebase_chf.csv").round(2).to_string(index=False))

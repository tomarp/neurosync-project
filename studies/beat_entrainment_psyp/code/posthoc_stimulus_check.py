#!/usr/bin/env python3
"""Acoustic check of the stimulus files. NOT PRE-REGISTERED.

Exact carrier and beat frequencies (600 s excerpt, interpolated spectral peak), per-ear RMS level (dBFS,
unweighted and A-weighted), envelope modulation at the beat frequency (Hilbert envelope), interaural leakage
(opposite carrier in each channel), and the level and fundamental-frequency range of the spoken items.
Output: results/posthoc/stimulus_check.csv
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.signal import hilbert

STUDY = Path(__file__).resolve().parents[1]
ROOT = STUDY.parents[1]
AUDIO = ROOT / "platform"
OUT = STUDY / "results/posthoc"


def decode(path, sr, start=60.0, dur=600.0, ch=2):
    cmd = ["ffmpeg", "-v", "error", "-ss", str(start), "-t", str(dur), "-i", str(path), "-ac", str(ch), "-ar", str(sr),
           "-f", "f32le", "-"]
    return np.frombuffer(subprocess.run(cmd, capture_output=True, check=True).stdout, np.float32).reshape(-1, ch)


def a_weight_db(f):
    f = np.maximum(f, 1e-3)
    ra = (12194 ** 2 * f ** 4) / ((f ** 2 + 20.6 ** 2) * np.sqrt((f ** 2 + 107.7 ** 2) * (f ** 2 + 737.9 ** 2))
                                  * (f ** 2 + 12194 ** 2))
    return 20 * np.log10(ra) + 2.0


def level(x, sr, weighted):
    X = np.abs(np.fft.rfft(x * np.hanning(len(x)))) ** 2
    f = np.fft.rfftfreq(len(x), 1 / sr)
    if weighted:
        X = X * 10 ** (a_weight_db(f) / 10)
    p = X.sum() / (np.sum(np.hanning(len(x)) ** 2) * len(x) / 2)
    return 10 * np.log10(p / 2 + 1e-20) + 3.01      # dBFS re full-scale sine RMS convention (sine at 0 dBFS = -3.01 dB RMS^2)


def peak_freq(x, sr, f0):
    n = len(x)
    X = np.abs(np.fft.rfft(x * np.hanning(n)))
    f = np.fft.rfftfreq(n, 1 / sr)
    i = int(np.argmin(np.abs(f - f0)))
    i = i - 5 + int(np.argmax(X[i - 5:i + 6]))
    a, b, c = np.log(X[i - 1]), np.log(X[i]), np.log(X[i + 1])
    return f[i] + 0.5 * (a - c) / (a - 2 * b + c) * (f[1] - f[0])


def main() -> int:
    rows = []
    for name, (fl, fr, beat) in (("10HzBinauralBeats.mp3", (170.0, 180.0, 10.0)), ("40HzBinauralBeats.mp3", (134.0, 174.0, 40.0))):
        x = decode(AUDIO / "auditoryBeats" / name, 4000)
        fL, fR = peak_freq(x[:, 0].astype(float), 4000, fl), peak_freq(x[:, 1].astype(float), 4000, fr)
        rows += [dict(file=name, quantity="left carrier (Hz)", value=fL), dict(file=name, quantity="right carrier (Hz)", value=fR),
                 dict(file=name, quantity="beat frequency (Hz)", value=fR - fL),
                 dict(file=name, quantity="beat offset from nominal (ppm)", value=(fR - fL - beat) / beat * 1e6)]
        y = decode(AUDIO / "auditoryBeats" / name, 44100, start=60.0, dur=60.0)
        for c, lab in ((0, "left"), (1, "right")):
            s = y[:, c].astype(float)
            rows.append(dict(file=name, quantity=f"{lab} RMS (dBFS, unweighted)", value=20 * np.log10(np.sqrt(np.mean(s ** 2)))))
            rows.append(dict(file=name, quantity=f"{lab} level (dB re unweighted, A-weighted difference)",
                             value=level(s, 44100, True) - level(s, 44100, False)))
            env = np.abs(hilbert(s[:44100 * 20]))
            E = np.abs(np.fft.rfft(env - env.mean())) * 2 / len(env)
            fe = np.fft.rfftfreq(len(env), 1 / 44100)
            rows.append(dict(file=name, quantity=f"{lab} envelope modulation at the beat frequency (%)",
                             value=100 * E[int(np.argmin(np.abs(fe - beat)))] / env.mean()))
            S = np.abs(np.fft.rfft(s * np.hanning(len(s)))) ** 2
            fs_ = np.fft.rfftfreq(len(s), 1 / 44100)
            own, other = (fl, fr) if c == 0 else (fr, fl)
            pk = lambda f0: S[int(np.argmin(np.abs(fs_ - f0))) - 3:int(np.argmin(np.abs(fs_ - f0))) + 4].sum()  # noqa: E731
            rows.append(dict(file=name, quantity=f"{lab}: opposite carrier re own carrier (dB)",
                             value=10 * np.log10(pk(other) / pk(own))))
    # spoken items: active-speech level (100 ms frames above -40 dBFS), A-weighted difference, F0 range
    lv, lva, f0s = [], [], []
    for i in range(1, 11):
        x = decode(AUDIO / "auditoryText" / f"audio_{i}.mp3", 16000, start=0.0, dur=60.0, ch=1)[:, 0].astype(float)
        fr = x[: len(x) // 1600 * 1600].reshape(-1, 1600)
        act = fr[np.sqrt((fr ** 2).mean(axis=1)) > 10 ** (-40 / 20)]
        if len(act) == 0:
            continue
        a = act.ravel()
        lv.append(20 * np.log10(np.sqrt(np.mean(a ** 2))))
        lva.append(level(a, 16000, True) - level(a, 16000, False))
        for frm in act:                                          # autocorrelation F0, 70-400 Hz
            r = np.correlate(frm - frm.mean(), frm - frm.mean(), "full")[len(frm) - 1:]
            lo, hi = 16000 // 400, 16000 // 70
            k = lo + int(np.argmax(r[lo:hi]))
            if r[k] > 0.4 * r[0]:
                f0s.append(16000 / k)
    f0s = np.array(f0s)
    rows += [dict(file="spoken items", quantity="active-speech RMS (dBFS, unweighted), median", value=float(np.median(lv))),
             dict(file="spoken items", quantity="A-weighted minus unweighted (dB), median", value=float(np.median(lva))),
             dict(file="spoken items", quantity="F0 median (Hz)", value=float(np.median(f0s))),
             dict(file="spoken items", quantity="F0 25th percentile (Hz)", value=float(np.percentile(f0s, 25))),
             dict(file="spoken items", quantity="F0 75th percentile (Hz)", value=float(np.percentile(f0s, 75))),
             dict(file="spoken items", quantity="share of voiced frames with F0 150-200 Hz", value=float(np.mean((f0s >= 150) & (f0s <= 200))))]
    df = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / "stimulus_check.csv", index=False)
    print(df.round(5).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

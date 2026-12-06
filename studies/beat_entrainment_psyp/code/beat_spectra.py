#!/usr/bin/env python3
"""Narrowband EEG spectra at the binaural-beat frequencies, per session, protocol phase and channel.

Implements section 3 of ../preregistration.md. For the eyes-open baseline and the two task blocks it
cuts the analysis window of each phase, splits the gap-free runs of Muse samples into 10 s segments on
the headband's 256 Hz sample clock, rejects segments with artefacts, takes the median power spectrum
across clean segments (0.1 Hz resolution) and computes the signal-to-noise ratio (SNR) at each frequency
of interest.

Time base: the Muse S samples at a fixed 256 Hz and sends 12-sample Bluetooth packets; the timestamps in
eeg.csv are receive times and wander around the true sample times by tens of milliseconds. Samples are
therefore placed on the sample clock (sample index / 256 Hz) within each gap-free run; timestamps are
used only to select the analysis window and to detect gaps.

Outputs
  --rowdir   participant-level rows (not published): beat_snr_rows.csv, beat_spectra.npz
  --outdir   aggregate data-quality table (published): data_quality.csv

With --inventory-only, only the clean-segment counts are computed (no spectra), so the data quality can
be described before any outcome is looked at.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

FS = 256.0                       # Muse S sample clock, Hz
SEG_SEC = 10.0                   # segment length -> 0.1 Hz resolution
STEP_SEC = 5.0                   # 50 % overlap
MAX_GAP_SEC = 0.025              # a larger timestamp step starts a new run (a lost 12-sample packet adds >= 47 ms)
ABS_UV = 500.0                   # reject a segment with any |sample| above this (as in code/process/eeg.py)
FLAT_SD_UV = 0.10                # reject a flat segment (as in code/process/eeg.py)
MIN_CLEAN_SEGMENTS = 20          # per session x phase x channel, else the cell is missing
CHANNELS = ["TP9", "AF7", "AF8", "TP10"]

# phase key -> (phase_name in timeline_master.csv, seconds trimmed at start, seconds trimmed at end)
PHASES = {
    "baseline": ("eyes_open_resting_baseline", 30.0, 30.0),
    "block1": ("task1_verbal_semantic_10hz", 90.0, 60.0),
    "block2": ("task2_visuospatial_40hz", 90.0, 60.0),
}

# Survey submissions that close the participant-paced stages (end of these phases in timeline_master.csv).
ANCHOR_PHASES = {"B": "baseline_survey_response", "P1": "post_task1_survey_response",
                 "P2": "post_task2_survey_response_and_session_close"}
ACCLIMATION_SEC, BASELINE_SEC, ITEMS_SEC = 150.0, 300.0, 600.0   # timer-controlled stages

# Frequencies of interest. Carriers (Hz) of the audio files: 10 Hz beat = 170 / 180, 40 Hz beat = 134 / 174.
# Above the Nyquist frequency (128 Hz) a pure tone would appear folded at FS - f, if it reached the EEG.
TARGETS = {
    "beat10": 10.0, "beat40": 40.0,
    "control13": 13.0, "control37": 37.0,
    "alias170": FS - 170.0, "alias180": FS - 180.0, "alias134": FS - 134.0, "alias174": FS - 174.0,
}
NB_INNER, NB_OUTER = 0.3, 1.0    # neighbour bins: 0.3 <= |df| <= 1.0 Hz (outside the Hann main lobe of +/- 0.2 Hz)
ALPHA_BAND = (8.0, 12.0)         # alpha-band power per cell, for the alpha adjustment of H2
LOCAL_MAX = 0.2                  # sensitivity: peak within +/- 0.2 Hz of the target

N_SEG = int(round(SEG_SEC * FS))
N_STEP = int(round(STEP_SEC * FS))
FREQS = np.fft.rfftfreq(N_SEG, 1.0 / FS)
_WIN = np.hanning(N_SEG)
_SCALE = 1.0 / (FS * np.sum(_WIN ** 2))


def contiguous_runs(t: np.ndarray, x: np.ndarray) -> list[tuple[int, int]]:
    """Index ranges [i, j) of consecutive valid samples: a run ends at a timestamp step larger than MAX_GAP_SEC,
    a backward step or a missing value (a missing sample is never skipped, which would shift the sample clock)."""
    if len(t) == 0:
        return []
    bad = ~np.isfinite(x)
    breaks = np.where((np.diff(t) > MAX_GAP_SEC) | (np.diff(t) <= 0) | bad[1:] | bad[:-1])[0] + 1
    edges = np.concatenate([[0], breaks, [len(t)]])
    return [(int(a), int(b)) for a, b in zip(edges[:-1], edges[1:]) if b - a > 1 and not bad[a]]


def clean_segments(t: np.ndarray, x: np.ndarray) -> tuple[list[np.ndarray], int, float]:
    """10 s segments on the sample clock that pass the artefact checks, the number of segments tried, and the
    largest deviation (ms) of the receive timestamps from the sample clock within the runs used (QC only)."""
    keep, tried, wander = [], 0, 0.0
    for a, b in contiguous_runs(t, x):
        if b - a < N_SEG:
            continue
        y = x[a:b]                                   # consecutive samples, 1/FS apart on the headband clock
        clock = np.arange(b - a) / FS
        resid = (t[a:b] - t[a]) - clock
        resid -= np.polyval(np.polyfit(clock[::64], resid[::64], 1), clock)   # remove the slow clock drift
        wander = max(wander, float(np.max(np.abs(resid)) * 1000.0))
        for s in range(0, len(y) - N_SEG + 1, N_STEP):
            seg = y[s:s + N_SEG]
            tried += 1
            if np.max(np.abs(seg)) > ABS_UV or np.std(seg) < FLAT_SD_UV:
                continue
            keep.append(seg)
    return keep, tried, wander


def median_spectrum(segments: list[np.ndarray]) -> np.ndarray:
    """Median across segments of the Hann-windowed periodogram of each linearly detrended segment."""
    k = np.arange(N_SEG)
    psd = []
    for seg in segments:
        coef = np.polyfit(k, seg, 1)
        z = (seg - np.polyval(coef, k)) * _WIN
        psd.append(_SCALE * np.abs(np.fft.rfft(z)) ** 2)
    return np.median(np.asarray(psd), axis=0)


def snr_db(spectrum: np.ndarray, f: float, local_max: bool = False) -> tuple[float, float, float]:
    """(power at f, mean neighbour power, SNR in dB); the target is the bin at f, or the peak within LOCAL_MAX."""
    df = np.abs(FREQS - f)
    nb = (df >= NB_INNER - 1e-9) & (df <= NB_OUTER + 1e-9)
    if local_max:
        p = float(np.max(spectrum[df <= LOCAL_MAX + 1e-9]))
    else:
        p = float(spectrum[int(np.argmin(df))])
    noise = float(np.mean(spectrum[nb]))
    return p, noise, float(10.0 * np.log10(p / noise)) if p > 0 and noise > 0 else float("nan")


def phase_windows(timeline: pd.DataFrame, session_id: str) -> dict[str, tuple[float, float]]:
    """Analysis windows (Unix seconds).

    baseline, block1, block2: the reconstructed phase minus the trims (primary windows).
    block1_anchored, block2_anchored: the part of each block that the survey submissions prove to lie inside
    the ten timed items (secondary analysis). With B, P1, P2 the three survey submissions and S the time
    between two submissions not taken by timed stages (participant-paced pages), the items of block 1 start
    between B + 450 s and B + 450 s + S1 and last 600 s; those of block 2 start between P1 and P1 + S2.
    """
    rows = timeline[timeline.session_id == session_id]
    out = {}
    for key, (name, trim_a, trim_b) in PHASES.items():
        r = rows[rows.phase_name == name]
        if r.empty:
            continue
        a = pd.Timestamp(r.start_time_local.iloc[0]).timestamp() + trim_a
        b = pd.Timestamp(r.end_time_local.iloc[0]).timestamp() - trim_b
        if b > a:
            out[key] = (a, b)
    anchor = {}
    for k, name in ANCHOR_PHASES.items():
        r = rows[rows.phase_name == name]
        if not r.empty:
            anchor[k] = pd.Timestamp(r.end_time_local.iloc[0]).timestamp()
    if {"B", "P1"} <= anchor.keys():
        s1 = (anchor["P1"] - anchor["B"]) - (ACCLIMATION_SEC + BASELINE_SEC + ITEMS_SEC)
        a, b = anchor["B"] + ACCLIMATION_SEC + BASELINE_SEC + s1, anchor["B"] + ACCLIMATION_SEC + BASELINE_SEC + ITEMS_SEC
        if s1 >= 0 and b > a:
            out["block1_anchored"] = (a, b)
    if {"P1", "P2"} <= anchor.keys():
        s2 = (anchor["P2"] - anchor["P1"]) - ITEMS_SEC
        a, b = anchor["P1"] + s2, anchor["P1"] + ITEMS_SEC
        if s2 >= 0 and b > a:
            out["block2_anchored"] = (a, b)
    return out


def read_eeg(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    stamps = pd.to_datetime(df["Timestamp"], utc=True, format="ISO8601")
    df["t"] = (stamps - pd.Timestamp("1970-01-01", tz="UTC")).dt.total_seconds()   # unit-safe (pandas >= 3 uses us)
    return df.sort_values("t", kind="stable")


def analyse_session(eeg: pd.DataFrame, windows: dict, inventory_only: bool):
    rows, spectra = [], {}
    for phase, (a, b) in windows.items():
        part = eeg[(eeg.t >= a) & (eeg.t < b)]
        for ch in CHANNELS:
            segs, tried, wander = clean_segments(part.t.to_numpy(), part[ch].to_numpy(dtype=float))
            row = {"phase": phase, "channel": ch, "window_sec": round(b - a, 1),
                   "segments_tried": tried, "segments_clean": len(segs), "timestamp_wander_ms": round(wander, 1),
                   "valid": len(segs) >= MIN_CLEAN_SEGMENTS}
            if row["valid"] and not inventory_only:
                spec = median_spectrum(segs)
                spectra[(phase, ch)] = spec.astype(np.float32)
                band = (FREQS >= ALPHA_BAND[0] - 1e-9) & (FREQS <= ALPHA_BAND[1] + 1e-9)
                row["alpha_power"] = float(np.mean(spec[band]))
                for name, f in TARGETS.items():
                    p, noise, s = snr_db(spec, f)
                    row[f"{name}_power"], row[f"{name}_noise"], row[f"{name}_snr_db"] = p, noise, s
                    row[f"{name}_snr_db_localmax"] = snr_db(spec, f, local_max=True)[2]
            rows.append(row)
    return rows, spectra


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--dataset", type=Path, required=True)
    p.add_argument("--rowdir", type=Path, required=True)
    p.add_argument("--outdir", type=Path, required=True)
    p.add_argument("--inventory-only", action="store_true")
    a = p.parse_args()

    index = pd.read_csv(a.dataset / "metadata/session_index.csv")
    timeline = pd.read_csv(a.dataset / "metadata/timeline_master.csv")
    rows, spectra = [], {}
    for s in index.itertuples():
        path = a.dataset / "sessions" / s.session_id / "physiology/eeg.csv"
        if not (s.has_eeg == 1 and path.exists()):
            continue
        r, sp = analyse_session(read_eeg(path), phase_windows(timeline, s.session_id), a.inventory_only)
        for row in r:
            row.update(session_id=s.session_id, participant_id=s.participant_id,
                       light_condition=s.light_condition, time_cluster=s.time_cluster_code)
        rows += r
        spectra.update({(s.session_id, *k): v for k, v in sp.items()})
        print(f"{s.session_id}: {sum(x['valid'] for x in r)}/{len(r)} phase-channel cells valid")

    df = pd.DataFrame(rows)
    front = ["session_id", "participant_id", "light_condition", "time_cluster", "phase", "channel"]
    df = df[front + [c for c in df.columns if c not in front]]
    a.rowdir.mkdir(parents=True, exist_ok=True)
    a.outdir.mkdir(parents=True, exist_ok=True)
    if not a.inventory_only:
        df.to_csv(a.rowdir / "beat_snr_rows.csv", index=False)
        keys = list(spectra)
        np.savez_compressed(a.rowdir / "beat_spectra.npz", freqs=FREQS.astype(np.float32),
                            keys=np.array(["|".join(k) for k in keys]), spectra=np.stack([spectra[k] for k in keys]))
    quality = (df.groupby(["phase", "channel"])
                 .agg(sessions=("session_id", "nunique"), sessions_valid=("valid", "sum"),
                      window_sec_median=("window_sec", "median"),
                      clean_segments_median=("segments_clean", "median"),
                      clean_fraction_median=("segments_clean", lambda s: float(np.median(
                          s / df.loc[s.index, "segments_tried"].clip(lower=1)))),
                      timestamp_wander_ms_median=("timestamp_wander_ms", "median"),
                      timestamp_wander_ms_max=("timestamp_wander_ms", "max"))
                 .reset_index())
    quality.to_csv(a.outdir / "data_quality.csv", index=False)
    print(quality.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

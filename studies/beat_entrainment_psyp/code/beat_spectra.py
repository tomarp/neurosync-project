#!/usr/bin/env python3
"""Narrowband EEG spectra at the binaural-beat frequencies, per session, protocol phase and channel.

Implements section 3 of ../preregistration.md. For the eyes-open baseline and the two task blocks it
cuts the analysis windows of each phase, splits the gap-free runs of Muse samples into 10 s segments on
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
MAX_GAP_SEC = 0.025              # a larger timestamp step starts a new run
JUMP_SEC = 0.025                 # hidden packet loss: the 1 s median of (timestamp - sample clock) jumps by more
JUMP_WIN = 256                   # samples in each 1 s median
ABS_UV = 500.0                   # reject a segment with any |sample| above this (as in code/process/eeg.py)
FLAT_SD_UV = 0.10                # reject a flat segment (as in code/process/eeg.py)
MIN_CLEAN_SEGMENTS = 20          # per session x phase x channel, else the cell is missing
CHANNELS = ["TP9", "AF7", "AF8", "TP10"]

# Reconstructed phases: phase key -> (phase_name in timeline_master.csv, trim at start, trim at end), seconds.
RECONSTRUCTED = {
    "baseline": ("eyes_open_resting_baseline", 30.0, 30.0),
    "block1": ("task1_verbal_semantic_10hz", 90.0, 60.0),
    "block2": ("task2_visuospatial_40hz", 90.0, 60.0),
}

# Survey submissions (end of these phases in timeline_master.csv): entry survey B, post-task surveys P1, P2.
ANCHOR_PHASES = {"B": "baseline_survey_response", "P1": "post_task1_survey_response",
                 "P2": "post_task2_survey_response_and_session_close"}
ITEMS_SEC = 600.0                # ten timed 60 s items per block
MIN_B_TO_ITEMS1_SEC = 320.0      # least timed content between B and the block-1 items in any archived software
                                 # version (baseline 300 s + timed 20 s introduction; 450 s in the final version)
EARLIEST_ITEMS1_FINAL_SEC = 450.0  # B to the earliest block-1 item in the final version (acclimation + baseline)

# Frequencies of interest. Carriers (Hz) of the audio files: 10 Hz beat = 170 / 180, 40 Hz beat = 134 / 174.
# Above the Nyquist frequency (128 Hz) a pure tone would appear folded at FS - f, if it reached the EEG.
TARGETS = {
    "beat10": 10.0, "beat40": 40.0,
    "control13": 13.0, "control37": 37.0,
    "alias170": FS - 170.0, "alias180": FS - 180.0, "alias134": FS - 134.0, "alias174": FS - 174.0,
}
NB_INNER, NB_OUTER = 0.3, 1.0    # neighbour bins: 0.3 <= |df| <= 1.0 Hz (outside the Hann main lobe of +/- 0.2 Hz)
ALPHA_BAND = (8.0, 12.0)         # alpha-band power per cell (without 9.8-10.2 Hz), for the alpha adjustment of H2
ALPHA_EXCLUDE = (9.8, 10.2)      # the main lobe of a 10 Hz line is not part of the alpha measure
LOCAL_MAX = 0.2                  # sensitivity: peak within +/- 0.2 Hz of the target

N_SEG = int(round(SEG_SEC * FS))
N_STEP = int(round(STEP_SEC * FS))
FREQS = np.fft.rfftfreq(N_SEG, 1.0 / FS)
_WIN = np.hanning(N_SEG)
_SCALE = 1.0 / (FS * np.sum(_WIN ** 2))


def hidden_losses(t: np.ndarray) -> np.ndarray:
    """Samples within 1 s of a hidden packet loss.

    The recorder spreads the timestamps over a lost packet, so a loss does not always show as a timestamp gap;
    it shows as a lasting jump of (timestamp - sample index / FS). A sample is flagged when the median of that
    residual over the next second differs from the median over the previous second by more than JUMP_SEC
    (ordinary wander changes it by less than 20 ms; a lost 12-sample packet by about 47 ms)."""
    n = len(t)
    flag = np.zeros(n, bool)
    if n < 2 * JUMP_WIN + 1:
        return flag
    r = pd.Series((t - t[0]) - np.arange(n) / FS)
    med = r.rolling(JUMP_WIN).median().to_numpy()          # med[i] = median of r[i-JUMP_WIN+1 .. i]
    i = np.arange(JUMP_WIN, n - JUMP_WIN + 1)
    jump = np.abs(med[i + JUMP_WIN - 1] - med[i - 1])         # next second minus previous second, at boundary i
    flag[i[jump > JUMP_SEC]] = True
    return flag


def contiguous_runs(t: np.ndarray, x: np.ndarray, lost: np.ndarray | None = None) -> list[tuple[int, int]]:
    """Index ranges [i, j) of consecutive valid samples: a run ends at a timestamp step larger than MAX_GAP_SEC,
    a backward or repeated timestamp, a missing value or a hidden packet loss (flagged samples are dropped). A
    missing sample is never skipped, which would shift the sample clock."""
    if len(t) == 0:
        return []
    bad = ~np.isfinite(x) if lost is None else (~np.isfinite(x) | lost)
    breaks = np.where((np.diff(t) > MAX_GAP_SEC) | (np.diff(t) <= 0) | bad[1:] | bad[:-1])[0] + 1
    edges = np.concatenate([[0], breaks, [len(t)]])
    return [(int(a), int(b)) for a, b in zip(edges[:-1], edges[1:]) if b - a > 1 and not bad[a]]


def clean_segments(t: np.ndarray, x: np.ndarray, lost: np.ndarray | None = None) -> tuple[list[np.ndarray], int, float]:
    """10 s segments on the sample clock that pass the artefact checks, the number of segments tried, and the
    largest deviation (ms) of the receive timestamps from the sample clock within the runs used (QC only)."""
    keep, tried, wander = [], 0, 0.0
    for a, b in contiguous_runs(t, x, lost):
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

    baseline, block1, block2 (primary): the reconstructed phases minus the trims; the baseline window ends no
    later than B + 450 s (the earliest block-1 item in the final software version).
    block1_anchored, block2_anchored (secondary): the parts of each block that the survey submissions prove
    to lie inside the ten timed items, in every archived version of the presentation software. Survey pages
    are timed and each survey is submitted inside its page, so the block-1 items end before P1 and start at
    least MIN_B_TO_ITEMS1_SEC after B; the block-2 items start after P1 and end before P2. Hence
    block1_anchored = [P1 - 600 s, B + 320 s + 600 s] and block2_anchored = [P2 - 600 s, P1 + 600 s].
    """
    rows = timeline[timeline.session_id == session_id]
    anchor = {}
    for k, name in ANCHOR_PHASES.items():
        r = rows[rows.phase_name == name]
        if not r.empty:
            anchor[k] = pd.Timestamp(r.end_time_local.iloc[0]).timestamp()
    out = {}
    for key, (name, trim_a, trim_b) in RECONSTRUCTED.items():
        r = rows[rows.phase_name == name]
        if r.empty:
            continue
        a = pd.Timestamp(r.start_time_local.iloc[0]).timestamp() + trim_a
        b = pd.Timestamp(r.end_time_local.iloc[0]).timestamp() - trim_b
        if key == "baseline" and "B" in anchor:
            b = min(b, anchor["B"] + EARLIEST_ITEMS1_FINAL_SEC)
        if b > a:
            out[key] = (a, b)
    if {"B", "P1"} <= anchor.keys():
        a, b = anchor["P1"] - ITEMS_SEC, anchor["B"] + MIN_B_TO_ITEMS1_SEC + ITEMS_SEC
        if b > a:
            out["block1_anchored"] = (a, b)
    if {"P1", "P2"} <= anchor.keys():
        a, b = anchor["P2"] - ITEMS_SEC, anchor["P1"] + ITEMS_SEC
        if b > a:
            out["block2_anchored"] = (a, b)
    return out


def read_eeg(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    stamps = pd.to_datetime(df["Timestamp"], utc=True, format="ISO8601")
    df["t"] = (stamps - pd.Timestamp("1970-01-01", tz="UTC")).dt.total_seconds()   # unit-safe (pandas >= 3 uses us)
    return df                    # file order; contiguous_runs splits at any backward or repeated timestamp


def analyse_session(eeg: pd.DataFrame, windows: dict, inventory_only: bool):
    rows, spectra = [], {}
    for phase, (a, b) in windows.items():
        part = eeg[(eeg.t >= a) & (eeg.t < b)]
        t = part.t.to_numpy()
        lost = hidden_losses(t)
        for ch in CHANNELS:
            segs, tried, wander = clean_segments(t, part[ch].to_numpy(dtype=float), lost)
            row = {"phase": phase, "channel": ch, "window_sec": round(b - a, 1), "hidden_losses": int(
                       np.sum(np.diff(lost.astype(int)) == 1)) if len(lost) else 0,
                   "segments_tried": tried, "segments_clean": len(segs), "timestamp_wander_ms": round(wander, 1),
                   "valid": len(segs) >= MIN_CLEAN_SEGMENTS}
            if row["valid"] and not inventory_only:
                spec = median_spectrum(segs)
                spectra[(phase, ch)] = spec.astype(np.float32)
                band = ((FREQS >= ALPHA_BAND[0] - 1e-9) & (FREQS <= ALPHA_BAND[1] + 1e-9)
                        & ~((FREQS >= ALPHA_EXCLUDE[0] - 1e-9) & (FREQS <= ALPHA_EXCLUDE[1] + 1e-9)))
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
                      hidden_loss_events=("hidden_losses", "sum"),
                      timestamp_wander_ms_median=("timestamp_wander_ms", "median"),
                      timestamp_wander_ms_max=("timestamp_wander_ms", "max"))
                 .reset_index())
    quality.to_csv(a.outdir / "data_quality.csv", index=False)
    print(quality.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

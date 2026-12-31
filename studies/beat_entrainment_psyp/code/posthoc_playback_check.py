#!/usr/bin/env python3
"""Manipulation check from the audio track of the session videos. NOT PRE-REGISTERED.

The audio track of each session video contains the beat tracks as narrow spectral lines at their carriers
(170/180 Hz for the 10 Hz beat, 134/174 Hz for the 40 Hz beat). Only the power at these frequencies and at
nearby control frequencies is computed; no speech content is extracted or stored.

Per session:
  playback      10 s windows (5 s step); a carrier pair is "on" when both carriers exceed 15 dB SNR (power at the
                carrier over the mean of the bins 0.3-1.0 Hz away). The main on-interval of each pair (gaps
                shorter than 30 s merged) gives onset, offset, duration and the number of interruptions.
  separation    in the middle of each on-interval, the level of each carrier in the left and right channel
                (dB, other channel minus own channel): dichotic routing at the recording point.
  alignment     video time is aligned to the session clock by placing the post-task survey submission (P1),
                which always falls between the end of the 10 Hz track and the start of the 40 Hz track, at the
                midpoint of that transition; the half-width of the transition is the alignment uncertainty.
  coverage      whether each registered EEG analysis window (block 1, block 2) lies inside the matching
                playback interval, allowing for the alignment uncertainty.

Outputs: results/posthoc/playback_check.csv (aggregate); data/posthoc_playback_rows.csv (per session, not published).
"""

from __future__ import annotations

import subprocess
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

SR = 2000
SEG, STEP = 10.0, 5.0
ON_DB = 15.0
PAIRS = {"beat10": (170.0, 180.0), "beat40": (134.0, 174.0)}


def decode(path: Path, channels: int) -> np.ndarray:
    raw = subprocess.run(["ffmpeg", "-v", "error", "-i", str(path), "-vn", "-ac", str(channels), "-ar", str(SR),
                          "-f", "f32le", "-"], capture_output=True, check=True).stdout
    return np.frombuffer(raw, np.float32).reshape(-1, channels)


def line_snr(P, f, f0):
    i = int(np.argmin(np.abs(f - f0)))
    d = np.abs(f - f[i])
    nb = (d >= 0.3) & (d <= 1.0)
    return 10 * np.log10(P[i] / P[nb].mean())


def intervals(on: np.ndarray, t: np.ndarray, merge=30.0):
    """Main contiguous on-interval (merging gaps < merge s) and the number of interruptions inside it."""
    if not on.any():
        return None
    idx = np.where(on)[0]
    runs, start, prev = [], idx[0], idx[0]
    for i in idx[1:]:
        if t[i] - t[prev] > merge:
            runs.append((start, prev))
            start = i
        prev = i
    runs.append((start, prev))
    a, b = max(runs, key=lambda r: t[r[1]] - t[r[0]])
    inside = on[a:b + 1]
    gaps = int(np.sum(np.diff(inside.astype(int)) == -1))
    return t[a], t[b] + SEG, gaps


def main() -> int:
    index = pd.read_csv(DS / "metadata/session_index.csv")
    timeline = pd.read_csv(DS / "metadata/timeline_master.csv")
    rows = []
    N = int(SEG * SR)
    w = np.hanning(N)
    f = np.fft.rfftfreq(N, 1 / SR)
    for s in index.itertuples():
        vid = DS / "sessions" / s.session_id / "video/session_video.mkv"
        if not vid.exists():
            continue
        x = decode(vid, 2)
        mono = x.mean(axis=1)
        starts = np.arange(0, len(mono) - N, int(STEP * SR))
        t = starts / SR
        snr = {c: [] for p in PAIRS.values() for c in p}
        for k in starts:
            P = np.abs(np.fft.rfft(mono[k:k + N] * w)) ** 2
            for c in snr:
                snr[c].append(line_snr(P, f, c))
        snr = {c: np.array(v) for c, v in snr.items()}
        row = dict(session_id=s.session_id, has_eeg=int(s.has_eeg), video_min=len(mono) / SR / 60)
        iv = {}
        for name, (c1, c2) in PAIRS.items():
            on = (snr[c1] > ON_DB) & (snr[c2] > ON_DB)
            r = intervals(on, t)
            row[f"{name}_detected"] = r is not None
            if r:
                iv[name] = r
                row[f"{name}_onset_s"], row[f"{name}_offset_s"], row[f"{name}_interruptions"] = r
                row[f"{name}_duration_s"] = r[1] - r[0]
                row[f"{name}_median_snr_db"] = float(np.median(np.minimum(snr[c1], snr[c2])[on]))
                # interaural separation at the middle of the interval
                mid = int(((r[0] + r[1]) / 2) * SR)
                seg = x[mid:mid + N]
                PL = np.abs(np.fft.rfft(seg[:, 0] * w)) ** 2
                PR = np.abs(np.fft.rfft(seg[:, 1] * w)) ** 2
                i1, i2 = int(np.argmin(np.abs(f - c1))), int(np.argmin(np.abs(f - c2)))
                row[f"{name}_left_carrier_RminusL_db"] = 10 * np.log10(PR[i1] / PL[i1])
                row[f"{name}_right_carrier_LminusR_db"] = 10 * np.log10(PL[i2] / PR[i2])
        row["order_ok"] = ("beat10" in iv and "beat40" in iv and iv["beat10"][0] < iv["beat40"][0])
        # alignment via P1 and coverage of the EEG analysis windows
        if row["order_ok"] and s.has_eeg == 1:
            win = bs.phase_windows(timeline, s.session_id)
            tl = timeline[timeline.session_id == s.session_id]
            p1 = tl[tl.phase_name == bs.ANCHOR_PHASES["P1"]]
            if len(p1) and "block1" in win and "block2" in win:
                p1t = pd.to_datetime(p1["end_time_local"].iloc[0], utc=True)
                p1s = (p1t - pd.Timestamp("1970-01-01", tz="UTC")).total_seconds()
                trans_a, trans_b = iv["beat10"][1], iv["beat40"][0]
                half = max(0.0, (trans_b - trans_a) / 2)
                off = p1s - (trans_a + trans_b) / 2           # session clock = video time + off
                row["transition_s"] = trans_b - trans_a
                for blk, name in (("block1", "beat10"), ("block2", "beat40")):
                    a, b = win[blk][0] - off, win[blk][1] - off
                    on_a, on_b = iv[name][0], iv[name][1]
                    row[f"{blk}_window_inside"] = bool(a >= on_a - half and b <= on_b + half)
                    row[f"{blk}_window_inside_strict"] = bool(a >= on_a + half and b <= on_b - half)
                    row[f"{blk}_margin_start_s"] = a - on_a
                    row[f"{blk}_margin_end_s"] = on_b - b
        rows.append(row)
        print(s.session_id, {k: (round(v, 1) if isinstance(v, float) else v) for k, v in row.items()
                             if k.endswith(("detected", "duration_s", "inside", "transition_s"))}, flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(STUDY / "data/posthoc_playback_rows.csv", index=False)
    e = df[df.has_eeg == 1]
    agg = [("sessions with video audio", len(df)), ("sessions with EEG and video", len(e)),
           ("10 Hz carriers detected", int(df.beat10_detected.sum())),
           ("40 Hz carriers detected", int(df.beat40_detected.sum())),
           ("10 Hz before 40 Hz", int(df.order_ok.sum())),
           ("10 Hz playback duration, median s", float(df.beat10_duration_s.median())),
           ("10 Hz playback duration, min s", float(df.beat10_duration_s.min())),
           ("40 Hz playback duration, median s", float(df.beat40_duration_s.median())),
           ("40 Hz playback duration, min s", float(df.beat40_duration_s.min())),
           ("interruptions within 10 Hz playback, sessions with any", int((df.beat10_interruptions > 0).sum())),
           ("interruptions within 40 Hz playback, sessions with any", int((df.beat40_interruptions > 0).sum())),
           ("carrier SNR in the audio track, median dB (10 Hz pair)", float(df.beat10_median_snr_db.median())),
           ("carrier SNR in the audio track, median dB (40 Hz pair)", float(df.beat40_median_snr_db.median())),
           ("interaural separation, median dB (other minus own channel), 10 Hz left carrier",
            float(df.beat10_left_carrier_RminusL_db.median())),
           ("interaural separation, median dB, 10 Hz right carrier", float(df.beat10_right_carrier_LminusR_db.median())),
           ("interaural separation, median dB, 40 Hz left carrier", float(df.beat40_left_carrier_RminusL_db.median())),
           ("interaural separation, median dB, 40 Hz right carrier", float(df.beat40_right_carrier_LminusR_db.median())),
           ("transition between tracks, median s", float(e.transition_s.median()) if "transition_s" in e else np.nan)]
    for blk in ("block1", "block2"):
        col = f"{blk}_window_inside"
        if col in e:
            agg.append((f"{blk} EEG window inside matching playback (within alignment uncertainty)",
                        int(e[col].fillna(False).sum())))
            agg.append((f"{blk} EEG window inside matching playback (strict)",
                        int(e[f"{blk}_window_inside_strict"].fillna(False).sum())))
            agg.append((f"{blk} sessions evaluated", int(e[col].notna().sum())))
    out = pd.DataFrame(agg, columns=["quantity", "value"])
    OUT.mkdir(parents=True, exist_ok=True)
    out.to_csv(OUT / "playback_check.csv", index=False)
    print(out.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

#!/usr/bin/env python3
"""Check the pipeline on synthetic EEG with a known answer, before it is run on participant data.

The synthetic sessions reproduce the acquisition of the real files: the headband samples at a fixed rate
(256 Hz on its own clock, 50 ppm off the computer clock) and delivers 12-sample Bluetooth packets; each
sample's timestamp is the packet's receive time, which wanders around the true sample time (slowly varying
delay, SD about 8 ms). The signal has pink background noise, an alpha rhythm (random narrowband process,
individual peak frequency drawn around 10 Hz with SD 0.5 Hz: the hard case for a 10 Hz test) that is stronger
during the verbal block by an amount that varies between participants, lost packets (gaps) and artefact
bursts, and one hidden packet loss per session (a lost packet whose timestamps the recorder smooths over, so
no timestamp gap shows; the analysis must still split the run there). The timeline has the three survey
submissions and
participant-paced pages around the timed stages, as in the dataset. Two scenarios:

  effect  a weak 40 Hz line during the timed items of block 2 only, no 10 Hz line. Expected: H1 supported
          and frequency-specific, H2 not supported (despite the stronger alpha in block 1), controls and
          carrier aliases unremarkable, the anchored-window analysis also detects the line.
  effect10  a weak 10 Hz line during the timed items of block 1 only. Expected: H2 supported after the alpha
          adjustment, H1 not supported.
  null    no line at all. Expected: neither hypothesis supported (no false positive).

The effect scenario also shows why the sample clock is used: interpolating the samples onto their receive
timestamps (the time base of the first draft of the plan) smears the 40 Hz line.

Run: python studies/beat_entrainment_psyp/code/test_synthetic.py
"""

from __future__ import annotations

import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import beat_spectra as bs  # noqa: E402

RNG = np.random.default_rng(20261206)
FS_DEVICE = 256.0 * (1 + 50e-6)   # headband sample rate measured on the computer clock
PACKET = 12
LINE_UV = 0.35                    # 40 Hz line amplitude during the block-2 items (background RMS about 10 uV)
LINE10_UV = 1.0                   # 10 Hz line amplitude during the block-1 items (effect10 scenario)

# Session layout (s). Timed: acclimation 150, baseline 300, items 600 per block. Participant-paced: the
# block introductions and the surveys after each block.
INTRO1, SURVEY1, INTRO2, SURVEY2 = 30.0, 200.0, 25.0, 190.0


def pink(n: int) -> np.ndarray:
    f = np.fft.rfftfreq(n, 1 / 256.0)
    spec = (RNG.normal(size=len(f)) + 1j * RNG.normal(size=len(f))) / np.sqrt(np.maximum(f, 0.5))
    x = np.fft.irfft(spec, n)
    return 10 * x / x.std()


def alpha(n: int, iaf: float) -> np.ndarray:
    """Random narrowband rhythm: Gaussian spectral peak at iaf (SD 0.6 Hz), unit RMS."""
    f = np.fft.rfftfreq(n, 1 / 256.0)
    spec = (RNG.normal(size=len(f)) + 1j * RNG.normal(size=len(f))) * np.exp(-0.5 * ((f - iaf) / 0.6) ** 2)
    x = np.fft.irfft(spec, n)
    return x / x.std()


def receive_timestamps(t_true: np.ndarray) -> np.ndarray:
    """Packet receive times: last sample's true time + slowly wandering delay, spread back over the packet."""
    n_pk = int(np.ceil(len(t_true) / PACKET))
    delay = np.empty(n_pk)
    d = 0.0
    for k in range(n_pk):                                        # AR(1) wander, SD about 8 ms
        d = 0.995 * d + RNG.normal(0, 0.008 * np.sqrt(1 - 0.995 ** 2))
        delay[k] = 0.03 + d + RNG.normal(0, 0.001)
    stamps = np.empty_like(t_true)
    for k in range(n_pk):
        i0, i1 = k * PACKET, min((k + 1) * PACKET, len(t_true))
        arrive = t_true[i1 - 1] + delay[k]
        stamps[i0:i1] = arrive - (i1 - 1 - np.arange(i0, i1)) * 0.00375
    return np.maximum.accumulate(stamps + np.arange(len(stamps)) * 1e-9)


def session(start: pd.Timestamp, line_uv: float, line10_uv: float) -> tuple[pd.DataFrame, list[dict]]:
    p1 = 150 + 300 + INTRO1 + 600 + SURVEY1
    p2 = p1 + INTRO2 + 600 + SURVEY2
    items1, items2 = (450 + INTRO1, 450 + INTRO1 + 600), (p1 + INTRO2, p1 + INTRO2 + 600)
    n = int(p2 * FS_DEVICE)
    t = np.arange(n) / FS_DEVICE                                  # true sample times (computer clock)
    in1 = (t >= 450) & (t < p1 - SURVEY1)
    iaf = RNG.normal(10.0, 0.5)
    gain = np.where(in1, np.exp(RNG.normal(np.log(1.3), 0.25)), 1.0) * 6.0     # alpha RMS 6 uV, higher in block 1
    x = np.vstack([pink(n) + gain * alpha(n, iaf) for _ in range(4)]).T
    if line_uv:
        on = (t >= items2[0]) & (t < items2[1])
        x[on] += line_uv * np.sin(2 * np.pi * 40.0 * t[on])[:, None]
    if line10_uv:
        on = (t >= items1[0]) & (t < items1[1])
        x[on] += line10_uv * np.sin(2 * np.pi * 10.0 * t[on])[:, None]
    stamps = receive_timestamps(t)
    keep = np.ones(n, bool)
    for a, b in (items1, items2):                                 # one lost stretch and one artefact per block
        g = int(RNG.uniform(a + 100, b - 100) * FS_DEVICE) // PACKET * PACKET
        keep[g:g + 10 * PACKET] = False
        h = int(RNG.uniform(a + 100, b - 100) * FS_DEVICE)
        x[h:h + 250] += 900.0
    # Hidden packet loss in the block-2 items: the packet's samples are lost, and the following timestamps are
    # smoothed over the loss so that no step exceeds the gap rule (as the real recorder does).
    h = int(RNG.uniform(items2[0] + 150, items2[1] - 150) * FS_DEVICE) // PACKET * PACKET
    keep[h:h + PACKET] = False
    span = slice(h - PACKET, h + 11 * PACKET)          # spread over about half a second
    idx = np.arange(span.start, span.stop)
    idx = idx[keep[idx]]
    stamps[idx] = np.linspace(stamps[idx[0]], stamps[idx[-1]], len(idx))
    # Reconstructed phases (as in timeline_master.csv) and the three survey submissions (phase ends).
    phases = [("baseline_survey_response", -300, 0), ("acclimation", 0, 150),
              ("eyes_open_resting_baseline", 150, 450), ("task1_verbal_semantic_10hz", 450, p1 - SURVEY1),
              ("post_task1_survey_response", p1 - SURVEY1, p1), ("task2_visuospatial_40hz", p1, p2 - SURVEY2),
              ("post_task2_survey_response_and_session_close", p2 - SURVEY2, p2)]
    iso = lambda s: (start + pd.Timedelta(seconds=s)).strftime("%Y-%m-%dT%H:%M:%S.%f") + "+01:00"
    rows = [{"phase_name": name, "start_time_local": iso(a), "end_time_local": iso(b)} for name, a, b in phases]
    stamp_text = (start + pd.to_timedelta(stamps[keep], unit="s")).strftime("%Y-%m-%dT%H:%M:%S.%f") + "+01:00"
    eeg = pd.DataFrame({"Timestamp": stamp_text, "TP9": x[keep, 0], "AF7": x[keep, 1],
                        "AF8": x[keep, 2], "TP10": x[keep, 3]})
    return eeg, rows


def build(root: Path, n_sessions: int, line_uv: float, line10_uv: float = 0.0) -> None:
    index, timeline = [], []
    for i in range(n_sessions):
        sid = f"S{i + 1:02d}_{'red' if i % 2 else 'blue'}_t{i % 4 + 1}"
        start = pd.Timestamp("2030-01-01 09:00:00") + pd.Timedelta(hours=i)
        eeg, rows = session(start, line_uv, line10_uv)
        d = root / "sessions" / sid / "physiology"
        d.mkdir(parents=True)
        eeg.to_csv(d / "eeg.csv", index=False)
        index.append({"session_id": sid, "participant_id": sid[:3], "light_condition": sid.split("_")[1],
                      "time_cluster_code": sid[-2:], "has_eeg": 1})
        timeline += [{"session_id": sid, **r} for r in rows]
    (root / "metadata").mkdir()
    pd.DataFrame(index).to_csv(root / "metadata/session_index.csv", index=False)
    pd.DataFrame(timeline).to_csv(root / "metadata/timeline_master.csv", index=False)


def snr40_on_timestamps(root: Path) -> float:
    """Mean block-2 SNR at 40 Hz (TP9) if the samples are interpolated onto their receive timestamps."""
    timeline = pd.read_csv(root / "metadata/timeline_master.csv")
    out = []
    for path in sorted((root / "sessions").glob("*/physiology/eeg.csv")):
        sid = path.parts[-3]
        eeg = bs.read_eeg(path)
        a, b = bs.phase_windows(timeline, sid)["block2"]
        part = eeg[(eeg.t >= a) & (eeg.t < b)]
        t, x = part.t.to_numpy(), part.TP9.to_numpy(dtype=float)
        segs = []
        for i, j in bs.contiguous_runs(t, x):
            grid = np.arange(t[i], t[j - 1], 1 / bs.FS)
            y = np.interp(grid, t[i:j], x[i:j])
            segs += [y[s:s + bs.N_SEG] for s in range(0, len(y) - bs.N_SEG + 1, bs.N_STEP)
                     if np.max(np.abs(y[s:s + bs.N_SEG])) <= bs.ABS_UV]
        out.append(bs.snr_db(bs.median_spectrum(segs), 40.0)[2])
    return float(np.mean(out))


def run_scenario(name: str, line_uv: float, n_sessions: int = 20, line10_uv: float = 0.0) -> bool:
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        build(root / "dataset", n_sessions, line_uv, line10_uv)

        def run(*args):
            r = subprocess.run([sys.executable, *map(str, args)], capture_output=True, text=True)
            if r.returncode:
                raise SystemExit(r.stderr)

        run(HERE / "beat_spectra.py", "--dataset", root / "dataset", "--rowdir", root / "rows", "--outdir", root / "out")
        run(HERE / "beat_statistics.py", "--rowdir", root / "rows", "--outdir", root / "out")
        primary = pd.read_csv(root / "out/primary_tests.csv").set_index("hypothesis")
        secondary = pd.read_csv(root / "out/secondary_tests.csv").set_index("test")
        null = pd.read_csv(root / "out/frequency_null.csv").set_index("hypothesis")
        artefact = pd.read_csv(root / "out/artefact_check.csv")
        concl = pd.read_csv(root / "out/conclusions.csv").set_index("hypothesis")
        quality = pd.read_csv(root / "out/data_quality.csv")
        models = pd.read_csv(root / "out/robustness_models.csv").set_index("hypothesis")
        rows = pd.read_csv(root / "rows/beat_snr_rows.csv")

        checks = {
            "all phase-channel cells valid": bool((quality.sessions_valid == quality.sessions).all()),
            "anchored windows present for every session": bool(
                rows[rows.phase.str.endswith("_anchored")].session_id.nunique() == n_sessions),
            "hidden packet loss detected in every session": bool(
                (rows[(rows.phase == "block2") & (rows.channel == "TP9")].hidden_losses > 0).all()),
            "37 Hz control unremarkable": bool(secondary.loc["control37_block2_vs_block1", "p"] > 0.01),
            "no carrier pickup flagged": not bool(artefact.pickup_flag.any()),
        }
        if line10_uv > 0:
            checks.update({
                "H2 (10 Hz) supported after the alpha adjustment": bool(primary.loc["H2_10Hz", "supported"]),
                "conclusion: frequency-specific response at 10 Hz": concl.loc["H2_10Hz", "conclusion"].startswith(
                    "frequency-specific"),
            })
        else:
            checks["H2 (10 Hz) not supported"] = not bool(primary.loc["H2_10Hz", "supported"])
            checks["H2 tested for equivalence"] = ("tost_p" in primary.columns
                                                   and not np.isnan(primary.loc["H2_10Hz", "tost_p"]))
        if line_uv > 0:
            stamp_snr = snr40_on_timestamps(root / "dataset")
            clock_snr = float(rows[(rows.phase == "block2") & (rows.channel == "TP9")].beat40_snr_db.mean())
            print(f"   block-2 SNR at 40 Hz, TP9: sample clock {clock_snr:.2f} dB, "
                  f"interpolated on receive timestamps {stamp_snr:.2f} dB")
            checks.update({
                "H1 (40 Hz) supported": bool(primary.loc["H1_40Hz", "supported"]),
                "40 Hz frequency-specific (global and local null)": bool(null.loc["H1_40Hz", "frequency_specific"]),
                "conclusion: frequency-specific response at 40 Hz": concl.loc["H1_40Hz", "conclusion"].startswith(
                    "frequency-specific"),
                "anchored windows detect the 40 Hz line": bool(
                    secondary.loc["H1_40Hz_anchored_windows", "p"] < 0.05
                    and secondary.loc["H1_40Hz_anchored_windows", "mean_diff_db"] > 0),
                "mixed model: positive 40 Hz effect": bool(models.loc["H1_40Hz", "estimate_db"] > 0
                                                           and models.loc["H1_40Hz", "p_two_sided"] < 0.05),
                "sample clock beats timestamp interpolation by > 1 dB": clock_snr - stamp_snr > 1.0,
            })
        else:
            checks["H1 (40 Hz) not supported"] = not bool(primary.loc["H1_40Hz", "supported"])
        print(f"== scenario: {name} (40 Hz line {line_uv} uV)")
        cols = ["n", "mean_diff_db", "dz", "p_holm", "alpha_adj_intercept_db", "alpha_adj_p", "supported"]
        print(primary[cols].to_string())
        print(concl[["conclusion"]].to_string())
        for label, ok in checks.items():
            print(f"{'PASS' if ok else 'FAIL'}  {label}")
        return all(checks.values())


def main() -> int:
    results = [run_scenario("effect", LINE_UV), run_scenario("effect10", 0.0, line10_uv=LINE10_UV),
               run_scenario("null", 0.0)]
    return 0 if all(results) else 1


if __name__ == "__main__":
    raise SystemExit(main())

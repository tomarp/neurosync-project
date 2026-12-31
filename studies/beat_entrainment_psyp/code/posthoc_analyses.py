#!/usr/bin/env python3
"""Post-hoc analyses of the beat-entrainment study. NOT PRE-REGISTERED.

Run after the registered analysis (preregistration DOI 10.5281/zenodo.24889696), to help interpret its null
result. Nothing here changes the registered conclusions. Sections:

  P1  Time base: SNR of the 50 and 100 Hz mains lines, and recovery of an injected 40 / 10 Hz sinusoid, with
      the samples on the headband's sample clock (registered method) versus interpolated onto the Bluetooth
      receive timestamps (common practice).
  P2  (superseded by posthoc_sensitivity.py, whose power is centred on the null and averaged over injection
      draws) Single-draw injection contrasts; kept for the time-base comparison at 0.15 and 0.30 uV.
  P3  Stricter artefact rejection (|sample| > 150 and > 100 uV instead of 500 uV).
  P4  Bayes factors for the registered contrasts: JZS (r = 0.5-1) and half-normal priors on the mean SNR
      difference in dB (SD 0.2-0.8 dB).
  P5  Per-participant detection: the beat frequency ranked against the participant's own SNR at the bins
      0.5-3.0 Hz away (the registered local window), in the beat block and in the other block.
  P7  Harmonics (20 Hz for the 10 Hz beat, 80 Hz for the 40 Hz beat), 90 % CIs of the registered contrasts and
      of the alpha-adjusted 10 Hz contrast, and the nature of the large transients on the temporal channels.
  P6  Audibility and screening from the questionnaires: acoustic ratings after each block, hearing screening,
      and (exploratory) association between rated noisiness and the registered contrasts.

Outputs: results/posthoc/*.csv (aggregate), data/posthoc_*.csv (participant level, not published).
Run: python studies/beat_entrainment_psyp/code/posthoc_analyses.py   (about 5 minutes)
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import integrate, stats
from scipy.signal import butter, sosfiltfilt

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
ROOT = STUDY.parents[1]
DS = ROOT / "data/dataset"
sys.path.insert(0, str(HERE))
import beat_spectra as bs  # noqa: E402

OUT = STUDY / "results/posthoc"
ROWS = STUDY / "data"
TP = ["TP9", "TP10"]
AMPS = [0.0, 0.05, 0.10, 0.15, 0.20, 0.30, 0.50]          # injected peak amplitude, uV (sample-clock pipeline)
AMPS_TS = [0.0, 0.15, 0.30]                              # same, timestamp-interpolation pipeline
STRICT = [150.0, 100.0]                                  # stricter rejection thresholds, uV
FREQS_OUT = {"f10": 10.0, "f40": 40.0, "f50": 50.0, "f100": 100.0}
INJECT = {"block1": 10.0, "block2": 40.0}
SEED = 20261208
N_BOOT = 2000


# ----------------------------------------------------------------------------------------------- EEG pass
def segments(t, x, lost, timestamps: bool, abs_uv: float) -> list[np.ndarray]:
    """Clean 10 s segments as in beat_spectra.clean_segments; with timestamps=True each gap-free run is first
    interpolated onto a uniform 256 Hz grid laid over its receive timestamps."""
    keep = []
    for a, b in bs.contiguous_runs(t, x, lost):
        if b - a < bs.N_SEG:
            continue
        y = x[a:b]
        if timestamps:
            tt = t[a:b]
            grid = tt[0] + np.arange(int(np.floor((tt[-1] - tt[0]) * bs.FS)) + 1) / bs.FS
            y = np.interp(grid, tt, y)
        for s in range(0, len(y) - bs.N_SEG + 1, bs.N_STEP):
            seg = y[s:s + bs.N_SEG]
            if np.max(np.abs(seg)) > abs_uv or np.std(seg) < bs.FLAT_SD_UV:
                continue
            keep.append(seg)
    return keep


HP_SOS = butter(4, 1.0, btype="highpass", fs=bs.FS, output="sos")
EMG_BAND = (20.0, 45.0)          # muscle-artefact band for the adaptive rule (38-42 Hz left out: the 40 Hz target)
EMG_Z = 3.0
CLEANING = {                     # rule -> (high-pass 1 Hz before the amplitude check, amplitude limit uV, EMG rule)
    "registered": (False, 500.0, False),
    "highpass_100uV": (True, 100.0, False),
    "emg_outliers": (False, 500.0, True),
    "highpass_100uV_and_emg": (True, 100.0, True),
}


def cleaned_segments(t, x, lost, highpass: bool, abs_uv: float, emg: bool) -> list[np.ndarray]:
    """Segments on the sample clock with alternative rejection rules. With highpass, each gap-free run is
    filtered (1 Hz, 4th-order Butterworth, zero phase) before the amplitude check, so slow drifts no longer
    trigger it; the spectra at 10 and 40 Hz are unaffected by the filter. With emg, a segment is also rejected
    if its log power at 20-45 Hz (without 38-42 Hz) exceeds the cell median by more than 3 robust SD."""
    keep = []
    for a, b in bs.contiguous_runs(t, x, lost):
        if b - a < bs.N_SEG:
            continue
        y = sosfiltfilt(HP_SOS, x[a:b]) if highpass else x[a:b]
        for s in range(0, len(y) - bs.N_SEG + 1, bs.N_STEP):
            seg = y[s:s + bs.N_SEG]
            if np.max(np.abs(seg)) > abs_uv or np.std(seg) < bs.FLAT_SD_UV:
                continue
            keep.append(seg)
    if emg and len(keep) >= 3:
        f = bs.FREQS
        band = (f >= EMG_BAND[0]) & (f <= EMG_BAND[1]) & ~((f >= 38.0) & (f <= 42.0))
        k = np.arange(bs.N_SEG)
        lp = np.array([np.log(np.mean(np.abs(np.fft.rfft((s - np.polyval(np.polyfit(k, s, 1), k)) * bs._WIN))[band] ** 2))
                       for s in keep])
        mad = 1.4826 * np.median(np.abs(lp - np.median(lp)))
        if mad > 0:
            keep = [s for s, v in zip(keep, lp) if (v - np.median(lp)) / mad <= EMG_Z]
    return keep


def cleaning_pass() -> pd.DataFrame:
    """Registered contrasts under alternative artefact rules, on the real data and with a 0.15 uV injection."""
    index = pd.read_csv(DS / "metadata/session_index.csv")
    timeline = pd.read_csv(DS / "metadata/timeline_master.csv")
    rng = np.random.default_rng(SEED + 1)
    rows = []
    for s in index.itertuples():
        path = DS / "sessions" / s.session_id / "physiology/eeg.csv"
        if not (s.has_eeg == 1 and path.exists()):
            continue
        eeg = bs.read_eeg(path)
        win = {k: v for k, v in bs.phase_windows(timeline, s.session_id).items() if k in INJECT}
        for ph, (a, b) in win.items():
            m = ((eeg.t >= a) & (eeg.t < b)).to_numpy()
            idx = np.where(m)[0]
            t = eeg.t.to_numpy()[m]
            lost = bs.hidden_losses(t)
            sine = np.sin(2 * np.pi * INJECT[ph] * idx / bs.FS + rng.uniform(0, 2 * np.pi))
            for ch in TP:
                x0 = eeg[ch].to_numpy(dtype=float)[m]
                for rule, (hp, abs_uv, emg) in CLEANING.items():
                    for amp in (0.0, 0.15):
                        segs = cleaned_segments(t, x0 + amp * sine, lost, hp, abs_uv, emg)
                        row = dict(session_id=s.session_id, phase=ph, channel=ch, rule=rule, amp_uv=amp,
                                   segments=len(segs), valid=len(segs) >= bs.MIN_CLEAN_SEGMENTS)
                        if row["valid"]:
                            spec = bs.median_spectrum(segs)
                            row["f10"], row["f40"] = bs.snr_db(spec, 10.0)[2], bs.snr_db(spec, 40.0)[2]
                        rows.append(row)
        print(f"{s.session_id} cleaning done", flush=True)
    return pd.DataFrame(rows)


def artefact_profile() -> pd.DataFrame:
    """Amplitude profile of the 10 s segments (1 Hz high-passed) per channel: ongoing amplitude (robust SD)
    versus brief excursions (segment maximum, share of samples above 100 uV)."""
    index = pd.read_csv(DS / "metadata/session_index.csv")
    timeline = pd.read_csv(DS / "metadata/timeline_master.csv")
    res = []
    for s in index.itertuples():
        path = DS / "sessions" / s.session_id / "physiology/eeg.csv"
        if not (s.has_eeg == 1 and path.exists()):
            continue
        eeg = bs.read_eeg(path)
        win = bs.phase_windows(timeline, s.session_id)
        for ph in ("baseline", "block1", "block2"):
            if ph not in win:
                continue
            a, b = win[ph]
            m = ((eeg.t >= a) & (eeg.t < b)).to_numpy()
            t = eeg.t.to_numpy()[m]
            lost = bs.hidden_losses(t)
            for ch in bs.CHANNELS:
                x = eeg[ch].to_numpy(dtype=float)[m]
                for r0, r1 in bs.contiguous_runs(t, x, lost):
                    if r1 - r0 < bs.N_SEG:
                        continue
                    y = sosfiltfilt(HP_SOS, x[r0:r1])
                    for k in range(0, len(y) - bs.N_SEG + 1, bs.N_STEP):
                        seg = y[k:k + bs.N_SEG]
                        res.append((s.session_id, ch, np.abs(seg).max(),
                                    1.4826 * np.median(np.abs(seg - np.median(seg))), (np.abs(seg) > 100).mean()))
    d = pd.DataFrame(res, columns=["session_id", "channel", "max_abs", "robust_sd", "share_over_100"])
    out = []
    for ch, g in d.groupby("channel"):
        out.append(dict(channel=ch, segments=len(g), robust_sd_median_uv=g.robust_sd.median(),
                        segment_max_median_uv=g.max_abs.median(),
                        pct_segments_max_over_100uv=100 * (g.max_abs > 100).mean(),
                        pct_segments_max_over_150uv=100 * (g.max_abs > 150).mean(),
                        pct_segments_max_over_500uv=100 * (g.max_abs > 500).mean(),
                        pct_samples_over_100uv_median_segment=100 * g.share_over_100.median()))
    return pd.DataFrame(out)


def p3b_cleaning(df: pd.DataFrame) -> pd.DataFrame:
    out = []
    for (rule, amp), g in df.groupby(["rule", "amp_uv"], sort=False):
        for h, (v, on, off, _, _) in HYP.items():
            d = contrast(g, v, on, off)
            cells = g[g.channel.isin(TP)]
            out.append(dict(rule=rule, amp_uv=amp, hypothesis=h, **describe(d),
                            segments_median=cells.segments.median(), cells_valid=int(cells.valid.sum()),
                            cells_total=len(cells)))
    return pd.DataFrame(out)


def eeg_pass() -> pd.DataFrame:
    index = pd.read_csv(DS / "metadata/session_index.csv")
    timeline = pd.read_csv(DS / "metadata/timeline_master.csv")
    rng = np.random.default_rng(SEED)
    variants = ([("clock", a, bs.ABS_UV) for a in AMPS] + [("timestamps", a, bs.ABS_UV) for a in AMPS_TS]
                + [("clock", 0.0, u) for u in STRICT])
    rows = []
    for s in index.itertuples():
        path = DS / "sessions" / s.session_id / "physiology/eeg.csv"
        if not (s.has_eeg == 1 and path.exists()):
            continue
        eeg = bs.read_eeg(path)
        win = {k: v for k, v in bs.phase_windows(timeline, s.session_id).items() if k in INJECT}
        phase0 = {ph: rng.uniform(0, 2 * np.pi) for ph in INJECT}
        for ph, (a, b) in win.items():
            m = ((eeg.t >= a) & (eeg.t < b)).to_numpy()
            idx = np.where(m)[0]
            t = eeg.t.to_numpy()[m]
            lost = bs.hidden_losses(t)
            sine = np.sin(2 * np.pi * INJECT[ph] * idx / bs.FS + phase0[ph])   # on the headband's sample clock
            for ch in TP:
                x0 = eeg[ch].to_numpy(dtype=float)[m]
                for mode, amp, abs_uv in variants:
                    segs = segments(t, x0 + amp * sine, lost, mode == "timestamps", abs_uv)
                    row = dict(session_id=s.session_id, participant_id=s.participant_id, phase=ph, channel=ch,
                               mode=mode, amp_uv=amp, abs_uv=abs_uv, segments=len(segs),
                               valid=len(segs) >= bs.MIN_CLEAN_SEGMENTS)
                    if row["valid"]:
                        spec = bs.median_spectrum(segs)
                        for k, f in FREQS_OUT.items():
                            row[k] = bs.snr_db(spec, f)[2]
                    rows.append(row)
        print(f"{s.session_id} done", flush=True)
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------------ helpers
def contrast(df: pd.DataFrame, value: str, on: str, off: str, phase_col="phase") -> pd.Series:
    """Registered contrast: per participant, mean over the temporal channels valid in both phases of on - off."""
    d = df[df.valid & df.channel.isin(TP)]
    w = d.pivot_table(index=["session_id", "channel"], columns=phase_col, values=value)
    if on not in w or off not in w:
        return pd.Series(dtype=float)
    w = w[[on, off]].dropna()
    return (w[on] - w[off]).groupby(level=0).mean()


def describe(d: pd.Series) -> dict:
    n = len(d)
    t = stats.ttest_1samp(d, 0.0, alternative="greater")
    ci = stats.t.interval(0.95, n - 1, loc=d.mean(), scale=d.std(ddof=1) / np.sqrt(n))
    return dict(n=n, mean_db=d.mean(), sd_db=d.std(ddof=1), ci95_low=ci[0], ci95_high=ci[1],
                dz=d.mean() / d.std(ddof=1), p_one_sided=t.pvalue)


def boot_power(d: np.ndarray, rng, alpha=0.025) -> float:
    n = len(d)
    hits = 0
    for _ in range(N_BOOT):
        s = d[rng.integers(0, n, n)]
        sd = s.std(ddof=1)
        if sd > 0 and stats.t.sf(s.mean() / (sd / np.sqrt(n)), n - 1) < alpha:
            hits += 1
    return hits / N_BOOT


def jzs_bf10(d: np.ndarray, r: float, one_sided: bool) -> float:
    n = len(d)
    t = d.mean() / (d.std(ddof=1) / np.sqrt(n))
    nu = n - 1
    lik = lambda delta: stats.nct.pdf(t, nu, delta * np.sqrt(n))   # noqa: E731
    if one_sided:
        m1 = integrate.quad(lambda dl: lik(dl) * 2 * stats.cauchy.pdf(dl, 0, r), 0, np.inf)[0]
    else:
        m1 = integrate.quad(lambda dl: lik(dl) * stats.cauchy.pdf(dl, 0, r), -np.inf, np.inf)[0]
    return m1 / stats.t.pdf(t, nu)


HYP = {"H1_40Hz": ("f40", "block2", "block1", "beat40_snr_db", 40.0),
       "H2_10Hz": ("f10", "block1", "block2", "beat10_snr_db", 10.0)}


# ------------------------------------------------------------------------------------------------ sections
def p1_p2_p3(df: pd.DataFrame, rng) -> dict[str, pd.DataFrame]:
    clock0 = df[(df["mode"] == "clock") & (df.amp_uv == 0) & (df.abs_uv == bs.ABS_UV)]
    ts0 = df[(df["mode"] == "timestamps") & (df.amp_uv == 0)]

    # P1 mains lines: per valid cell, sample clock vs timestamps
    key = ["session_id", "phase", "channel"]
    m = clock0.merge(ts0, on=key, suffixes=("_clock", "_ts"))
    m = m[m.valid_clock & m.valid_ts]
    mains = []
    for f in ("f50", "f100"):
        diff = m[f"{f}_clock"] - m[f"{f}_ts"]
        per_part = diff.groupby(m.session_id).mean()
        mains.append(dict(line_hz=FREQS_OUT[f], cells=len(m), participants=per_part.size,
                          snr_clock_mean_db=m[f"{f}_clock"].mean(), snr_timestamps_mean_db=m[f"{f}_ts"].mean(),
                          loss_mean_db=per_part.mean(), loss_sd_db=per_part.std(ddof=1),
                          loss_min_db=per_part.min(), loss_max_db=per_part.max(),
                          p_wilcoxon=stats.wilcoxon(per_part).pvalue,
                          cells_above_3db_clock=int((m[f"{f}_clock"] > 3).sum()),
                          cells_above_3db_timestamps=int((m[f"{f}_ts"] > 3).sum())))

    # P1 + P2 injection: contrast and power per pipeline and amplitude
    sens, part = [], []
    for mode, amps in (("clock", AMPS), ("timestamps", AMPS_TS)):
        for amp in amps:
            g = df[(df["mode"] == mode) & (df.amp_uv == amp) & (df.abs_uv == bs.ABS_UV)]
            for h, (v, on, off, _, _) in HYP.items():
                d = contrast(g, v, on, off)
                row = dict(pipeline=mode, amp_uv=amp, hypothesis=h, **describe(d),
                           power_boot=boot_power(d.to_numpy(), rng))
                sens.append(row)
                part += [dict(pipeline=mode, amp_uv=amp, hypothesis=h, session_id=k, d_db=x) for k, x in d.items()]
    # P3 stricter rejection
    strict = []
    for abs_uv in [bs.ABS_UV] + STRICT:
        g = df[(df["mode"] == "clock") & (df.amp_uv == 0) & (df.abs_uv == abs_uv)]
        for h, (v, on, off, _, _) in HYP.items():
            d = contrast(g, v, on, off)
            cells = g[g.channel.isin(TP)]
            strict.append(dict(reject_above_uv=abs_uv, hypothesis=h, **describe(d),
                               segments_median=cells.segments.median(), cells_valid=int(cells.valid.sum()),
                               cells_total=len(cells)))
    return dict(timebase_mains=pd.DataFrame(mains), sensitivity=pd.DataFrame(sens),
                strict_rejection=pd.DataFrame(strict), _participant_sensitivity=pd.DataFrame(part))


def p4_bayes() -> pd.DataFrame:
    rows = pd.read_csv(ROWS / "beat_snr_rows.csv")
    out = []
    for h, (_, on, off, value, _) in HYP.items():
        d = contrast(rows, value, on, off).to_numpy()
        for r in (0.5, 0.707, 1.0):
            for one in (True, False):
                bf = jzs_bf10(d, r, one)
                out.append(dict(hypothesis=h, n=len(d), prior=f"JZS Cauchy r = {r} (d_z)",
                                test="one-sided" if one else "two-sided", bf10=bf, bf01=1 / bf))
        n, m, sd = len(d), d.mean(), d.std(ddof=1)
        t = m / (sd / np.sqrt(n))
        for scale in (0.2, 0.4, 0.8):   # half-normal prior on the mean SNR difference in dB
            m1 = integrate.quad(lambda mu: stats.nct.pdf(t, n - 1, mu / (sd / np.sqrt(n)))
                                * 2 * stats.norm.pdf(mu, 0, scale), 0, np.inf)[0]
            bf = m1 / stats.t.pdf(t, n - 1)
            out.append(dict(hypothesis=h, n=n, prior=f"half-normal SD {scale} dB (mean difference)",
                            test="one-sided", bf10=bf, bf01=1 / bf))
    return pd.DataFrame(out)


def p5_individual() -> tuple[pd.DataFrame, pd.DataFrame]:
    z = np.load(ROWS / "beat_spectra.npz")
    F, S = z["freqs"].astype(float), z["spectra"].astype(float)
    spec = {tuple(k.split("|")): s for k, s in zip(z["keys"], S)}
    sessions = sorted({k[0] for k in spec})

    def snr_at(s, i):
        d = np.abs(F - F[i])
        nb = (d >= bs.NB_INNER - 1e-6) & (d <= bs.NB_OUTER + 1e-6)
        return 10 * np.log10(s[i] / s[nb].mean())

    rows = []
    for h, (_, on, off, _, f0) in HYP.items():
        idx = np.where(np.abs(F - f0) <= 3.0 + 1e-6)[0]          # registered local window 0.5-3.0 Hz
        tgt = int(np.argmin(np.abs(F - f0)))
        null = idx[np.abs(F[idx] - f0) > 0.5 + 1e-6]
        for sid in sessions:
            chans = [c for c in TP if (sid, on, c) in spec and (sid, off, c) in spec]
            if not chans:
                continue
            for ph in (on, off):
                curve = {i: np.mean([snr_at(spec[(sid, ph, c)], i) for c in chans]) for i in [tgt, *null]}
                exceed = sum(curve[i] >= curve[tgt] for i in null)
                rows.append(dict(hypothesis=h, session_id=sid, phase=ph, beat_block=ph == on,
                                 snr_target_db=curve[tgt], p_empirical=(1 + exceed) / (1 + len(null))))
    ind = pd.DataFrame(rows)
    summ = []
    for h, g in ind.groupby("hypothesis"):
        w = g.pivot_table(index="session_id", columns="beat_block", values="p_empirical")
        on_sig, off_sig = (w[True] <= 0.05), (w[False] <= 0.05)
        n = len(w)
        k = 1 + int(((np.abs(F - f0) > 0.5 + 1e-6) & (np.abs(F - f0) <= 3.0 + 1e-6)).sum())
        level = np.floor(0.05 * k) / k                                   # attainable level <= .05 with k ranks
        b = int((on_sig & ~off_sig).sum()); c = int((~on_sig & off_sig).sum())
        summ.append(dict(hypothesis=h, n=n, detected_beat_block=int(on_sig.sum()),
                         detected_other_block=int(off_sig.sum()), expected_by_chance=level * n,
                         p_binomial_beat_block=stats.binom.sf(on_sig.sum() - 1, n, level),
                         p_mcnemar_exact=stats.binomtest(b, b + c, 0.5).pvalue if b + c else 1.0,
                         min_attainable_p=1 / k,
                         median_p_beat_block=w[True].median(), median_p_other_block=w[False].median(),
                         ks_p_uniform_beat_block=stats.kstest(w[True], "uniform").pvalue,
                         ks_p_uniform_other_block=stats.kstest(w[False], "uniform").pvalue,
                         p_wilcoxon_beat_lt_other=stats.wilcoxon(w[True], w[False], alternative="less").pvalue))
    return pd.DataFrame(summ), ind


def rating(v):
    try:
        return int(str(v).split(":")[0])
    except ValueError:
        return np.nan


def p6_surveys() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    idx = pd.read_csv(DS / "metadata/session_index.csv")
    acc, screen = [], []
    for sid in idx.session_id:
        sdir = DS / "sessions" / sid / "surveys"
        pre = sdir / "survey_pre_experiment.csv"
        if pre.exists():
            p = pd.read_csv(pre).iloc[0]
            screen.append(dict(session_id=sid, **{k: p.get(c) for k, c in (
                ("hearing_impairment", "do_you_have_any_known_hearing_impairments"),
                ("neurological_condition", "do_you_have_any_neurological_conditions"),
                ("medication", "are_you_currently_taking_any_medications_that_might_affect_your_mood_or_cognitive_function"))}))
        for blk in (1, 2):
            f = sdir / f"survey_post_task{blk}.csv"
            if not f.exists():
                continue
            q = pd.read_csv(f).iloc[0]
            assess = [c for c in q.index if "assess_the_acoustics" in c][0]
            satis = [c for c in q.index if "satisfied_are_you_with_the_acoustics" in c][0]
            pref = [c for c in q.index if "prefer_the_acoustic" in c][0]
            acc.append(dict(session_id=sid, block=f"block{blk}", acoustics=rating(q[assess]),
                            satisfaction=rating(q[satis]), preference=rating(q[pref])))
    acc, screen = pd.DataFrame(acc), pd.DataFrame(screen)

    aud = []
    labels = {"acoustics": {1: "very noisy", 2: "noisy", 3: "neutral", 4: "quiet", 5: "very quiet"},
              "preference": {1: "louder", 2: "no change", 3: "quieter"}}
    for item, lab in labels.items():
        for blk, g in acc.groupby("block"):
            for k, name in lab.items():
                aud.append(dict(item=item, block=blk, response=name, n=int((g[item] == k).sum()), of=len(g)))
    for col in ("hearing_impairment", "neurological_condition", "medication"):
        for v, n in screen[col].value_counts().items():
            aud.append(dict(item=f"screen_{col}", block="entry", response=v, n=int(n), of=len(screen)))

    rows = pd.read_csv(ROWS / "beat_snr_rows.csv")
    assoc = []
    for h, (_, on, off, value, _) in HYP.items():
        d = contrast(rows, value, on, off).rename("d").reset_index()
        g = d.merge(acc[acc.block == on], on="session_id")
        rho, p = stats.spearmanr(g.acoustics, g.d)
        q = g.preference == 3
        mw = stats.mannwhitneyu(g.d[q], g.d[~q]) if q.any() and (~q).any() else None
        assoc.append(dict(hypothesis=h, rated_block=on, n=len(g), spearman_rho_noisiness=-rho, p_spearman=p,
                          n_prefer_quieter=int(q.sum()), mean_d_prefer_quieter=g.d[q].mean(),
                          mean_d_others=g.d[~q].mean(), p_mannwhitney=mw.pvalue if mw else np.nan))
    return pd.DataFrame(aud), pd.DataFrame(assoc), acc


def p7_extras() -> pd.DataFrame:
    """Harmonics, 90 % CIs, alpha-adjusted equivalence (all from registered outputs)."""
    rows = pd.read_csv(ROWS / "beat_snr_rows.csv")
    z = np.load(ROWS / "beat_spectra.npz")
    F = z["freqs"].astype(float)
    spec = {tuple(k.split("|")): s.astype(float) for k, s in zip(z["keys"], z["spectra"])}
    out = []
    for h, (_, on, off, value, f0) in HYP.items():
        d = contrast(rows, value, on, off)
        n = len(d)
        ci = stats.t.interval(0.90, n - 1, loc=d.mean(), scale=d.std(ddof=1) / np.sqrt(n))
        out.append(dict(analysis="registered contrast, 90% CI", hypothesis=h, n=n, estimate_db=d.mean(),
                        ci90_low=ci[0], ci90_high=ci[1], p=np.nan))
        fh = 2 * f0                                  # second harmonic
        vals = []
        for sid in sorted({k[0] for k in spec}):
            chans = [c for c in TP if (sid, on, c) in spec and (sid, off, c) in spec]
            if not chans:
                continue
            def snr(sv):
                i = int(np.argmin(np.abs(F - fh)))
                dd = np.abs(F - fh)
                nb = (dd >= 0.3 - 1e-6) & (dd <= 1.0 + 1e-6)
                return 10 * np.log10(sv[i] / sv[nb].mean())
            vals.append(np.mean([snr(spec[(sid, on, c)]) - snr(spec[(sid, off, c)]) for c in chans]))
        v = np.array(vals)
        t = stats.ttest_1samp(v, 0.0, alternative="greater")
        ci = stats.t.interval(0.90, len(v) - 1, loc=v.mean(), scale=v.std(ddof=1) / np.sqrt(len(v)))
        out.append(dict(analysis=f"second harmonic {fh:.0f} Hz, beat block - other block", hypothesis=h,
                        n=len(v), estimate_db=v.mean(), ci90_low=ci[0], ci90_high=ci[1], p=t.pvalue))
    prim = pd.read_csv(STUDY / "results/primary_tests.csv").set_index("hypothesis")
    r = prim.loc["H2_10Hz"]
    est, se, df_ = r.alpha_adj_intercept_db, r.alpha_adj_se, int(r.alpha_adj_n) - 2
    tc = stats.t.ppf(0.95, df_)
    b = r.tost_bound_db
    p_tost = max(stats.t.sf((est + b) / se, df_), stats.t.cdf((est - b) / se, df_))
    out.append(dict(analysis="alpha-adjusted 10 Hz contrast (intercept), 90% CI; TOST vs registered bound",
                    hypothesis="H2_10Hz", n=int(r.alpha_adj_n), estimate_db=est, ci90_low=est - tc * se,
                    ci90_high=est + tc * se, p=p_tost))
    return pd.DataFrame(out)


def artefact_transients() -> pd.DataFrame:
    """Duration of the excursions beyond 100 uV (1 Hz high-passed) on each channel, and the band power of
    segments with excursions relative to segments without (1-4 Hz movement/pressure vs 20-45 Hz muscle)."""
    index = pd.read_csv(DS / "metadata/session_index.csv")
    timeline = pd.read_csv(DS / "metadata/timeline_master.csv")
    f = np.fft.rfftfreq(bs.N_SEG, 1 / bs.FS)
    lo, hi = (f >= 1) & (f <= 4), (f >= 20) & (f <= 45)
    w = np.hanning(bs.N_SEG)
    rec = []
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
            for ch in bs.CHANNELS:
                x = eeg[ch].to_numpy(dtype=float)[m]
                for r0, r1 in bs.contiguous_runs(t, x, lost):
                    if r1 - r0 < bs.N_SEG:
                        continue
                    y = sosfiltfilt(HP_SOS, x[r0:r1])
                    for k in range(0, len(y) - bs.N_SEG + 1, bs.N_SEG):
                        seg = y[k:k + bs.N_SEG]
                        over = np.abs(seg) > 100
                        edges = np.diff(np.r_[0, over.astype(int), 0])
                        durs = (np.where(edges == -1)[0] - np.where(edges == 1)[0]) / bs.FS * 1000
                        P = np.abs(np.fft.rfft((seg - seg.mean()) * w)) ** 2
                        rec.append(dict(channel=ch, has=over.any(), n_episodes=len(durs),
                                        dur_median_ms=np.median(durs) if len(durs) else np.nan,
                                        p_lo=P[lo].mean(), p_hi=P[hi].mean()))
    d = pd.DataFrame(rec)
    out = []
    for ch, g in d.groupby("channel"):
        a, b = g[g.has], g[~g.has]
        out.append(dict(channel=ch, segments=len(g), pct_with_excursion=100 * g.has.mean(),
                        episodes_per_affected_segment_median=a.n_episodes.median() if len(a) else np.nan,
                        episode_duration_median_ms=a.dur_median_ms.median() if len(a) else np.nan,
                        lowband_1_4hz_ratio_db=10 * np.log10(a.p_lo.median() / b.p_lo.median()) if len(a) and len(b) else np.nan,
                        muscle_20_45hz_ratio_db=10 * np.log10(a.p_hi.median() / b.p_hi.median()) if len(a) and len(b) else np.nan))
    return pd.DataFrame(out)


def instrument_line() -> pd.DataFrame:
    """The steady line near 42.7 Hz (2 x 256/12 Hz, the second harmonic of the 21.33 Hz packet rate)."""
    z = np.load(ROWS / "beat_spectra.npz")
    F = z["freqs"].astype(float)
    rec = []
    for k, sv in zip(z["keys"], z["spectra"].astype(float)):
        sid, ph, ch = k.split("|")
        i = int(np.argmin(np.abs(F - 42.7)))
        d = np.abs(F - F[i])
        nb = (d >= 0.3 - 1e-6) & (d <= 1.0 + 1e-6)
        rec.append(dict(session_id=sid, phase=ph, channel=ch, snr=10 * np.log10(sv[i] / sv[nb].mean())))
    d = pd.DataFrame(rec)
    d = d[d.phase.isin(["baseline", "block1", "block2"])]
    out = [dict(scope="sessions with the line > 3 dB on any channel and phase", value=d[d.snr > 3].session_id.nunique(),
                of=d.session_id.nunique())]
    for ch, g in d.groupby("channel"):
        out.append(dict(scope=f"median SNR (dB) at 42.7 Hz, {ch}", value=g.snr.median(), of=len(g)))
    for ph, g in d[d.channel.isin(TP)].groupby("phase"):
        out.append(dict(scope=f"median SNR (dB) at 42.7 Hz, TP9/TP10, {ph}", value=g.snr.median(), of=len(g)))
    return pd.DataFrame(out)


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    cache = ROWS / "posthoc_eeg_rows.csv"
    if cache.exists() and "--rerun" not in sys.argv:
        df = pd.read_csv(cache)
    else:
        df = eeg_pass()
        df.to_csv(cache, index=False)
    res = p1_p2_p3(df, rng)
    res["_participant_sensitivity"].to_csv(ROWS / "posthoc_participant_sensitivity.csv", index=False)
    for k in ("timebase_mains", "sensitivity", "strict_rejection"):
        res[k].to_csv(ROWS / f"posthoc_{k}.csv", index=False)           # superseded or not reported: kept local
    ccache = ROWS / "posthoc_cleaning_rows.csv"
    if ccache.exists() and "--rerun" not in sys.argv:
        cdf = pd.read_csv(ccache)
    else:
        cdf = cleaning_pass()
        cdf.to_csv(ccache, index=False)
    p3b_cleaning(cdf).to_csv(OUT / "cleaning_robustness.csv", index=False)
    if not (OUT / "artefact_profile.csv").exists() or "--rerun" in sys.argv:
        artefact_profile().to_csv(OUT / "artefact_profile.csv", index=False)
    p4_bayes().to_csv(OUT / "bayes_factors.csv", index=False)
    p7_extras().to_csv(OUT / "extras_harmonics_ci.csv", index=False)
    instrument_line().to_csv(OUT / "instrument_line.csv", index=False)
    if not (OUT / "artefact_transients.csv").exists() or "--rerun" in sys.argv:
        artefact_transients().to_csv(OUT / "artefact_transients.csv", index=False)
    summ, ind = p5_individual()
    summ.to_csv(OUT / "individual_detection.csv", index=False)
    ind.to_csv(ROWS / "posthoc_individual.csv", index=False)
    aud, assoc, acc = p6_surveys()
    aud.to_csv(ROWS / "posthoc_audibility_screening.csv", index=False)   # very small cells: kept local
    assoc.to_csv(OUT / "audibility_association.csv", index=False)
    pd.set_option("display.width", 220)
    for f in sorted(OUT.glob("*.csv")):
        print(f"\n== {f.name}")
        print(pd.read_csv(f).round(3).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

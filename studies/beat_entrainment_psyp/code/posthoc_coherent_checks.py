#!/usr/bin/env python3
"""Adversarial checks of the phase-coherent 40 Hz result. NOT PRE-REGISTERED.

The coherent statistic of posthoc_sensitivity.py (run-wise coherent sum of 10 s segment spectra, maximum
within +-0.008 Hz, SNR against pseudo-target centres 0.3-1.0 Hz away) is computed at many centre frequencies
and in several contrasts, with parameters fixed before these checks were run:

  specificity   block 2 - block 1 at every 0.5 Hz from 30 to 50 Hz (and 40.0): where does 40 Hz rank?
  controls      block 2 - baseline (no audio) and block 1 - baseline at 40 Hz; frontal channels (AF7/AF8)
  artefacts     products of an electrical nonlinearity acting on the 40 Hz-beat carriers (134, 174 Hz):
                2*134-174 = 94 Hz, 2*174-134 = 214 -> folded 42 Hz, 134+174 = 308 -> folded 52 Hz; folded
                carriers 122 and 82 Hz. Any of these present in block 2 only would indicate pickup.
  time course   first versus second half of each block (40 Hz, temporal channels)

Output: results/posthoc/coherent_checks.csv
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
DS = STUDY.parents[1] / "data/dataset"
OUT = STUDY / "results/posthoc"
sys.path.insert(0, str(HERE))
import beat_spectra as bs  # noqa: E402
from posthoc_sensitivity import FINE, N, PAD, WIN, NIDX, clean_segments  # noqa: E402

FS = bs.FS
SEARCH = 0.008
NBS = np.round(np.arange(0.30, 1.0001, 0.05), 2)
CENTRES = sorted(set(np.round(np.arange(30.0, 50.01, 0.5), 2)) | {10.0, 40.0, 42.0, 52.0, 82.0, 94.0, 122.0})
ROBUST = [(0.004, (0.3, 1.0)), (0.016, (0.3, 1.0)), (0.008, (0.5, 1.5)), (0.016, (0.5, 1.5))]
DOCUMENTED = {f"P{i:02d}" for i in range(28, 41)}        # sessions with archived playback code


def search_for(centre):
    return 0.004 if centre < 20 else SEARCH


def coherent_snr(segs, centre, search=None, nb=(0.30, 1.0)):
    """Coherent SNR (dB) at a centre: run-wise coherent sums on a fine grid, max within +-search, against the
    mean of the maxima at pseudo-target centres nb[0]-nb[1] Hz away (0.05 Hz spacing)."""
    if not segs:
        return np.nan
    search = search_for(centre) if search is None else search
    NBS = np.round(np.arange(nb[0], nb[1] + 1e-4, 0.05), 2)
    runs = np.array([r for r, _, _ in segs])
    g = np.array([gg for _, gg, _ in segs], dtype=float)
    cs = np.concatenate([[centre], centre - NBS, centre + NBS])
    steps = np.arange(-search, search + 1e-12, FINE)
    fine = (cs[:, None] + steps[None, :]).ravel()
    lo, hi = int(np.floor((centre - nb[1] - 0.1) * 100)), int(np.ceil((centre + nb[1] + 0.1) * 100))
    grid = np.arange(lo, hi + 1) / 100.0
    Xs = []
    for _, _, seg in segs:
        z = (seg - np.polyval(np.polyfit(NIDX, seg, 1), NIDX)) * WIN
        Xs.append(np.fft.rfft(z, n=N * PAD)[lo:hi + 1])
    Xs = np.array(Xs)
    Xf = np.array([np.interp(fine, grid, r.real) + 1j * np.interp(fine, grid, r.imag) for r in Xs])
    XP = Xf * np.exp(-2j * np.pi * g[:, None] * fine[None, :] / FS)
    P = sum(np.abs(XP[runs == r].sum(axis=0)) ** 2 for r in np.unique(runs))
    Pc = P.reshape(len(cs), len(steps)).max(axis=1)
    return 10 * np.log10(Pc[0] / Pc[1:].mean())


def main() -> int:
    index = pd.read_csv(DS / "metadata/session_index.csv")
    timeline = pd.read_csv(DS / "metadata/timeline_master.csv")
    rows = []
    for s in index.itertuples():
        path = DS / "sessions" / s.session_id / "physiology/eeg.csv"
        if not (s.has_eeg == 1 and path.exists()):
            continue
        eeg = bs.read_eeg(path)
        win = bs.phase_windows(timeline, s.session_id)
        segs = {}
        for ph in ("baseline", "block1", "block2"):
            if ph not in win:
                continue
            a, b = win[ph]
            m = ((eeg.t >= a) & (eeg.t < b)).to_numpy()
            t = eeg.t.to_numpy()[m]
            lost = bs.hidden_losses(t)
            for ch in bs.CHANNELS:
                sg = clean_segments(t, eeg[ch].to_numpy(dtype=float)[m], lost)
                if len(sg) >= bs.MIN_CLEAN_SEGMENTS:
                    segs[(ph, ch)] = sg
                    if ph != "baseline" and ch in ("TP9", "TP10"):
                        half = (sg[0][1] + sg[-1][1]) / 2
                        for part, sel in (("first_half", [x for x in sg if x[1] < half]),
                                          ("second_half", [x for x in sg if x[1] >= half])):
                            rows.append(dict(session_id=s.session_id, phase=f"{ph}_{part}", channel=ch, centre=40.0,
                                             snr=coherent_snr(sel, 40.0)))
        for (ph, ch), sg in segs.items():
            if ph != "baseline" and ch in ("TP9", "TP10"):
                for sw, nb in ROBUST:
                    rows.append(dict(session_id=s.session_id, phase=ph, channel=ch, centre=40.0,
                                     variant=f"search {sw} Hz, neighbours {nb[0]}-{nb[1]} Hz",
                                     snr=coherent_snr(sg, 40.0, sw, nb)))
                runs = {}
                for r, g, _ in sg:
                    runs.setdefault(r, []).append(g)
                for r, gs in runs.items():
                    rows.append(dict(session_id=s.session_id, phase=ph, channel=ch, centre=np.nan,
                                     variant="run_length", snr=(max(gs) - min(gs)) / FS + 10.0))
            centres = CENTRES if (ph != "baseline" and ch in ("TP9", "TP10")) else [40.0, 10.0]
            if ph == "baseline" and ch in ("TP9", "TP10"):
                centres = [40.0, 10.0]
            if ch in ("AF7", "AF8"):
                centres = [40.0, 37.0, 10.0, 13.0]
            for c in centres:
                rows.append(dict(session_id=s.session_id, phase=ph, channel=ch, centre=c, snr=coherent_snr(sg, c)))
        print(f"{s.session_id} done", flush=True)
    df = pd.DataFrame(rows)
    if "variant" not in df:
        df["variant"] = np.nan
    df.to_csv(STUDY / "data/posthoc_coherent_checks_rows.csv", index=False)
    base = df[df.variant.isna()]

    def contrast(on, off, centre, chans=("TP9", "TP10"), data=None, sessions=None):
        data = base if data is None else data
        d = data[(data.centre == centre) & data.channel.isin(chans)]
        if sessions is not None:
            d = d[d.session_id.str[:3].isin(sessions)]
        w = d.pivot_table(index=["session_id", "channel"], columns="phase", values="snr")
        if on not in w or off not in w:
            return np.array([])
        w = w[[on, off]].dropna()
        return (w[on] - w[off]).groupby(level=0).mean().to_numpy()

    out = []
    for c in CENTRES:
        v = contrast("block2", "block1", c)
        t = stats.ttest_1samp(v, 0)
        out.append(dict(check="specificity/artefact: block 2 - block 1", centre_hz=c, channels="TP9+TP10", n=len(v),
                        mean_db=v.mean(), t=t.statistic, p_two_sided=t.pvalue))
    for on, off, c, ch, lab in (("block2", "baseline", 40.0, ("TP9", "TP10"), "40 Hz block - baseline"),
                                ("block1", "baseline", 40.0, ("TP9", "TP10"), "10 Hz block - baseline (40 Hz)"),
                                ("block1", "baseline", 10.0, ("TP9", "TP10"), "10 Hz block - baseline (10 Hz)"),
                                ("block2", "block1", 40.0, ("AF7", "AF8"), "frontal: block 2 - block 1"),
                                ("block2", "block1", 37.0, ("AF7", "AF8"), "frontal control 37 Hz"),
                                ("block1", "block2", 10.0, ("AF7", "AF8"), "frontal: block 1 - block 2 (10 Hz)"),
                                ("block2_first_half", "block1_first_half", 40.0, ("TP9", "TP10"), "first halves"),
                                ("block2_second_half", "block1_second_half", 40.0, ("TP9", "TP10"), "second halves")):
        v = contrast(on, off, c, ch)
        t = stats.ttest_1samp(v, 0)
        out.append(dict(check=lab, centre_hz=c, channels="+".join(ch), n=len(v), mean_db=v.mean(),
                        t=t.statistic, p_two_sided=t.pvalue))
    for ch in ("TP9", "TP10"):
        v = contrast("block2", "block1", 40.0, (ch,))
        t = stats.ttest_1samp(v, 0)
        out.append(dict(check=f"single channel {ch}: block 2 - block 1", centre_hz=40.0, channels=ch, n=len(v),
                        mean_db=v.mean(), t=t.statistic, p_two_sided=t.pvalue))
    v = contrast("block2", "block1", 40.0, sessions=DOCUMENTED)
    t = stats.ttest_1samp(v, 0)
    out.append(dict(check="documented playback (13 sessions): block 2 - block 1", centre_hz=40.0,
                    channels="TP9+TP10", n=len(v), mean_db=v.mean(), t=t.statistic, p_two_sided=t.pvalue))
    for sw, nb in ROBUST:
        lab = f"search {sw} Hz, neighbours {nb[0]}-{nb[1]} Hz"
        v = contrast("block2", "block1", 40.0, data=df[df.variant == lab])
        t = stats.ttest_1samp(v, 0)
        out.append(dict(check=f"robustness: {lab}", centre_hz=40.0, channels="TP9+TP10", n=len(v), mean_db=v.mean(),
                        t=t.statistic, p_two_sided=t.pvalue))
    rl = df[df.variant == "run_length"].snr
    out.append(dict(check="gap-free run length (s), task blocks, TP channels: median", centre_hz=np.nan,
                    channels="TP9+TP10", n=len(rl), mean_db=rl.median(), t=np.nan, p_two_sided=np.nan))
    res = pd.DataFrame(out)
    spec = res[(res.check.str.startswith("specificity")) & (res.centre_hz >= 30) & (res.centre_hz <= 48.5)]
    nul = spec[spec.centre_hz != 40.0]
    res.loc[len(res)] = dict(check="null calibration: 37 centres 30-48.5 Hz except 40 (mean, SD of t in t column)",
                             centre_hz=np.nan, channels="TP9+TP10", n=len(nul), mean_db=nul.mean_db.mean(),
                             t=nul.t.std(ddof=1), p_two_sided=np.nan)
    t40 = float(spec[spec.centre_hz == 40.0].t.iloc[0])
    others = spec[spec.centre_hz != 40.0]
    wide = res[(res.check.str.startswith("specificity")) & (res.centre_hz >= 30) & (res.centre_hz <= 50)
               & (res.centre_hz != 40.0)]
    res["rank_note"] = ""
    res.loc[(res.centre_hz == 40.0) & res.check.str.startswith("specificity"), "rank_note"] = (
        f"t at 40 Hz exceeded by {int((others.t >= t40).sum())} of {len(others)} centres 30-48.5 Hz; "
        f"by {int((wide.t >= t40).sum())} of {len(wide)} centres 30-50 Hz (49-50 Hz neighbours reach the mains line)")
    OUT.mkdir(parents=True, exist_ok=True)
    res.to_csv(OUT / "coherent_checks.csv", index=False)
    pd.set_option("display.width", 200)
    print(res.round(3).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

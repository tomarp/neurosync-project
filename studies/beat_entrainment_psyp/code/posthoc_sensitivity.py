#!/usr/bin/env python3
"""Sensitivity and phase-coherent detection of a beat-frequency response. NOT PRE-REGISTERED.

Supersedes section P2 of posthoc_analyses.py (whose bootstrap was not centred on the null).

For every session, task block and temporal channel, the clean 10 s segments of the registered pipeline
(sample clock, gap-free runs, +-500 uV rule, linear detrend, Hann window) are transformed once. A sinusoid
injected into the real EEG then enters analytically, X_k(f) + A * S_k(f), so many amplitudes, phases and
frequency offsets can be evaluated. Two detectors are compared:

  registered  median over segments of the power spectrum (0.1 Hz bins); SNR = target bin / mean of the bins
              0.3-1.0 Hz away (exactly the registered outcome; checked against beat_snr_rows.csv)
  coherent    within each gap-free run, the segment spectra are summed coherently with their phase referenced
              to the run start, P(f) = sum_runs |sum_k X_k(f) exp(-i 2 pi f g_k / fs)|^2, on a 0.0005 Hz grid.
              Because the audio and EEG clocks are not synchronised, the statistic at a centre frequency is
              the maximum within +-SEARCH Hz; SNR = target maximum / mean of the maxima at pseudo-target
              centres 0.3-1.0 Hz away (same search, so the bias of the maximum cancels).

Injected response: sin(2 pi f0 (1 + eps) n / fs + phi) on the sample clock in the beat block, with phi uniform
and eps uniform +-50 ppm (unknown audio-vs-EEG clock offset), J draws per participant.

Power for amplitude A is estimated by resampling participants: each resampled participant contributes the
null-centred observed contrast (d0_i - mean d0) plus the increment of one random injection draw
(d_i(A, j) - d0_i); one-sided t test at alpha = .025 (Holm worst case). At A = 0 power equals alpha.

Also (real data, A = 0): coherent contrasts between blocks, within-block tests of the target against
pseudo-targets, and per-participant detection.

Outputs: results/posthoc/sensitivity.csv, coherent_detection.csv, coherent_individual.csv (aggregate);
data/posthoc_sensitivity_rows.npz (participant level, not published).
Run: python studies/beat_entrainment_psyp/code/posthoc_sensitivity.py  (several minutes)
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
ROWS = STUDY / "data"
sys.path.insert(0, str(HERE))
import beat_spectra as bs  # noqa: E402

FS, N = bs.FS, bs.N_SEG
PAD = 10                                     # zero padding -> 0.01 Hz grid
TP = ["TP9", "TP10"]
TARGETS = {"H1_40Hz": (40.0, "block2", "block1", 0.008), "H2_10Hz": (10.0, "block1", "block2", 0.004)}
AMPS = [0.0, 0.025, 0.05, 0.075, 0.10, 0.15, 0.20, 0.30, 0.50]
J = 10                                       # injection draws (phase, clock offset) per participant
PPM = 50e-6
FINE = 0.0005                                # coherent grid step, Hz
NB = (0.3, 1.0)                              # registered neighbourhood
LOCAL = (0.5, 3.0)                           # registered local null window (per-participant ranks)
CENTRE_STEP = 0.05
SEED = 20261209
N_BOOT = 2000
WIN = np.hanning(N)
NIDX = np.arange(N)


def clean_segments(t, x, lost):
    """(run id, start index in window, segment) for the registered clean segments."""
    out = []
    for r, (a, b) in enumerate(bs.contiguous_runs(t, x, lost)):
        if b - a < N:
            continue
        for s in range(0, b - a - N + 1, bs.N_STEP):
            seg = x[a + s:a + s + N]
            if np.max(np.abs(seg)) > bs.ABS_UV or np.std(seg) < bs.FLAT_SD_UV:
                continue
            out.append((r, a + s, seg))
    return out


def _dirichlet(theta: np.ndarray) -> np.ndarray:
    """sum_{n=0}^{N-1} exp(-i theta n), with the limit N at theta = 0 (mod 2 pi)."""
    theta = np.asarray(theta, dtype=float)
    den = 1 - np.exp(-1j * theta)
    small = np.abs(den) < 1e-12
    out = np.empty(theta.shape, dtype=complex)
    out[~small] = (1 - np.exp(-1j * theta[~small] * N)) / den[~small]
    out[small] = N
    return out


def window_dft(nu: np.ndarray) -> np.ndarray:
    """W(nu) = sum_n w_n exp(-i 2 pi nu n / fs) for numpy's Hann window, in closed form."""
    th = 2 * np.pi * np.asarray(nu, dtype=float) / FS
    al = 2 * np.pi / (N - 1)
    return 0.5 * _dirichlet(th) - 0.25 * _dirichlet(th - al) - 0.25 * _dirichlet(th + al)


assert np.allclose(window_dft(np.array([0.0, 0.037, 1.3])),
                   np.exp(-2j * np.pi * np.outer([0.0, 0.037, 1.3], NIDX) / FS) @ WIN)


class Cell:
    """Segment spectra of one session x block x channel around one target frequency."""

    def __init__(self, segs, f0, search):
        self.f0, self.search = f0, search
        self.runs = np.array([r for r, _, _ in segs])
        self.g = np.array([g for _, g, _ in segs], dtype=float)
        k = NIDX
        Z = []
        for _, _, seg in segs:
            z = (seg - np.polyval(np.polyfit(k, seg, 1), k)) * WIN
            Z.append(np.fft.rfft(z, n=N * PAD))
        Z = np.array(Z)
        lo, hi = int(round((f0 - 3.4) * 100)), int(round((f0 + 3.4) * 100))
        self.grid = np.arange(lo, hi + 1) / 100.0            # 0.01 Hz grid
        self.X = Z[:, lo:hi + 1]                              # K x G
        # registered bins (0.1 Hz) relative to target
        off = np.round(np.arange(-1.0, 1.0001, 0.1), 1)
        self.reg_off = off
        self.reg_idx = np.searchsorted(np.round(self.grid, 2), np.round(f0 + off, 2))
        self.reg_nb = (np.abs(off) >= NB[0] - 1e-9) & (np.abs(off) <= NB[1] + 1e-9)
        self.reg_t = int(np.argmin(np.abs(off)))
        # coherent fine grid: centres at target and pseudo-targets 0.3-3.0 Hz away
        side = np.round(np.arange(NB[0], LOCAL[1] + 1e-9, CENTRE_STEP), 2)
        self.centres = np.concatenate([[0.0], -side[::-1], side]) + f0
        self.coff = self.centres - f0
        steps = np.arange(-search, search + 1e-12, FINE)
        self.fine = (self.centres[:, None] + steps[None, :]).ravel()          # C*S
        self.nsteps = len(steps)
        # interpolate segment spectra onto the fine grid and reference phase to the run start
        Xr = np.array([np.interp(self.fine, self.grid, row.real) + 1j * np.interp(self.fine, self.grid, row.imag)
                       for row in self.X])
        self.ph = np.exp(-2j * np.pi * self.g[:, None] * self.fine[None, :] / FS)    # K x F
        self.XP = Xr * self.ph
        self.ur = np.unique(self.runs)

    # --- injected component -------------------------------------------------------------------------------
    def inj_reg(self, finj):
        """S_k at the registered bins for unit amplitude and phi = 0 (K x 21)."""
        f = self.f0 + self.reg_off
        W = window_dft(f - finj)
        return (np.exp(2j * np.pi * finj * self.g)[:, None] * W[None, :]) / 2j

    def inj_coh(self, finj):
        """Run sums of the phase-referenced injected component, unit amplitude, phi = 0 (R x F)."""
        nu = self.fine - finj
        W = window_dft(nu)
        M = np.exp(-2j * np.pi * self.g[:, None] * nu[None, :] / FS) * W[None, :] / 2j
        return np.array([M[self.runs == r].sum(axis=0) for r in self.ur])

    def xsum(self):
        return np.array([self.XP[self.runs == r].sum(axis=0) for r in self.ur])

    # --- statistics -----------------------------------------------------------------------------------------
    def reg_power(self, A=0.0, phi=0.0, S=None):
        Xb = self.X[:, self.reg_idx]
        if A:
            Xb = Xb + A * np.exp(1j * phi) * S
        return np.median(np.abs(Xb) ** 2, axis=0)

    def coh_power(self, A=0.0, phi=0.0, Ms=None, Xs=None):
        Y = Xs if not A else Xs + A * np.exp(1j * phi) * Ms
        P = (np.abs(Y) ** 2).sum(axis=0).reshape(len(self.centres), self.nsteps)
        return P.max(axis=1)                                   # max within the search, per centre


def reg_snr(P, cell):
    return 10 * np.log10(P[cell.reg_t] / P[cell.reg_nb].mean())


def coh_snr(Pc, cell):
    nb = (np.abs(cell.coff) >= NB[0] - 1e-9) & (np.abs(cell.coff) <= NB[1] + 1e-9)
    return 10 * np.log10(Pc[0] / Pc[nb].mean())


def coh_rank(Pc, cell):
    """Target against the pseudo-targets 0.5-3 Hz away: log difference and SD, and the log powers themselves."""
    loc = (np.abs(cell.coff) >= LOCAL[0] - 1e-9) & (np.abs(cell.coff) <= LOCAL[1] + 1e-9)
    lp = np.log(Pc[loc])
    return np.log(Pc[0]) - lp.mean(), lp.std(ddof=1), np.log(Pc[0]), lp


def main() -> int:
    rng = np.random.default_rng(SEED)
    index = pd.read_csv(DS / "metadata/session_index.csv")
    timeline = pd.read_csv(DS / "metadata/timeline_master.csv")
    check = pd.read_csv(ROWS / "beat_snr_rows.csv")
    # results[h][sid] = dict(ch -> dict(reg0_on, reg0_off, coh0_on, coh0_off, reg_inj[A][j], coh_inj[A][j], ...))
    res = {h: {} for h in TARGETS}
    maxdiff = 0.0
    for s in index.itertuples():
        path = DS / "sessions" / s.session_id / "physiology/eeg.csv"
        if not (s.has_eeg == 1 and path.exists()):
            continue
        eeg = bs.read_eeg(path)
        win = bs.phase_windows(timeline, s.session_id)
        segs = {}
        for ph in ("block1", "block2"):
            if ph not in win:
                continue
            a, b = win[ph]
            m = ((eeg.t >= a) & (eeg.t < b)).to_numpy()
            t = eeg.t.to_numpy()[m]
            lost = bs.hidden_losses(t)
            for ch in TP:
                sg = clean_segments(t, eeg[ch].to_numpy(dtype=float)[m], lost)
                if len(sg) >= bs.MIN_CLEAN_SEGMENTS:
                    segs[(ph, ch)] = sg
        for h, (f0, on, off, search) in TARGETS.items():
            chans = [c for c in TP if (on, c) in segs and (off, c) in segs]
            if not chans:
                continue
            draws = [(rng.uniform(0, 2 * np.pi), f0 * (1 + rng.uniform(-PPM, PPM))) for _ in range(J)]
            rec = {}
            for ch in chans:
                c_on, c_off = Cell(segs[(on, ch)], f0, search), Cell(segs[(off, ch)], f0, search)
                r = dict(reg_off=reg_snr(c_off.reg_power(), c_off), reg_on0=reg_snr(c_on.reg_power(), c_on))
                ref = check[(check.session_id == s.session_id) & (check.phase == on) & (check.channel == ch)]
                maxdiff = max(maxdiff, abs(r["reg_on0"] - float(ref[f"beat{int(f0)}_snr_db"].iloc[0])))
                xs_on, xs_off = c_on.xsum(), c_off.xsum()
                pc_off, pc_on = c_off.coh_power(Xs=xs_off), c_on.coh_power(Xs=xs_on)
                r["coh_off"], r["coh_on0"] = coh_snr(pc_off, c_off), coh_snr(pc_on, c_on)
                r["rank_on"], r["rank_off"] = coh_rank(pc_on, c_on), coh_rank(pc_off, c_off)
                r["reg_inj"] = np.zeros((len(AMPS), J))
                r["coh_inj"] = np.zeros((len(AMPS), J))
                for j, (phi, finj) in enumerate(draws):
                    S = c_on.inj_reg(finj)
                    Ms = c_on.inj_coh(finj)
                    for ai, A in enumerate(AMPS):
                        r["reg_inj"][ai, j] = reg_snr(c_on.reg_power(A, phi, S), c_on)
                        r["coh_inj"][ai, j] = coh_snr(c_on.coh_power(A, phi, Ms, xs_on), c_on)
                rec[ch] = r
            res[h][s.session_id] = rec
        print(f"{s.session_id} done (max |registered - check| = {maxdiff:.2e} dB)", flush=True)
    assert maxdiff < 1e-6, maxdiff

    # -------------------------------------------------------------------------------------- statistics
    OUT.mkdir(parents=True, exist_ok=True)
    sens, coh_rows, ind_rows = [], [], []
    save = {}
    for h, sess in res.items():
        sids = sorted(sess)
        for det in ("reg", "coh"):
            d0 = np.array([np.mean([sess[s][c][f"{det}_on0"] - sess[s][c][f"{det}_off"] for c in sess[s]])
                           for s in sids])
            inj = np.array([np.mean([sess[s][c][f"{det}_inj"] - sess[s][c][f"{det}_off"] for c in sess[s]], axis=0)
                            for s in sids])                                     # n x A x J
            save[f"{h}_{det}_d0"], save[f"{h}_{det}_inj"] = d0, inj
            n = len(d0)
            for ai, A in enumerate(AMPS):
                incr = inj[:, ai, :] - d0[:, None]                               # n x J
                hits = 0
                for _ in range(N_BOOT):
                    i = rng.integers(0, n, n)
                    j = rng.integers(0, J, n)
                    v = (d0[i] - d0.mean()) + incr[i, j]
                    sd = v.std(ddof=1)
                    if sd > 0 and stats.t.sf(v.mean() / (sd / np.sqrt(n)), n - 1) < 0.025:
                        hits += 1
                sens.append(dict(hypothesis=h, detector="registered" if det == "reg" else "coherent", amp_uv=A,
                                 n=n, mean_increment_db=incr.mean(), sd_increment_db=incr.mean(axis=1).std(ddof=1),
                                 power=hits / N_BOOT))
            t = stats.ttest_1samp(d0, 0.0, alternative="greater")
            ci90 = stats.t.interval(0.90, n - 1, loc=d0.mean(), scale=d0.std(ddof=1) / np.sqrt(n))
            coh_rows.append(dict(hypothesis=h, detector="registered" if det == "reg" else "coherent",
                                 test="beat block - other block", n=n, mean_db=d0.mean(), sd_db=d0.std(ddof=1),
                                 ci90_low=ci90[0], ci90_high=ci90[1], dz=d0.mean() / d0.std(ddof=1),
                                 p_one_sided=t.pvalue))
        # within-block coherent tests and per-participant detection (target vs pseudo-targets 0.5-3 Hz away)
        for blk in ("on", "off"):
            z = np.array([np.mean([sess[s][c][f"rank_{blk}"][0] / sess[s][c][f"rank_{blk}"][1] for c in sess[s]])
                          for s in sids])
            # log powers averaged over the channels first, then ranked (a mean of p values would not be a p value)
            tgt = np.array([np.mean([sess[s][c][f"rank_{blk}"][2] for c in sess[s]]) for s in sids])
            ps = np.array([np.mean([sess[s][c][f"rank_{blk}"][3] for c in sess[s]], axis=0) for s in sids])
            pemp = (1 + (ps >= tgt[:, None]).sum(axis=1)) / (1 + ps.shape[1])
            level = np.floor(0.05 * (1 + ps.shape[1])) / (1 + ps.shape[1])       # attainable level <= .05
            t = stats.ttest_1samp(z, 0.0, alternative="greater")
            coh_rows.append(dict(hypothesis=h, detector="coherent", test=f"target vs pseudo-targets, "
                                 f"{'beat block' if blk == 'on' else 'other block'}", n=len(z), mean_db=np.nan,
                                 sd_db=np.nan, ci90_low=np.nan, ci90_high=np.nan, dz=z.mean() / z.std(ddof=1),
                                 p_one_sided=t.pvalue))
            ind_rows.append(dict(hypothesis=h, block="beat block" if blk == "on" else "other block", n=len(pemp),
                                 detected_p05=int((pemp <= 0.05).sum()), expected=level * len(pemp),
                                 p_binomial=stats.binom.sf((pemp <= 0.05).sum() - 1, len(pemp), level),
                                 median_p=np.median(pemp), ks_p_uniform=stats.kstest(pemp, "uniform").pvalue))
    s_df = pd.DataFrame(sens)
    mde = []
    for (h, det), g in s_df.groupby(["hypothesis", "detector"]):
        g = g.sort_values("amp_uv")
        a80 = np.interp(0.8, g.power.to_numpy(), g.amp_uv.to_numpy()) if g.power.max() >= 0.8 else np.nan
        mde.append(dict(hypothesis=h, detector=det, amp_uv_80pct_power=a80,
                        power_at_0=float(g.power.iloc[0])))
    s_df.to_csv(OUT / "sensitivity.csv", index=False)
    pd.DataFrame(mde).to_csv(OUT / "sensitivity_mde.csv", index=False)
    pd.DataFrame(coh_rows).to_csv(OUT / "coherent_detection.csv", index=False)
    pd.DataFrame(ind_rows).to_csv(OUT / "coherent_individual.csv", index=False)
    np.savez_compressed(ROWS / "posthoc_sensitivity_rows.npz", amps=np.array(AMPS), **save)
    pd.set_option("display.width", 200)
    for f in ("sensitivity_mde", "coherent_detection", "coherent_individual"):
        print(f"\n== {f}\n", pd.read_csv(OUT / f"{f}.csv").round(4).to_string(index=False))
    print("\n== sensitivity\n", s_df.round(3).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

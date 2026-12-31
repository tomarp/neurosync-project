#!/usr/bin/env python3
"""Phase-coherent detection, exact implementation, specification curve and family-wise inference.
NOT PRE-REGISTERED. Supersedes the coherent parts of posthoc_sensitivity.py and posthoc_coherent_checks.py.

Coherent spectrum of a recording (session x phase x channel): within each gap-free run, the registered clean 10 s
segments (sample clock, +-500 uV rule, linear detrend, Hann window) are overlap-added at their positions and the
run is transformed with a 0.0005 Hz grid (zero-padded FFT, exact); P(f) = sum over runs of |Y_run(f)|^2.
Coherent SNR at a centre c: max of P within +-s of c, over the mean of the same maxima at pseudo-target centres
at offsets [lo, hi] Hz (0.05 Hz spacing) on both sides.

Outputs (results/posthoc/):
  coherent_main.csv         main setting (s = 0.008 Hz at 40 Hz, 0.004 at 10 Hz; pseudo 0.3-1.0 Hz; TP9/TP10 mean)
  coherent_speccurve.csv    40 Hz and 10 Hz contrasts for search x pseudo-range x channel x test (72 + 72)
  coherent_familywise.csv   sign-flip permutation (participants, joint across specifications and centres):
                               max-|t| family-wise p, and joint specification-curve tests
  coherent_phase.csv        TP9-TP10 cross-spectral phase consistency (Rayleigh) at 40 Hz and controls
  coherent_sensitivity.csv  power by injected amplitude for the registered and the coherent detector under
                               homogeneous and heterogeneous responses and wider clock offsets
  coherent_playback.csv     main contrasts excluding sessions whose playback did not cover the windows
Participant-level rows: data/posthoc_coherent_rows.npz (not published).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.ndimage import maximum_filter1d

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
DS = STUDY.parents[1] / "data/dataset"
OUT = STUDY / "results/posthoc"
ROWS = STUDY / "data"
sys.path.insert(0, str(HERE))
import beat_spectra as bs  # noqa: E402

FS, N = bs.FS, bs.N_SEG
RES = 0.0005
NFFT = int(round(FS / RES))                      # 512000
WIN = np.hanning(N)
K = np.arange(N)
TP = ["TP9", "TP10"]
BANDS = {"b40": (26.0, 52.5), "b10": (1.5, 18.5)}
FREQ = np.arange(NFFT // 2 + 1) * RES
SEL = {b: (int(round(lo / RES)), int(round(hi / RES)) + 1) for b, (lo, hi) in BANDS.items()}
MAIN = {"H1_40Hz": dict(f0=40.0, band="b40", on="block2", off="block1", s=0.008),
        "H2_10Hz": dict(f0=10.0, band="b10", on="block1", off="block2", s=0.004)}
SEARCH = {"H1_40Hz": [0.002, 0.004, 0.008, 0.016], "H2_10Hz": [0.0005, 0.001, 0.002, 0.004]}
PSEUDO = [(0.3, 1.0), (0.5, 1.5), (0.5, 3.0)]
CENTRES = {"H1_40Hz": np.round(np.arange(30.0, 48.51, 0.5), 2), "H2_10Hz": np.round(np.arange(5.0, 15.01, 0.5), 2)}
SEED = 20261210
N_PERM = 5000


def clean_segments(t, x, lost):
    out = []
    for r, (a, b) in enumerate(bs.contiguous_runs(t, x, lost)):
        if b - a < N:
            continue
        for s in range(0, b - a - N + 1, bs.N_STEP):
            seg = x[a + s:a + s + N]
            if np.max(np.abs(seg)) > bs.ABS_UV or np.std(seg) < bs.FLAT_SD_UV:
                continue
            out.append((r, a, a + s, seg))           # run id, run start, segment start (window index), samples
    return out


def overlap_add(segs, signal=None):
    """Per run: overlap-added windowed segments (detrended real data, or a given injected signal) and offset."""
    runs = {}
    for r, a, g, seg in segs:
        runs.setdefault(r, (a, []))[1].append((g, seg))
    out = []
    for r, (a, lst) in runs.items():
        end = max(g for g, _ in lst) + N
        y = np.zeros(end - a)
        for g, seg in lst:
            if signal is None:
                z = (seg - np.polyval(np.polyfit(K, seg, 1), K)) * WIN
            else:
                z = signal[g:g + N] * WIN
            y[g - a:g - a + N] += z
        out.append(y)
    return out


def run_spectra(ys):
    """Complex run transforms restricted to both bands."""
    res = []
    for y in ys:
        Y = np.fft.rfft(y, n=NFFT)
        res.append({b: Y[lo:hi] for b, (lo, hi) in SEL.items()})
    return res


def power(Ys, band):
    return sum(np.abs(Y[band]) ** 2 for Y in Ys)


def coh_snr_all(P, band, centres, s, lohi):
    """Coherent SNR (dB) at every centre for search s and pseudo range lohi."""
    lo0 = BANDS[band][0]
    w = int(round(s / RES))
    Pm = maximum_filter1d(P, size=2 * w + 1, mode="nearest")
    offs = np.round(np.arange(lohi[0], lohi[1] + 1e-9, 0.05), 2)
    idx = lambda f: np.round((np.asarray(f) - lo0) / RES).astype(int)  # noqa: E731
    out = []
    for c in centres:
        tgt = Pm[idx(c)]
        ps = Pm[idx(np.concatenate([c - offs, c + offs]))]
        out.append(10 * np.log10(tgt / ps.mean()))
    return np.array(out)


def within_z(P, band, c, s, lohi=(0.5, 3.0)):
    lo0 = BANDS[band][0]
    w = int(round(s / RES))
    Pm = maximum_filter1d(P, size=2 * w + 1, mode="nearest")
    offs = np.round(np.arange(lohi[0], lohi[1] + 1e-9, 0.05), 2)
    i = lambda f: np.round((np.asarray(f) - lo0) / RES).astype(int)  # noqa: E731
    lp = np.log(Pm[i(np.concatenate([c - offs, c + offs]))])
    return (np.log(Pm[i(c)]) - lp.mean()) / lp.std(ddof=1)


def reg_snr_from_segments(segs, f0, A=0.0, sig=None):
    """Registered outcome (median periodogram, 0.1 Hz bins) with an optional injected signal."""
    psd = []
    for _, _, g, seg in segs:
        x = seg if sig is None else seg + A * sig[g:g + N]
        z = (x - np.polyval(np.polyfit(K, x, 1), K)) * WIN
        psd.append(np.abs(np.fft.rfft(z)) ** 2)
    P = np.median(np.array(psd), axis=0)
    f = bs.FREQS
    d = np.abs(f - f0)
    nb = (d >= bs.NB_INNER - 1e-9) & (d <= bs.NB_OUTER + 1e-9)
    return 10 * np.log10(P[int(np.argmin(d))] / P[nb].mean())


def main() -> int:
    rng = np.random.default_rng(SEED)
    index = pd.read_csv(DS / "metadata/session_index.csv")
    timeline = pd.read_csv(DS / "metadata/timeline_master.csv")
    store = {}            # (sid, phase, ch) -> dict(P40, P10)
    cross = {}            # (sid, phase) -> dict(S40, S10) TP9 x conj(TP10)
    sens_rows = []        # injection
    AMPS = [0.0, 0.025, 0.05, 0.075, 0.10, 0.125, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50]     # reported amplitudes
    # with heterogeneous responses a participant's own amplitude can exceed the largest reported one, so the injected
    # response is computed beyond it (capping it at 0.5 uV would understate the power)
    GRID = AMPS + [0.70, 1.0, 1.5, 2.0, 3.0, 5.0, 8.0]
    J = 10
    inj = {h: {} for h in MAIN}   # h -> sid -> dict(reg[A, j], coh[A, j]) averaged over channels later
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
            Ych = {}
            for ch in TP:
                sg = clean_segments(t, eeg[ch].to_numpy(dtype=float)[m], lost)
                if len(sg) < bs.MIN_CLEAN_SEGMENTS:
                    continue
                segs[(ph, ch)] = (sg, len(t))
                Ys = run_spectra(overlap_add(sg))
                Ych[ch] = Ys
                store[(s.session_id, ph, ch)] = {b: power(Ys, b).astype(np.float64) for b in BANDS}
            if len(Ych) == 2 and len(Ych["TP9"]) == len(Ych["TP10"]):
                cross[(s.session_id, ph)] = {b: sum(y9[b] * np.conj(y10[b]) for y9, y10 in zip(Ych["TP9"], Ych["TP10"]))
                                             for b in BANDS}
        # injection (sensitivity) on the beat block, both detectors
        for h, mp in MAIN.items():
            chans = [c for c in TP if (mp["on"], c) in segs and (mp["off"], c) in segs]
            if not chans:
                continue
            rec = {"reg": np.zeros((len(GRID), 3, J)), "coh": np.zeros((len(GRID), 3, J))}
            fixed = {}                                                          # parts that do not depend on the draw
            for ch in chans:
                sg_off, _ = segs[(mp["off"], ch)]
                P_off = power(run_spectra(overlap_add(sg_off)), mp["band"])
                fixed[ch] = (run_spectra(overlap_add(segs[(mp["on"], ch)][0])),
                             coh_snr_all(P_off, mp["band"], [mp["f0"]], mp["s"], (0.3, 1.0))[0],
                             reg_snr_from_segments(sg_off, mp["f0"]))
            # scenarios: 0 = +-50 ppm, 1 = +-150 ppm (amplitude heterogeneity is applied at the resampling stage)
            for sc, ppm in ((0, 50e-6), (1, 150e-6)):
                for j in range(J):
                    phi = rng.uniform(0, 2 * np.pi)
                    finj = mp["f0"] * (1 + rng.uniform(-ppm, ppm))
                    vals_r, vals_c = np.zeros(len(GRID)), np.zeros(len(GRID))
                    for ch in chans:
                        sg, nwin = segs[(mp["on"], ch)]
                        n = np.arange(nwin)
                        sig = np.sin(2 * np.pi * finj * n / FS + phi)
                        Yr, c_off, r_off = fixed[ch]
                        Yi = run_spectra(overlap_add(sg, sig))
                        for ai, A in enumerate(GRID):
                            P_on = sum(np.abs(y[mp["band"]] + A * yi[mp["band"]]) ** 2 for y, yi in zip(Yr, Yi))
                            vals_c[ai] += coh_snr_all(P_on, mp["band"], [mp["f0"]], mp["s"], (0.3, 1.0))[0] - c_off
                            if sc == 0:
                                vals_r[ai] += reg_snr_from_segments(sg, mp["f0"], A, sig) - r_off
                    rec["coh"][:, sc, j] = vals_c / len(chans)
                    if sc == 0:
                        rec["reg"][:, 0, j] = vals_r / len(chans)
            inj[h][s.session_id] = rec
        print(f"{s.session_id} done", flush=True)

    sids = sorted({k[0] for k in store})
    OUT.mkdir(parents=True, exist_ok=True)

    # ------------------------------------------------------------------ specification curve and main setting
    def contrast_matrix(h, s_, lohi, chan):
        mp = MAIN[h]
        cols = CENTRES[h]
        D = np.full((len(sids), len(cols)), np.nan)
        for i, sid in enumerate(sids):
            chans = [c for c in TP if (sid, mp["on"], c) in store and (sid, mp["off"], c) in store]
            if chan != "mean":
                chans = [c for c in chans if c == chan]
            if not chans:
                continue
            v = [coh_snr_all(store[(sid, mp["on"], c)][mp["band"]], mp["band"], cols, s_, lohi)
                 - coh_snr_all(store[(sid, mp["off"], c)][mp["band"]], mp["band"], cols, s_, lohi) for c in chans]
            D[i] = np.mean(v, axis=0)
        return D

    spec_rows, columns, colmeta = [], [], []
    for h in MAIN:
        for s_ in SEARCH[h]:
            for lohi in PSEUDO:
                for chan in ("mean", "TP9", "TP10"):
                    D = contrast_matrix(h, s_, lohi, chan)
                    columns.append(D)
                    colmeta.append((h, s_, lohi, chan))
                    j = int(np.where(CENTRES[h] == MAIN[h]["f0"])[0][0])
                    d = D[:, j][~np.isnan(D[:, j])]
                    t = stats.ttest_1samp(d, 0)
                    w = stats.wilcoxon(d)
                    for test, p in (("t", t.pvalue), ("wilcoxon", w.pvalue)):
                        spec_rows.append(dict(hypothesis=h, search_hz=s_, pseudo=f"{lohi[0]}-{lohi[1]} Hz", channels=chan,
                                              test=test, n=len(d), mean_db=d.mean(), t=t.statistic,
                                              p_two_sided=p, main=(s_ == MAIN[h]["s"] and lohi == (0.3, 1.0)
                                                                   and chan == "mean")))
    spec = pd.DataFrame(spec_rows)
    spec.to_csv(OUT / "coherent_speccurve.csv", index=False)

    # ------------------------------------------------------------------ sign-flip permutation, family-wise
    allD = np.concatenate(columns, axis=1)            # participants x (specs * centres)
    col_h = np.concatenate([[m[0]] * len(CENTRES[m[0]]) for m in colmeta])
    col_c = np.concatenate([CENTRES[m[0]] for m in colmeta])
    col_main = np.concatenate([[m[1] == MAIN[m[0]]["s"] and m[2] == (0.3, 1.0) and m[3] == "mean"] * len(CENTRES[m[0]])
                               for m in colmeta])

    def tvals(D):
        n = np.sum(~np.isnan(D), axis=0)
        m = np.nanmean(D, axis=0)
        sd = np.nanstd(D, axis=0, ddof=1)
        return m / (sd / np.sqrt(n))

    t_obs = tvals(allD)
    is40 = (col_h == "H1_40Hz") & (col_c == 40.0)
    is10 = (col_h == "H2_10Hz") & (col_c == 10.0)
    maxabs, n_pos40, med40, max40 = [], [], [], []
    for _ in range(N_PERM):
        flip = rng.choice([-1.0, 1.0], size=(allD.shape[0], 1))
        tp = tvals(allD * flip)
        maxabs.append(np.nanmax(np.abs(tp)))
        max40.append(np.nanmax(np.abs(tp[is40])))
        n_pos40.append(np.sum((tp[is40] > 0) & (np.abs(tp[is40]) > stats.t.ppf(0.975, 37))))
        med40.append(np.median(tp[is40]))
    maxabs, n_pos40, med40, max40 = np.array(maxabs), np.array(n_pos40), np.array(med40), np.array(max40)
    pperm = lambda hits: (np.sum(hits) + 1) / (N_PERM + 1)  # noqa: E731
    main40 = int(np.where(is40 & col_main)[0][0])
    main10 = int(np.where(is10 & col_main)[0][0])
    obs_npos = int(np.sum((t_obs[is40] > 0) & (np.abs(t_obs[is40]) > stats.t.ppf(0.975, 37))))
    fw = [dict(quantity="family size (specifications x centres, both frequencies)", value=len(t_obs)),
          dict(quantity="40 Hz main setting: t", value=t_obs[main40]),
          dict(quantity="40 Hz main setting: family-wise p (max |t|, sign-flip)", value=pperm(maxabs >= abs(t_obs[main40]))),
          dict(quantity="40 Hz main setting: p corrected over the 36 settings at 40 Hz only (max |t|)", value=pperm(max40 >= abs(t_obs[main40]))),
          dict(quantity="40 Hz largest setting: p corrected over the 36 settings at 40 Hz only", value=pperm(max40 >= np.max(np.abs(t_obs[is40])))),
          dict(quantity="10 Hz main setting: t", value=t_obs[main10]),
          dict(quantity="10 Hz main setting: family-wise p", value=pperm(maxabs >= abs(t_obs[main10]))),
          dict(quantity="40 Hz: largest |t| over its 36 specifications", value=np.max(np.abs(t_obs[is40]))),
          dict(quantity="40 Hz: family-wise p of the largest specification", value=pperm(maxabs >= np.max(np.abs(t_obs[is40])))),
          dict(quantity="40 Hz: specifications significant and positive (of 36)", value=obs_npos),
          dict(quantity="40 Hz: joint test p (count of significant positive specs, one-sided)", value=pperm(n_pos40 >= obs_npos)),
          dict(quantity="40 Hz: median t across specifications", value=np.median(t_obs[is40])),
          dict(quantity="40 Hz: joint test p (median t, one-sided)", value=pperm(med40 >= np.median(t_obs[is40]))),
          dict(quantity="permutations", value=N_PERM)]
    # main-setting specificity among centres (40 Hz family) and its rank
    mainmask40 = (col_h == "H1_40Hz") & col_main
    tc = t_obs[mainmask40]
    fw.append(dict(quantity="40 Hz main setting: rank among 38 centres 30-48.5 Hz (1 = largest)",
                   value=int(1 + np.sum(tc > t_obs[main40]))))
    pd.DataFrame(fw).to_csv(OUT / "coherent_familywise.csv", index=False)

    # main setting: contrasts and within-block z
    main_rows, main_d = [], {}
    for h, mp in MAIN.items():
        D = contrast_matrix(h, mp["s"], (0.3, 1.0), "mean")
        j = int(np.where(CENTRES[h] == mp["f0"])[0][0])
        d = D[:, j][~np.isnan(D[:, j])]
        main_d[h] = d
        t = stats.ttest_1samp(d, 0)
        ci = stats.t.interval(0.95, len(d) - 1, loc=d.mean(), scale=d.std(ddof=1) / np.sqrt(len(d)))
        main_rows.append(dict(hypothesis=h, test="beat block - other block (two-sided)", n=len(d), mean_db=d.mean(),
                              ci95_low=ci[0], ci95_high=ci[1], dz=d.mean() / d.std(ddof=1), t=t.statistic,
                              p_two_sided=t.pvalue))
        for blk in ("on", "off"):
            z = []
            for sid in sids:
                chans = [c for c in TP if (sid, mp["on"], c) in store and (sid, mp["off"], c) in store]
                if chans:
                    z.append(np.mean([within_z(store[(sid, mp[blk], c)][mp["band"]], mp["band"], mp["f0"], mp["s"])
                                      for c in chans]))
            z = np.array(z)
            t = stats.ttest_1samp(z, 0)
            main_rows.append(dict(hypothesis=h, test=f"target vs pseudo-targets within {'beat' if blk == 'on' else 'other'} block "
                                  "(two-sided)", n=len(z), mean_db=np.nan, ci95_low=np.nan, ci95_high=np.nan,
                                  dz=z.mean() / z.std(ddof=1), t=t.statistic, p_two_sided=t.pvalue))
    pd.DataFrame(main_rows).to_csv(OUT / "coherent_main.csv", index=False)

    # ------------------------------------------------------------------ inter-channel phase (TP9 x conj TP10)
    ph_rows = []
    for label, phase, band, c, s_ in (("40 Hz, block 2 (40 Hz beat)", "block2", "b40", 40.0, 0.008),
                                      ("40 Hz, block 1", "block1", "b40", 40.0, 0.008),
                                      ("40 Hz, baseline", "baseline", "b40", 40.0, 0.008),
                                      ("42.7 Hz instrument line, block 2", "block2", "b40", 42.667, 0.008),
                                      ("37 Hz control, block 2", "block2", "b40", 37.0, 0.008),
                                      ("10 Hz, block 1 (10 Hz beat)", "block1", "b10", 10.0, 0.004),
                                      ("10 Hz, block 2", "block2", "b10", 10.0, 0.004)):
        angs = []
        lo0 = BANDS[band][0]
        for sid in sids:
            if (sid, phase) not in cross or (sid, phase, "TP9") not in store or (sid, phase, "TP10") not in store:
                continue
            Psum = store[(sid, phase, "TP9")][band] + store[(sid, phase, "TP10")][band]
            i0, i1 = int(round((c - s_ - lo0) / RES)), int(round((c + s_ - lo0) / RES)) + 1
            k = i0 + int(np.argmax(Psum[i0:i1]))
            angs.append(np.angle(cross[(sid, phase)][band][k]))
        a = np.array(angs)
        R = np.abs(np.mean(np.exp(1j * a)))
        n = len(a)
        z = n * R ** 2
        p = np.exp(np.sqrt(1 + 4 * n + 4 * (n ** 2 - (n * R) ** 2)) - (1 + 2 * n))   # Rayleigh (Zar)
        ph_rows.append(dict(condition=label, n=n, resultant_length=R, mean_phase_deg=np.degrees(np.angle(np.mean(np.exp(1j * a)))),
                            rayleigh_z=z, rayleigh_p=min(1.0, p),
                            share_within_45deg_of_0=float(np.mean(np.abs(np.angle(np.exp(1j * a))) < np.pi / 4))))
    pd.DataFrame(ph_rows).to_csv(OUT / "coherent_phase.csv", index=False)

    # ------------------------------------------------------------------ sensitivity
    sens = []
    for h in MAIN:
        sl = sorted(inj[h])
        for det, scen, cv in (("registered", 0, 0.0), ("coherent", 0, 0.0), ("coherent", 0, 0.5), ("coherent", 0, 1.0),
                              ("coherent", 1, 0.0), ("registered", 0, 0.5), ("registered", 0, 1.0)):
            arr = np.array([inj[h][sid]["reg" if det == "registered" else "coh"][:, scen, :] for sid in sl])  # n x A x J
            d0 = arr[:, 0, :].mean(axis=1)
            n = len(sl)
            for ai, A in enumerate(AMPS):
                hits = 0
                for _ in range(1000):
                    i = rng.integers(0, n, n)
                    j = rng.integers(0, J, n)
                    if cv > 0 and A > 0:
                        sig2 = np.log(1 + cv ** 2)
                        mult = rng.lognormal(-sig2 / 2, np.sqrt(sig2), n)
                        # increment interpolated at the participant's own amplitude
                        a_i = np.clip(A * mult, 0, GRID[-1])
                        incr = np.array([np.interp(a_i[q], GRID, arr[i[q], :, j[q]]) - arr[i[q], 0, j[q]] for q in range(n)])
                    else:
                        incr = arr[i, ai, j] - arr[i, 0, j]
                    v = (d0[i] - d0.mean()) + incr
                    sd = v.std(ddof=1)
                    if sd > 0 and stats.t.sf(v.mean() / (sd / np.sqrt(n)), n - 1) < 0.025:
                        hits += 1
                sens.append(dict(hypothesis=h, detector=det, clock_offsets="+-150 ppm" if scen == 1 else "+-50 ppm",
                                 amplitude_cv=cv, amp_uv=A, power=hits / 1000,
                                 mean_increment_db=float((arr[:, ai, :] - arr[:, :1, :]).mean())))
    sdf = pd.DataFrame(sens)
    sdf.to_csv(OUT / "coherent_sensitivity.csv", index=False)

    # ------------------------------------------------------------------ playback-verified subset
    pb = pd.read_csv(ROWS / "posthoc_playback_rows.csv")
    bad = set(pb[(pb.block1_window_inside == False) | (pb.block2_window_inside == False)].session_id)  # noqa: E712
    rows = pd.read_csv(ROWS / "beat_snr_rows.csv")
    out = []
    for h, mp in MAIN.items():
        D = contrast_matrix(h, mp["s"], (0.3, 1.0), "mean")
        j = int(np.where(CENTRES[h] == mp["f0"])[0][0])
        keep = np.array([sid not in bad for sid in sids])
        d = D[keep, j][~np.isnan(D[keep, j])]
        t = stats.ttest_1samp(d, 0)
        out.append(dict(hypothesis=h, detector="coherent", n_sessions_excluded=len(bad), n=len(d), mean_db=d.mean(),
                        p_two_sided=t.pvalue))
        val = "beat40_snr_db" if h == "H1_40Hz" else "beat10_snr_db"
        r = rows[rows.valid & rows.channel.isin(TP) & ~rows.session_id.isin(bad)]
        w = r.pivot_table(index=["session_id", "channel"], columns="phase", values=val)[[mp["on"], mp["off"]]].dropna()
        d = (w[mp["on"]] - w[mp["off"]]).groupby(level=0).mean()
        t = stats.ttest_1samp(d, 0, alternative="greater")
        out.append(dict(hypothesis=h, detector="registered", n_sessions_excluded=len(bad), n=len(d), mean_db=d.mean(),
                        p_two_sided=np.nan, p_one_sided=t.pvalue))
    pd.DataFrame(out).to_csv(OUT / "coherent_playback.csv", index=False)
    np.savez_compressed(ROWS / "posthoc_coherent_rows.npz", t_obs=t_obs, maxabs=maxabs,
                        d_H1_40Hz=main_d["H1_40Hz"], d_H2_10Hz=main_d["H2_10Hz"])
    pd.set_option("display.width", 220)
    for f in ("coherent_main", "coherent_familywise", "coherent_phase", "coherent_playback"):
        print(f"\n== {f}\n", pd.read_csv(OUT / f"{f}.csv").round(4).to_string(index=False))
    sp = pd.read_csv(OUT / "coherent_speccurve.csv")
    print("\n== speccurve 40 Hz (t-test rows)\n", sp[(sp.hypothesis == "H1_40Hz") & (sp.test == "t")].round(3).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

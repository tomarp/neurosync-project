#!/usr/bin/env python3
"""Figures for the beat-entrainment manuscript (registered results + post-hoc analyses).

Reads data/beat_spectra.npz, data/beat_snr_rows.csv, results/primary_tests.csv, results/posthoc/*.csv and
data/posthoc_participant_sensitivity.csv; writes results/posthoc/figures/fig*.png and .pdf.
Run after beat_statistics.py and posthoc_analyses.py.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

STUDY = Path(__file__).resolve().parents[1]
DATA, RES = STUDY / "data", STUDY / "results"
FIG = RES / "posthoc/figures"
TP = ["TP9", "TP10"]
BEAT, OTHER = "#257de0", "#f47230"          # categorical slots 1-2 (validated pair)
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
HYP = {"H1_40Hz": (40.0, "block2", "block1", "40 Hz"), "H2_10Hz": (10.0, "block1", "block2", "10 Hz")}

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"], "font.size": 8,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "legend.frameon": False, "savefig.dpi": 300,
})


def save(fig, name):
    FIG.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"{name}.{ext}", bbox_inches="tight")
    plt.close(fig)


C10, C40 = BEAT, OTHER                      # block 1 / 10 Hz beat = blue; block 2 / 40 Hz beat = orange
BLOCKCOL = {"block1": C10, "block2": C40}


def load_spectra():
    z = np.load(DATA / "beat_spectra.npz")
    F = z["freqs"].astype(float)
    spec = {tuple(k.split("|")): s.astype(float) for k, s in zip(z["keys"], z["spectra"])}
    return F, spec


def snr_curve(F, s, lo, hi):
    """SNR (dB) at every bin in [lo, hi]: power over the mean of the bins 0.3-1.0 Hz away on both sides."""
    idx = np.where((F >= lo - 1e-6) & (F <= hi + 1e-6))[0]
    off = np.r_[-10:-2, 3:11]
    return F[idx], 10 * np.log10(s[idx] / s[idx[:, None] + off[None, :]].mean(axis=1))


def participant_curves(F, spec, on, off, lo, hi):
    sessions = sorted({k[0] for k in spec})
    cur = {on: [], off: []}
    for sid in sessions:
        chans = [c for c in TP if (sid, on, c) in spec and (sid, off, c) in spec]
        if not chans:
            continue
        for ph in (on, off):
            f, c = zip(*[snr_curve(F, spec[(sid, ph, ch)], lo, hi) for ch in chans])
            cur[ph].append(np.mean(c, axis=0))
    return f[0], {k: np.array(v) for k, v in cur.items()}


def ci95(a):
    m = a.mean(axis=0)
    h = 1.96 * a.std(axis=0, ddof=1) / np.sqrt(len(a))
    return m, m - h, m + h


def fig_spectra(F, spec):
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.7), sharey=True)
    for ax, (h, (f0, on, off, lab)) in zip(axes, HYP.items()):
        f, cur = participant_curves(F, spec, on, off, f0 - 3, f0 + 3)
        for ph in ("block1", "block2"):
            m, lo, hi = ci95(cur[ph])
            name = ("block 1 (10 Hz beat)" if ph == "block1" else "block 2 (40 Hz beat)")
            ax.fill_between(f, lo, hi, color=BLOCKCOL[ph], alpha=0.18, lw=0)
            ax.plot(f, m, color=BLOCKCOL[ph], lw=1.6 if ph == on else 1.0, label=name)
        for sgn in (-1, 1):
            ax.axvspan(f0 + sgn * 0.3, f0 + sgn * 1.0, color="#f2f2f2", zorder=0, lw=0)
        ax.axvline(f0, color=INK2, lw=0.6, ls=(0, (2, 2)))
        ax.axhline(0, color=GRID, lw=0.8, zorder=0)
        ax.set_xlabel("Frequency (Hz)")
        ax.set_title(f"{'A' if f0 == 40 else 'B'}  Around {lab} (TP9/TP10, n = {len(cur[on])})", loc="left",
                     fontsize=8, color=INK)
        ax.legend(loc="upper left", fontsize=6.5, handlelength=1.5)
        if f0 == 40:
            ax.annotate("instrument line\n(all phases)", xy=(42.7, 1.45), xytext=(41.2, 2.0), fontsize=6.5,
                        color=INK2, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.5))
    axes[0].set_ylabel("SNR (dB), mean and 95% CI")
    save(fig, "fig2_snr_spectra")


def _strip(ax, x, d, col, rng, mean, lo, hi, label):
    ax.scatter(x + rng.uniform(-0.15, 0.15, len(d)), d, s=11, color=col, alpha=0.75, lw=0, zorder=2)
    ax.errorbar(x + 0.28, mean, yerr=[[mean - lo], [hi - mean]], fmt="o", ms=4, color=INK, lw=1.2, capsize=0,
                zorder=3)
    ax.text(x + 0.34, mean, f" {mean:+.2f}", va="center", fontsize=6.5, color=INK)


def fig_contrasts():
    rows = pd.read_csv(DATA / "beat_snr_rows.csv")
    prim = pd.read_csv(RES / "primary_tests.csv").set_index("hypothesis")
    sv = np.load(DATA / "posthoc_coherent_rows.npz")
    coh = pd.read_csv(RES / "posthoc/coherent_main.csv")
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.8))
    rng = np.random.default_rng(1)
    for x, (h, (f0, on, off, lab)) in enumerate(HYP.items()):
        col = C40 if f0 == 40 else C10
        d = rows[rows.valid & rows.channel.isin(TP)].pivot_table(index=["session_id", "channel"], columns="phase",
                                                                  values=f"beat{int(f0)}_snr_db")[[on, off]].dropna()
        d = (d[on] - d[off]).groupby(level=0).mean()
        b = prim.loc[h, "tost_bound_db"]
        axes[0].add_patch(plt.Rectangle((x - 0.38, -b), 0.76, 2 * b, color="#eeeeee", lw=0, zorder=0))
        axes[0].text(x - 0.40, b + 0.04, f"±{b:.2f} dB", fontsize=6, color=INK2, ha="right")
        _strip(axes[0], x, d.to_numpy(), col, rng, prim.loc[h, "mean_diff_db"], prim.loc[h, "ci95_low"],
               prim.loc[h, "ci95_high"], lab)
        dc = sv[f"d_{h}"]
        m, s, n = dc.mean(), dc.std(ddof=1), len(dc)
        hw = 2.026 * s / np.sqrt(n)
        _strip(axes[1], x, dc, col, rng, m, m - hw, m + hw, lab)
        p = float(coh[(coh.hypothesis == h) & coh.test.str.startswith("beat block")].p_two_sided.iloc[0])
        axes[1].text(x, 6.3, f"p = {p:.3f} (two-sided,\nuncorrected)", ha="center", fontsize=6, color=INK2)
    for ax, title in zip(axes, ("A  Registered: median-power SNR", "B  Exploratory (not pre-registered): phase-coherent SNR")):
        ax.axhline(0, color=INK2, lw=0.6)
        ax.set_xticks([0, 1], ["40 Hz\nblock 2 − block 1", "10 Hz\nblock 1 − block 2"])
        ax.set_xlim(-0.6, 1.75)
        ax.set_title(title, loc="left", fontsize=8, color=INK)
    axes[0].set_ylabel("Difference in SNR (dB)")
    axes[1].set_ylim(-7, 7)
    save(fig, "fig3_participant_contrasts")


def fig_frequency_null(F, spec):
    checks = pd.read_csv(RES / "posthoc/coherent_checks.csv")
    fig = plt.figure(figsize=(7.0, 4.6))
    gs = fig.add_gridspec(3, 1, hspace=0.55)
    for row, (h, (f0, on, off, lab)) in enumerate(HYP.items()):
        ax = fig.add_subplot(gs[row])
        f, cur = participant_curves(F, spec, on, off, 5.0, 45.0)
        c = (cur[on] - cur[off]).mean(axis=0)
        ax.axvspan(f0 - 3, f0 - 0.5, color="#f2f2f2", lw=0, zorder=0)
        ax.axvspan(f0 + 0.5, f0 + 3, color="#f2f2f2", lw=0, zorder=0)
        ax.plot(f, c, color=INK2, lw=0.6)
        i = int(np.argmin(np.abs(f - f0)))
        glob = np.abs(f - f0) > 0.5 + 1e-6
        loc = glob & (np.abs(f - f0) <= 3.0 + 1e-6)
        ax.axhline(np.percentile(c[glob], 95), color=INK2, lw=0.7, ls=(0, (3, 2)))
        ax.hlines(np.percentile(c[loc], 95), f0 - 3, f0 + 3, color=INK, lw=0.9, ls=(0, (1, 1)))
        ax.scatter([f0], [c[i]], s=26, color=C40 if f0 == 40 else C10, zorder=3, edgecolor="white", linewidth=1)
        ax.axhline(0, color=GRID, lw=0.8, zorder=0)
        ax.set_ylabel("Δ SNR (dB)")
        ax.set_xlim(5, 45)
        ax.set_title(f"{'A' if row == 0 else 'B'}  Registered SNR, {lab}-beat block minus other block",
                     loc="left", fontsize=8, color=INK)
    ax = fig.add_subplot(gs[2])
    sp = checks[checks.check.str.startswith("specificity") & (checks.centre_hz >= 30) & (checks.centre_hz <= 48.5)]
    ax.axhline(0, color=GRID, lw=0.8, zorder=0)
    ax.vlines(sp.centre_hz, 0, sp.t, color=INK2, lw=1.2)
    t40 = sp[sp.centre_hz == 40.0]
    ax.vlines(t40.centre_hz, 0, t40.t, color=C40, lw=2.4)
    ax.text(40.25, float(t40.t.iloc[0]), "40 Hz", fontsize=6.5, color=INK, va="center")
    ax.set_xlim(29.5, 49)
    ax.set_xlabel("Frequency (Hz)")
    ax.set_ylabel("t (block 2 − block 1)")
    ax.set_title("C  Phase-coherent SNR (exploratory), block 2 minus block 1, 38 test frequencies",
                 loc="left", fontsize=8, color=INK)
    save(fig, "fig4_frequency_specificity")


def fig_sensitivity():
    s = pd.read_csv(RES / "posthoc/coherent_sensitivity.csv")
    s = s[(s.clock_offsets == "+-50 ppm") & np.isclose(s.amplitude_cv, 0)]
    fig, ax = plt.subplots(figsize=(3.6, 2.7))
    for h, col, lab in (("H1_40Hz", C40, "40 Hz"), ("H2_10Hz", C10, "10 Hz")):
        for det, ls, mk in (("registered", "-", "o"), ("coherent", (0, (3, 2)), "s")):
            g = s[(s.hypothesis == h) & (s.detector == det)].sort_values("amp_uv")
            ax.plot(g.amp_uv, g.power, color=col, ls=ls, marker=mk, ms=3.2, lw=1.4,
                    mfc=col if det == "registered" else "white", label=f"{lab}, {det}")
    ax.axhline(0.8, color=INK2, lw=0.6, ls=(0, (1, 2)))
    ax.axhline(0.025, color=INK2, lw=0.5, ls=(0, (1, 2)))
    ax.set_xlabel("Injected response amplitude (µV, peak)")
    ax.set_ylabel("Power (one-sided α = .025)")
    ax.set_ylim(0, 1.03)
    ax.legend(fontsize=6.2, loc="lower right")
    save(fig, "fig5_sensitivity")


RAW, REGC, MODEL = "#6a4ce2", "#00b894", INK2     # palette slots 7, 3 (not the block colours)


def fig_timebase():
    cv = pd.read_csv(RES / "posthoc/timebase_curve.csv")
    chf = pd.read_csv(RES / "posthoc/timebase_chf.csv")
    fig = plt.figure(figsize=(7.0, 4.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[0.55, 1], width_ratios=[1.5, 1], hspace=0.6, wspace=0.3)
    ax = fig.add_subplot(gs[0, :])
    rng = np.random.default_rng(3)
    t_true = np.arange(48) / 256.0
    delays = np.array([0.006, -0.004, 0.005, -0.003])  # one arrival-time error per 12-sample packet (ms scale)
    stamps = t_true + np.repeat(delays, 12)
    ax.scatter(t_true * 1000, np.ones(48), s=9, color=INK, zorder=3)
    ax.scatter(stamps * 1000, np.zeros(48), s=9, color=RAW, zorder=3)
    for i in range(48):
        ax.plot([t_true[i] * 1000, stamps[i] * 1000], [1, 0], color=GRID, lw=0.5, zorder=1)
    for k in range(4):
        ax.axvspan(t_true[k * 12] * 1000 - 1.5, t_true[k * 12 + 11] * 1000 + 1.5, ymin=0.02, ymax=0.18, color="#f2f2f2", zorder=0)
    sig = np.sin(2 * np.pi * 40 * np.linspace(0, 0.19, 400))
    ax.plot(np.linspace(0, 190, 400), 1.45 + 0.25 * sig, color=C40, lw=1.0)
    ax.text(192, 1.45, "40 Hz response", fontsize=6.5, color=INK, va="center")
    ax.text(192, 1.0, "true sample times (n/256 s)", fontsize=6.5, color=INK, va="center")
    ax.text(192, 0.0, "stored receive timestamps:\none arrival error per 12-sample packet", fontsize=6.5, color=RAW, va="center")
    ax.set_xlim(-5, 260)
    ax.set_ylim(-0.5, 1.9)
    ax.axis("off")
    ax.set_title("A  Samples are taken on the headband clock but stored with their packet's arrival time",
                 loc="left", fontsize=8, color=INK)
    ax = fig.add_subplot(gs[1, 0])
    c2 = cv[cv.freq_hz != 80.0]
    ax.plot(chf.freq_hz, chf.retention_db, color=MODEL, lw=1.0, ls=(0, (2, 2)), label="predicted from measured jitter")
    ax.fill_between(c2.freq_hz, c2.loss_timestamps_q25, c2.loss_timestamps_q75, color=RAW, alpha=0.2, lw=0)
    ax.plot(c2.freq_hz, c2.loss_timestamps_median_db, color=RAW, marker="o", ms=3.2, lw=1.4, label="raw receive timestamps")
    ax.plot(cv.freq_hz, cv.loss_regression_median_db, color=REGC, marker="s", ms=3.2, lw=1.4,
            label="regression-corrected timestamps")
    ax.scatter([80], [-46.5], marker="v", s=28, color=RAW, zorder=4, clip_on=False)
    ax.annotate("80 Hz: line lost entirely\n(minimum of the jitter function)", xy=(80, -45.5), xytext=(84, -33),
                fontsize=6, color=INK2, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.5))
    ax.axhline(0, color=GRID, lw=0.8, zorder=0)
    ax.set_ylim(-48, 3)
    ax.set_xlabel("Frequency of a steady line (Hz)")
    ax.set_ylabel("Line power vs sample clock (dB)")
    ax.set_title("B  Loss by frequency", loc="left", fontsize=8, color=INK)
    ax.legend(fontsize=6, loc="lower left")
    ax = fig.add_subplot(gs[1, 1])
    m = cv.dropna(subset=["mains_snr_clock"])
    x = np.arange(len(m))
    w = 0.26
    for k, (col, lab, c) in enumerate((("mains_snr_clock", "sample clock", INK2),
                                       ("mains_snr_timestamps", "raw timestamps", RAW),
                                       ("mains_snr_regression", "regression-corrected", REGC))):
        ax.bar(x + (k - 1) * (w + 0.02), m[col], w, color=c, label=lab)
    ax.set_xticks(x, [f"{int(v)} Hz mains" for v in m.freq_hz])
    ax.set_ylabel("SNR (dB)")
    ax.set_ylim(0, 30)
    ax.set_title("C  Mains lines", loc="left", fontsize=8, color=INK)
    ax.legend(fontsize=6, loc="upper center")
    save(fig, "fig6_timebase")


def fig_speccurve():
    sc = pd.read_csv(RES / "posthoc/coherent_speccurve.csv")
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.6), sharey=False)
    for ax, (h, lab, col) in zip(axes, (("H1_40Hz", "40 Hz (block 2 − block 1)", C40), ("H2_10Hz", "10 Hz (block 1 − block 2)", C10))):
        g = sc[(sc.hypothesis == h) & (sc.test == "t")].sort_values("t").reset_index(drop=True)
        ax.axhline(0, color=GRID, lw=0.8)
        ax.axhline(2.03, color=INK2, lw=0.5, ls=(0, (1, 2)))
        ax.scatter(g.index, g.t, s=10, color=[INK if m else col for m in g.main], zorder=3)
        ax.set_xlabel("Specification (sorted by t)")
        ax.set_title(f"{'A' if h == 'H1_40Hz' else 'B'}  {lab}", loc="left", fontsize=8, color=INK)
    axes[0].set_ylabel("t (36 specifications)")
    save(fig, "figS1_specification_curve")


def fig_design():
    """Protocol (final software version), analysis windows, stimulus per ear and electrode positions."""
    from matplotlib.patches import Circle, Rectangle
    fig = plt.figure(figsize=(7.0, 3.6))
    ax = fig.add_axes([0.04, 0.50, 0.94, 0.42])
    stages = [("Entry\nsurvey", 130, "#d9d9d9", None), ("Accli-\nmation", 150, "#eeeeee", None),
              ("Resting\nbaseline", 300, "#eeeeee", None), ("", 30, "#d9d9d9", None),
              ("Block 1: 10 spoken statements\n10 Hz binaural beat", 600, BEAT, "block1"),
              ("Post-task\nsurvey", 250, "#d9d9d9", None), ("", 30, "#d9d9d9", None),
              ("Block 2: 10 illusion images\n40 Hz binaural beat", 600, OTHER, "block2"),
              ("Final\nsurvey", 250, "#d9d9d9", None)]
    x = 0
    pos = {}
    for lab, dur, col, key in stages:
        ax.add_patch(Rectangle((x + 4, 0.45), dur - 8, 0.4, fc=col, ec="none"))
        if lab:
            ax.text(x + dur / 2, 0.65, lab, ha="center", va="center", fontsize=6.5,
                    color="white" if key else INK)
        pos[lab.split("\n")[0] if lab else f"intro{x}"] = (x, dur)
        if key:
            pos[key] = (x, dur)
        x += dur
    for key, (a, b), lab in (("baseline", (130 + 150 + 30, 130 + 150 + 300 - 30), "baseline\nwindow"),
                             ("block1", (pos["block1"][0] + 90, pos["block1"][0] + 600 - 60), "block-1 window"),
                             ("block2", (pos["block2"][0] + 90, pos["block2"][0] + 600 - 60), "block-2 window")):
        ax.plot([a, b], [0.33, 0.33], color=INK, lw=1.2)
        ax.plot([a, a], [0.30, 0.36], color=INK, lw=1.2)
        ax.plot([b, b], [0.30, 0.36], color=INK, lw=1.2)
        ax.text((a + b) / 2, 0.22, lab, ha="center", va="top", fontsize=6.5, color=INK2)
    ax.text(130 + 150 + 150, 0.92, "no audio", ha="center", fontsize=6.5, color=INK2)
    ax.annotate("", xy=(x, 0.02), xytext=(0, 0.02), arrowprops=dict(arrowstyle="->", color=INK2, lw=0.6))
    for mins in range(0, int(x / 60) + 1, 5):
        ax.plot([mins * 60, mins * 60], [0.0, 0.04], color=INK2, lw=0.6)
        ax.text(mins * 60, -0.04, f"{mins}", ha="center", va="top", fontsize=6, color=INK2)
    ax.text(x, 0.07, "min", ha="right", fontsize=6.5, color=INK2)
    ax.set_xlim(-10, x + 10)
    ax.set_ylim(-0.12, 1.0)
    ax.axis("off")
    ax.set_title("A  Session protocol and analysis windows (EEG worn throughout)", loc="left", fontsize=8,
                 color=INK)

    bx = fig.add_axes([0.04, 0.02, 0.58, 0.40])
    bx.axis("off")
    bx.set_xlim(0, 1)
    bx.set_ylim(0, 1)
    bx.set_title("B  Stimulus: one pure tone per ear (no beat in either ear's signal)", loc="left", fontsize=8,
                 color=INK)
    for yy, col, left, right, beat, extra in ((0.62, BEAT, 170, 180, 10, "speech mixed in: 7 dB softer unweighted,\nlouder A-weighted"),
                                             (0.18, OTHER, 134, 174, 40, "no speech; tones about 1 ERB apart,\nheard as roughness rather than beating")):
        bx.text(0.0, yy + 0.12, f"left ear {left} Hz", fontsize=7, color=INK)
        bx.text(0.0, yy - 0.06, f"right ear {right} Hz", fontsize=7, color=INK)
        t = np.linspace(0, 0.05, 600)
        for dy, f in ((0.15, left), (-0.03, right)):
            bx.plot(0.25 + t * 4.0, yy + dy + 0.05 * np.sin(2 * np.pi * f * t), color=col, lw=0.8)
        bx.annotate("", xy=(0.66, yy + 0.06), xytext=(0.47, yy + 0.06),
                    arrowprops=dict(arrowstyle="->", color=INK2, lw=0.8))
        bx.text(0.68, yy + 0.06, f"beat (difference) frequency {beat} Hz\n= {right} − {left} Hz\n({extra})", fontsize=6.5,
                color=INK, va="center")

    cx = fig.add_axes([0.70, 0.02, 0.28, 0.40])
    cx.set_aspect("equal")
    cx.axis("off")
    cx.set_title("C  Muse S electrodes", loc="left", fontsize=8, color=INK)
    cx.add_patch(Circle((0, 0), 1.0, fill=False, ec=INK2, lw=0.8))
    cx.plot([-0.12, 0, 0.12], [0.99, 1.15, 0.99], color=INK2, lw=0.8)
    for name, (xx, yy), col in (("AF7", (-0.45, 0.78), INK2), ("AF8", (0.45, 0.78), INK2),
                                ("TP9", (-0.95, -0.25), INK), ("TP10", (0.95, -0.25), INK),
                                ("Fpz", (0, 0.97), "#999999")):
        cx.add_patch(Circle((xx, yy), 0.08, color=col, ec="white", lw=1, zorder=3))
        if name == "Fpz":
            cx.text(0.16, 1.12, "Fpz (reference)", ha="left", va="center", fontsize=6.5, color=INK2)
        else:
            dx = -0.12 if name == "TP9" else (0.12 if name == "TP10" else 0)
            cx.text(xx + dx, yy - 0.16, name, ha="right" if name == "TP9" else ("left" if name == "TP10" else "center"),
                    va="top", fontsize=6.5, color=INK)
    cx.text(0, 0.05, "primary: TP9/TP10\n(under the ear cups)", ha="center", fontsize=6.5, color=INK2)
    cx.set_xlim(-1.35, 1.35)
    cx.set_ylim(-1.2, 1.3)
    save(fig, "fig1_design")


def main() -> int:
    fig_design()
    F, spec = load_spectra()
    fig_spectra(F, spec)
    fig_contrasts()
    fig_frequency_null(F, spec)
    fig_sensitivity()
    fig_timebase()
    fig_speccurve()
    print("figures in", FIG)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

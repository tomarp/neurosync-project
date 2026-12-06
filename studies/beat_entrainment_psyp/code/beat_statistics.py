#!/usr/bin/env python3
"""Confirmatory and secondary tests of the beat-frequency EEG response (sections 4, 6 and 7 of ../preregistration.md).

Input: the participant-level SNR rows written by beat_spectra.py (and, for the frequency-null check, the
median spectra). Output (aggregate only, published):
  primary_tests.csv        H1 (40 Hz) and H2 (10 Hz): paired contrast, one-sided t-test, Holm, TOST if not significant
  secondary_tests.csv      versus baseline, frontal channels, local-maximum SNR, both-channel subset, anchored windows,
                           without operator-logged audio events, control frequencies
  robustness_models.csv    linear mixed model per hypothesis (beat-on x sum-coded channel, participant random intercept)
  frequency_null.csv       the same contrast at every 0.1 Hz bin, 5-45 Hz (global) and within 3 Hz (local)
  artefact_check.csv       SNR at the folded carrier frequencies per channel: is the audio signal itself in the EEG?
  conclusions.csv          the interpretation rule of section 7 applied to each hypothesis
  moderators.csv           exploratory: lighting condition and distance of the individual alpha peak from 10 Hz
  snr_summary.csv          mean, SD and n of the SNR per phase, channel and frequency
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

PRIMARY_CH = ["TP9", "TP10"]
FRONTAL_CH = ["AF7", "AF8"]
SESOI_DZ = 0.5          # equivalence bounds, standardized paired difference
ALPHA = 0.05
ARTEFACT_DB = 3.0       # mean carrier-alias SNR above this in the block that plays it flags electrical pickup
NB_INNER, NB_OUTER = 0.3, 1.0   # SNR neighbour bins, as in beat_spectra.py
SPECIFIC_FRACTION = 0.05   # frequency-null: target in the top 5 % of bins
LOCAL_NULL_HZ = (0.5, 3.0)  # local frequency-null: bins 0.5-3.0 Hz from the target

# (hypothesis, frequency column, phase where the beat plays, comparison phase)
PRIMARY = [("H1_40Hz", "beat40", "block2", "block1"), ("H2_10Hz", "beat10", "block1", "block2")]
TARGET_HZ = {"beat10": 10.0, "beat40": 40.0}
# Carrier aliases: folded frequency and the block (hypothesis) in which the carrier plays.
ALIASES = {"alias170": (86, "block1", "H2_10Hz"), "alias180": (76, "block1", "H2_10Hz"),
           "alias134": (122, "block2", "H1_40Hz"), "alias174": (82, "block2", "H1_40Hz")}
# Operator log (dataset paper, deviation log): audio or headphone disruption (P03, P17) and a restart of
# task block 1 (P35). Excluded only in the corresponding secondary analysis.
OPERATOR_AUDIO_EVENTS = {"P03", "P17", "P35"}


def holm(p: list[float]) -> list[float]:
    order = np.argsort(p)
    adj, running = np.empty(len(p)), 0.0
    for rank, i in enumerate(order):
        running = max(running, (len(p) - rank) * p[i])
        adj[i] = min(1.0, running)
    return adj.tolist()


def channel_mean(rows: pd.DataFrame, value: str, channels: list[str], both_only: bool = False,
                 exclude: set[str] | None = None) -> pd.DataFrame:
    """Per session and phase: mean of `value` over the valid channels in `channels` (participant-level)."""
    d = rows[rows.channel.isin(channels) & rows.valid & rows[value].notna()]
    if exclude:
        d = d[~d.participant_id.isin(exclude)]
    g = d.groupby(["session_id", "participant_id", "light_condition", "phase"])[value].agg(["mean", "count"]).reset_index()
    if both_only:
        g = g[g["count"] == len(channels)]
    return g.pivot_table(index=["session_id", "participant_id", "light_condition"], columns="phase", values="mean").reset_index()


def paired(wide: pd.DataFrame, a: str, b: str, alternative: str) -> dict:
    d = (wide[a] - wide[b]).dropna()
    n = len(d)
    if n < 3:
        return {"n": n}
    m, sd = float(d.mean()), float(d.std(ddof=1))
    se = sd / np.sqrt(n)
    tcrit = stats.t.ppf(0.975, n - 1)
    t, p = stats.ttest_1samp(d, 0.0, alternative=alternative)
    w = stats.wilcoxon(d, alternative=alternative) if np.any(d != 0) else None
    return {"n": n, "mean_diff_db": m, "sd_diff_db": sd, "ci95_low": m - tcrit * se, "ci95_high": m + tcrit * se,
            "dz": m / sd if sd > 0 else np.nan, "t": float(t), "p": float(p),
            "wilcoxon_p": float(w.pvalue) if w is not None else np.nan}


def tost(wide: pd.DataFrame, a: str, b: str) -> dict:
    """Two one-sided tests against +/- SESOI_DZ standard deviations of the paired difference."""
    d = (wide[a] - wide[b]).dropna()
    n, sd = len(d), float(d.std(ddof=1))
    bound = SESOI_DZ * sd
    p_low = stats.ttest_1samp(d, -bound, alternative="greater").pvalue
    p_high = stats.ttest_1samp(d, bound, alternative="less").pvalue
    p = float(max(p_low, p_high))
    return {"tost_bound_db": bound, "tost_p": p, "equivalent": bool(p < ALPHA)}


def alpha_adjusted(rows: pd.DataFrame, on: str, off: str) -> dict:
    """H2 alpha adjustment: regress the 10 Hz SNR contrast on the change in alpha-band power (8-12 Hz, dB,
    temporal channels) across participants; the intercept is the contrast at zero alpha change (one-sided)."""
    rows = rows.assign(alpha_db=10 * np.log10(rows["alpha_power"]))
    snr = channel_mean(rows, "beat10_snr_db", PRIMARY_CH)
    alp = channel_mean(rows, "alpha_db", PRIMARY_CH)
    d = pd.DataFrame({"d10": snr[on] - snr[off], "dalpha": alp[on] - alp[off]}).dropna()
    n = len(d)
    if n < 5:
        return {"alpha_adj_n": n}
    x = np.c_[np.ones(n), d.dalpha]
    beta = np.linalg.lstsq(x, d.d10.to_numpy(), rcond=None)[0]
    resid = d.d10.to_numpy() - x @ beta
    cov = (resid @ resid / (n - 2)) * np.linalg.inv(x.T @ x)
    t = beta[0] / np.sqrt(cov[0, 0])
    return {"alpha_adj_n": n, "alpha_change_db_mean": float(d.dalpha.mean()), "alpha_adj_slope": float(beta[1]),
            "alpha_adj_intercept_db": float(beta[0]), "alpha_adj_p": float(stats.t.sf(t, n - 2))}


def primary_tests(rows: pd.DataFrame) -> pd.DataFrame:
    out = []
    for hyp, freq, on, off in PRIMARY:
        wide = channel_mean(rows, f"{freq}_snr_db", PRIMARY_CH)
        r = {"hypothesis": hyp, "frequency": freq, "beat_phase": on, "comparison_phase": off,
             "channels": "+".join(PRIMARY_CH), **paired(wide, on, off, "greater")}
        if freq == "beat10":
            r.update(alpha_adjusted(rows, on, off))
        r["_wide"] = wide
        out.append(r)
    for r, p in zip(out, holm([r["p"] for r in out])):
        r["p_holm"] = p
        r["contrast_significant"] = bool(p < ALPHA)
        # H2 also requires the alpha-adjusted contrast to be positive (section 4 of the plan).
        alpha_ok = r["frequency"] != "beat10" or r.get("alpha_adj_p", 1.0) < ALPHA
        r["supported"] = bool(r["contrast_significant"] and alpha_ok)
        r.update(tost(r.pop("_wide"), r["beat_phase"], r["comparison_phase"]) if not r["contrast_significant"] else {})
    return pd.DataFrame(out)


def secondary_tests(rows: pd.DataFrame) -> pd.DataFrame:
    specs = []   # (test, value, channels, phase, comparison phase, both channels only, excluded participants)
    for hyp, freq, on, off in PRIMARY:
        specs += [(f"{hyp}_vs_baseline", f"{freq}_snr_db", PRIMARY_CH, on, "baseline", False, None),
                  (f"{hyp}_frontal", f"{freq}_snr_db", FRONTAL_CH, on, off, False, None),
                  (f"{hyp}_localmax", f"{freq}_snr_db_localmax", PRIMARY_CH, on, off, False, None),
                  (f"{hyp}_both_channels_only", f"{freq}_snr_db", PRIMARY_CH, on, off, True, None),
                  (f"{hyp}_anchored_windows", f"{freq}_snr_db", PRIMARY_CH, f"{on}_anchored", f"{off}_anchored",
                   False, None),
                  (f"{hyp}_without_operator_audio_events", f"{freq}_snr_db", PRIMARY_CH, on, off, False,
                   OPERATOR_AUDIO_EVENTS)]
    # Control frequencies near each beat: the same contrasts should show nothing.
    specs += [("control37_block2_vs_block1", "control37_snr_db", PRIMARY_CH, "block2", "block1", False, None),
              ("control13_block1_vs_block2", "control13_snr_db", PRIMARY_CH, "block1", "block2", False, None)]
    out = []
    for name, value, chans, on, off, both, excl in specs:
        wide = channel_mean(rows, value, chans, both_only=both, exclude=excl)
        if on not in wide or off not in wide:
            out.append({"test": name, "value": value, "channels": "+".join(chans), "phase": on,
                        "comparison_phase": off, "n": 0})
            continue
        out.append({"test": name, "value": value, "channels": "+".join(chans), "phase": on, "comparison_phase": off,
                    **paired(wide, on, off, "two-sided")})
    for r, p in zip(out, holm([r.get("p", 1.0) for r in out])):
        r["p_holm_secondary_family"] = p
    return pd.DataFrame(out)


def mixed_models(rows: pd.DataFrame) -> pd.DataFrame:
    try:
        import statsmodels.formula.api as smf
    except ImportError:
        return pd.DataFrame([{"note": "statsmodels not installed"}])
    out = []
    for hyp, freq, on, off in PRIMARY:
        d = rows[rows.channel.isin(PRIMARY_CH) & rows.valid & rows.phase.isin([on, off])].copy()
        d["beat_on"] = (d.phase == on).astype(int)
        d = d.rename(columns={f"{freq}_snr_db": "snr"}).dropna(subset=["snr"])
        # Sum-coded channel: the beat_on coefficient is the effect averaged over TP9 and TP10.
        res = smf.mixedlm("snr ~ beat_on * C(channel, Sum)", d, groups=d["participant_id"]).fit(reml=True)
        out.append({"hypothesis": hyp, "term": "beat_on", "estimate_db": res.params["beat_on"],
                    "se": res.bse["beat_on"], "p_two_sided": res.pvalues["beat_on"], "n_rows": len(d),
                    "n_participants": d.participant_id.nunique()})
    return pd.DataFrame(out)


def frequency_null(npz: Path, rows: pd.DataFrame) -> pd.DataFrame:
    """The primary contrast at every 0.1 Hz bin from 5 to 45 Hz: where does the beat frequency rank?

    Per session and phase the SNR curve is averaged over the valid temporal channels (as the primary outcome),
    the curves are differenced (beat block minus other block) and averaged over sessions with both phases.
    Global null: all bins more than 0.5 Hz from the target. Local null: bins 0.5-3.0 Hz from the target, which
    share the broad spectral features near it (the alpha peak near 10 Hz)."""
    z = np.load(npz)
    freqs, keys, spectra = z["freqs"], [k.split("|") for k in z["keys"]], z["spectra"]
    lookup = {tuple(k): s for k, s in zip(keys, spectra)}
    df = freqs[1] - freqs[0]
    inner, outer = int(round(NB_INNER / df)), int(round(NB_OUTER / df))
    idx = np.where((freqs >= 5 - 1e-6) & (freqs <= 45 + 1e-6))[0]

    def snr_curve(spec):
        out = np.full(len(idx), np.nan)
        for j, i in enumerate(idx):
            nb = np.r_[spec[i - outer:i - inner + 1], spec[i + inner:i + outer + 1]]
            out[j] = 10 * np.log10(spec[i] / nb.mean())
        return out

    def phase_curve(sid, phase):
        curves = [snr_curve(lookup[(sid, phase, ch)]) for ch in PRIMARY_CH if (sid, phase, ch) in lookup]
        return np.mean(curves, axis=0) if curves else None

    sessions = sorted({k[0] for k in lookup})
    res = []
    for hyp, freq, on, off in PRIMARY:
        diffs = []
        for sid in sessions:
            a, b = phase_curve(sid, on), phase_curve(sid, off)
            if a is not None and b is not None:
                diffs.append(a - b)
        mean_diff = np.mean(diffs, axis=0)
        target = TARGET_HZ[freq]
        dist = np.abs(freqs[idx] - target)
        ti = int(np.argmin(dist))
        glob_ = dist > 0.5 + 1e-6
        local = (dist > LOCAL_NULL_HZ[0] + 1e-6) & (dist <= LOCAL_NULL_HZ[1] + 1e-6)
        fg = float((mean_diff[glob_] >= mean_diff[ti]).mean())
        fl = float((mean_diff[local] >= mean_diff[ti]).mean())
        res.append({"hypothesis": hyp, "target_hz": target, "n_sessions": len(diffs),
                    "mean_contrast_at_target_db": float(mean_diff[ti]),
                    "global_null_bins": int(glob_.sum()), "global_fraction_at_or_above_target": fg,
                    "global_null_p95_db": float(np.percentile(mean_diff[glob_], 95)),
                    "local_null_bins": int(local.sum()), "local_fraction_at_or_above_target": fl,
                    "local_null_p95_db": float(np.percentile(mean_diff[local], 95)),
                    "frequency_specific": bool(fg <= SPECIFIC_FRACTION and fl <= SPECIFIC_FRACTION)})
    return pd.DataFrame(res)


def artefact_check(rows: pd.DataFrame) -> pd.DataFrame:
    """Mean SNR (over sessions) at each folded carrier frequency, per channel, in the block that plays the carrier
    and in the no-audio baseline. A channel mean above ARTEFACT_DB flags possible electrical pickup."""
    out = []
    for name, (folded, phase, hyp) in ALIASES.items():
        for ch in PRIMARY_CH + FRONTAL_CH:
            sel = rows.valid & (rows.channel == ch)
            d = rows[sel & (rows.phase == phase)][f"{name}_snr_db"].dropna()
            base = rows[sel & (rows.phase == "baseline")][f"{name}_snr_db"].dropna()
            out.append({"alias": name, "folded_hz": folded, "phase_playing": phase, "hypothesis": hyp, "channel": ch,
                        "n": len(d), "mean_snr_db_playing": float(d.mean()), "mean_snr_db_baseline": float(base.mean()),
                        "pickup_flag": bool(d.mean() > ARTEFACT_DB)})
    return pd.DataFrame(out)


def conclusions(primary: pd.DataFrame, null: pd.DataFrame, artefact: pd.DataFrame) -> pd.DataFrame:
    """Section 7 of the plan: the first matching rule gives the conclusion for each hypothesis."""
    out = []
    for r in primary.itertuples():
        spec = bool(null.set_index("hypothesis").loc[r.hypothesis, "frequency_specific"])
        flag = bool(artefact[artefact.hypothesis == r.hypothesis].pickup_flag.any())
        equivalent = bool(getattr(r, "equivalent", False)) if not r.contrast_significant else False
        if r.supported and spec and not flag:
            c = "frequency-specific EEG response to the beat detected"
        elif r.supported and spec and flag:
            c = "response at the beat frequency detected; electrical pickup cannot be excluded"
        elif r.supported:
            c = "SNR higher at the beat frequency but not specific to it; not interpreted as a response to the beat"
        elif r.contrast_significant:
            c = "SNR at 10 Hz higher in the beat block but not separable from the change in alpha power"
        elif equivalent:
            c = "no response at the beat frequency larger than d_z = 0.5"
        else:
            c = "inconclusive"
        out.append({"hypothesis": r.hypothesis, "supported": bool(r.supported), "frequency_specific": spec,
                    "pickup_flag": flag, "equivalent": equivalent, "conclusion": c})
    return pd.DataFrame(out)


def moderators(rows: pd.DataFrame, npz: Path) -> pd.DataFrame:
    out = []
    for hyp, freq, on, off in PRIMARY:
        wide = channel_mean(rows, f"{freq}_snr_db", PRIMARY_CH)
        wide["diff"] = wide[on] - wide[off]
        red, blue = wide[wide.light_condition == "red"]["diff"].dropna(), wide[wide.light_condition == "blue"]["diff"].dropna()
        t = stats.ttest_ind(red, blue, equal_var=False)
        out.append({"hypothesis": hyp, "moderator": "light_condition", "n_red": len(red), "n_blue": len(blue),
                    "mean_red_db": red.mean(), "mean_blue_db": blue.mean(), "p_two_sided": float(t.pvalue)})
    # Individual alpha peak frequency (7-13 Hz, baseline, TP channels) versus the 10 Hz contrast. The peak is
    # taken after removing the 1/f trend (straight line in log-log coordinates, fitted on 2-40 Hz without
    # 7-14 Hz); a maximum at the band edge means no alpha peak, and the channel is not used.
    z = np.load(npz)
    freqs, keys, spectra = z["freqs"], [k.split("|") for k in z["keys"]], z["spectra"]
    band = (freqs >= 7 - 1e-6) & (freqs <= 13 + 1e-6)
    fit = (freqs >= 2) & (freqs <= 40) & ~((freqs >= 7) & (freqs <= 14))
    iaf = {}
    for (sid, phase, ch), s in zip(map(tuple, keys), spectra):
        if phase == "baseline" and ch in PRIMARY_CH:
            logp = np.log10(np.maximum(s, 1e-30))
            coef = np.polyfit(np.log10(freqs[fit]), logp[fit], 1)
            resid = logp[band] - np.polyval(coef, np.log10(freqs[band]))
            j = int(np.argmax(resid))
            if 0 < j < band.sum() - 1:
                iaf.setdefault(sid, []).append(freqs[band][j])
    wide = channel_mean(rows, "beat10_snr_db", PRIMARY_CH)
    wide["diff"] = wide["block1"] - wide["block2"]
    wide["iaf_distance_hz"] = wide.session_id.map(lambda s: abs(np.mean(iaf[s]) - 10.0) if s in iaf else np.nan)
    d = wide.dropna(subset=["diff", "iaf_distance_hz"])
    rho, p = stats.spearmanr(d["iaf_distance_hz"], d["diff"]) if len(d) > 3 else (np.nan, np.nan)
    out.append({"hypothesis": "H2_10Hz", "moderator": "distance_of_individual_alpha_peak_from_10Hz", "n": len(d),
                "spearman_rho": rho, "p_two_sided": p})
    return pd.DataFrame(out)


def snr_summary(rows: pd.DataFrame) -> pd.DataFrame:
    cols = [c for c in rows.columns if c.endswith("_snr_db")]
    long = rows[rows.valid].melt(id_vars=["phase", "channel"], value_vars=cols, var_name="frequency", value_name="snr_db")
    return (long.groupby(["frequency", "phase", "channel"])["snr_db"]
                .agg(n="count", mean="mean", sd="std", median="median").reset_index())


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--rowdir", type=Path, required=True)
    p.add_argument("--outdir", type=Path, required=True)
    a = p.parse_args()
    rows = pd.read_csv(a.rowdir / "beat_snr_rows.csv")
    npz = a.rowdir / "beat_spectra.npz"
    a.outdir.mkdir(parents=True, exist_ok=True)
    primary, null, artefact = primary_tests(rows), frequency_null(npz, rows), artefact_check(rows)
    tables = {
        "primary_tests.csv": primary,
        "secondary_tests.csv": secondary_tests(rows),
        "robustness_models.csv": mixed_models(rows),
        "frequency_null.csv": null,
        "artefact_check.csv": artefact,
        "conclusions.csv": conclusions(primary, null, artefact),
        "moderators.csv": moderators(rows, npz),
        "snr_summary.csv": snr_summary(rows),
    }
    for name, t in tables.items():
        t.to_csv(a.outdir / name, index=False)
    print(tables["primary_tests.csv"].to_string(index=False))
    print(tables["conclusions.csv"].to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

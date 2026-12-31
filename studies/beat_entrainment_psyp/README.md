# EEG response at the binaural-beat frequencies (pre-registered)

**Paper (in preparation):** *No detectable beat-frequency EEG response to 10 Hz and 40 Hz binaural beats
during cognitive tasks: a pre-registered frequency-tagging study with a consumer EEG headband.* Target journal:
International Journal of Psychophysiology. Status: **pre-registered on Zenodo (2026-12-06), before the outcome
was computed; registered and post-hoc analyses run; manuscript in preparation.**

**Pre-registration:** Tomar, P., & Pisello, A. L. (2026). *Pre-registration: EEG response at the
binaural-beat frequencies during cognitive work (NEUROSYNC).* Zenodo.
[10.5281/zenodo.24889696](https://doi.org/10.5281/zenodo.24889696). The record holds the plan (PDF) and
the code at the registered commit
[`3836323`](https://github.com/tomarp/neurosync-project/commit/38363236d9ef5c0167f40322d95c076a29ca12c3);
any later change to the analysis code is a deviation and is reported as such.

**Question:** Did the participants' EEG respond at the beat frequency, 10 Hz during block 1 and
40 Hz during block 2? The outcome is the signal-to-noise ratio (SNR) at the beat frequency, power at
the exact frequency relative to neighbouring frequencies (0.3–1.0 Hz away), which isolates a
frequency-specific response from the broadband differences between tasks. The 10 Hz test is also
adjusted for the change in alpha-band power between the blocks. The analytical unit is one
participant × protocol phase.

**Time base:** the Muse S samples at a fixed 256 Hz; the timestamps in `eeg.csv` are Bluetooth
receive times that wander by tens of milliseconds, and some lost packets are hidden by smoothed
timestamps. The spectra therefore use the sample clock within gap-free runs (split at visible gaps
and at hidden losses), and the timestamps only to select windows and detect gaps.

The full plan, with hypotheses, windows, pre-processing, tests, sample size and interpretation rules,
is in [`preregistration.md`](preregistration.md).

## Result of the registered analysis (2026-12-06)

Run after the registration was published, with the registered code unchanged; no deviation from the
plan. 38 participants in both primary contrasts; all secondary samples as expected (section 5.2).

| | H1: 40 Hz, block 2 − block 1 | H2: 10 Hz, block 1 − block 2 |
|---|---|---|
| Mean difference in SNR (95 % CI) | 0.12 dB (−0.15 to 0.38) | 0.15 dB (−0.14 to 0.44) |
| d_z; one-sided p (Holm) | 0.15; 0.19 (0.30) | 0.17; 0.15 (0.30) |
| Equivalence, bounds d_z = ±0.5 | equivalent (±0.41 dB, p = 0.018) | equivalent (±0.44 dB, p = 0.025) |
| Frequency-specific; pickup flag | no; no | no; no |
| **Conclusion (section 7)** | **no response at 40 Hz larger than d_z = 0.5** | **no response at 10 Hz larger than d_z = 0.5** |

None of the 14 secondary tests, the control frequencies or the mixed models differed from zero
(all Holm-adjusted p = 1.0; mixed-model p = 0.51 and 0.19). Mean SNR at 10 and 40 Hz lay between −0.51 and 0.21 dB in every phase and channel (no spectral line in any
phase). Tables: [`results/`](results/).

## Post-hoc analyses (not pre-registered)

Added after the registered result, to interpret it. They do not change the registered conclusions. Run them after
`run_analysis.py`, in this order; each script describes its method and outputs in its header.

| Script (`code/`) | Question | Main tables (`results/posthoc/`) |
|---|---|---|
| `posthoc_analyses.py` | Bayes factors, stricter cleaning, detection per participant, harmonics, artefacts, audibility | `bayes_factors`, `cleaning_robustness`, `individual_detection`, `extras_harmonics_ci`, `artefact_*`, `instrument_line`, `audibility_association` |
| `posthoc_sensitivity.py` | Which response amplitude would have been detected; first phase-coherent detector | `sensitivity`, `sensitivity_mde`, `coherent_detection`, `coherent_individual` |
| `posthoc_coherent_checks.py` | Specificity and artefact checks of the coherent result | `coherent_checks` |
| `posthoc_timebase.py`, `posthoc_timebase_chf.py` | What a spectral line loses on Bluetooth receive timestamps | `timebase_*` |
| `posthoc_playback_check.py` | Did playback cover the analysis windows? | `playback_check` |
| `posthoc_stimulus_check.py` | Carriers, beat, level and leakage of the audio files | `stimulus_check` |
| `posthoc_coherent.py` | Exact phase-coherent detection, 144 specifications, family-wise inference, power with unequal responses | `coherent_main`, `coherent_speccurve`, `coherent_familywise`, `coherent_phase`, `coherent_sensitivity`, `coherent_playback` |
| `posthoc_figures.py` | Figures | `figures/` |

- **Detection limits.** Injected 40 Hz and 10 Hz signals are detected by the registered test with 80 % power from 0.18 and
  0.45 µV (peak); with unequal responses between participants from 0.18 and 0.42–0.45 µV.
- **Coherent 40 Hz contrast.** The exploratory phase-coherent detector gives a positive 40 Hz contrast (t = 2.6). It is not
  significant over the whole search (family-wise p = 1.0), and over the 40 Hz settings alone p = 0.11. Five of 38 participants
  pass the individual threshold in the 40 Hz block (1.8 expected; p = 0.036, uncorrected). This is a hypothesis for a new study, not
  a detected response.
- **Inputs outside this repository.** `posthoc_playback_check.py` needs `ffmpeg` and the session videos, which are not in the
  Zenodo dataset; the last section of `posthoc_coherent.py` uses its output. `posthoc_stimulus_check.py` needs `ffmpeg` and
  the [platform repository](https://github.com/tomarp/neurosync-platform) as `platform/`.

## Chain: dataset → analyses → results

```text
data/dataset/sessions/*/physiology/eeg.csv      raw Muse EEG (TP9, AF7, AF8, TP10)
data/dataset/metadata/timeline_master.csv       reconstructed protocol phases
data/dataset/metadata/session_index.csv         sessions with EEG
   │
   ├─ code/beat_spectra.py --inventory-only  ─► results/data_quality.csv        clean segments per phase and channel
   │
   ├─ code/beat_spectra.py                   ─► data/beat_snr_rows.csv          SNR per session, phase, channel (not published)
   │                                            data/beat_spectra.npz           median spectra (not published)
   │
   └─ code/beat_statistics.py                ─► results/primary_tests.csv       H1 (40 Hz), H2 (10 Hz, alpha-adjusted), Holm, TOST
                                                results/secondary_tests.csv     vs baseline, frontal, local maximum, anchored
                                                                                windows, operator-log exclusions, controls
                                                results/robustness_models.csv   mixed models
                                                results/frequency_null.csv      specificity to the beat frequency
                                                results/artefact_check.csv      carrier pickup indicator, per channel
                                                results/conclusions.csv         interpretation rule of the plan, per hypothesis
                                                results/moderators.csv          lighting, individual alpha peak, sessions with
                                                                                archived playback code (exploratory)
                                                results/snr_summary.csv         SNR by phase, channel and frequency
```

No shared processing step is needed: the study reads the curated dataset directly.

| Command | Effect |
|---|---|
| `python studies/beat_entrainment_psyp/run_analysis.py --list` | Show the steps |
| `python studies/beat_entrainment_psyp/run_analysis.py --step data_quality` | Data-quality inventory only (no spectra) |
| `python studies/beat_entrainment_psyp/run_analysis.py` | Full analysis (as registered) |
| `python studies/beat_entrainment_psyp/code/test_synthetic.py` | Pipeline check on synthetic EEG with a known answer (40 Hz effect, 10 Hz effect, null) |
| `python studies/beat_entrainment_psyp/code/simulate_alpha_confound.py` | Simulation behind the alpha adjustment of the 10 Hz test (synthetic spectra) |

## Status

| Step | State |
|---|---|
| Stimulus check: beat files are 170/180 Hz (10 Hz) and 134/174 Hz (40 Hz) pure dichotic carriers | Done |
| Audit before registration: EEG time base, stimulus and software records, alpha confound of the 10 Hz test | Done |
| Data-quality inventory: 38 participants for the primary contrasts | Done (`results/data_quality.csv`) |
| Pipeline verified on synthetic EEG (40 Hz effect, 10 Hz effect and null scenarios) | Done |
| Pre-registration deposited on Zenodo | Done ([10.5281/zenodo.24889696](https://doi.org/10.5281/zenodo.24889696), 2026-12-06) |
| Spectra and statistics (registered analysis, no deviation) | Done (`results/`) |
| Post-hoc analyses and figures | Done (`results/posthoc/`) |
| Manuscript | In preparation |

## Relationship to the other NEUROSYNC studies

- Uses the EEG, which the AIA and ORE studies do not use, at a resolution (0.1 Hz) no other study
  uses; the Building and Environment study used broadband power per phase.
- Tests a premise of the auditory manipulation shared by all NEUROSYNC papers, which describe the
  audio as binaural-beat stimulation without testing a neural response to it.
- Makes no claim about effects of the beats on cognition or subjective state.

## Not published (working copy only)

- `data/`: participant-level SNR rows and spectra.
- `manuscript/`: drafts.

# Pre-registration: EEG response at the binaural-beat frequencies during cognitive work

Pre-registration of a secondary analysis of existing data, following the structure of the OSF
template *Preregistration for secondary data analysis*. Written in December 2026, before any
spectrum of the participants' EEG was computed, and registered by deposit on Zenodo: the Zenodo
record's publication date and DOI fix this document and the analysis code in time.

**Working title:** Do binaural beats entrain the EEG during cognitive work? A frequency-tagged
analysis of 10 Hz and 40 Hz background audio in a controlled indoor experiment.

**Authors:** Puneet Tomar, Anna Laura Pisello (Environmental Applied Physics Lab at CIRIAF,
Department of Engineering, University of Perugia, Italy).

**Analysis code:** `studies/beat_entrainment_psyp/` in https://github.com/tomarp/neurosync-project.
The registered code version is archived in the same Zenodo record (section 9).

---

## 1. Study information

### 1.1 Rationale

In the NEUROSYNC experiment, participants performed two cognitive task blocks with
binaural-beat background audio: 10 Hz during the verbal-semantic block (block 1) and 40 Hz
during the visuospatial block (block 2). A binaural beat is not present in either ear's signal; it
arises in the auditory brainstem from two tones of slightly different frequency, one per ear. Claims
that binaural beats change brain activity rest on the brain responding at the beat frequency
("frequency-following" or entrainment), and the evidence for this is mixed. No NEUROSYNC study has
tested whether the participants' EEG responded at the beat frequencies.

Block 1 and block 2 differ in task, beat frequency and position in the session, so broadband EEG
differences between the blocks cannot be attributed to the audio. A response at the beat frequency
is different: it would appear as a narrow spectral line at exactly 10.0 Hz or 40.0 Hz, whereas
task and time-on-task effects change broad bands. Comparing the power at the beat frequency with the
power at neighbouring frequencies (a signal-to-noise ratio, SNR) therefore isolates a
frequency-specific response. Each beat frequency has a block in which it plays and a comparable
block (same task context, different beat) in which it does not.

One broad rhythm is not fully removed by this comparison: the alpha rhythm, whose peak lies near
10 Hz in most adults and whose power differs between tasks. The 10 Hz hypothesis therefore carries
an explicit alpha adjustment (section 4).

### 1.2 Research question

Does binaural-beat background audio at 10 Hz and 40 Hz produce a frequency-specific EEG response at
the beat frequency, measurable with a four-channel consumer EEG headband, while participants perform
cognitive tasks?

### 1.3 Hypotheses (confirmatory)

- **H1 (40 Hz).** The SNR at 40.0 Hz over the temporal channels (TP9, TP10) is higher in block 2,
  when the 40 Hz beat plays, than in block 1, when it does not.
- **H2 (10 Hz).** The SNR at 10.0 Hz over the temporal channels is higher in block 1, when the
  10 Hz beat plays, than in block 2, when it does not, and remains so after adjustment for the
  change in alpha-band power between the blocks.

Both hypotheses are directional. The temporal channels are primary: TP9 and TP10 sit over the
mastoid–temporal region and the headband's reference is at Fpz, so they span the frontocentral-to-
mastoid axis along which auditory steady-state responses are conventionally recorded. The frontal
channels (AF7, AF8) lie close to the reference and are secondary.

---

## 2. Data description

### 2.1 Dataset

NEUROSYNC Multimodal Study Dataset (Non-Video Cohort), Zenodo, DOI 10.5281/zenodo.20733804
(restricted access). Protocol: DOI 10.17504/protocols.io.rm7vz4e52lx1/v1. Forty adult volunteers,
one session each, in the NEXT.ROOM test room at the University of Perugia, under red (n = 20) or blue
(n = 20) ambient lighting. Approved by the University of Perugia Ethical Board (Protocol 11/2024);
all participants gave informed consent.

### 2.2 Session sequence and audio delivery

In the final version of the presentation software: entry survey (a timed 130 s page), acclimation
(150 s), eyes-open resting baseline (300 s), block 1 (an introduction page, then ten spoken
statements of 60 s each, presented through the headphones over the 10 Hz binaural-beat
background), post-task survey (a timed 250 s page), block 2 (an introduction page, then ten
illusion images of 60 s each, with the 40 Hz binaural-beat background), final survey (a timed
250 s page). Every stage except the block introductions advanced on a timer; each survey was a
Google Form submitted within its page, and the submission times are the anchors of the dataset's
timeline. The acclimation and baseline had no audio. Audio was delivered through Sony WH-1000XM4
over-ear headphones (archived apparatus record); playback level was not calibrated.

The presentation software changed during data collection. Its archived snapshots show that:

- the earlier versions, which by commit time cover 26 of the 39 sessions with EEG, ran acclimation
  (160 s) before the entry survey and a timed 20 s introduction before each block, and contain no
  code that plays the beat tracks; in those sessions the tracks were played outside the archived
  software, and the start and end of playback are not documented;
- a later version (4 sessions) started the beat track when the block's introduction page loaded;
- the final version (9 sessions) starts it when the participant leaves the introduction page and
  loops it until the block ends, so it plays during the ten timed items.

Every session record assigns the 10 Hz track to block 1 and the 40 Hz track to block 2. The
operator log records an audio or headphone disruption in two sessions and a platform crash or
restart in four (one of them restarted block 1); see secondary analysis 6.1.6.

### 2.3 Stimulus

Measured from the audio files used in the sessions:

| File | Left carrier | Right carrier | Beat |
|---|---|---|---|
| `10HzBinauralBeats.mp3` | 170.0 Hz | 180.0 Hz | 10.0 Hz |
| `40HzBinauralBeats.mp3` | 134.0 Hz | 174.0 Hz | 40.0 Hz |

Each channel carries one tone (dichotic presentation). Every other spectral component is at least
45 dB below the carrier (strongest −46 dB), including the opposite carrier (−48 dB) and weak lines
at the beat frequency itself (10 Hz file: −50 and −54 dB; 40 Hz file: −57 and −58 dB); the envelope
modulation of each channel at the beat frequency is below 0.3 %. Neither file therefore contains an
amplitude-modulated beat. Two versions of each file were archived during data collection; they have
the same carriers and purity, and the earlier 40 Hz version starts with 6.5 s of silence and a
fade-in. The protocol document lists planning-stage stimulus parameters (440 Hz carriers; 40 Hz as
amplitude modulation; earphones) that were not used; the analysis is based on the files above.

### 2.4 EEG

Muse S headband, channels TP9, AF7, AF8, TP10, sampled at 256 Hz by the headband
(`sessions/<id>/physiology/eeg.csv`; 256.01 samples per second of computer time in recordings
without losses). The headband sends the samples in 12-sample Bluetooth packets, and the timestamps
in the files are receive times, which wander around the true sample times (median maximum deviation
per analysis window 33–39 ms, largest 59 ms). Lost packets appear as timestamp gaps or, in seven
sessions, as hidden losses: the recorder smoothed the timestamps over the loss, which shows only as
a lasting jump of 30–240 ms in the difference between timestamp and sample clock.

Phase boundaries in `metadata/timeline_master.csv` are reconstructed by scaling the protocol's
stage durations between the survey submissions; the study-period software did not log the start of
each block. In most sessions the reconstructed boundaries are within about a minute of the true
ones; in sessions with interruptions or a restart they can be several minutes off.

### 2.5 Prior knowledge of the data

- The authors collected the data and have published or submitted four analyses of it: survey
  descriptives (AIA conference), dataset architecture and completeness (Journal of Building
  Engineering, submitted), residualized physiology–behaviour associations (Building and Environment,
  under review) and subjective task experience (Open Research Europe, in preparation).
- The Building and Environment screening tables include **broadband** EEG power per phase (delta
  1–4, theta 4–8, alpha 8–13, beta 13–30, gamma 30–45 Hz, absolute and relative), and the authors
  have seen these. Band averages several hertz wide do not show the power in a single 0.1 Hz bin
  relative to the adjacent bins.
- **No narrowband spectrum, SNR or beat-frequency measure of the participants' EEG had been computed
  or inspected before this registration.**
- Before registration, and without computing any spectrum, we (a) measured the carrier frequencies
  and purity of the audio files (section 2.3); (b) examined the EEG timestamps, not the EEG values
  (section 2.4); (c) read the archived snapshots of the presentation software (section 2.2); and
  (d) counted the clean 10 s EEG segments per session, phase and channel to establish the expected
  sample size (section 5.2, `results/data_quality.csv`).
- The analysis pipeline was developed and tested on synthetic EEG only, and the alpha adjustment was
  chosen by simulation of synthetic spectra (section 8).

---

## 3. Variables

### 3.1 Analysis windows

With B, P1 and P2 the submission times of the entry, post-task and final surveys:

| Phase key | Phase in `timeline_master.csv` | Window analysed |
|---|---|---|
| `baseline` | `eyes_open_resting_baseline` | phase start + 30 s to phase end − 30 s, ending no later than B + 450 s |
| `block1` | `task1_verbal_semantic_10hz` | phase start + 90 s to phase end − 60 s |
| `block2` | `task2_visuospatial_40hz` | phase start + 90 s to phase end − 60 s |

The trims keep the task windows away from the reconstructed boundaries; B + 450 s is the earliest
start of the block-1 items in the final software version. A residual boundary error can only add
time with the same beat or without audio (introduction, surveys) to a beat window, or time with the
other block's beat to a comparison window. Neither creates a contrast at a beat frequency, so
boundary errors reduce sensitivity and bias the tests towards the null, never towards a false
positive. (In the earlier software versions the block-1 items could start from B + 320 s, so a
baseline window may contain up to 130 s of block 1; this can only lower the baseline contrasts.)

**Anchored windows (secondary analysis 6.1.5).** Because the survey pages are timed and each survey
is submitted within its page, in every archived software version the block-1 items end before P1
and start at least 320 s after B (baseline and a timed introduction; 450 s in the final version),
and the block-2 items start after P1 and end before P2; each block's items last 600 s. The windows

- block 1: P1 − 600 s to B + 920 s,
- block 2: P2 − 600 s to P1 + 600 s

therefore lie inside the ten timed items whatever the participant-paced durations were. In two
sessions the entry-survey time B was corrected to an earlier session-start anchor; this only
shortens the block-1 window.

### 3.2 Pre-processing

Per session, phase and channel:

1. The samples in the analysis window are split into gap-free runs at any timestamp step longer
   than 25 ms (normal steps are below 20 ms), any backward or repeated timestamp, any missing value,
   and any hidden packet loss: the samples within one second of a point where the median of
   (timestamp − sample index / 256 Hz) over the next second differs from that over the previous
   second by more than 25 ms are dropped (ordinary wander changes it by less than 20 ms; a lost
   12-sample packet by about 47 ms).
2. Within each run the samples are placed on the headband's sample clock (sample index / 256 Hz),
   not on their receive timestamps, which are used only to select the window and detect gaps.
   Interpolating onto the wandering receive timestamps would phase-modulate a 40 Hz response and
   spread it over neighbouring bins (in the synthetic test, the SNR of a 40 Hz line fell from 3.45
   to 1.75 dB).
3. Runs are cut into 10 s segments (2560 samples) with 5 s overlap.
4. A segment is rejected if any sample exceeds ±500 µV or its standard deviation is below 0.10 µV
   (the thresholds of the shared NEUROSYNC EEG pipeline).
5. Each clean segment is linearly detrended and Hann-windowed; its periodogram is computed with a
   frequency resolution of 0.1 Hz.
6. The spectrum of the cell is the **median** across clean segments (robust to residual artefacts).

A cell (session × phase × channel) is valid if it has at least 20 clean segments (about 105 s of
data).

### 3.3 Outcome: SNR

For a frequency *f*:

SNR(*f*) = 10 · log₁₀ [ P(*f*) / mean P(*f′*) ] dB, over neighbour bins 0.3 ≤ |*f′* − *f*| ≤ 1.0 Hz
(16 bins),

where P(*f*) is the power in the bin at *f*. The neighbours start outside the main lobe of the Hann
window (±0.2 Hz), so a spectral line contributes to P(*f*) only, and they are close enough to
reduce the influence of broad spectral peaks such as alpha. The primary outcome for a session and
phase is the mean SNR over the temporal channels that are valid in both phases of the contrast (TP9
and TP10, or the one channel valid in both), so the two phases are compared on the same channels.

Alpha-band power of a cell: mean power from 8 to 12 Hz without 9.8–10.2 Hz (the main lobe of a
10 Hz line), in dB; used only for the alpha adjustment.

### 3.4 Frequencies

| Role | Frequencies (Hz) |
|---|---|
| Beat (primary) | 10.0, 40.0 |
| Control (no stimulus; same contrasts expected to show nothing) | 13.0, 37.0 |
| Carrier aliases (artefact check, section 6.4) | 86, 76 (block 1 carriers 170, 180 Hz), 122, 82 (block 2 carriers 134, 174 Hz), i.e. 256 − carrier |

---

## 4. Confirmatory analysis

For each hypothesis, the per-participant difference in primary-outcome SNR is computed:

- H1: d₄₀ = SNR₄₀(block 2) − SNR₄₀(block 1)
- H2: d₁₀ = SNR₁₀(block 1) − SNR₁₀(block 2)

Each is tested with a **one-sided paired t-test** (mean difference > 0). The two p-values are
**Holm-adjusted**. We report the mean difference in dB, its two-sided 95 % CI, Cohen's d_z and a
one-sided Wilcoxon signed-rank p as a robustness check.

**Alpha adjustment (H2).** Across participants, d₁₀ is regressed on the change in alpha-band power
between the blocks (block 1 − block 2, dB, mean over the same channels):
d₁₀ = β₀ + β₁ · Δalpha + e. The intercept β₀ is the 10 Hz contrast expected with no change in alpha
power; it is tested one-sided (β₀ > 0) at α = 0.05. The mean, SD and range of Δalpha are reported,
because β₀ is an extrapolation when Δalpha is far from zero in most participants.

The simulation in `code/simulate_alpha_confound.py` (38 participants, 200 samples per scenario,
individual alpha peaks centred near 10 Hz) motivates this rule. Without a 10 Hz response, a task
difference in alpha power made the paired test significant in up to 69 % of samples with the first
draft's neighbourhood (0.5–1.5 Hz) and up to 23 % with the neighbourhood of section 3.3; requiring a
positive intercept lowered this to 1–4 % in most scenarios and 9 % in the most extreme one (alpha
power 2.5 times higher in block 1, narrow alpha peaks clustered at 10 Hz). Shifts of the alpha peak
frequency by ±0.3 Hz gave at most 1 %. A 1 dB response was detected in 98–100 % of samples when alpha
power changed by up to 50 %, and in 78 % when it changed 2.5-fold. The local frequency-null check
(6.2.2) is a further safeguard against alpha changes of other shapes.

**Decision.** H1 is supported if its Holm-adjusted p < 0.05. H2 is supported if its Holm-adjusted
p < 0.05 **and** the alpha-adjusted intercept is positive (one-sided p < 0.05).

**Equivalence.** If the paired test of a hypothesis is not significant, two one-sided tests (TOST,
α = 0.05) are run on the paired difference (for H2, the unadjusted d₁₀) against equivalence bounds
of ±0.5 standard deviations of the difference (d_z = ±0.5). If both one-sided tests are
significant, we conclude that any response is smaller than the smallest effect of interest;
otherwise the result is inconclusive.

**Smallest effect of interest and sensitivity.** With no prior study measuring beat-frequency SNR
with this headband, the bound is set by sensitivity: with n = 38, a one-sided paired t-test at
α = 0.025 (the Holm worst case) has 80 % power for d_z = 0.47 and 90 % for d_z = 0.54; at α = 0.05,
80 % power for d_z = 0.41. TOST with bounds of d_z = ±0.5 has 83 % power when the true effect is
zero (simulation, 20 000 runs).

---

## 5. Inclusion and sample size

### 5.1 Rules

- Sessions with an EEG record (`has_eeg = 1`) are eligible.
- A session enters a contrast if at least one temporal channel is valid in both phases of the
  contrast.
- No session is excluded for any reason other than these data-quality rules, and no outlier
  exclusion is applied to SNR values. Sessions with events in the operator log are included in the
  primary analysis; their exclusion is a secondary analysis (6.1.6). The robustness of the result to
  extreme values is shown by the Wilcoxon test.

### 5.2 Expected sample

From the data-quality inventory (`results/data_quality.csv`, computed before registration without
spectra): 39 sessions have EEG, one of which has no EEG in any analysis window. The primary
contrasts are expected to include **38 participants** (in two of them one temporal channel is
valid in only one block, and the contrast uses the other channel). Expected secondary samples: both
temporal channels 36, baseline contrasts 34, without operator-logged events 33, anchored windows 31,
frontal channels 38.

---

## 6. Secondary, robustness and exploratory analyses

Reported in full regardless of outcome. Secondary tests are two-sided and Holm-adjusted within the
secondary family (14 tests); they do not change the conclusion on H1 and H2.

### 6.1 Secondary

For each hypothesis:

1. The beat block versus the no-audio baseline (SNR₄₀ block 2 vs baseline; SNR₁₀ block 1 vs
   baseline).
2. The primary contrast on the frontal channels (AF7, AF8).
3. The primary contrast with the SNR taken at the spectral peak within ±0.2 Hz of the target
   (tolerates a small clock mismatch between the audio and EEG devices).
4. The primary contrast restricted to sessions in which both temporal channels are valid in both
   phases.
5. The primary contrast in the anchored windows (section 3.1).
6. The primary contrast without the six sessions with an operator-logged audio or headphone
   disruption or platform crash or restart.

Control frequencies: SNR₃₇ (block 2 − block 1) and SNR₁₃ (block 1 − block 2), expected null.

### 6.2 Robustness

1. Linear mixed model per hypothesis: SNR ~ beat-on × channel (sum-coded, so the beat-on effect is
   the average over TP9 and TP10), participant random intercept, temporal channels, REML; the
   beat-on p-value is two-sided.
2. **Frequency-null check.** The primary contrast (beat block − other block; per session the SNR is
   averaged over the temporal channels valid in both blocks) is computed at every 0.1 Hz bin from 5
   to 45 Hz and averaged over participants. We report the fraction of bins whose mean contrast is at
   least as large as at the target, (a) among all bins more than 0.5 Hz from the target (global) and
   (b) among the bins 0.5–3.0 Hz from the target (local, sharing broad features near the target),
   with the 95th percentile of each null. The response is **frequency-specific** if both fractions
   are ≤ 0.05.

### 6.3 Exploratory

1. Lighting condition: d₄₀ and d₁₀ compared between red and blue sessions (Welch t-test).
2. Individual alpha peak: Spearman correlation between d₁₀ and the distance of each participant's
   alpha peak from 10 Hz. The peak is the maximum from 7 to 13 Hz of the baseline spectrum (temporal
   channels) after removing the 1/f trend (a straight line in log–log coordinates fitted on 2–40 Hz
   without 7–14 Hz); a maximum at the band edge counts as no peak.
3. The primary contrasts in the 13 sessions run after beat playback entered the archived software
   (descriptive).

### 6.4 Artefact rule

The beat itself is not present in either earphone's signal, but the headphone cups sit over or next
to the TP9/TP10 electrodes, and electrical coupling from the drivers, with any nonlinearity in the
electrodes or amplifier, could create a component at the difference frequency. As an indicator of
electrical pickup, the SNR at the carrier frequencies folded about the 256 Hz sampling rate
(section 3.4) is computed per channel in each block. **Pickup is flagged if, on any channel, the
mean SNR (over sessions) at a folded carrier frequency exceeds 3 dB in the block in which that
carrier plays and exceeds the mean in the other block by at least 3 dB**; a supported hypothesis for
that block is then reported as possibly artefactual, and this is stated in the abstract. (A line of
the recording system at the same frequency in both blocks is not flagged.) The check is
one-directional: a flag indicates pickup, but no flag cannot exclude pickup if the headband's input
filtering removes the carriers. The files also contain weak lines at the beat frequencies
(section 2.3), 50–58 dB below the carriers; linear pickup of these is bounded by the same check.

---

## 7. Interpretation

For each hypothesis, the first matching row gives the conclusion (`results/conclusions.csv` applies
the rule):

| Outcome | Conclusion |
|---|---|
| H supported, frequency-specific (6.2.2), no artefact flag | A frequency-specific EEG response to the beat was detected at that frequency |
| H supported, frequency-specific, artefact flag raised | A response at the beat frequency was detected, but electrical pickup cannot be excluded |
| H supported, not frequency-specific | The SNR was higher at the beat frequency but not specifically; not interpreted as a response to the beat |
| H2 paired test significant, alpha-adjusted intercept not positive | The SNR at 10 Hz was higher in the beat block but cannot be separated from the change in alpha power |
| Paired test not significant, 95 % CI entirely below zero | The SNR was lower in the beat block (opposite to the hypothesis) |
| Paired test not significant, TOST equivalent | No response at the beat frequency larger than d_z = 0.5 |
| Paired test not significant, TOST not equivalent | Inconclusive |

Effects at 10 Hz and 40 Hz are interpreted separately: the frequencies differ in task context,
position in the session and expected response size. No conclusion is drawn about effects of the
beats on cognition, performance or subjective state, which this design cannot separate from task
and order.

---

## 8. Code and verification before registration

- `code/beat_spectra.py`: windows, pre-processing, spectra and SNR (section 3).
- `code/beat_statistics.py`: all tests in sections 4 and 6 and the rule of section 7.
- `code/test_synthetic.py`: runs both scripts on 20 synthetic sessions that reproduce the
  acquisition (fixed 256 Hz sample clock, receive timestamps per 12-sample packet with wandering
  delay, lost packets including a hidden loss, artefact bursts, survey anchors) and an alpha rhythm
  centred near 10 Hz that is stronger in block 1. Three scenarios: a 0.35 µV, 40 Hz line in the
  block-2 items (about 1/30 of the background amplitude): H1 supported and frequency-specific, also
  in the anchored windows and the mixed model, H2 not supported, controls null, no artefact flag; a
  1 µV, 10 Hz line in the block-1 items: H2 supported after the alpha adjustment, H1 not supported;
  no line: neither hypothesis supported.
- `code/simulate_alpha_confound.py`: the simulation of section 4.

## 9. Registration record

| Item | Value |
|---|---|
| Registry | Zenodo (time-stamped, versioned deposit with a DOI) |
| Contents of the record | this document (PDF) and the study code as registered (`code/`, `run_analysis.py`, `README.md`, `results/data_quality.csv`, the repository's step runner `code/workflow.py` and `requirements.txt`), with the repository commit in `REGISTERED_COMMIT.txt` |
| Registration DOI and date | the DOI and publication date of the Zenodo record |

An earlier draft of this plan (repository commit 21a7b0e) was revised before registration, after
an audit of the EEG time base, the stimulus and software records and the 10 Hz hypothesis against
alpha; no outcome had been computed. The registered version is the one in the Zenodo record.

The outcome analysis (steps `spectra` and `statistics`) is run only after the record is published.

## 10. Deviations

Any departure from this plan will be listed in the paper and in the study README, with the reason,
and the pre-registered analysis will be reported alongside the modified one.

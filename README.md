<div align="center">

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/neurosync-logo-dark.svg">
  <img src="docs/images/neurosync-logo-light.svg" alt="NEUROSYNC: Neurophysiological Synchronization in Multisensory Environments" width="560">
</picture>

# NEUROSYNC project

*Neurophysiological Synchronization in Multisensory Environments*

[![Dataset DOI](https://img.shields.io/badge/dataset-10.5281%2Fzenodo.20733804-1682d4)](https://doi.org/10.5281/zenodo.20733804)
[![Protocol](https://img.shields.io/badge/protocol-protocols.io-4a90d9)](https://doi.org/10.17504/protocols.io.rm7vz4e52lx1/v1)
[![Website](https://img.shields.io/badge/website-neurosync.ptomar.com-2fd2ff)](https://neurosync.ptomar.com)
[![Pre-registration](https://img.shields.io/badge/pre--registration-10.5281%2Fzenodo.24889696-8b5cf6)](https://doi.org/10.5281/zenodo.24889696)
[![License: MIT](https://img.shields.io/badge/code-MIT-22c55e)](LICENSE)

[**Project page**](https://neurosync.ptomar.com) · [**Experiment platform**](https://neurosync.ptomar.com/#/platform) · [Studies](#publications) · [Reproduce](#reproducing-the-results) · [Cite](#how-to-cite)

</div>

NEUROSYNC is a controlled laboratory study of the neurophysiological and subjective responses of people at work to
chromatic ambient lighting and binaural-beat audio. Forty adults each completed one seated session in the NEXT.ROOM
test room at the University of Perugia, under red or blue ambient lighting assigned between participants. Every session
had the same stages: an entry survey and an acclimation period (in this order in the last nine sessions, acclimation
first in the earlier ones; see [docs/protocol/README.md](docs/protocol/README.md)), an eyes-open resting baseline, a
verbal-semantic task with 10 Hz binaural-beat background audio, a survey, a visuospatial task with 40 Hz binaural-beat
background audio, and a final survey. The study recorded four-channel EEG (Muse S), wrist physiology (Empatica EmbracePlus), video and the
questionnaires on one session timeline.

This repository holds the project's code, documentation and published results. **The data are never in it:** the
curated dataset is deposited on Zenodo (https://doi.org/10.5281/zenodo.20733804, restricted access, without video), and
the raw recordings, which contain identifiable material, stay with the authors (see [data/README.md](data/README.md)).

The website [neurosync.ptomar.com](https://neurosync.ptomar.com) has two parts: the **Project** page presents the study,
its outputs, publications and team, and the **Platform** runs sessions with the
[NEUROSYNC experiment platform](https://github.com/tomarp/neurosync-platform).

## How the repository is organized

```text
neurosync-project/
├── data/            participant data: not published (only data/README.md)
│   ├── raw/         original exports
│   ├── dataset/     curated 40-session dataset, the input to all code
│   └── processed/   outputs of the shared processing, one folder per data stream
├── code/            shared code, used by every study
│   ├── run_pipeline.py      one command: data/dataset → data/processed
│   ├── prepare_dataset/     how raw exports became data/dataset, and its verification
│   ├── process/             one script per data stream
│   └── integrate/           joins the streams into multimodal matrices
├── studies/         one folder per paper: its own code, results and figures
│   ├── pbc_bae/                       Building and Environment: physiology–behavior convergence
│   ├── methods_jbe/                   Journal of Building Engineering: protocol-to-data architecture
│   ├── subjective_experience_ore/     Open Research Europe: subjective task experience
│   ├── preliminary_findings_aia/      AIA conference: design and preliminary findings
│   └── beat_entrainment_psyp/         pre-registered: EEG response at the binaural-beat frequencies
├── docs/            protocol, survey instruments, data dictionary, pipeline, provenance
└── tests/           release checks (no private data, valid manifest)
```

Every study runs the same chain with one command:

```
data/dataset  ──(code/: shared processing)──►  data/processed  ──(studies/<paper>/code/)──►  studies/<paper>/results
```

Every study folder has the same layout:

- `README.md`: the question, inputs, how to run it, and which file supports which result.
- `run_analysis.py`: runs the whole chain for this study, from the dataset through the processing it needs to its
  results.
- `code/`: the analyses used only by this study.
- `results/`: tables, one folder per analysis.
- `figures/`: `generated/` from the code and `final/` as published.

## Outputs

| Output | Description | Link |
|---|---|---|
| Dataset | EEG, wrist physiology, questionnaires and timing of all 40 sessions (non-video cohort); access on request | https://doi.org/10.5281/zenodo.20733804 |
| Protocol | Step-by-step experimental procedure, with equipment and lighting measurements | https://doi.org/10.17504/protocols.io.rm7vz4e52lx1/v1 |
| Experiment platform | Browser software that ran the sessions; the NEUROSYNC session ships as a ready-to-run protocol | [neurosync.ptomar.com/#/platform](https://neurosync.ptomar.com/#/platform) · [source code](https://github.com/tomarp/neurosync-platform) · https://doi.org/10.5281/zenodo.19356073 (v1.0.0, used for data collection: https://doi.org/10.5281/zenodo.19356074) |
| Code and results | Processing and analysis code, aggregate results and figures of every study | this repository |

## Publications

| Article | Status | Code |
|---|---|---|
| Tomar, P. & Pisello, A. L. (2027). *Residualized physiology–behavior convergence for interpreting multimodal occupant-response inference in controlled indoor experiments.* Building and Environment, 310, 115734. https://doi.org/10.1016/j.buildenv.2026.115734 | Published | [`studies/pbc_bae/`](studies/pbc_bae/README.md) |
| Tomar, P. & Pisello, A. L. *NEUROSYNC: An auditable protocol-to-data architecture for multimodal occupant-response experiments under chromatic ambient lighting and auditory stimulation.* | Submitted, *Journal of Building Engineering* | [`studies/methods_jbe/`](studies/methods_jbe/README.md) |
| Tomar, P., Martins Gnecco, V. & Pisello, A. L. *NEUROSYNC: Subjective task experience and acoustic appraisal during auditory stimulation under chromatic ambient lighting.* Brief Report. | Ready for submission, *Open Research Europe* | [`studies/subjective_experience_ore/`](studies/subjective_experience_ore/README.md) |
| *NEUROSYNC: Multimodal auditory stimulation under chromatic ambient lighting: Experiment design and preliminary findings.* Conference contribution. | Presented, 52nd National Conference of the Italian Acoustical Association (AIA), 2026 | [`studies/preliminary_findings_aia/`](studies/preliminary_findings_aia/README.md) |
| Tomar, P. & Pisello, A. L. *EEG response at the binaural-beat frequencies during cognitive work.* | Pre-registered (https://doi.org/10.5281/zenodo.24889696); registered and post-hoc analyses run; manuscript in preparation | [`studies/beat_entrainment_psyp/`](studies/beat_entrainment_psyp/README.md) |

The beat-entrainment analysis plan and code were deposited on Zenodo before any narrowband EEG measure was computed,
at commit [`3836323`](https://github.com/tomarp/neurosync-project/commit/38363236d9ef5c0167f40322d95c076a29ca12c3).
The registered analysis was run unchanged; any later change to its code is reported as a deviation. The registered
results are in [`studies/beat_entrainment_psyp/results/`](studies/beat_entrainment_psyp/results/); analyses added after
registration are kept apart in `code/posthoc_*.py` and `results/posthoc/`.

## Reproducing the results

The analyses run on the curated dataset (`data/dataset/`, from the Zenodo record).

```bash
python -m pip install -r requirements.txt   # or requirements-verified.txt for the exact versions used

# one study, from the dataset to its results
python studies/subjective_experience_ore/run_analysis.py --list   # show the chain
python studies/subjective_experience_ore/run_analysis.py          # dataset → processing → results

# the same for any study
python studies/pbc_bae/run_analysis.py
python studies/methods_jbe/run_analysis.py
python studies/preliminary_findings_aia/run_analysis.py
python studies/beat_entrainment_psyp/run_analysis.py
```

- Each study runs only the shared processing steps it needs. The survey studies need the survey processing; the PBC
  paper needs every stream; the beat-entrainment study reads the curated EEG directly.
- Add `--from-processed` to reuse existing `data/processed/`, or `--step <name>` to run a single analysis.
- `python code/run_pipeline.py` runs the shared processing on its own.
- Video processing also needs Tesseract and the MediaPipe model (see [code/README.md](code/README.md)).
- To add a new analysis, create `studies/<new_study>/` with the same layout (see [studies/README.md](studies/README.md)).

## How to cite

Cite the dataset and the protocol for the study, and the relevant article when reusing its results:

> Tomar, P., & Pisello, A. L. (2026). *NEUROSYNC Multimodal Study Dataset: Controlled Human-Building Interaction under
> Chromatic Lighting (Non-Video Cohort)* [Data set]. Zenodo. https://doi.org/10.5281/zenodo.20733804

> Tomar, P., & Pisello, A. L. (2026). *NEUROSYNC protocol: Multimodal auditory stimulation under chromatic ambient
> lighting.* protocols.io. https://doi.org/10.17504/protocols.io.rm7vz4e52lx1/v1

Machine-readable citation metadata for this repository: [`CITATION.cff`](CITATION.cff). The experiment platform has
its own citation (https://doi.org/10.5281/zenodo.19356073).

## Team

| | Role | |
|---|---|---|
| Puneet Tomar | Study design, data collection, analysis and software | [ORCID](https://orcid.org/0000-0002-5168-5471) |
| Anna Laura Pisello | Supervision, project administration and funding acquisition | [ORCID](https://orcid.org/0000-0002-4527-6444) |

Environmental Applied Physics Lab at CIRIAF, Department of Engineering, University of Perugia, Italy. The University of
Perugia Ethical Board approved the protocol (Protocol 11/2024), and all participants gave written informed consent.

Questions and issues: please open a [GitHub issue](https://github.com/tomarp/neurosync-project/issues).

## Privacy, integrity and licences

- **Privacy.** The repository never contains participant-level data. `tests/validate_public_release.py` checks every
  published file on each pull request, and `MANIFEST.sha256` lists every published file with its checksum.
- **Licences.** Code is under the [MIT License](LICENSE). Results and figures are under [CC BY 4.0](LICENSE-OUTPUTS.md).
  The dataset has its own terms on Zenodo.

## Funding

This work was funded by the European Union's Horizon Europe research and innovation programme under the Marie
Skłodowska-Curie Doctoral Network MuSIC (grant agreement No. 101073357).

## Working copy (not published)

In the author's working copy, the folders `data/`, `studies/*/data/`, `studies/*/manuscript/`, `platform/` (the
separate platform repository), `admin/` and `archive/` sit alongside the published folders. `.gitignore` keeps them out
of the repository.

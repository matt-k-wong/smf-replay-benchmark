# SMF Replay Benchmark

[![CI](https://github.com/matt-k-wong/smf-replay-benchmark/actions/workflows/ci.yml/badge.svg)](https://github.com/matt-k-wong/smf-replay-benchmark/actions/workflows/ci.yml)

A signal-processing and physics workbench for **simultaneous multi-frequency (SMF) metal detection**.

I built this out of curiosity about how modern multi-frequency metal detectors actually work under the hood—specifically the physics of quasi-static induction, mineralized soil cancellation, and how hard it is to separate a weak nonferrous coin sitting next to iron without digging endless false signals. Rather than treating it as black-box lore, this repo puts the EM theory, a zero-dependency synthetic replay harness, measured coin/key polarizability spectra, and evaluations on a public five-frequency buried-object archive in one reproducible place.

## Visual Overview

![Measured Magnetic Polarizability Spectra](docs/figures/measured-spectra.svg)

![Synthetic 5-Tone Replay Trace](docs/figures/replay-trace.svg)

*(Both figures are generated directly from repo data and replay runs via [`docs/generate_figures.py`](docs/generate_figures.py).)*

## Quick Start

The synthetic benchmark, ablations, and unit tests require only **Python 3** (no external packages, network access, or compiler):

```sh
# Run unit tests (determinism, quartet additivity, causality, scoring rules, CSV integrity)
python3 -B -m unittest discover -s tests -v

# Run the core five-tone replay benchmark
cd replay
python3 -B benchmark.py
```

Other `python3 -B *.py` experiments in [`replay/`](replay/) run from that same directory.

The measured buried-object scripts (`mis2019.py`, `mis_adaptive.py`, `mis_material.py`, `mis_mixture.py`) require `numpy`, `h5py`, and the [IEEE DataPort MIS2019 archive](https://ieee-dataport.org/open-access/magnetic-induction-spectroscopy-data-buried-objects) (not included; pass the zip path on the command line):

```sh
python3 -B mis2019.py /path/to/MIS2019.zip
```

## What's Inside

- **[`docs/theory.md`](docs/theory.md)** — Background theory on quasi-static magnetic induction, $1/r^6$ dipole falloff, RL poles and magnetic polarizability tensors, mineralized soil susceptibility, linear ground cancellation, and VLF vs. PI tradeoffs.
- **[`replay/`](replay/)** — Deterministic replay harness, detector baselines, and controlled ablations:
  - **Core stress & control harness** ([`replay/README.md`](replay/README.md), [`benchmark.py`](replay/benchmark.py)): Five-tone quartet replay (soil-only, iron-only, target-only, mixed) comparing a fixed-reference detector and a conservative ground tracker at a 10% false-dig budget.
  - **Equal-power 1-tone vs. 5-tone** ([`tone-budget.md`](replay/tone-budget.md)): Separates transmit-power splitting from the value of multi-frequency observations across target amplitudes.
  - **Synthetic diagnostics & ablations**: Alternate scene generator and iron flanks ([`iron-flanks.md`](replay/iron-flanks.md)), coil-height side information ([`height-replay.md`](replay/height-replay.md)), return-sweep confirmation ([`direction-replay.md`](replay/direction-replay.md)), learned ground/lift rejection ([`lift-rejection.md`](replay/lift-rejection.md)), identifiability ([`identifiability.md`](replay/identifiability.md)), and ground-suppression tradeoffs ([`no-hardware.md`](replay/no-hardware.md)).
  - **Measured spectra & buried-object sweeps**: Measured coin/key spectral replay ([`measured-spectra.md`](replay/measured-spectra.md)) and four evaluations on the 1,669-sweep Manchester five-frequency archive ([`mis2019.md`](replay/mis2019.md), [`mis-adaptive.md`](replay/mis-adaptive.md), [`mis-material.md`](replay/mis-material.md), [`mis-mixture.md`](replay/mis-mixture.md)).
- **[`data/`](data/)** — [`object-spectra.csv`](data/object-spectra.csv), a numeric transcription of measured complex magnetic polarizability tensor eigenvalues across 28 frequencies for 12 coins and 4 keys, with full attribution in [`data/README.md`](data/README.md).
- **[`tests/`](tests/)** — Zero-dependency `unittest` suite verifying determinism, quartet additivity, causal prefix invariance, scoring rules, positive-control reproducibility, and dataset SHA-256 integrity.

## Key Findings

- **Measured buried-object sweeps (MIS2019):** On the 1,669-sweep Manchester five-frequency archive, a causal quadrature ground-rejection score recovers **335/335** coin and ring-pull sweeps—including **112/112** at 10 cm depth, compared to 46/112 on raw residuals—under a 10% empty/rock/wood calibration cap ([`mis2019.md`](replay/mis2019.md)). Scaling quadrature magnitude by in-phase motion cuts cross-soil Rocky false calls from 131/198 to 31/198 while retaining 334/335 detections ([`mis-adaptive.md`](replay/mis-adaptive.md)).
- **Multi-frequency vs. single-frequency (`tone_budget.py`):** Under an equal modeled transmit-power budget, using all five tones outperforms a single tone once targets clear the noise/nuisance floor (rising to **16/128** isolated and **14/128** mixed localized hits at 6× target scale vs. **9/128** and **8/128** for one tone, at identical iron false counts; [`tone-budget.md`](replay/tone-budget.md)).
- **Hard iron-masking stress floor (`benchmark.py`):** In the mineralized/saline weak-target-beside-iron stress suite (where soil variation exceeds target signal by ~15× before DSP), both the fixed-reference baseline and conservative ground tracker stay inside the 10% false-dig budget (`6/96` negative false passes) while hitting the detection floor (`0/48` localized hits; `10/24` localized / `24/24` peak-only hits on the cleaner positive control). This establishes a strict baseline for evaluating stronger ground-cancellation and iron-separation methods.

## Scoring Protocol

Calibration and test each use 48 disjoint stress layouts (24 each for the positive control). Thresholds are frozen on calibration sweeps so that at most 10% of negative (soil-only and iron-only) passes trigger a dig event. A localized hit must land within 5.5 cm of the target, closer to the target than to iron when present, with onset within 120 ms of coil crossing. Full scoring rules and verification checks are documented in [`replay/README.md`](replay/README.md).

## Attribution & Licensing

- **Code and writeups:** MIT License ([`LICENSE`](LICENSE)).
- **Measured coin & key spectra (`data/object-spectra.csv`):** CC BY 4.0, transcribed from the published Zenodo dataset by Elgy et al. (2023); see [`data/README.md`](data/README.md).
- **External reference:** The recorded log [`replay/results.txt`](replay/results.txt) includes an optional third baseline row run locally against upstream [MDX-1](https://github.com/pingpongshow/MDX-1) (`48c972b`, CC BY-NC). That source is not included in this repository; running `benchmark.py` reproduces the `fixed` and `tracker` arms directly.

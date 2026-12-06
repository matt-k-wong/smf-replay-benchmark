# SMF Replay Benchmark

A signal-processing and physics workbench for **simultaneous multi-frequency (SMF) metal detection**.

This repository combines a quasi-static electromagnetism reference, a zero-dependency Python 3 replay harness for synthetic five-tone detector sweeps, measured coin/key polarizability spectra, and evaluation scripts for the public Manchester five-frequency buried-object archive (MIS2019). Every experiment scores detection and localization under an explicit, frozen false-dig budget.

## Quick Start

The synthetic benchmark and ablation scripts require only **Python 3** (no external packages, network access, or compiler):

```sh
cd replay
python3 -B benchmark.py
```

Other `python3 -B *.py` experiments in [`replay/`](replay/) run from the same directory.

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

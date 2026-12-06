# Ground-adaptive scoring on measured buried-object sweeps

```sh
python3 -B mis_adaptive.py /path/to/MIS2019.zip
```

The script reads measured phasors directly from the archive with NumPy and h5py. It uses 335 coin and ring-pull sweeps, 646 empty or rock/wood sweeps, and 108 sweeps over a ball bearing. They are repeated scans of a small set of physical objects. The task is presence in the whole scan. The archive does not provide coin-plus-bearing sweeps or explicit target coordinates for a localization test. [Dataset](https://ieee-dataport.org/open-access/magnetic-induction-spectroscopy-data-buried-objects) · [Prior measured analysis](mis2019.md)

## Ground and rock/wood rejection

All variants use the same causal residual and score the same samples, starting at sample 430. The current 20-sample mean is compared with the previous 300-sample mean and rotated into the recent phase reference. Six variants then score the whole-pass maximum using quadrature magnitude, time persistence, signed cross-tone coherence, preceding-sweep context, or in-phase motion. Calibration keeps one entire soil out and freezes thresholds with separate 10% false-pass caps for empty and rock/wood. The realized test rates can differ from those caps.

| Score | Objects detected | Empty or clutter false calls | Rocky false calls |
| --- | ---: | ---: | ---: |
| Fixed quadrature | 335/335 | 142/646 | 131/198 |
| Persistent quadrature | 335/335 | 144/646 | 134/198 |
| Negative coherence | 331/335 | 93/646 | 76/198 |
| Local adaptation | 221/335 | 65/646 | 42/198 |
| Quadrature scaled by in-phase motion | 334/335 | 85/646 | 31/198 |
| Adaptive negative coherence | 257/335 | 63/646 | 24/198 |

The strongest detection and false-call trade-off came from dividing the short-window quadrature magnitude by the root-sum-square of in-phase motion and a training-only floor. That score cut Rocky false calls by 100, while UnCoop false calls rose from 9/224 to 53/224. The cross-soil aggregate false-call rate was 13.2%, above the 10% calibration target. Keep it as a candidate ground score. Results for the other variants explain how much weak-object recovery can be lost by more aggressive normalization.

## Isolated bearing rejection

The two best ground scores both called almost every bearing sweep at their ground-calibrated thresholds. Recalibrating the fixed score to include a separate 10% bearing cap found 74/335 hobby-object sweeps and let through 9/108 bearing sweeps. The in-phase-scaled score found 185/335 and let through 18/108, so it exceeded the bearing budget on holdout. This uses one isolated bearing as a metal nuisance probe. It does not measure rejection of irregular iron or performance with a target beside it.

A separate veto fit the direction of bearing spectra on half the bearing scans in training soils, then calibrated on their other half. No coin or ring-pull examples were used for the veto. With complex spectral shape it passed only 2/108 bearing sweeps and detected only 21/335 objects. The angular veto alone is unsuitable for this dataset.

The next design worth testing is a separate material score trained with both coin and iron evidence, after fixing the ground score. Hold out entire physical target and iron types as well as soils. This archive offers a measured single-bearing challenge alongside multiple hobby targets, with limited coverage of iron variation. Continue to use the synthetic trials for mixed-object causality checks, clearly separated from measured claims.

[Complete results by soil and depth](mis-adaptive-results.txt)

The [separate material classifier](mis-material.md) tested learned shape scores under the same ground stage, holding out both soils and hobby target types.

# SMF sweep model and assumptions

## Reproduce the comparison

```sh
python3 -B sweep_compare.py
```

The [sequence detector](sweep_model.py) compares an iron-only explanation with an iron-plus-target explanation of 19 five-tone complex frames spanning 180 ms. Constant and linear trends per tone are nuisance terms. The fit considers several signed iron shapes and gives the target a positive amplitude. The target hypothesis is centered 40 ms before the latest sample. Scoring uses the current timestamp and coil location at emission, with no credit for backdating alerts. The detector also considers a target-only hypothesis. The original single-frame detector provides the baseline.

We compare both models on independent layouts from the original generator, then carry both thresholds unchanged to an alternate generator. A separate calibration and test within the alternate generator quantify how much of the transfer problem can be reduced by re-estimating the threshold. We use the same 10% pooled negative-pass calibration budget throughout and report the actual held-out iron and soil rates. A paired check flags mixed hits that also occur in the paired iron-only pass.

## Result

Every apparent mixed hit from the sequence model also triggered in the paired iron-only pass under the same localization and timing rule. On the original generator there were 3/48 apparent mixed hits. The transferred threshold gave 1/48 on the alternate generator. Calibrating independently on the alternate family gave 8/48 apparent mixed hits but also 19/48 iron-only false passes. The per-frame model had 1/48 mixed hits that survived the paired check in that last comparison, along with 17/48 iron-only false passes. Neither policy cleared the iron-masking benchmark. Keep the sequence detector as an experimental comparator and focus the next change on identifying the iron flank that creates the false conductive event. [Full output](sweep-results.txt)

The [two-lobe follow-up](iron-flanks.md) tested independent iron-lobe spectra on fresh test seeds and measured the effect on isolated-target hits.

## What the alternate generator represents

The [alternate generator](alternate_scenes.py) deliberately uses different equations from the Gaussian-envelope [original generator](scenes.py). Its object response contracts two directional spectral components with approximate transmit and receive dipole fields at different lateral locations. Depth, orientation and lift can change both the shape and sign of the signal across a sweep. Iron has two contributing locations to represent a finite object. Ground and electronics terms include spatially varying susceptibility, local salt changes, correlated noise, phase drift and a narrowband interference burst. The dipole and spectral approximations are motivated by published work on magnetic polarizability. They are not a numerical field solution for a specific detector coil. [Ledger and Lionheart, shape and material properties](https://academic.oup.com/imamat/article/80/6/1776/2357172) · [Spectral properties of the magnetic polarizability tensor](https://doi.org/10.1002/mma.5830)

The frequencies and I/Q convention are fixed for both generators. Both use linear superposition in mixed-object scenes. Their spatial, spectral and noise parameters have not been fitted to measurements. There is no modeled analog overload or RX/TX timing error in the sequence comparison. Soil dispersion and the limited scope of any fixed soil basis have precedent in instrument research. [Minelab magnetic soil cancellation patent](https://patents.google.com/patent/US8106770B2/en)

## How actual data can change the model

| Assumption to revisit | Measurement that tests it | Change if the comparison fails |
| --- | --- | --- |
| Dipole field proxy and fixed TX/RX spacing reproduce sign reversals and footprint | Isolated targets at several positions, heights and angles | Substitute a measured coil response map or a field solution for the actual geometry. |
| Two directional relaxation components cover common targets and iron | Per-tone complex isolated sweeps from several physical objects | Replace artificial spectra with estimated orientation-dependent responses and hold out entire physical objects. |
| Adding isolated responses reproduces the mixed response | Matched soil, iron, target and mixed passes at several spacings | Analyze the complex residual `mixed - iron - target + soil`. Include interaction only where residuals are repeatable above sweep variation. |
| Synthetic soil and electronics reproduce false calls | Ground-only and empty-air sweeps with height, phase, current and invalid-frame flags | Estimate spatial drift, noise covariance and interference by condition. Model clipping and missing frames from observed behavior. |
| A threshold learned in one environment transfers | Replay on another site or capture session with no threshold adjustment | Report the drift first. Test site calibration separately on held-out runs. |

Store original captures with instrument, coil, waveform, phasor calibration, target layout and timestamp metadata. Partition by physical layout, object and site before fitting. Compare model residuals against repeat-sweep variation, and record the parameter or equation changed, the data used, and held-out results. Keep the synthetic families in the regression suite because they provide controlled cases that field data may rarely contain. [Capture format and analyzer](capture.md)

## Verification

Verified causal prefix invariance, removal of constant and linear terms, a known template test with iron alone and with an added target, and matched paths and additive components in the alternate scenes. The same scoring code is used for both generators.

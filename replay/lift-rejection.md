# Learned ground and lift rejection

This experiment tests whether nuisance directions learned from ground-only sweeps improve blind recovery of weak nonferrous targets beside iron. All data is simulated.

```sh
python3 -B lift_rejection.py
```

## Method

The detector scans the whole sweep over three temporal widths on a causal 19-frame input window. A kernel removes a local constant and linear term from each complex tone. Conductive and ferrous templates compete on the resulting spectrum. The detector consumes only time and complex measurements. Position and layout truth are used in scoring and the separate retention diagnostic.

The training stage uses 128 soil-only sweeps from 64 layouts across ordinary and strong lift variation. It scales each tone using stationary noise and learns the two highest-energy real directions across complex tones, weighting each sweep equally. The experiment compares zero, 75%, and full removal along those directions, transforming both the observations and the material templates. The learned directions and tone weights stay fixed for all tests.

Thresholds come from the whole-pass negative maxima under separate 10% soil-only and iron-only caps. Calibration and test use disjoint layout seeds. The ordinary threshold transfers unchanged to a strong-lift version of the holdout and to a second simulator. Separate calibration layouts in those two conditions test the effect of moving the threshold without relearning the nuisance model. Both simulators randomize target location in this experiment. The second has different coil, object, and ground equations.

The paired iron-only check uses the same localization and timing as the positive scorer. A hit is excluded if the corresponding iron-only sweep also generates a dig call at the target location. Retention uses the known noise-free target increment at the crossing and the middle-width kernel. It measures what the projection keeps of the modeled target before classification.

## What happened

Each cell shows localized mixed hits that passed the paired iron check, followed by iron-only false passes. A hit and a false pass have the same denominator within each cell. Strong-lift and transfer rows use independently calibrated thresholds with the training basis frozen.

| Holdout | No subtraction | 75% subtraction | Full subtraction |
| --- | ---: | ---: | ---: |
| Ordinary, 64 layouts | 0 hits / 5 false | 2 hits / 15 false | 1 hit / 3 false |
| Strong lift, 64 layouts | 0 hits / 5 false | 2 hits / 10 false | 1 hit / 4 false |
| Second generator, 48 layouts | 0 hits / 4 false | 0 hits / 4 false | 0 hits / 2 false |

Partial subtraction removed a median 56.4% of the simulated target amplitude on the ordinary holdout. Full subtraction removed 63.2%. The latter produced one call that passed the paired check per source condition while keeping iron false counts within the budget. One call among 64 layouts is too little evidence of improved recovery, and the effect did not transfer. Carrying the source threshold across generators was particularly brittle for the partial model, producing 18/48 soil-only and 20/48 iron-only false passes. [Complete output](lift-results.txt)

The fixed two-direction projection does not earn promotion. A diagnostic that conditions nuisance on independently modeled coil height and tilt would test whether there is a more selective way to remove lift. Start from known simulated motion, then add motion-measurement error to test how far the result survives with a usable motion proxy. Keep target retention and whole-pass negative counts at the same operating point. No physical sensor is required to run that sensitivity study.

The [height and exact-ground control](height-replay.md) tested this direction on both simulators.

## Verification

Checked a known covariance and the resulting basis, partial and full projection, orthogonality, exclusion of non-soil inputs from training, and causal prefix invariance. Re-ran the original replay and compared its output with the saved results.

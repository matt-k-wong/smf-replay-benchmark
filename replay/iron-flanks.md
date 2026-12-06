# Two-lobe iron model

The earlier sweep detector often interpreted a lobe of the iron response as a conductive target. This experiment tests whether the iron-only hypothesis improves when it can fit two nearby lobes with independent signed amplitudes and different five-tone spectra.

## Method

The new hypothesis adds a second iron atom to the same causal 19-frame window. The two lobes can have distinct spectra and opposite or matching signs. The target score is the improvement of the best positive-target fit over the best no-target fit, including the new hypotheses. The original single-atom fits remain available in both cases. The baseline and challenger use the same samples, event timing and scoring.

Calibrate on negative passes under a 10% pooled false-pass budget. Freeze thresholds and test on a fresh layout seed from each generator. Also test per-generator calibration and the separately calibrated clean control. Count a mixed hit only if the same position and timing rules do not also register a hit in the corresponding iron-only pass. A mixed hit passing this check is a stricter simulation outcome. It can still arise from a threshold crossing or localization shift and does not establish independent target recovery.

```sh
python3 -B flank_compare.py
```

## Results

| Test | Single atom, mixed hits passing paired check | Two lobes, mixed hits passing paired check | Iron-only false passes, single → two |
| --- | ---: | ---: | ---: |
| Original generator | 0/48 | 0/48 | 5/48 → 5/48 |
| Alternate generator, transferred threshold | 0/48 | 0/48 | 1/48 → 2/48 |
| Alternate generator, local calibration | 0/48 | 1/48 | 16/48 → 17/48 |
| Clean control | 18/24 | 20/24 | 3/24 → 2/24 |

On the alternate generator with local calibration, the two-lobe model increased nominal mixed hits from three to six. Five of the six also had a localized call in the paired iron-only sweep. In the easy control, isolated-target hits fell from 23/24 to 19/24. This version does not clear the stress benchmark. Keep it for comparison, since expanding the explanation of iron also gives the detector more ways to fit away a valid target.

The most useful next test is identifiability across the full sweep. Use the paired change from adding a target to check how much of its footprint can be explained by the iron model before calibrating a detector. Separate cases with overlapping signatures from cases with a distinct residual that the current detector missed. Repeat with different iron and nuisance families. This diagnostic does not require firmware or a prototype. [Model assumptions and measured-data checks](model-assumptions.md)

The fit was verified on a known two-lobe iron waveform, with and without an added target, and checked for causal output. [Full benchmark output](flank-results.txt)

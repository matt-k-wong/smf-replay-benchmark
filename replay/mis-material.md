# Separate material scoring on measured sweeps

```sh
python3 -B mis_material.py /path/to/MIS2019.zip
```

This experiment keeps the [measured ground-motion detector](mis-adaptive.md) and adds a separate material score. The ground detector chooses the strongest point in the scan without a target-coordinate hint. The material decision sees the shape of the response there, and one variant also sees the strength. The benchmark remains a scan-level test.

The ridge classifiers use both measured hobby-target and bearing examples. Inputs are normalized quadrature shape, normalized complex shape, complex shape with a preceding temporal difference, or quadrature shape with the bounded log of the ground score. Regularization is fixed, and the two classes carry equal weight. The reference uses the ground score alone, calibrated on the same bearing split. All scores share the same ground threshold and test opportunities.

In each fold a full soil is unavailable for fitting or calibration. Split the bearing passes from the other two soils within each soil/depth group into fitting and threshold passes. The combined threshold allows at most 10% bearing false calls on calibration. The second test also removes one entire hobby target type from classifier fitting. The bearing is one specimen; different sweeps and test soils do not create independent iron types.

## Results

| Score | Hobby targets called, 335 scans | Bearing calls, 108 scans | Hobby targets at equal test bearing count |
| --- | ---: | ---: | ---: |
| Strength alone | 169 | 12 | 166 |
| Quadrature shape | 52 | 9 | 70 |
| Complex shape | 12 | 16 | 23 |
| Complex shape and history | 39 | 11 | 40 |
| Quadrature shape and strength | 124 | 7 | 159 |

The rightmost column is a descriptive comparison that adjusts each score's threshold using the held-out bearing labels to obtain three false bearing calls per soil, nine overall. These adjusted thresholds are unavailable on an unknown soil and are not deployment results. Strength alone had no ground/clutter calls with either threshold. At the same realized bearing count, it had 20/112 deep hobby-target calls versus 15/112 for the best learned shape score.

The learned score did not earn promotion on these measurements. The best learned variant used signal strength as well as shape, retaining 124/335 hobby scans and 6/112 at 10 cm at its frozen threshold. When the target type was also held out, it detected 39/111 ten-cent, 38/114 one-euro, and 49/110 ring-pull sweeps in the three separate tests. The few target types and single bearing limit conclusions about general material classification. [Full output by held-out soil and type](mis-material-results.txt)

Another fit on the same peak feature is a low-priority next experiment. The next useful offline challenge is to build mixtures from independent, spatially registered measured traces and measure how performance changes as spacing varies. Use ground-only passes to estimate uncertainty in the extracted object increment, and keep the linear-addition assumption explicit. A simulated mix of measured traces is not a physical mixed-object sweep.

Verified the ridge fit on a known linear fixture and the full run with numerical warnings treated as errors.

The [measured-trace mixture follow-up](mis-mixture.md) ran the spacing experiment with a matched empty-difference control.

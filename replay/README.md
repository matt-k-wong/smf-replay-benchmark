# Firmware-independent SMF replay

The experiment asks whether a detector can localize a weak nonferrous target beside iron at a fixed false-dig budget. It also tests whether a conservative ground tracker improves over a fixed reference when the rest of the original candidate is identical. All data here is synthetic.

## Run

From this directory, with Python 3 and no extra packages:

```sh
python3 -B benchmark.py
```

See [recorded output](results.txt), the [scene generator](scenes.py), [scorer](benchmark.py), and [original candidate](candidate.py).

The recorded log has three arms. `stock` is upstream [MDX-1](https://github.com/pingpongshow/MDX-1) at `48c972b`, which is CC BY-NC and is not included in this repository. A fresh run scores `fixed` and `tracker` only. Those two columns are what this tree reproduces.

## Executed plan

1. Generate four passes per layout with shared motion, ground, phase drift and sample noise. The four passes contain soil only, iron only, target only, and iron plus target. Stress layouts vary speed, direction, lift, target response and iron placement. The target has two relaxation components and iron has spatially distinct spectra. A held-out rough-ground stratum adds a dispersive hot-rock response absent from calibration.
2. Replay the same frames through the MDX-1 baseline, a fixed-reference detector and the same fixed-reference detector with conservative tracking enabled. The latter two share one motion-filter band and competing conductive and iron fits. The tracker updates only after quiet intervals and rate-limits changes along two ground directions.
3. Freeze each algorithm’s threshold from its negative calibration sweeps. Evaluate disjoint held-out layouts using the same localization, onset and event-merging rules. Use a separately calibrated clean, stronger-target control to exercise the detection path.

The MDX-1 baseline in the recorded log uses that project's VLF period function. The adapter injected calibrated complex transfer impedances, used the stock recovery setting and built-in automatic sensitivity, disabled boot noise cancellation, and supplied no IMU or ADC clipping data. It preserved the stock period cadence with a causal hold between 100 Hz input frames and scored only the replay frames. Stock’s internal eligibility gate remained active, so calibrating the external threshold can tighten it. MDX-1 is a CC BY-NC research reference: [source](https://github.com/pingpongshow/MDX-1) · [license](https://github.com/pingpongshow/MDX-1/blob/master/LICENSE).

## Scoring

Calibration and test each have 48 stress layouts. The pooled budget is at most 10% of soil-only and iron-only passes with any accepted dig event under the calibration threshold. Ties are excluded using a strict threshold. A dig event merges accepted frames separated by at most 35 ms. A hit requires an event peak within 5.5 cm of the target, closer to the target than the iron if present, and an onset within 120 ms of the target crossing. Each pass can earn one hit. Other events count as extras. Peak-only scoring shows the effect of the onset constraint and uses the same threshold. Event peaks are retrospective and the reported onset is relative to coil crossing.

The controls have 24 calibration and 24 test layouts with lower ground variation, weaker iron and stronger targets. Each control uses its own calibration. The test realized false-pass rate can differ across algorithms. Paired intervals in the output are conditional on the synthetic layouts and frozen thresholds, with no interval reported when every observed difference is identical.

## Results and decision

| Detector | Stress target-only hits | Stress mixed hits | Stress false passes | Control mixed hits | Control false passes |
| --- | ---: | ---: | ---: | ---: | ---: |
| MDX-1 replay | 0/48 | 0/48 | 4/96 | 2/24 | 0/48 |
| Fixed reference | 0/48 | 0/48 | 6/96 | 10/24 | 3/48 |
| Conservative tracker | 0/48 | 0/48 | 6/96 | 10/24 | 3/48 |

The stress result is a detection floor. Removing the onset constraint recovers one mixed hit for each candidate and leaves the MDX-1 result at zero. In the stress suites, target signals at crossing had median norms of roughly 0.10–0.15 mΩ across strata. In mineralized, saline and held-out rough strata, median soil-only change from the start was 1.50–2.27 mΩ. These ratios describe the inputs before DSP. They do not identify how much post-filter loss came from soil, spectral mismatch, iron, or the pooled threshold. The conservative tracker produced no change in held-out pass counts, and the benchmark does not exercise its response to independently varying measured soil.

The controls confirm end-to-end detections. Dropping the onset constraint raises both original candidates to 24/24 control mixed peaks, so the ±120 ms rule substantially affects the result in easy scenes. The higher control hit count comes with more false and extra events. It is weak evidence for the original detector and provides no estimate of relative flagship performance.

Keep the single-band design for the next comparison. Establish a benchmark above the floor with measured ground and target signals before adding recovery bands or more classifier features. Use quiet calibration or a reversible ground model and measure how much of a real target each subtraction removes.

## Continuing without hardware

The [hardware-independent follow-up](no-hardware.md) varies soil and target amplitude separately and compares two strengths of ground suppression. It records where the detector still fails and the next software experiment.

The [equal-power one-tone versus five-tone comparison](tone-budget.md) tests the value of the additional channels under separate soil and iron calibration caps.

The [identifiability diagnostic](identifiability.md) compares a position-conditioned target waveform against independent sweep variation and reruns the blind baseline on the same layout seeds.

The [return-sweep benchmark](direction-replay.md) compares one pass, same-direction confirmation, and opposing confirmation under full and exact-subtracted ground.

The [measured buried-object sweeps](mis2019.md) compare empty repeats with single buried objects in the Manchester five-channel archive.

## Optional measured replay

The [bench procedure and capture format](capture.md) cover the first experiment. The [measured-data analyzer](measure.py) checks whether adding the target produces a repeatable signal change at matched coil positions.

Record synchronized complex RX and TX per tone from a calibrated prototype, with monotonic timestamps, coil path and height, a run identifier, and flags for clipping or missing frames. Label each physical layout and retain soil-only, iron-only, target-only and mixed passes with the same nominal path in both directions. Repeat passes with ordinary hand motion and keep all repetitions of each layout in the same split. Preserve the untouched phasors and ground-grab reference.

Compare the mixed-to-iron separation to variation between repeat iron-only passes near the target location, conditioned on coil position. Use that comparison to choose between improving measurements and changing software. Then replay competing algorithms on identical captures at a common false-dig budget. A blinded comparison against a flagship on the same physical layouts is a separate whole-detector test.

## Verification

Checked deterministic output on a second run, quartet additivity and matched trajectories, causal prefixes and reset behavior for all three detectors, event merging and localization, exclusion of iron-position peaks, onset rejection and threshold ties.

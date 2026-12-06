# Capture the first measured SMF comparison

The first experiment measures whether a target beside iron changes the five complex tones more than repeating the sweep changes them. Use one instrumented detector, one coil, and one fixed waveform and gain setting per layout. A detector export with only a displayed ID, audio, or spectral magnitudes cannot supply the synchronized phase data this comparison uses. A detector status packet that reports only quantized spectrum magnitudes is not enough. A logger or instrument measuring coherent RX and TX is needed for these captures. The MDX-1 link packet is one example of a status format that does not meet this bar: [link.c](https://github.com/pingpongshow/MDX-1/blob/master/firmware/core/link/link.c).

## Bench procedure

1. Mark the target location as (x=0). Keep the same soil, coil plane, search line, and target depth and orientation across conditions. Use a fixture that lets you add and remove the objects while preserving the soil surface. Mark the iron location separately. Choose a sweep extending past both objects.
2. Record soil-only, iron-only, target-only and combined conditions. For each direction record at least three separate iron-only sweeps and three combined sweeps, with one soil-only and one target-only sweep. Aim for three repeats of every condition if practical. Start with a guide or jig and repeat with ordinary hand sweeping. Give each physical arrangement and sweep method a distinct layout label.
3. Record synchronized complex RX voltage and TX current at each tone plus coil position and height. Keep the reference phase, phase calibration, ground reference, coil, gain, and phase convention fixed across the four conditions. Interleave repeat passes to expose time drift. Save raw data before balancing the ground or suppressing a target.
4. Export one moving pass per CSV. Crop stationary and turnaround samples outside the analysis region. Use position increasing along forward passes and decreasing along reverse passes. Timestamp in seconds within each pass. Put the target at zero in both directions and include valid samples on both sides of the central 10 cm.
5. Preserve invalid rows when their position is known. Use `valid=0` for clipping, dropped or untrustworthy tone data, or insufficient TX current. Tone fields may be blank in an invalid row. Keep unmeasured motion periods as gaps in the timestamps.

## Files and command

From this directory, get the exact CSV header and run the comparison with these commands.

```sh
python3 -B measure.py --header
python3 -B measure.py /path/to/capture.json
```

The JSON requires `calibration` with the five measured tone calibrations in order and `runs` with one entry per CSV. This is an excerpt. Supply all conditions and repeats, and replace the example calibration with the instrument’s values. Paths are relative to the JSON file.

```json
{
  "calibration": [
    {"frequency_hz": 5120,  "offset_ohm": [0, 0], "gain": [1, 0], "min_tx_a": 0.01},
    {"frequency_hz": 10240, "offset_ohm": [0, 0], "gain": [1, 0], "min_tx_a": 0.01},
    {"frequency_hz": 15360, "offset_ohm": [0, 0], "gain": [1, 0], "min_tx_a": 0.01},
    {"frequency_hz": 20480, "offset_ohm": [0, 0], "gain": [1, 0], "min_tx_a": 0.01},
    {"frequency_hz": 40960, "offset_ohm": [0, 0], "gain": [1, 0], "min_tx_a": 0.01}
  ],
  "runs": [
    {"layout": "nail-and-coin-jig", "kind": "iron", "direction": "forward", "csv": "iron-fwd-01.csv"},
    {"layout": "nail-and-coin-jig", "kind": "mixed", "direction": "forward", "csv": "mixed-fwd-01.csv"}
  ]
}
```

RX fields are in volts and TX fields are in amperes. The analyzer computes `gain * (RX / TX - offset_ohm)` as a complex transfer impedance. The same calibration applies to the whole manifest. Use separate manifests for different coils or phase calibrations.

## Reading the output

For each direction, the analyzer evaluates an 11-point grid spanning 5 cm on either side of the target. It requires seven usable positions and compares sweeps at heights within 5 mm. It skips interpolation across flagged samples or intervals longer than 60 ms or 3 cm. A layout with insufficient coverage returns a nonzero status.

The output gives median five-tone differences for repeated iron passes, repeated combined passes, combined versus iron, and target versus soil. It also gives the combined-versus-iron difference divided by the larger repeat spread. These are descriptive distances in an unweighted complex feature space. Repeat pairs share runs, so the ratio carries no confidence interval or universal pass threshold. An effect should recur across directions, independent runs, and multiple layouts before using it to justify a detector change. Systematic changes in how the soil or coil is handled can also create separation.

The analyzer was checked using a synthetic fixture with a known 12× separation in both directions, insufficient coverage after invalid samples, and rejection of a valid-marked sample with inadequate TX current. The local hardware check found no attached serial capture device or measured coil recordings.

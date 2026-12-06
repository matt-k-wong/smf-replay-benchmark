# Can a return sweep reject iron false calls?

```sh
python3 -B direction_replay.py
```

The experiment compares a single sweep against confirmation by a second sweep. The second sweep travels either in the same direction or back along the same line. Same-direction repeats are a control for the effect of repeating a measurement. The independently scored second sweeps are controls for direction and noise. This experiment does not model crossing the target at a different angle.

Run both the dipole and Gaussian-envelope generators on fresh, disjoint threshold-calibration and evaluation layouts. The underlying soil and object positions match across repeats. Receiver noise is independent, and the second sweep varies speed and lift. Train the earlier five-tone detector's tone weights on separate target-free sweeps. Test first with exact simulated background subtraction, retaining iron, nonferrous targets, object coupling changes and receiver disturbances. Then restore the full background.

Each sweep uses the same causal three-width template detector. Its reported position accounts for the known four-frame offset between the window center and emission, while the timing rule uses the actual emission time. For a two-pass score, take the minimum of the second sweep's score and the strongest first-sweep score within 4 cm of its position. This uses exact simulated spatial registration. The detector scans the whole pass without target labels. Each policy has its own frozen threshold under separate 10% calibration caps for soil-only and iron-only passes. We report the realized false rates and require mixed hits to survive the paired iron-only check.

The median second-pass duration includes the simulated stationary lead-in. A real return sweep could add repositioning or variation in angle, height and position estimates. The simulation supplies no timing allowance for turning the coil around.

## Results and decision

Cells show mixed hits surviving the paired check, followed by iron-only false passes.

| Holdout | First sweep | Same-direction confirmation | Opposite-direction confirmation |
| --- | ---: | ---: | ---: |
| Dipole, exact ground removed, 64 layouts | 1 hit / 10 false | 0 hits / 9 false | 1 hit / 7 false |
| Dipole, full ground, 64 layouts | 1 hit / 8 false | 0 hits / 7 false | 1 hit / 6 false |
| Gaussian envelope, exact ground removed, 48 layouts | 0 hits / 6 false | 0 hits / 5 false | 0 hits / 6 false |
| Gaussian envelope, full ground, 48 layouts | 0 hits / 11 false | 0 hits / 11 false | 0 hits / 11 false |

Opposing sweeps reduced iron-only false passes on the dipole scenes at the same count of confirmed mixed hits. A reverse sweep alone had even fewer iron false passes there, but zero mixed hits surviving the paired check. The confirmation gain did not transfer. In the restored Gaussian-envelope scenes, all confirmation policies also exceeded the holdout soil-only target rate with 11/48 false soil passes. Requiring the second sweep cost a median 2.25–2.31 s in the simulation, including lead-in. The trade-off does not support promoting same-line confirmation as the main weak-target approach. [Full output](direction-results.txt)

## Measured-data leads

The University of Manchester archive has 1,669 five-channel sweeps with coil position. The [measured-sweep analysis](mis2019.md) covers empty ground, single buried objects, rocks, and wood. The filenames contain no target-beside-iron layout and no opposing pair over the same object, so this return-sweep comparison stays on the simulators. [Study](https://research.manchester.ac.uk/en/publications/detection-of-metallic-objects-in-mineralized-soil-using-magnetic-/) · [Dataset](https://dx.doi.org/10.21227/dexz-8p96)

The [measured-spectra follow-up](measured-spectra.md) imported the openly accessible coin and key traces and tested them in the synthetic replay.

Verified location gating, opposite paths over the same target and iron layout, independent RX-noise realizations and both background conditions in the saved output.

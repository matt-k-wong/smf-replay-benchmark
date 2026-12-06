# Classical single-frequency versus five-frequency replay

This experiment asks whether access to five tones improves localized target recovery at an equal modeled transmit budget. It separates the effect of distributing transmit power from the effect of using the additional measurements.

```sh
python3 -B tone_budget.py
```

## Design

| Arm | Excitation | Input to the same detector family |
| --- | --- | --- |
| A | Full transmit budget at one tone | That tone |
| B | Same total budget spread across five tones | The same tone as A |
| C | The same acquisition as B | All five tones |

The [alternate scene generator](alternate_scenes.py) provides physical-layout draws with randomized target position, iron offset, object depth, orientation and sweep direction. Separate development, threshold-calibration, and test draws each contain 64 layouts. The test uses two sweeps per layout with independent receiver noise and changed speed and lift. Within each repeat, the scene variants share the nominal motion for a paired comparison, while receiver noise and interference draws differ by scene. Each arm sees the same layout draws and corresponding receiver disturbances. B's observed channel is identical to that channel in C.

Transmit current is assigned from an assumed frequency-dependent coil resistance and a common average coil loss of 12 mW. The allocation divides loss equally across transmitted tones. All waveforms satisfy the same conservative peak-current bound of 0.33 A. The simulation applies receiver noise and interference in volts before converting to transfer impedance via RX/TX. Resistance, current, interference, and receiver noise are explicit model inputs. The model does not simulate the resonant driver, waveform voltage limits or nonlinear receiver overload. Equal modeled coil loss does not establish electrical equivalence for real hardware.

All arms use the same fixed quiet reference, causal motion filters, and positive conductive versus ferrous template fit, restricted to the available channels. The development layouts choose the single frequency by mixed hits and then isolated-target hits, breaking any remaining tie by lower frequency. Every frequency tied on both hit criteria here, so 5.12 kHz is a tie-break selection. Calibration finds one threshold per arm that meets a 10% false-pass cap **separately** on soil-only and iron-only sweeps. Test rates are reported for each negative type. Position and object labels are available only to the scorer. A mixed hit must localize near the target at the right time. The paired check removes events that also localize there on the iron-only pass.

Test the nominal target and two stronger targets at 3× and 6× of its simulated response with fixed calibration and unchanged nuisance draws. These scales test sensitivity to signal amplitude. They do not correspond to particular depths.

## Held-out results

Counts below combine two sweeps of each of the same 64 layouts. They are sweep counts and should not be treated as 128 independent layouts. Mixed hits in this table passed the paired iron-only check.

| Target amplitude | Mode | Isolated hits | Mixed hits | Soil false | Iron false |
| --- | --- | ---: | ---: | ---: | ---: |
| 1× | A | 0/128 | 1/128 | 0/128 | 12/128 |
| 1× | B | 0/128 | 1/128 | 0/128 | 12/128 |
| 1× | C | 2/128 | 1/128 | 5/128 | 12/128 |
| 3× | A | 3/128 | 6/128 | 0/128 | 12/128 |
| 3× | B | 4/128 | 6/128 | 0/128 | 12/128 |
| 3× | C | 10/128 | 9/128 | 5/128 | 12/128 |
| 6× | A | 9/128 | 8/128 | 0/128 | 12/128 |
| 6× | B | 8/128 | 8/128 | 0/128 | 12/128 |
| 6× | C | 16/128 | 14/128 | 5/128 | 12/128 |

The weak-target comparison hit a floor. In this interference and amplifier-noise model, sharing transmit power produced the same mixed recovery counts in the single observed tone. Using all five observations helped for stronger targets under a common calibration cap, with identical aggregate iron false counts and five extra soil false calls, all in the saline group. One five-tone repeat exceeded the 10% iron cap on test with 7/64 false passes. These are descriptive differences at frozen thresholds, with unequal realized soil false rates. They do not estimate a percentage gap between commercial generations or a gain in depth.

This benchmark used one simulator family, one detector family and an assumed receiver-noise regime. The most useful extension is to estimate detectability above the floor across independent forward models and sweep variation, including receiver-noise-dominated and ground-dominated conditions. [Full output by repeat and soil group](tone-budget-results.txt)

## Verification

Checked power normalization, B/C channel identity, variation between repeated sweeps, target amplitude changes with unchanged negative scenes, causal output prefixes, and separate false-call caps.

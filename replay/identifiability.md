# Is the weak target distinguishable from sweep variation?

This experiment takes the equal-power replay one step earlier in the signal chain. It asks how much target information is available to a detector given the true location and waveform, and how that result changes when the coil moves differently on independent passes.

```sh
python3 -B identifiability.py
```

## Method

Use two new sets of 64 randomized layouts for calibration and test. Each layout contributes a reference iron-only sweep and independent iron-only and mixed observations. Alternate which repeat supplies each observation. Align at 13 spatial points covering 6 cm on each side of the known target. Compare observations after subtracting the iron reference and removing a constant and linear term from each complex tone. Diagonally scale tones using the spread of iron-only differences from the calibration set. Compare a known target waveform with each difference and repeat after projecting out the known iron footprint and its first spatial difference. These two terms represent an amplitude change and a small position shift in the iron response.

The waveform is computed from noise-free simulated mixed and iron-only signals with identical motion. The **observations** use different noise, interference and, where enabled, coil motion. Knowing the target location, waveform and a reference sweep of the underlying iron makes the comparison privileged. It is a diagnostic and carries no whole-pass detector claim or formal upper-bound guarantee. Calibration controls the iron-only call rate at the known location under a 10% budget. Held-out realized rates and threshold-free rank statistics are reported separately. Retention is the amplitude remaining after projection relative to the already detrended target.

The three acquisition arms and equal coil-loss constraint come from the [tone-budget experiment](tone-budget.md). Receiver-noise stress uses identical simulated geometry across repeats and 4× receiver noise voltage. Ordinary variation uses baseline noise and independently varied speed and lift. The high-motion condition triples the modeled repeat-to-repeat speed and lift perturbations. The absolute magnitudes and linear object superposition remain simulator assumptions. Across all three cases the buried layout stays fixed.

The blind comparison uses the same layout seeds and ordinary variation. It searches whole passes without the true position, target template or separate iron reference, with separate soil-only and iron-only calibration caps. Its operating point isn’t directly interchangeable with the position-conditioned diagnostic.

## Results

The table uses the diagnostic that removes trend and allows an iron amplitude and position change. Each cell shows target calls / iron-only false calls, out of 64 each.

| Condition | A, full-power one tone | B, shared-power one channel | C, all five channels |
| --- | ---: | ---: | ---: |
| Receiver-noise stress | 22 / 11 | 17 / 11 | 24 / 17 |
| Ordinary repeat variation | 12 / 6 | 12 / 7 | 14 / 5 |
| Ground and lift stress | 2 / 4 | 4 / 5 | 3 / 3 |

Under ordinary variation the five-tone diagnostic ranks mixed versus iron-only observations with an AUROC of 0.698, compared with 0.691 for a full-power tone. The diagnostic retains a median 71.8% of the five-tone target amplitude after removing the iron terms. In the heavy-lift regime, the rank AUC drops to 0.636 for five tones and 0.614 for a full-power tone. Unequal realized false-call rates limit comparisons based on the thresholded counts, particularly for receiver-noise stress. See [full output including detrend-only scores](identifiability-results.txt).

The blind whole-pass comparison on the same ordinary layout seeds found one five-tone mixed hit and zero single-tone mixed hits after the paired check. It made two iron-only false calls with five tones and four with either single-channel input. This confirms a gap between the current blind detector and a diagnostic with privileged inputs. The result leaves open how much of that gap can be recovered without knowing the target waveform and location. Under strong lift variation, both five-tone approaches have little demonstrated recovery.

The next candidate should address lift and ground variation directly. Estimate nuisance directions from negative sweeps, freeze them before testing, and run the same blind search through a bank of target widths. Use the whole-pass negative maximum for calibration and check whether a gain survives both a second field model and the paired iron-only check. Keep the current algorithms as comparators.

The [learned ground and lift follow-up](lift-rejection.md) ran this test and checked both threshold and nuisance-model transfer.

## Verification

Checked spatial interpolation, removal of a complex linear trend, exact rejection of a target identical to the iron footprint, and retention of a distinct target. The earlier equal-power replay is checked separately against its recorded output.

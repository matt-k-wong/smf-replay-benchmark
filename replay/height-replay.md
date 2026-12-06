# Does coil height unlock weak-target recovery?

```sh
python3 -B height_replay.py
```

Run one five-tone sweep detector with the same matching kernels, template families and event rules for all arms. Use disjoint fit, calibration and test layouts in the dipole and Gaussian-envelope generators. For each generator, fit one complex height derivative per tone from soil-only sweeps. Scale it by each sweep's stationary background and subtract the predicted change from the phasors at each time. The perfect-height arm supplies known synthetic height. The imperfect conditions add independent noise and slow drift to the observed height, plus causal delay. A constant sensor offset cancels against the startup height reference. The experiment does not vary tilt. The detector searches the whole sweep without the target location.

The final control subtracts the simulator's actual background contribution frame by frame. It preserves the iron signal, target signal, receiver noise, interference, coil path and any changes of object coupling from lift. The known background is used only for that control. It is an optimistic test of what better ground removal could accomplish for this detector, with no claim of physical ground reconstruction.

Each arm calibrates its threshold on whole-pass negative maxima with separate 10% limits for ground and iron false calls. The holdout reports realized rates. The mixed counts below exclude hits that also localize at the same point in a matched iron-only pass.

| Arm | Dipole generator, 64 layouts | Gaussian-envelope generator, 48 layouts |
| --- | ---: | ---: |
| Baseline | 0 mixed hits, 4 iron false | 0 mixed hits, 8 iron false |
| Exact height | 0 mixed hits, 3 iron false | 0 mixed hits, 6 iron false |
| 1 mm jitter, 1 mm drift, 20 ms delay | 0 mixed hits, 3 iron false | 1 mixed hit, 8 iron false |
| 4 mm jitter, 3 mm drift, 50 ms delay | 0 mixed hits, 3 iron false | 1 mixed hit, 6 iron false |
| Exact ground removal | 0 mixed hits, 2 iron false | 0 mixed hits, 4 iron false |

The one-hit outcomes with imperfect height exceeded the iron false-call budget on the Gaussian-envelope holdout. After exact background removal, the primary threshold found one isolated target out of 64 on the dipole scenes and none out of 48 on the Gaussian-envelope scenes. Calibrating the exact-ground arm only on soil raised isolated recovery to 12/64 and 10/48, but also raised iron false calls to 45/64 and 43/48. The weak-target threshold is dominated by iron under these assumptions, and the remaining gap also includes ordinary isolated-target sensitivity.

Prioritize a comparison with improved evidence for iron and weak targets over further refinement of this height model. Keep exact background removal as a diagnostic and require the next scoring change to work on both generators before adding a second hardware-input assumption. [Full results with separate false rates](height-results.txt)

Verified recovery of a known complex height derivative, causal height delay, and preservation of modeled iron, target and receiver disturbance in the exact-ground control. The original synthetic replay still matches its recorded output.

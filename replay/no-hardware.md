# SMF algorithm development without hardware

Use the simulator to reject brittle detector designs and compare algorithm trade-offs under explicit assumptions. The comparison target is correctly localized weak nonferrous finds beside iron at a common false-dig budget. In the absence of measured sweeps, report simulation coverage and failure modes. The replay does not estimate how a commercial machine would behave in these scenes.

## Executed test

```sh
python3 -B no_hardware.py
```

The diagnostic varies time-dependent soil independently of object amplitudes, keeps the starting soil offset and receiver noise, and evaluates ordinary and tripled target amplitudes. It compares the fixed reference against spectral subtraction of 75% and 100% of the component in a three-direction soil basis. The basis spans bulk magnetism, a salt response proportional to frequency in quadrature, and real log-frequency slope. The candidate compares the resulting motion spectrum with templates passed through the same transform. Thresholds are calibrated from negative passes separately for each ladder condition and evaluated on the same fresh 48 layouts, including 12 with a held-out rough-ground response.

Hard spectral subtraction retained a median **18.5%** of target amplitude across the candidate's six idealized corner responses, with a minimum of **2.8%**. Partial subtraction retained a median **31.1%**. Neither produced meaningful recovery at the original target strength. Hard subtraction with tripled target strength and quarter-strength soil variation produced 6/48 localized mixed hits versus 0/48 for the fixed reference, with 8/96 false passes for each. At full soil variation it also produced 6/48 mixed hits, while false passes rose to 14/96 versus 4/96. Keep hard subtraction as an experimental branch with its own activation and scoring. The result depends on the modeled signal regime and target retention.

With time-varying soil removed and spectral subtraction disabled, a threshold calibrated on soil alone found 15/48 isolated targets and falsely called 48/48 iron-only sweeps. Calibrating on iron instead reduced iron false passes to 5/48 and isolated hits to 0/48. The permissive threshold also produced 25/48 mixed hits, but the iron-only false rate makes that an unreliable isolation result. The current per-frame iron rejection determines the useful threshold in this controlled setting.

The outputs and replay are reproducible from [results](no-hardware-results.txt) and the [driver](no_hardware.py). This uses another random split and a held-out soil response from the same synthetic generator. The noise, coil geometry, target superposition and iron signatures are still models.

## Sweep-level follow-up

The [sequence comparison and assumption register](model-assumptions.md) report the result of fitting iron and iron-plus-target hypotheses over several frames and testing those fits on two generators. The report also records which measured diagnostics would replace the current coil, soil, object and electronics assumptions.

Keep the [measured-data analyzer](capture.md) available if compatible public or prototype recordings become available. They are an optional input to the research plan.

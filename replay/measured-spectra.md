# Measured object spectra in the SMF replay

Run the analysis from this directory.

```sh
python3 -B measured_spectra.py
```

We recovered the publicly accessible coin and key measurements from the Zenodo archive and stored a compact [normalized table and provenance](../data/README.md). The separate IEEE DataPort archive of buried sweeps requires signing in with an IEEE account. No buried sweep files have been imported. [Zenodo measured spectra](https://zenodo.org/records/8139157) · [IEEE DataPort buried sweeps](https://ieee-dataport.org/open-access/magnetic-induction-spectroscopy-data-buried-objects)

## What the measurements change

At each measured frequency, average the three complex eigenvalues. The average is invariant to their ordering. Conjugate the result to use the replay's convention for conducting quadrature, then interpolate complex values in log frequency to the five replay tones. No extrapolation or arbitrary phase rotation is used. The resulting scalar is an orientation-averaged spectral proxy. Spatial coil geometry and object orientation require the full measurement context.

The Gaussian-envelope simulator typically generates desired targets as a tuned two-relaxation response with no separate positive real term. Fit that same shape to the measured proxies using a grid of corner frequencies and a nonnegative gain. Repeat after allowing a nonnegative real frequency-independent term. This is a fit on all five tones, so the errors characterize model coverage and include the benefit of an additional fitted parameter. They do not estimate classification accuracy.

- Eight of the twelve measured coins fitted the original spectral family within 7% relative complex norm error.
- Four coins and two keys had 64.5–92.0% error. Allowing the real offset brought those six to 4.0–9.9%.
- Across all 16 spectra, the extended shape fitted the five-tone proxies within 10%. This supports representing a positive in-phase component in the target simulator. The fitted offset alone supplies no verified material label.

## Detection comparison

The [Gaussian scene generator](scenes.py) now accepts measured spectra as an optional target input. The substitution changes spectral shape while preserving the norm of the original synthetic target. Soil, iron, coupling envelope, path, and receiver noise are held fixed. A classical detector uses one threshold calibrated on separate negative layouts. Uniformly scaling the target contribution by six gives a second check on sensitivity. Coins are treated as objects present, without assuming that every coin in the archive is nonferrous.

Both shape sets yielded 0/48 isolated-object hits and 0/48 mixed-object hits at both tested amplitudes, with 3/48 soil-only and 3/48 iron-only false calls. This replay is still at the floor. Substituting measured spectral shapes improves the input model but does not validate the simulated amplitude, sweep variability, soil response, or iron masking. [Complete fit and replay output](measured-spectra-results.txt)

The position-tagged Manchester sweeps are analyzed in [mis2019.md](mis2019.md). They ground empty-repeat variation and isolated-object contrast on a ferrite-calibrated five-channel instrument. Each sweep contains one buried object or none, so a target beside iron remains a simulator question unless an interaction model is stated as an assumption.

Verified 16 records with 28 strictly ordered frequencies each, the source member CRCs, constrained fits against exact synthetic fixtures, unchanged negative scenes and preserved target norm under substitution.

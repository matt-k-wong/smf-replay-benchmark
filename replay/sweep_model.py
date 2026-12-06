"""Fixed-lag causal matched-subspace test for iron versus iron plus target."""

from math import exp, sqrt
from statistics import median

from candidate import MAGNETIC, dot, eddy, length, unit
from scenes import SCORE_FROM


WINDOW = 19
CENTER = 14
STRIDE = 2  # 20 ms on the 100 Hz replay interface
SAMPLE_SECONDS = 0.01


def kernel(center, width, second=0.0):
    values = [
        exp(-0.5 * ((i - center) / width) ** 2)
        - second * exp(-0.5 * ((i - center - 5) / (width * 1.15)) ** 2)
        for i in range(WINDOW)
    ]
    # A constant and a linear trend per IQ channel are nuisance parameters.
    axis = [i - (WINDOW - 1) / 2 for i in range(WINDOW)]
    mean = sum(values) / WINDOW
    slope = dot(values, axis) / dot(axis, axis)
    return unit(tuple(value - mean - slope * x for value, x in zip(values, axis)))


def bank():
    target_shapes = (kernel(CENTER, 3.0), kernel(CENTER, 6.0))
    target_spectra = tuple(eddy(f) for f in (1200, 6000, 30000))
    iron_shapes = tuple(kernel(CENTER + offset, 4.8, ratio)
                        for offset in (-7, -3, 1) for ratio in (0.0, 0.85))
    iron_spectra = (
        MAGNETIC,
        unit(tuple(0.75 * m + 0.65 * t for m, t in zip(MAGNETIC, eddy(18000)))),
    )
    targets = tuple((i, t) for i in range(len(target_shapes)) for t in target_spectra)
    irons = tuple((i + len(target_shapes), u) for i in range(len(iron_shapes)) for u in iron_spectra)
    shapes = target_shapes + iron_shapes
    pairs = []
    for i, (it, v) in enumerate(targets):
        for j, (iu, u) in enumerate(irons):
            r = dot(shapes[it], shapes[iu]) * dot(v, u)
            denominator = 1 - r * r
            if denominator > 1e-4:
                pairs.append((i, j, r, 1 / denominator))
    return shapes, targets, irons, tuple(pairs)


SHAPES, TARGETS, IRONS, PAIRS = bank()


def flank_bank():
    """Build pairs with two independent signed iron-lobe amplitudes."""
    shapes = tuple(kernel(CENTER + shift, 4.8) for shift in (-7, -3, 1))
    spectra = (
        MAGNETIC,
        unit(tuple(0.4 * m + 0.8 * t for m, t in zip(MAGNETIC, eddy(18000)))),
    )
    atoms = tuple((i, spectrum) for i in range(len(shapes)) for spectrum in spectra)
    pairs = []
    for first, (si, u) in enumerate(atoms):
        for second, (sj, v) in enumerate(atoms):
            if si >= sj:
                continue
            link = dot(shapes[si], shapes[sj]) * dot(u, v)
            inverse = 1 / (1 - link * link)
            residual_targets = []
            for ti, (st, target) in enumerate(TARGETS):
                corr_u = dot(shapes[si], SHAPES[st]) * dot(u, target)
                corr_v = dot(shapes[sj], SHAPES[st]) * dot(v, target)
                alpha = (corr_u - link * corr_v) * inverse
                beta = (corr_v - link * corr_u) * inverse
                remaining = 1 - alpha * corr_u - beta * corr_v
                if remaining > 1e-4:
                    residual_targets.append((ti, alpha, beta, 1 / remaining))
            pairs.append((first, second, link, inverse, tuple(residual_targets)))
    return shapes, atoms, tuple(pairs)


FLANK_SHAPES, FLANK_ATOMS, FLANK_PAIRS = flank_bank()


def flank_energies(window, target, iron_only, joint):
    features = [combine(window, shape) for shape in FLANK_SHAPES]
    hits = [dot(spectrum, features[index]) for index, spectrum in FLANK_ATOMS]
    for first, second, link, inverse, residual_targets in FLANK_PAIRS:
        a, b = hits[first], hits[second]
        null = (a * a - 2 * link * a * b + b * b) * inverse
        iron_only = max(iron_only, null)
        for ti, alpha, beta, scale in residual_targets:
            increment = max(0, target[ti] - alpha * a - beta * b) ** 2 * scale
            joint = max(joint, null + increment)
    return iron_only, joint


def combine(window, shape):
    return tuple(sum(weight * value for weight, value in zip(shape, channel))
                 for channel in zip(*window))


def replay(samples, *, model_flanks=False):
    """Return scores at their emission time, with no position or future samples as input."""
    warm = [frame for time, _, frame in samples if time < SCORE_FROM]
    if len(warm) < WINDOW:
        raise ValueError("warm-up shorter than sequence window")
    if any(abs(b[0] - a[0] - SAMPLE_SECONDS) > 1e-7 for a, b in zip(samples, samples[1:])):
        raise ValueError("sweep model requires uniform 100 Hz sampling")
    center = tuple(sum(channel) / len(channel) for channel in zip(*warm))
    quiet = max(1e-9, median(length(tuple(x - y for x, y in zip(frame, center))) for frame in warm))
    output = []
    for i, (time, _, _) in enumerate(samples):
        if time < SCORE_FROM or i % STRIDE:
            output.append((0.0, False))
            continue
        window = [samples[j][2] for j in range(i - WINDOW + 1, i + 1)]
        features = [combine(window, shape) for shape in SHAPES]
        target = [dot(spectrum, features[index]) for index, spectrum in TARGETS]
        iron = [dot(spectrum, features[index]) for index, spectrum in IRONS]
        iron_energy = [value * value for value in iron]
        iron_only = max(iron_energy)
        # The target amplitude is positive and the iron lobe sign is free.
        # Compare least-squares improvement with and without a target in the window.
        joint = max(
            max(0, max(target)) ** 2,
            max(iron_energy[j] + max(0, target[k] - r * iron[j]) ** 2 * inverse
                for k, j, r, inverse in PAIRS),
        )
        if model_flanks:
            iron_only, joint = flank_energies(window, target, iron_only, joint)
        increment = sqrt(max(0, joint - iron_only))
        output.append((increment / quiet, increment > 0))
    return output

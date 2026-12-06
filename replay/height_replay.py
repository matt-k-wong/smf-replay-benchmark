"""Blind height-conditioned detection and exact-ground-removal control."""

from math import sin, tau
from random import Random

import alternate_scenes
import scenes
from benchmark import evaluate, score
from lift_rejection import detector, fit
from tone_budget import TONES, acquire, cap_threshold, paired_hits, tally


def warm_reference(samples, heights):
    count = sum(time < scenes.SCORE_FROM for time, _, _ in samples)
    values = [z for _, _, z in samples[:count]]
    return sum(heights[:count]) / count, tuple(sum(column) / count for column in zip(*values))


def fit_height(training):
    """Fit one complex relative height derivative per tone on negative sweeps."""
    numerator = [0j] * len(TONES)
    denominator = [0.0] * len(TONES)
    for scene in training:
        if scene["kind"] != "soil":
            raise ValueError("height fit must use soil-only sweeps")
        samples = scene["samples"]
        heights = scene["height_m"]
        h0, z0 = warm_reference(samples, heights)
        for (time, _, frame), height in zip(samples, heights):
            if time < scenes.SCORE_FROM:
                continue
            delta = height - h0
            for i, (z, reference) in enumerate(zip(frame, z0)):
                proxy = delta * reference
                numerator[i] += proxy.conjugate() * (z - reference)
                denominator[i] += abs(proxy) ** 2
    return tuple(n / max(1e-20, d) for n, d in zip(numerator, denominator))


def height_proxy(heights, scene, jitter, drift, delay):
    if jitter == drift == delay == 0:
        return heights
    # Same layout, different sensor error for each physical pass.
    seed = sum((i + 1) * ord(c) for i, c in enumerate(scene["case_id"] + scene["kind"]))
    rng = Random(seed)
    phase = rng.uniform(0, tau)
    return tuple(heights[max(0, i - delay)] + drift * sin(i * 0.021 + phase)
                 + rng.gauss(0, jitter) for i in range(len(heights)))


def subtract_height(scene, model, errors):
    samples = scene["samples"]
    heights = height_proxy(scene["height_m"], scene, *errors)
    h0, z0 = warm_reference(samples, heights)
    derivatives = tuple(a * b for a, b in zip(z0, model))
    return dict(scene, samples=[
        (time, x, tuple(z - (height - h0) * d for z, d in zip(frame, derivatives)))
        for (time, x, frame), height in zip(samples, heights)
    ])


def subtract_truth(scene, ground):
    return dict(scene, samples=[
        (time, x, tuple(z - g for z, g in zip(frame, ground_frame)))
        for (time, x, frame), (_, _, ground_frame) in zip(scene["samples"], ground)
    ])


def load(generator, split, **options):
    noiseless = list(generator(split, **options))
    truth = {scene["case_id"]: scene["samples"] for scene in noiseless if scene["kind"] == "soil"}
    observed = list(acquire(noiseless, TONES, TONES, 0))
    return observed, truth


def transformed(bank, model, mode):
    observed, truth = bank
    if mode is None:
        return observed
    if mode == "exact ground":
        return [subtract_truth(scene, truth[scene["case_id"]]) for scene in observed]
    return [subtract_height(scene, model, mode) for scene in observed]


def report(name, generator, prefix, *, exact_only=False, **options):
    observed, _ = load(generator, prefix + "fit", **options)
    targets_absent = [scene for scene in observed if scene["kind"] == "soil"]
    weights, basis = fit(targets_absent)
    model = fit_height(targets_absent)
    replay = detector(weights, basis, amount=0)
    calibration = load(generator, prefix + "cal", **options)
    test = load(generator, prefix + "test", **options)
    modes = (
        ("baseline", None),
        ("exact height", (0, 0, 0)),
        ("1 mm jitter, 1 mm drift, 20 ms delay", (.001, .001, 2)),
        ("4 mm jitter, 3 mm drift, 50 ms delay", (.004, .003, 5)),
        ("exact ground", "exact ground"),
    )
    if exact_only:
        cal_scores = list(score(transformed(calibration, model, "exact ground"), replay))
        test_scores = list(score(transformed(test, model, "exact ground"), replay))
        print(f"\n{name}, exact-ground diagnostic with soil-only calibration")
        threshold = cap_threshold(cal_scores, kinds=("soil",))
        print(f"  soil-only threshold {threshold:.4g}; test {tally(evaluate(test_scores, threshold))}; "
              f"mixed hits without paired iron call {paired_hits(test_scores, threshold)}/{len(test_scores)//4}")
        return
    print(f"\n{name}. Height derivatives per metre " +
          ", ".join(f"{derivative.real:+.2f}{derivative.imag:+.2f}j" for derivative in model))
    print("Counts: soil false / iron false / isolated hits / mixed hits")
    for label, mode in modes:
        cal = list(score(transformed(calibration, model, mode), replay))
        threshold = cap_threshold(cal)
        tested = list(score(transformed(test, model, mode), replay))
        print(f"  {label}; threshold {threshold:.4g}; "
              f"cal {tally(evaluate(cal, threshold))}; test {tally(evaluate(tested, threshold))}; "
              f"mixed hits without paired iron call {paired_hits(tested, threshold)}/{len(tested)//4}")


def main():
    report("Dipole generator with strong lift", alternate_scenes.iter_scenes, "budget-height-", motion_scale=3)
    report("Gaussian-envelope generator", scenes.iter_scenes, "height-")
    diagnose()


def diagnose():
    report("Dipole generator with strong lift", alternate_scenes.iter_scenes, "budget-height-",
           exact_only=True, motion_scale=3)
    report("Gaussian-envelope generator", scenes.iter_scenes, "height-", exact_only=True)


if __name__ == "__main__":
    main()

"""Audit measured object spectra and replay them as scalar target-shape alternatives."""

from bisect import bisect_left
from collections import defaultdict
import csv
from math import exp, isfinite, log
from pathlib import Path
from statistics import median

from benchmark import evaluate, score
from candidate import dot, length
from scenes import FREQUENCIES, eddy, iter_scenes
from tone_budget import TONES, acquire, cap_threshold, detector, paired_hits, tally


DATA = Path(__file__).resolve().parents[1] / "data" / "object-spectra.csv"
CORNERS = tuple(exp(log(100) + i / 120 * log(250000 / 100)) for i in range(121))


def measured_profiles(path=DATA):
    points = defaultdict(list)
    with path.open() as file:
        for row in csv.DictReader(file):
            f = float(row["frequency_hz"])
            values = [complex(float(row[f"eig{i}_real"]), float(row[f"eig{i}_imag"]))
                      for i in range(1, 4)]
            if not isfinite(f) or f <= 0 or any(not isfinite(abs(v)) for v in values):
                raise ValueError("invalid measured spectrum")
            # Trace is invariant to row-wise ordering. Convert to the synthetic
            # convention with negative quadrature for the conducting response.
            points[row["object"]].append((f, sum(values).conjugate() / 3))
    profiles = {}
    for name, rows in points.items():
        frequencies, values = zip(*rows)
        if any(a >= b for a, b in zip(frequencies, frequencies[1:])):
            raise ValueError(f"unordered measured frequencies for {name}")
        interpolated = []
        for f in FREQUENCIES:
            index = bisect_left(frequencies, f)
            if not 0 < index < len(frequencies):
                raise ValueError(f"no measurement bracket for {name} at {f} Hz")
            span = log(frequencies[index] / frequencies[index-1])
            amount = log(f / frequencies[index-1]) / span
            interpolated.append(values[index-1] + amount * (values[index] - values[index-1]))
        profiles[name] = tuple(interpolated)
    return profiles


def target_shape(corner):
    return tuple(-(0.77 * eddy(f, corner) + 0.23 * eddy(f, 4.4 * corner))
                 * (1 + 0.035 * log(f / FREQUENCIES[1])) for f in FREQUENCIES)


def relative_error(measured, allow_offset):
    best = float("inf")
    for corner in CORNERS:
        shape = target_shape(corner)
        norm = dot(shape, shape)
        rhs = dot(shape, measured)
        # Fit a nonnegative eddy scale, and optionally a nonnegative flat
        # real component. Always consider the constrained boundaries.
        candidates = [(max(0.0, rhs / norm), 0.0)]
        if allow_offset:
            n = len(shape)
            coupling = sum(z.real for z in shape)
            rhs_const = sum(z.real for z in measured)
            det = n * norm - coupling * coupling
            scale = (n * rhs - coupling * rhs_const) / det
            offset = (norm * rhs_const - coupling * rhs) / det
            if scale >= 0 and offset >= 0:
                candidates.append((scale, offset))
            candidates.append((0.0, max(0.0, rhs_const / n)))
        for scale, offset in candidates:
            best = min(best, length(tuple(a - scale * b - offset for a, b in zip(measured, shape))))
    return best / length(measured)


def replay_profiles(profiles):
    coins = tuple(values for name, values in profiles.items() if name.startswith("coins/"))
    replay = detector(TONES)
    calibration = list(score(acquire(iter_scenes("lift-transfer-cal"), TONES, TONES, 0), replay))
    threshold = cap_threshold(calibration)
    print("\nSame classical detector and frozen threshold, full simulated ground")
    print("Counts: soil false / iron false / isolated-object hits / mixed-object hits")
    for gain in (1.0, 6.0):
        for label, spectra in (("synthetic", ()), ("measured coin shapes", coins)):
            scenes = iter_scenes("lift-transfer-test", target_spectra=spectra, target_gain=gain)
            cases = list(score(acquire(scenes, TONES, TONES, 0), replay))
            print(f"  {label}, {gain:g}x amplitude: {tally(evaluate(cases, threshold))}; "
                  f"mixed hits without paired iron call {paired_hits(cases, threshold)}/{len(cases)//4}")


def main():
    profiles = measured_profiles()
    print("Measured average tensor eigenvalue, mapped onto the five replay tones")
    print("Minimum relative spectrum error to synthetic target family, shape only and shape plus real offset")
    errors = {}
    for name, measured in sorted(profiles.items()):
        pure, with_offset = (relative_error(measured, offset) for offset in (False, True))
        errors[name] = pure, with_offset
        print(f"  {name}: {pure:.1%} / {with_offset:.1%}")
    for group in ("coins", "keys"):
        selected = [errors[name] for name in errors if name.startswith(group + "/")]
        a, b = (median(column) for column in zip(*selected))
        print(f"  {group} median: {a:.1%} / {b:.1%}")
    replay_profiles(profiles)


if __name__ == "__main__":
    main()

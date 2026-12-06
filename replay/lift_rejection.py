"""Learn two ground directions from ground-only passes and test a blind detector."""

from math import sqrt
from statistics import median

import alternate_scenes
import scenes
from benchmark import evaluate, score
from candidate import DIG, IRON, dot, length
from sweep_model import CENTER, STRIDE, WINDOW, combine, kernel
from tone_budget import TONES, acquire, cap_threshold, paired_hits, tally


SHAPES = tuple(kernel(CENTER, width) for width in (3.0, 6.0, 9.0))


def reals(frame):
    return tuple(part for z in frame for part in (z.real, z.imag))


def remove(frame, basis, amount):
    residual = tuple(frame)
    for axis in basis:
        coefficient = amount * dot(frame, axis)
        residual = tuple(z - coefficient * u for z, u in zip(residual, axis))
    return residual


def top_directions(matrix, count):
    """Deterministic power iteration with real symmetric deflation."""
    dimension = len(matrix)
    matrix = [list(row) for row in matrix]
    basis = []
    for _ in range(count):
        initial = max(range(dimension), key=lambda i: matrix[i][i])
        vector = tuple(float(i == initial) for i in range(dimension))
        for _ in range(60):
            output = remove(tuple(dot(row, vector) for row in matrix), basis, 1)
            magnitude = length(output)
            if magnitude < 1e-12:
                raise ValueError("training data did not span requested nuisance rank")
            vector = tuple(x / magnitude for x in output)
        value = dot(vector, tuple(dot(row, vector) for row in matrix))
        basis.append(vector)
        for i in range(dimension):
            for j in range(dimension):
                matrix[i][j] -= value * vector[i] * vector[j]
    return tuple(basis)


def fit(ground_passes):
    # No target or iron examples are admitted to either learned quantity.
    if any(scene["kind"] != "soil" for scene in ground_passes):
        raise ValueError("nuisance fit requires soil-only passes")
    quiet = []
    local_covariances = []
    for scene in ground_passes:
        samples = scene["samples"]
        warm = [z for time, _, z in samples if time < scenes.SCORE_FROM]
        for channel_index, values in enumerate(zip(*warm)):
            if len(quiet) <= channel_index:
                quiet.append([])
            center = sum(values) / len(values)
            quiet[channel_index].extend(abs(z - center) ** 2 for z in values)
        local_covariances.append([
            reals(combine([frame for _, _, frame in samples[i-WINDOW+1:i+1]], shape))
            for i, (time, _, _) in enumerate(samples)
            if time >= scenes.SCORE_FROM and i % 5 == 0
            for shape in SHAPES
        ])
    tone_weights = [1 / max(1e-9, sqrt(sum(channel) / len(channel))) for channel in quiet]
    weights = tuple(component for weight in tone_weights for component in (weight, weight))
    dimension = len(weights)
    covariance = [[0.0] * dimension for _ in weights]
    for features in local_covariances:
        scaled = [tuple(z * w for z, w in zip(frame, weights)) for frame in features]
        power = max(1e-12, sum(dot(frame, frame) for frame in scaled))
        # Equal contribution per sweep limits domination by extreme ground.
        for i in range(dimension):
            for j in range(i, dimension):
                value = sum(frame[i] * frame[j] for frame in scaled) / power
                covariance[i][j] += value
                if i != j:
                    covariance[j][i] += value
    return weights, top_directions(covariance, 2)


def feature(vector, weights):
    return tuple(x * w for x, w in zip(reals(vector), weights))


def detector(weights, basis, amount):
    def weights_for_atom(atom):
        projected = remove(feature(atom, weights), basis, amount)
        norm = length(projected)
        if norm < 1e-12:
            return (0.0,) * len(weights)
        # Applying the symmetric projection to the template a second time
        # gives the same inner product as projecting each observed window.
        return tuple(x / norm for x in remove(projected, basis, amount))

    dig = tuple(map(weights_for_atom, DIG))
    iron = tuple(map(weights_for_atom, IRON))

    def replay(samples):
        frames = [frame for _, _, frame in samples]
        output = []
        for i, (time, _, _) in enumerate(samples):
            if time < scenes.SCORE_FROM or i + 1 < WINDOW or i % STRIDE:
                output.append((0.0, False))
                continue
            window = frames[i-WINDOW+1:i+1]
            channels = [feature(combine(window, shape), weights) for shape in SHAPES]
            target = max(dot(t, v) for t in dig for v in channels)
            ferrous = max(dot(t, v) for t in iron for v in channels)
            output.append((max(0.0, target), target > max(0.0, ferrous)))
        return output
    return replay


def observation(generator, split, **kwargs):
    return list(acquire(generator(split, **kwargs), TONES, TONES, kwargs.get("repeat", 0)))


def retention(clean, weights, basis, amount):
    iron = {scene["case_id"]: scene for scene in clean if scene["kind"] == "iron"}
    retained = []
    for mixed in (scene for scene in clean if scene["kind"] == "mixed"):
        center = min(range(len(mixed["samples"])),
                     key=lambda i: abs(mixed["samples"][i][1] - mixed["target_x"]))
        stop = center + WINDOW - 1 - CENTER
        pair = iron[mixed["case_id"]]
        window = [
            tuple(a - b for a, b in zip(mixed["samples"][i][2], pair["samples"][i][2]))
            for i in range(stop-WINDOW+1, stop+1)
        ]
        v = feature(combine(window, SHAPES[1]), weights)
        retained.append(length(remove(v, basis, amount)) / max(1e-12, length(v)))
    return median(retained)


def result(label, scored, threshold):
    print(f"  {label}: {tally(evaluate(scored, threshold))}; "
          f"mixed hits without paired iron call {paired_hits(scored, threshold)}/{len(scored)//4}")


def main():
    source = alternate_scenes.iter_scenes
    training = []
    for i, motion in enumerate((1.0, 3.0)):
        training.extend(scene for scene in observation(source, "budget-lift-fit", repeat=i, motion_scale=motion)
                        if scene["kind"] == "soil")
    weights, basis = fit(training)
    cal = observation(source, "budget-lift-cal")
    ordinary = observation(source, "budget-lift-test")
    heavy_cal = observation(source, "budget-lift-cal", motion_scale=3)
    heavy = observation(source, "budget-lift-test", motion_scale=3)
    transfer_cal = observation(scenes.iter_scenes, "lift-transfer-cal")
    transfer = observation(scenes.iter_scenes, "lift-transfer-test")
    clean = list(source("budget-lift-test"))
    clean_transfer = list(scenes.iter_scenes("lift-transfer-test"))
    print(f"Fit two directions from {len(training)} ground-only sweeps on {len(training)//2} layouts.")
    print("Columns: soil false / iron false / isolated hits / mixed hits")
    for amount in (0.0, 0.75, 1.0):
        replay = detector(weights, basis, amount)
        threshold = cap_threshold(list(score(cal, replay)))
        print(f"\nSubtraction {amount:g}; trained ground directions frozen; source threshold {threshold:.4g}")
        print(f"  Median modeled target retained: source {retention(clean, weights, basis, amount):.1%}, "
              f"transfer {retention(clean_transfer, weights, basis, amount):.1%}")
        result("ordinary holdout", list(score(ordinary, replay)), threshold)
        strong_scores = list(score(heavy, replay))
        result("strong lift, source threshold", strong_scores, threshold)
        result("strong lift, local threshold", strong_scores,
               cap_threshold(list(score(heavy_cal, replay))))
        transfer_scores = list(score(transfer, replay))
        result("second generator, source threshold", transfer_scores, threshold)
        result("second generator, local threshold", transfer_scores,
               cap_threshold(list(score(transfer_cal, replay))))


if __name__ == "__main__":
    main()

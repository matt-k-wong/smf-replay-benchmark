"""Truth-assisted target detectability on independent, position-registered sweeps."""

from bisect import bisect_left
from collections import defaultdict
from math import floor, sqrt
from statistics import median

from alternate_scenes import iter_scenes
from benchmark import evaluate
from candidate import dot, length
from tone_budget import TONES, acquire, cap_threshold, get_scores, paired_hits, tally


GRID = tuple(i * 0.01 for i in range(-6, 7))
CAP = 0.10
SINGLE = (0,)
ARMS = (("A: full-power one tone", SINGLE, SINGLE),
        ("B: shared-power one tone", SINGLE, TONES),
        ("C: shared-power five tones", TONES, TONES))


def spatial(samples, center):
    ordered = sorted(((x, frame) for _, x, frame in samples), key=lambda sample: sample[0])
    positions, frames = zip(*ordered)
    result = []
    for offset in GRID:
        x = center + offset
        i = bisect_left(positions, x)
        if i == 0 or i == len(positions):
            raise ValueError("sweep does not cover the diagnostic window")
        alpha = (x - positions[i - 1]) / (positions[i] - positions[i - 1])
        result.append(tuple(a + alpha * (b - a) for a, b in zip(frames[i - 1], frames[i])))
    return tuple(result)


def difference(first, second):
    return tuple(tuple(a - b for a, b in zip(x, y)) for x, y in zip(first, second))


def grouped(scenes):
    layouts = defaultdict(dict)
    for scene in scenes:
        layouts[scene["case_id"]][scene["kind"]] = scene
    return layouts


def records(split, listen, tx, motion, rx_noise):
    # Reference, evaluation-negative and evaluation-positive observations are
    # acquired in distinct sweeps. The underlying layout is held fixed.
    clean = [list(iter_scenes(split, repeat=i, motion_scale=motion)) for i in range(3)]
    ref, first, second = (
        grouped(acquire(scenes, listen, tx, i, rx_noise_scale=rx_noise))
        for i, scenes in enumerate(clean)
    )
    truth = grouped(clean[0])
    for n, (key, scene) in enumerate(truth.items()):
        center = scene["mixed"]["target_x"]
        negative, positive = (first, second) if n % 2 == 0 else (second, first)
        reference = spatial(ref[key]["iron"]["samples"], center)
        null = difference(spatial(negative[key]["iron"]["samples"], center), reference)
        alt = difference(spatial(positive[key]["mixed"]["samples"], center), reference)
        physical = {}
        for kind in ("soil", "iron", "mixed"):
            selected = [(t, x, tuple(z[i] for i in listen)) for t, x, z in scene[kind]["samples"]]
            physical[kind] = spatial(selected, center)
        target = difference(physical["mixed"], physical["iron"])
        iron = difference(physical["iron"], physical["soil"])
        yield null, alt, target, iron, scene["mixed"]["group"]


def calibration_weights(calibration):
    channels = zip(*(frame for null, *_ in calibration for frame in null))
    # Diagonal scaling in the complex domain, estimated using calibration repeats only.
    return tuple(1 / max(1e-9, sqrt(sum(abs(z) ** 2 for z in channel) / len(channel)))
                 for channel in channels)


def detrend(matrix):
    n = len(GRID)
    sum_square = sum(x * x for x in GRID)
    columns = []
    for channel in zip(*matrix):
        mean = sum(channel) / n
        slope = sum(z * x for z, x in zip(channel, GRID)) / sum_square
        columns.append(tuple(z - mean - slope * x for z, x in zip(channel, GRID)))
    return tuple(zip(*columns))


def flatten(matrix, weights):
    return tuple(z * w for frame in matrix for z, w in zip(frame, weights))


def orthogonal_basis(vectors):
    basis = []
    for v in vectors:
        for u in basis:
            correlation = dot(v, u)
            v = tuple(x - correlation * y for x, y in zip(v, u))
        norm = length(v)
        if norm > 1e-12:
            basis.append(tuple(x / norm for x in v))
    return basis


def scores(record, weights, reject_iron):
    null, alt, target, iron, _ = record
    nuisance = []
    if reject_iron:
        derivative = tuple(tuple(b - a for a, b in zip(left, right))
                           for left, right in zip(iron, iron[1:]))
        derivative += (derivative[-1],)
        nuisance = orthogonal_basis(flatten(detrend(v), weights) for v in (iron, derivative))

    template = original = flatten(detrend(target), weights)
    for u in nuisance:
        scale = dot(template, u)
        template = tuple(z - scale * y for z, y in zip(template, u))
    maximum = length(template)
    retained = maximum / max(1e-12, length(original))
    normalized = tuple(z / max(1e-12, maximum) for z in template)
    return (dot(flatten(detrend(null), weights), normalized),
            dot(flatten(detrend(alt), weights), normalized), retained)


def summarize(calibration, test, reject_iron):
    weights = calibration_weights(calibration)
    negative_cal = sorted((scores(r, weights, reject_iron)[0] for r in calibration), reverse=True)
    threshold = negative_cal[floor(len(negative_cal) * CAP)]
    observed = [scores(r, weights, reject_iron) for r in test]
    false, hit = (sum(row[i] > threshold for row in observed) for i in (0, 1))
    retention = median(values[2] for values in observed)
    delta = median(alt - null for null, alt, _ in observed)
    # Threshold-free descriptive ranking. It does not change the frozen threshold.
    n = len(observed)
    auc = sum((alt > null) + 0.5 * (alt == null)
              for _, alt, _ in observed for null, _, _ in observed) / (n * n)
    return false, hit, retention, delta, auc


def main():
    for label, motion, noise in (("receiver noise stress", 0.0, 4.0),
                                 ("ordinary repeat variation", 1.0, 1.0),
                                 ("ground and lift stress", 3.0, 1.0)):
        print(f"\n{label}, motion variation {motion:g}x, receiver noise voltage {noise:g}x")
        for name, listen, tx in ARMS:
            params = listen, tx, motion, noise
            calibration = list(records("budget-info-calibrate", *params))
            test = list(records("budget-info-test", *params))
            for reject in (False, True):
                false, hit, retention, delta, auc = summarize(calibration, test, reject)
                print(f"  {name}; {'detrend + iron' if reject else 'detrend only'}; "
                      f"false {false}/{len(test)}, target {hit}/{len(test)}, "
                      f"retained {retention:.1%}, median score change {delta:+.2f}, AUROC {auc:.3f}")


def blind_comparison():
    # Reuse the same layout seeds as the truth-assisted test, while scoring
    # entire sweeps with no known target position, template or reference pass.
    calibration = list(iter_scenes("budget-info-calibrate"))
    test = list(iter_scenes("budget-info-test"))
    print("\nBlind whole-pass detector at ordinary variation, same layout seeds")
    print("Soil false / iron false / isolated target hits / mixed hits")
    for name, listen, tx in ARMS:
        threshold = cap_threshold(get_scores(calibration, listen, tx, 0))
        scored = get_scores(test, listen, tx, 0)
        print(f"  {name}; {tally(evaluate(scored, threshold))}; "
              f"mixed hits without paired iron call {paired_hits(scored, threshold)}/64")


if __name__ == "__main__":
    main()
    blind_comparison()

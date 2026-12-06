"""Calibrate and compare causal detectors on disjoint synthetic SMF layouts."""

from collections import defaultdict
from dataclasses import dataclass
from itertools import groupby
from math import floor, isfinite
from random import Random
from statistics import median

import candidate
from scenes import FREQUENCIES, SCORE_FROM, iter_scenes


# The recorded results.txt also scores an upstream MDX-1 arm. That source is
# CC BY-NC and is not vendored here, so a fresh run covers the two candidates
# in this repository only.
DETECTORS = {
    "fixed": candidate.replay,
    "tracker": lambda samples: candidate.replay(samples, track=True),
}
KINDS = {"soil", "iron", "target", "mixed"}
NEGATIVE = {"soil", "iron"}
FALSE_PASS_BUDGET = 0.10
MERGE_SECONDS = 0.035
LOCALIZATION_METERS = 0.055
ONSET_WINDOW_SECONDS = 0.12


@dataclass(frozen=True)
class Event:
    onset: float
    peak_time: float
    peak_x: float
    score: float


def load(split, **scene_options):
    scenes = list(iter_scenes(split, **scene_options))
    by_case = defaultdict(list)
    for scene in scenes:
        by_case[scene["case_id"]].append(scene)
        samples = scene["samples"]
        previous = float("-inf")
        for time, x, frame in samples:
            if not previous < time or not isfinite(x) or len(frame) != len(FREQUENCIES):
                raise ValueError("invalid replay frame")
            if any(not isfinite(value.real) or not isfinite(value.imag) for value in frame):
                raise ValueError("invalid phasor")
            previous = time
    for layout in by_case.values():
        if len(layout) != 4 or {scene["kind"] for scene in layout} != KINDS:
            raise ValueError("each layout must contain exactly four scene variants")
        if len({scene["group"] for scene in layout}) != 1:
            raise ValueError("layout strata must match")
        paths = {tuple((time, x) for time, x, _ in scene["samples"]) for scene in layout}
        if len(paths) != 1:
            raise ValueError("paired scene paths must match")
    if not by_case:
        raise ValueError("no scenes")
    return scenes


def score(scenes, detector):
    for scene in scenes:
        samples = scene["samples"]
        scores = detector(samples)
        if len(scores) != len(samples) or any(not isfinite(value) for value, _ in scores):
            raise ValueError("invalid detector output")
        yield scene, [
            (time, x, value)
            for (time, x, _), (value, eligible) in zip(samples, scores)
            if time >= SCORE_FROM and eligible
        ]


def calibrate(scored):
    maxima = [
        max((value for _, _, value in frames), default=0.0)
        for scene, frames in scored
        if scene["kind"] in NEGATIVE
    ]
    descending = sorted(maxima, reverse=True)
    allowed = floor(len(descending) * FALSE_PASS_BUDGET)
    # Strict comparison below the event scorer controls ties at the boundary.
    threshold = descending[allowed]
    return threshold, sum(value > threshold for value in maxima), len(maxima)


def events(frames, threshold):
    merged = []
    last_time = float("-inf")
    for time, x, value in frames:
        if value <= threshold:
            continue
        if time - last_time > MERGE_SECONDS + 1e-9:
            merged.append(Event(time, time, x, value))
        elif value > merged[-1].score:
            merged[-1] = Event(merged[-1].onset, time, x, value)
        last_time = time
    return merged


def evaluate(scored, threshold):
    rows = []
    for scene, frames in scored:
        found = events(frames, threshold)
        target_x = scene["target_x"]
        matches = []
        peak_hit = False
        if target_x is not None:
            path = (sample for sample in scene["samples"] if sample[0] >= SCORE_FROM)
            crossing, _, _ = min(path, key=lambda sample: abs(sample[1] - target_x))
            iron_x = scene.get("iron_x")
            for event in found:
                position_error = abs(event.peak_x - target_x)
                near_target = position_error <= LOCALIZATION_METERS
                nearer_iron = iron_x is not None and abs(event.peak_x - iron_x) <= position_error
                if near_target and not nearer_iron:
                    peak_hit = True
                    if abs(event.onset - crossing) <= ONSET_WINDOW_SECONDS:
                        matches.append(event)
        match = max(matches, key=lambda event: event.score, default=None)
        rows.append({
            "case": scene["case_id"], "group": scene["group"], "kind": scene["kind"],
            "hit": match is not None, "peak_hit": peak_hit,
            "extra": len(found) - int(match is not None),
            "onset_ms": (match.onset - crossing) * 1000 if match else None,
            "range_m": abs(match.peak_x - target_x) if match else None,
        })
    return rows


def fraction(count, total):
    return f"{count}/{total} ({100 * count / total:.1f}%)"


def summarize(rows):
    grouped = {kind: [row for row in rows if row["kind"] == kind] for kind in sorted(KINDS)}
    for kind, members in grouped.items():
        if not members:
            continue
        if kind in NEGATIVE:
            false_passes = sum(row["extra"] > 0 for row in members)
            extra = sum(row["extra"] for row in members)
            print(f"  {kind:6} false passes {fraction(false_passes, len(members))}, false events {extra}")
        else:
            hits = [row for row in members if row["hit"]]
            extra = sum(row["extra"] for row in members)
            peak_hits = sum(row["peak_hit"] for row in members)
            print(f"  {kind:6} localized hits {fraction(len(hits), len(members))}, extra events {extra}, "
                  f"peak-only hits {peak_hits}/{len(members)}")
            if hits:
                latency = median(row["onset_ms"] for row in hits)
                distance = 100 * median(row["range_m"] for row in hits)
                print(f"         median onset relative to crossing {latency:+.1f} ms, peak error {distance:.1f} cm")


def paired_interval(left, right):
    """Stratified paired bootstrap across layouts, conditional on frozen thresholds."""
    left_hits = {row["case"]: row["hit"] for row in left if row["kind"] == "mixed"}
    by_group = defaultdict(list)
    for row in right:
        if row["kind"] == "mixed":
            by_group[row["group"]].append(int(row["hit"]) - int(left_hits[row["case"]]))
    n = len(left_hits)
    delta = sum(sum(values) for values in by_group.values()) / n
    observed = [value for values in by_group.values() for value in values]
    if all(value == observed[0] for value in observed):
        return delta, None, None
    random = Random(85401)
    draws = sorted(
        sum(sum(random.choices(values, k=len(values))) for values in by_group.values()) / n
        for _ in range(4000)
    )
    return delta, draws[100], draws[3899]


def describe_signal_scale(scenes):
    """Measure synthetic components at target crossing before any detector DSP."""
    layouts = defaultdict(dict)
    for scene in scenes:
        layouts[scene["case_id"]][scene["kind"]] = scene["samples"]
    strata = defaultdict(list)
    for scene in scenes:
        if scene["kind"] != "mixed":
            continue
        layout = layouts[scene["case_id"]]
        soil = layout["soil"]
        i = min(range(len(soil)), key=lambda i: abs(soil[i][1] - scene["target_x"]))
        lead = [frame for time, _, frame in soil if time < SCORE_FROM]
        reference = tuple(sum(channel) / len(lead) for channel in zip(*lead))

        def difference(a, b):
            return candidate.length(tuple(x - y for x, y in zip(a, b))) * 1e6

        ground = difference(soil[i][2], reference)
        target = difference(layout["mixed"][i][2], layout["iron"][i][2])
        iron = difference(layout["iron"][i][2], soil[i][2])
        strata[scene["group"]].append((ground, target, iron))
    print("Pre-DSP median component norm at target crossing, in micro-ohms")
    for group, rows in sorted(strata.items()):
        soil, target, iron = (median(values) for values in zip(*rows))
        print(f"  {group}: soil change {soil:.0f}, target {target:.0f}, iron {iron:.0f}")


def run(calibration_split, test_split):
    calibration = load(calibration_split)
    test = load(test_split)
    if {s["case_id"] for s in calibration} & {s["case_id"] for s in test}:
        raise ValueError("layout leak between splits")
    results = {}
    print(f"{test_split}: calibration {len(calibration) // 4} layouts, test {len(test) // 4} layouts")
    print(f"Calibration pooled negative false-pass budget {FALSE_PASS_BUDGET:.0%}")
    describe_signal_scale(test)
    for name, detector in DETECTORS.items():
        threshold, false_count, total = calibrate(score(calibration, detector))
        rows = evaluate(score(test, detector), threshold)
        results[name] = rows
        print(f"\n{name} threshold {threshold:.8g}; calibration false passes {fraction(false_count, total)}")
        summarize(rows)
        for group, records in groupby(sorted(rows, key=lambda row: row["group"]), key=lambda row: row["group"]):
            records = list(records)
            mixed = [row for row in records if row["kind"] == "mixed"]
            negative = [row for row in records if row["kind"] in NEGATIVE]
            print(f"  {group}: mixed {sum(row['hit'] for row in mixed)}/{len(mixed)}, "
                  f"negative false passes {sum(row['extra'] > 0 for row in negative)}/{len(negative)}")
    print("\nPaired mixed-hit differences in percentage points, conditional synthetic 95% intervals")
    for baseline, trial in (("fixed", "tracker"),):
        delta, lower, upper = paired_interval(results[baseline], results[trial])
        interval = (f"[{100 * lower:+.1f}, {100 * upper:+.1f}]" if lower is not None
                    else "(no estimate from identical observed differences)")
        print(f"  {trial} minus {baseline}: {100 * delta:+.1f} {interval}")


if __name__ == "__main__":
    run("calibration", "test")
    print("\nPositive control, independently calibrated")
    run("control-calibration", "control-test")

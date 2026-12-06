"""Compare measured SMF sweeps after aligning in position and sweep direction."""

import argparse
from bisect import bisect_right
from collections import defaultdict
import csv
from dataclasses import dataclass
from itertools import combinations, product
import json
from math import isfinite, sqrt
from pathlib import Path
from statistics import median

from scenes import FREQUENCIES


KINDS = ("soil", "iron", "target", "mixed")
POSITIONS = tuple(i * 0.01 for i in range(-5, 6))
MAX_HEIGHT_DIFFERENCE = 0.005
MAX_POSITION_GAP = 0.03
MAX_TIME_GAP = 0.06
MIN_COMMON_POSITIONS = 7
HEADER = ["time_s", "x_m", "height_m", "valid"] + [
    f"{channel}_{part}_{tone}"
    for tone in FREQUENCIES
    for channel in ("rx", "tx")
    for part in ("re", "im")
]


@dataclass(frozen=True)
class Run:
    kind: str
    direction: str
    positions: tuple
    frames: tuple

    def at(self, x):
        i = bisect_right(self.positions, x) - 1
        if i < 0:
            return None
        x0 = self.positions[i]
        t0, h0, z0 = self.frames[i]
        if abs(x - x0) < 1e-9:
            return (h0, z0) if z0 is not None else None
        if i + 1 == len(self.frames):
            return None
        x1 = self.positions[i + 1]
        t1, h1, z1 = self.frames[i + 1]
        if (z0 is None or z1 is None or x1 - x0 > MAX_POSITION_GAP
                or abs(t1 - t0) > MAX_TIME_GAP):
            return None
        fraction = (x - x0) / (x1 - x0)
        return h0 + fraction * (h1 - h0), tuple(
            a + fraction * (b - a) for a, b in zip(z0, z1)
        )


def finite(value):
    value = float(value)
    if not isfinite(value):
        raise ValueError("nonfinite number")
    return value


def load_run(path, kind, direction, calibration):
    if kind not in KINDS or direction not in ("forward", "reverse"):
        raise ValueError("invalid condition or direction")
    samples = []
    previous_time = float("-inf")
    previous_x = float("-inf")
    with path.open(newline="") as capture:
        reader = csv.reader(capture)
        if next(reader, None) != HEADER:
            raise ValueError(f"{path}: expected CSV header from --header")
        for line, row in enumerate(reader, 2):
            try:
                if len(row) != len(HEADER) or row[3] not in ("0", "1"):
                    raise ValueError("invalid CSV row")
                t, x, height = map(finite, row[:3])
                monotonic_x = x if direction == "forward" else -x
                if t <= previous_time or monotonic_x <= previous_x or height < 0:
                    raise ValueError("time and signed position must increase, height must be nonnegative")
                previous_time, previous_x = t, monotonic_x
                frame = None
                if row[3] == "1":
                    data = tuple(map(finite, row[4:]))
                    frame = []
                    for i, (offset, gain, minimum_tx) in enumerate(calibration):
                        re_rx, im_rx, re_tx, im_tx = data[4 * i:4 * (i + 1)]
                        tx = complex(re_tx, im_tx)
                        if abs(tx) < minimum_tx:
                            raise ValueError(f"tone {FREQUENCIES[i]} TX below minimum; mark frame invalid")
                        frame.append(gain * (complex(re_rx, im_rx) / tx - offset))
                    frame = tuple(frame)
                    if any(not isfinite(abs(value)) for value in frame):
                        raise ValueError("nonfinite calibrated transfer")
                samples.append((x, (t, height, frame)))
            except ValueError as error:
                raise ValueError(f"{path}:{line}: {error}") from error
    if len(samples) < 2:
        raise ValueError(f"{path}: capture needs at least two frames")
    if direction == "reverse":
        samples.reverse()
    positions, frames = zip(*samples)
    return Run(kind, direction, positions, frames)


def unpack_calibration(entries):
    if [entry["frequency_hz"] for entry in entries] != list(FREQUENCIES):
        raise ValueError(f"calibration must list the five tones in order {FREQUENCIES}")
    calibration = []
    for entry in entries:
        gain = complex(*map(finite, entry["gain"]))
        offset = complex(*map(finite, entry["offset_ohm"]))
        minimum_tx = finite(entry["min_tx_a"])
        if gain == 0 or minimum_tx <= 0:
            raise ValueError("gain must be nonzero and min_tx_a must be positive")
        calibration.append((offset, gain, minimum_tx))
    return calibration


def load(path):
    manifest = json.loads(path.read_text())
    calibration = unpack_calibration(manifest["calibration"])
    filenames = set()
    layouts = defaultdict(list)
    for item in manifest["runs"]:
        filename = (path.parent / item["csv"]).resolve()
        if filename in filenames:
            raise ValueError(f"repeated run file {filename}")
        filenames.add(filename)
        layout = item["layout"]
        if not isinstance(layout, str) or not layout:
            raise ValueError("layout must be a nonempty label")
        layouts[layout].append(load_run(filename, item["kind"], item["direction"], calibration))
    if not layouts:
        raise ValueError("manifest has no runs")
    return layouts


def norm_difference(first, second):
    return 1e6 * sqrt(sum(abs(a - b) ** 2 for a, b in zip(first, second)))


def compare(runs, x):
    values = {label: [] for label in KINDS}
    for run in runs:
        value = run.at(x)
        if value is not None:
            values[run.kind].append(value)
    if any(len(values[kind]) < (3 if kind in ("iron", "mixed") else 1) for kind in KINDS):
        return None

    def distances(pairs):
        return [norm_difference(a, b) for (ha, a), (hb, b) in pairs
                if abs(ha - hb) <= MAX_HEIGHT_DIFFERENCE]

    iron_repeat = distances(combinations(values["iron"], 2))
    mixed_repeat = distances(combinations(values["mixed"], 2))
    added_target = distances(product(values["mixed"], values["iron"]))
    isolated = distances(product(values["target"], values["soil"]))
    if min(len(iron_repeat), len(mixed_repeat)) < 3 or len(added_target) < 3 or not isolated:
        return None
    return median(iron_repeat), median(mixed_repeat), median(added_target), median(isolated)


def evaluate(layouts):
    sufficient = True
    for name, runs in sorted(layouts.items()):
        for direction in ("forward", "reverse"):
            subset = [run for run in runs if run.direction == direction]
            rows = [result for x in POSITIONS if (result := compare(subset, x)) is not None]
            label = f"{name} / {direction}"
            if len(rows) < MIN_COMMON_POSITIONS:
                sufficient = False
                print(f"{label}: insufficient coverage ({len(rows)}/{len(POSITIONS)} matched positions)")
                continue
            iron, mixed, delta, isolated = (median(column) for column in zip(*rows))
            spread = max(iron, mixed)
            ratio = f"{delta / spread:.2f}x" if spread else "undefined (zero repeat spread)"
            print(f"{label}: {len(rows)}/{len(POSITIONS)} matched positions")
            print(f"  iron repeat {iron:.2f}, mixed repeat {mixed:.2f}, "
                  f"mixed vs iron {delta:.2f}, target vs soil {isolated:.2f} micro-ohms")
            print(f"  mixed-to-iron difference / larger repeat spread = {ratio}")
    return sufficient


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", nargs="?", type=Path)
    parser.add_argument("--header", action="store_true", help="print the required sample CSV header")
    args = parser.parse_args()
    if args.header:
        print(",".join(HEADER))
        return
    if args.manifest is None:
        parser.error("provide a capture manifest or use --header")
    try:
        sufficient = evaluate(load(args.manifest))
    except (OSError, ValueError, TypeError, KeyError) as error:
        parser.exit(2, f"{error}\n")
    if not sufficient:
        parser.exit(1)


if __name__ == "__main__":
    main()

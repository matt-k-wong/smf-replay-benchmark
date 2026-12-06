"""Spatially registered hybrid replay from measured MIS2019 hobby sweeps."""

import argparse
from collections import defaultdict
from dataclasses import dataclass
from io import BytesIO
from pathlib import Path
from random import Random
from zipfile import ZipFile

import h5py
import numpy as np

from mis2019 import FAST, POSITION_COLUMNS, SLOW, TARGETS, TONES, data_block
from mis_adaptive import BEARING, PERSIST, WARM, observed_features, threshold


GRID = np.arange(-18, 19)
PATH_CM = np.r_[np.full(SLOW + FAST + WARM, -17.), np.linspace(-17, 17, 92), np.full(24, 17.)]
SEPARATIONS = (0, 4, 8, 12)
TOLERANCE_CM = 3.5


@dataclass
class Trace:
    kind: str
    data: np.ndarray


@dataclass
class Layout:
    soil: str
    depth: str
    kind: str
    empty: np.ndarray
    bearing: np.ndarray
    target: np.ndarray
    sham: np.ndarray
    direction: int


def resample(grid, x, z):
    return np.column_stack([np.interp(grid, x, column) for column in z.T])


def register(x, z):
    locations = []
    spectra = []
    for position in GRID:
        values = z[np.abs(x - position) <= 0.6]
        if len(values) >= 3:
            locations.append(position)
            spectra.append(np.median(values.real, axis=0) + 1j * np.median(values.imag, axis=0))
    if (len(locations) < 2 or locations[0] != GRID[0] or locations[-1] != GRID[-1] or
            max(np.diff(locations)) > 4):
        return None
    return resample(GRID, locations, np.asarray(spectra))


def read(archive):
    groups = defaultdict(list)
    discarded = defaultdict(int)
    with ZipFile(archive) as source:
        for member in source.namelist():
            path = Path(member)
            if path.suffix != ".h5":
                continue
            _, soil, depth, kind = path.stem.split("_")
            if kind not in TARGETS | {"Empty", BEARING}:
                continue
            with h5py.File(BytesIO(source.read(member)), "r") as file:
                values = file["data"]
                xyz = data_block(values, "block0", POSITION_COLUMNS)
                phasors = data_block(values, "block1", TONES)
            finite = np.isfinite(xyz[:, 0]) & np.isfinite(phasors).all(axis=1)
            wave = register(xyz[finite, 0], phasors[finite])
            if wave is None:
                discarded[kind] += 1
            else:
                groups[soil, depth].append(Trace(kind, wave))
    return groups, discarded


def source_component(subject, reference):
    # This estimate still contains receiver and ground variation. Subtracting
    # the edge-derived line removes the whole-trace offset and slow slope.
    delta = subject - reference
    left, right = delta[:5].mean(axis=0), delta[-5:].mean(axis=0)
    # Fit the line through the means of the edge bins at x=-16, +16.
    change = (GRID[:, None] + 16) / 32
    delta -= left + change * (right - left)
    smooth = np.abs((delta[:-2] + delta[1:-1] + delta[2:]) / 3)
    middle = np.flatnonzero(np.abs(GRID[1:-1]) <= 8)
    center = GRID[1:-1][middle[np.argmax(np.linalg.norm(smooth[middle], axis=1))]]
    profile = np.column_stack([
        np.interp(GRID + center, GRID, tone, left=0, right=0) for tone in delta.T
    ])
    # Smoothly suppress truncated tails while leaving the center untouched.
    taper = np.clip((12 - np.abs(GRID)) / 4, 0, 1)
    return profile * taper[:, None]


def layouts(groups):
    for index, ((soil, depth), scans) in enumerate(sorted(groups.items())):
        rng = Random(839741 + index * 1597)
        empty = [s.data for s in scans if s.kind == "Empty"]
        bearing = [s.data for s in scans if s.kind == BEARING]
        hobby = [s for s in scans if s.kind in TARGETS]
        if len(empty) < 5 or not bearing or not hobby:
            continue
        for i, subject in enumerate(hobby):
            e, b_ref, t_ref, sh1, sh2 = rng.sample(empty, 5)
            iron = source_component(bearing[i % len(bearing)], b_ref)
            target = source_component(subject.data, t_ref)
            sham = source_component(sh1, sh2)
            yield Layout(soil, depth, subject.kind, e, iron, target, sham, rng.choice((-1, 1)))


def shift(trace, position):
    return np.column_stack([
        np.interp(GRID - position, GRID, column, left=0, right=0) for column in trace.T
    ])


def profile(layout, kind, spacing=0):
    ground = layout.empty.copy()
    if kind in ("bearing", "mixed", "sham"):
        ground += layout.bearing
    if kind in ("target", "mixed"):
        ground += shift(layout.target, spacing)
    if kind == "sham":
        ground += shift(layout.sham, spacing)
    return ground


def prepare(wave, direction):
    x = direction * PATH_CM
    raw = resample(x, GRID, wave)
    _, q, p, _, _, _ = observed_features(raw)
    delay = (FAST + PERSIST - 2) // 2
    first = SLOW + FAST + WARM - 1 - delay
    return x[first:first + len(q)], q, p


def curve(signal, p_floor):
    x, q, p = signal
    return x, q if p_floor is None else q / np.hypot(p_floor, p)


def peaks(curve_data, cut):
    x, values = curve_data
    active = np.flatnonzero(values > cut)
    if not len(active):
        return []
    # Score event peaks so a wide bearing event cannot gain credit by touching
    # the target window on its edge.
    chunks = np.split(active, np.flatnonzero(np.diff(active) > 4) + 1)
    return [x[group[np.argmax(values[group])]] for group in chunks]


def hit(locations, where, bearing_present):
    return any(abs(x - where) <= TOLERANCE_CM and (
               not bearing_present or where == 0 or abs(x - where) < abs(x)) for x in locations)


def report(holdouts, *, ratio=True):
    soils = sorted(holdouts)
    print("\nIn-phase-scaled quadrature" if ratio else "\nQuadrature magnitude control")
    for strict in ((False, True) if ratio else (True,)):
        print("\nThreshold includes ground only" if not strict
              else "\nThreshold includes separate ground, bearing and sham caps")
        totals = defaultdict(lambda: np.zeros(6, dtype=int))
        for soil in soils:
            training = [item for name, cases in holdouts.items() if name != soil for item in cases]
            p_floor = None
            if ratio:
                p_floor = max(1e-9, float(np.median([np.median(t["empty"][2]) for t in training])))

            def pass_max(record, kinds):
                return max(float(curve(record[kind], p_floor)[1].max()) for kind in kinds)

            classes = [("empty",)]
            if strict:
                classes += [("bearing",), tuple(f"sham{d}" for d in SEPARATIONS)]
            cut = max(threshold([pass_max(record, keys) for record in training]) for keys in classes)
            test = holdouts[soil]
            false_empty = sum(bool(peaks(curve(t["empty"], p_floor), cut)) for t in test)
            false_bearing = sum(bool(peaks(curve(t["bearing"], p_floor), cut)) for t in test)
            print(f"  {soil}: {len(test)} layouts, empty false {false_empty}, bearing false {false_bearing}")
            for d in SEPARATIONS:
                raw_hits = paired_hits = sham_hits = sham_calls = isolated = 0
                for item in test:
                    bearing_locs = peaks(curve(item["bearing"], p_floor), cut)
                    mix_locs = peaks(curve(item[f"mixed{d}"], p_floor), cut)
                    sham_locs = peaks(curve(item[f"sham{d}"], p_floor), cut)
                    target_locs = peaks(curve(item[f"target{d}"], p_floor), cut)
                    isolated += hit(target_locs, d, False)
                    raw_hits += hit(mix_locs, d, True)
                    paired_hits += hit(mix_locs, d, True) and not hit(bearing_locs, d, True)
                    sham_hits += hit(sham_locs, d, True) and not hit(bearing_locs, d, True)
                    sham_calls += bool(sham_locs)
                totals[d] += (raw_hits, paired_hits, sham_hits, sham_calls, isolated, len(test))
                print(f"    {d:2} cm: localized {raw_hits}, paired {paired_hits}, "
                      f"paired sham {sham_hits}, any sham call {sham_calls}, isolated {isolated}")
        print("  Combined counts")
        for d, (raw, paired, sham, any_sham, isolated, n) in totals.items():
            print(f"    {d:2} cm: localized {raw}/{n}, paired {paired}/{n}, "
                  f"paired sham {sham}/{n}, any sham call {any_sham}/{n}, isolated {isolated}/{n}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    args = parser.parse_args()
    groups, discarded = read(args.archive)
    holdouts = defaultdict(list)
    for layout in layouts(groups):
        item = {k: prepare(profile(layout, k), layout.direction) for k in ("empty", "bearing")}
        for d in SEPARATIONS:
            for kind in ("mixed", "sham", "target"):
                item[f"{kind}{d}"] = prepare(profile(layout, kind, d), layout.direction)
        holdouts[layout.soil].append(item)
    print(f"{sum(map(len, holdouts.values()))} measured-source hybrid layouts; soil-held-out thresholds")
    print("Scans dropped for X coverage:", dict(sorted(discarded.items())))
    report(holdouts)
    report(holdouts, ratio=False)


if __name__ == "__main__":
    main()

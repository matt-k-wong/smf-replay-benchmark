"""Characterize measured hobby-target and negative sweeps from MIS2019.zip."""

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
from io import BytesIO
from math import floor
from pathlib import Path
from zipfile import ZipFile

import h5py
import numpy as np


TARGETS = {"10Cent", "1Euro", "RingPull"}
CLUTTER = {"Rock1", "Rock2", "WoodM", "WoodS"}
NEGATIVES = {"Empty"} | CLUTTER
COMPACT = {"BallBearing", "BulletL", "BulletM", "Mortar"}
MINIMUM = {"PMA2", "PMA3"}
POSITION_COLUMNS = ("x-position (cm)", "y-position (cm)", "z-position (cm)")
TONES = ("4.77 kHz", "12.40 kHz", "18.12 kHz", "28.61 kHz", "49.59 kHz")
GRID = np.arange(-10, 11, 2)
FAST, SLOW = 20, 300
CAP = 0.10


@dataclass
class Scan:
    soil: str
    depth: str
    kind: str
    length: int
    baseline: float
    raw: float
    quadrature: float
    span: np.ndarray
    peak_x: float
    registered: np.ndarray

    @property
    def group(self):
        return self.soil, self.depth


def causal_residual(phasors, *, aligned=False):
    """Compare current 20 samples against the preceding 300 samples."""
    cumulative = np.vstack((np.zeros((1, phasors.shape[1])), np.cumsum(phasors, axis=0)))
    current = (cumulative[SLOW + FAST:] - cumulative[SLOW:-FAST]) / FAST
    prior = (cumulative[SLOW:-FAST] - cumulative[:-SLOW - FAST]) / SLOW
    residual = current - prior
    phase = prior / np.maximum(np.abs(prior), 1e-12)
    rotated = residual * phase.conj()
    return residual, rotated if aligned else np.imag(rotated)


def registration(x_cm, phasors):
    """Median per position bin. The file's X datum is not a target label."""
    registered = np.full((len(GRID), len(TONES)), np.nan + 1j * np.nan)
    for i, x in enumerate(GRID):
        values = phasors[np.abs(x_cm - x) <= 1]
        if len(values) >= 3:
            registered[i] = np.median(values.real, axis=0) + 1j * np.median(values.imag, axis=0)
    return registered


def data_block(group, name, labels):
    if tuple(value.decode("ascii") for value in group[f"{name}_items"][:]) != labels:
        raise ValueError(f"unexpected HDF5 columns in {name}")
    return group[f"{name}_values"][:]


def summarize(member, soil, depth, kind):
    with h5py.File(BytesIO(member), "r") as file:
        group = file["data"]
        xyz = data_block(group, "block0", POSITION_COLUMNS)
        phasors = data_block(group, "block1", TONES)
    if (len(xyz) != len(phasors) or len(phasors) < FAST + SLOW or
            not np.isfinite(phasors).all()):
        raise ValueError("truncated or invalid scan")
    raw, quadrature = causal_residual(phasors)
    center = SLOW + int(np.argmax(np.linalg.norm(quadrature, axis=1))) + FAST // 2
    return Scan(soil, depth, kind, len(phasors), float(np.median(np.linalg.norm(phasors, axis=1))),
                float(np.linalg.norm(raw, axis=1).max()),
                float(np.linalg.norm(quadrature, axis=1).max()),
                xyz.max(axis=0) - xyz.min(axis=0), float(xyz[min(center, len(xyz) - 1), 0]),
                registration(xyz[:, 0], phasors))


def load(archive):
    scans = []
    inventory = Counter()
    with ZipFile(archive) as source:
        for name in source.namelist():
            member = Path(name)
            if member.suffix != ".h5":
                continue
            _, soil, depth, kind = member.stem.split("_")
            inventory[soil] += 1
            scans.append(summarize(source.read(name), soil, depth, kind))
    return inventory, scans


def registered_variation(group, kinds):
    """Compare empty repeats with object-to-empty at corresponding X bins.

    The median over bins dilutes a target that occupies one part of the track.
    The maximum retains that local difference.
    """
    empty = [scan.registered for scan in group if scan.kind == "Empty"]
    target = [scan.registered for scan in group if scan.kind in kinds]

    def distances(first, second):
        values = [np.linalg.norm(first[i] - second[i])
                  for i in range(len(GRID)) if np.isfinite(first[i]).all()
                  and np.isfinite(second[i]).all()]
        return values if len(values) >= 6 else None

    def collect(pairs):
        rows = [values for a, b in pairs if (values := distances(a, b)) is not None]
        if not rows:
            raise ValueError("not enough common coverage")
        return np.median([np.median(row) for row in rows]), np.median([np.max(row) for row in rows])

    if len(empty) < 2 or not target:
        return None
    repeat_pairs = [(a, b) for i, a in enumerate(empty) for b in empty[i + 1:]]
    object_pairs = [(a, b) for a in target for b in empty]
    try:
        return collect(repeat_pairs), collect(object_pairs)
    except ValueError:
        return None


def frozen_predictions(scans, attribute, holdout, same_soil=False):
    groups = defaultdict(list)
    for scan in scans:
        groups[holdout(scan)].append(scan)
    outcomes = []
    for group, held in sorted(groups.items()):
        negative = sorted((getattr(scan, attribute)
                           for key, members in groups.items()
                           if key != group and (not same_soil or key[0] == group[0])
                           for scan in members if scan.kind in NEGATIVES), reverse=True)
        if not negative:
            raise ValueError(f"no calibration negatives for {group}")
        threshold = negative[floor(len(negative) * CAP)]
        outcomes.extend((scan, getattr(scan, attribute) > threshold) for scan in held)
    return outcomes


def counts(rows, positive):
    kinds = TARGETS if positive else NEGATIVES
    decisions = [value for scan, value in rows if scan.kind in kinds]
    return f"{sum(decisions)}/{len(decisions)}"


def hits(rows, kinds):
    decisions = [value for scan, value in rows if scan.kind in kinds]
    return f"{sum(decisions)}/{len(decisions)}"


def print_spatial(scans, kinds, label):
    groups = defaultdict(list)
    for scan in scans:
        if scan.kind == "Empty" or scan.kind in kinds:
            groups[scan.group].append(scan)
    print(f"\n{label}. Median over dependent pairs of the median and maximum X-bin difference.")
    for (soil, depth), group in sorted(groups.items()):
        contrast = registered_variation(group, kinds)
        if contrast is None:
            print(f"  {soil:6} {depth:5} not enough paired coverage")
            continue
        repeat, observed = contrast
        print(f"  {soil:6} {depth:5} empty median/peak {repeat[0]:.3f}/{repeat[1]:.3f}; "
              f"object median/peak {observed[0]:.3f}/{observed[1]:.3f}; "
              f"peak ratio {observed[1] / repeat[1]:.2f}x")


def report(scans):
    groups = defaultdict(list)
    for scan in scans:
        groups[scan.group].append(scan)
    print("Recorded tones:", ", ".join(TONES))
    print(f"Analyzed {len(scans)} scans across {len(groups)} soil/depth groups; "
          f"median {np.median([s.length for s in scans]):.0f} rows per scan.")
    print("\nEmpty-sweep ferrite-calibrated transimpedance. Each row summarizes individual passes.")
    for soil in sorted({scan.soil for scan in scans}):
        empty = [scan for scan in scans if scan.soil == soil and scan.kind == "Empty"]
        raw = np.array([scan.raw for scan in empty])
        quad = np.array([scan.quadrature for scan in empty])
        span = np.vstack([scan.span for scan in empty])
        print(f"  {soil:6} n={len(empty)}; background median {np.median([s.baseline for s in empty]):.3f}; "
              f"pass residual p50/p90 {np.median(raw):.3f}/{np.quantile(raw, .9):.3f}; "
              f"quadrature p50/p90 {np.median(quad):.3f}/{np.quantile(quad, .9):.3f}; "
              f"median position span x/y/z {np.median(span[:, 0]):.1f}/"
              f"{np.median(span[:, 1]):.1f}/{np.median(span[:, 2]):.1f} cm")
    hobby = [scan for scan in scans if scan.kind in TARGETS | NEGATIVES]
    print_spatial(hobby, TARGETS, "Coins and ring-pulls against empty sweeps")
    print_spatial(scans, COMPACT, "Ball bearings, bullets, and mortars against empty sweeps")
    print_spatial(scans, MINIMUM, "PMA2 and PMA3 against empty sweeps")
    print_spatial(scans, CLUTTER, "Rocks and wood against empty sweeps")
    print("\nX of the maximum quadrature residual across repeats of one label. "
          "Values are median ± median absolute deviation.")
    located = defaultdict(list)
    for scan in scans:
        located[(scan.soil, scan.depth, scan.kind)].append(scan.peak_x)
    for soil in ("Coop", "Rocky", "UnCoop"):
        for depth in ("Flush", "5cm", "10cm"):
            parts = []
            for kind in ("Empty", "10Cent", "1Euro", "RingPull", "BallBearing", "PMA2", "Rock1"):
                xs = located.get((soil, depth, kind))
                if not xs:
                    continue
                values = np.array(xs)
                center = np.median(values)
                parts.append(f"{kind} {center:.0f}±{np.median(np.abs(values - center)):.0f} cm")
            print(f"  {soil:6} {depth:5} " + "; ".join(parts))
    classes = (("coins/ring-pulls", TARGETS), ("ball/bullet/mortar", COMPACT),
               ("PMA2/PMA3", MINIMUM))
    policies = (("one soil/depth group, all other soils", lambda scan: scan.group, False),
                ("one entire soil", lambda scan: scan.soil, False),
                ("one depth, same soil only", lambda scan: scan.group, True))
    for label, holdout, same_soil in policies:
        print(f"\nBlind scan-level presence test, hold out {label}")
        for attribute in ("raw", "quadrature"):
            rows = frozen_predictions(scans, attribute, holdout, same_soil)
            print(f"  {attribute:10} overall false {counts(rows, False)}, "
                  f"coins/ring-pulls {counts(rows, True)}")
            for name, kinds in classes:
                print(f"    {name:18} {hits(rows, kinds)}")
            for soil in sorted({scan.soil for scan in scans}):
                subset = [(scan, call) for scan, call in rows if scan.soil == soil]
                empty = [(scan, call) for scan, call in subset if scan.kind == "Empty"]
                clutter = [(scan, call) for scan, call in subset if scan.kind in CLUTTER]
                print(f"    {soil:6} empty false {hits(empty, {'Empty'})}, "
                      f"rock/wood false {hits(clutter, CLUTTER)}, "
                      f"coins/ring-pulls {hits(subset, TARGETS)}")
            for depth in ("Flush", "5cm", "10cm"):
                subset = [(scan, call) for scan, call in rows if scan.depth == depth]
                print(f"    {depth:6} false {counts(subset, False)}, "
                      f"coins/ring-pulls {counts(subset, True)}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    args = parser.parse_args()
    inventory, scans = load(args.archive)
    print(f"Archive {sum(inventory.values())} HDF5 scans by soil {dict(sorted(inventory.items()))}")
    report(scans)


if __name__ == "__main__":
    main()

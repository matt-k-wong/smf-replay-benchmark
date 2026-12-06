"""Compare causal ground-adaptive five-tone scores on measured hobby-target sweeps."""

import argparse
from collections import defaultdict
from io import BytesIO
from math import floor
from pathlib import Path
from zipfile import ZipFile

import h5py
import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

from mis2019 import CAP, FAST, NEGATIVES, SLOW, TARGETS, TONES, causal_residual, data_block


HISTORY = 90
GUARD = 20
PERSIST = 12
WARM = HISTORY + GUARD
BEARING = "BallBearing"


def observed_features(z):
    residual, rotated = causal_residual(z, aligned=True)
    q = rotated.imag
    amplitude = np.linalg.norm(q, axis=1)
    if len(q) <= WARM:
        raise ValueError("scan too short for the common causal context")
    parallel = np.sqrt(np.maximum(0.0, np.linalg.norm(residual, axis=1)**2 - amplitude**2))
    # Every decision uses the same start and short temporal averaging.
    # The local context ends GUARD frames before the current score.
    def smooth(values):
        return sliding_window_view(values, PERSIST).mean(axis=-1)

    q_context = np.median(sliding_window_view(amplitude, HISTORY), axis=-1)[:len(q)-WARM]
    q_smooth = smooth(amplitude)[WARM-PERSIST+1:]
    p_smooth = smooth(parallel)[WARM-PERSIST+1:]
    coherent = smooth(np.maximum(0.0, -q.sum(axis=1) / np.sqrt(q.shape[1])))[WARM-PERSIST+1:]
    iq = sliding_window_view(rotated, PERSIST, axis=0).mean(axis=-1)[WARM-PERSIST+1:]
    return amplitude[WARM:], q_smooth, p_smooth, coherent, q_context, iq


def extract(archive):
    with ZipFile(archive) as source:
        for member in source.namelist():
            path = Path(member)
            if path.suffix != ".h5":
                continue
            _, soil, depth, kind = path.stem.split("_")
            if kind not in TARGETS | NEGATIVES | {BEARING}:
                continue
            with h5py.File(BytesIO(source.read(member)), "r") as file:
                phasors = data_block(file["data"], "block1", TONES)
            if not np.isfinite(phasors).all():
                raise ValueError(f"{member} contains nonfinite values")
            yield soil, depth, kind, observed_features(phasors)


def pass_score(arrays, mode, q_floor, p_floor):
    raw, q, p, coherent, q_context, _ = arrays
    if mode == "quadrature":
        signal = raw
    elif mode == "persistent quadrature":
        signal = q
    elif mode == "negative coherence":
        signal = coherent
    elif mode == "local adaptation":
        signal = q / np.hypot(q_floor, q_context)
    elif mode == "ground-motion ratio":
        signal = q / np.hypot(p_floor, p)
    elif mode == "adaptive negative coherence":
        signal = coherent / np.hypot(q_floor, q_context)
    else:
        raise ValueError(mode)
    return float(signal.max())


def threshold(values):
    values = sorted(values, reverse=True)
    return values[floor(len(values) * CAP)]


def compare(scans, *, bearing_cap=False):
    hobby_count = sum(scan[2] != BEARING for scan in scans)
    print(f"{hobby_count} hobby/ground scans plus {len(scans)-hobby_count} bearing scans; "
          f"whole-pass maximum after {SLOW + FAST + WARM} samples")
    print("Entire-soil holdout. Separate 10% calibration caps for empty ground and rock/wood.")
    print("Ball bearing has its own 10% calibration cap." if bearing_cap
          else "Ball bearing is an extra negative probe outside the calibration objective.")
    modes = ("quadrature", "persistent quadrature", "negative coherence", "local adaptation",
             "ground-motion ratio", "adaptive negative coherence")
    by_soil = defaultdict(list)
    for scan in scans:
        by_soil[scan[0]].append(scan)
    if bearing_cap:
        modes = ("quadrature", "negative coherence", "ground-motion ratio")
    for mode in modes:
        results = defaultdict(list)
        for soil, test in sorted(by_soil.items()):
            training = [s for name, group in by_soil.items() if name != soil
                        for s in group if s[2] in NEGATIVES or (bearing_cap and s[2] == BEARING)]
            q_floor, p_floor = (max(1e-9, float(np.median([np.median(x[3][i]) for x in training])))
                                for i in (1, 2))
            negatives = [(kind, pass_score(values, mode, q_floor, p_floor))
                         for _, _, kind, values in training]
            cut = max(threshold([v for k, v in negatives if k == "Empty"]),
                      threshold([v for k, v in negatives if k in NEGATIVES - {"Empty"}]))
            if bearing_cap:
                cut = max(cut, threshold([v for k, v in negatives if k == BEARING]))
            results[soil] = [(depth, kind, pass_score(values, mode, q_floor, p_floor) > cut)
                             for _, depth, kind, values in test]
        print(f"\n{mode}")
        for soil, rows in results.items():
            print(f"  {soil:6} empty {count(rows, lambda d,k: k == 'Empty')}, "
                  f"clutter {count(rows, lambda d,k: k in NEGATIVES - {'Empty'})}, "
                  f"objects {count(rows, lambda d,k: k in TARGETS)}, "
                  f"10cm objects {count(rows, lambda d,k: k in TARGETS and d == '10cm')}, "
                  f"bearing {count(rows, lambda d,k: k == BEARING)}")
        complete = [result for rows in results.values() for result in rows]
        print(f"  total  false {count(complete, lambda d,k: k in NEGATIVES)}, "
              f"objects {count(complete, lambda d,k: k in TARGETS)}, "
              f"bearing {count(complete, lambda d,k: k == BEARING)}")


def angular_veto(scans):
    print("\nGround-motion ratio plus bearing spectral veto; hobby objects absent from fitting")
    soils = sorted({s[0] for s in scans})
    for key in ("quadrature shape", "complex shape"):
        aggregate = []
        print(f"  {key}")
        for soil in soils:
            negative = [s for s in scans if s[0] != soil and s[2] in NEGATIVES]
            p_floor = max(1e-9, float(np.median([np.median(x[3][2]) for x in negative])))
            # The winning ratio frame is sought with no target position.
            def read(values):
                _, q, p, _, _, iq = values
                ratios = q / np.hypot(p_floor, p)
                i = int(np.argmax(ratios))
                waveform = iq[i].imag if key == "quadrature shape" else iq[i]
                amplitude = max(1e-12, np.linalg.norm(waveform))
                return ratios[i], waveform / amplitude

            empty = [read(v)[0] for _, _, k, v in negative if k == "Empty"]
            clutter = [read(v)[0] for _, _, k, v in negative if k != "Empty"]
            ground_cut = max(threshold(empty), threshold(clutter))
            bearings = defaultdict(list)
            for s, d, k, v in scans:
                if s != soil and k == BEARING:
                    bearings[s,d].append(read(v))
            fit_rows = [wave for group in bearings.values() for _, wave in group[::2]]
            validation = [wave for group in bearings.values() for _, wave in group[1::2]]
            centroid = np.mean(fit_rows, axis=0)
            centroid /= max(1e-12, np.linalg.norm(centroid))
            # Distance from a unit-bearing direction. Threshold ties are rejected.
            def distinct(wave):
                return 1 - float(np.vdot(centroid, wave).real)

            bearing_cut = threshold([distinct(wave) for wave in validation])
            rows = []
            for s, depth, kind, values in scans:
                if s == soil:
                    amplitude, wave = read(values)
                    rows.append((depth, kind, amplitude > ground_cut and distinct(wave) > bearing_cut))
            aggregate.extend(rows)
            print(f"    {soil:6} ground/clutter {count(rows, lambda d,k: k in NEGATIVES)}, "
                  f"objects {count(rows, lambda d,k: k in TARGETS)}, "
                  f"10cm objects {count(rows, lambda d,k: k in TARGETS and d == '10cm')}, "
                  f"bearing {count(rows, lambda d,k: k == BEARING)}")
        print(f"    total  ground/clutter {count(aggregate, lambda d,k: k in NEGATIVES)}, "
              f"objects {count(aggregate, lambda d,k: k in TARGETS)}, "
              f"bearing {count(aggregate, lambda d,k: k == BEARING)}")


def count(rows, select):
    matched = [value for depth, kind, value in rows if select(depth, kind)]
    return f"{sum(matched)}/{len(matched)}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    args = parser.parse_args()
    scans = list(extract(args.archive))
    compare(scans)
    print()
    compare(scans, bearing_cap=True)
    angular_veto(scans)


if __name__ == "__main__":
    main()

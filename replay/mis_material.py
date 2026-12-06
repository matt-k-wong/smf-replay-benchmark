"""Separate ground-presence scoring from a learned material score."""

import argparse
from collections import defaultdict
from math import log, tanh
from pathlib import Path

import numpy as np

from mis2019 import NEGATIVES, TARGETS
from mis_adaptive import BEARING, count, extract, threshold


def normalize(vector):
    return vector / max(1e-12, np.linalg.norm(vector))


def peak_features(observation, floor, mode):
    _, q, p, _, _, iq = observation
    ratios = q / np.hypot(floor, p)
    i = int(np.argmax(ratios))
    vector = iq[i]
    if mode in ("quadrature", "quadrature and strength"):
        shape = normalize(vector.imag)
    else:
        shape = normalize(np.r_[vector.real, vector.imag])
    if mode == "complex history":
        # Earlier frames only; no retrospective future data in the material feature.
        previous = iq[max(0, i - 8)]
        trend = normalize(np.r_[vector.real - previous.real, vector.imag - previous.imag])
        shape = np.r_[shape, trend]
    if mode == "strength only":
        shape = np.asarray([ratios[i]])
    elif mode == "quadrature and strength":
        shape = np.r_[shape, tanh(log(max(1e-12, ratios[i])))]
    return ratios[i], shape


def fit_ridge(fit_rows):
    """Equal label weights and fixed regularization on unit-normalized inputs."""
    means = {label: np.mean(features, axis=0) for label, features in fit_rows.items()}
    offset = (means[True] + means[False]) / 2
    covariance = np.eye(len(offset)) * 0.04
    for matrix in fit_rows.values():
        centered = matrix - offset
        covariance += 0.5 * np.einsum("ni,nj->ij", centered, centered) / len(centered)
    vector = np.linalg.solve(covariance, means[True] - means[False])
    return lambda feature: float((feature - offset) @ vector)


def evaluate(scans, soil, omitted, mode, *, audit=False):
    negative = [s for s in scans if s[0] != soil and s[2] in NEGATIVES]
    floor = max(1e-9, float(np.median([np.median(s[3][2]) for s in negative])))
    def read(row):
        return peak_features(row[3], floor, mode)

    ground_cut = max(
        threshold([read(s)[0] for s in negative if s[2] == "Empty"]),
        threshold([read(s)[0] for s in negative if s[2] != "Empty"]),
    )
    bearing_groups = defaultdict(list)
    coins = []
    for row in scans:
        name, depth, kind, _ = row
        if name == soil:
            continue
        if kind == BEARING:
            bearing_groups[name, depth].append(read(row))
        elif kind in TARGETS and kind != omitted:
            coins.append(read(row)[1])
    bearing_fit = [f for group in bearing_groups.values() for _, f in group[::2]]
    bearing_cal = [entry for group in bearing_groups.values() for entry in group[1::2]]
    if mode == "strength only":
        classify = lambda shape: float(shape[0])
    else:
        classify = fit_ridge({True: np.asarray(coins), False: np.asarray(bearing_fit)})
    # Match calibration to the combined ground+material decision.
    material_cut = threshold([classify(f) if score > ground_cut else -np.inf
                              for score, f in bearing_cal])
    answers = []
    for row in scans:
        name, depth, kind, _ = row
        if name != soil or (kind in TARGETS and omitted is not None and kind != omitted):
            continue
        strength, shape = read(row)
        answers.append((depth, kind, classify(shape) if strength > ground_cut else -np.inf))
    decisions = [(depth, kind, value > material_cut) for depth, kind, value in answers]
    if audit:
        audit_cut = threshold([value for _, kind, value in answers if kind == BEARING])
        return decisions, [(depth, kind, value > audit_cut) for depth, kind, value in answers]
    return decisions


def summary(rows):
    return (f"ground/clutter {count(rows, lambda d,k: k in NEGATIVES)}, "
            f"objects {count(rows, lambda d,k: k in TARGETS)}, "
            f"10cm objects {count(rows, lambda d,k: d == '10cm' and k in TARGETS)}, "
            f"bearing {count(rows, lambda d,k: k == BEARING)}")


def report(scans):
    soils = sorted({item[0] for item in scans})
    for mode in ("strength only", "quadrature", "complex", "complex history", "quadrature and strength"):
        print(f"\n{mode}")
        full, diagnostic = [], []
        for soil in soils:
            rows, audit = evaluate(scans, soil, None, mode, audit=True)
            print(f"  held-out soil {soil}: {summary(rows)}")
            full.extend(rows)
            diagnostic.extend(audit)
        print(f"  combined soil holdout: {summary(full)}")
        print(f"  descriptive only, matched holdout bearing budget: {summary(diagnostic)}")
        if mode == "strength only":
            continue
        for kind in sorted(TARGETS):
            dropped = [row for soil in soils for row in evaluate(scans, soil, kind, mode)]
            print(f"  held-out soil + target {kind}: {summary(dropped)}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    args = parser.parse_args()
    print("Fixed ground score and separate ridge material decision.")
    print("Bearing classifier fit and threshold use separate sweeps; each soil is held out in full.")
    report(list(extract(args.archive)))


if __name__ == "__main__":
    main()

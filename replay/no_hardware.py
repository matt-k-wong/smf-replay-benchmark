"""Controlled nuisance/target ladder and ground-suppression ablation."""

from functools import partial
from statistics import median

from benchmark import FALSE_PASS_BUDGET, NEGATIVE, calibrate, evaluate, load, score
from candidate import CORNERS, eddy, length, replay, suppress


def report():
    amounts = (0.0, 0.75, 1.0)
    print(f"Same {FALSE_PASS_BUDGET:.0%} negative-pass calibration budget within each ladder condition")
    print("Each row is evaluated on a fresh 48-layout split including held-out rough ground.")
    print("soil  target  cancel  calibration  test false  target hits  mixed hits  mixed peaks  rough mixed")
    for soil, target in ((1.0, 1.0), (0.25, 1.0), (0.0, 1.0), (1.0, 3.0), (0.25, 3.0)):
        calibration = load("calibration", soil_change=soil, target_gain=target)
        test = load("challenge", soil_change=soil, target_gain=target)
        for amount in amounts:
            detector = partial(replay, suppression=amount)
            threshold, cal_false, cal_total = calibrate(score(calibration, detector))
            rows = evaluate(score(test, detector), threshold)
            negatives = [r for r in rows if r["kind"] in NEGATIVE]
            isolated = [r for r in rows if r["kind"] == "target"]
            mixed = [r for r in rows if r["kind"] == "mixed"]
            rough = [r for r in mixed if r["group"] == "rough/held-out"]
            fields = [f"{cal_false}/{cal_total}", f"{sum(r['extra'] > 0 for r in negatives)}/{len(negatives)}",
                      f"{sum(r['hit'] for r in isolated)}/{len(isolated)}",
                      f"{sum(r['hit'] for r in mixed)}/{len(mixed)}",
                      f"{sum(r['peak_hit'] for r in mixed)}/{len(mixed)}",
                      f"{sum(r['hit'] for r in rough)}/{len(rough)}"]
            print(f"{soil:4.2f}  {target:4.1f}    {amount:4.2f}  " + " ".join(f"{value:>10}" for value in fields))
    print("\nDiagnostic with time-varying soil removed and no spectral suppression")
    calibration = list(score(load("calibration", soil_change=0), replay))
    test = list(score(load("challenge", soil_change=0), replay))
    for nuisance in ("soil", "iron"):
        threshold, _, _ = calibrate(item for item in calibration if item[0]["kind"] == nuisance)
        rows = evaluate(test, threshold)
        fails = {kind: sum(row["kind"] == kind and row["extra"] > 0 for row in rows)
                 for kind in NEGATIVE}
        hits = {kind: sum(row["kind"] == kind and row["hit"] for row in rows)
                for kind in ("target", "mixed")}
        print(f"  calibrated on {nuisance} only: soil false {fails['soil']}/48, iron false {fails['iron']}/48, "
              f"target hits {hits['target']}/48, mixed hits {hits['mixed']}/48")

    print("\nTarget amplitude retained across the six single-corner templates before ID")
    for amount in amounts:
        retained = [100 * length(suppress(eddy(corner), amount)) for corner in CORNERS]
        print(f"  cancel {amount:.2f}: min {min(retained):.1f}%, median {median(retained):.1f}%")


if __name__ == "__main__":
    report()

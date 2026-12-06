"""Evaluate two independently fitted iron lobes on fresh paired layouts."""

from functools import partial

import alternate_scenes
from benchmark import calibrate, load, score
from sweep_compare import show
from sweep_model import replay


def main():
    calibration = load("calibration")
    test = load("flank-test")
    alternate = list(alternate_scenes.iter_scenes("flank-test"))
    alternate_calibration = list(alternate_scenes.iter_scenes("calibration"))
    control = load("control-test")
    control_calibration = load("control-calibration")
    detectors = (("single iron atom", replay), ("two iron lobes", partial(replay, model_flanks=True)))
    for name, detector in detectors:
        threshold, false_count, total = calibrate(score(calibration, detector))
        print(f"\n{name}, source threshold {threshold:.5f}, calibration false {false_count}/{total}")
        print("Original generator / fresh test seed")
        show(list(score(test, detector)), threshold)
        print("Alternate generator / transferred threshold")
        alternate_scores = list(score(alternate, detector))
        show(alternate_scores, threshold)
        local, false_count, total = calibrate(score(alternate_calibration, detector))
        print(f"Alternate generator / local threshold {local:.5f}, calibration false {false_count}/{total}")
        show(alternate_scores, local)
        clean, false_count, total = calibrate(score(control_calibration, detector))
        print(f"Clean control / local threshold {clean:.5f}, calibration false {false_count}/{total}")
        show(list(score(control, detector)), clean)


if __name__ == "__main__":
    main()

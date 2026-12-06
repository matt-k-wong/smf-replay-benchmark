"""Compare frame and sequence detection with thresholds transferred across generators."""

import alternate_scenes
from benchmark import calibrate, describe_signal_scale, evaluate, load, score, summarize
from candidate import replay as frame_replay
from sweep_model import replay as sweep_replay


def show(scored, threshold):
    rows = evaluate(scored, threshold)
    summarize(rows)
    by_case = {scene["case_id"]: scene for scene, _ in scored if scene["kind"] == "mixed"}
    iron_at_target = [
        (dict(scene, target_x=by_case[scene["case_id"]]["target_x"]), frames)
        for scene, frames in scored if scene["kind"] == "iron"
    ]
    paired_iron_hits = {row["case"] for row in evaluate(iron_at_target, threshold) if row["hit"]}
    mixed_hits = {row["case"] for row in rows if row["kind"] == "mixed" and row["hit"]}
    print(f"  Mixed hits without a localized call in paired iron-only pass: "
          f"{len(mixed_hits - paired_iron_hits)}/{len(by_case)}")


def main():
    calibration = load("calibration")
    test = load("challenge")
    alternate = list(alternate_scenes.iter_scenes("test"))
    alternate_calibration = list(alternate_scenes.iter_scenes("calibration"))
    print("Alternate generator held-out scales")
    describe_signal_scale(alternate)
    for name, detector in (("per-frame", frame_replay), ("sweep model", sweep_replay)):
        source_threshold, false_count, total = calibrate(score(calibration, detector))
        test_scores = list(score(alternate, detector))
        print(f"\n{name}, source calibration threshold {source_threshold:.5f}, false {false_count}/{total}")
        print("Original generator / held-out layouts")
        show(list(score(test, detector)), source_threshold)
        print("Alternate generator / transferred threshold")
        show(test_scores, source_threshold)
        threshold, false_count, total = calibrate(score(alternate_calibration, detector))
        print(f"Alternate generator / separately calibrated threshold {threshold:.5f}, false {false_count}/{total}")
        show(test_scores, threshold)


if __name__ == "__main__":
    main()

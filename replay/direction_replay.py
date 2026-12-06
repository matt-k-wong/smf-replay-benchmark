"""Test whether a second sweep in the same or opposing direction helps detection."""

from bisect import bisect_left, bisect_right
from statistics import median

import alternate_scenes
import scenes
from benchmark import evaluate, score
from height_replay import subtract_truth
from lift_rejection import detector, fit
from sweep_model import CENTER, WINDOW
from tone_budget import TONES, acquire, cap_threshold, paired_hits, tally


TOLERANCE_METERS = 0.04
LAG_FRAMES = WINDOW - CENTER - 1


def acquire_pass(generator, split, repeat, reverse):
    physical = list(generator(split, repeat=repeat, reverse_scan=reverse))
    truth = {scene["case_id"]: scene["samples"] for scene in physical if scene["kind"] == "soil"}
    observed = list(acquire(physical, TONES, TONES, repeat))
    return observed, truth


def pass_scores(observations, replay, exact_ground):
    observed, truth = observations
    if exact_ground:
        observed = [subtract_truth(scene, truth[scene["case_id"]]) for scene in observed]
    for scene, frames in score(observed, replay):
        # Compensate the known window-center offset in the location estimate.
        # The event's emission time still includes the causal filter delay.
        samples = scene["samples"]
        yield scene, [
            (time, samples[max(0, round(time / scenes.DT) - LAG_FRAMES)][1], value)
            for time, _, value in frames
        ]


def confirmed(previous, current):
    """Keep current positions supported within tolerance on the earlier scan."""
    evidence = sorted((x, value) for _, x, value in previous)
    positions = [x for x, _ in evidence]
    combined = []
    for time, x, value in current:
        start = bisect_left(positions, x - TOLERANCE_METERS)
        stop = bisect_right(positions, x + TOLERANCE_METERS)
        if start < stop:
            earlier = max(v for _, v in evidence[start:stop])
            combined.append((time, x, min(earlier, value)))
    return combined


def combine_passes(first, second):
    by_scene = {(scene["case_id"], scene["kind"]): (scene, frames) for scene, frames in first}
    for scene, frames in second:
        earlier, earlier_frames = by_scene[scene["case_id"], scene["kind"]]
        if (scene["target_x"], scene["iron_x"]) != (earlier["target_x"], earlier["iron_x"]):
            raise ValueError("confirmation passes use different layouts")
        yield scene, confirmed(earlier_frames, frames)


def run_modes(calibration, test):
    modes = (
        ("first sweep alone", 0, False),
        ("second same-direction sweep alone", 1, False),
        ("second opposite-direction sweep alone", 2, False),
        ("same-direction confirmation", 1, True),
        ("opposite-direction confirmation", 2, True),
    )
    for name, i, confirm in modes:
        cal_scores = list(combine_passes(calibration[0], calibration[i])) if confirm else calibration[i]
        test_scores = list(combine_passes(test[0], test[i])) if confirm else test[i]
        threshold = cap_threshold(cal_scores)
        rows = evaluate(test_scores, threshold)
        print(f"  {name}; calibration {tally(evaluate(cal_scores, threshold))}; "
              f"test {tally(rows)}; mixed hits without paired iron call "
              f"{paired_hits(test_scores, threshold)}/{len(test_scores)//4}")


def report(generator, training_split, calibration_split, test_split):
    training, _ = acquire_pass(generator, training_split, 0, False)
    weights, basis = fit([scene for scene in training if scene["kind"] == "soil"])
    replay = detector(weights, basis, amount=0)
    cal, test = (
        [acquire_pass(generator, split, repeat, reverse)
         for repeat, reverse in ((0, False), (1, False), (1, True))]
        for split in (calibration_split, test_split)
    )
    duration = median(scene["samples"][-1][0] for scene in test[1][0] if scene["kind"] == "soil")
    print(f"  Median duration of the second sweep: {duration:.2f} s including lead-in.")
    for exact in (True, False):
        print(" Exact modeled ground removed" if exact else " Full ground restored")
        run_modes(
            [list(pass_scores(observation, replay, exact)) for observation in cal],
            [list(pass_scores(observation, replay, exact)) for observation in test],
        )


def main():
    print("Counts: soil false / iron false / isolated hits / mixed hits")
    print("Dipole scene generator")
    report(alternate_scenes.iter_scenes, "budget-height-fit", "budget-direction-cal", "budget-direction-test")
    print("\nGaussian-envelope scene generator")
    report(scenes.iter_scenes, "height-fit", "direction-cal", "direction-test")


if __name__ == "__main__":
    main()

"""Classical one- versus five-tone comparison at a modeled equal coil-loss budget."""

from functools import lru_cache
from math import exp, floor, pi, sin, sqrt
from random import Random
from statistics import median

from alternate_scenes import iter_scenes
from benchmark import FALSE_PASS_BUDGET, evaluate, score
from candidate import DIG, IRON, dot, unit
from scenes import FREQUENCIES, SCORE_FROM


TONES = tuple(range(len(FREQUENCIES)))
RESISTANCE = tuple(1 + 0.2 * sqrt(f / FREQUENCIES[0]) for f in FREQUENCIES)
LOSS_WATTS = 0.012
PEAK_AMPS = 0.33
CALIBRATION_CAP = FALSE_PASS_BUDGET
RX_NOISE_V = 1.0e-6


def currents(transmit):
    result = tuple(sqrt(LOSS_WATTS / (len(transmit) * RESISTANCE[i])) for i in transmit)
    # Coherent crest-factor upper bound, common to both modes.
    if sqrt(2) * sum(result) > PEAK_AMPS:
        raise ValueError("waveform exceeds the common peak-current bound")
    return dict(zip(transmit, result))


def acquire(scenes, listen, transmit, repeat, *, rx_noise_scale=1.0):
    tx = currents(transmit)
    for serial, scene in enumerate(scenes):
        rng = Random(701621 + repeat * 125399 + 30343 * serial
                     + sum((j + 1) * ord(letter) for j, letter in enumerate(scene["case_id"])))
        burst_tone = rng.choice(TONES)
        burst_phase = rng.uniform(0, 2 * pi)
        burst_center = rng.uniform(0.7, 1.65)
        burst_hz = rng.uniform(3, 17)
        common = 0j
        samples = []
        for time, x, phasors in scene["samples"]:
            common = 0.66 * common + complex(rng.gauss(0, 0.4), rng.gauss(0, 0.4))
            noise = [rx_noise_scale * RX_NOISE_V * (common + complex(rng.gauss(0, 1), rng.gauss(0, 1)))
                     for _ in TONES]
            if scene["group"] == "rough interference":
                phase = 2 * pi * burst_hz * time + burst_phase
                envelope = 1 / (1 + ((time - burst_center) / 0.15) ** 2)
                noise[burst_tone] += 7e-6 * envelope * complex(sin(phase + pi / 2), sin(phase))
            observed = tuple((tx[i] * phasors[i] + noise[i]) / tx[i] for i in listen)
            samples.append((time, x, observed))
        yield dict(scene, samples=samples)


@lru_cache
def templates(listen):
    return tuple(tuple(unit(tuple(atom[i] for i in listen)) for atom in bank)
                 for bank in (DIG, IRON))


def detector(listen):
    dig, iron = templates(listen)

    def replay(samples):
        warm = [z for time, _, z in samples if time < SCORE_FROM]
        reference = tuple(sum(channel) / len(channel) for channel in zip(*warm))
        quiet = max(1e-9, median(sqrt(sum(abs(z - a) ** 2 for z, a in zip(frame, reference)))
                                 for frame in warm))
        high = low = (0j,) * len(listen)
        result = []
        for time, _, frame in samples:
            if time < SCORE_FROM:
                result.append((0.0, False))
                continue
            high = tuple(a + FAST * (z - r - a) for a, r, z in zip(high, reference, frame))
            low = tuple(a + SLOW * (b - a) for a, b in zip(low, high))
            signal = tuple(a - b for a, b in zip(high, low))
            desired = max(0.0, max(dot(atom, signal) for atom in dig))
            ferrous = max(0.0, max(dot(atom, signal) for atom in iron))
            result.append((desired / quiet, desired > ferrous))
        return result

    return replay


FAST = 1 - exp(-0.01 / 0.025)
SLOW = 1 - exp(-0.01 / 0.22)


def cap_threshold(scored, kinds=("soil", "iron")):
    """Tightest shared threshold required to satisfy each negative stratum."""
    thresholds = []
    for kind in kinds:
        peaks = sorted((max((v for _, _, v in frames), default=0.0)
                        for scene, frames in scored if scene["kind"] == kind), reverse=True)
        if not peaks:
            raise ValueError(f"calibration missing {kind} passes")
        thresholds.append(peaks[floor(len(peaks) * CALIBRATION_CAP)])
    return max(thresholds)


def get_scores(scenes, listen, transmit, repeat):
    return list(score(acquire(scenes, listen, transmit, repeat), detector(listen)))


def tally(rows):
    return " ".join(
        f"{sum((row['extra'] > 0 if kind in ('soil', 'iron') else row['hit']) for row in rows if row['kind'] == kind)}"
        f"/{sum(row['kind'] == kind for row in rows)}"
        for kind in ("soil", "iron", "target", "mixed")
    )


def paired_hits(scored, threshold):
    targets = {scene["case_id"]: scene["target_x"] for scene, _ in scored if scene["kind"] == "mixed"}
    iron = [(dict(scene, target_x=targets[scene["case_id"]]), frames)
            for scene, frames in scored if scene["kind"] == "iron"]
    iron_hits = {r["case"] for r in evaluate(iron, threshold) if r["hit"]}
    mixed = [(scene, frames) for scene, frames in scored if scene["kind"] == "mixed"]
    return sum(r["hit"] and r["case"] not in iron_hits for r in evaluate(mixed, threshold))


def main():
    development = list(iter_scenes("budget-develop"))
    calibration = list(iter_scenes("budget-calibrate"))
    test = {gain: [list(iter_scenes("budget-test", repeat=i, target_gain=gain)) for i in (0, 1)]
            for gain in (1.0, 3.0, 6.0)}
    selections = []
    print("Development, class-specific calibration, and test use different layouts.")
    print("Columns for all counts: soil false / iron false / target hits / mixed hits")
    for i, frequency in enumerate(FREQUENCIES):
        single = (i,)
        rows = get_scores(development, single, single, 0)
        trial = evaluate(rows, cap_threshold(rows))
        target, mixed = (sum(r["hit"] for r in trial if r["kind"] == kind) for kind in ("target", "mixed"))
        print(f"development {frequency:5d} Hz   {tally(trial)}")
        selections.append((mixed, target, -i))
    single = (-max(selections)[-1],)
    print(f"Selected {FREQUENCIES[single[0]]} Hz by mixed hits, isolated hits, then lower tone.")
    print(f"Modeled coil loss {LOSS_WATTS:.3f} W, peak-current bound {PEAK_AMPS:.2f} A.")
    for label, listen, transmit in (("A full-power one tone", single, single),
                                    ("B one shared-power channel", single, TONES),
                                    ("C all five shared-power channels", TONES, TONES)):
        cal = get_scores(calibration, listen, transmit, 0)
        threshold = cap_threshold(cal)
        print(f"\n{label}, threshold {threshold:.5f}, calibration {tally(evaluate(cal, threshold))}")
        for gain, runs in test.items():
            run_rows = []
            print(f"  Target amplitude scale {gain:g}x")
            for i, scenes in enumerate(runs):
                scored = get_scores(scenes, listen, transmit, i)
                rows = evaluate(scored, threshold)
                run_rows.extend(rows)
                print(f"    repeat {i + 1} {tally(rows)}; mixed hits without paired iron call "
                      f"{paired_hits(scored, threshold)}/64")
            for group in sorted({r["group"] for r in run_rows}):
                print(f"    {group}: {tally([r for r in run_rows if r['group'] == group])}")


if __name__ == "__main__":
    main()

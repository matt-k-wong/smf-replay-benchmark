"""Independent stress-scene equations for the post-coil SMF interface."""

from cmath import exp as rotate
from math import atan, cos, exp, hypot, log, pi, sin, tanh
from random import Random

from scenes import DT, FREQUENCIES, KINDS, SCORE_FROM


def response(corner):
    return tuple(-1j * f / (corner + 1j * f) for f in FREQUENCIES)


def field(dx, height):
    radius = hypot(dx, height)
    scale = (0.13 / radius) ** 3
    return (3 * dx * height / radius**2 * scale,
            (3 * height**2 / radius**2 - 1) * scale)


def coupling(x, height, object_x, axis):
    """Reciprocal two-leg dipole proxy, with offset TX and RX centers."""
    tx = field(x - object_x - 0.035, height)
    rx = field(x - object_x + 0.035, height)
    ux, uz = axis
    return (ux * tx[0] + uz * tx[1]) * (ux * rx[0] + uz * rx[1])


def object_spectrum(rng, iron):
    angle = rng.uniform(-pi / 2, pi / 2)
    a, b = sin(angle), cos(angle)
    modes = []
    for axis, weight in (((a, b), 1.0), ((b, -a), rng.uniform(0.15, 0.65))):
        corner = exp(rng.uniform(log(1000), log(70000)))
        first, second = response(corner), response(corner * rng.uniform(2.0, 8.0))
        magnetic = rng.uniform(0.2, 1.1) if iron else 0.0
        spectrum = tuple(weight * (magnetic + 0.66 * x + 0.34 * y)
                         for x, y in zip(first, second))
        modes.append((axis, spectrum))
    return modes


def object_frame(x, height, center, modes, amplitude):
    parts = [(coupling(x, height, center, axis), spectrum) for axis, spectrum in modes]
    return tuple(amplitude * sum(gain * spectrum[i] for gain, spectrum in parts)
                 for i in range(len(FREQUENCIES)))


def iter_scenes(split, *, repeat=0, target_gain=1.0, motion_scale=1.0, reverse_scan=False):
    seeds = {"calibration": 128019, "test": 533119, "flank-test": 874817,
             "budget-develop": 673681, "budget-calibrate": 771319, "budget-test": 196807,
             "budget-info-calibrate": 245713, "budget-info-test": 993581,
             "budget-lift-fit": 388499, "budget-lift-cal": 247997, "budget-lift-test": 598193,
             "budget-height-fit": 347489, "budget-height-cal": 693113, "budget-height-test": 567269,
             "budget-direction-cal": 982921, "budget-direction-test": 339821}
    if split not in seeds:
        raise ValueError(f"unknown alternate split {split}")
    rng = Random(seeds[split])
    compare = split.startswith("budget-")
    record_height = split.startswith("budget-height-")
    for layout in range(64 if compare else 48):
        group = ("stable", "lift", "saline patch", "rough interference")[layout % 4]
        direction = rng.choice((-1, 1)) * (-1 if reverse_scan else 1)
        speed = rng.uniform(0.28, 0.70)
        ion_edge = rng.uniform(-0.20, 0.20)
        rock_x = rng.uniform(-0.22, 0.22)
        lift_phase, drift_phase = rng.uniform(0, 2 * pi), rng.uniform(0, 2 * pi)
        iron_x = rng.choice((-1, 1)) * rng.uniform(0.04, 0.14)
        target_depth, iron_depth = rng.uniform(0.095, 0.18), rng.uniform(0.065, 0.13)
        target_amp = exp(rng.uniform(log(0.00005), log(0.00075)))
        iron_amp = exp(rng.uniform(log(0.00012), log(0.0015)))
        target_spectra, iron_spectra = object_spectrum(rng, False), object_spectrum(rng, True)
        iron_half_length = rng.uniform(0.015, 0.042)
        susceptibility = rng.uniform(0.00055, 0.003)
        emi_tone = rng.randrange(len(FREQUENCIES))
        offset_hz = rng.uniform(3, 17)
        emi_time = SCORE_FROM + rng.uniform(0.1, 0.85) / speed
        drift = [rng.uniform(-0.004, 0.004) for _ in FREQUENCIES]
        rho = 0.66
        correlated = 0j
        scenes = {kind: [] for kind in KINDS}
        heights = []

        target_x = 0.0
        traverse_speed = speed
        jitter_phase = 0.0
        if compare:
            geometry = Random(seeds[split] + 87031 * (layout + 1))
            target_x = geometry.uniform(-0.18, 0.18)
            iron_x += target_x
            sweep = Random(seeds[split] + 310091 * (layout + 1) + repeat * 7919)
            speed_factor = sweep.uniform(0.94, 1.06)
            traverse_speed *= speed_factor if motion_scale == 1 else 1 + motion_scale * (speed_factor - 1)
            jitter_phase = sweep.uniform(0, 2 * pi)
            if group == "stable":
                # Sensitivity control at the mild end of the same family.
                susceptibility *= 0.20
                iron_amp *= 0.22
                target_amp *= 1.6

        n = round((SCORE_FROM + 0.82 / speed + 0.15) / DT)
        for i in range(n):
            t = i * DT
            travel = max(0.0, t - SCORE_FROM)
            distance = min(0.82, traverse_speed * (travel + 0.045 * (1 - cos(8 * travel))))
            x = direction * (distance - 0.41)
            height = 0.022 + min(1, distance / 0.09) * (
                (0.015 if group == "lift" else 0.003) * sin(8 * travel + lift_phase)
                + 0.004 * x
            )
            if compare:
                height += min(1.0, distance / 0.12) * 0.0025 * motion_scale * sin(11 * travel + jitter_phase)
                if motion_scale > 1:
                    height = max(0.003, height)
            if record_height:
                heights.append(height)
            coil_factor = (0.075 / (height + 0.053)) ** 1.8
            patch = 1 + 0.17 * cos(12 * x + lift_phase) + 0.15 * tanh((x - ion_edge) / 0.065)
            rock = (1 + ((x - rock_x) / 0.05) ** 2) ** -1
            saline = 0.0008 if group == "saline patch" else 0.000035
            correlated = rho * correlated + complex(rng.gauss(0, 5e-6), rng.gauss(0, 5e-6))
            target = object_frame(x, height + target_depth, target_x, target_spectra, target_amp * target_gain)
            iron1 = object_frame(x, height + iron_depth, iron_x - iron_half_length, iron_spectra, iron_amp)
            iron2 = object_frame(x, height + iron_depth * 1.14, iron_x + iron_half_length, iron_spectra, iron_amp * 0.63)
            soil, iron, coin = [], [], []
            for j, f in enumerate(FREQUENCIES):
                ratio = f / FREQUENCIES[1]
                dispersion = (1 - 0.16 * atan(ratio)) + 1j * 0.17 * ratio / (1 + ratio**2)
                base = coil_factor * (susceptibility * patch * dispersion +
                                      1j * saline * ratio * (1 + 0.6 * tanh((x - ion_edge) / 0.08)))
                if group == "rough interference":
                    base += rock * 0.00024 * complex(0.7 - 0.17 * log(ratio), -0.25 * ratio ** 0.4)
                phase = rotate(1j * drift[j] * sin(1.3 * t + drift_phase))
                emi = 0j
                if j == emi_tone and group == "rough interference":
                    envelope = (1 + ((t - emi_time) / 0.15) ** 2) ** -1
                    emi = 0.00011 * envelope * rotate(2j * pi * offset_hz * t)
                noise = correlated + complex(rng.gauss(0, 9e-6), rng.gauss(0, 9e-6))
                if compare:
                    # The acquisition runner adds RX-domain noise and EMI.
                    soil.append(base * phase)
                else:
                    soil.append(base * phase + emi + noise)
                iron.append((iron1[j] + iron2[j]) * phase)
                coin.append(target[j] * phase)

            for kind in KINDS:
                frame = tuple(
                    s + (a if kind in ("iron", "mixed") else 0) + (b if kind in ("target", "mixed") else 0)
                    for s, a, b in zip(soil, iron, coin)
                )
                scenes[kind].append((t, x, frame))

        for kind in KINDS:
            yield dict(case_id=f"alternate-{split}-{layout:02d}", group=group, kind=kind,
                       samples=scenes[kind], target_x=target_x if kind in ("target", "mixed") else None,
                       iron_x=iron_x if kind in ("iron", "mixed") else None,
                       **({"height_m": tuple(heights)} if record_height else {}))

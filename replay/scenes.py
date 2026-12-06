"""Deterministic post-calibration synthetic SMF sweeps, in transfer ohms."""

from cmath import exp as rotate
from math import exp, log, pi, sin, sqrt
from random import Random


FREQUENCIES = (5120, 10240, 15360, 20480, 40960)
SCORE_FROM = 0.50
DT = 0.01
KINDS = ("soil", "iron", "target", "mixed")


def gaussian(x, center, width):
    return exp(-0.5 * ((x - center) / width) ** 2)


def eddy(frequency, corner):
    w = 1j * frequency / corner
    return w / (1 + w)


def iter_scenes(split, *, soil_change=1.0, target_gain=1.0, repeat=0, reverse_scan=False, target_spectra=()):
    """Yield paired negative and positive variants with identical motion and noise."""
    seeds = ("calibration", "test", "control-calibration", "control-test", "challenge", "flank-test",
             "lift-transfer-cal", "lift-transfer-test",
             "height-fit", "height-cal", "height-test", "direction-cal", "direction-test")
    if split not in seeds:
        raise ValueError(f"unknown split {split}")
    rng = Random(0x534D4600 + seeds.index(split))
    control = split.startswith("control-")
    record_height = split.startswith("height-")
    transfer = record_height or split.startswith(("lift-transfer-", "direction-"))

    for layout in range(24 if control else 48):
        group = ("mild", "mineralized", "saline", "rough")[layout % 4]
        if group == "rough" and (split in ("test", "challenge", "flank-test") or transfer):
            group = "rough/held-out"
        direction = rng.choice((-1, 1)) * (-1 if reverse_scan else 1)
        speed = rng.uniform(0.30, 0.64)
        extent = 0.36
        target_x = 0.0
        side = rng.choice((-1, 1))
        iron_sep = rng.uniform(0.035, 0.085)
        iron_x = side * rng.uniform(0.035, 0.15)
        if transfer:
            target_x = Random(375119 + layout * 9031 + seeds.index(split)).uniform(-0.15, 0.15)
            iron_x += target_x
        iron_width = rng.uniform(0.026, 0.046)
        target_width = rng.uniform(0.032, 0.065)
        target_corner = exp(rng.uniform(log(550), log(55000)))
        iron_corner = exp(rng.uniform(log(5000), log(90000)))
        iron_amp = exp(rng.uniform(log(0.00020), log(0.0024)))
        target_amp = exp(rng.uniform(log(0.000035), log(0.00060)))
        mag = {"mild": 0.001, "mineralized": 0.012, "saline": 0.004}.get(group, 0.009)
        salt = 0.002 if group == "saline" else 0.00010
        slope = rng.uniform(-0.10, 0.14)
        center = rng.uniform(-0.15, 0.15)
        lift = rng.uniform(0.003, 0.033)
        hotrock_x = rng.uniform(-0.21, 0.21)
        hotrock_amp = rng.uniform(0.00009, 0.00045) if group.startswith("rough") else 0
        phase = [rng.uniform(-0.008, 0.008) for _ in FREQUENCIES]
        drift = [rng.uniform(-0.003, 0.003) for _ in FREQUENCIES]
        ratio = [f / FREQUENCIES[1] for f in FREQUENCIES]
        if target_spectra:
            profile = target_spectra[layout % len(target_spectra)]
            if len(profile) != len(FREQUENCIES):
                raise ValueError("measured target profile must match the five replay frequencies")
            reference = tuple(
                -(0.77 * eddy(f, target_corner) + 0.23 * eddy(f, target_corner * 4.4))
                * (1 + 0.035 * log(r)) for f, r in zip(FREQUENCIES, ratio)
            )
            scale = sqrt(sum(abs(z) ** 2 for z in reference) / sum(abs(z) ** 2 for z in profile))
            target_profile = tuple(scale * z for z in profile)
        if control:
            group = "clean-control"
            mag = 0.00015
            salt = 0
            lift = 0
            hotrock_amp = 0
            iron_amp *= 0.15
            target_amp = rng.uniform(0.0004, 0.0012)

        sequences = {kind: [] for kind in KINDS}
        soil_reference = []
        heights = []
        traverse_speed = speed
        lift_error = 0.0
        lift_phase = 0.0
        if repeat:
            motion_rng = Random(53321 + 370421 * (layout + 1) + 5717 * repeat)
            traverse_speed *= motion_rng.uniform(0.94, 1.06)
            lift_error = motion_rng.uniform(0.001, 0.004)
            lift_phase = motion_rng.uniform(0, 2 * pi)
        n = round((SCORE_FROM + 2 * extent / speed + 0.35) / DT)
        for i in range(n):
            t = i * DT
            distance = max(0.0, (t - SCORE_FROM) * traverse_speed)
            x = direction * (min(2 * extent, distance) - extent)
            motion = min(1.0, distance / 0.12)
            height = lift * motion * (1 + sin(2 * pi * x / 0.30))
            if repeat:
                height = max(0.0, height + lift_error * motion * sin(9 * t + lift_phase))
            if record_height:
                heights.append(height)
            height_scale = 1 - height / 0.10
            soil_envelope = height_scale * (1 + 0.45 * gaussian(x, center, 0.22))
            target_envelope = height_scale ** 2 * gaussian(x, target_x, target_width)
            iron_main = gaussian(x, iron_x, iron_width)
            iron_lobe = gaussian(x, iron_x + side * iron_sep, iron_width * 1.15)
            hotrock = hotrock_amp * gaussian(x, hotrock_x, 0.048)

            background, ferrous, desired = [], [], []
            shared_noise = complex(rng.gauss(0, 6e-6), rng.gauss(0, 6e-6))
            for j, frequency in enumerate(FREQUENCIES):
                r = ratio[j]
                log_r = log(r)
                rotation = rotate(1j * (phase[j] + drift[j] * t))
                magnetic = (1 + slope * log_r) + 1j * (0.05 + 0.03 * log_r)
                soil = soil_envelope * (mag * magnetic + 1j * salt * r)
                if group == "rough/held-out":
                    # Soil-only hot rock with a localized dispersive response
                    # absent from calibration. Relative I/Q changes with tone.
                    soil += hotrock * ((0.65 - 0.21 * log_r ** 2) - 0.45j * r ** 0.35)
                else:
                    soil += hotrock * (1 + 0.04j)
                local_noise = complex(rng.gauss(0, 8e-6), rng.gauss(0, 8e-6))
                soil *= rotation
                if i == 0:
                    soil_reference.append(soil)
                if soil_change != 1:
                    soil = soil_reference[j] + soil_change * (soil - soil_reference[j])
                background.append(soil if transfer else soil + shared_noise + local_noise)
                # Extended iron has distinct center and flank spectra.
                ferrous.append(iron_amp * height_scale ** 2 * rotation * (
                    iron_main * (0.75 + 0.05j - 0.5 * eddy(frequency, iron_corner))
                    - 0.58 * iron_lobe * (1.0 - 0.17 * eddy(frequency, iron_corner * 2.2))
                ))
                # Two relaxation components and frequency-dependent coupling
                # keep the target outside the candidate's single-corner family.
                if target_spectra:
                    desired.append(target_amp * target_gain * target_envelope * rotation * target_profile[j])
                else:
                    desired.append(-(target_amp * target_gain) * target_envelope * rotation * (
                        0.77 * eddy(frequency, target_corner)
                        + 0.23 * eddy(frequency, target_corner * 4.4)
                    ) * (1 + 0.035 * log_r))
            for kind in KINDS:
                frame = tuple(
                    soil + (iron if kind in ("iron", "mixed") else 0)
                    + (goal if kind in ("target", "mixed") else 0)
                    for soil, iron, goal in zip(background, ferrous, desired)
                )
                sequences[kind].append((t, x, frame))

        for kind in KINDS:
            yield {
                "case_id": f"{split}-layout-{layout:02d}",
                "group": group,
                "kind": kind,
                "samples": sequences[kind],
                "target_x": target_x if kind in ("target", "mixed") else None,
                "iron_x": iron_x if kind in ("iron", "mixed") else None,
                **({"height_m": tuple(heights)} if record_height else {}),
            }

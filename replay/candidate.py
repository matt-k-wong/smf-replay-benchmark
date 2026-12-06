"""Single-band causal SMF detectors with fixed or conservative ground reference."""

from functools import lru_cache
from math import exp, log, sqrt
from statistics import median

from scenes import FREQUENCIES, SCORE_FROM


def dot(left, right):
    return sum((a.conjugate() * b).real for a, b in zip(left, right))


def length(vector):
    return sqrt(dot(vector, vector))


def unit(vector):
    norm = length(vector)
    return tuple(value / norm for value in vector)


def eddy(corner):
    return unit(tuple(-1j * f / corner / (1 + 1j * f / corner) for f in FREQUENCIES))


MAGNETIC = unit((1.0,) * len(FREQUENCIES))
GROUND = unit((1 + 0.05j,) * len(FREQUENCIES))
salt_raw = tuple(1j * f for f in FREQUENCIES)
salt_parallel = dot(GROUND, salt_raw)
SALT = unit(tuple(value - salt_parallel * basis for value, basis in zip(salt_raw, GROUND)))

slope_raw = tuple(complex(log(f / FREQUENCIES[1])) for f in FREQUENCIES)
slope_ground, slope_salt = dot(slope_raw, GROUND), dot(slope_raw, SALT)
SLOPE = unit(tuple(value - a * slope_ground - b * slope_salt
                   for value, a, b in zip(slope_raw, GROUND, SALT)))


def suppress(vector, amount):
    if amount == 0:
        return vector
    a, b, c = (amount * dot(vector, component) for component in (GROUND, SALT, SLOPE))
    return tuple(z - a * g - b * s - c * l
                 for z, g, s, l in zip(vector, GROUND, SALT, SLOPE))

# Deliberately coarse dictionary. The ratios describe two competing template
# families, not calibrated material probabilities or universal iron spectra.
CORNERS = (550, 1700, 5000, 15000, 45000, 135000)


def templates(ratios):
    return tuple(
        unit(tuple(eddy_value + ratio * magnetic for eddy_value, magnetic in zip(eddy(corner), MAGNETIC)))
        for corner in CORNERS
        for ratio in ratios
    )


DIG = templates((0.0, 0.12))
IRON = templates((0.55, 1.2, 3.0)) + (MAGNETIC,)


@lru_cache(maxsize=3)
def transformed_templates(amount):
    if amount == 0:
        return DIG, IRON
    return tuple(tuple(unit(suppress(t, amount)) for t in bank) for bank in (DIG, IRON))


def replay(samples, track=False, suppression=0.0):
    """Return per-frame (score, eligible) using only current and earlier frames."""
    dig_templates, iron_templates = transformed_templates(suppression)
    warm = [frame for time, _, frame in samples if time < SCORE_FROM]
    assert len(warm) >= 4, "clean warm-up required"
    reference = tuple(
        complex(median(z.real for z in channel), median(z.imag for z in channel))
        for channel in zip(*warm)
    )
    warm_deviations = [length(tuple(a - b for a, b in zip(frame, reference))) for frame in warm]
    quiet_scale = max(median(warm_deviations), 1e-9)
    fast = slow = (0j,) * len(FREQUENCIES)
    ground_offset = (0j,) * len(FREQUENCIES)
    freeze_until = SCORE_FROM
    previous_time = samples[0][0]
    result = []
    for time, _, frame in samples:
        dt = time - previous_time
        previous_time = time
        if time < SCORE_FROM:
            result.append((0.0, False))
            continue
        residual = tuple(z - r - g for z, r, g in zip(frame, reference, ground_offset))
        a_fast = 1 - exp(-dt / 0.025)
        a_slow = 1 - exp(-dt / 0.22)
        fast = tuple(old + a_fast * (z - old) for old, z in zip(fast, residual))
        slow = tuple(old + a_slow * (z - old) for old, z in zip(slow, fast))
        motion = tuple(a - b for a, b in zip(fast, slow))
        features = suppress(motion, suppression)
        dig_fit = max(0.0, max(dot(t, features) for t in dig_templates))
        iron_fit = max(0.0, max(dot(t, features) for t in iron_templates))
        eligible = dig_fit > iron_fit
        result.append((dig_fit / quiet_scale, eligible))

        # Predict from the preceding ground state. Protect large excursions
        # from either template family, including iron the dig policy rejects.
        if length(motion) > 2.5 * quiet_scale:
            freeze_until = time + 0.25
        if track and time >= freeze_until:
            update_scale = 1 - exp(-dt / 0.8)
            cap = quiet_scale * 2.0
            a = max(-cap, min(cap, dot(GROUND, residual)))
            b = max(-cap, min(cap, dot(SALT, residual)))
            ground_offset = tuple(
                old + update_scale * (a * g + b * s)
                for old, g, s in zip(ground_offset, GROUND, SALT)
            )
    return result

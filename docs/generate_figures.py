"""Generate clean, zero-dependency SVG figures for README.md from repo data and replay runs."""

import csv
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPLAY_DIR = ROOT / "replay"
FIGURES_DIR = ROOT / "docs" / "figures"
if str(REPLAY_DIR) not in sys.path:
    sys.path.insert(0, str(REPLAY_DIR))

import benchmark  # noqa: E402
import candidate  # noqa: E402
from scenes import FREQUENCIES, SCORE_FROM  # noqa: E402


def esc(text):
    return (
        str(text)
        .replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
        .replace('"', "&quot;")
    )


def polyline(points, color, width=2.4, dash=""):
    if len(points) < 2:
        return ""
    pts = " ".join(f"{x:.1f},{y:.1f}" for x, y in points)
    dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
    return (
        f'<polyline fill="none" stroke="{color}" stroke-width="{width}"'
        f' stroke-linecap="round" stroke-linejoin="round"{dash_attr} points="{pts}"/>'
    )


def area_polygon(points, baseline_y, color, opacity=0.08):
    if len(points) < 2:
        return ""
    pts = [f"{points[0][0]:.1f},{baseline_y:.1f}"]
    pts.extend(f"{x:.1f},{y:.1f}" for x, y in points)
    pts.append(f"{points[-1][0]:.1f},{baseline_y:.1f}")
    return f'<polygon fill="{color}" fill-opacity="{opacity}" points="{" ".join(pts)}"/>'


def nice_ticks(y_max, count=4):
    raw_step = y_max / count
    mag = 10 ** math.floor(math.log10(max(raw_step, 1e-9)))
    norm = raw_step / mag
    if norm <= 1.0:
        step = 1.0 * mag
    elif norm <= 2.0:
        step = 2.0 * mag
    elif norm <= 2.5:
        step = 2.5 * mag
    elif norm <= 5.0:
        step = 5.0 * mag
    else:
        step = 10.0 * mag
    top = math.ceil(y_max / step) * step
    ticks = []
    v = 0.0
    while v <= top + 1e-9:
        ticks.append(v)
        v += step
    return top, ticks


def base_style():
    return (
        "<style>"
        'text { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Helvetica, Arial, sans-serif; }'
        ".title { font-size: 16px; font-weight: 700; fill: #0f172a; }"
        ".subtitle { font-size: 12px; fill: #64748b; }"
        ".panel-title { font-size: 13px; font-weight: 600; fill: #1e293b; }"
        ".axis { font-size: 11px; fill: #64748b; }"
        ".label { font-size: 10.5px; font-weight: 600; }"
        ".legend { font-size: 11.5px; fill: #334155; }"
        "</style>"
    )


def make_measured_spectra_svg():
    csv_path = ROOT / "data" / "object-spectra.csv"
    by_obj = {}
    with csv_path.open(newline="") as handle:
        for row in csv.DictReader(handle):
            obj = row["object"]
            f_hz = float(row["frequency_hz"])
            re = float(row["eig1_real"]) + float(row["eig2_real"]) + float(row["eig3_real"])
            im = float(row["eig1_imag"]) + float(row["eig2_imag"]) + float(row["eig3_imag"])
            by_obj.setdefault(obj, []).append((f_hz, re, im))

    selected = [
        ("coins/Two_Penny_1971", "2p 1971 (bronze)", "#2563eb"),
        ("coins/Fifty_Pence", "50p (cupronickel)", "#059669"),
        ("coins/Two_Penny", "2p (steel-core)", "#d97706"),
        ("keys/key4", "Key 4 (ferrous)", "#dc2626"),
    ]

    series = []
    for key, label, color in selected:
        pts = sorted(by_obj[key], key=lambda item: item[0])
        scale = max(math.hypot(re, im) for _, re, im in pts)
        norm = [(f, re / scale, im / scale) for f, re, im in pts]
        series.append((label, color, norm))

    W, H = 800, 410
    pad_t, pad_b = 100, 68
    panel_w = 315
    left_x0, right_x0 = 64, 456
    plot_h = H - pad_t - pad_b

    log_min, log_max = math.log10(100.0), math.log10(100000.0)

    def map_x(f_hz, x0):
        return x0 + ((math.log10(f_hz) - log_min) / (log_max - log_min)) * panel_w

    def map_y(val, y_min, y_max):
        return pad_t + (1.0 - (val - y_min) / (y_max - y_min)) * plot_h

    els = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">',
        base_style(),
        f'<rect x="1" y="1" width="{W - 2}" height="{H - 2}" rx="12" fill="#ffffff" stroke="#e2e8f0" stroke-width="1.5"/>',
        '<text x="32" y="34" class="title">Measured Magnetic Polarizability Spectra (119 Hz – 95.4 kHz)</text>',
        '<text x="32" y="54" class="subtitle">Normalized trace of published MPT eigenvalues (data/object-spectra.csv) · Shaded band marks the 5 replay tones (5.12–40.96 kHz)</text>',
    ]

    panels = [
        (left_x0, "In-Phase Component  Re(tr M) / max|tr M|", -1.05, 1.05, [-1.0, -0.5, 0.0, 0.5, 1.0], 1),
        (right_x0, "Quadrature Component  Im(tr M) / max|tr M|", 0.0, 0.65, [0.0, 0.2, 0.4, 0.6], 2),
    ]

    for x0, subtitle, y_min, y_max, y_ticks, col_idx in panels:
        els.append(f'<text x="{x0}" y="{pad_t - 14}" class="panel-title">{esc(subtitle)}</text>')

        # Shaded SMF operating band (5.12 kHz – 40.96 kHz)
        bx1, bx2 = map_x(FREQUENCIES[0], x0), map_x(FREQUENCIES[-1], x0)
        els.append(
            f'<rect x="{bx1:.1f}" y="{pad_t}" width="{bx2 - bx1:.1f}" height="{plot_h}"'
            f' fill="#6366f1" fill-opacity="0.06"/>'
        )
        els.append(
            f'<text x="{(bx1 + bx2) / 2:.1f}" y="{pad_t + 14}" text-anchor="middle"'
            f' class="label" fill="#6366f1" fill-opacity="0.75">5-tone band</text>'
        )

        # Horizontal grid + y labels
        for yt in y_ticks:
            yy = map_y(yt, y_min, y_max)
            is_zero = abs(yt) < 1e-9
            stroke = "#cbd5e1" if is_zero else "#f1f5f9"
            sw = 1.2 if is_zero else 1.0
            els.append(f'<line x1="{x0}" y1="{yy:.1f}" x2="{x0 + panel_w}" y2="{yy:.1f}" stroke="{stroke}" stroke-width="{sw}"/>')
            els.append(f'<text x="{x0 - 10}" y="{yy + 4:.1f}" text-anchor="end" class="axis">{yt:+.1f}</text>')

        # Vertical decade grid + x labels
        for f_tick, lbl in [(100, "100 Hz"), (1000, "1 kHz"), (10000, "10 kHz"), (100000, "100 kHz")]:
            xx = map_x(f_tick, x0)
            els.append(f'<line x1="{xx:.1f}" y1="{pad_t}" x2="{xx:.1f}" y2="{pad_t + plot_h}" stroke="#f1f5f9" stroke-width="1"/>')
            els.append(f'<text x="{xx:.1f}" y="{pad_t + plot_h + 20}" text-anchor="middle" class="axis">{lbl}</text>')

        # Clean L-shaped axes
        els.append(f'<line x1="{x0}" y1="{pad_t}" x2="{x0}" y2="{pad_t + plot_h}" stroke="#cbd5e1" stroke-width="1.2"/>')
        els.append(f'<line x1="{x0}" y1="{pad_t + plot_h}" x2="{x0 + panel_w}" y2="{pad_t + plot_h}" stroke="#cbd5e1" stroke-width="1.2"/>')

        # Curves
        for _, color, norm in series:
            pts = [(map_x(item[0], x0), map_y(item[col_idx], y_min, y_max)) for item in norm]
            els.append(polyline(pts, color, width=2.5))

    # Centered horizontal legend
    lx = 64
    ly = H - 20
    for label, color, _ in series:
        els.append(f'<line x1="{lx}" y1="{ly - 4}" x2="{lx + 20}" y2="{ly - 4}" stroke="{color}" stroke-width="3" stroke-linecap="round"/>')
        els.append(f'<text x="{lx + 27}" y="{ly}" class="legend">{esc(label)}</text>')
        lx += 174

    els.append("</svg>")
    out_path = FIGURES_DIR / "measured-spectra.svg"
    out_path.write_text("\n".join(els) + "\n")
    return out_path


def make_replay_trace_svg():
    cal_ctrl = list(benchmark.score(benchmark.load("control-calibration"), candidate.replay))
    th_ctrl, _, _ = benchmark.calibrate(cal_ctrl)
    test_ctrl = benchmark.load("control-test")

    cal_stress = list(benchmark.score(benchmark.load("calibration"), candidate.replay))
    th_stress, _, _ = benchmark.calibrate(cal_stress)
    test_stress = benchmark.load("test")

    def pick_layout(scenes_list, group_filter, threshold):
        by_case = {}
        for s in scenes_list:
            by_case.setdefault(s["case_id"], {})[s["kind"]] = s
        for layout in by_case.values():
            mixed = layout["mixed"]
            if group_filter and mixed["group"] != group_filter:
                continue
            scored = list(benchmark.score([mixed], candidate.replay))
            ev = benchmark.evaluate(scored, threshold)[0]
            if group_filter == "clean-control" and not ev["hit"]:
                continue
            return layout
        raise RuntimeError(f"no layout found for {group_filter}")

    ctrl_layout = pick_layout(test_ctrl, "clean-control", th_ctrl)
    stress_layout = pick_layout(test_stress, "mineralized", th_stress)

    def full_trace(scene):
        samples = scene["samples"]
        raw_scores = candidate.replay(samples)
        pts = [
            (x * 100.0, value if eligible else 0.0)
            for (t, x, _), (value, eligible) in zip(samples, raw_scores)
            if t >= SCORE_FROM
        ]
        pts.sort(key=lambda item: item[0])
        return pts

    W, H = 800, 410
    pad_t, pad_b = 100, 68
    panel_w = 315
    left_x0, right_x0 = 64, 456
    plot_h = H - pad_t - pad_b

    els = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">',
        base_style(),
        f'<rect x="1" y="1" width="{W - 2}" height="{H - 2}" rx="12" fill="#ffffff" stroke="#e2e8f0" stroke-width="1.5"/>',
        '<text x="32" y="34" class="title">Synthetic 5-Tone Replay: Clean Control vs. Mineralized Stress</text>',
        '<text x="32" y="54" class="subtitle">Fixed-reference detector score across coil position (cm) compared against frozen 10% false-dig thresholds</text>',
    ]

    cases = [
        (left_x0, "Positive Control  (localized target hit)", ctrl_layout, th_ctrl),
        (right_x0, "Mineralized Stress  (below frozen threshold)", stress_layout, th_stress),
    ]

    for x0, subtitle, layout, threshold in cases:
        mixed = layout["mixed"]
        mixed_pts = full_trace(mixed)
        iron_pts = full_trace(layout["iron"])

        raw_max = max(
            max((v for _, v in mixed_pts), default=1.0),
            max((v for _, v in iron_pts), default=1.0),
            threshold,
        ) * 1.12
        y_max, y_ticks = nice_ticks(raw_max, count=4)
        x_min, x_max = -36.0, 36.0

        def mx(x_cm):
            return x0 + ((x_cm - x_min) / (x_max - x_min)) * panel_w

        def my(val):
            return pad_t + (1.0 - val / y_max) * plot_h

        els.append(f'<text x="{x0}" y="{pad_t - 14}" class="panel-title">{esc(subtitle)}</text>')

        # Horizontal grid + y ticks
        for yt in y_ticks:
            yy = my(yt)
            els.append(f'<line x1="{x0}" y1="{yy:.1f}" x2="{x0 + panel_w}" y2="{yy:.1f}" stroke="#f1f5f9" stroke-width="1"/>')
            els.append(f'<text x="{x0 - 10}" y="{yy + 4:.1f}" text-anchor="end" class="axis">{yt:.0f}</text>')

        # Vertical grid + x ticks
        for xt in (-30, -15, 0, 15, 30):
            xx = mx(xt)
            els.append(f'<line x1="{xx:.1f}" y1="{pad_t}" x2="{xx:.1f}" y2="{pad_t + plot_h}" stroke="#f1f5f9" stroke-width="1"/>')
            els.append(f'<text x="{xx:.1f}" y="{pad_t + plot_h + 20}" text-anchor="middle" class="axis">{xt} cm</text>')

        # Target & iron markers with clean top labels
        tx = mx(mixed["target_x"] * 100.0)
        ix = mx(mixed["iron_x"] * 100.0)
        els.append(f'<line x1="{tx:.1f}" y1="{pad_t + 16}" x2="{tx:.1f}" y2="{pad_t + plot_h}" stroke="#059669" stroke-width="1.4" stroke-dasharray="4,3"/>')
        els.append(f'<text x="{tx:.1f}" y="{pad_t + 11}" text-anchor="middle" class="label" fill="#059669">Target</text>')

        els.append(f'<line x1="{ix:.1f}" y1="{pad_t + 16}" x2="{ix:.1f}" y2="{pad_t + plot_h}" stroke="#dc2626" stroke-width="1.4" stroke-dasharray="2,3"/>')
        els.append(f'<text x="{ix:.1f}" y="{pad_t + 11}" text-anchor="middle" class="label" fill="#dc2626">Iron</text>')

        # Frozen threshold line
        ty = my(threshold)
        els.append(f'<line x1="{x0}" y1="{ty:.1f}" x2="{x0 + panel_w}" y2="{ty:.1f}" stroke="#334155" stroke-width="1.4" stroke-dasharray="6,4"/>')
        els.append(f'<text x="{x0 + 6}" y="{ty - 6:.1f}" class="label" fill="#334155">10% threshold = {threshold:.1f}</text>')

        # Clean L-shaped axes
        els.append(f'<line x1="{x0}" y1="{pad_t}" x2="{x0}" y2="{pad_t + plot_h}" stroke="#cbd5e1" stroke-width="1.2"/>')
        els.append(f'<line x1="{x0}" y1="{pad_t + plot_h}" x2="{x0 + panel_w}" y2="{pad_t + plot_h}" stroke="#cbd5e1" stroke-width="1.2"/>')

        # Curves + subtle area fill
        iron_svg = [(mx(x), my(v)) for x, v in iron_pts]
        mixed_svg = [(mx(x), my(v)) for x, v in mixed_pts]
        els.append(area_polygon(mixed_svg, pad_t + plot_h, "#2563eb", opacity=0.08))
        els.append(polyline(iron_svg, "#94a3b8", width=1.8, dash="4,3"))
        els.append(polyline(mixed_svg, "#2563eb", width=2.4))

    # Clean 3-item centered legend
    items = [
        ("Mixed pass (target + iron)", "#2563eb", ""),
        ("Paired iron-only pass", "#94a3b8", "4,3"),
        ("Frozen 10% false-dig threshold", "#334155", "6,4"),
    ]
    lx, ly = 96, H - 20
    for label, color, dash in items:
        dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
        els.append(f'<line x1="{lx}" y1="{ly - 4}" x2="{lx + 20}" y2="{ly - 4}" stroke="{color}" stroke-width="2.6"{dash_attr}/>')
        els.append(f'<text x="{lx + 27}" y="{ly}" class="legend">{esc(label)}</text>')
        lx += 212

    els.append("</svg>")
    out_path = FIGURES_DIR / "replay-trace.svg"
    out_path.write_text("\n".join(els) + "\n")
    return out_path


def main():
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    p1 = make_measured_spectra_svg()
    p2 = make_replay_trace_svg()
    print(f"Wrote {p1.relative_to(ROOT)} and {p2.relative_to(ROOT)}")


if __name__ == "__main__":
    main()

"""Generate zero-dependency SVG figures for README.md from real repo data and replay runs."""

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


def svg_escape(text):
    return (
        str(text)
        .replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
        .replace('"', "&quot;")
    )


def polyline(points, color, width=2.2, dash=""):
    pts = " ".join(f"{x:.1f},{y:.1f}" for x, y in points)
    dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
    return (
        f'<polyline fill="none" stroke="{color}" stroke-width="{width}"'
        f' stroke-linecap="round" stroke-linejoin="round"{dash_attr} points="{pts}"/>'
    )


def make_measured_spectra_svg():
    csv_path = ROOT / "data" / "object-spectra.csv"
    by_obj = {}
    with csv_path.open(newline="") as handle:
        for row in csv.DictReader(handle):
            obj = row["object"]
            f_hz = float(row["frequency_hz"])
            # Sum of the three eigenvalues = trace(M), invariant to column permutation.
            re = float(row["eig1_real"]) + float(row["eig2_real"]) + float(row["eig3_real"])
            im = float(row["eig1_imag"]) + float(row["eig2_imag"]) + float(row["eig3_imag"])
            by_obj.setdefault(obj, []).append((f_hz, re, im))

    selected = [
        ("coins/Two_Penny_1971", "2p 1971 (bronze)", "#2563eb"),
        ("coins/Fifty_Pence", "50p (cupronickel)", "#059669"),
        ("coins/Two_Penny", "2p (steel-core)", "#d97706"),
        ("keys/key4", "Key 4 (ferrous)", "#dc2626"),
    ]

    # Normalize each object by its peak |trace| so shapes compare directly.
    series = []
    for key, label, color in selected:
        pts = sorted(by_obj[key], key=lambda item: item[0])
        scale = max(math.hypot(re, im) for _, re, im in pts)
        norm = [(f, re / scale, im / scale) for f, re, im in pts]
        series.append((label, color, norm))

    W, H = 860, 390
    pad_t, pad_b = 58, 52
    panel_w = 340
    left_x0, right_x0 = 68, 488
    plot_h = H - pad_t - pad_b

    f_min, f_max = 100.0, 100000.0
    log_min, log_max = math.log10(f_min), math.log10(f_max)

    def map_x(f_hz, x0):
        frac = (math.log10(f_hz) - log_min) / (log_max - log_min)
        return x0 + frac * panel_w

    def map_y(val, y_min, y_max):
        frac = (val - y_min) / (y_max - y_min)
        return pad_t + (1.0 - frac) * plot_h

    els = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">',
        '<style>'
        'text { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Helvetica, Arial, sans-serif; }'
        '.title { font-size: 15px; font-weight: 600; fill: #0f172a; }'
        '.sub { font-size: 12px; font-weight: 600; fill: #334155; }'
        '.axis { font-size: 11px; fill: #475569; }'
        '.small { font-size: 10px; fill: #64748b; }'
        '</style>',
        f'<rect x="0" y="0" width="{W}" height="{H}" rx="10" fill="#ffffff" stroke="#e2e8f0"/>',
        '<text x="24" y="28" class="title">Measured Magnetic Polarizability Spectra (Normalized Trace, 119 Hz – 95.4 kHz)</text>',
        '<text x="24" y="45" class="small">Source: data/object-spectra.csv (Elgy et al. 2023, CC BY 4.0) · Vertical ticks mark the 5 replay tones (5.12–40.96 kHz)</text>',
    ]

    panels = [
        (left_x0, "In-phase / Real  Re(tr M) / max|tr M|", -1.05, 1.05, [-1.0, -0.5, 0.0, 0.5, 1.0], 1),
        (right_x0, "Quadrature / Imag  Im(tr M) / max|tr M|", -0.05, 0.85, [0.0, 0.2, 0.4, 0.6, 0.8], 2),
    ]

    for x0, subtitle, y_min, y_max, y_ticks, col_idx in panels:
        els.append(f'<rect x="{x0}" y="{pad_t}" width="{panel_w}" height="{plot_h}" fill="#f8fafc" stroke="#cbd5e1"/>')
        els.append(f'<text x="{x0}" y="{pad_t - 8}" class="sub">{svg_escape(subtitle)}</text>')

        # Horizontal grid + y ticks
        for yt in y_ticks:
            yy = map_y(yt, y_min, y_max)
            stroke = "#94a3b8" if abs(yt) < 1e-9 else "#e2e8f0"
            sw = 1.1 if abs(yt) < 1e-9 else 0.8
            els.append(f'<line x1="{x0}" y1="{yy:.1f}" x2="{x0 + panel_w}" y2="{yy:.1f}" stroke="{stroke}" stroke-width="{sw}"/>')
            els.append(f'<text x="{x0 - 8}" y="{yy + 4:.1f}" text-anchor="end" class="axis">{yt:+.1f}</text>')

        # Decade vertical grid + x ticks
        for f_tick, lbl in [(100, "100 Hz"), (1000, "1 kHz"), (10000, "10 kHz"), (100000, "100 kHz")]:
            xx = map_x(f_tick, x0)
            els.append(f'<line x1="{xx:.1f}" y1="{pad_t}" x2="{xx:.1f}" y2="{pad_t + plot_h}" stroke="#e2e8f0" stroke-width="0.8"/>')
            els.append(f'<text x="{xx:.1f}" y="{pad_t + plot_h + 16}" text-anchor="middle" class="axis">{lbl}</text>')

        # 5 SMF replay tones highlight
        for f_tone in FREQUENCIES:
            xx = map_x(f_tone, x0)
            els.append(f'<line x1="{xx:.1f}" y1="{pad_t}" x2="{xx:.1f}" y2="{pad_t + plot_h}" stroke="#6366f1" stroke-opacity="0.22" stroke-width="1.2" stroke-dasharray="3,3"/>')

        # Curves
        for _, color, norm in series:
            pts = [(map_x(item[0], x0), map_y(item[col_idx], y_min, y_max)) for item in norm]
            els.append(polyline(pts, color, width=2.2))

    # Legend along bottom
    lx = 68
    ly = H - 14
    for label, color, _ in series:
        els.append(f'<line x1="{lx}" y1="{ly - 4}" x2="{lx + 20}" y2="{ly - 4}" stroke="{color}" stroke-width="2.6" stroke-linecap="round"/>')
        els.append(f'<text x="{lx + 26}" y="{ly}" class="axis">{svg_escape(label)}</text>')
        lx += 190

    els.append("</svg>")
    out_path = FIGURES_DIR / "measured-spectra.svg"
    out_path.write_text("\n".join(els) + "\n")
    return out_path


def make_replay_trace_svg():
    # Calibrate on control and stress splits, then pick one representative mixed layout from each.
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
        for cid, layout in by_case.items():
            mixed = layout["mixed"]
            if group_filter and mixed["group"] != group_filter:
                continue
            scored = list(benchmark.score([mixed], candidate.replay))
            ev = benchmark.evaluate(scored, threshold)[0]
            if group_filter == "clean-control" and not ev["hit"]:
                continue
            return layout, scored[0][1]
        raise RuntimeError(f"no layout found for {group_filter}")

    ctrl_layout, ctrl_frames = pick_layout(test_ctrl, "clean-control", th_ctrl)
    stress_layout, stress_frames = pick_layout(test_stress, "mineralized", th_stress)

    W, H = 860, 410
    pad_t, pad_b = 58, 50
    panel_w = 345
    left_x0, right_x0 = 66, 485
    plot_h = H - pad_t - pad_b

    els = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">',
        '<style>'
        'text { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Helvetica, Arial, sans-serif; }'
        '.title { font-size: 15px; font-weight: 600; fill: #0f172a; }'
        '.sub { font-size: 12px; font-weight: 600; fill: #334155; }'
        '.axis { font-size: 11px; fill: #475569; }'
        '.small { font-size: 10px; fill: #64748b; }'
        '</style>',
        f'<rect x="0" y="0" width="{W}" height="{H}" rx="10" fill="#ffffff" stroke="#e2e8f0"/>',
        '<text x="24" y="28" class="title">Synthetic 5-Tone Replay: Clean Control vs. Mineralized Iron-Masking Stress</text>',
        '<text x="24" y="45" class="small">Fixed-reference detector score across coil position x (cm) against frozen 10% false-dig calibration thresholds</text>',
    ]

    cases = [
        (left_x0, "Positive control (localized hit)", ctrl_layout, ctrl_frames, th_ctrl, "#2563eb"),
        (right_x0, "Mineralized stress (below frozen threshold)", stress_layout, stress_frames, th_stress, "#7c3aed"),
    ]

    for x0, subtitle, layout, frames, threshold, score_color in cases:
        mixed = layout["mixed"]
        iron_scored = list(benchmark.score([layout["iron"]], candidate.replay))[0][1]
        xs = [x * 100.0 for _, x, _ in frames]
        vals = [v for _, _, v in frames]
        iron_xs = [x * 100.0 for _, x, _ in iron_scored]
        iron_vals = [v for _, _, v in iron_scored]

        x_min, x_max = -36.0, 36.0
        y_max = max(max(vals, default=1.0), max(iron_vals, default=1.0), threshold) * 1.15
        y_min = 0.0

        def mx(x_cm):
            return x0 + ((x_cm - x_min) / (x_max - x_min)) * panel_w

        def my(val):
            return pad_t + (1.0 - (val - y_min) / (y_max - y_min)) * plot_h

        els.append(f'<rect x="{x0}" y="{pad_t}" width="{panel_w}" height="{plot_h}" fill="#f8fafc" stroke="#cbd5e1"/>')
        els.append(f'<text x="{x0}" y="{pad_t - 8}" class="sub">{svg_escape(subtitle)}</text>')

        # Grid lines
        for frac in (0.0, 0.25, 0.5, 0.75, 1.0):
            yv = y_min + frac * (y_max - y_min)
            yy = my(yv)
            els.append(f'<line x1="{x0}" y1="{yy:.1f}" x2="{x0 + panel_w}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-width="0.8"/>')
            els.append(f'<text x="{x0 - 8}" y="{yy + 4:.1f}" text-anchor="end" class="axis">{yv:.0f}</text>')

        for xt in (-30, -15, 0, 15, 30):
            xx = mx(xt)
            els.append(f'<line x1="{xx:.1f}" y1="{pad_t}" x2="{xx:.1f}" y2="{pad_t + plot_h}" stroke="#e2e8f0" stroke-width="0.8"/>')
            els.append(f'<text x="{xx:.1f}" y="{pad_t + plot_h + 16}" text-anchor="middle" class="axis">{xt} cm</text>')

        # Target and iron vertical markers
        tx = mx(mixed["target_x"] * 100.0)
        ix = mx(mixed["iron_x"] * 100.0)
        els.append(f'<line x1="{tx:.1f}" y1="{pad_t}" x2="{tx:.1f}" y2="{pad_t + plot_h}" stroke="#059669" stroke-width="1.5" stroke-dasharray="4,3"/>')
        els.append(f'<line x1="{ix:.1f}" y1="{pad_t}" x2="{ix:.1f}" y2="{pad_t + plot_h}" stroke="#dc2626" stroke-width="1.5" stroke-dasharray="2,3"/>')

        # Frozen threshold line
        ty = my(threshold)
        els.append(f'<line x1="{x0}" y1="{ty:.1f}" x2="{x0 + panel_w}" y2="{ty:.1f}" stroke="#0f172a" stroke-width="1.4" stroke-dasharray="6,4"/>')
        els.append(f'<text x="{x0 + panel_w - 4}" y="{ty - 5:.1f}" text-anchor="end" class="small">Threshold = {threshold:.1f}</text>')

        # Paired iron-only and mixed traces
        els.append(polyline(list(zip((mx(x) for x in iron_xs), (my(v) for v in iron_vals))), "#94a3b8", width=1.8, dash="4,3"))
        els.append(polyline(list(zip((mx(x) for x in xs), (my(v) for v in vals))), score_color, width=2.4))

    # Legend
    items = [
        ("Mixed pass (target + iron)", "#2563eb", ""),
        ("Paired iron-only pass", "#94a3b8", "4,3"),
        ("Target x", "#059669", "4,3"),
        ("Iron x", "#dc2626", "2,3"),
        ("Frozen 10% threshold", "#0f172a", "6,4"),
    ]
    lx, ly = 66, H - 14
    for label, color, dash in items:
        dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
        els.append(f'<line x1="{lx}" y1="{ly - 4}" x2="{lx + 18}" y2="{ly - 4}" stroke="{color}" stroke-width="2.2"{dash_attr}/>')
        els.append(f'<text x="{lx + 24}" y="{ly}" class="axis">{svg_escape(label)}</text>')
        lx += 162 if len(label) > 15 else 110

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

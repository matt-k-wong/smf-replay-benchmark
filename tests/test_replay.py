"""Zero-dependency unit tests for the SMF replay harness and dataset integrity."""

import csv
import hashlib
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPLAY_DIR = ROOT / "replay"
if str(REPLAY_DIR) not in sys.path:
    sys.path.insert(0, str(REPLAY_DIR))

import benchmark  # noqa: E402
import candidate  # noqa: E402
import scenes  # noqa: E402


EXPECTED_CSV_SHA256 = (
    "fe92f277bc603a833dd17336c42088657a7cc63f6902a311d10d8ed8ab03d62b"
)


class TestSceneGenerator(unittest.TestCase):
    def test_determinism(self):
        first = list(scenes.iter_scenes("control-test"))
        second = list(scenes.iter_scenes("control-test"))
        self.assertEqual(len(first), len(second))
        self.assertEqual(first[0]["samples"], second[0]["samples"])
        self.assertEqual(first[-1]["samples"], second[-1]["samples"])

    def test_quartet_additivity_and_matched_paths(self):
        loaded = benchmark.load("test")
        by_case = {}
        for scene in loaded:
            by_case.setdefault(scene["case_id"], {})[scene["kind"]] = scene

        self.assertEqual(len(by_case), 48)
        for layout in by_case.values():
            soil = layout["soil"]["samples"]
            iron = layout["iron"]["samples"]
            target = layout["target"]["samples"]
            mixed = layout["mixed"]["samples"]
            self.assertEqual(len(soil), len(iron))
            self.assertEqual(len(soil), len(target))
            self.assertEqual(len(soil), len(mixed))
            for s_row, i_row, t_row, m_row in zip(soil, iron, target, mixed):
                self.assertEqual(s_row[:2], i_row[:2])
                self.assertEqual(s_row[:2], t_row[:2])
                self.assertEqual(s_row[:2], m_row[:2])
                for s_z, i_z, t_z, m_z in zip(s_row[2], i_row[2], t_row[2], m_row[2]):
                    residual = (m_z - i_z) - (t_z - s_z)
                    self.assertLess(abs(residual), 1e-12)


class TestDetectorCausality(unittest.TestCase):
    def test_causal_prefix_invariance(self):
        sample_scene = next(
            s for s in scenes.iter_scenes("test") if s["kind"] == "mixed"
        )
        full_samples = sample_scene["samples"]
        cut = len(full_samples) // 2

        for track in (False, True):
            full_out = candidate.replay(full_samples, track=track)
            prefix_out = candidate.replay(full_samples[:cut], track=track)
            self.assertEqual(len(prefix_out), cut)
            for (v_full, e_full), (v_pref, e_pref) in zip(
                full_out[:cut], prefix_out
            ):
                self.assertEqual(e_full, e_pref)
                self.assertAlmostEqual(v_full, v_pref, places=12)


class TestScoringRules(unittest.TestCase):
    def test_event_merging_and_strict_threshold_ties(self):
        frames = [
            (1.00, 0.00, 5.0),   # exact tie with threshold -> excluded
            (1.01, 0.01, 6.0),   # starts event 1
            (1.03, 0.02, 9.0),   # within 35 ms -> merges and updates peak
            (1.10, 0.10, 7.0),   # > 35 ms gap -> starts event 2
        ]
        found = benchmark.events(frames, threshold=5.0)
        self.assertEqual(len(found), 2)
        self.assertAlmostEqual(found[0].onset, 1.01)
        self.assertAlmostEqual(found[0].peak_time, 1.03)
        self.assertAlmostEqual(found[0].peak_x, 0.02)
        self.assertAlmostEqual(found[0].score, 9.0)
        self.assertAlmostEqual(found[1].onset, 1.10)

    def test_iron_exclusion_and_onset_window(self):
        samples = [
            (0.50 + 0.01 * i, -0.10 + 0.01 * i, (0j,) * 5)
            for i in range(40)
        ]
        # Target at x = 0.00 (crossed at t = 0.60), iron at x = 0.04.
        scene = {
            "case_id": "synthetic-check",
            "group": "unit",
            "kind": "mixed",
            "target_x": 0.00,
            "iron_x": 0.04,
            "samples": samples,
        }
        # Peak at x = 0.03 is within 5.5 cm of target, but closer to iron (0.01 vs 0.03).
        near_iron = benchmark.evaluate([(scene, [(0.60, 0.03, 10.0)])], threshold=5.0)
        self.assertFalse(near_iron[0]["hit"])
        self.assertFalse(near_iron[0]["peak_hit"])

        # Peak at x = 0.00 with onset 200 ms late -> peak_hit True, localized hit False.
        late_onset = benchmark.evaluate([(scene, [(0.80, 0.00, 10.0)])], threshold=5.0)
        self.assertTrue(late_onset[0]["peak_hit"])
        self.assertFalse(late_onset[0]["hit"])

        # Peak at x = 0.00 with onset within 120 ms -> both True.
        on_time = benchmark.evaluate([(scene, [(0.65, 0.00, 10.0)])], threshold=5.0)
        self.assertTrue(on_time[0]["peak_hit"])
        self.assertTrue(on_time[0]["hit"])


class TestEndToEndControlAndData(unittest.TestCase):
    def test_positive_control_reproducibility(self):
        cal_scenes = benchmark.load("control-calibration")
        test_scenes = benchmark.load("control-test")
        cal_scored = list(benchmark.score(cal_scenes, candidate.replay))
        threshold, cal_false, cal_total = benchmark.calibrate(cal_scored)
        self.assertLessEqual(cal_false / cal_total, benchmark.FALSE_PASS_BUDGET)

        test_scored = list(benchmark.score(test_scenes, candidate.replay))
        rows = benchmark.evaluate(test_scored, threshold)
        mixed = [r for r in rows if r["kind"] == "mixed"]
        self.assertEqual(sum(r["hit"] for r in mixed), 10)
        self.assertEqual(sum(r["peak_hit"] for r in mixed), 24)

    def test_measured_spectra_csv_integrity(self):
        csv_path = ROOT / "data" / "object-spectra.csv"
        digest = hashlib.sha256(csv_path.read_bytes()).hexdigest()
        self.assertEqual(digest, EXPECTED_CSV_SHA256)

        with csv_path.open(newline="") as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(len(rows), 16 * 28)
        objects = {row["object"] for row in rows}
        self.assertEqual(len(objects), 16)


if __name__ == "__main__":
    unittest.main()

"""Regression tests for the offline Karman summary verifier."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]


class SummaryCLI(unittest.TestCase):
    def test_documented_command_uses_the_generated_summary(self):
        for name in ('README.md', 'docs/SCENARIOS.md'):
            with self.subTest(document=name), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                result_dir = root / 'output/karman'
                result_dir.mkdir(parents=True)
                (result_dir / 'karman_summary.json').write_text(json.dumps({
                    'aerodynamics': {'strouhal_number': .1647, 'shedding_frequency': .03},
                }), encoding='utf-8')
                doc = (ROOT / name).read_text(encoding='utf-8')
                command, = [line for line in doc.splitlines() if line.startswith('python3 scripts/verify_strouhal.py ')]
                run = subprocess.run(
                    [sys.executable, ROOT / 'scripts/verify_strouhal.py', *command.split()[2:]],
                    cwd=root, capture_output=True, text=True,
                )
                self.assertEqual(run.returncode, 0, run.stdout + run.stderr)
                self.assertIn('Verdict:                    PASSED', run.stdout)

    def test_verification_rejects_out_of_range_or_nonfinite_values(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'karman_summary.json'
            for st, options, message in (
                (.1647, ['--re', '46'], '47 < Re < 180'),
                (.1647, ['--re', '200'], '47 < Re < 180'),
                (.1647, ['--tolerance', 'inf'], 'finite nonnegative'),
                (float('nan'), [], 'finite positive'),
            ):
                with self.subTest(st=st, options=options):
                    path.write_text(json.dumps({'aerodynamics': {
                        'strouhal_number': st, 'shedding_frequency': .03,
                    }}), encoding='utf-8')
                    run = subprocess.run(
                        [sys.executable, ROOT / 'scripts/verify_strouhal.py', path, *options],
                        capture_output=True, text=True,
                    )
                    self.assertNotEqual(run.returncode, 0, run.stdout + run.stderr)
                    self.assertIn(message, run.stderr)

    def test_summary_requires_an_observed_positive_frequency(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'summary.json'
            for frequency in ({}, {'shedding_frequency': 0}, {'shedding_frequency': -0.03}):
                with self.subTest(frequency=frequency):
                    path.write_text(json.dumps({'aerodynamics': {
                        'strouhal_number': .1647, **frequency,
                    }}), encoding='utf-8')
                    run = subprocess.run(
                        [sys.executable, ROOT / 'scripts/verify_strouhal.py', path],
                        capture_output=True, text=True,
                    )
                    self.assertEqual(run.returncode, 1, run.stdout + run.stderr)
                    self.assertIn('finite and positive', run.stderr)
                    self.assertNotIn('Verdict:', run.stdout)

    def test_summary_rejects_boolean_frequency_instead_of_reporting_a_pass(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'summary.json'
            path.write_text(json.dumps({'aerodynamics': {
                'strouhal_number': .1647, 'shedding_frequency': True,
            }}), encoding='utf-8')
            run = subprocess.run(
                [sys.executable, ROOT / 'scripts/verify_strouhal.py', path],
                capture_output=True, text=True,
            )
            self.assertEqual(run.returncode, 1, run.stdout + run.stderr)
            self.assertIn('finite and positive', run.stderr)
            self.assertNotIn('Verdict:', run.stdout)

    def test_unrepresentable_json_integer_is_reported_as_bad_input(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'summary.json'
            for field in ('strouhal_number', 'shedding_frequency'):
                with self.subTest(field=field):
                    aero = {'strouhal_number': .1647, 'shedding_frequency': .03}
                    aero[field] = 10 ** 400
                    path.write_text(json.dumps({'aerodynamics': aero}), encoding='utf-8')
                    run = subprocess.run(
                        [sys.executable, ROOT / 'scripts/verify_strouhal.py', path],
                        capture_output=True, text=True,
                    )
                    self.assertEqual(run.returncode, 1)
                    self.assertIn('Cannot verify summary:', run.stderr)
                    self.assertNotIn('Traceback', run.stderr)
                    self.assertNotIn('Verdict:', run.stdout)


if __name__ == '__main__':
    unittest.main()

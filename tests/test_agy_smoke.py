import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SCRIPT = Path(__file__).resolve().parents[1] / 'assets' / 'agy' / 'check_runtimes.py'


class SmokeTests(unittest.TestCase):
    def test_invalid_matlab_override_identifies_variable(self):
        result = self.run_smoke(TOGGLE_MATLAB='not-an-absolute-path')
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('TOGGLE_MATLAB must be an absolute executable path', result.stderr)

    def test_invalid_rscript_override_identifies_variable(self):
        result = self.run_smoke(TOGGLE_RSCRIPT='not-an-absolute-path')
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('TOGGLE_RSCRIPT must be an absolute executable path', result.stderr)

    @unittest.skipUnless(os.getenv('TOGGLE_TEST_REAL') == '1', 'requires licensed MATLAB and R')
    def test_python_matlab_r_exchange_csv(self):
        result = self.run_smoke()
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn('PASS: Python -> MATLAB -> R -> Python (mean = 4)', result.stdout)

    def run_smoke(self, **overrides):
        with tempfile.TemporaryDirectory(prefix='TOGGLE test with spaces ') as directory:
            return subprocess.run(
                [sys.executable, str(SCRIPT)], cwd=directory,
                env={**os.environ, **overrides}, capture_output=True, text=True, timeout=200,
            )


if __name__ == '__main__':
    unittest.main()

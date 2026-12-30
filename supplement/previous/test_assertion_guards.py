"""Run from the directory containing quartic881-review/ and the supplement."""

import os
from pathlib import Path
import subprocess
import sys
import unittest


class AssertionGuards(unittest.TestCase):
    def check_optimized(self, script):
        self.assertTrue(script.is_file(), f"Missing {script}. Check the extraction layout.")
        for mode in ("-O", "-OO", "PYTHONOPTIMIZE=1", "PYTHONOPTIMIZE=2"):
            with self.subTest(script=script.name, mode=mode):
                env = os.environ.copy()
                env.pop("PYTHONOPTIMIZE", None)
                args = [sys.executable, "-B"]
                if mode.startswith("-"):
                    args.append(mode)
                else:
                    env["PYTHONOPTIMIZE"] = mode.split("=")[1]
                result = subprocess.run(
                    [*args, str(script)], env=env, capture_output=True, text=True, timeout=30
                )
                self.assertNotEqual(result.returncode, 0, "Optimized run reported success")
                self.assertEqual(result.stdout, "", "Calculation started before the guard")
                self.assertIn("RuntimeError: Assertions required.", result.stderr)

    def test_images(self):
        self.check_optimized(Path("quartic881-review/checks/images.py"))

    def test_independent(self):
        self.check_optimized(Path(__file__).with_name("independent.py"))


if __name__ == "__main__":
    unittest.main(verbosity=2)

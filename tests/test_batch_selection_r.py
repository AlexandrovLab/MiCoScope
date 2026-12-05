"""Runs tests/test_defaults_and_selection.R (batch-correction selection rules, incl. review R03) from the
Python suite, so it is not skipped silently. Needs an Rscript with readr, dplyr and tibble: set
CMP_TEST_R_RSCRIPT, or a built conda env under .conda_cache/ or $NXF_CONDA_CACHEDIR is used.
"""
import glob
import os
import subprocess
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def _rscript():
    if os.environ.get("CMP_TEST_R_RSCRIPT"):
        return os.environ["CMP_TEST_R_RSCRIPT"]
    roots = [ROOT / ".conda_cache"] + ([Path(os.environ["NXF_CONDA_CACHEDIR"])] if os.environ.get("NXF_CONDA_CACHEDIR") else [])
    for root in roots:
        for env in sorted(glob.glob(str(root / "env-*"))):
            lib = Path(env) / "lib" / "R" / "library"
            if all((lib / p).is_dir() for p in ("readr", "dplyr", "tibble")) and (Path(env) / "bin" / "Rscript").exists():
                return str(Path(env) / "bin" / "Rscript")
    return None


@unittest.skipUnless(_rscript(), "no R env with readr/dplyr/tibble (set CMP_TEST_R_RSCRIPT)")
class BatchSelectionRules(unittest.TestCase):
    def test_r_suite_passes(self):
        with tempfile.TemporaryDirectory() as out:
            r = subprocess.run([_rscript(), str(ROOT / "tests" / "test_defaults_and_selection.R"), str(ROOT), out],
                               capture_output=True, text=True, timeout=900,
                               env={"PATH": "/usr/bin:/bin", "HOME": os.environ.get("HOME", "/tmp")})
        self.assertEqual(r.returncode, 0, r.stdout[-3000:] + r.stderr[-3000:])
        self.assertIn("SUMMARY", r.stdout)
        for name in ("R03 missing baseline p is not evaluable", "R03 negative candidate R2 never wins",
                     "R03 baseline gate re-assessed after the mode change", "R03 the metric used is recorded"):
            self.assertIn(f"PASS {name}", r.stdout)

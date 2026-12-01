"""Task scripts run under bash -euo pipefail, and HUMAnN outputs are checked (review T06).

Nextflow's default shell is bash -ue: a failing command stops the task, but a failure inside a pipe
does not (`a | b` returns b's status). nextflow.config sets the shell for every process. The HUMAnN
case Ludmil described (a profiler writes all its outputs and exits 9; a later rm succeeds) and a
zero exit with a missing or headerless table must both fail the task. Synthetic only.
"""
import os
import re
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
NF_ENV = Path(os.environ.get("NF_ENV", "/nonexistent"))
NEXTFLOW = os.environ.get("NEXTFLOW") or shutil.which("nextflow") or (
    str(NF_ENV / "bin" / "nextflow") if (NF_ENV / "bin" / "nextflow").exists() else None)
SHELL = ["/bin/bash", "-euo", "pipefail"]


def configured_shell():
    text = (ROOT / "nextflow.config").read_text()
    m = re.search(r"^\s*shell\s*=\s*\[([^\]]*)\]", text, re.M)
    return [x.strip().strip("'\"") for x in m.group(1).split(",")] if m else None


def humann_check_snippet():
    """The output check from Modules/humann3.nf, with Nextflow's \\$ escapes undone."""
    text = (ROOT / "Modules" / "humann3.nf").read_text()
    m = re.search(r"(    for f in \"\\\$out1\".*?\n    done\n)", text, re.S)
    assert m, "HUMAnN output check not found in Modules/humann3.nf"
    return m.group(1).replace("\\$", "$")


class ShellContract(unittest.TestCase):
    def test_every_process_uses_bash_euo_pipefail(self):
        self.assertEqual(configured_shell(), SHELL)

    def test_the_flags_catch_a_failure_inside_a_pipe(self):
        r = subprocess.run(SHELL + ["-c", "false | true; echo reached"], capture_output=True, text=True)
        self.assertNotEqual(r.returncode, 0)
        self.assertNotIn("reached", r.stdout)
        ue = subprocess.run(["/bin/bash", "-ue", "-c", "false | true; echo reached"],
                            capture_output=True, text=True)
        self.assertEqual(ue.returncode, 0, "the old default would have carried on")

    def _humann(self, stub_exit, write=("genefamilies", "pathabundance", "pathcoverage"), header=True):
        with tempfile.TemporaryDirectory() as d:
            stub = Path(d) / "humann"
            lines = ["#!/bin/bash"] + [
                f"printf '{'# header' if header else 'no header'}\\n' > S_{w}.tsv" for w in write]
            stub.write_text("\n".join(lines + [f"exit {stub_exit}"]) + "\n")
            stub.chmod(0o755)
            script = "\n".join([
                'out1="S_genefamilies.tsv"', 'out2="S_pathabundance.tsv"', 'out3="S_pathcoverage.tsv"',
                f'"{stub}"', humann_check_snippet(), "rm -rf S_humann_temp"])
            return subprocess.run(SHELL + ["-c", script], cwd=d, capture_output=True, text=True)

    def test_humann_exit_9_with_all_outputs_fails_despite_the_cleanup(self):
        self.assertNotEqual(self._humann(9).returncode, 0)

    def test_humann_zero_exit_with_a_missing_table_fails(self):
        r = self._humann(0, write=("genefamilies", "pathabundance"))
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("S_pathcoverage.tsv missing", r.stderr)

    def test_humann_zero_exit_with_a_headerless_table_fails(self):
        self.assertNotEqual(self._humann(0, header=False).returncode, 0)

    def test_humann_success_passes(self):
        r = self._humann(0)
        self.assertEqual(r.returncode, 0, r.stderr)


@unittest.skipUnless(NEXTFLOW, "nextflow not available")
class NextflowAppliesTheShell(unittest.TestCase):
    """A real Nextflow task under the repository's shell setting fails on `false | true`."""

    def test_pipe_failure_fails_the_task(self):
        with tempfile.TemporaryDirectory() as d:
            Path(d, "main.nf").write_text(
                "process p {\n  output: path 'out'\n  script:\n  \"\"\"\n  false | true\n  touch out\n  \"\"\"\n}\n"
                "workflow { p() }\n")
            Path(d, "nextflow.config").write_text(
                "process { shell = ['" + "', '".join(configured_shell()) + "'] }\n")
            env = dict(os.environ, NXF_ANSI_LOG="false")
            if (NF_ENV / "lib" / "jvm").exists():
                env["JAVA_HOME"] = str(NF_ENV / "lib" / "jvm")
            r = subprocess.run([NEXTFLOW, "-q", "run", "main.nf"], cwd=d, env=env,
                               capture_output=True, text=True, timeout=600)
            self.assertNotEqual(r.returncode, 0, r.stdout + r.stderr)


if __name__ == "__main__":
    unittest.main()

"""lib/SampleId.groovy: no sample ID can read as a command option (review T12).

Runs the real Groovy class through Nextflow: option-like, dot-led, empty and over-long IDs are
rejected; ordinary TCGA barcodes and lab IDs pass. Both input routes must use the same rule.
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

REJECT = ["--help", "-sample", "-", ".", "..", ".hidden", "", "a b", "x/y", "a" * 129, "_lead"]
ACCEPT = ["TCGA-AA-3511-01A-11D-1953-10", "P1_lib1", "123abc", "a.b-c_d", "S", "a" * 128]


@unittest.skipUnless(NEXTFLOW, "nextflow not available")
class SampleIdRule(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp(prefix="sample_id_"))
        (cls.tmp / "lib").mkdir()
        shutil.copy(ROOT / "lib" / "SampleId.groovy", cls.tmp / "lib")
        lines = [f"    println \"CASE|{i}|\" + (SampleId.problem('{v}') ?: 'ok')"
                 for i, v in enumerate(REJECT + ACCEPT)]
        (cls.tmp / "main.nf").write_text("workflow {\n" + "\n".join(lines) + "\n}\n")
        env = dict(os.environ, NXF_ANSI_LOG="false", NXF_DISABLE_CHECK_LATEST="true")
        if (NF_ENV / "lib" / "jvm").exists():
            env["JAVA_HOME"] = str(NF_ENV / "lib" / "jvm")
        r = subprocess.run([NEXTFLOW, "-q", "run", "main.nf"], cwd=cls.tmp, env=env,
                           capture_output=True, text=True, timeout=600)
        cls.stderr = r.stderr
        # Matched anywhere on a line: Nextflow notices can share a line with a result.
        cls.out = {int(m.group(1)): m.group(2) for m in re.finditer(r"CASE\|(\d+)\|([^\n]*)", r.stdout)}

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_rejects_option_like_and_dot_ids(self):
        self.assertEqual(len(self.out), len(REJECT) + len(ACCEPT), self.stderr[-2000:])
        for i, v in enumerate(REJECT):
            with self.subTest(v[:20]):
                self.assertNotEqual(self.out[i], "ok")
                self.assertIn("letter or digit" if v else "empty", self.out[i])

    def test_accepts_ordinary_ids(self):
        for j, v in enumerate(ACCEPT):
            with self.subTest(v[:20]):
                self.assertEqual(self.out[len(REJECT) + j], "ok")


class Wiring(unittest.TestCase):
    def test_both_entry_routes_use_the_rule(self):
        main = (ROOT / "main.nf").read_text()
        self.assertEqual(main.count("SampleId.problem("), 2)
        self.assertNotRegex(main, r"==~ /\[A-Za-z0-9\._-\]\+/")

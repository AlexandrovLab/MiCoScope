"""lib/InputIdentity.groovy: one sequencing file, one sample (review T02). Synthetic files only.

Runs the real Groovy class through Nextflow on temporary files: the same file under two IDs, a
relative vs an absolute path, a symlink alias, R1/R2 swapped across samples and both mates of one
sample pointing at one file must be caught; distinct files (two libraries of one patient) pass.
"""
import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
NF_ENV = Path(os.environ.get("NF_ENV", "/nonexistent"))
NEXTFLOW = os.environ.get("NEXTFLOW") or shutil.which("nextflow") or (
    str(NF_ENV / "bin" / "nextflow") if (NF_ENV / "bin" / "nextflow").exists() else None)

CASES = {
    # name: (rows as [id, [paths relative to the case dir]], expect a problem)
    "distinct_libraries_one_patient": ([["P1_lib1", ["a.fq.gz"]], ["P1_lib2", ["b.fq.gz"]]], False),
    "same_file_two_ids": ([["T1", ["a.fq.gz"]], ["T2", ["a.fq.gz"]]], True),
    "relative_vs_absolute": ([["T1", ["a.fq.gz"]], ["T2", ["ABS/a.fq.gz"]]], True),
    "symlink_alias": ([["T1", ["a.fq.gz"]], ["T2", ["link_to_a.fq.gz"]]], True),
    "r1_r2_swapped": ([["T1", ["a.fq.gz", "b.fq.gz"]], ["T2", ["b.fq.gz", "a.fq.gz"]]], True),
    "both_mates_one_file": ([["T1", ["a.fq.gz", "link_to_a.fq.gz"]]], True),
    "paired_distinct": ([["T1", ["a.fq.gz", "b.fq.gz"]], ["T2", ["c.fq.gz", "d.fq.gz"]]], False),
}


@unittest.skipUnless(NEXTFLOW, "nextflow not available")
class InputIdentity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp(prefix="input_identity_"))
        (cls.tmp / "lib").mkdir()
        shutil.copy(ROOT / "lib" / "InputIdentity.groovy", cls.tmp / "lib")
        for n in "abcd":
            (cls.tmp / f"{n}.fq.gz").write_bytes(n.encode() * 10)
        os.symlink(cls.tmp / "a.fq.gz", cls.tmp / "link_to_a.fq.gz")
        groovy_cases = []
        for name, (rows, _) in CASES.items():
            rendered = ", ".join(
                "['%s', [%s]]" % (sid, ", ".join(
                    "file('%s')" % (str(cls.tmp / p[4:]) if p.startswith("ABS/") else p) for p in paths))
                for sid, paths in rows)
            groovy_cases.append(f"    println \"CASE|{name}|\" + (InputIdentity.problem([{rendered}]) ?: 'ok')")
        (cls.tmp / "main.nf").write_text("workflow {\n" + "\n".join(groovy_cases) + "\n}\n")
        env = dict(os.environ, NXF_ANSI_LOG="false", NXF_DISABLE_CHECK_LATEST="true")
        if (NF_ENV / "lib" / "jvm").exists():
            env["JAVA_HOME"] = str(NF_ENV / "lib" / "jvm")
        r = subprocess.run([NEXTFLOW, "-q", "run", "main.nf"], cwd=cls.tmp, env=env,
                           capture_output=True, text=True, timeout=600)
        cls.stderr = r.stderr
        cls.out = {l.split("|", 2)[1]: l.split("|", 2)[2] for l in r.stdout.splitlines() if l.startswith("CASE|")}

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_cases(self):
        self.assertEqual(set(self.out), set(CASES), self.stderr[-2000:])
        for name, (_, problem) in CASES.items():
            with self.subTest(name):
                if problem:
                    self.assertTrue(self.out[name].startswith("The same input file is used more than once"),
                                    self.out[name])
                    self.assertIn("--allow_shared_inputs", self.out[name])
                else:
                    self.assertEqual(self.out[name], "ok")

    def test_message_names_the_samples(self):
        self.assertIn("T1, T2", self.out["same_file_two_ids"])
        self.assertIn("T1 (mate 1), T1 (mate 2)", self.out["both_mates_one_file"])


class Wiring(unittest.TestCase):
    def test_both_entry_routes_check(self):
        main = (ROOT / "main.nf").read_text()
        self.assertIn("params.allow_shared_inputs = false", main)
        self.assertIn("checkSharedInputs(rows.collect { [it[0], it[2]] })", main)        # full route
        self.assertIn("checkSharedInputs(rows.collect { [it[0], [it[1]]] })", main)      # host-depleted
        self.assertIn("--allow_shared_inputs", (ROOT / "docs" / "parameters.md").read_text())


if __name__ == "__main__":
    unittest.main()

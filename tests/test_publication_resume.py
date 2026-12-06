"""Results-folder guard (lib/RunPublication.groovy, review T03) and per-launch records (review T04).

A same-setting -resume must be allowed to reuse its results folder even though every launch has a
new launch_id and tracedir; any other changed setting must still be refused. Runs the real class
through Nextflow on a temporary output folder. Synthetic only.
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

HARNESS = r'''
workflow {
    def base = [outdir: "${launchDir}/out", qc_summary_dir: "${launchDir}/out/QC_SUMMARY", tool_version_check: 'strict']
    def attempt = { Map p ->
        try {
            def pub = RunPublication.open(p, 'session-1', 'run')
            pub.finish(true); pub.close(); 'ok'
        } catch (Exception e) { 'refused: ' + e.message }
    }
    println "FIRST|"   + attempt(base + [launch_id: 'L1', tracedir: "${launchDir}/pipeline_info/L1"])
    println "RESUME|"  + attempt(base + [launch_id: 'L2', tracedir: "${launchDir}/pipeline_info/L2"])
    println "CHANGED|" + attempt(base + [launch_id: 'L3', tracedir: "${launchDir}/pipeline_info/L3", tool_version_check: 'warn'])
}
'''


@unittest.skipUnless(NEXTFLOW, "nextflow not available")
class PublicationResume(unittest.TestCase):
    def test_new_launch_id_does_not_block_a_resume_but_a_changed_setting_does(self):
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            (d / "lib").mkdir()
            for name in ("RunPublication.groovy", "Provenance.groovy"):
                shutil.copy(ROOT / "lib" / name, d / "lib")
            (d / "main.nf").write_text(HARNESS)
            env = dict(os.environ, NXF_ANSI_LOG="false")
            if (NF_ENV / "lib" / "jvm").exists():
                env["JAVA_HOME"] = str(NF_ENV / "lib" / "jvm")
            r = subprocess.run([NEXTFLOW, "-q", "run", "main.nf"], cwd=d, env=env,
                               capture_output=True, text=True, timeout=600)
            out = {l.split("|", 1)[0]: l.split("|", 1)[1] for l in r.stdout.splitlines() if "|" in l}
            self.assertEqual(out.get("FIRST"), "ok", r.stdout + r.stderr[-2000:])
            self.assertEqual(out.get("RESUME"), "ok", "a new launch_id/tracedir alone must not block a resume")
            self.assertTrue(out.get("CHANGED", "").startswith("refused"), out.get("CHANGED"))


PRUNE = r'''
import java.nio.file.*
workflow {
    def base = [outdir: "${launchDir}/out", qc_summary_dir: "${launchDir}/out/QC_SUMMARY", tool_version_check: 'strict']
    def q = Paths.get("${launchDir}/out/.micoscope-publication/quarantine")
    def count = { Files.isDirectory(q) ? Files.list(q).withCloseable { it.count() } : 0 }
    def attempt = { Map p, int n ->
        try {
            def pub = RunPublication.open(p, 'session-1', 'run')
            Files.createDirectories(Paths.get(p.qc_summary_dir))
            Paths.get(p.qc_summary_dir, 'qc.tsv').toFile().text = "attempt ${n}\n"     // this launch's result
            pub.finish(true); pub.close(); "ok ${count()}"
        } catch (Exception e) { 'refused: ' + e.message }
    }
    println "R1|" + attempt(base + [launch_id: 'L1', publication_keep_attempts: 1], 1)   // nothing to quarantine
    println "R2|" + attempt(base + [launch_id: 'L2', publication_keep_attempts: 1], 2)   // 1 attempt kept
    println "R3|" + attempt(base + [launch_id: 'L3', publication_keep_attempts: 1], 3)   // still 1 (older removed)
    println "R4|" + attempt(base + [launch_id: 'L4', publication_keep_attempts: 3], 4)   // a changed keep never blocks
    println "R5|" + attempt(base + [launch_id: 'L5', publication_keep_attempts: 3], 5)
    println "R6|" + attempt(base + [launch_id: 'L6', publication_keep_attempts: 0], 6)   // none kept
    println "BAD|" + attempt(base + [launch_id: 'L7', publication_keep_attempts: 'x'], 7)
    def kept = Files.isDirectory(q) ? Files.list(q).withCloseable { it.count() } : 0
    println "FINAL|" + Paths.get("${launchDir}/out/QC_SUMMARY/qc.tsv").toFile().text.trim()
}
'''


@unittest.skipUnless(NEXTFLOW, "nextflow not available")
class QuarantinePrune(unittest.TestCase):
    """T03 follow-up: the quarantine folder kept every previous attempt; only the newest N are kept now."""

    def test_only_the_newest_attempts_are_kept(self):
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            (d / "lib").mkdir()
            for name in ("RunPublication.groovy", "Provenance.groovy"):
                shutil.copy(ROOT / "lib" / name, d / "lib")
            (d / "main.nf").write_text(PRUNE)
            env = dict(os.environ, NXF_ANSI_LOG="false", NXF_DISABLE_CHECK_LATEST="true")
            if (NF_ENV / "lib" / "jvm").exists():
                env["JAVA_HOME"] = str(NF_ENV / "lib" / "jvm")
            r = subprocess.run([NEXTFLOW, "-q", "run", "main.nf"], cwd=d, env=env,
                               capture_output=True, text=True, timeout=600)
            out = {l.split("|", 1)[0]: l.split("|", 1)[1] for l in r.stdout.splitlines() if "|" in l}
            self.assertEqual(out.get("R1"), "ok 0", r.stdout + r.stderr[-2000:])
            self.assertEqual(out.get("R2"), "ok 1")
            self.assertEqual(out.get("R3"), "ok 1")          # was 2 before the fix
            self.assertEqual(out.get("R4"), "ok 2")          # keep raised to 3: nothing removed, not refused
            self.assertEqual(out.get("R5"), "ok 3")
            self.assertEqual(out.get("R6"), "ok 0")
            self.assertTrue(out.get("BAD", "").startswith("refused: --publication_keep_attempts"), out.get("BAD"))
            self.assertEqual(out.get("FINAL"), "attempt 6")  # the current results are never touched


if __name__ == "__main__":
    unittest.main()

"""Two launches from one directory keep separate execution records (review T04). Synthetic only.

The repository's own nextflow.config (trace, report, timeline, DAG under params.tracedir) runs two
tiny workflows at the same time from one launch directory. Each launch must get its own
pipeline_info/<launch_id>/ whose trace holds only its own task, and pipeline_info/latest must point
at one of them.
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

MAIN = '''
params.tag = 'x'
process hello {
    tag "${params.tag}"
    cpus 1
    memory '200 MB'
    output: path 'out.txt'
    script:
    """
    sleep 5
    echo ${params.tag} > out.txt
    """
}
workflow {
    LaunchDir.linkLatest(params.tracedir)
    hello()
}
'''


@unittest.skipUnless(NEXTFLOW, "nextflow not available")
class LaunchIsolation(unittest.TestCase):
    def test_two_concurrent_launches_keep_their_own_records(self):
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            shutil.copy(ROOT / "nextflow.config", d)
            shutil.copytree(ROOT / "conf", d / "conf")
            shutil.copytree(ROOT / "lib", d / "lib")
            (d / "main.nf").write_text(MAIN)
            env = dict(os.environ, NXF_ANSI_LOG="false")
            if (NF_ENV / "lib" / "jvm").exists():
                env["JAVA_HOME"] = str(NF_ENV / "lib" / "jvm")
            # separate work dirs: Nextflow locks a work dir's cache per session
            procs = [subprocess.Popen([NEXTFLOW, "-q", "run", "main.nf", "--tag", tag, "-w", f"work_{tag}"],
                                      cwd=d, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
                     for tag in ("first", "second")]
            outs = [p.communicate(timeout=900) for p in procs]
            for p, (o, e) in zip(procs, outs):
                self.assertEqual(p.returncode, 0, o[-2000:] + e[-2000:])

            info = d / "pipeline_info"
            launches = sorted(x for x in info.iterdir() if x.is_dir() and not x.is_symlink())
            self.assertEqual(len(launches), 2, [x.name for x in info.iterdir()])
            tags = []
            for folder in launches:
                rows = (folder / "trace.txt").read_text().splitlines()[1:]
                self.assertEqual(len(rows), 1, f"{folder.name}: {len(rows)} task rows")
                tags.append("first" if "(first)" in rows[0] else "second" if "(second)" in rows[0] else "?")
                for f in ("report.html", "timeline.html"):
                    self.assertTrue((folder / f).exists(), f"{folder.name}/{f}")
            self.assertEqual(sorted(tags), ["first", "second"], "each trace holds only its own task")
            latest = info / "latest"
            self.assertTrue(latest.is_symlink())
            self.assertIn(os.readlink(latest), [x.name for x in launches])

    def test_tracedir_default_is_per_launch(self):
        text = (ROOT / "nextflow.config").read_text()
        self.assertIn('tracedir                   = "${launchDir}/pipeline_info/${params.launch_id}"', text)
        main = (ROOT / "main.nf").read_text()
        self.assertIn("LaunchDir.linkLatest(params.tracedir)", main)


if __name__ == "__main__":
    unittest.main()

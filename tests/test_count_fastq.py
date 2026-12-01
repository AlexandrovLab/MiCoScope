"""scripts/count_fastq.py: strict read count for the host-depleted entry route (review T05)."""
import gzip
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SCRIPT = ROOT / "scripts" / "count_fastq.py"


def fq(n):
    return "".join(f"@r{i}\nACGT\n+\nIIII\n" for i in range(n))


class CountFastq(unittest.TestCase):
    def run_on(self, text, gz=True):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / ("x.fastq.gz" if gz else "x.fastq")
            if gz:
                with gzip.open(p, "wt") as fh:
                    fh.write(text)
            else:
                p.write_text(text)
            out = Path(d) / "s.depletion_counts.tsv"
            r = subprocess.run([sys.executable, str(SCRIPT), "--fastq", str(p), "--sample", "s",
                                "--output", str(out)], capture_output=True, text=True)
            return r, (out.read_text() if out.exists() else None)

    def test_counts_and_table_layout(self):
        for n in (0, 999, 1000, 1001):
            r, out = self.run_on(fq(n))
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertEqual(out, f"sample\tstage\treads\ns\thost_depleted\t{n}\n")

    def test_plain_fastq(self):
        r, out = self.run_on(fq(3), gz=False)
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertTrue(out.endswith("\t3\n"))

    def test_malformed_input_fails(self):
        bad = {"truncated": fq(2) + "@r9\nACGT\n",
               "no_at": "r0\nACGT\n+\nIIII\n",
               "no_plus": "@r0\nACGT\n-\nIIII\n",
               "length": "@r0\nACGT\n+\nIII\n"}
        for name, text in bad.items():
            r, out = self.run_on(text)
            self.assertNotEqual(r.returncode, 0, name)
            self.assertIsNone(out, f"{name}: no counts table after a failure")

    def test_corrupt_gzip_fails(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "x.fastq.gz"
            p.write_bytes(gzip.compress(fq(50).encode())[:-20])
            r = subprocess.run([sys.executable, str(SCRIPT), "--fastq", str(p), "--sample", "s",
                                "--output", str(Path(d) / "o.tsv")], capture_output=True, text=True)
            self.assertNotEqual(r.returncode, 0)


if __name__ == "__main__":
    unittest.main()

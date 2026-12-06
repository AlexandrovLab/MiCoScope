"""scripts/genus_from_corrected_species.py: the primary genus table is the sum of the corrected species
table, with exactly its samples (review S23). Synthetic tables only."""
import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "genus_from_corrected_species.py"


def write(path, rows):
    with path.open("w", newline="") as fh:
        csv.writer(fh, delimiter="\t", lineterminator="\n").writerows(rows)


class GenusFromSpecies(unittest.TestCase):
    def run_it(self, name, rows):
        d = Path(tempfile.mkdtemp()); (d / "c").mkdir()
        write(d / "c" / name, rows)
        r = subprocess.run([sys.executable, str(SCRIPT), "--corrected_dir", str(d / "c"), "--out", str(d / "g.tsv"),
                            "--note", str(d / "n.tsv")], capture_output=True, text=True)
        return r, d

    def test_sums_species_into_genera_exactly(self):
        rows = [["sample_id", "k__B|g__Fus|s__Fus_nuc", "k__B|g__Fus|s__Fus_ani", "k__B|g__Bac|s__Bac_fra"],
                ["S1", "10.5", "4.5", "3"], ["S2", "0", "7", "1"]]
        r, d = self.run_it("ConQuR_tuned.tsv", rows)
        self.assertEqual(r.returncode, 0, r.stderr)
        with (d / "g.tsv").open() as fh:
            g = list(csv.reader(fh, delimiter="\t"))
        self.assertEqual(g[0], ["sample_id", "k__B|g__Fus", "k__B|g__Bac"])
        self.assertEqual(g[1:], [["S1", "15", "3"], ["S2", "7", "1"]])        # same samples, exact sums
        with (d / "n.tsv").open() as fh:
            note = dict(csv.reader(fh, delimiter="\t"))
        self.assertEqual((note["source_table"], note["samples"], note["genera"]), ("ConQuR_tuned.tsv", "2", "2"))
        self.assertIn("sensitivity analysis", note["role"])

    def test_uncorrected_table_is_used_when_correction_was_declined(self):
        r, d = self.run_it("UNCORRECTED_by_decision.tsv", [["sample_id", "k__B|g__A|s__A_x"], ["S1", "2"]])
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertIn("UNCORRECTED_by_decision.tsv", (d / "n.tsv").read_text())

    def test_genus_input_is_refused(self):
        r, _ = self.run_it("ConQuR_tuned.tsv", [["sample_id", "k__B|g__A"], ["S1", "2"]])
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("not a species table", r.stderr)

    def test_wiring(self):
        main = (ROOT / "main.nf").read_text()
        self.assertIn("GenusFromCorrectedSpecies(BatchCorrection.out.corrected_dir.filter", main)
        self.assertIn("rank == 'species'", main)


if __name__ == "__main__":
    unittest.main()

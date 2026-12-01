"""scripts/combine_mpa.py: validated, order-independent merge of mpa-format reports (review T10).

The KrakenTools original replaced an earlier count when a taxon appeared twice in one file and
could print a taxon twice when the hierarchy in a file was incomplete. Synthetic reports only.
"""
import random
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SCRIPT = ROOT / "scripts" / "combine_mpa.py"

A = [("d__Bacteria", 500), ("d__Bacteria|p__Firmicutes", 300),
     ("d__Bacteria|p__Firmicutes|g__Clostridium", 200), ("d__Bacteria|p__Bacteroidota", 200)]
B = [("d__Bacteria", 90), ("d__Bacteria|p__Firmicutes", 90), ("d__Archaea", 10)]


def write(d, name, rows, header=True):
    p = Path(d) / f"{name}.mpa.txt"
    lines = ([f"#Classification\t{name}"] if header else []) + [f"{t}\t{v}" for t, v in rows]
    p.write_text("\n".join(lines) + "\n")
    return p


def run(files, d):
    out = Path(d) / "merged.txt"
    r = subprocess.run([sys.executable, str(SCRIPT), "-i", *map(str, files), "-o", str(out)],
                       capture_output=True, text=True)
    return r, out


def table(out):
    rows = [l.split("\t") for l in out.read_text().splitlines()]
    names = rows[0][1:]
    return {(r[0], n): v for r in rows[1:] for n, v in zip(names, r[1:])}, [r[0] for r in rows[1:]]


class CombineMpa(unittest.TestCase):
    def test_merges_and_zero_fills(self):
        with tempfile.TemporaryDirectory() as d:
            r, out = run([write(d, "sA", A), write(d, "sB", B)], d)
            self.assertEqual(r.returncode, 0, r.stderr)
            t, order = table(out)
            self.assertEqual(t[("d__Archaea", "sA")], "0")
            self.assertEqual(t[("d__Archaea", "sB")], "10")
            self.assertEqual(t[("d__Bacteria|p__Firmicutes|g__Clostridium", "sA")], "200")
            self.assertEqual(len(order), len(set(order)), "a taxon printed twice")

    def test_duplicate_row_fails_and_names_it(self):
        with tempfile.TemporaryDirectory() as d:
            dup = write(d, "sA", A + [("d__Bacteria|p__Firmicutes", 400)])
            r, out = run([dup, write(d, "sB", B)], d)
            self.assertNotEqual(r.returncode, 0)
            self.assertIn("p__Firmicutes appears more than once", r.stderr)
            self.assertFalse(out.exists(), "no merged table may be published after a failure")

    def test_bad_counts_and_columns_fail(self):
        for bad in ([("d__Bacteria", -1)], [("d__Bacteria", "abc")], [("d__Bacteria", "nan")]):
            with tempfile.TemporaryDirectory() as d:
                r, _ = run([write(d, "sA", bad)], d)
                self.assertNotEqual(r.returncode, 0, bad)
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "x.txt"
            p.write_text("#Classification\tsA\nd__Bacteria\t5\textra\n")
            r, _ = run([p], d)
            self.assertNotEqual(r.returncode, 0)

    def test_sample_and_row_order_do_not_matter(self):
        rng = random.Random(7)
        with tempfile.TemporaryDirectory() as d:
            r1, out1 = run([write(d, "sA", A), write(d, "sB", B)], d)
            t1, order1 = table(out1)
        with tempfile.TemporaryDirectory() as d:
            a, b = A[:], B[:]
            rng.shuffle(a)
            rng.shuffle(b)
            r2, out2 = run([write(d, "sB", b), write(d, "sA", a)], d)
            t2, order2 = table(out2)
        self.assertEqual((r1.returncode, r2.returncode), (0, 0))
        self.assertEqual(t1, t2)
        self.assertEqual(order1, order2, "rows must come out in one canonical order")

    def test_parents_precede_children(self):
        with tempfile.TemporaryDirectory() as d:
            r, out = run([write(d, "sA", list(reversed(A)))], d)
            _, order = table(out)
        for i, t in enumerate(order):
            for parent in ["|".join(t.split("|")[:k]) for k in range(1, t.count("|") + 1)]:
                if parent in order:
                    self.assertLess(order.index(parent), i, f"{parent} after {t}")

    def test_incomplete_hierarchy_never_duplicates(self):
        # The child arrives before its parent and the parent appears only in a later file: the old
        # parent->child traversal could print the child both as a root and under its parent.
        with tempfile.TemporaryDirectory() as d:
            f1 = write(d, "sA", [("d__Bacteria|p__Firmicutes", 5)])
            f2 = write(d, "sB", [("d__Bacteria", 9), ("d__Bacteria|p__Firmicutes", 9)])
            r, out = run([f1, f2], d)
            _, order = table(out)
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertEqual(sorted(order), sorted(set(order)))

    def test_header_less_input_gets_a_numbered_name_and_duplicate_names_fail(self):
        with tempfile.TemporaryDirectory() as d:
            r, out = run([write(d, "x", A, header=False)], d)
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertTrue(out.read_text().startswith("#Classification\tSample #1\n"))
        with tempfile.TemporaryDirectory() as d:
            same = write(d, "sA", A)
            other = Path(d) / "other.txt"
            other.write_text(same.read_text())
            r, _ = run([same, other], d)
            self.assertNotEqual(r.returncode, 0)
            self.assertIn("duplicate sample names", r.stderr)


if __name__ == "__main__":
    unittest.main()

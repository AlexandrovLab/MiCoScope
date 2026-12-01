"""Consensus route labels (review S07/S30) and genus-name matching (review S29). Synthetic tables only.

S07/S30: with fewer than two samples profiled by both tools, Bracken passes through and the status
says so; otherwise the genus whitelist needs ceil(1% of the shared samples) detections per tool, and
the status reports that integer. S29: genera are matched by exact name, so the run reports every
genus only one tool named (with prevalence and abundance) and no longer lets two lineages ending in
the same genus name overwrite each other's prevalence.
"""
import csv
import importlib.util
import math
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SCRIPT = ROOT / "scripts" / "compute_consensus_taxa.py"
NEEDS = all(importlib.util.find_spec(m) for m in ("pandas", "seaborn", "adjustText"))


def tables(d, n, bracken, metaphlan):
    """bracken / metaphlan: {genus lineage or name: [count per sample]} for samples S0..S{n-1}."""
    d = Path(d)
    names = [f"S{i}" for i in range(n)]
    g = d / "g.tsv"
    g.write_text("clade_name\t" + "\t".join(names) + "\n" +
                 "".join(f"{k}\t" + "\t".join(map(str, v)) + "\n" for k, v in bracken.items()))
    s = d / "s.tsv"
    s.write_text("clade_name\t" + "\t".join(names) + "\n" +
                 "".join(f"{k}|s__{k.split('g__')[-1]}_a\t" + "\t".join(map(str, v)) + "\n"
                         for k, v in bracken.items()))
    m = None
    if metaphlan is not None:
        m = d / "m.tsv"
        m.write_text("#mpa_vJan26\nclade_name\t" + "\t".join(names) + "\n" +
                     "".join(f"g__{k}\t" + "\t".join(map(str, v)) + "\n" for k, v in metaphlan.items()))
    return g, s, m


def run(d, g, s, m):
    args = [sys.executable, str(SCRIPT), "--bracken_genus", g, "--bracken_species", s,
            "--output", "p.pdf", "--output_common_genus", "cg.tsv", "--output_common_species", "cs.tsv",
            "--output_library_sizes", "lib.tsv", "--output_status", "st.tsv",
            "--output_unmatched", "un.tsv"] + (["--metaphlan", m] if m else [])
    r = subprocess.run(list(map(str, args)), cwd=d, capture_output=True, text=True)
    status = {row["key"]: row["value"] for row in csv.DictReader(open(Path(d) / "st.tsv"), delimiter="\t")} \
        if r.returncode == 0 else {}
    unmatched = list(csv.DictReader(open(Path(d) / "un.tsv"), delimiter="\t")) if r.returncode == 0 else []
    return r, status, unmatched


@unittest.skipUnless(NEEDS, "consensus env (pandas/seaborn/adjustText) not available")
class ConsensusRouteLabels(unittest.TestCase):
    def test_shared_profile_counts_route_and_integer_threshold(self):
        for n in (0, 1, 2, 50, 100, 101):
            with self.subTest(shared=n), tempfile.TemporaryDirectory() as d:
                width = max(n, 3)
                g, s, m = tables(d, width, {"d__B|g__Alpha": [5] * width},
                                 {"Alpha": [1.0] * n + [0.0] * (width - n)} if n else None)
                if m is not None and n < width:
                    # MetaPhlAn ran only on the first n samples: drop the others from its table
                    lines = m.read_text().splitlines()
                    m.write_text("\n".join("\t".join(l.split("\t")[:n + 1]) for l in lines) + "\n")
                r, st, _ = run(d, g, s, m)
                self.assertEqual(r.returncode, 0, r.stderr)
                self.assertEqual(st["samples_used_for_consensus"], str(n))
                if n < 2:
                    self.assertEqual(st["mode"], "bracken_passthrough")
                    self.assertEqual(st["min_samples_per_profiler"], "not_applicable")
                    self.assertIn("consensus needs >= 2", st["reason"])
                else:
                    self.assertEqual(st["mode"], "consensus")
                    self.assertEqual(st["min_samples_per_profiler"], str(math.ceil(n / 100)))

    def test_one_detection_in_101_is_below_the_threshold(self):
        with tempfile.TemporaryDirectory() as d:
            n = 101
            g, s, m = tables(d, n, {"d__B|g__Rare": [3] + [0] * (n - 1), "d__B|g__Common": [9] * n},
                             {"Rare": [0.5] + [0.0] * (n - 1), "Common": [1.0] * n})
            r, st, _ = run(d, g, s, m)
            self.assertEqual(r.returncode, 0, r.stderr)
            kept = Path(d, "cg.tsv").read_text()
            self.assertNotIn("g__Rare", kept, "1/101 < 1% must not pass")
            self.assertIn("g__Common", kept)


@unittest.skipUnless(NEEDS, "consensus env (pandas/seaborn/adjustText) not available")
class GenusNameMatching(unittest.TestCase):
    def test_renamed_genus_is_reported_as_unmatched_on_both_sides(self):
        with tempfile.TemporaryDirectory() as d:
            g, s, m = tables(d, 4, {"d__B|g__Oldgenus": [900, 800, 700, 600], "d__B|g__Shared": [10] * 4},
                             {"Newgenus": [40.0] * 4, "Shared": [1.0] * 4})
            r, st, un = run(d, g, s, m)
            self.assertEqual(r.returncode, 0, r.stderr)
            rows = {u["genus"]: u for u in un}
            self.assertEqual(rows["Oldgenus"]["found_in"], "bracken_only")
            self.assertEqual(rows["Newgenus"]["found_in"], "metaphlan_only")
            self.assertEqual((rows["Oldgenus"]["high_abundance"], rows["Newgenus"]["high_abundance"]), ("yes", "yes"))
            self.assertNotIn("Shared", rows)
            self.assertEqual((st["unmatched_genera_bracken_only"], st["unmatched_genera_metaphlan_only"],
                              st["unmatched_genera_high_abundance"]), ("1", "1", "2"))
            self.assertIn("exact genus name", st["genus_match"])

    def test_duplicate_terminal_name_uses_the_union_not_the_last_row(self):
        # Two lineages end in g__Dup; detected in S0 by one and S1 by the other. Prevalence must be
        # 2/2 (union), not 1/2 from whichever row came last.
        with tempfile.TemporaryDirectory() as d:
            g, s, m = tables(d, 2, {"d__B|p__X|g__Dup": [5, 0], "d__B|p__Y|g__Dup": [0, 5]},
                             {"Dup": [1.0, 1.0]})
            r, st, un = run(d, g, s, m)
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertEqual(st["duplicate_genus_names_bracken"], "1")
            self.assertEqual(un, [])
            kept = Path(d, "cg.tsv").read_text()
            self.assertEqual(kept.count("g__Dup"), 2, "both lineages stay in the table")

    def test_passthrough_writes_a_header_only_unmatched_table(self):
        with tempfile.TemporaryDirectory() as d:
            g, s, m = tables(d, 3, {"d__B|g__Alpha": [5, 5, 5]}, None)
            r, st, un = run(d, g, s, m)
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertEqual(un, [])
            self.assertTrue(Path(d, "un.tsv").read_text().startswith("genus\tfound_in\t"))
            self.assertEqual(st["unmatched_genera_bracken_only"], "not_applicable")


if __name__ == "__main__":
    unittest.main()

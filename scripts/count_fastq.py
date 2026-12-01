#!/usr/bin/env python3
"""Strict read count of one (optionally gzipped) FASTQ, written as a depletion-counts table.

Used for the host-depleted entry route (--skip_host_depletion true), where no host-depletion
step runs and so nothing counted the reads (review T05). The output has the same layout as
mapReads' <sample>.depletion_counts.tsv, with only the host_depleted row: the reads that enter
classification. No upstream library or per-stage count is invented; those stay unknown (NA)
in the QC summary.

Every record is checked: '@' header, sequence, '+' separator, quality of the sequence's length.
A truncated or malformed file stops the task instead of being counted short.
"""
import argparse
import gzip
import sys


def count_fastq(path):
    opener = gzip.open if path.endswith(".gz") else open
    n = 0
    with opener(path, "rt") as fh:
        while True:
            header = fh.readline()
            if not header:
                return n
            seq, plus, qual = fh.readline(), fh.readline(), fh.readline()
            rec = n + 1
            if not header.startswith("@"):
                raise ValueError(f"record {rec}: header does not start with '@'")
            if not qual:
                raise ValueError(f"record {rec}: truncated (fewer than 4 lines)")
            if not plus.startswith("+"):
                raise ValueError(f"record {rec}: third line does not start with '+'")
            if len(seq.rstrip("\r\n")) != len(qual.rstrip("\r\n")):
                raise ValueError(f"record {rec}: sequence and quality lengths differ")
            n += 1


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fastq", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--output", required=True)
    a = ap.parse_args()
    try:
        n = count_fastq(a.fastq)
    except (ValueError, OSError, EOFError) as e:
        sys.exit(f"count_fastq.py: {a.fastq}: {e}")
    with open(a.output, "w") as out:
        out.write("sample\tstage\treads\n")
        out.write(f"{a.sample}\thost_depleted\t{n}\n")


if __name__ == "__main__":
    main()

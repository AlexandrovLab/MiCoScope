#!/usr/bin/env python3
"""Primary genus table from the batch-corrected SPECIES table (review S23).

Species and genus tables used to be batch-corrected in two independent ConQuR runs. Correction is
non-linear, so a corrected genus count was not the sum of its corrected species, and the two runs
could keep different samples. The primary genus table is now the roll-up of the table the species
run sends downstream (ConQuR_tuned.tsv, or UNCORRECTED_by_decision.tsv / UNCORRECTED_passthrough.tsv
when correction was declined), with exactly its samples. The independently corrected genus run is
kept as a labelled sensitivity analysis.

    genus_from_corrected_species.py --corrected_dir corrected/ --out genus_from_corrected_species.tsv \
        --note genus_from_corrected_species.status.tsv

Input layout (save_table in the batch-correction script): one row per sample, first column
sample_id, then one column per species clade (...|g__X|s__X_y). Output: same layout, one column per
genus clade (the species clade without its |s__ level), counts summed exactly.
"""
import argparse
import csv
import re
import sys
from pathlib import Path

PREFERENCE = ("ConQuR_tuned.tsv", "UNCORRECTED_by_decision.tsv", "UNCORRECTED_passthrough.tsv")


def genus_clade(clade):
    return re.sub(r"\|s__[^|]+$", "", clade)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--corrected_dir", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--note", required=True, type=Path)
    a = ap.parse_args(argv)
    found = [n for n in PREFERENCE if (a.corrected_dir / n).is_file()]
    if len(found) != 1:
        sys.exit(f"ERROR: expected exactly one of {', '.join(PREFERENCE)} in {a.corrected_dir}, found {found or 'none'}")
    src = a.corrected_dir / found[0]
    with src.open(newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    if not rows or not rows[0] or rows[0][0] != "sample_id":
        sys.exit(f"ERROR: {src.name}: first column must be sample_id")
    header = rows[0][1:]
    if any("|s__" not in c for c in header):
        bad = [c for c in header if "|s__" not in c][:3]
        sys.exit(f"ERROR: {src.name} is not a species table (columns without |s__: {bad})")
    genera = list(dict.fromkeys(genus_clade(c) for c in header))
    index = {g: i for i, g in enumerate(genera)}
    out_rows = []
    for r in rows[1:]:
        if len(r) != len(rows[0]):
            sys.exit(f"ERROR: {src.name}: row for {r[0] if r else '?'} has {len(r)} fields, header has {len(rows[0])}")
        sums = [0.0] * len(genera)
        for c, v in zip(header, r[1:]):
            try:
                sums[index[genus_clade(c)]] += float(v)
            except ValueError:
                sys.exit(f"ERROR: {src.name}: non-numeric value {v!r} for {r[0]} / {c}")
        out_rows.append([r[0]] + [str(int(x)) if float(x).is_integer() else repr(x) for x in sums])
    with a.out.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["sample_id"] + genera)
        w.writerows(out_rows)
    with a.note.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["key", "value"])
        w.writerow(["source_table", src.name])
        w.writerow(["samples", len(out_rows)])
        w.writerow(["species", len(header)])
        w.writerow(["genera", len(genera)])
        w.writerow(["role", "primary genus table (sum of the species table used downstream); the independently "
                            "corrected genus run is a sensitivity analysis"])
    print(f"genus from corrected species: {src.name}, {len(out_rows)} samples, {len(header)} species -> {len(genera)} genera")


if __name__ == "__main__":
    main()

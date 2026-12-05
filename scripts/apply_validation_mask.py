#!/usr/bin/env python3
"""Alignment validation, step 4: mask the Bracken species table and roll it up to genus.

Per sample, a species' Bracken count is set to 0 ONLY where its validation status is `failed`
(reads present, but they don't come from that genome). `validated`, `validated_group` (confirmed
only at ANI-group level, e.g. the F. nucleatum group), `insufficient` and `not_in_reference` keep
their counts; decontam's own >= 5-read / >= 5%-prevalence filters handle
the weak ones. Group members (e.g. E. coli + Shigella) share their group's status.

Outputs:
  validated.species.tsv       masked species table (same layout as the input, clade_name first)
  validated.genus.tsv         genus roll-up of the MASKED species counts
  validation_matrix.tsv       species x sample status
  validation_stats.all.tsv    every sample's stats, concatenated
  validation_mask_report.tsv  per species: samples validated / failed / insufficient, reads removed
  validated.high_confidence.species.tsv  (reviews S03, S04, S05) the count only where the species ITSELF
                              validated and is not low_support_flag=yes; NA where it had reads but no such
                              evidence (validated_group, a predefined group, insufficient,
                              not_in_reference, low support, failed/unsupported); 0 where it had none.
                              NA is "not established", never absence. The main table is unchanged.
  validation_status_summary.tsv  (S04) per status: sample x species cells and Bracken reads, with shares
  validated.group_resolved.tsv   (S05) one row per group (--groups and ANI groups): the members' Bracken
                              counts summed once per sample where the GROUP validated (NA where members
                              had reads but the group did not validate, 0 where none); groups spanning
                              genera say so. Group evidence never becomes a species call.
"""
import argparse, collections, glob, os, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from validation_common import genus_clade, label_of, read_groups, read_species_table, species_from_clade


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--species_table", required=True)
    ap.add_argument("--stats", nargs="+", default=[], help="<sample>.validation_stats.tsv files")
    ap.add_argument("--no-candidates", action="store_true", help="Reference and alignment skipped because no species reached the support threshold")
    ap.add_argument("--groups", default=None)
    ap.add_argument("--out_dir", default=".")
    a = ap.parse_args(argv)
    if a.no_candidates == bool(a.stats):
        ap.error("Supply validation stats, or declare a skipped no-candidate run")

    groups = read_groups(a.groups)
    samples, table = read_species_table(a.species_table)

    status = {}
    low_support = {}            # (sample, taxon) -> low_support_flag
    ani_group = {}              # (sample, taxon) -> (ani_group, group_status)
    header = None
    allowed = {"validated", "validated_group", "failed", "unsupported", "insufficient", "not_in_reference"}
    expected = {(s, groups.get(label_of(species_from_clade(t)), label_of(species_from_clade(t))))
                for t, counts in table.items() for s in samples if counts[s] > 0}
    seen_samples = set()
    records = []
    for path in sorted(a.stats):
        suffix = ".validation_stats.tsv"
        name = os.path.basename(path)
        if not name.endswith(suffix):
            sys.exit(f"ERROR: invalid validation stats filename: {name}")
        sample = name[:-len(suffix)]
        if sample not in samples or sample in seen_samples:
            sys.exit(f"ERROR: unknown or duplicate validation stats sample: {sample}")
        seen_samples.add(sample)
        with open(path) as fh:
            h = fh.readline()
            cols = h.rstrip("\n").split("\t")
            if len(set(cols)) != len(cols) or not {"sample", "taxon", "status"} <= set(cols):
                sys.exit(f"ERROR: invalid validation stats header: {path}")
            if header is None:
                header = h
            elif header != h:
                sys.exit(f"ERROR: inconsistent validation stats header: {path}")
            for line in fh:
                fields = line.rstrip("\n").split("\t")
                if len(fields) != len(cols):
                    sys.exit(f"ERROR: invalid stats row width: {path}")
                r = dict(zip(cols, fields))
                key = (r["sample"], r["taxon"])
                if r["sample"] != sample or key not in expected or key in status or r["status"] not in allowed:
                    sys.exit(f"ERROR: missing, duplicate or invalid validation status: {key}")
                status[key] = r["status"]
                low_support[key] = r.get("low_support_flag", "NA")
                if r.get("ani_group") not in (None, "", "NA"):
                    ani_group[key] = (r["ani_group"], r.get("group_status", "NA"))
                records.append(line)
    missing = set(samples) - seen_samples
    if missing and not a.no_candidates:
        sys.exit(f"ERROR: no validation stats for sample(s): {sorted(missing)}")
    missing_cells = expected - set(status)
    if missing_cells and not a.no_candidates:
        sys.exit(f"ERROR: no validation status for positive sample/taxon cell(s): {sorted(missing_cells)[:3]}")
    with open(os.path.join(a.out_dir, "validation_stats.all.tsv"), "w") as allout:
        allout.write(header or "sample\ttaxon\tstatus\n")
        allout.writelines(records)

    masked = {}
    report = collections.defaultdict(lambda: collections.Counter())
    for clade, counts in table.items():
        tax = groups.get(label_of(species_from_clade(clade)), label_of(species_from_clade(clade)))
        row = {}
        for s in samples:
            # a zero count is "absent" whatever its group's status: it was never scored
            st = "absent" if counts[s] == 0 else status.get((s, tax), "unscored")
            report[clade][st] += 1
            if st in ("failed", "unsupported"):   # unsupported: too few supporting alignments
                report[clade]["reads_removed"] += counts[s]
                row[s] = 0.0
            else:
                row[s] = counts[s]
        masked[clade] = row

    def fmt(v):
        # Counts are written exactly: `:g` rounded anything >= 1e6 to 6 significant digits.
        return str(int(v)) if float(v).is_integer() else repr(float(v))

    def write_table(path, rows):
        with open(path, "w") as out:
            out.write("clade_name\t" + "\t".join(samples) + "\n")
            for clade, r in rows.items():
                out.write(clade + "\t" + "\t".join(fmt(r[s]) for s in samples) + "\n")

    write_table(os.path.join(a.out_dir, "validated.species.tsv"), masked)
    genus = collections.defaultdict(lambda: collections.Counter())
    for clade, r in masked.items():
        for s in samples:
            genus[genus_clade(clade)][s] += r[s]
    write_table(os.path.join(a.out_dir, "validated.genus.tsv"), genus)

    with open(os.path.join(a.out_dir, "validation_matrix.tsv"), "w") as out:
        out.write("clade_name\t" + "\t".join(samples) + "\n")
        for clade, counts in table.items():
            tax = groups.get(label_of(species_from_clade(clade)), label_of(species_from_clade(clade)))
            out.write(clade + "\t" + "\t".join(
                "absent" if counts[s] == 0 else status.get((s, tax), "unscored") for s in samples) + "\n")

    keys = ("validated", "validated_group", "failed", "unsupported", "insufficient", "not_in_reference",
            "absent", "unscored")
    with open(os.path.join(a.out_dir, "validation_mask_report.tsv"), "w") as out:
        out.write("clade_name\t" + "\t".join(f"n_{k}" for k in keys) + "\treads_removed\n")
        for clade, c in report.items():
            out.write(clade + "\t" + "\t".join(str(c[k]) for k in keys) + f"\t{fmt(c['reads_removed'])}\n")
    write_confidence_tables(a.out_dir, samples, table, groups, status, low_support, ani_group, fmt, write_table)

    n_failed = sum(c["failed"] + c["unsupported"] for c in report.values())
    with open(os.path.join(a.out_dir, "alignment_validation_status.tsv"), "w") as out:
        out.write("key\tvalue\nmode\t" + ("skipped_no_candidates" if a.no_candidates else "evaluated") + "\n")
    print(f"masked {n_failed} sample x species cell(s); "
          f"{sum(c['reads_removed'] for c in report.values()):g} Bracken reads removed")


def write_confidence_tables(out_dir, samples, table, groups, status, low_support, ani_group, fmt, write_table):
    """High-confidence species table, per-status summary and group-resolved table (S03, S04, S05)."""
    def cell(clade, s):
        species = label_of(species_from_clade(clade))
        tax = groups.get(species, species)
        st = "absent" if table[clade][s] == 0 else status.get((s, tax), "unscored")
        return species, tax, st

    high = {}
    tally = collections.defaultdict(lambda: [0, 0.0])
    for clade, counts in table.items():
        row = {}
        for s in samples:
            species, tax, st = cell(clade, s)
            if st == "absent":
                row[s] = 0.0
                continue
            tally[st][0] += 1
            tally[st][1] += counts[s]
            # Species-level evidence only: a predefined group (tax != species) or an ANI-group rescue
            # (validated_group) establishes the group, not this member (S05).
            confirmed = st == "validated" and tax == species and low_support.get((s, tax)) != "yes"
            row[s] = counts[s] if confirmed else "NA"
        high[clade] = row

    path = os.path.join(out_dir, "validated.high_confidence.species.tsv")
    with open(path, "w") as out:
        out.write("clade_name\t" + "\t".join(samples) + "\n")
        for clade, r in high.items():
            out.write(clade + "\t" + "\t".join(v if v == "NA" else fmt(v) for v in (r[s] for s in samples)) + "\n")

    cells = sum(c for c, _ in tally.values())
    reads = sum(r for _, r in tally.values())
    with open(os.path.join(out_dir, "validation_status_summary.tsv"), "w") as out:
        out.write("status\tcells\tpct_cells\tbracken_reads\tpct_bracken_reads\tin_high_confidence_table\n")
        for st in ("validated", "validated_group", "insufficient", "not_in_reference", "failed", "unsupported", "unscored"):
            c, r = tally.get(st, [0, 0.0])
            share = lambda x, t: f"{100 * x / t:.2f}" if t else "NA"
            keep = "yes, unless low_support_flag=yes or a predefined group" if st == "validated" else "no (NA)"
            out.write(f"{st}\t{c}\t{share(c, cells)}\t{fmt(r)}\t{share(r, reads)}\t{keep}\n")
        n_low = sum(1 for clade in table for s in samples
                    if cell(clade, s)[2] == "validated" and low_support.get((s, cell(clade, s)[1])) == "yes")
        out.write(f"validated_low_support\t{n_low}\tNA\tNA\tNA\tno (NA): validated but low_support_flag=yes\n")

    # Group-resolved: predefined groups (by their label) and ANI groups (from the stats rows).
    members = collections.defaultdict(set)
    for clade in table:
        species = label_of(species_from_clade(clade))
        if species in groups:
            members[("predefined", groups[species])].add(clade)
    for (s, taxon), (g, _) in ani_group.items():
        for clade in table:
            if label_of(species_from_clade(clade)) == taxon:
                members[("ani", g)].add(clade)
    with open(os.path.join(out_dir, "validated.group_resolved.tsv"), "w") as out:
        out.write("group\tkind\tmembers\tspans_genera\t" + "\t".join(samples) + "\n")
        for (kind, g), clades in sorted(members.items()):
            clades = sorted(clades)
            genera = {genus_clade(c) for c in clades}
            vals = []
            for s in samples:
                total = sum(table[c][s] for c in clades)
                if total == 0:
                    vals.append("0"); continue
                if kind == "predefined":
                    ok = status.get((s, g)) == "validated" and low_support.get((s, g)) != "yes"
                else:
                    ok = any(ani_group.get((s, label_of(species_from_clade(c))), (None, ""))[1] == "validated"
                             for c in clades)
                vals.append(fmt(total) if ok else "NA")
            names = ",".join(species_from_clade(c) for c in clades)
            out.write(f"{g}\t{kind}\t{names}\t{'yes' if len(genera) > 1 else 'no'}\t" + "\t".join(vals) + "\n")


if __name__ == "__main__":
    main()

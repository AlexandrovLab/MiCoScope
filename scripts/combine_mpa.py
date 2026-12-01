#!/usr/bin/env python
####################################################################
#combine_mpa.py converts multiple outputs from kreport2mpa.py
#Copyright (C) 2020 Jennifer Lu, jennifer.lu717@gmail.com

#This file is part of KrakenTools.
#KrakenTools is free software; you can redistribute it and/or modify
#it under the terms of the GNU General Public License as published by
#the Free Software Foundation; either version 3 of the license, or
#(at your option) any later version.

#This program is distributed in the hope that it will be useful,
#but WITHOUT ANY WARRANTY; without even the implied warranty of 
#MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
#GNU General Public License for more details.

#You should have received a copy of the GNU General Public License
#along with this program; if not, see <http://www.gnu.org/licenses/>.

####################################################################
#Jennifer Lu, jlu26@jhmi.edu
#Updated: 07/12/2020
#
#This program reads multiple files in the 
#an mpa-format (MetaPhlAn) style report (as output from kreport2mpa.py).
#Each line represents a possible taxon classification. The first column is lists the 
#domain, kingdom, phyla, etc, leading up to each taxon.
#The levels are separated by the | delimiter, with the type of 
#level specified before each name with a single letter and underscore
#(d_ for domain, k_ for kingdom, etc). 
#The second column is the number of reads classified within 
#that taxon's subtree.
#
#Input files:
#   - MetaPhlAn format (mpa-format) files with two columns 
#   - All files must be generated from the same database, with the same
#     options from kreport2krona.py or errors may occur
#     
#Input Parameters to Specify [OPTIONAL]:
#   - header_line = prints a header line in mpa-report 
#       [Default: no header]
#   - intermediate-ranks = includes non-traditional taxon levels
#       (traditional levels: domain, kingdom, phylum, class, order, 
#       family, genus, species)
#       [Default: no intermediate ranks]
#Output file format (tab-delimited)
#   - Taxonomy tree levels |-delimited, with level type [d,k,p,c,o,f,g,s,x]
#   - Number of reads within subtree of the specified level
#
#Methods
#   - main
#
import os, sys, argparse

# MiCoScope changes (review T10, Dec 2026). The original merge assigned
# values[taxon][sample] = val without checking whether that taxon had already appeared in the
# file, so a repeated row silently replaced the earlier count, and it emitted rows by walking
# parent->child edges built while reading, so an incomplete hierarchy could print a taxon twice
# (as a root and as a child). Now every input is validated first (header, two tab-separated
# columns, a non-negative count, each taxon once per file) and the output is a flat union of all
# taxa, sorted by lineage (a parent always precedes its descendants), zero-filled per sample.
# The result is independent of sample order and of row order within files.


class InputError(Exception):
    pass


def read_mpa(path):
    """(sample name or None, {classification: count string}) for one mpa-format report."""
    name, counts = None, {}
    with open(path) as fh:
        for n, line in enumerate(fh, 1):
            line = line.rstrip("\n").rstrip("\r")
            if not line.strip():
                continue
            if line.startswith("#"):
                if counts:
                    raise InputError(f"{path}:{n}: header line after data rows")
                name = line.split("\t")[-1].strip() or None
                continue
            fields = line.split("\t")
            if len(fields) != 2:
                raise InputError(f"{path}:{n}: expected 2 tab-separated columns, found {len(fields)}")
            taxon, val = fields[0].strip(), fields[1].strip()
            if not taxon:
                raise InputError(f"{path}:{n}: empty classification")
            try:
                num = float(val)
            except ValueError:
                raise InputError(f"{path}:{n}: count '{val}' for {taxon} is not a number")
            if not num >= 0:   # also rejects nan
                raise InputError(f"{path}:{n}: count '{val}' for {taxon} is negative or not a number")
            if taxon in counts:
                raise InputError(f"{path}:{n}: {taxon} appears more than once "
                                 f"(counts {counts[taxon]} and {val}); refusing to overwrite")
            counts[taxon] = val
    return name, counts


def merge(in_files):
    """(sample names, sorted classifications, {classification: [count per sample]})."""
    names, per_file = [], []
    for k, path in enumerate(in_files, 1):
        name, counts = read_mpa(path)
        names.append(name or f"Sample #{k}")
        per_file.append(counts)
    if len(set(names)) != len(names):
        dup = sorted({x for x in names if names.count(x) > 1})
        raise InputError(f"duplicate sample names across inputs: {', '.join(dup)}")
    taxa = sorted({t for counts in per_file for t in counts}, key=lambda t: t.split("|"))
    table = {t: [counts.get(t, "0") for counts in per_file] for t in taxa}
    return names, taxa, table


def main():
    parser = argparse.ArgumentParser()
    # MiCoScope: --input-list reads paths from a file, one per line, so a cohort merge needs one
    # argument instead of one per sample (ARG_MAX at ~33k samples, 2026-09-23).
    parser.add_argument('--input-list', dest='in_list', default=None,
        help='File listing input paths, one per line (instead of --input)')
    parser.add_argument('-i', '--input', required=False, default=[],
        nargs='+', dest='in_files',
        help='Input files for this program (files generated by kreport2mpa.py)')
    parser.add_argument('-o', '--output', required=True,
        dest='o_file', help='Single mpa-report file name')
    args = parser.parse_args()
    if args.in_list:
        with open(args.in_list) as fh:
            args.in_files = args.in_files + [l.strip() for l in fh if l.strip()]
    if not args.in_files:
        parser.error("give --input or --input-list")
    sys.stdout.write(" Number of files to parse: %i\n" % len(args.in_files))
    try:
        names, taxa, table = merge(args.in_files)
    except InputError as e:
        sys.stderr.write(f"combine_mpa.py: {e}\n")
        sys.exit(1)
    tmp = args.o_file + ".tmp"
    with open(tmp, "w") as out:
        out.write("#Classification\t" + "\t".join(names) + "\n")
        for t in taxa:
            out.write(t + "\t" + "\t".join(table[t]) + "\n")
    os.replace(tmp, args.o_file)
    sys.stdout.write("\t%i classifications printed\n" % len(taxa))


if __name__ == "__main__":
    main()

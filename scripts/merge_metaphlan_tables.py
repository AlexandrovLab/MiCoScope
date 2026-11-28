#!/usr/bin/env python3


import argparse
import os
import re
import sys
import pandas as pd
from itertools import takewhile


def merge(aaastrIn, ostm, gtdb):
    """
    Outputs the table join of the given pre-split string collection.

    :param  aaastrIn:   One or more split lines from which data are read.
    :type   aaastrIn:   collection of collections of string collections
    :param  ostm:       Output stream to which matched rows are written.
    :type   ostm:       output stream
    """

    listmpaVersion = set()
    profiles_list = []
    merged_tables = None

    for f in aaastrIn:
        with open(f) as stream:
            headers = [x.strip() for x in takewhile(lambda x: x.startswith('#'), stream)]
        if len(headers) < 2:
            sys.exit(f"merge_metaphlan_tables: missing database or column header: {f}")
        listmpaVersion.add(headers[0])
        names = headers[-1][1:].strip().split('\t')
        abundance_index = 1 if gtdb else 2
        if (len(names) <= abundance_index or names[0] != "clade_name" or
                names[abundance_index] != "relative_abundance" or len(set(names)) != len(names)):
            sys.exit(f"merge_metaphlan_tables: invalid profile column header: {f}")

        if len(listmpaVersion) > 1:
            sys.exit('merge_metaphlan_tables: profiles from different versions of MetaPhlAn; '
                     'profile all samples using the same MetaPhlAn version.')
            
        iIn = pd.read_csv(f, sep='\t', skiprows=len(headers), names=names, usecols=[0,2] if not gtdb else range(2), index_col=0)
        # The column is the sample ID: strip ONLY the known trailing suffix. The previous unanchored
        # .replace('_profile', '') turned sample 'X_profile' into 'X', colliding silently.
        sample = re.sub(r'(\.profiled_metagenome)?\.txt$', '', os.path.basename(f))
        profiles_list.append(pd.Series(data=iIn['relative_abundance'], index=iIn.index, name=sample))

    names = [p.name for p in profiles_list]
    dups = sorted({n for n in names if names.count(n) > 1})
    if dups:
        sys.exit("merge_metaphlan_tables: duplicate sample columns after naming: " + ", ".join(dups))
    merged_tables = pd.concat([merged_tables, pd.concat(profiles_list, axis=1).fillna(0)], axis=1).fillna(0)
    ostm.write(list(listmpaVersion)[0]+'\n')
    merged_tables.to_csv(ostm, sep='\t')


argp = argparse.ArgumentParser(prog="merge_metaphlan_tables.py",
                               description="Performs a table join on one or more metaphlan output files.")
argp.add_argument("aistms", metavar="input.txt", nargs="*", help="One or more tab-delimited text tables to join")
argp.add_argument("-l", help="Name of file containing the paths to the files to combine")
argp.add_argument('-o', metavar="output.txt", help="Name of output file in which joined tables are saved")
argp.add_argument('--overwrite', default=False, action='store_true', help="Overwrite output file if exists")
argp.add_argument('--gtdb_profiles', action='store_true', default=False, help=("To specify when running the script with GTDB-based profiles"))

argp.usage = (argp.format_usage() + "\nPlease make sure to supply file paths to the files to combine.\n\n" +
              "If combining 3 files (Table1.txt, Table2.txt, and Table3.txt) the call should be:\n" +
              "   ./merge_metaphlan_tables.py Table1.txt Table2.txt Table3.txt > output.txt\n\n" +
              "A wildcard to indicate all .txt files that start with Table can be used as follows:\n" +
              "    ./merge_metaphlan_tables.py Table*.txt > output.txt")


def main( ):
    args = argp.parse_args()

    if args.l:
        args.aistms = [x.strip().split()[0] for x in open(args.l)]

    if not args.aistms:
        sys.exit('merge_metaphlan_tables: no inputs to merge!')

    if args.o and os.path.exists(args.o) and not args.overwrite:
        sys.exit(f'merge_metaphlan_tables: output file "{args.o}" exists; use --overwrite to replace it.')

    merge(args.aistms, open(args.o, 'w') if args.o else sys.stdout, args.gtdb_profiles)


if __name__ == '__main__':
    main()

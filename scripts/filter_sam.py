#!/usr/bin/env python3
"""
This program is written to replace grep -f which
runs out of memory on large files
"""

import sys
import argparse

# cmdline arguments
parser = argparse.ArgumentParser(description="subset SAM file to reads "
  "in read_list, read from stdin and write to stdout")
parser.add_argument("read_list", help="file with read names")
group = parser.add_argument("-n", "--negate", action='store_true',
  help="keep reads which are not in read_list")
args = parser.parse_args()

with open(args.read_list) as fid:
    rset = set(line.strip() for line in fid)

for line in sys.stdin:
    if line.startswith("@"):
        sys.stdout.write(line)
        continue
    S = line.split(sep="\t", maxsplit=1)
    if (S[0] in rset) != args.negate:
        sys.stdout.write(line)


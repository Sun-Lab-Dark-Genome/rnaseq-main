#!/usr/bin/env python3

import sys
import warnings

for line in sys.stdin:
    S = line.split()
    if len(S) != 4 or S[-1] == "NA":
        warnings.warn(f"Malformed SNV line: {line}")
        continue
    L = S[1].rsplit("_", 3)
    pos = L[1]
    contig = L[0]
    ref = L[2]
    alt = L[3]
    sys.stdout.write("\t".join((S[0], S[1], contig, pos, ref, alt, S[2], S[3]))+"\n")

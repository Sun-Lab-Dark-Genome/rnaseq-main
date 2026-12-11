#!/usr/bin/env python3

"""
This script renames contigs in a GTF or SAF file from alt names
to UCSC names to make gencode annotation compatible with UCSC genome.
Input:
(1) chromAlias file from UCSC (e.g., for hg38.p13 it is at
  https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/p13/hg38.p13.chromAlias.txt)
(2) GTF (e.g., https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_39/gencode.v39.primary_assembly.annotation.gtf.gz
  for gencode release 39, hg38.p13)
"""

import sys, os

# === aux functions ===
def replace_gtf(line, cname):
    if line.startswith("#"):
        return line
    S = line.split(sep=None, maxsplit=1)
    ch = cname[S[0]]
    return "{}\t{}".format(ch, S[1])

def replace_saf(line, cname):
    if line.startswith("#"):
        return line
    S = line.split(sep=None, maxsplit=2)
    if S[1].lower() == "chr":
        return line
    ch = cname[S[1]]
    return "{}\t{}\t{}".format(S[0], ch, S[2])
# === end aux functions ===

cname = dict()
with open(sys.argv[1]) as fid:
    for line in fid:
        S = line.split()
        for alias in S[1:]:
            cname[alias] = S[0]
        cname[S[0]] = S[0]

annot_name = sys.argv[2]
bn, ext = os.path.splitext(annot_name)
replace_fn = replace_gtf if ext.lower() == ".gtf" else replace_saf

with open(sys.argv[2]) as fid:
    for line in fid:
        sys.stdout.write(replace_fn(line, cname))

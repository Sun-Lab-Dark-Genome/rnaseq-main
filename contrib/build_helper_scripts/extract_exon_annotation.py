#!/usr/bin/env python3
"""
Build exon annotation from the gtf file
Argument: <gtf file name>
Exon IDs a reformatted to include chr, start and end 
  to ensure uniqueness
"""

import sys

ed = dict()

try:
    ifn = sys.argv[1]
except IndexError:
    ifn = "genes.gtf"  # fallback

with open(ifn) as fid:
    for line in fid:
        if line.startswith("#"):
            continue
        S = line.split('\t')
        if S[2] != "exon":
            continue
        T = S[8].strip().split(";")
        F = dict(x.strip().split() for x in T if not x.isspace() and x)
        try:
            gid = F['gene_id'].replace('"', "")
            eid = F['exon_id']
        except KeyError:
            continue
        else:
            ch = S[0]
            start = int(S[3])
            end = int(S[4])
            # we use this id to ensure uniqueness
            eid_long = "{}.{}.{}.{}".format(eid, ch, start, end)
            eid_long = eid_long.replace('"', '')
            ed[eid_long] = "{}\t{}\t{}\t{}".format(ch, start, end, gid)
    print("exon.id\tchr\tstart\tend\tgene.id")
    for eid, gid in ed.items():
        print("{}\t{}".format(eid, gid))


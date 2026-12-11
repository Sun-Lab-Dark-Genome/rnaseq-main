#!/usr/bin/env python3

import sys
from collections import Counter
import pysam

try:
    MIN_BQ = int(sys.argv[1])
except:
    sys.stderr.write("WARNING: Minimal base quality for neoantigen "
    "reads not set, using 0\n")
    MIN_BQ = 0

af = pysam.AlignmentFile("SNP.bam", "rb")

# identify the relevant genes
with open("SNP.tsv") as fid:
    gene_set = set(line.split()[7] for line in fid)

# identify reads assigned to these genes
def assignment_generator():
    with open("atable.txt") as fid:
        for line in fid:
            S = line.split()
            yield S[0], S[1]
atable = {rid:gid for rid, gid in assignment_generator() if gid in gene_set}

# pileup to compute read counts
def format_output(ct, ref, alt):
    nonref_set = set("ACGT").difference(set((ref, alt)))
    nonref_chars = sorted(nonref_set)
    nr_ref = ct[ref]
    nr_alt = ct[alt]
    nr_nonref = sum(ct[ch] for ch in nonref_chars)
    if nr_nonref:
        nonref_detail = ",".join(["{}:{}".format(ch, ct[ch]) for ch in
            nonref_chars if ct[ch]])
    else:
        nonref_detail = "."
    out = "{}\t{}\t{}\t{}".format(nr_ref, nr_alt, nr_nonref, nonref_detail)
    return out

with open("SNP.tsv") as fid:
    for line in fid:
        S = line.split()
        contig = S[2]
        end = int(S[3])
        start = end - 1
        ref = S[4].upper()
        alt = S[5].upper()
        gene_id = S[7]
        for puc in af.pileup(contig=contig, start=start, end=end,
        truncate=True, ignore_overlap=True, max_depth=1000000):
            # loop will end exactly after one iteration
            ct = Counter([ch.upper() for ch, Q in zip(puc.get_query_sequences(),
                puc.get_query_qualities()) if Q >= MIN_BQ])
            ct_repr = format_output(ct, ref, alt)
            ct = Counter([ch.upper() for ch, Q, rid in zip(puc.get_query_sequences(),
                puc.get_query_qualities(), puc.get_query_names()) if Q >= MIN_BQ
                and atable.get(rid)==gene_id])
            ct_repr_strict = format_output(ct, ref, alt)
            sys.stdout.write("{}\t{}\t{}\n".format(line.strip(), 
                ct_repr, ct_repr_strict))


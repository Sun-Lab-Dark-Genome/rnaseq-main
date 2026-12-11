#!/usr/bin/env python3

NUM_READS=10000

import sys
from itertools import islice
from Bio import SeqIO

def max_read_length(fname):
    read_format = "fastq" if fname.lower().endswith("q") else "fasta"
    seq_iter = SeqIO.parse(fname, read_format)
    max_length = max(len(rec) for rec in islice(seq_iter, NUM_READS))
    return max_length

read_length = max(max_read_length(fname) for fname in sys.argv[1:])
print(read_length)


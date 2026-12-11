#!/usr/bin/env python3

import sys
from itertools import islice
import argparse
from Bio import SeqIO

class FQRead:
    """
    FASTQ read
    """
    def __init__(self, s1, s2, s3, s4):
        """
        Init from the four lines
        """
        self.data = ''.join((s1, s2, s3, s4))
        try:
            self.id = s1.split()[0][1:]
        except:
            self.id = s1
            #sys.stderr.write("ERR " + s1)
    
    def __str__(self):
        return self.data

def FQi(fn):
    with open(fn, 'r') as fh:
        while True:
            try:
                s1 = next(fh)
                s2 = next(fh)
                s3 = next(fh)
                s4 = next(fh)
                fq_rec = FQRead(s1, s2, s3, s4)
                yield fq_rec
            except StopIteration:
                break

# cmdline arguments
parser = argparse.ArgumentParser()
parser.add_argument("infile", help="input fq/fa file")
group = parser.add_mutually_exclusive_group()
group.add_argument("-n", "--num-reads", type=int,
  help="number of reads to subset to")
group.add_argument("-a", "--assigned", 
  help="file with the list of assigned reads which are to be removed")
args = parser.parse_args()

format = "fasta" if args.infile.lower().endswith("a") else "fastq"

if format == "fasta":
    if args.assigned is not None:
        id_set = set(line.strip() for line in open(args.assigned))
        ri = (rec for rec in SeqIO.parse(args.infile, "fasta")
              if rec.id not in id_set)
    else:
        ri = islice(SeqIO.parse(args.infile, "fasta"), args.num_reads)
    SeqIO.write(ri, sys.stdout, "fasta")
else:
    # we use a faster parser for FASTQ files
    if args.assigned is not None:
        id_set = set(line.strip() for line in open(args.assigned))
        fq_iter = (fq_rec for fq_rec in FQi(args.infile) 
               if fq_rec.id not in id_set)
    else:
        fq_iter = islice(FQi(args.infile), args.num_reads)
    for fq_rec in fq_iter:
        sys.stdout.write(str(fq_rec))

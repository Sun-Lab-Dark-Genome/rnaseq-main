#!/usr/bin/env python

"""
writes genes.gtf, sequence.fa -- for the consensus sequences
annot.tsv -- annotation for repeats

"""

import sys, gzip
from collections import defaultdict
import argparse
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

# command line arguments
parser = argparse.ArgumentParser(description="Preprocess DFAM "
                                 "EMBL and hits files")
parser.add_argument("embl", help="EMBL file")
parser.add_argument("hits_gz", help="gzipped hits file")

args = parser.parse_args()

ALN_DIST = 10

fh_saf = open("rm.saf", "w")
fh_annot = open("annot.tsv", "w")
fh_gtf = open("genes.gtf", "w")
fh_fa = open("sequence.fa", "w")

# === read EMBL file ===
nh = dict()  # hash of names -- missed by Biopython's EMBL parser
with open(args.embl, 'r') as fid:
    rid = ""
    acc = ""
    nm = ""
    for line in fid:
        S = line.split()
        if S[0] == "ID":
            rid = S[1].strip(";")
            nm = ""
            acc = ""
        elif S[0] == "AC":
            acc = S[1].strip(";")
        elif S[0] == "NM":
            nm = S[1]
        elif S[0] == "//":
            # end of the record
            assert rid == acc
            nh[rid] = nm

rl = list(SeqIO.parse(args.embl, "embl"))

def remove_version(accno):
    return accno.split(".")[0]

embl_id_set = set(remove_version(r.id) for r in rl)
# === done reading EMBL file ===

class RE:
    """
    annotated locus for a repeat element
    """
    def __init__(self, line):
        S = line.split()
        self.ch = S[0].decode("ASCII")
        self.accno = S[1].decode("ASCII")
        self.name = S[2].decode("ASCII")
        self.strand = S[8].decode("ASCII")
        self.start = int(S[9])
        self.end = int(S[10])
        self.estart = int(S[11])
        self.eend = int(S[12])


def merged_locus_iter(aln_list):
    aln_list.sort(key=lambda re:re.eend)
    aln_list.sort(key=lambda re:re.estart)
    aln_list.sort(key=lambda re:re.ch)
    adjacent_alns = list()
    for aln in aln_list:
        if not adjacent_alns:
            adjacent_alns = [aln]
            continue
        prev = adjacent_alns[-1]
        if aln.ch == prev.ch and aln.estart - prev.eend - 1 <= ALN_DIST:
            adjacent_alns.append(aln)
        else:
            start = min(re.start for re in adjacent_alns)
            end = max(re.end for re in adjacent_alns)
            yield prev.ch, start, end, prev.strand
            adjacent_alns = [aln]
    if adjacent_alns:
        prev = adjacent_alns[-1]
        start = min(re.start for re in adjacent_alns)
        end = max(re.end for re in adjacent_alns)
        yield prev.ch, start, end, prev.strand


# read the hits   
ad = defaultdict(list)

with gzip.open(args.hits_gz, 'rb') as fid:
    for line in fid:
        if line.startswith(b"#"):
            continue
        re = RE(line)
        ad[remove_version(re.accno)].append(re)

# write the hits
missing_accno = set()
present_accno = set()
fh_saf.write("GeneID\tChr\tStart\tEnd\tStrand\n")
for accno, aln_list in ad.items():
    if accno not in embl_id_set and accno not in missing_accno:
        sys.stderr.write("WARNING: {} missing from EMBL file\n".format(accno))
        missing_accno.add(accno)
        continue
    present_accno.add(accno)
    pos_list = [re for re in aln_list if re.strand == "+"]
    for ch, start, end, strand in merged_locus_iter(pos_list):
        fh_saf.write("{}\t{}\t{}\t{}\t{}\n".format(accno, ch, start, 
            end, strand))
    neg_list = [re for re in aln_list if re.strand == "-"]
    for ch, start, end, strand in merged_locus_iter(neg_list):
        # swap start and end
        fh_saf.write("{}\t{}\t{}\t{}\t{}\n".format(accno, ch, end, 
            start, strand))

# write FASTA
rl_present = [SeqRecord(r.seq, id=remove_version(r.id)) for r in rl
    if remove_version(r.id) in present_accno]
SeqIO.write(rl_present, fh_fa, "fasta")

# write dummy GTF
for rec in rl_present:
    gene = rec.id
    end = len(rec)
    attr = 'exon_number "1"; gene_id "{}";'.format(gene)
    gtf_line = '{}\tembl2gtf\texon\t1\t{}\t.\t+\t.\t{}\n'.format(
        rec.id, end, attr)
    fh_gtf.write(gtf_line)

# write annotation
for rec in rl:
    gene_id = remove_version(rec.id)
    if gene_id not in present_accno:
        continue
    rtype = ";".join(rec.annotations['keywords']).strip("/")
    if not rtype:
        rtype = "repeat_element"
    description = rec.description
    repbase_kwd = [x for x in rec.dbxrefs if
                x.lower().strip().startswith("repbase")]
    if repbase_kwd:
        description += "({})".format(repbase_kwd[0])
    annot = "{}\t{}\tREP\t{}\t{}\t{}\t{}\tNA\tNA\tNA\n".format(
        gene_id, gene_id, nh[gene_id], rtype, len(rec), description)
    fh_annot.write(annot)

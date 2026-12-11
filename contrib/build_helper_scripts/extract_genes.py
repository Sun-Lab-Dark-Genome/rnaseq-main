#!/usr/bin/env python3

from collections import defaultdict
from Bio import SeqIO
from Bio.Seq import reverse_complement


class GenomeFeature:
    """
    Represents a line in the annotation
    """
    
    def __init__(self, line):
        """
        Init from a line in GTF file
        """
        S = line.split('\t')
        self.seqname = S[0].strip("'\"")
        self.feature = S[2].strip("'\"")
        self.start = int(S[3])
        self.end = int(S[4])
        self.strand = S[6].strip("'\"")
        T = S[8].strip().split(";")
        F = dict(x.strip().split() for x in T if not x.isspace() and x)
        self.gene_id = F.get("gene_id", "").strip("'\"")
        self.symbol = F.get("gene_name", "").upper().strip("'\"")
        try:
            self.gene_type = F["gene_type"].strip("'\"")
        except KeyError:
            self.gene_type = F.get("gene_biotype", "").strip("'\"")
        self.transcript_id = F.get("transcript_id", "").strip("'\"")
        self.transcript_name = F.get("transcript_name", "").strip("'\"")
        self.exon_number = int(F.get("exon_number", "0").strip("'\""))

    def extract(self, seqd):
        """
        Extract sequence corresponding to the feature
        """
        try:
            seq = seqd[self.seqname][self.start-1:self.end]
        except:
            seq = ""
        if self.strand == "-":
            seq = reverse_complement(seq)
        return seq
        

# read the genome
sequence = dict((rec.id, str(rec.seq)) for rec in SeqIO.parse("sequence.fa",
                "fasta"))

# read the annotation
with open("genes.gtf") as fid:
    FL = [GenomeFeature(line) for line in fid]

#transcript_list = [x for x in FL if x.feature == "transcript"]
#exon_list = [x for x in FL if x.feature == "exon"]

# set of exons and transcripts for each gene
td = defaultdict(set)
ed = defaultdict(set)

for x in FL:
    if x.feature == "exon":
        ed[x.gene_id].add(x)
    elif x.feature == "transcript":
        td[x.gene_id].add(x)

for g in sorted(ed.keys()):
    if not g:
        continue
    for t in td[g]:
        header = ">{}:{}:{}:{}:{}:{}:{}\n".format(t.gene_id, t.symbol, 
            t.transcript_name, t.transcript_id, t.seqname, t.start,
            t.end)
        exon_list = [x for x in ed[g] if x.transcript_id == t.transcript_id]
        exon_list.sort(key = lambda e: e.exon_number)
        seq = ''.join((e.extract(sequence) for e in exon_list))
        if seq:
            print(header, end=' ')
            print(seq)

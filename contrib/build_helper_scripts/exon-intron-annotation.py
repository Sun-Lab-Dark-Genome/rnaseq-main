#!/usr/bin/env python3

import sys
from collections import defaultdict, deque
from operator import itemgetter

EXT_LENGTH = 100
HALF_INT_LENGTH = 10

class GenomeFeature:
    """
    Represents a line in the annotation
    """
    
    def __init__(self, line):
        """
        Init from a line in GTF file
        """
        S = line.split('\t')
        self.contig = S[0].strip("'\"")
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

# read the annotation
with open("genes.gtf") as fid:
    FL = [GenomeFeature(line) for line in fid if not line.startswith("#")]
# transcript_list = [x for x in FL if x.feature == "transcript"]
# exon_list = [x for x in FL if x.feature == "exon"]

# set of exons and transcripts for each gene
td = defaultdict(set)
ed = defaultdict(set)

for x in FL:
    if x.feature == "exon":
        ed[x.transcript_id].add(x)
    elif x.feature == "transcript":
        td[x.gene_id].add(x)

def junction_list_for_transcript(transcript, ed):
    """
    junction entry is a tuple (contig, pos, L/R, strand)
    """
    exon_list = ed[transcript]
    N = max(x.exon_number for x in exon_list)
    n = min(x.exon_number for x in exon_list)
    for x in exon_list:
        if x.end - x.start + 1 < HALF_INT_LENGTH:
            # too short
            continue
        if x.exon_number == n:
            yield ((x.contig, x.end, "L", x.strand) if x.strand == "+" 
            else (x.contig, x.start, "R", x.strand))
        elif x.exon_number == N:
            yield ((x.contig, x.start, "R", x.strand) if x.strand == "+" 
            else (x.contig, x.end, "L", x.strand))
        elif x.exon_number:
            yield (x.contig, x.start, "R", x.strand)
            yield (x.contig, x.end, "L", x.strand)

junction_set = set()
for transcript in ed.keys():
    junction_set.update(junction_list_for_transcript(transcript, ed))
junction_list = sorted(junction_set, key=itemgetter(1))
junction_list.sort(key=itemgetter(0))

exon_list = list()
for v in ed.values():
    exon_list.extend(v)
exon_list.sort(key=lambda x:x.end)
exon_list.sort(key=lambda x:x.start)
exon_list.sort(key=lambda x:x.contig)

def intersect_iter(junction_list, exon_list):
    """
    Go through the sorted lists and identify intersecting elements
    """
    exon_iter = iter(exon_list)
    d = deque()
    for j in junction_list:
        while not d or not (d[-1].contig, d[-1].start) > (j[0], 
        j[1] + EXT_LENGTH + 1):
            try:
                e = next(exon_iter)
            except StopIteration:
                break
            if not (e.contig, e.end) < (j[0], j[1] - EXT_LENGTH - 1):
                d.append(e)
        while d and (d[0].contig, d[0].end) < (j[0], j[1] - EXT_LENGTH - 1):
            d.popleft()
        intersecting_exons = tuple()
        for e in d:
            if e.contig == j[0] and (e.start - EXT_LENGTH -1 <= j[1] <= 
            e.end + EXT_LENGTH + 1):
                intersecting_exons += e,
        yield j, intersecting_exons

N = 0
sys.stdout.write("GeneID\tChr\tStart\tEnd\tStrand\n")
for j, intersecting_exons in intersect_iter(junction_list, exon_list):
    for e in intersecting_exons:
        # check for intersection
        if j[2] == "R" and e.start == j[1] and j[3] == e.strand:
            # exon to the right, same strand -- OK
            continue
        if j[2] == "L" and e.end == j[1] and j[3] == e.strand:
            # exon to the left, same strand -- OK
            continue
        # unexpected exon
        break
    else:
        # no unexpected exons found
        start = j[1] - HALF_INT_LENGTH + (j[2]=="L")
        end = j[1] + HALF_INT_LENGTH - (j[2] == "R")
        N += 1
        sys.stdout.write("JCT.{}\t{}\t{}\t{}\t{}\n".format(N, j[0], 
           start, end, j[3]))

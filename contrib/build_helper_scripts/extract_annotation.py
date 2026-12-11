#!/usr/bin/env python3

import sys
from collections import defaultdict

ch = defaultdict(lambda: "NA")
sym = defaultdict(lambda: "NA")
gt = defaultdict(lambda: "NA")

with open(sys.argv[1]) as fid:
    for line in fid:
        if line.startswith("#"):
            continue
        S = line.split('\t')
        if S[2] != "gene":
            continue
        T = S[8].strip().split(";")
        F = dict(x.strip().split() for x in T if not x.isspace() and x)
        try:
            gid = F['gene_id']
        except KeyError:
            continue
        else:
            ch[gid] = S[0].replace("chr", "")
            sym[gid] = F.get("gene_name", "NA").upper()
            gt[gid] = F.get("gene_type", F.get("gene_biotype", "NA"))

# output the results
print ("gene.id\tensembl.gene.id\tchr\tgene.symbol\tgene.type\tlength\t"
       "description\tentrez.gene.id\tuniprot.id\tgo.gene.id" )
for gid in sorted(ch.keys()):
    print("{}\tNA\t{}\t{}\t{}\tNA\tNA\tNA\tNA\tNA".format(gid, ch.get(gid, "NA"),
        sym.get(gid, "NA"), gt.get(gid, "NA")))

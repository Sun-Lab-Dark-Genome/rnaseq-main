#!/usr/bin/Rscript

library(edgeR)

options(stringsAsFactors = F)

ct <- read.delim("CT/counts.tsv", sep="")

# read annotaion
annot<-read.delim('annot.tsv')
ix<-!duplicated(annot$gene.id)
annot<-annot[ix,]
rownames(annot)<-annot$gene.id

ix_coding <- annot$gene.type=="protein_coding"
gs_coding <- annot$gene.id[ix_coding]
ix_ct<- ct$gene.id %in% gs_coding
ct_coding <- ct[ix_ct,]

try({
  ix_rrna <- annot$gene.type=="rRNA"
  gs_rrna <- annot$gene.id[ix_rrna]
  ix_ct<- ct$gene.id %in% gs_rrna
  ct_rrna <- ct[ix_ct,]
})

CT <- NULL
CT$total_reads <- colSums(ct[,2:ncol(ct)])
try(CT$rRNA <- colSums(ct_rrna[,2:ncol(ct)]))
CT$total_coding <- colSums(ct_coding[,2:ncol(ct)])

CT <- as.data.frame(CT)
CT <- CT / 1.e6
CT$sample <- rownames(CT)

annot.hs <- annot[grep("^ENSG", annot$gene.id),]
annot.mm <- annot[grep("^ENSMU", annot$gene.id),]

CT$total_hs <- colSums(ct[ct$gene.id %in% annot.hs$gene.id, 2:ncol(ct)]) / 1e6
CT$total_mm <- colSums(ct[ct$gene.id %in% annot.mm$gene.id, 2:ncol(ct)]) / 1e6

gapdh.hs <- annot.hs$gene.id[annot.hs$gene.symbol == "GAPDH" & 
                            annot.hs$gene.type == "protein_coding"]
gapdh.mm <- annot.mm$gene.id[annot.mm$gene.symbol == "GAPDH" & 
                               annot.mm$gene.type == "protein_coding"]
act.hs <- annot.hs$gene.id[annot.hs$gene.symbol == "ACTB" & 
                               annot.hs$gene.type == "protein_coding"]
act.mm <- annot.mm$gene.id[annot.mm$gene.symbol == "ACTB" & 
                               annot.mm$gene.type == "protein_coding"]
rownames(ct) <- ct$gene.id
CT$GAPDH.hs <- as.numeric(ct[gapdh.hs, 2:ncol(ct)])
CT$GAPDH.mm <- as.numeric(ct[gapdh.mm, 2:ncol(ct)])
CT$GAPDH.hs2mm <- CT$GAPDH.hs / CT$GAPDH.mm
CT$ACTB.hs <- as.numeric(ct[act.hs, 2:ncol(ct)])
CT$ACTB.mm <- as.numeric(ct[act.mm, 2:ncol(ct)])
CT$ACTB.hs2mm <- CT$ACTB.hs / CT$ACTB.mm

write.table(CT, "qc_xg.tsv", sep="\t", row.names=FALSE)


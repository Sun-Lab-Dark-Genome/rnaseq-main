#!/usr/bin/Rscript

# merge counts for elements which have the same name 
# in all-uppercase and not all-uppercase; e.g.,
# merge L2b and L2B -> L2B
# Does not work when 
# * there are more than two elements: e.g., 
#   L2b, l2b, L2B -- only one of L2b and l2b will be merged,
#   the other one will be lost
# * none of the two elements are all-uppercase; e.g.,
#   L2b, l2b -- will be left as is

args <- commandArgs(trailingOnly = TRUE)

options(stringsAsFactors = F)

ifn <- args[1]

ct <- read.delim(ifn, row.names = 1)

rn <- rownames(ct)
RN <- toupper(rn)
ix <- rn != RN

gs <- rn[ix]
GS <- RN[ix]
# pick those genes whose uppercase name is already present
ix <- GS %in% rn
GS <- GS[ix]
gs <- gs[ix]

ct.lc <- ct[gs,]
rownames(ct.lc) <- GS
ct.uc <- ct[!(rownames(ct) %in% gs),]

ix <- match(GS, rownames(ct.uc))
ct.uc[ix,] <- ct.uc[ix,] + ct.lc

# overwrite the counts table
ct.uc.df <- data.frame(gene.id=rownames(ct.uc,), ct.uc)
write.table(ct.uc.df, ifn, sep = "\t", quote = F, row.names = F)

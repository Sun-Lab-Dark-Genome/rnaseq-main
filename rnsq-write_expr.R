#!/usr/bin/Rscript

options(stringsAsFactors = F)
library(edgeR)

dir.create("expr", showWarnings = F, mode = "0750")

ct <- read.delim("CT/counts.tsv", sep="", row.names = 1)

annotate_expr <- function(E, annot) {
  ix <- match(rownames(E), annot$gene.id)
  annot <- annot[ix,]
  annot$gene.id <- rownames(E) # repair possible NA's
  EE <- cbind(annot, E)
  invisible(EE)
}

# read annotaion
annot<-read.delim('annot.tsv')

# read QC file, it has eff. library sizes
qc <- read.delim(file="qc.tsv")

# compute expression
ix <- qc$QC == "OK"
qc <-  qc[ix,]
ct <- ct[, qc$sample]
x <- DGEList(counts=ct)
lib.size <- qc$eff.lib.size * 1e6 + 1
x$samples$lib.size <- lib.size
isexpr <- rowSums(cpm(x, lib.size=lib.size) > 1) >= 2
x <- x[isexpr,]

E <- cpm(x, log = T, prior.count = 0.5)
#E <- t(log2(t(x$counts + 0.5)/(lib.size + 1) * 1e+06))

gs_coding <- annot$gene.id[annot$chr != "REP" & annot$gene.type == "protein_coding"]
gs_nc <- annot$gene.id[annot$chr != "REP" & annot$gene.type != "protein_coding"]
gs_non_rep <- union(gs_nc, gs_coding)

E_rep <- E[!(rownames(E) %in% gs_non_rep),]
E_nc <- E[rownames(E) %in% gs_nc,]
E_coding <- E[rownames(E) %in% gs_coding,]

# write to file
write_to_tsv <- function(E, ofn) {
  E.df <- data.frame(gene.id=rownames(E), E)
  write.table(E.df, ofn, sep = "\t", row.names = FALSE, quote = FALSE)
}

write_to_tsv(E, "expr/expr_all.tsv")
write_to_tsv(E_coding, "expr/expr_coding.tsv")

E_C <- annotate_expr(E_coding, annot)
write.table(E_C, "expr/expr_annot_coding.tsv", sep="\t", row.names = F, quote=F)

write_to_tsv(E_nc, "expr/expr_nc.tsv")

E_NC <- annotate_expr(E_nc, annot)
write.table(E_NC, "expr/expr_annot_non_coding.tsv", sep="\t", row.names = F,
            quote=F)

write_to_tsv(E_rep, "expr/expr_rep.tsv")

E_REP <- annotate_expr(E_rep, annot)
ix <- order(E_REP$gene.id)
E_REP <- E_REP[ix,]
write.table(E_REP, "expr/expr_annot_rep.tsv", sep="\t", row.names = F, quote=F)

# FPKM
annot <- annot[!is.na(annot$length),]
annot <- annot[annot$chr != "REP",]
annot <- annot[annot$gene.id %in% rownames(x),]
x <- x[annot$gene.id,]

E <- rpkm(x, gene.length = annot$length)
EA <- cbind(annot, E)
write.table(EA, "expr/fpkm_annot.tsv", row.names = F, quote = F, sep = "\t")

TPM <- t( t(E) / colSums(E) ) * 1e6
TPM <- cbind(annot, TPM)
write.table(TPM, "expr/tpm_annot.tsv", row.names = F, quote = F, sep = "\t")

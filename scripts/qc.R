#!/usr/bin/Rscript

library(edgeR)

options(stringsAsFactors = F)

ct <- read.delim("CT/counts.tsv", row.names = 1)

# read annotaion
annot<-read.delim('annot.tsv')
ix<-!duplicated(annot$gene.id)
annot<-annot[ix,]
rownames(annot)<-annot$gene.id

ix_coding <- annot$gene.type=="protein_coding"
gs_coding <- annot$gene.id[ix_coding]
ix_ct<- rownames(ct) %in% gs_coding
ct_coding <- ct[ix_ct,]

try({
  # count both rRNA and mt_rRNA
  ix_rrna <- grep("rRNA", annot$gene.type)
  gs_rrna <- annot$gene.id[ix_rrna]
  ix_ct<- rownames(ct) %in% gs_rrna
  ct_rrna <- ct[ix_ct,]
})

try({
  ix_mito <- (annot$chr %in% c("M", "MT", "chrM", "chrMT") & annot$gene.type
    == "protein_coding")
  ix_mito[is.na(ix_mito)] <- FALSE
  ct_mito <- ct[ix_mito,]
})

CT <- NULL
CT$sample <- colnames(ct)
try({
  X <- read.delim("nr_total.tsv", col.names = c("pre.sample", "total.reads"),
                  header = FALSE)
  X$sample <- make.names(X$pre.sample)
  ix <- match(CT$sample, X$sample)
  CT$input.reads <- X$total.reads[ix]
})
try({
  X <- read.delim("nr_um.tsv", col.names = c("pre.sample", "um.reads"),
                  head=FALSE)
  X$sample <- make.names(X$pre.sample)
  ix <- match(CT$sample, X$sample)
  CT$uniquely.mapped <- X$um.reads[ix]
})
CT$total.counts <- colSums(ct) / 1.e6
try(CT$rRNA <- colSums(ct_rrna) / 1.e6)
try(CT$mito.coding <- colSums(ct_mito) / 1.e6)
CT$coding <- colSums(ct_coding) / 1.e6

CT <- as.data.frame(CT)
# CT$QC <- CT$coding_expr > 40.
# ix <- CT$QC
# CT$QC[ix] <- "OK"
# CT$QC[!ix] <- "FAIL"

x <- DGEList(ct_coding)
# modify arguments to calcNormFactors below
# to match your needs
x <- calcNormFactors(x, method = "TMMwsp")

CT$norm.factor <- x$samples$norm.factors
CT$eff.lib.size <- with(x$samples, norm.factors * lib.size) / 1.e6

for (fname in c(Sys.glob("CT/counts_jct_*.tsv"),
Sys.glob("CT/counts_unassigned_rev_*.tsv"))) {
  bn <- sub("^CT/counts_", "", fname)
  bn <- sub(".tsv$", "", bn)
  qc.type <- sub("_[^_]+$", "", bn)
  ct_jct <- read.delim(fname, row.names = 1)
  ct_jct.total <- colSums(ct_jct)
  CT[[qc.type]] <- ct_jct.total[CT$sample] / CT$eff.lib.size / 1e3
}

CT$QC <- "OK"

write.table(CT, "qc.tsv", sep="\t", row.names=FALSE)

# add annotation to the counts
ix <- match(rownames(ct), annot$gene.id)
annot <- annot[ix,]
annot$gene.id <- rownames(ct)
ct <- cbind(annot, ct)
write.table(ct, "CT/counts_annot.tsv", quote = F, sep = "\t", row.names = F)

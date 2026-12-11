#!/usr/bin/Rscript

options(stringsAsFactors = F)

# cmd line args: snp_file_name sample_name annotation_file
args = commandArgs(trailingOnly=TRUE)

SNP <- read.delim(args[1], header = F, col.names = c("sample", "snp.id",
  "gene.symbol"))
sample <- args[2]
annot <- read.delim(args[3])

SNP <- SNP[SNP$sample == sample,]
annot <- annot[annot$gene.type == "protein_coding",]
ix <- match(toupper(SNP$gene.symbol), toupper(annot$gene.symbol))
SNP$gene.id <- annot$gene.id[ix]

# output: SNPs speficic to this sample with added gene.id
write.table(SNP, stdout(), sep = "\t", quote = F, row.names = F, col.names = F)

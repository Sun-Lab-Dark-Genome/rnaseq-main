#!/usr/bin/Rscript

library(gplots)
library(viridisLite)

par(pty="s")
options(stringsAsFactors = F)

args <- commandArgs(trailingOnly = TRUE)
MAIN_DB <- args[1]
MAIN_DB_REGEX <- sprintf("/%s/ct_dd.txt.gz", MAIN_DB)

sample_list <- NULL
median_degen <- NULL

wildcard_path <- sprintf("mapping/*/%s/ct_dd.txt.gz", MAIN_DB)
for (fn in Sys.glob(wildcard_path)) {
  sn <- sub(MAIN_DB_REGEX, "", fn)
  sn <- sub("^mapping/", "", sn)
  sn <- sub(MAIN_DB_REGEX, "", sn)
  X <- read.table(gzfile(fn), header = T, comment.char = "#")
  ix <- X$subset.bam > 0 & X$rd.bam > 0
  if (sum(ix) < 10) {
    # less than 10 genes with non-zero counts, skip this sample
    next
  }
  X <- X[ix,]
  ct.all <- X$subset.bam
  ct.rmdup <- X$rd.bam
  # difference of logs
  ld <- log2(ct.all) - log2(ct.rmdup)
  d <- density(ld)
  plot(d, main = paste(sn, ", density plot of counts ratio", sep = ""), 
       xlab = 'log2(all reads/deduplicated)', lwd=2, col='darkblue')
  mean.ratio <- 2^mean(ld)
  median.ratio <- 2^median(ld)
  legend('topright', c(sprintf("median ratio = %1.1f", median.ratio),
                       sprintf("mean ratio = %1.1f", mean.ratio)))
  # counts plot
  plot(ct.all, ct.rmdup, log = 'xy', pch='.', cex=2, col='darkblue',
       main=paste(sn, ", counts scatter plot", sep = ""),
       xlab = "counts, all reads", ylab = "counts, deduplicated")
  abline(a=0, b=1, lwd=1)
  # hist2d
  M <- log10(max(c(ct.all, ct.rmdup))) + 0.1
  hist2d(log10(ct.all), log10(ct.rmdup), nbins=50, 
         col = magma(255, direction = -1),
         main=paste(sn, ", 2D density plot of counts", sep = ""), 
         xlab = 'log10(counts, all reads)', 
         ylab = 'log10(counts, deduplicated)',
         FUN = function(x){log(length(x)+1)},
         xlim=c(0,M), ylim=c(0,M))
  abline(a=0, b=1, lwd=1)
  # data for QC file
  sample_list <- c(sample_list, sn)
  median_degen <- c(median_degen, median.ratio)
}

# amend the QC file
sample_list <- make.names(sample_list)
qc <- read.delim("qc.tsv")
ix <- match(qc$sample, sample_list)
qc$median.degeneracy <- median_degen[ix]
qc$coding.dedup <- qc$coding / qc$median.degeneracy
write.table(qc, "qc.tsv", sep = "\t", row.names = FALSE)

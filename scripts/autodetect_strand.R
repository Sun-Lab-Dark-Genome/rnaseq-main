#!/usr/bin/Rscript

options(stringsAsFactors = F)

library(optparse)
library(Rsubread)

option_list <- list( 
  make_option(c("-a", "--annotation"),
    help="annotation, used to subset to coding genes only", metavar="file"),
  make_option(c("-c", "--countReadPairs"), action = 'store_true',
    default=FALSE, help="dummy option for compatibility with featureCounts"),
  make_option(c("-f", "--fraction-of-unstranded"), type="double", default=0.8, 
    help="low cutoff for standard deviation of expression [default %default]",
    metavar="number"),
  make_option(c("-g", "--gtf"), help="GTF annotation", metavar="file"),
  make_option(c("-n", "--nthreads"), type="integer", default=1, 
    help="parallel threads to use",
    metavar="number"),
  make_option(c("-o", "--output-file"), default="strand.txt", 
    help="output file [default %default]", metavar="FILE"),
  make_option(c("-p", "--paired-end"), action = 'store_true',
    default=FALSE, help="reads are paired end"),
  make_option(c("-s", "--alignment-file"), default="Aligned.out.sam",
    help="alignment file [default %default]", metavar="file")
)

opt <- parse_args(OptionParser(option_list=option_list), 
                  convert_hyphens_to_underscores = TRUE)
# === done parsing options ===

read_number_sum <- function(fc, gs.coding) {
  ct <- fc$counts
  if (!is.null(gs.coding)) {
    ct <- ct[rownames(ct) %in% gs.coding,]
  }
  total_reads <- as.integer(sum(ct))
}

gs.coding <- NULL
if (!is.null(opt$annotation)) {
  annotation <- read.delim(opt$annotation)
  gs.coding <- annotation$gene.id[annotation$gene.type == "protein_coding"]
}

# === apply featureCounts and detect the strand ===
fc <- featureCounts(opt$alignment_file, annot.ext=opt$gtf,
   isPairedEnd = opt$paired_end, isGTFAnnotationFile=TRUE,
   strandSpecific=0, nthreads=opt$nthreads, autosort=FALSE)
N0 <- read_number_sum(fc, gs.coding)

fc <- featureCounts(opt$alignment_file, annot.ext=opt$gtf,
   isPairedEnd = opt$paired_end, isGTFAnnotationFile=TRUE,
   strandSpecific=1, nthreads=opt$nthreads, autosort=FALSE)
N1 <- read_number_sum(fc, gs.coding)

fc <- featureCounts(opt$alignment_file, annot.ext=opt$gtf,
  isPairedEnd = opt$paired_end, isGTFAnnotationFile=TRUE,
  strandSpecific=2, nthreads=opt$nthreads, autosort=FALSE)
N2 <- read_number_sum(fc, gs.coding)

k <- 0
if (N1 >= opt$fraction_of_unstranded * N0 & N1 > N2) {
   k <- 1
} else if (N2 >= opt$fraction_of_unstranded * N0 & N2 > N1) {
   k <- 2
}
write(k, opt$output_file)

# debug output
print(sprintf(
  "strand autodetection: %d/%d/%d reads with strand 0/1/2; strand detected as %d",
  N0, N1, N2, k))


#!/usr/bin/Rscript

options(stringsAsFactors = F)

library(optparse)
library(edgeR)
library(GSVA)
library(viridisLite)

option_list <- list(
  make_option(c("-c", "--cpm-cutoff"), type="double", default=1, 
    help="low CPM cutoff for expression [default %default]",
    metavar="number"),
  make_option(c("-C", "--consensus"), action="store_true", default=FALSE,
    help="Order samples by consensus expression for repeat heatmaps [default %default]"),
  make_option(c("-g", "--gene-lists"), default="signatures.tsv", 
    help="File with the list of signatures [default %default]",
    metavar="FILE"),
  make_option(c("-l", "--linkage"), default="complete", 
    help="Method to use for dendrogram linkage [default %default]",
    metavar="METHOD"),
  make_option(c("-m", "--method"), default="gsva", 
    help="Method to use for computing consensus expression with GSVA [default %default]",
    metavar="METHOD"),
  make_option(c("-M", "--nmeth"), default="TMMwsp", 
    help="Normalization method to use with edgeR [default %default]",
    metavar="METHOD"),
  make_option(c("-n", "--num-samples"), type="integer", default=2, 
    help="Number of samples where a gene expression needs to meet CPM cutoff [default %default]",
    metavar="number"),
  make_option(c("-N", "--num-genes"), type="integer", default=500, 
    help="Number of top variable genes to keep [default %default]",
    metavar="number"),
  make_option(c("-s", "--sample-list"), default="sample_list", 
    help="File with the list of samples [default %default]",
    metavar="file_name"),
  make_option(c("-S", "--stdev-cutoff"), type="double", default=0.5, 
    help="low cutoff for standard deviation of expression [default %default]",
    metavar="number"),
  make_option(c("-z", "--z-cutoff"), type="double", default=2, 
    help="Z-score cutoff for the heatmap [default %default]",
    metavar="number")
)

opt <- parse_args(OptionParser(option_list=option_list), 
                  convert_hyphens_to_underscores = TRUE)
# === done parsing options ===

dir.create("expr/", showWarnings = F)
dir.create("phenotype/", showWarnings = F)

sl <- readLines(opt$sample_list)
sl <- make.names(sl)

ct <- read.delim("CT/counts.tsv", row.names = 1)
ct <- ct[,sl]

# read annotation
annot<-read.delim('annot.tsv')
annot<-annot[!duplicated(annot$gene.id),]
rownames(annot)<-annot$gene.id

# gene sets
ix_coding <- annot$gene.type=="protein_coding"
gs.coding <- annot$gene.id[ix_coding]
gs.nonrep <- annot$gene.id[annot$chr != "REP"]
gs.nc <- setdiff(gs.nonrep, gs.coding)
gs.rep <- setdiff(rownames(ct), gs.nonrep)
# repeat landscape
ix <- annot$chr == "REP"
rtp <- data.frame(name=annot$gene.id[ix], type=annot$gene.type[ix])
rtp$tp <- rep("OTHER", nrow(rtp))
ix <- grep("(Endogenous|ERV)", rtp$type)
rtp$tp[ix] <- "ERV"
ix <- grep("^(LINE|L1|L2)", rtp$type)
rtp$tp[ix] <- "LINE"
ix <- grep("^SINE", rtp$type)
rtp$tp[ix] <- "SINE"
ix <- grep("^SAT", ignore.case = T, rtp$type)
rtp$tp[ix] <- "SAT"
ix <- grep("^DNA", rtp$type)
rtp$tp[ix] <- "DNA"
gs.sat <- rtp$name[rtp$tp=="SAT"]
gs.line <- rtp$name[rtp$tp=="LINE"]
gs.sine <- rtp$name[rtp$tp=="SINE"]
gs.erv <- rtp$name[rtp$tp=="ERV"]
gs.dna <- rtp$name[rtp$tp=="DNA"]
GS = list(SAT=gs.sat, LINE=gs.line, SINE=gs.sine, ERV=gs.erv, DNA=gs.dna)

# custom signatures
sym2id <- function(gs.sym) {
  gs.sym <- gs.sym[!is.na(gs.sym)]
  ix <- annot$gene.symbol %in% gs.sym & annot$gene.type == "protein_coding"
  gs <- annot$gene.id[ix]
  return(gs)
}
if(file.exists(opt$gene_lists)) {
  sig.sym <- read.delim(opt$gene_lists)
  GS.custom <- apply(sig.sym, 2, sym2id, simplify = FALSE)
  GS <- c(GS, GS.custom)
} else {
  write(sprintf("custom singatures file (%s) not found, skipping", 
    opt$gene_lists), stderr())
}

# normalization using coding genes
ix_ct<- rownames(ct) %in% gs.coding
ct_coding <- ct[ix_ct,]

x <- DGEList(ct_coding)
x <- calcNormFactors(x, method = opt$nmeth)

y <- DGEList(ct)
y$samples <- x$samples

y.cpm <- cpm(y, log = F)
ix <- rowSums(y.cpm > opt$cpm_cutoff) >= opt$num_samples
y <- y[ix,]
E <- cpm(y, log = T)

# consensus expression of repeat element classes/gene sets
CE <- gsva(E, GS, method=opt$method)
CE2 <- data.frame(gene.set=rownames(CE), as.data.frame(CE))
ofn <- sprintf("expr/repeat_consensus_%s.tsv", opt$method)
write.table(CE2, ofn, row.names = F, quote = F, sep = "\t")

Z <- t(scale(t(CE)))
Z[Z > opt$z_cutoff] <- opt$z_cutoff
Z[Z < - opt$z_cutoff] <- -opt$z_cutoff
png("heatmap_gene_sets.png", res = 400, width = 4000, height = 3000)
heatmap(Z, col=magma(255), cexCol = 0.9, main = "consensus signature expression")
dev.off()

# phenotype: upper/lower terciles according to consensus repeat expression
for (rn in rownames(CE)) {
  ofn <- sprintf("phenotype/terciles_%s_%s.tsv", rn, opt$method)
  X <- as.numeric(CE[rn,])
  ix <- order(X)
  N <- floor(length(X)/3)
  sl.low <- colnames(CE)[ix][1:N]
  sl.high <- colnames(CE)[ix][(length(X)-N+1):length(X)]
  ph <- data.frame(sample=c(sl.low, sl.high), 
                   condition=rep(c("REF", "ALT"), each=N))
  write.table(ph, ofn, quote = F, row.names = F, sep = "\t")
}

# heatmap for gene sets
run_heatmap <- function(E, gs, main, ofn="heatmap.png", use.gene.symbol=T) {
  gs <- intersect(gs, rownames(E))
  if (length(gs)<2) {
    write(sprintf("not enough expressed genes, skipping heatmap: %s %s", 
                  main, ofn), stderr())
    return()
  }
  if (opt$consensus) {
    EC <- as.numeric(gsva(E, list(cons=gs), method=opt$method))
    ix <- order(EC)
    E <- E[,ix]
  }
  E <- E[rownames(E) %in% gs,]
  # filter genes with low variance
  sdr <- apply(E,1,sd)
  ix <- sdr > opt$stdev_cutoff
  if (sum(ix) < 2) {
    write(sprintf("not enough variable genes, skipping heatmap: %s %s", 
      main, ofn), stderr())
    return()
  }
  E <- E[ix,]
  sdr <- sdr[ix]
  
  ix <- order(sdr, decreasing = T)
  E <- E[ix,]
  if (nrow(E) > opt$num_genes) {
    E <- E[1:opt$num_genes,]
  }
  # gene names
  if (use.gene.symbol) {
    ix <- match(rownames(E), annot$gene.id)
    gene.names <- annot$gene.symbol[ix]
  } else {
    gene.names <- rownames(E)
  }
    
  # scale
  Z <- t(scale(t(E)))
  
  Z[Z>opt$z_cutoff] <- opt$z_cutoff
  Z[Z < -opt$z_cutoff] <- -opt$z_cutoff
  
  if (opt$consensus) {
    dd <- NA  # no reordering
  } else {
    d <- dist(t(Z))
    h <- hclust(d, method=opt$linkage)
    W <- colMeans(Z)
    dd <- reorder(as.dendrogram(h), W, mean)
  }
  png(ofn, width = 4000, height = 3000, res = 400)
  heatmap(Z, col=magma(255), labRow = gene.names, main = main, cexCol = 0.9,
          Colv = dd, scale = 'none')
  dev.off()
}

if (!opt$consensus) {
  run_heatmap(E, gs.coding, "coding genes", "heatmap_coding.png")
  run_heatmap(E, gs.nc, "non-coding genes", "heatmap_noncoding.png")
  run_heatmap(E, gs.rep, "repeat elements", "heatmap_repeat.png")
}

for (sig.name in names(GS)) {
  ofn <- sprintf("heatmap_%s.png", sig.name)
  run_heatmap(E, GS[[sig.name]], sig.name, ofn)
}

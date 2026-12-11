#!/usr/bin/Rscript

options(stringsAsFactors = F)

library(openxlsx)
library(optparse)
library(BiocParallel)
suppressPackageStartupMessages(library(DESeq2))
library(viridisLite)
library(ggplot2)
library(ggrepel)

# === auxiliary functions ===
volcano_plot <- function(res, name="", ofn="volcano_plot.png", N=20) {
  X <- data.frame(q=-log10(res$padj), LFC=res$log2FoldChange, 
    gene.name = res$gene.symbol, col="black", stat=res$stat)
  min_fdr <- min(res$padj[res$padj>0])
  X$q[res$padj==0] <- -log10(min_fdr) + 1
  X$is.significant <- res$padj < opt$fdr_cutoff
  X$col[X$is.significant] <- "blue"
  ix <- order(abs(X$stat), decreasing = T)[1:N]
  Y <- X[ix,]
  Y$col[Y$is.significant] <- "red"
  ggplot(X, aes(x=LFC, y=q)) + geom_point(size=2, shape=20, col=X$col
    ) + xlab("log2(FC)") + ylab("-log10(FDR)") + ggtitle(name
    ) + geom_label_repel(data=Y, aes(x=LFC, y=q), 
    label=Y$gene.name, col='black', size=5
    ) + geom_point(aes(x=LFC, y=q), Y, size=2, shape=19,
    col=Y$col)
  ggsave(ofn)
}

de_heatmap <- function(res, dds, name="", ofn) {
  PC <- 1  # pseudocount
  Z_CUTOFF <- 2
  id.de <- res$gene.id[res$is.significant]
  E <- counts(dds, normalized=T)
  id.de <- intersect(id.de, rownames(E))
  if (is.null(id.de)) {
    return()
  }
  if (length(id.de) < 2) {
    return()
  }
  E <- E[id.de,]
  E <- log2(PC + E)
  Z <- t(scale(t(E)))
  Z[Z > Z_CUTOFF] <- Z_CUTOFF
  Z[Z < -Z_CUTOFF] <- - Z_CUTOFF
  
  col <- c("#5E6738", "#C0531B")[as.numeric(dds$condition)]
  png(ofn, res = 400, width = 3000, height = 2000)
  heatmap(Z, col=magma(255), main=name, labRow = "", ColSideColors = col)
  dev.off()
}
# === end auxiliary functions

option_list <- list(
  make_option(c("-f", "--fc-threshold"), type="double", default=1.2,
              help="FC threshold to test against [default %default]",
              metavar="number"),
  make_option(c("-q", "--fdr-cutoff"), type="double", default=0.05,
              help="FDR cutoff for statistical tests [default %default]",
              metavar="number"),
  make_option(c("-n", "--num-genes-go"), type="integer", default=50, 
              help="minimal number of genes to do GO analysis [default %default]",
              metavar="number"),
  make_option(c("-o", "--out-dir"), default="DE", 
              help="Output directory [default %default]",
              metavar="DIR"),
  make_option(c("-r", "--min-row-sum"), type="integer", default=50, 
              help="Minimal rowSum of raw read counts to keep the raw [default %default]",
              metavar="number"),
  make_option(c("-t", "--targets"), default="targets.tsv", 
              help="targets file [default %default]",
              metavar="FILE")
)

opt <- parse_args(OptionParser(option_list=option_list), 
                  convert_hyphens_to_underscores = TRUE)

FDR_CUTOFF <- opt$fdr_cutoff
MIN_GENES4GO <- opt$num_genes_go
FC_THRESHOLD <- opt$fc_threshold
MIN_ROW_SUM <- opt$min_row_sum
OUT_DIR <- opt$out_dir
# === done parsing options ===

ct <- read.delim("CT/counts.tsv", row.names = 1)
# remove simple repeats
ix <- grep("_.*_n", rownames(ct), invert = T)
ct <- ct[ix,]
ix <- grep("\\(.*\\)n", rownames(ct), invert = T)
ct <- ct[ix,]

targets <- read.delim(opt$targets)
ct.all <- ct[,targets$sample]

# read annotaion
annot<-read.delim('annot.tsv')
annot <- annot[annot$gene.id %in% rownames(ct.all),]

gs.nonrep <- annot$gene.id[annot$chr != "REP"]
ct <- as.matrix(ct.all[gs.nonrep,])

# DESeq
tissue <- toupper(targets$condition)
tissue[tissue=="HD"] <- "REF"  # compatibility with legacy code
tissue[tissue=="DIS"] <- "ALT"  # compatibility with legacy code
tissue <- factor(tissue, levels=c("REF", "ALT"))
patient <- targets$subject
if (is.null(patient)) {
  patient <- targets$group
}
if (is.null(patient)) {
  patient <- targets$patient
}

if (is.null(patient)) {
  cData <- data.frame(name=colnames(ct), condition=tissue)
} else {
  patient <- factor(patient)
  cData <- data.frame(name=colnames(ct), subject=patient, condition=tissue)
}

dds <- DESeqDataSetFromMatrix(countData = ct, colData = cData, design = ~condition)
if (!is.null(patient)) {
  design(dds) <- formula(~subject+condition)
}

ix <- match(rownames(ct), annot$gene.id)
annot.nonrep <- annot[ix,]
mcols(dds) <- annot.nonrep

keep <- rowSums(counts(dds)) >= MIN_ROW_SUM
dds <- dds[keep,]

dds <- DESeq(dds, BPPARAM = MulticoreParam(workers = 4))
res <- results(dds, name = "condition_ALT_vs_REF",
      lfcThreshold = log2(FC_THRESHOLD), altHypothesis = "greaterAbs")
ix <- order(res$pvalue)
res <- res[ix,]
res <- as.data.frame(res)
res$is.significant <- res$padj <= FDR_CUTOFF
res$is.significant[is.na(res$padj)] <- F
ix <- match(rownames(res), annot$gene.id)
annot.res <- annot[ix,]
annot.res$gene.id <- rownames(res)
res <- cbind(res, annot.res)

# write the results
dir.create(OUT_DIR, showWarnings = F)

wb <- createWorkbook()
xlsx_ofn <- sprintf("%s/DE.xlsx", OUT_DIR)
addWorksheet(wb, sheetName = "phenotype")
addWorksheet(wb, sheetName = "DEseq2, coding")
addWorksheet(wb, sheetName = "DEseq2, other")
addWorksheet(wb, sheetName = "GO, upregulated")
addWorksheet(wb, sheetName = "GO, downregulated")
addWorksheet(wb, sheetName = "DEseq2, repeat elements")

ix <- res$gene.type == "protein_coding"
res.coding <- res[ix,]
res.other <- res[!ix,]
writeDataTable(wb, sheet = "phenotype", x=cData, rowNames = F)
writeDataTable(wb, sheet ="DEseq2, coding", x=res.coding, rowNames = F)
writeDataTable(wb, sheet = "DEseq2, other", x=res.other, rowNames = F)

# volcano plots/heatmaps
volcano_plot(res.coding, "coding genes", sprintf("%s/vp_coding.png", OUT_DIR))
volcano_plot(res.other, "other genes", sprintf("%s/vp_other.png", OUT_DIR))
de_heatmap(res.coding, dds, "coding genes",
  sprintf("%s/heatmap_coding.png", OUT_DIR))
de_heatmap(res.other, dds, "other genes",
  sprintf("%s/heatmap_other.png", OUT_DIR))

# GO analysis
dir.create("GO", showWarnings = F)
ix <- !is.na(res$go.gene.id) & !is.na(res$padj)
res <- res[ix,]
popset <- res$go.gene.id
write.table(popset, "popset.txt", row.names = F, col.names = F, quote = F)
if (sum(res$is.significant) < MIN_GENES4GO) {
  # use raw p-value in this case
  res$is.significant <- res$pvalue <= FDR_CUTOFF
}
res <- res[res$is.significant,]
up_set <- res$go.gene.id[res$log2FoldChange > 0]
dn_set <- res$go.gene.id[res$log2FoldChange < 0]
write.table(up_set, "GO/up.txt", row.names = F, col.names = F, quote = F)
write.table(dn_set, "GO/dn.txt", row.names = F, col.names = F, quote = F)

system("java -Xmx8g -jar Ontologizer.jar -m \"Benjamini-Hochberg\" -a go.gaf -g go.obo -o GO -p popset.txt -s GO/")
try(go.up <- read.delim("GO/table-up-Parent-Child-Union-Benjamini-Hochberg.txt"))
try(go.dn <- read.delim("GO/table-dn-Parent-Child-Union-Benjamini-Hochberg.txt"))
try(writeDataTable(wb, sheet ="GO, upregulated", x=go.up, rowNames = F))
try(writeDataTable(wb, sheet ="GO, downregulated", x=go.dn, rowNames = F))

# Repeat elements
ct <- ct.all
if(all(rownames(ct) %in% gs.nonrep)) {
  # no counts for repeats
  saveWorkbook(wb, xlsx_ofn, overwrite = TRUE)
  quit(save='no', status = 0)
}
dds <- DESeqDataSetFromMatrix(countData = ct, colData = cData, design = ~condition)
if (!is.null(patient)) {
  design(dds) <- formula(~subject+condition)
}

ix <- match(rownames(ct), annot$gene.id)
annot.all <- annot[ix,]
mcols(dds) <- annot.all

keep <- rowSums(counts(dds)) >= 50
dds <- dds[keep,]

dds <- DESeq(dds, BPPARAM = MulticoreParam(workers = 4))
res <- results(dds, name = "condition_ALT_vs_REF",
               lfcThreshold = log2(FC_THRESHOLD), altHypothesis = "greaterAbs")
ix <- order(res$pvalue)
res <- res[ix,]
res <- as.data.frame(res)
res$is.significant <- res$padj <= 0.05
res$is.significant[is.na(res$padj)] <- F
res <- res[!(rownames(res) %in% gs.nonrep),]
ix <- match(rownames(res), annot$gene.id)
annot.res <- annot[ix,]
annot.res$gene.id <- rownames(res)
res <- cbind(res, annot.res)

writeDataTable(wb, sheet ="DEseq2, repeat elements", x=res, rowNames = F)
volcano_plot(res, "repeat elements", sprintf("%s/vp_repeat.png", OUT_DIR))
de_heatmap(res, dds, "repeat elements",
  sprintf("%s/heatmap_repeat.png", OUT_DIR))

# save results as XLSX
saveWorkbook(wb, xlsx_ofn, overwrite = TRUE)

#!/usr/bin/Rscript

options(stringsAsFactors = F)

library(openxlsx)
library(BiocParallel)
library(DEXSeq)

FDR_CUTOFF <- 0.05

ct <- read.delim("CT/counts_exon.tsv")

targets <- read.delim(file="targets.tsv")
ct <- ct[,targets$sample]

ix <- rowSums(ct) > 10
ct <- ct[ix,]

annot.gene <- read.delim('annot.tsv')
annot <- read.delim("annot_exon.tsv")

# sample data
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

# DEXSeq dataset
eset <- intersect(rownames(ct), annot$exon.id)
ct <- ct[eset,]
ix <- match(eset, annot$exon.id)
annot <- annot[ix,]

formulaReducedModel <- ~ sample + exon
if (is.null(cData$subject)) {
  dxd <- DEXSeqDataSet(countData = ct, sampleData = cData,
    design = ~ sample + exon + condition:exon,
    featureID = annot$exon.id, groupID = annot$gene.id)
} else {
  dxd <- DEXSeqDataSet(countData = ct, sampleData = cData,
    design = ~ sample + exon + subject:exon + condition:exon,
    featureID = annot$exon.id, groupID = annot$gene.id)
  formulaReducedModel <- ~ sample + exon + subject:exon
}

dxr <- DEXSeq(dxd, reducedModel = formulaReducedModel,
              BPPARAM = MulticoreParam(workers = 4))

# FDR at gene level
FDR.gene <- perGeneQValue(dxr)
res <- data.frame(gene.id = names(FDR.gene), FDR=FDR.gene, is.significant =
                    FDR.gene <= FDR_CUTOFF)
ix <- match(res$gene.id, annot.gene$gene.id)
annot.res <- annot.gene[ix,]
annot.res$gene.id <- NULL
res <- cbind(res, annot.res)
res <- res[order(res$FDR, res$gene.symbol),]

dxr <- dxr[!is.na(dxr$padj),]
eres <- data.frame(exon.id=dxr$featureID, gene.id=dxr$groupID,
    pvalue=dxr$pvalue, padj=dxr$padj, log2fc_alt_ref=dxr$log2fold_ALT_REF)
eres$is.significant <- eres$padj <= FDR_CUTOFF
ix <- match(eres$gene.id, annot.gene$gene.id)
annot.res <- annot.gene[ix,]
annot.res$gene.id <- NULL
eres <- cbind(eres, annot.res)
eres <- eres[order(eres$pvalue, eres$gene.symbol),]

# write the results
dir.create("DE", showWarnings = F)
write.table(res, "DE/ds_gene.txt", row.names = F, sep = "\t")
write.table(eres, "DE/ds_exon.txt", row.names = F, sep = "\t")

wb <- createWorkbook()
xlsx_ofn <- sprintf("%s/DE.xlsx", OUT_DIR)
addWorksheet(wb, sheetName = "phenotype")
addWorksheet(wb, sheetName = "DXSeq, gene level")
addWorksheet(wb, sheetName = "DXSeq, exon level")

writeDataTable(wb, sheet = "phenotype", x = cData, row.names = F, append = F)
N <- min(100, sum(res$is.significant))  # truncate the output
writeDataTable(wb, sheet = "DXSeq, gene level", x = res[1:N,], row.names = F,
               append = T)
N <- min(100, sum(eres$is.significant))  # truncate the output
writeDataTable(wb, sheet = "DXSeq, exon level", x = eres[1:N,], row.names = F,
               append = T)

saveWorkbook(wb, xlsx_ofn, overwrite = TRUE)

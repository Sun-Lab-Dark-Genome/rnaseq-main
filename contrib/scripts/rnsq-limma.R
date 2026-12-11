#!/usr/bin/Rscript

options(java.parameters = "- Xmx10240m")
options(stringsAsFactors = F)

library(xlsx)
library(limma)
library(edgeR)
library(missMethyl)
library(org.Hs.eg.db)
#library(topGO) # TODO

options(stringsAsFactors = F)

ct <- read.delim("CT/counts.tsv")
# remove simple repeats
ix <- grep("_.*_n", rownames(ct), invert = T)
ct <- ct[ix,]

# read annotaion
annot<-read.delim('annot.tsv')
# ix<-!duplicated(annot$gene.id)
# annot<-annot[ix,]
# rownames(annot)<-annot$gene.id
annot$description <- NULL
annot$ensg <- sub("\\..*$", "", annot$gene.id)
xx <- toTable(org.Hs.egENSEMBL2EG)
ix <- order(xx$gene_id, decreasing = T)
xx <- xx[ix,]
annot$entrez.gene.id <- xx$gene_id[match(annot$ensg, xx$ensembl_id)]
xx <- toTable(org.Hs.egUNIPROT)
annot$uniprot.id <- xx$uniprot_id[match(annot$entrez.gene.id, xx$gene_id)]

# read targets and restrict to them
targets <- readTargets(file="targets.tsv")
ct <- ct[,targets$sample]
x <- DGEList(counts=ct)
isexpr <- rowSums(cpm(x) > 10) >= max(2, floor(0.2 * ncol(ct)))
x <- x[isexpr,]
# normalize using coding RNA only
ix_coding <- annot$gene.type=="protein_coding"
gs_coding <- annot$gene.id[ix_coding]
ix_coding <- rownames(x) %in% gs_coding
x_coding <- calcNormFactors(x[ix_coding,])
x <- calcNormFactors(x)
x$samples <- x_coding$samples

# modify it to your needs
tissue <- factor(targets$condition, levels=c("HD", "DIS"))
if (is.null(targets$group)) {
  design <- model.matrix(~tissue)  
} else {
  patient <- factor(targets$group)
  design <- model.matrix(~patient+tissue)
}

y <- voom(x,design,plot=TRUE)

fit <- lmFit(y, design)
fit<-eBayes(fit)
tt <- topTable(fit, coef=ncol(design), number=1000000, p.value=1.05, sort.by="p")
tt$B <- NULL
tt$gene.id <- rownames(tt)
tt$is.significant <- tt$adj.P.Val <= 0.05 & abs(tt$logFC) >= log2(1.5)

ix <- match(tt$gene.id, annot$gene.id)
annot2 <- annot[ix,]
annot2$gene.id <- NULL
ttt <- cbind(tt, annot2)
rm(annot2)

# coding genes
ix <- is.element(ttt$gene.id, gs_coding)
try(write.xlsx(ttt[ix,], "DE/DE.xlsx", sheetName = "DE.coding", 
               row.names = F, append = T))
# non-repeat genes
gs_nc <- annot$gene.id[annot$chr != "REP" & annot$gene.type != "protein_coding"]
ix <- is.element(ttt$gene.id, gs_nc)
ttt_nc <- ttt[ix,]
ttt_nc$uniprot.id <- NULL
try(write.xlsx(ttt_nc, "DE/DE.xlsx", sheetName = "DE.NC", 
             row.names = F, append = T))
# other (repeat) genes
gene_list <- annot$gene.id[annot$chr != "REP"]
ix <- !is.element(ttt$gene.id, gene_list)
ttt_rep <- ttt[ix,]
ttt_rep$uniprot.id <- NULL
ttt_rep$ensg <- NULL
ttt_rep$entrez.gene.id <- NULL
ttt_rep$chr <- NULL
ttt_rep$gene.symbol <- NULL
try(write.xlsx(ttt_rep, "DE/DE.xlsx", sheetName = "DE.REP", 
               row.names = F, append = T))

try(write.xlsx(targets, "DE/DE.xlsx", sheetName = "phenotype", row.names = F, 
           append = T))

# diff variability
fitvar <- varFit(x, design=design)

topDV <- topVar(fitvar, coef=ncol(design), number=nrow(x))
topDV$DiffLevene <- NULL
ix <- match(rownames(topDV), annot$gene.id)
topDV <- cbind(topDV, annot[ix,])
topDV$gene.id <- rownames(topDV)

try(write.xlsx(topDV, "DE/DE.xlsx", sheetName = "diff.variability", 
           row.names = F, append = T))

# # GO/KEGG analysis
# xx <- as.list(org.Hs.egENSEMBL2EG)
# entrez_id_list <- xx[rownames(fit)]
# 
# g <- goana(fit, geneid = entrez_id_list)
# tgo <- topGO(g, ontology = "BP", number = 100)
# tgo$go.term.id <- rownames(tgo)
# 
# k <- kegga(fit, geneid = entrez_id_list)
# tkegg <- topKEGG(k, number = 100)
# tkegg$kegg.pathway.id <- rownames(tkegg)
# 
# try(write.xlsx(tgo, "DE/DE.xlsx", sheetName = "GO", row.names = F, 
#                append = T))
# try(write.xlsx(tkegg, "DE/DE.xlsx", sheetName = "KEGG", row.names = F, 
#                append = T))

# GO analysis
ix <- is.element(ttt$gene.id, gs_coding)
ttt <- ttt[ix,]
ix <- !is.na(ttt$uniprot.id)
ttt <- ttt[ix,]
popset <- ttt$uniprot.id
write.table(popset, "popset.txt", row.names = F, col.names = F, quote = F)
ttt <- ttt[ttt$is.significant,]
up_set <- ttt$uniprot.id[ttt$logFC > 0]
dn_set <- ttt$uniprot.id[ttt$logFC < 0]
write.table(up_set, "GO/up.txt", row.names = F, col.names = F, quote = F)
write.table(dn_set, "GO/dn.txt", row.names = F, col.names = F, quote = F)

system("java -Xmx8g -jar Ontologizer.jar -a go.gaf -g go.obo -o GO -p popset.txt -s GO/")
try(go.up <- read.delim("GO/table-up-Parent-Child-Union-None.txt"))
try(go.dn <- read.delim("GO/table-dn-Parent-Child-Union-None.txt"))
try(write.xlsx(go.up, "DE/DE.xlsx", sheetName = "GO, upregulated", row.names = F, 
               append = T))
try(write.xlsx(go.dn, "DE/DE.xlsx", sheetName = "GO, downregulated", row.names = F, 
               append = T))
# unlink("GO/table-up-Parent-Child-Union-None.txt")
# unlink("GO/table-dn-Parent-Child-Union-None.txt")
# unlink("GO/up.txt")
# unlink("GO/dn.txt")

#!/usr/bin/Rscript

library(biomaRt)
suppressPackageStartupMessages(library(org.Hs.eg.db))
suppressPackageStartupMessages(library(org.Mm.eg.db))

options(stringsAsFactors = F)

annot <- read.delim("annot.tsv")

ix.ens <- grep("^ENS", annot$gene.id)
ensg <- sub("\\..*$", "", annot$gene.id[ix.ens])

is_mm <- sum(grepl("^ENSMU", ensg, ignore.case = T)) > 0

if (is_mm) {
  # mouse annotation
  xx <- toTable(org.Mm.egENSEMBL2EG)
  ix <- order(xx$gene_id, decreasing = T)
  xx <- xx[ix,]
  entrez.gene.id <- xx$gene_id[match(ensg, xx$ensembl_id)]
  xx <- toTable(org.Mm.egUNIPROT)
  uniprot.id <- xx$uniprot_id[match(entrez.gene.id, xx$gene_id)]
  
  mgis <- mapIds(org.Mm.eg.db, keys(org.Mm.eg.db, "ENSEMBL"), "MGI","ENSEMBL")
  mgis <- sub("^MGI:", "", mgis)
  ix <- match(ensg, names(mgis))
  mgi.gene.id <- mgis[ix]
  go.gene.id <- mgi.gene.id
  # mart
  mart <- useMart(biomart="ensembl", dataset="mmusculus_gene_ensembl")
} else {
  xx <- toTable(org.Hs.egENSEMBL2EG)
  ix <- order(xx$gene_id, decreasing = T)
  xx <- xx[ix,]
  entrez.gene.id <- xx$gene_id[match(ensg, xx$ensembl_id)]
  xx <- toTable(org.Hs.egUNIPROT)
  uniprot.id <- xx$uniprot_id[match(entrez.gene.id, xx$gene_id)]
  go.gene.id <- uniprot.id
  # mart
  mart <- useMart(biomart="ensembl", dataset="hsapiens_gene_ensembl")
}

ensembl_df <- getBM(attributes=c("ensembl_gene_id", "description"), mart = mart)
ix <- match(ensg, ensembl_df$ensembl_gene_id)

annot$ensembl.gene.id[ix.ens] <- ensg
annot$description[ix.ens] <- ensembl_df$description[ix]
annot$entrez.gene.id[ix.ens] <- entrez.gene.id
annot$uniprot.id[ix.ens] <- uniprot.id
annot$go.gene.id[ix.ens] <- go.gene.id

# transcript length --- pick the longest isoform
ensembl_df <- getBM(attributes=c("ensembl_gene_id","transcript_length"), mart = mart)
gs <- unique(ensembl_df$ensembl_gene_id)
# here we sort the data frame by transcript length in decreasing order
# and then use match() to pick one match for each unique gene;
# the first match will be the longest
ix <- order(ensembl_df$transcript_length, decreasing = T)
ensembl_df <- ensembl_df[ix,]
ix <- match(gs, ensembl_df$ensembl_gene_id)
ensembl_df <- ensembl_df[ix,]
# proceed the same way as we did with description
ix <- match(ensg, ensembl_df$ensembl_gene_id)
annot$length[ix.ens] <- ensembl_df$transcript_length[ix]

write.table(annot, "annot.tsv", quote = F, sep = "\t", row.names = F)

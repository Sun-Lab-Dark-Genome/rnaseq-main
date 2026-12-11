#!/usr/bin/Rscript

args <- commandArgs(trailingOnly = TRUE)

options(stringsAsFactors = F)

merge_counts <- function(ct, X) {
  if (is.null(ct)) {
    return(X)
  }
  # reorder columns
  ix <- match(colnames(ct), colnames(X))
  X <- X[,ix]
  # construct the total counts matrix
  gs <- union(rownames(ct), rownames(X))
  S <- data.frame(matrix(0, nrow = length(gs), ncol = ncol(ct)))
  colnames(S) <- colnames(ct)
  rownames(S) <- gs
  ix1 <- match(rownames(ct), gs)
  S[ix1,] = S[ix1,] + ct
  ix2 <- match(rownames(X), gs)
  S[ix2,] = S[ix2,] + X
  return(S)
}

read_counts_matrix <- function(fname) {
  X <- read.delim(fname, row.names = 1)
  # rename entries like (AC)n to _AC_n
  ix_n <- grep(")n$", rownames(X), invert = F)
  ix_non <- grep(")n$", rownames(X), invert = T)
  X_non <- X[ix_non,]
  X_n <- X[ix_n,]
  rn <- rownames(X_n)
  rn <- gsub("\\)n$", "_n", rn)
  rn <- gsub("^\\(", "_", rn)
  rownames(X_n) <- rn
  X <- merge_counts(X_non, X_n)
  # rename entries like HERVK-int, HERVK-int to HERVK, HERVH etc.
  ix_int <- grep("-int$", rownames(X), invert = F)
  ix_noint <- grep("-int$", rownames(X), invert = T)
  X_noint <- X[ix_noint,]
  X_int <- X[ix_int,]
  rn <- rownames(X_int)
  rn <- gsub("-int$", "", rn)
  rownames(X_int) <- rn
  X <- merge_counts(X_noint, X_int)
  # matrix with cleaned rownames
  return(X)
}

join_counts <- function(basefname, dblist) {
  ct <- NULL
  for (db in dblist) {
    # main
    fname <- sprintf("%s_%s.tsv", basefname, db)
    X <- read_counts_matrix(fname)
    ct <- merge_counts(ct, X)
    if (!grepl("^REP", db)) {
      # counts for repeat elements, if present
      fname <- paste(basefname, "_rm_", db, ".tsv", sep = "")
      if (file.exists(fname)) {
        X <- read_counts_matrix(fname)
        ct <- merge_counts(ct, X)
      } else {
        msg = sprintf("Repeat element counts not found: %s", fname)
        warning(msg, call.=FALSE)
      }
    }
  }
  # write to a file
  ct.df <- data.frame(gene.id=rownames(ct), ct)
  fname <- paste(basefname, ".tsv", sep="")
  write.table(ct.df, fname, sep = "\t", quote = F, row.names = F)
  invisible(ct)
} # end function

join_counts("CT/counts", args)
join_counts("CT/counts_pri", args)

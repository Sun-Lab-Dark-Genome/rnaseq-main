#!/usr/bin/Rscript

args <- commandArgs(trailingOnly = TRUE)

options(stringsAsFactors = F)

sl<-readLines("sample_list")

join_counts <- function(sl, dbname, basefname) {
  # sl = sample list
  # dbname = db name (e.g., HG38 or REP)
  # basefname = basename of counts file (e.g., counts or counts_primary)
  flag <- T
  ct <- list()
  for (x in sl) {
    fn <- sprintf("mapping/%s/%s/%s.tsv.gz", x, dbname, basefname)
    cc<-try(read.table(gzfile(fn), col.names = c("id", "ct")))
    if (inherits(cc, 'try-error')) {
      write(sprintf("WARNING: cannot read %s, skipping", fn), stderr())
      next
    }
    sample.name <- make.names(x)
    if (flag) {
      gl <- cc$id
      ct[["gene.id"]] <- gl
      ct[[sample.name]] <- cc$ct
      flag <- F
    } else {
      ix <- match(gl, cc$id)
      ct[[sample.name]] <- cc$ct[ix]
    }
  }
  ct <- do.call(cbind, ct)
  if (!is.null(ct)) {
    ofname <- sprintf("CT/%s_%s.tsv", basefname, dbname)
    write.table(ct, ofname, sep = "\t", quote = F, row.names = F)
  }
} # end function

write_te_counts <- function(ct_te, ofname) {
  if (length(ct_te) > 2) {
    ct_te <- as.data.frame(ct_te)
    write.table(ct_te, ofname, sep = "\t", quote = F, row.names = F)
  }
}

join_squire_counts <- function(sl, squire_dir) {
  # sl = sample list
  # dbname = db name (e.g., HG38 or REP)
  # squire_dir = squire_clean directory with locus_list, .bed and _copies.txt
  write("Postprocessing SQuIRE results, this may take a while...", stderr())
  te_data <- read.delim(paste(squire_dir, "/locus_list", sep = ""),
                           header = F, col.names = c("name", "id"))
  copies_file <- Sys.glob(paste(squire_dir, "/*_copies.txt", sep = ""))
  if (length(copies_file) != 1) {
    write("Cannot find unique SQuIRE _copies.txt file, exiting", stderr())
    write(squire_dir, stderr())
    quit(save = "no", status = 1)
  }
  subfamily_data <- read.delim(copies_file)
  # account for +/- strand transcripts
  ct_te <- list(te.id=make.names(te_data$id), te.name=te_data$name)
  ct_te_fwd <- list(te.id=make.names(te_data$id), te.name=te_data$name)
  ct_te_rev <- list(te.id=make.names(te_data$id), te.name=te_data$name)
  ct_subf <- list(subF.id=make.names(subfamily_data$Subfamily.Family.Class),
                  subF.name=subfamily_data$Subfamily.Family.Class)
  for (x in sl) {
    sample.name <- make.names(x)
    # add TE level counts
    fn <- sprintf("mapping/%s/squire/aln_TEcounts.txt.gz", x)
    cc<-try(read.delim(gzfile(fn)))
    if (inherits(cc, 'try-error')) {
      write(sprintf("WARNING: cannot read %s, skipping", fn), stderr())
      next
    }
    if (any(cc$tx_strand == ".")) {
      # unstranded counts
      counts.this <- rep(0., length(ct_te$te.id))
      ix <- match(cc$TE_ID, ct_te$te.name)
      stopifnot(!any(is.na(ix)))
      counts.this[ix] <- cc$tot_counts
      ct_te[[x]] <- counts.this
    } else {
      # stranded/forward
      cc.fwd <- cc[cc$tx_strand == cc$TE_strand,]
      counts.this <- rep(0., length(ct_te_fwd$te.id))
      ix <- match(cc.fwd$TE_ID, ct_te_fwd$te.name)
      stopifnot(!any(is.na(ix)))
      counts.this[ix] <- cc.fwd$tot_counts
      ct_te_fwd[[x]] <- counts.this
      # stranded/reversed
      cc.rev <- cc[cc$tx_strand != cc$TE_strand,]
      counts.this <- rep(0., length(ct_te_rev$te.id))
      ix <- match(cc.rev$TE_ID, ct_te_rev$te.name)
      stopifnot(!any(is.na(ix)))
      counts.this[ix] <- cc.rev$tot_counts
      ct_te_rev[[x]] <- counts.this
    }
    # add subfamily level counts
    fn <- sprintf("mapping/%s/squire/aln_subFcounts.txt.gz", x)
    cc<-try(read.delim(gzfile(fn)))
    if (inherits(cc, 'try-error')) {
      next
    }
    counts.this <- rep(0., nrow(subfamily_data))
    ix <- match(cc$Subfamily.Family.Class, subfamily_data$Subfamily.Family.Class)
    stopifnot(!any(is.na(ix)))
    counts.this[ix] <- cc$tot_counts
    ct_subf[[x]] <- counts.this
    # log message
    write(sprintf("...sample %s done", x), stderr())
  }
  write_te_counts(ct_te, "CT/squire_te.tsv")
  write_te_counts(ct_te_fwd, "CT/squire_te_fwd.tsv")
  write_te_counts(ct_te_rev, "CT/squire_te_rev.tsv")
  ct_subf <- as.data.frame(ct_subf)
  write.table(ct_subf, "CT/squire_subf.tsv", sep = "\t", quote = F,
              row.names = F)
  write("...SQuIRE postprocessing done", stderr())
} # end function

for (dbname in args) {
  checkpoint_fn <-sprintf("mapping/%s/%s/mapping.noerror", sl, dbname)
  if (!all(file.exists(checkpoint_fn))) {
    write("ERROR: mapping did not complete properly, exiting", stderr())
    quit(save="no", status = 1)
  }
  join_counts(sl, dbname, "counts")
  join_counts(sl, dbname, "counts_pri")
  if (!grepl("^REP", dbname)) {
    # the following do not apply to the databases of the consensus
    # sequences whose name starts with REP
    join_counts(sl, dbname, "counts_rm")
    join_counts(sl, dbname, "counts_pri_rm")
    for (basefname in c("counts_jct_fwd", "counts_jct_rev", "counts_jct",
    "counts_unassigned_rev", "counts_exon")) {
      file_list <- sprintf("mapping/%s/%s/%s.tsv.gz", sl, dbname, basefname)
      if (!all(file.exists(file_list))) {
        write(sprintf
        ("WARNING: %s.tsv.gz not found for all samples, skipping (DB=%s)",
        basefname, dbname), stderr())
      } else {
        join_counts(sl, dbname, basefname)
      }
    }
  }
  # check if there are SQuIRE results and process them
  run_squire <- Sys.getenv("RUN_SQUIRE")
  index_root <- Sys.getenv("INDEX_ROOT")
  squire_dir <- sprintf("%s/%s/squire", index_root, dbname)
  if(dir.exists(squire_dir) && run_squire=="1") {
    checkpoint_fn <-sprintf("mapping/%s/squire/squire.noerror", sl)
    if (!all(file.exists(checkpoint_fn))) {
      write("ERROR: SQuIRE did not complete properly, exiting", stderr())
      write("It is possible to skip this attempt to post-process SQuIRE",
            stderr())
      write("  by commenting out RUN_SQUIRE in config.sh", stderr())
      quit(save="no", status = 1)
    }
    join_squire_counts(sl, squire_dir)
  }
}

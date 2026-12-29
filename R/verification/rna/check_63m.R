# From research/R   Rscript verification/rna/check_63m.R
source("verification/rna/retention_checks.R")
v <- file.path(study,"verify")
pairs <- read_tsv(tables,"paired_counts")
checks <- list()
for (name in c("v_ring1b","v_atac","v_260812","v_p12_me3")) {
  target <- read_tsv(v,name)
  ids <- if (name=="v_260812") sub("_i([0-9]+)_","_260812_i\\1_Bap1_",target$library) else target$library
  x <- pairs[match(ids,pairs$library),]
  if (name=="v_260812") {
    # Fresh paths and historical paths have the same library / filename suffix.
    stopifnot(identical(basename(dirname(x$path)),basename(dirname(target$path))),
              identical(basename(x$path),basename(target$path)))
    x$library <- sub("_260812_i([0-9]+)_Bap1_","_i\\1_",x$library)
    x$path <- basename(dirname(x$path))
    target$path <- basename(dirname(target$path))
  }
  x$chr14_30_35_raw <- x$lw_raw
  x$chr14_30_35_col <- x$lw_col_st
  x$libwide_dup_frac <- round(x$lw_dup_st,4)
  names(x) <- sub("^st_","col_",names(x))
  checks[[name]] <- compare_sheet(x[names(target)],target,name,atol=0,rtol=0)
}
ring <- read_tsv(v,"v_ring1b_keys")
x <- subset(pairs,startsWith(library,"RING1B_"))
x$lw_dup_ns <- round(x$lw_dup_ns,4)
x$lw_dup_st <- round(x$lw_dup_st,4)
checks$ring <- compare_sheet(x[names(ring)],ring,"orientation-aware counts",atol=0,rtol=0)
diag <- read_tsv(tables,"duplicate_diagnostics")
lines <- readLines(file.path(v,"v_diag_keys.log"))[-1]
stopifnot(identical(diag$library,sub(" .*","",lines)))
old <- diag["library"]
for (name in setdiff(names(diag),"library"))
  old[[name]] <- as.integer(sub(paste0(".*'",name,"': ([0-9]+).*"),"\\1",lines))
checks$diag <- compare_sheet(diag,old,"initial diagnostic")
dup <- read_tsv(tables,"dup_check")
checks$dups <- compare_sheet(printed(dup),read_tsv(study,"dup_check"),"read-one duplication",atol=0,rtol=0)
write_checks(do.call(rbind,checks),"verification/rna/63m.tsv")

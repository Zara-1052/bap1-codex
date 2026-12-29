# verification/chromatin/check_21_serialization.R
# Can a change of elementary arithmetic account for every difference
# between the native R panels and both earlier serialized releases?
# Unit: a complete chromosome, separately for both split assignments.
# Inputs: 21b and 21c products or 03b tiles and 21h R products.
# Outputs: verification/chromatin/history/serialization/<label>/
# From research/R after setting the paths described in 21_variant/REPLAY.md
# Rscript verification/chromatin/check_21_serialization.R

library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("shared/precision.R")
source("21_variant/arm_effects.R")
source("21_variant/arm_measurements.R")
source("21_variant/grid_windows.R")
source("verification/chromatin/precision_21.R")
target <- Sys.getenv("BAP1_SERIAL_TARGET","anchor")
label <- Sys.getenv("BAP1_SERIAL_RUN","run1")
folder <- Sys.getenv("BAP1_ARM_DIR")
history <- "../investigations/asymmetry/results"
out <- file.path("verification/chromatin/history/serialization",label,target)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
stopifnot(target %in% c("anchor","grid"),nzchar(folder),dir.exists(folder))
grid <- target=="grid"
chromosomes <- chromosomes_mm10
focus <- Sys.getenv("BAP1_ARM_CHROM")
if (nzchar(focus)) chromosomes <- strsplit(focus,",",fixed=TRUE)[[1L]]
stopifnot(all(chromosomes %in% chromosomes_mm10),!anyDuplicated(chromosomes))
manifest <- if (grid) "grid_sources.tsv" else "contrasts_manifest.tsv"

# 1. Reuse only the keys and measurements calculated in R ----
# The native script and the extra check choose splits with the same
# registered track IDs. This test is independent of the old programs.
layout <- list(pools=readRDS("01_measurements/tables/library_qc.rds"),
               run=fread("21_variant/tables/splits.tsv"),
               number=fread("21_variant/tables/historical/splits.tsv"),
               early=fread("02_chromatin_signals/tables/chromatin_tracks.tsv")[
                 role=="primary" & stage=="P12" & mark %in% c("ac","me3","ub")])
stopifnot(identical(layout$run$track,layout$number$track))
order_only <- ordered_arithmetic(FALSE)
order_and_log <- ordered_arithmetic(TRUE)
writer <- reticulate::import_from_path("encode_21_frame","verification/chromatin",convert=FALSE)
cat(target,"checking",paste(chromosomes,collapse=" "),format(Sys.time()),"\n")

# 2. Measure each difference before opening the comparison receipts ----
# Each output panel exists only in memory. A hash check covers identities,
# NA patterns, field order and every stored value at once. A mismatch
# merits a separate investigation even when numerical tolerances pass.
receipts <- list()
for (chr in chromosomes) {
  path <- file.path(out,paste0(chr,"_manifest.tsv"))
  if (file.exists(path)) stop("Choose another BAP1_SERIAL_RUN to preserve ",path)
  cat(format(Sys.time()),chr,"calculating",target,"responses in R\n")
  result <- if (grid) fixed_width(chr,folder,layout) else anchored(chr,folder,layout)
  frame <- result$frame
  different <- result$changes
  changed <- !is.null(different) && nrow(different)>0L
  if (changed) {
    write_precise(different,file.path(out,paste0(chr,"_differences.tsv")))
    print(different[,.(values=.N,maximum=max(abs(change)),sign_changes=sum(sign_changed)),by=operation])
  }
  rows <- list()
  for (numbered in c(FALSE,TRUE)) {
    id <- if (numbered) "number" else "run"
    fresh <- encode_panel(frame,grid,numbered,writer)
    source <- if (numbered) file.path(history,"number_splits") else history
    prior <- fread(file.path(source,manifest))[chrom==chr]
    stopifnot(nrow(prior)==1L)
    if (!grid) stopifnot(prior$rows==nrow(frame))
    observed <- if (!changed) 0L else {
      alternate <- startsWith(different$quantity,"number_")
      replaced <- sub("^number_","",grep("^number_",names(frame),value=TRUE))
      if (numbered) sum(!different$quantity %in% replaced) else sum(!alternate)
    }
    fields <- sum(!startsWith(names(frame),"number_"))
    rows[[id]] <- data.table(chrom=chr,version=id,rows=nrow(frame),fields=fields,
       native_changes=observed,bytes=fresh$bytes,sha256=fresh$sha256,
       expected_bytes=prior$size,expected_sha256=prior$sha256,
       exact=fresh$bytes==prior$size & fresh$sha256==prior$sha256)
    cat(format(Sys.time()),chr,id,nrow(frame),"rows,",observed,"arithmetic changes,",
        "serialized match",rows[[id]]$exact,"\n")
  }
  receipts[[chr]] <- rbindlist(rows)
  fwrite(receipts[[chr]],path,sep="\t")
  rm(frame,result,different)
  gc()
}
all <- rbindlist(receipts)
print(all[,.(files=.N,rows=sum(rows),changed_values=sum(native_changes),matches=sum(exact)),by=version])
if (any(!all$exact)) {
  print(all[exact==FALSE])
  stop("Inspect complete serializations before interpreting agreement")
}
cat("All stored bytes verified for",target,"in",out,"\n")

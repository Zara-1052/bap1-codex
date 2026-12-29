# Rscript verification/external/check_45a.R
# All integer and float32 fields are compared exactly. Also check the
# underlying per-CpG calculation at fixed and source-random positions.
source("verification/core/compare.R")
source("shared/dyad_counts.R")
tables <- "45_acquisition/tables"
original <- "../investigations/acquisition/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
manifest <- read_tsv(file.path(original,"tiles.tsv"))
tiles <- read_tsv(file.path(tables,"tiles.tsv"))
ev <- list(compare_tables(tiles,manifest[names(tiles)],"support"),
           compare_tables(file.path(tables,"libraries.tsv"),file.path(original,"libraries.tsv"),"pools"))
check_tile <- function(chr) {
  x <- readRDS(file.path("45_acquisition/tiles",paste0(chr,".rds")))
  files <- c(file.path(retained,"acquisition/tiles",paste0(chr,".parquet")),
             file.path(retained,c("quant/P12","quant/adult","cg"),paste0(chr,".npz")))
  expected <- unlist(manifest[manifest$chrom==chr,c("sha256","p12","adult","grid")])
  hashes <- vapply(files,function(f) digest::digest(file=f,algo="sha256"),"")
  stopifnot(all(hashes==expected))
  old <- read_parquet(files[1])
  comparison <- compare_tables(x,old,chr)
  bad <- comparison[comparison$failed>0, ]
  if (nrow(bad)) {
    difference <- lapply(bad$field,function(field) {
      j <- which(x[[field]] != old[[field]])
      data.frame(chrom=chr,start=x$start[j],field,actual=x[[field]][j],expected=old[[field]][j])
    })
    write_precise(do.call(rbind,difference),file.path("verification/external/iterations",
                                                     paste0("45a_",chr,".tsv")))
  }
  np <- reticulate::import("numpy", convert=FALSE)
  rng <- np$random$default_rng(as.integer(53780 + as.integer(sub("chr","",chr))))
  direct <- c(1L,nrow(x),which.max(x$n),array_from_file(rng$integers(as.integer(nrow(x)),size=3L))+1L)
  input <- common_dyads(chr)
  for (i in direct) {
    selected <- which(input$pos>=x$start[i] & input$pos<x$end[i])
    stopifnot(length(selected)==x$n[i])
    for (metric in c("mc","hmc","total")) {
      values <- 100*input$counts[[metric]][selected,,drop=FALSE] / input$depth[selected,,drop=FALSE]
      stopifnot(all(float32(colMeans(values))==as.numeric(x[i,paste0(metric,0:15)])))
    }
  }
  cat(chr,nrow(x),"windows, direct tests at",x$start[direct],"\n")
  comparison
}
source("shared/precision.R")
checks <- parallel::mclapply(tiles$chrom,check_tile,mc.cores=workers,mc.preschedule=FALSE)
failed <- which(!vapply(checks,is.data.frame,TRUE))
if (length(failed)) stop(tiles$chrom[failed[1]]," ",checks[[failed[1]]])
save_comparison(do.call(rbind,c(ev,checks)),"verification/external/45a.tsv")

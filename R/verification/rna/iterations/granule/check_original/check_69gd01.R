# verification/rna/check_69gd01.R
# Rscript verification/rna/check_69gd01.R from research/R in mariner_env
source("shared/geo_records.R")
source("shared/precision.R")
out <- "69_granule_dna/tables"
references <- "../investigations/granule_dna/results"
checks <- lapply(c("runs.tsv","metadata.tsv"),function(file) {
  reference <- file.path(references,file)
  measured <- file.path(out,file)
  a <- read.delim(reference,check.names=FALSE)
  b <- read.delim(measured,check.names=FALSE)
  stopifnot(identical(a,b),file_sha(reference)==file_sha(measured))
  data.frame(file,rows=nrow(b),fields=ncol(b),sha256=file_sha(measured),status="byte exact")
})
runs <- read.delim(file.path(out,"runs.tsv"))
all <- read.delim(file.path(out,"sra_records.tsv"))
# The first catalogue failed before the lane join. Duplicate experiment
# packages would double both runs and spots had the guard been omitted.
expected <- paste0("SRR",38318573:38318580)
initial <- try(stopifnot(identical(all$run,expected),all(table(all$gsm)==2L)),silent=TRUE)
log1 <- readLines("../logs/granule_dna_catalog.log")
log2 <- readLines("../logs/granule_dna_lanes.log")
stopifnot(any(grepl("AssertionError",log1)),inherits(initial,"try-error"),all(table(all$run)==2L),
          all(table(all$gsm)==4L),all(table(runs$gsm)==2L),
          all(vapply(runs$run,function(run) any(grepl(paste0("'",run,"': 2"),log2,fixed=TRUE)),TRUE)))
stopifnot(!anyDuplicated(runs$run),identical(runs$run,expected),
          identical(runs$stage,rep(c("P7","P21"),each=4L)),
          identical(runs$channel,rep(c("BS","OxBS"),each=2L,times=2L)),
          sum(runs$spots)==1213304075,sum(all$spots)==2*sum(runs$spots))
cat("Initial guard failed at",nrow(all),"rows for",nrow(runs),"runs, as logged\n")
print(do.call(rbind,checks))
write_precise(do.call(rbind,checks),"verification/rna/69gd01.tsv")
write_precise(data.frame(run=runs$run,returned=as.integer(table(all$run)),distinct=1L,
  spots_before=as.numeric(tapply(all$spots,all$run,sum)),spots_after=runs$spots),"verification/rna/69gd01_initial.tsv")

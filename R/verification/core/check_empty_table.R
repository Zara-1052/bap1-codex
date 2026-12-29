# Rscript verification/core/check_empty_table.R
# Confirm the older empty-file behavior, then repeat 24e3.3 from the
# actual chromosome intermediates and verify the regenerated diagnostic.
suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("shared/measurements.R")
old <- "verification/core/iterations/empty_gzip_24e3.bin"
stopifnot(system2("gzip",c("-t",old))!=0L)
out <- "24_scale/tables/trace"
library_effects <- fread(file.path(out,"rounding_by_track.tsv"))
normalizer <- fread(file.path(out,"quantiles.tsv"))[type=="input"]
files <- file.path(out,"chromosomes",paste0("chr",c(1:19,"X"),".rds"))
names(files) <- paste0("chr",c(1:19,"X"))
pairs <- rbindlist(lapply(files,function(f) readRDS(f)$scaled),idcol="chrom")
pairs[,factor:=normalizer$nf_z99[match(lib,normalizer$lib)]]
pairs[,predicted:=float32(round(before/factor,2L))]
exceptions <- pairs[predicted!=after]
stopifnot(nrow(exceptions)==0,all(library_effects$different==0),sum(library_effects$n)==sum(pairs$bins))
file <- file.path(out,"rounding_exceptions.tsv.gz")
write_precise(exceptions,file)
stopifnot(system2("gzip",c("-t",file))==0L,identical(names(read.delim(file)),names(exceptions)),
          nrow(read.delim(file))==0)
cat(sum(pairs$bins),"bin-library pairs, zero rounding exceptions. Valid header and gzip trailer.\n")

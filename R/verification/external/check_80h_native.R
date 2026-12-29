# Rscript verification/external/check_80h_native.R
# Check the isolated native fit against its own archived version. Exact
# coefficients, training scales, held errors and output decisions.
source("shared/precision.R")
old <- "80_discordance/native_ridge"
fresh <- Sys.getenv("BAP1_NATIVE_RIDGE",file.path(old,"rerun"))
files <- c(file.path("ridge",list.files(file.path(old,"ridge"),pattern="[.]rds$")),
    "chr1_predictions.tsv.gz","linear_blocks.tsv.gz","linear_results.tsv","scaling_checks.tsv")
stopifnot(length(files)==24L,normalizePath(fresh)!=normalizePath(old))
compare <- function(f) {
    original <- file.path(old,f)
    rerun <- file.path(fresh,f)
    exact_object <- if (endsWith(f,".rds")) identical(readRDS(original),readRDS(rerun)) else
        identical(readLines(original),readLines(rerun))
    sha <- function(path) digest::digest(file=path,algo="sha256")
    data.frame(file=f,old_hash=sha(original),new_hash=sha(rerun),exact_object)
}
records <- do.call(rbind,lapply(files,compare))
print(table(records$old_hash==records$new_hash,records$exact_object))
write_precise(records,"verification/external/80h_native_replay.tsv")
stopifnot(all(records$exact_object))
a <- read.delim(file.path(fresh,"linear_blocks.tsv.gz"))
b <- read.delim("80_discordance/tables/linear_blocks.tsv.gz")
key <- c("mode","cohort","outcome","comparison","chrom")
stopifnot(identical(a[key],b[key]))
outside <- abs(a$without_sse-b$without_sse)>2e-9+1e-11*abs(b$without_sse)
reference <- read.delim("verification/external/80h_sse_changes.tsv")
stopifnot(nrow(reference)==sum(outside),all(a[outside,key]==reference[key]))
print(a[outside,key])

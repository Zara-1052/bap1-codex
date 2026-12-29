# Rscript verification/external/check_42d.R
# After recover_42.py, compare each original measurement directly in
# memory, avoiding the removed lineage/loci cache. The external 02b
# HDF5 files need to be available. Every value and position is exact.
source("verification/external/measurements.R")
source("shared/precision.R")
folder <- Sys.getenv("BAP1_LINEAGE_REF")
stopifnot(nzchar(folder),file.exists(file.path(folder,"requests.parquet")))
Sys.setenv(RESEARCH=normalizePath(".."),
    WORK=Sys.getenv("BAP1_WORK","/data2/codex/work"),
    REPOS=Sys.getenv("BAP1_REPOS","/data2/codex/repos"))
windows <- c("core","near","local","regional")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
table <- setNames(lapply(windows,function(w) readRDS(
    file.path("42_lineage/tables",paste0(w,".rds")))),windows)
# The original windows were written with a chromosome index then
# reordered globally. Match source row IDs explicitly on each contig.
one <- function(chr) {
    py <- reticulate::import_from_path("external",file.path(folder,"core"),convert=FALSE)
    pathlib <- reticulate::import("pathlib",convert=FALSE)
    source <- reticulate::py_to_r(py$measure_set(pathlib$Path(folder),chr))
    out <- lapply(windows,function(w) {
        actual <- table[[w]]
        x <- actual[actual$chrom==chr,]
        y <- source[source$window==w,]
        stopifnot(identical(as.integer(x$index_anchor),as.integer(y$index_anchor)))
        compare_tables(x,y,paste(chr,w,sep="_"))
    })
    cat(chr,nrow(source),"rows across four measurement widths\n")
    do.call(rbind,out)
}
parts <- parallel::mclapply(paste0("chr",1:19),one,mc.cores=workers,mc.preschedule=TRUE)
bad <- which(!vapply(parts,is.data.frame,TRUE))
if(length(bad)) stop("Failed on chr",bad[1]," ",parts[[bad[1]]])
comparison <- do.call(rbind,parts)
stopifnot(sum(comparison$rows[comparison$field=="chrom"])==sum(vapply(table,nrow,0L)))
save_comparison(comparison,"verification/external/42d_rebuilt.tsv")

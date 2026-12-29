# Rscript verification/external/check_57a.R
# Every count, strand, missingness decision, cutoff and decoded percentage
# is compared exactly. Allow 1e-13 for summaries of the depth and rounding.
source("verification/core/compare.R")
source("shared/formats.R")
data.table::setDTthreads(1L)
old <- "../investigations/em_strands"
release <- "57_em/tables"
file <- file.path(old,"input/cg_strands.zip")
stopifnot(digest::digest(file=file,algo="sha256")=="ff7dab93e5788a15db3e032931d67f32f4343d01cadeebb7abebc2cf02ec7c7a",
          file.size(file)==7377329,system2("unzip",c("-tqq",file))==0L)
ev <- list()
for (name in c("R_depth.tsv","export.tsv")) {
  x <- read_tsv(file.path(release,name))
  y <- read_tsv(file.path(old,"results",name))
  if (name=="export.tsv") {
    # Preserve nanosecond timestamps as decimal text, without roundoff.
    read_time <- function(f) data.table::fread(f,colClasses=c(source_mtime_ns="character"))$source_mtime_ns
    x$source_mtime_ns <- read_time(file.path(release,name))
    y$source_mtime_ns <- read_time(file.path(old,"results",name))
  }
  ev[[name]] <- compare_tables(x,y,name,NULL,
                  intersect(names(x),c("depth_mean","maximum_error_percent")),1e-13)
}
manifest <- file.path(release,"export_manifest.json")
stopifnot(digest::digest(file=manifest,algo="sha256")==
            digest::digest(file=file.path(old,"results/export_manifest.json"),algo="sha256"))
Sys.setenv(RESEARCH=normalizePath(".."),WORK=Sys.getenv("BAP1_WORK","/data2/codex/work"),
           REPOS=Sys.getenv("BAP1_REPOS","/data2/codex/repos"))
sys <- reticulate::import("sys",convert=FALSE)
sys$path$insert(0L,normalizePath("../code/core"))
sys$path$insert(0L,normalizePath(old))
original <- reticulate::import("release",convert=FALSE)
ref <- original$decode(emit=FALSE)
x <- readRDS(file.path(release,"paired.rds"))
stopifnot(all(x$samples==unlist(reticulate::py_to_r(original$SAMPLES))))
ev$panel <- compare_tables(x$panel,reticulate::py_to_r(ref[[0L]]),"panel")
for (k in 1:3) {
  label <- c("percent","depth","hundredths")[k]
  z <- array_from_file(ref[[k]])
  stopifnot(identical(dim(z),dim(x[[label]])))
  columns <- function(a) {
    frame <- as.data.frame(matrix(a,nrow=nrow(a)))
    names(frame) <- as.vector(outer(x$samples,c("plus","minus"),paste,sep="_"))
    frame
  }
  ev[[label]] <- compare_tables(columns(x[[label]]),columns(z),label)
}
save_comparison(do.call(rbind,ev),"verification/external/57a.tsv")

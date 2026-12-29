# Rscript verification/external/check_55h.R
# Exact alignment and integer call content. Reference aggregation was
# performed by the independent historical review of these windows.
source("verification/core/compare.R")
source("shared/formats.R")
path <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"scratch/match_audit/dyads.npz")
stopifnot(digest::digest(file=path,algo="sha256")=="b32220ba06d4bf547d4bb56fc33ed43f802a5478fe19bc27e9d4aee1c1b63aef")
audit <- "55_regulatory/audit"
x <- readRDS(file.path(audit,"dyads.rds"))
y <- read_npz(path)
stopifnot(identical(dim(x$counts),dim(y$counts)))
make_table <- function(q) {
  frame <- as.data.frame(matrix(q$counts,nrow=length(q$site)))
  names(frame) <- as.vector(outer(dimnames(x$counts)[[2]],dimnames(x$counts)[[3]],paste,sep="_"))
  data.frame(site=q$site,pos=q$pos,code=q$code,frame,check.names=FALSE)
}
ev <- compare_tables(make_table(x),make_table(y),"positions")
summary_check <- compare_tables(file.path(audit,"extraction.tsv"),"../reviews/match_audit/extraction.tsv","summary","chrom")
save_comparison(rbind(ev,summary_check),"verification/external/55h.tsv")

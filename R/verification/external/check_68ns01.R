# Rscript verification/external/check_68ns01.R
# Panel counts, one-based conversion, all masks and held offsets must
# match exactly. Verify the source file before using any array.
source("verification/core/compare.R")
source("68_sites/linked_counts.R")
source_dir <- "../investigations/nanopore"
results <- file.path(source_dir,"results")
cache <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"scratch/nanopore")
rows <- read_tsv(file.path(nano_site_tables,"panel.tsv"))
source_rows <- read_tsv(file.path(results,"panel.tsv"))
ev <- list(compare_tables(rows[1:5],source_rows[1:5],"panel"),
  compare_tables(file.path(nano_site_tables,"held.tsv"),file.path(results,"held.tsv"),"held"))
check_array <- function(x,y,field,chr) {
  stopifnot(identical(dim(x),dim(y)),length(x)==length(y),!anyNA(x),!anyNA(y))
  bad <- which(x!=y)
  j <- if (length(bad)) bad[1] else NA_integer_
  data.frame(chr,field,n=length(x),errors=length(bad),first=j,actual=x[j],expected=y[j])
}
details <- list()
for (chr in autosomes) {
  path <- file.path(cache,"panel",paste0(chr,".npz"))
  stopifnot(digest::digest(file=path,algo="sha256")==source_rows$sha256[source_rows$chrom==chr])
  old <- read_npz(path)
  d <- linked_chrom(chr)
  now <- list(index=d$index-1L,region=d$region-1L,words=d$words,shifted=d$shift,cg21=d$other,
    masks=t(d$masks),lab=d$lab,start=d$start,gc=d$gc,subsets=colnames(d$masks))
  stopifnot(setequal(names(old),names(now)))
  for (field in names(now)) details[[paste(chr,field)]] <- check_array(now[[field]],old[[field]],field,chr)
  cat(chr,length(d$pos),"positions\n")
}
tab <- do.call(rbind,details)
write_precise(tab,"verification/external/68ns01_arrays.tsv")
print(aggregate(cbind(n,errors)~field,tab,sum))
stopifnot(sum(tab$errors)==0)
# The log records counts by screen, not the affected coordinates.
lines <- grep("^boundary ",readLines(file.path(source_dir,"logs/regions.log")),value=TRUE)
reported <- read.table(text=lines,col.names=c("tag","chrom","group","split","n"))[-1]
b <- read_tsv(file.path(nano_site_tables,"boundaries.tsv"))
ordered <- read_tsv(file.path(nano_site_tables,"boundary_arithmetic.tsv"))
keys <- c("chrom","start","group","split")
ev$sequential <- compare_tables(b[keys],ordered[ordered$changed_sequential,keys],"sequential",keys)
b <- ordered[ordered$changed_historical,]
ev$boundaries <- compare_tables(aggregate(list(n=b$start),b[c("chrom","group","split")],length),
     reported,"boundary_changes",c("chrom","group","split"))
save_comparison(do.call(rbind,ev),"verification/external/68ns01.tsv")

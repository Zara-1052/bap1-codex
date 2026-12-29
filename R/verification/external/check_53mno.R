# Rscript verification/external/check_53mno.R
# Exact masks, counts, omissions and pairing decisions. For sums permit
# 1e-8 plus 1e-11 relative for order of accumulation. Ten significant
# digits for effects. Record and inspect any numerical sign differences.
source("verification/core/compare.R")
source("shared/formats.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
tables <- "53_sequence/tables"
archive <- "../investigations/sequence/results"
cache <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/sequence")
metrics <- c("available","windows","high","low","pairs")
label <- c("population","method","feature","contrast","group")
columns <- c(label,"design")
evidence <- changed <- list()
numeric_signs <- function(a,b,fields,key,tag) {
  align <- function(x) x[do.call(order,c(unname(x[key]),list(method="radix"))), ]
  a <- align(a)
  b <- align(b)
  flags <- list()
  for (field in fields) {
    i <- which(sign(a[[field]])!=sign(b[[field]]))
    if (length(i)) flags[[field]] <- data.frame(tag,a[i,key],field,actual=a[[field]][i],old=b[[field]][i],
                                              row.names=NULL)
  }
  dplyr::bind_rows(flags)
}
for (mode in c("main","depth5","strong","external")) {
  name <- paste0("pairs_",mode)
  ref <- read_tsv(file.path(archive,paste0(name,"_files.tsv")))
  folder <- if (mode=="external") "53_sequence/cortical_pairs" else "53_sequence/pairs"
  for (i in seq_len(nrow(ref))) {
    chr <- ref$chrom[i]
    path <- file.path(cache,name,paste0(chr,".parquet"))
    stopifnot(digest::digest(file=path,algo="sha256")==ref$sha256[i])
    first <- readRDS(file.path(folder,paste0(chr,".rds")))
    x <- first[first$method==mode & !endsWith(first$group,"_restored"), ]
    y <- read_parquet(path)
    key <- c(label,"split","chrom")
    stopifnot(!anyDuplicated(x[key]),!anyDuplicated(y[key]),nrow(y)==ref$rows[i])
    tag <- paste(mode,chr)
    evidence[[tag]] <- compare_tables(x,y,tag,key,setdiff(names(y),c(key,metrics)),1e-8,1e-11)
  }
  for (suffix in c("_chrom.tsv.gz",".tsv.gz","_by_split.tsv.gz","_unsupported.tsv")) {
    file <- paste0(name,suffix)
    x <- read_tsv(file.path(tables,file))
    y <- read_tsv(file.path(archive,file))
    key <- switch(suffix,"_chrom.tsv.gz"=c(label,"split","chrom"),
             ".tsv.gz"=c(columns,"measure"),"_by_split.tsv.gz"=c(columns,"split"),columns)
    stopifnot(!anyDuplicated(x[key]),!anyDuplicated(y[key]))
    fixed <- c(key,metrics,as.vector(outer(metrics,c("_min","_max"),paste0)),"measure","reason")
    numeric <- setdiff(names(y),fixed)
    rtol <- if (startsWith(suffix,"_chrom")) 1e-11 else 5.1e-10
    evidence[[file]] <- compare_tables(x,y,file,key,numeric,1e-8,rtol)
    if (suffix %in% c(".tsv.gz","_by_split.tsv.gz")) changed[[file]] <- numeric_signs(x,y,numeric,key,file)
    cat(file,nrow(y),"rows,",sum(evidence[[file]]$failed),"errors\n")
  }
}
flips <- dplyr::bind_rows(changed)
if (!nrow(flips)) flips <- data.frame(tag=character(),field=character(),actual=numeric(),old=numeric())
write_precise(flips,"verification/external/53mno_signs.tsv.gz")
save_comparison(do.call(rbind,evidence),"verification/external/53mno.tsv")
if (nrow(flips)) {
  print(head(flips))
  stopifnot(max(abs(flips$actual),abs(flips$old))<1e-8)
}

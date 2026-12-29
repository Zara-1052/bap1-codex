# Rscript verification/external/check_58g.R
# Exact sorted site indices paired to preferred-side labels. Sums of at
# most 211420 percentages allow 1e-9 (primary additivity bound 1e-8),
# plus relative 5.1e-12 for 12-digit text. No rounding of sample decisions.
source("verification/core/compare.R")
source("58_evoc/paired_assays.R")
data.table::setDTthreads(1L)
old <- "../investigations/evoc_strands/results"
replay <- "verification/external/iterations/58/rates"
z <- paired_strands()
jobs <- chemical_assignments()
dirs <- side_definitions(z$design)
sets <- lapply(jobs,function(job) screen_sites(z$panel,job$screen))
within <- lapply(jobs,function(job) Reduce(pmin,as.data.frame(z$each[,job$test])))
side <- c("favored","other","gap","mean")
choice <- c("group","rule","method","screen","sex")
detail <- c("effect","chemical")
tests <- list()
for (tag in c("rates_support","rates_by_screen","rates")) {
  x <- read_tsv(file.path(evoc_tables,paste0(tag,".tsv.gz")))
  y <- read_parquet(file.path(replay,paste0(tag,".parquet")))
  ids <- switch(tag,rates_support=choice,rates_by_screen=c(choice,detail),
                   rates=c(choice[1:3],detail,"side"))
  numeric <- switch(tag,rates_support=character(),rates_by_screen=side,
                   rates=c("value","lo","hi","minimum","maximum",pair_labels,"pool_lo","pool_hi"))
  stopifnot(!anyDuplicated(x[ids]))
  tests[[paste(tag,"printed")]] <- compare_tables(x,file.path(old,paste0(tag,".tsv.gz")),
                                  paste(tag,"printed"),ids,numeric,1e-9,5.1e-12)
  if (tag=="rates_support") {
    x$membership <- vapply(seq_len(nrow(x)),function(i) {
      d <- x[i, ]
      key <- paste0(d$screen,d$sex)
      depth <- if (startsWith(d$rule,"all")) z$common else
         if (startsWith(d$rule,"joint")) z$joint else within[[key]]
      a <- oriented_sites(sets[[key]][[d$group]],dirs[[d$method]],depth,
         if (endsWith(d$rule,"1")) 1L else 3L,z$chrom,z$panel$start)
      b <- as.integer(rbind(a$index-1L,a$reverse))
      digest::digest(writeBin(b,raw(),size=4L,endian="little"),algo="sha256",serialize=FALSE)
    },"")
  }
  if (tag=="rates") {
    p <- match(do.call(paste,x[ids]),do.call(paste,y[ids]))
    for (field in c("value","lo","hi","pool_lo","pool_hi")) {
      a <- x[[field]]
      b <- y[[field]][p]
      stopifnot(identical(is.na(a),is.na(b)),all(sign(a[!is.na(a)])==sign(b[!is.na(b)])))
    }
  }
  tests[[tag]] <- compare_tables(x,y,tag,ids,numeric,1e-9)
}
assignments <- readRDS(file.path(evoc_tables,"rate_omissions.rds"))
values <- dplyr::bind_rows(lapply(names(assignments),function(job) {
  dplyr::bind_rows(lapply(assignments[[job]],function(record) {
    n <- nrow(record$tags)%/%4L
    tag <- record$tags[seq_len(n),detail]
    x <- matrix(record$values,ncol=4L,dimnames=list(NULL,side))
    data.frame(record$key,screen=jobs[[job]]$screen,sex=jobs[[job]]$sex,
        omit=rep(0:19,n),tag[rep(seq_len(n),each=20L), ],x,row.names=NULL)
  }))
}))
ref <- read_parquet(file.path(replay,"omitted.parquet"))
tests$omissions <- compare_tables(values,ref,"omissions",c(choice,"omit",detail),side,1e-9)
save_comparison(do.call(rbind,tests),"verification/external/58g.tsv")

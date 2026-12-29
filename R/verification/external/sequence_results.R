# Tables from the sequence association fits. The 11 significant-digit
# release has relative rounding up to 5e-11. Contrasts use ten digits.
# Allow 1e-8 absolute for solved slopes, differences of large grouped
# totals and cancellation in contrasts. Check exact keys, missingness,
# eligibility, ranges across zero and biological signs outside ±1e-8.
source("verification/core/compare.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
sequence_keys <- c("source","version","spec","group")
check_results <- function(tags,label,root="53_sequence/tables") {
  old <- "../investigations/sequence/results"
  ev <- flips <- list()
  for (tag in tags) {
    type <- sub("^.*_","",tag)
    file <- paste0(tag,if (type %in% c("effects","pace","observed","support","contrasts")) ".tsv.gz" else ".tsv")
    x <- read_tsv(file.path(root,file))
    y <- read_tsv(file.path(old,file))
    key <- switch(type,correlations="feature",inflation=c("model","feature"),
       support=c("chrom","source","index"),unsupported=sequence_keys,
       c(sequence_keys,if (type=="contrasts") "other","model","feature","effect","outcome"))
    stopifnot(!anyDuplicated(x[key]),!anyDuplicated(y[key]))
    discrete <- c(key,grep("^(other_)?(tiles|dyads|cells)_(min|max)$",names(y),value=TRUE))
    num <- if (type %in% c("support","unsupported")) character() else setdiff(names(y),discrete)
    rel <- if (type=="contrasts") 5.1e-10 else 5.1e-11
    ev[[tag]] <- compare_tables(x,y,tag,key,num,1e-8,rel)
    cat(tag,nrow(y),"rows,",sum(ev[[tag]]$failed),"failures\n")
    if (!type %in% c("effects","pace","observed","contrasts")) next
    # Record every actual change in numerical sign, including exact
    # identities such as the mean pace residual for total CG.
    align <- function(x) x[do.call(order,c(unname(x[key]),list(method="radix"))), ]
    a <- align(x)
    b <- align(y)
    for (k in num) {
      at <- which(sign(a[[k]])!=sign(b[[k]]))
      if (length(at)) flips[[paste(tag,k)]] <- data.frame(tag,a[at,key],field=k,
          observed=a[[k]][at],reference=b[[k]][at],row.names=NULL)
    }
  }
  shifts <- dplyr::bind_rows(flips)
  if (!nrow(shifts)) shifts <- data.frame(tag=character(),field=character(),observed=numeric(),reference=numeric())
  write_precise(shifts,paste0("verification/external/",label,"_near_zero.tsv.gz"))
  save_comparison(do.call(rbind,ev),paste0("verification/external/",label,".tsv"))
  if (nrow(shifts)) {
    print(table(shifts$tag,shifts$field))
    print(head(shifts))
    stopifnot(max(abs(shifts$observed),abs(shifts$reference))<=1e-8)
  }
}

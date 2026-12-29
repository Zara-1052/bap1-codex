# Rscript verification/external/check_68nm02.R
# Compare each chromosome's complete moment arrays, retaining sample,
# split, column and row of the largest discrepancy. Array order matches
# the per-chromosome index. Integer decisions are exact. Permit absolute
# 1e-8 for cancellation in sums over up to 900,000 centered products,
# plus 5e-12 of large totals for the different summation and BLAS orders.
source("verification/core/compare.R")
source("68_amount/analysis_sets.R")
archive <- "../investigations/nanopore"
root <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/nanopore/moments")
terms <- read_preferences()$labels
keys <- c("version","kind","group","split","sample")
hash <- function(file) digest::digest(file=file,algo="sha256")
checks <- arrays <- list()
for (stage in names(stages)) {
  manifest <- read_tsv(file.path(archive,"results",paste0(stage,"_moments.tsv")))
  for (chr in autosomes) {
    stem <- file.path(root,stage,chr)
    path <- paste0(stem,".npz")
    index <- paste0(stem,".tsv")
    m <- manifest[manifest$chrom==chr,]
    stopifnot(nrow(m)==1,hash(path)==m$sha256,hash(index)==m$index,file.size(path)==m$bytes)
    a <- readRDS(moment_path(stage,chr))
    b <- read_npz(path)
    meta <- read_tsv(index)
    stopifnot(nrow(a$meta)==m$n,all(b$labels==terms),all(b$metrics==nano_outcomes[-15]))
    fresh <- a$meta
    fresh$split <- as.integer(fresh$split)
    meta$split <- as.integer(meta$split)
    tag <- paste(stage,chr)
    checks[[tag]] <- compare_tables(fresh,meta,tag)
    for (field in names(a$products[[1]])) {
      actual <- t(vapply(a$products,function(p) as.vector(p[[field]]),numeric(length(a$products[[1]][[field]]))))
      expected <- matrix(b[[field]],nrow(meta))
      stopifnot(identical(dim(actual),dim(expected)),all(is.finite(actual)),all(is.finite(expected)))
      gap <- abs(actual-expected)
      loc <- arrayInd(which.max(gap),dim(gap))
      i <- loc[1]
      j <- loc[2]
      sample <- a$products[[i]][[field]]
      index1 <- if (is.matrix(sample)) rownames(sample)[(j-1)%%nrow(sample)+1L] else as.character(j)
      index2 <- if (is.matrix(sample)) colnames(sample)[(j-1)%/%nrow(sample)+1L] else ""
      arrays[[paste(tag,field)]] <- data.frame(stage,chr,field,entries=length(actual),changed=sum(gap>0),
          failed=sum(gap>1e-8+5e-12*abs(expected)),max_abs=max(gap),fresh[i,keys],index1,index2,
          actual=actual[i,j],expected=expected[i,j],row.names=NULL)
    }
    cat(tag,nrow(meta),"models\n")
  }
}
ev <- dplyr::bind_rows(arrays)
write_precise(ev,"verification/external/68nm02_arrays.tsv")
print(aggregate(cbind(entries,changed,failed)~stage,ev,sum))
print(ev[which.max(ev$max_abs),])
save_comparison(dplyr::bind_rows(checks),"verification/external/68nm02_index.tsv")
stopifnot(sum(ev$failed)==0)

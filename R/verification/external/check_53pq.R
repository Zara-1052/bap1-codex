# Rscript verification/external/check_53pq.R
# Test the original matrix support and each product. Matrix tolerance
# 1e-7 absolute + 1e-9 relative for group and BLAS summation as in 53h.
# Allow 1e-8 absolute plus 5.1e-10 relative on solved or published data.
# No tolerance on counts, field identities, fit failures or decisions.
source("verification/core/compare.R")
source("shared/formats.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
tables <- "53_sequence/tables"
old <- "../investigations/sequence/results"
ev <- products <- flips <- list()
for (depth in c(3,8)) {
  key <- paste0("moments_",depth)
  x <- readRDS(file.path(tables,paste0(key,".rds")))
  y <- read_npz(file.path(old,paste0(key,".npz")))
  prior <- read_tsv(file.path(old,paste0(key,"_support.tsv")))
  support <- x$support
  support$split <- as.integer(support$split)
  ev[[key]] <- compare_tables(support,prior[names(support)],key)
  stopifnot(identical(y$fields,x$fields),length(x$values)==nrow(prior),dim(y$values)[1]==nrow(prior))
  delta <- abs(aperm(simplify2array(x$values),c(3,1,2))-y$values)
  products[[key]] <- data.frame(depth,support,entries=prod(dim(delta)[2:3]),max_error=apply(delta,1,max),
                               failed=rowSums(delta>1e-7+1e-9*abs(y$values)))
  for (group in c("fit","prediction","effects","differences")) {
    tag <- paste("cross",group,depth,sep="_")
    file <- paste0(tag,if (group %in% c("fit","prediction")) ".tsv" else ".tsv.gz")
    a <- read_tsv(file.path(tables,file))
    b <- read_tsv(file.path(old,file))
    keys <- c("depth","group","adjustment",intersect(c("reference","feature","outcome"),names(a)))
    if (group=="fit") {
      a$fold <- startsWith(a$error,"prediction")
      b$fold <- startsWith(b$error,"prediction")
      keys <- c(keys,"fold")
    }
    num <- setdiff(names(b),c(keys,"tiles_min","tiles_max","dyads_min","dyads_max","error"))
    stopifnot(!anyDuplicated(a[keys]),!anyDuplicated(b[keys]))
    ev[[tag]] <- compare_tables(a,b,tag,keys,num,1e-8,5.1e-10)
    if (group!="fit") {
      a[num] <- lapply(a[num],sign)
      b[num] <- lapply(b[num],sign)
      key1 <- paste0(tag,"_signs")
      ev[[key1]] <- compare_tables(a,b,key1,keys)
    }
  }
}
mat <- dplyr::bind_rows(products)
write_precise(mat,"verification/external/53pq_matrices.tsv")
print(aggregate(cbind(entries,failed)~depth,mat,sum))
save_comparison(do.call(rbind,ev),"verification/external/53pq.tsv")
stopifnot(sum(mat$failed)==0)

# Rscript verification/external/check_53r.R
# Verify each packed cross-product and index against the retained
# chromosome sums. Absolute 1e-7 plus 1e-9 relative for reductions.
source("verification/core/compare.R")
source("53_sequence/composition_fits.R")
old <- "../investigations/sequence/results"
data.table::setDTthreads(1L)
ev <- frames <- list()
for (dataset in c("lab","He")) {
  name <- paste0("decomposition_",dataset)
  file <- paste0(name,"_index.tsv.gz")
  a <- read_tsv(file.path("53_sequence/tables",file))
  b <- read_tsv(file.path(old,file))
  ev[[name]] <- compare_tables(a,b[names(a)],name)
  archive <- read_npz(file.path(old,paste0(name,".npz")))
  stopifnot(all(archive$columns==profile_details),all(archive$features==chemical_features),
            all(archive$scores==components),nrow(archive$v)==nrow(b))
  detail <- list()
  for (chr in autosomes) {
    result <- readRDS(file.path("53_sequence/decomposition",dataset,paste0(chr,".rds")))
    main <- !endsWith(result$meta$group,"_restored")
    x <- result$values[main, ,drop=FALSE]
    index <- which(b$chrom==chr)
    y <- archive$v[index, ,drop=FALSE]
    stopifnot(all(result$meta$index[main]==b$index[index]))
    error <- abs(x-y)
    # The event columns are counts of windows, not floating estimates.
    stopifnot(all(error[,3:7]==0))
    detail[[chr]] <- data.frame(a[index, ],entries=ncol(x),max_error=apply(error,1,max),
                      at=max.col(error,ties.method="first"),failed=rowSums(error>1e-7+1e-9*abs(y)))
  }
  frames[[dataset]] <- dplyr::bind_rows(detail)
}
evidence <- dplyr::bind_rows(frames)
write_precise(evidence,"verification/external/53r_matrices.tsv.gz")
print(aggregate(cbind(entries,failed)~series,evidence,sum))
print(head(evidence[order(-evidence$max_error), ]))
save_comparison(do.call(rbind,ev),"verification/external/53r.tsv")
stopifnot(sum(evidence$failed)==0)

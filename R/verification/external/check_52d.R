# Rscript verification/external/check_52d.R
# The first check is the complete independent sample including all
# accepted pair coordinates. Then compare all selected neighbors in
# 52b with the separately replayed historical selection (replay_52.py).
source("verification/core/compare.R")
source("shared/formats.R")
source("shared/precision.R")
folder <- "52_neighbors"
ref <- "verification/external/iterations/52_pairs"
manifest <- read_tsv(file.path(ref,"inputs.tsv"))
checked <- read_tsv(file.path(folder,"direct/neighbors.tsv"))
pairs <- read_tsv(file.path(folder,"direct/accepted.tsv"))
results <- list(review=compare_tables(checked,"../reviews/dyads/neighbors.tsv","sampled_estimates",
       numeric_fields=c("dS","dM","dH","max_error"),atol=1e-11,rtol=1e-11))
audit <- list()
for (chr in paste0("chr",1:19)) {
  original <- read_npz(file.path(ref,paste0(chr,".npz")))
  local <- readRDS(file.path(folder,"pairs",paste0(chr,"_pairs.rds")))
  labels <- manifest[manifest$chrom==chr,]
  for (key in names(local)) {
    x <- local[[key]]
    if (!length(x$center) && is.null(original[[key]])) next
    stopifnot(identical(paste(names(x$keep),collapse=","),labels$rules[labels$tag==key]))
    reference <- original[[key]]
    # Combine the 15 logical columns into a lossless binary code.
    address <- cbind(x$center,x$high,x$low)
    mask <- drop(do.call(cbind,x$keep) %*% 2^(seq_along(x$keep)-1L))
    stopifnot(nrow(reference)==length(x$center),ncol(reference)==4)
    audit[[paste(chr,key)]] <- data.frame(chr,key,positions=length(x$center),primary=sum(x$keep$near200),
      mismatch_order=sum(reference[,1:3,drop=FALSE]!=address),mismatch_mask=sum(reference[,4]!=mask))
  }
  for (i in which(checked$chrom==chr)) {
    row <- checked[i,]
    x <- local[[paste(row$panel,"flank",row$test)]]
    use <- x$center==row$center & x$keep$near200
    expected <- data.frame(high=x$high[use],low=x$low[use])
    observed <- pairs[pairs$draw==i,c("high","low")]
    results[[i+1L]] <- compare_tables(observed,expected,paste0("draw_",i),c("high","low"))
  }
}
checks <- do.call(rbind,audit)
write_precise(checks,"verification/external/52_pairs.tsv")
print(colSums(checks[3:6]))
stopifnot(sum(checks$mismatch_order)==0,sum(checks$mismatch_mask)==0,nrow(checks)==nrow(manifest))
save_comparison(do.call(rbind,results),"verification/external/52d.tsv")

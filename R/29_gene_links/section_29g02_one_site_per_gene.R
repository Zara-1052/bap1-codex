# 29_gene_links/section_29g02_one_site_per_gene.R
# Do high-change sites differ from low-change sites after restricting each gene to one summit?
# Unit    one gene selected using an adult or P12 control acetylation value
# Inputs  29g01 linked-sites RDS, six representative lists and the 29e overlap estimator
# Outputs 29_gene_links/tables/ upper and lower identities, fitted weights and unsupported models
# From research/R in mariner_env run
# Rscript 29_gene_links/section_29g02_one_site_per_gene.R

library(data.table)
setDTthreads(1L)
source("29_gene_links/gene_links.R")
out <- link_root
scopes <- c("training","holdout","all")
scores <- c("k36me2_d","k36me3_d","me3_d")
adjustments <- c("raw","basic","activity","gene","region")

# 29g02.1  Test the representative choice without looking at validation RNA ----
# Extreme quartiles are inclusive. Determine both cutoffs separately
# for each selection rule and each chromosome set.
training <- linked_sites("training")
one <- representative_sites(training,"active")
example <- outer_quarters(one,"k36me2_d")
print(example[c("n","lower","upper")])
print(example$d[1:4,.(landmark,name,wb_start,wb_test_d,k36me2_d,me3_d)])
print(colnames(gene_site_design(example$d,"gene")))

# 29g02.2  Keep sparse or unsupported fits visible ----
# Below 100 genes the source did not try a match. A small design
# remains a distinct comparison even when a richer model fails.
fit_extremes <- function(x,label,score) {
  stopifnot(!anyDuplicated(x$ensembl))
  arms <- outer_quarters(x,score)
  d <- arms$d
  selected <- arms$high
  trials <- weights <- list()
  for (mode in adjustments) {
    id <- data.table(definition=label,score,mode)
    matrix <- gene_site_design(d,mode)
    fit <- tryCatch(overlap_weights(selected,matrix),BalanceFailure=function(e)e)
    if (inherits(fit,"BalanceFailure")) {
      trials[[mode]] <- cbind(id,data.table(n=nrow(x),success=FALSE,reason=conditionMessage(fit)))
      next
    }
    h <- fit$high
    l <- fit$low
    trials[[mode]] <- cbind(id,data.table(n=nrow(x),n_high=sum(selected),n_low=sum(!selected),
                 ess_high=1/sum(h^2),ess_low=1/sum(l^2),max_high=max(h),max_low=max(l),
                 success=TRUE,reason=NA_character_))
    weights[[mode]] <- cbind(id,d[,.(landmark,ensembl)],data.table(w_high=h,w_low=l))
  }
  list(trials=rbindlist(trials,fill=TRUE),weights=rbindlist(weights),
       chosen=cbind(data.table(definition=label,score),d[,.(landmark,ensembl)],
                    data.table(value=d[[score]],upper=selected,lo=arms$lower,hi=arms$upper)))
}

# 29g02.3  Save failed assignments separately from usable weights ----
for (scope in scopes) {
  sites <- linked_sites(scope)
  prefix <- file.path(out,paste0("genelink_",scope,"_"))
  roster <- fread(paste0(prefix,"representatives.tsv.gz"))
  fits <- list()
  for (label in site_definitions) {
    values <- representative_sites(sites,label)
    stopifnot(identical(values$landmark,roster[definition==label,landmark]))
    if (nrow(values)<100L) {
      cat(scope,label,nrow(values),"genes, too few to compare\n")
      next
    }
    for (score in scores) fits[[length(fits)+1L]] <- fit_extremes(values,label,score)
  }
  trials <- rbindlist(lapply(fits,"[[","trials"),fill=TRUE)
  weights <- rbindlist(lapply(fits,"[[","weights"))
  chosen <- rbindlist(lapply(fits,"[[","chosen"))
  stopifnot(!anyDuplicated(weights,by=c("definition","score","mode","landmark")))
  cat(scope,nrow(trials),"attempted matches\n")
  print(trials[,.(passed=sum(success),failed=sum(!success)),by=definition])
  write_precise(trials,paste0(prefix,"support.tsv.gz"))
  write_precise(weights,paste0(prefix,"weights.tsv.gz"))
  write_precise(chosen,paste0(prefix,"selected.tsv.gz"))
  saveRDS(weights,paste0(prefix,"weights.rds"))
}
cat("Saved all one-site comparisons and their support in",out,"\n")

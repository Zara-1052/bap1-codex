# 29_raw/section_29r01_site_weights.R
# Which active summits will contribute to each raw-fragment contrast?
# Unit    a summit weighted within one of two comparison groups
# Inputs  29j01 event classes, 29j03 opposite corners, 29e1 and 29e3 candidate groups, 29k13 pooled weights
# Outputs 29_raw/tables/ raw_weights.rds, complete membership and overlap diagnostics
# From research/R in mariner_env run
# Rscript 29_raw/section_29r01_site_weights.R

library(data.table)
setDTthreads(1L)
source("29_raw/summit_fragments.R")
out <- raw_root
dir.create(out,recursive=TRUE,showWarnings=FALSE)
d <- joint_sites()
weight_files <- list(joint=file.path(joint_root,"joint_weights_all.tsv.gz"),
     me3=file.path(match_root,"branch_all_weights.tsv.gz"),
     K36=file.path(match_root,"forecast_all_main_weights.tsv.gz"),
     split="29_k36/tables/splits/k36_all_weights.tsv.gz")

# 29r01.1  Match each weight to its summit, including zero weights ----
# The first three comparisons select opposite corners or quarters.
# Two independent-replicate comparisons average across the accepted
# splits, so a single site can contribute to both pooled arms.
read_weights <- function(key) as.data.table(tsv_decimal(weight_files[[key]]))
joint <- read_weights("joint")[test=="combined"]
me3 <- read_weights("me3")[grouping=="me3_d"]
k36 <- read_weights("K36")[score=="k36me2_d"]
splits <- read_weights("split")
panels <- list(joint=joint,me3=me3,K36=k36,K36split=splits[mark=="k36me2"],K36tri=splits[mark=="k36me3"])
align_weights <- function(w) {
  rows <- match(w$landmark,d$landmark)
  stopifnot(!anyDuplicated(w$landmark),!anyNA(rows))
  high <- low <- numeric(nrow(d))
  high[rows] <- w$w_high
  low[rows] <- w$w_low
  stopifnot(abs(sum(high)-1)<1e-10,abs(sum(low)-1)<1e-10)
  cbind(high,low)
}
print(head(joint[mode=="loc"]))
weights <- list()
for (group in names(panels)) {
  adjustments <- if (group %in% c("K36split","K36tri")) c("loc","expression","region") else c("raw","loc")
  for (adjustment in adjustments) {
    values <- panels[[group]][mode==adjustment]
    weights[[paste(group,adjustment,sep="_")]] <- align_weights(values)
  }
}

# 29r01.2  Distinguish observed acquisition from high relative response ----
# These four exploratory comparisons include all remaining sites in
# the other arm. The fifth percentile from the top is a cutoff on
# log2(1 + signal) changes. The external threshold is in 29j01 units.
cases <- list(acquired=d$epi_me3_mut,largest=d$me3_d>=quantile(d$me3_d,.95),
              refcross=d$cross,joint_vs_rest=d$early==3L & d$k36==1L)
stopifnot(identical(cases$acquired,d$relative_new))
for (name in names(cases)) {
  active <- cases[[name]]
  weights[[name]] <- cbind(high=normalise_weights(active),low=normalise_weights(!active))
}
print(table(acquired=cases$acquired,largest=cases$largest))

# 29r01.3  Compare the 54 acquisitions with similar remaining sites ----
# Use the control RING1B track only in the expanded adjustment.
# The alternative with an independent control is evaluated in 29r06.
designs <- list(simple=ring_simple,expanded=c(ring_simple,"pc_c","k36me2_c","k27me1_c","z_c","ring_c","ub_d","gc"))
balance <- list()
for (model in names(designs)) {
  cols <- designs[[model]]
  fit <- tryCatch(overlap_weights(cases$acquired,d[,..cols]),BalanceFailure=function(e)e)
  if (inherits(fit,"BalanceFailure")) {
    cat("Unsupported",model,conditionMessage(fit),"\n")
    next
  }
  weights[[paste0("acquired_",model)]] <- cbind(high=fit$high,low=fit$low)
  balance[[model]] <- fit$balance
}
for (name in names(weights)) rownames(weights[[name]]) <- d$landmark
support <- rbindlist(lapply(weights,function(w) data.table(high=sum(w[,1]>0),low=sum(w[,2]>0),
    both=sum(w[,1]*w[,2]>0),ess_high=1/sum(w[,1]^2),ess_low=1/sum(w[,2]^2))),idcol="group")
print(support)
write_precise(support,file.path(out,"raw_support.tsv"))
write_precise(rbindlist(balance,idcol="model"),file.path(out,"raw_balance.tsv"))
saveRDS(weights,file.path(out,"raw_weights.rds"))
cat("Saved",length(weights),"raw comparisons in",out,"\n")

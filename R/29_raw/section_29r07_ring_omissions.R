# 29_raw/section_29r07_ring_omissions.R
# Does the average RING1B gain depend on individual peaks, chromosomes or the mean itself?
# Unit    one log2 acquisition-to-rest ratio per library in a fixed weighting and omission rule
# Inputs  29r04 CPM panels, 29r05 individual influence and 29r06 original matching weights
# Outputs 29_raw/tables/ omission memberships, robust estimates, primary and earlier library contrasts
# From research/R in mariner_env run
# Rscript 29_raw/section_29r07_ring_omissions.R

library(data.table)
setDTthreads(1L)
source("29_raw/summit_fragments.R")
out <- raw_root
data <- readRDS(file.path(out,"ring_signals.rds"))
d <- data$sites
contributions <- readRDS(file.path(out,"ring_contributions.rds"))
weights <- readRDS(file.path(out,"ring_weights.rds"))
caps <- c(cap95=.95,cap99=.99,cap995=.995)
stopifnot(identical(contributions$landmark,d$landmark[d$relative_new]))

# 29r07.1  Identify influential sites before changing weights ----
# Influence here is the signed reduction after omitting a summit.
# Ordering on signal strength asks a different question. Preserve
# the original order for ties and use the same excluded sites for
# every fragment mode and weighting scheme below.
include <- list(all=rep(TRUE,nrow(d)))
for (chr in autos) include[[paste0("without_",chr)]] <- d$chrom!=chr
for (number in c(1L,2L,5L,10L)) {
  for (field in c("influence","weighted_signal")) {
    top <- order(-contributions[[field]],method="radix")[seq_len(number)]
    include[[paste0(field,"_minus_",number)]] <- !d$landmark %in% contributions$landmark[top]
  }
}
ordered <- copy(d)[order(-ac_c,center)]
ordered[,tile:=center%/%25000L]
representatives <- unique(ordered,by=c("chrom","tile"))
include$one_per_bin <- d$landmark %in% representatives$landmark
print(d[!include$influence_minus_2,.(landmark,chrom,center,nearest_name,map30_LFC)])
print(vapply(include,function(keep)sum(d$relative_new & keep),0))
fwrite(cbind(data.table(landmark=d$landmark),as.data.table(include)),file.path(out,"ring_omissions.tsv.gz"),sep="\t")

# 29r07.2  Compare a ratio of means, a mean of logarithms and a median ----
# In a capped mean, determine the cap per library using both arms
# after the omission. For a weighted log mean, the pseudocount is
# added at each site. Use medians only under equal site weights.
ring_ratio <- function(m,a,b,valid,metric) {
  if (metric=="logmean") return(as.vector(crossprod(a-b,log2(m+.25))))
  if (metric=="median") return(log2(apply(m[a>0,],2L,median)/apply(m[b>0,],2L,median)))
  if (metric %in% names(caps)) {
    limit <- apply(m[valid,],2L,quantile,probs=caps[metric],names=FALSE)
    m <- pmin(m,matrix(limit,nrow(m),ncol(m),byrow=TRUE))
  }
  log2(as.vector(crossprod(a,m)/crossprod(b,m)))
}

# 29r07.3  Restore arm mass without relearning the logistic fit ----
# The three left-out models contribute only the single pair excluded
# from estimating that control. The full comparison uses three
# primary pairs, plus the earlier pair as an independent readout.
estimates <- library_rows <- list()
for (method in names(data$values)) {
  m <- data$values[[method]]
  for (model in names(weights)) {
    w <- weights[[model]]
    stopifnot(identical(w$landmark,rownames(m)))
    scopes <- "all"
    if (method %in% c("map30","unique") && model %in% c("unweighted","other_control"))
      scopes <- names(include)
    metrics <- c("mean","logmean")
    if (method=="map30" && model=="unweighted") metrics <- c(metrics,"median",names(caps))
    for (scope in scopes) {
      valid <- include[[scope]]
      high <- normalise_weights(w$w_new*valid)
      low <- normalise_weights(w$w_rest*valid)
      for (metric in metrics) {
        ratio <- ring_ratio(m,high,low,valid,metric)
        if (any(!is.finite(ratio))) stop(method," ",model," ",scope," ",metric)
        info <- data.table(mode=method,adjustment=model,scope,measure=metric,
          n_new=sum(high>0),n_rest=sum(low>0),ess_new=1/sum(high^2),ess_rest=1/sum(low^2))
        if (startsWith(model,"left_out_")) {
          k <- 1L+as.integer(sub("^left_out_","",model))
          effect <- data.table(estimate=ratio[4L+k]-ratio[k],low=NA_real_,high=NA_real_,
                    welch_low=NA_real_,welch_high=NA_real_,cross_min=NA_real_,earlier=NA_real_)
        } else {
          primary <- ratio[c(1:3,5:7)]
          welch <- paired_or_welch(primary,paired=FALSE)
          effect <- cbind(paired_or_welch(primary),data.table(welch_low=welch$low,welch_high=welch$high,
                            cross_min=min(primary[4:6])-max(primary[1:3]),earlier=ratio[8]-ratio[4]))
          if (scope=="all") {
            samples <- data.table(rep=rep(1:4,2L),condition=rep(c("ctrl","mut"),each=4L),log2_ratio=ratio)
            library_rows[[length(library_rows)+1L]] <- cbind(info,samples)
          }
        }
        estimates[[length(estimates)+1L]] <- cbind(info,effect)
      }
    }
  }
}
results <- rbindlist(estimates)
print(results[mode=="map30" & measure=="mean" &
    scope %in% c("all","without_chr9","influence_minus_2","one_per_bin"),
    .(adjustment,scope,n_new,estimate,low,high,earlier)])

# 29r07.4  Close the loop with the original count-based comparison ----
# Three adjustments in 29r02 have the same predictors. A column
# permutation cannot change the estimand or the selected population.
first <- fread(file.path(out,"fragment_effects_ring.tsv.gz"))[mode=="map30" & region=="local" & cohort=="primary"]
same <- c(unweighted="acquired",simple="acquired_simple",plot_control="acquired_expanded")
for (k in names(same)) {
  actual <- results[mode=="map30" & measure=="mean" & scope=="all" & adjustment==k,estimate]
  expected <- first[group==same[k],estimate]
  stopifnot(length(actual)==1L,length(expected)==1L,abs(actual-expected)<1e-7)
}
write_precise(results,file.path(out,"ring_robustness.tsv.gz"))
write_precise(rbindlist(library_rows),file.path(out,"ring_effect_libraries.tsv.gz"))
cat("Saved",nrow(results),"omission and aggregation estimates in",out,"\n")

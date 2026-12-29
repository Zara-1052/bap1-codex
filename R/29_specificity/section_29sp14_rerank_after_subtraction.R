# 29_specificity/section_29sp14_rerank_after_subtraction.R
# Does a putative H3K27me3 component account for the apparent K36 ranking or its held associations?
# Unit    one summit in the outer quarters after a specified subtraction, then a held assay or RNA contrast
# Inputs  29sp05 upper and gradient coefficients, 29j01 loci and 29l0 RNA panels
# Outputs 29_specificity/tables/ specificity_rank, specificity_components and rank_assignments.rds
# From research/R in mariner_env run
# Rscript 29_specificity/section_29sp14_rerank_after_subtraction.R

library(data.table)
setDTthreads(1L)
source("29_specificity/quiet_profiles.R")
source("29_joint/relative_acquisition.R")
source("29_polycomb/site_matching.R")
out <- specific_root
d <- joint_sites()
active <- readRDS(file.path(out,"active_arms.rds"))[match(d$landmark,landmark)]
calibration <- fread(file.path(out,"specificity_empirical.tsv"))
rna <- readRDS("29_polycomb/tables/connected/rna_by_site.rds")
held <- c(3L,5L,6L,7L)
rna_delta <- rna$broad[,7L+held]-rna$broad[,held]
marks <- c("k36me3","k36me2")
stopifnot(identical(d$landmark,active$landmark),identical(d$landmark,rna$landmark),
          identical(d$chrom,active$chrom),all(d$center==active$center))

# 29sp14.1  Inspect the two different additive scenarios ----
# Half 0 estimates H3K27me3 from libraries one and two, then
# evaluates three and four. Half 1 reverses those roles. Keep
# the unmodified selection and the signed residuals separately.
h27 <- lab_pair(active,"me3")
classes <- list(both=active$tag=="both",new_only=active$tag=="new_only",
  ring_only=active$tag=="ring_only",other=active$tag=="other",all=rep(TRUE,nrow(d)))
coefficient <- function(marker,code,field) {
  part <- calibration[mark==marker & half==code]
  ids <- c(profile_ids(marker,"ctrl"),profile_ids(marker,"mut"))
  index <- match(ids,part$track)
  stopifnot(!anyNA(index),!anyDuplicated(index))
  matrix(part[[field]][index],nrow=2L,byrow=TRUE)
}
predicted_part <- function(alpha,ref) {
  x <- array(0,c(nrow(ref),2L,ncol(alpha)))
  for (i in seq_len(ncol(alpha))) for (g in 1:2)
    x[,g,i] <- ref[,g]*alpha[g,i]
  x
}
response <- function(x)rowMeans(x[,2L,]-x[,1L,])
print(coefficient("k36me3",0L,"upper"))

# 29sp14.2  Compare the revised high and low quarters ----
# Rank by the difference of signed log2(1 + absolute residual).
# Match on the same location model as the original question.
# Neither held H3K27me3 nor held RNA enters the ranking.
evaluate <- function(scores,raw,marker,signal,held_delta) {
  bounds <- quantile(scores,c(.25,.75),names=FALSE)
  i <- which(scores<=bounds[1L] | scores>=bounds[2L])
  high <- scores[i]>=bounds[2L]
  design <- candidate_covariates(d[i],"loc",paste0(marker,"_d"))
  fit <- overlap_weights(high,design)
  w <- fit$high
  l <- fit$low
  ratios <- lapply(1:2,function(group) {
    z <- signal[i,group,]
    log2(colSums(z*w)/colSums(z*l))
  })
  delta <- ratios[[2L]]-ratios[[1L]]
  held_rna <- colSums(rna_delta[i,]*(w-l))
  details <- data.table(n=nrow(d),high_n=sum(high),low_n=sum(!high),high_ess=1/sum(w^2),low_ess=1/sum(l^2),
     max_smd=max(abs(fit$balance$weighted_smd)),held_27=mean(delta),min_27=min(delta),max_27=max(delta),
     held_27_log1p=sum((w-l)*held_delta[i]),held_rna=mean(held_rna),min_rna=min(held_rna),max_rna=max(held_rna),
     change_score=sum((w-l)*scores[i]),raw_k36=sum((w-l)*raw[i]),
     rho_held27=cor(scores,held_delta,method="spearman"),rho_unmodified=cor(scores,raw,method="spearman"))
  selection <- data.table(landmark=d$landmark[i],selected=high,higher=w,lower=l,score=scores[i])
  list(table=details,sites=selection,fields=colnames(design))
}

# 29sp14.3  Refit across the entire grid ----
# Use the five historical primary pairs for H3K36me2 here.
# The six-pair assignment in 29re addresses a different check.
estimates <- projected <- fits <- list()
for (marker in marks) {
  y <- lab_pair(active,marker)
  raw <- response(historical_log(1+y))
  stopifnot(max(abs(raw-d[[paste0(marker,"_d")]]))<1e-6)
  for (code in 0:1) {
    index <- half_indices(2L*code)
    proxy <- (h27[,,index$select[1L]]+h27[,,index$select[2L]])/2
    held_signal <- h27[,,index$test,drop=FALSE]
    held_delta <- response(historical_log(1+held_signal))
    upper <- coefficient(marker,code,"upper")
    gradient <- coefficient(marker,code,"slope")
    scenarios <- list(upper=upper,observed_gradient=gradient)
    for (scenario in names(scenarios)) {
      component <- predicted_part(scenarios[[scenario]],proxy)
      for (group in names(classes)) {
        use <- classes[[group]]
        observed <- apply(y[use,,,drop=FALSE],c(2,3),mean)
        expected <- apply(component[use,,,drop=FALSE],c(2,3),mean)
        change <- observed[2,]-observed[1,]
        prediction <- expected[2,]-expected[1,]
        remaining <- change-prediction
        projected[[length(projected)+1L]] <- data.table(mark=marker,half=code,method=scenario,
            scope=group,n=sum(use),ctrl=mean(observed[1,]),mut=mean(observed[2,]),
            change=mean(change),component_change=mean(prediction),remaining=mean(remaining),
            min_remaining=min(remaining),max_remaining=max(remaining))
      }
    }
    candidates <- setNames(lapply(0:10,function(k)upper*(k/10)),paste0((0:10)*10,"pct"))
    candidates$observed_gradient <- gradient
    for (label in names(candidates)) {
      residual <- y-predicted_part(candidates[[label]],proxy)
      signed <- sign(residual)*historical_log(1+abs(residual))
      rank <- response(signed)
      fit <- evaluate(rank,raw,marker,held_signal,held_delta)
      stamp <- data.table(mark=marker,mode=label,half=code)
      id <- paste(marker,label,code)
      fits[[id]] <- list(stamp=stamp,sites=fit$sites,fields=fit$fields)
      estimates[[id]] <- cbind(stamp,fit$table,negative=mean(residual<0),
            negative_ctrl=mean(residual[,1L,]<0),negative_mut=mean(residual[,2L,]<0),
            n_negative_group=sum(rowSums(apply(residual,c(1L,2L),mean)<0)>0))
    }
  }
}
result <- rbindlist(estimates)
print(result[mode %in% c("0pct","30pct","100pct"),.(mark,mode,half,held_27,held_rna,rho_unmodified,negative)])
write_precise(result,file.path(out,"specificity_rank.tsv"))
write_precise(rbindlist(projected),file.path(out,"specificity_components.tsv"))
saveRDS(fits,file.path(out,"rank_assignments.rds"))
cat("Saved",nrow(result),"rank comparisons in",out,"\n")

# 29_polycomb/section_29e3_candidate_matching.R
# Do high early H3K27me3, low H3K36me2 or other features distinguish subsequent me3 responses?
# Unit    a summit in the upper or lower quarter of a candidate control or response measure
# Inputs  29d1 candidates, 29e1 common support definitions, twenty-four candidate scores
# Outputs 29_polycomb/tables/matching/ selected IDs, forecast support, weights, balance and failed fits
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29e3_candidate_matching.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/site_matching.R")
out <- match_root
forward_bounds <- Sys.getenv("BAP1_QUARTILE_SCALE","source")=="source"
if (!forward_bounds) {
  out <- file.path(out,"double_bounds")
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
}
subgroup <- match.arg(Sys.getenv("BAP1_POLYCOMB_SUBGROUP","main"),c("main","distal","promoter","aclost","external"))
scores <- candidate_scores
if (subgroup!="main") {
  out <- file.path(out,"additional",subgroup)
  dir.create(out,showWarnings=FALSE,recursive=TRUE)
  scores <- c("e_me3_d","k36me2_d","k36me3_d","ring_d","z_c","k27me1_c")
}
scopes <- c("training","holdout","all")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 29e3.1  Select on the candidate before inspecting adult H3K27me3 ----
# This reverses the earlier ordering. Controls for the candidate
# itself are excluded from the design. The early, joint and regional
# models were tried for a smaller set after the exploratory screen.
training <- matching_population("training",subgroup)
example <- outer_quarters(training,"e_me3_d",forward_bounds)
print(example[c("n","lower","upper")])
print(candidate_modes("e_me3_d"))
print(head(example$d[,.(landmark,chrom,e_me3_d,me3_d)]))
design <- candidate_covariates(example$d,"loc","e_me3_d")
print(colnames(design))

# 29e3.2  Do not substitute an easier comparison for a failed match ----
# The score thresholds and weights are learned separately on each
# chromosome set. A direction here always means high minus low score.
fit_score <- function(d,score) {
  arms <- outer_quarters(d,score,forward_bounds)
  x <- arms$d
  selected <- arms$high
  result <- list()
  for (mode in candidate_modes(score)) {
    design <- candidate_covariates(x,mode,score)
    fit <- tryCatch(overlap_weights(selected,design),BalanceFailure=function(e)e)
    if (inherits(fit,"BalanceFailure")) {
      reason <- conditionMessage(fit)
      cat(score,mode,"not estimable",reason,"\n")
      result[[mode]] <- list(unsupported=data.table(score,mode,reason))
      next
    }
    h <- fit$high
    l <- fit$low
    support <- data.table(score,mode,n=nrow(d),score_n=arms$n,n_upper=sum(selected),n_lower=sum(!selected),
             lower_cut=arms$lower,upper_cut=arms$upper,eff_upper=1/sum(h^2),eff_lower=1/sum(l^2),
             max_upper=max(h),max_lower=max(l),score_upper=sum(h*x[[score]]),score_lower=sum(l*x[[score]]))
    weights <- data.table(landmark=x$landmark,source=x[[score]],upper=selected,w_high=h,w_low=l,score,mode)
    balance <- if (nrow(fit$balance)) cbind(as.data.table(fit$balance),data.table(score,mode)) else NULL
    result[[mode]] <- list(support=support,weights=weights,balance=balance)
  }
  cat(score,nrow(x),"selected\n")
  result
}

# 29e3.3  Retain the same site order for the sample-level tests ----
for (scope in scopes) {
  d <- matching_population(scope,subgroup)
  by_score <- parallel::mclapply(scores,function(score) fit_score(d,score),
                                    mc.cores=workers,mc.preschedule=FALSE)
  bad <- which(!vapply(by_score,is.list,TRUE))
  if (length(bad)) stop(scores[bad[1]]," ",by_score[[bad[1]]])
  estimates <- do.call(c,unname(by_score))
  prefix <- file.path(out,paste0("forecast_",scope,"_",subgroup,"_"))
  rejected <- rbindlist(lapply(estimates,"[[","unsupported"))
  if (!ncol(rejected)) rejected <- data.table(score=character(),mode=character(),reason=character())
  good <- Filter(function(x) !is.null(x$weights),estimates)
  samples <- lapply(good,"[[","weights")
  support <- rbindlist(lapply(good,"[[","support"))
  print(support[mode=="loc",.(score,n_upper,n_lower,eff_upper,eff_lower)])
  print(rejected)
  write_precise(support,paste0(prefix,"support.tsv"))
  write_precise(rejected,paste0(prefix,"unsupported.tsv"))
  write_precise(rbindlist(lapply(good,"[[","balance")),paste0(prefix,"balance.tsv.gz"))
  write_precise(rbindlist(samples),paste0(prefix,"weights.tsv.gz"))
  saveRDS(unname(samples),paste0(prefix,"weights.rds"))
}
cat("Saved selection, departures from balance and failed comparisons in",out,"\n")

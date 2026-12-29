# 62_mixture_critique/section_62h_joint_limits.R
# Can one missing fraction explain the strongest tenth and its complement simultaneously?
# Unit    A/B response arms split into disjoint subsets under one common mixture per genotype.
# Inputs  62d chromosome totals and resamples, 62f missing-profile fits, 62g2 support envelopes.
# Outputs 62_mixture_critique/tables/{joint_profiles,joint_missing,independent_recovery,missing_dyads}.tsv.
# From research/R in mariner_env run   Rscript 62_mixture_critique/section_62h_joint_limits.R

source("62_mixture_critique/dna_inputs.R")
source("62_mixture_critique/chromosome_resampling.R")
source("62_mixture_critique/unknown_profiles.R")
source("62_mixture_critique/joint_limits.R")
sums <- subset(model_table("chromosome_sums_model.tsv.gz"),spec=="shared7" & unit=="mean" & assay=="evoC")
draws <- readRDS(file.path(out,"draws.rds"))
baseline <- read.delim(file.path(out,"missing_profiles.tsv.gz"))
coverage <- subset(model_table("coverage_profiles_model.tsv.gz"),case=="all")
settings <- expand.grid(offset_cap=c(100,0),side=c("either","mut","ctrl"),
  tolerance=c(0,1,3,5),tv_cap=c(1,.3,.2),stringsAsFactors=FALSE)

# 1. Obtain the other nine tenths by subtraction of per-chromosome totals.
# Recombine each draw before dividing by the retained number of windows.
rows <- profiles <- held <- list()
for (code in screens) {
  arm_levels <- list()
  held[[code]] <- list()
  for (arm in c("A","B")) {
    selected <- sums[sums$screen==code & sums$panel==arm,]
    by_chr <- function(pct) {
      x <- selected[selected$pct==pct,]
      stopifnot(all(sort(x$chrom)==1:19))
      as.matrix(x[match(1:19,x$chrom),c("windows","ctrl","mut",seven)])
    }
    all <- by_chr(100)
    top <- by_chr(10)
    stopifnot(all(all>=top))
    groups <- list(full=all,tenth=top,rest=all-top)
    levels <- list()
    for (region in names(groups)) {
      summary <- draws%*%groups[[region]]
      stopifnot(all(summary[,1]>0))
      means <- summary[,-1L]/summary[,1]
      levels[[region]] <- means[1,]
      profiles[[length(profiles)+1L]] <- data.frame(screen=code,panel=arm,region=region,
                                                  windows=summary[1,1],t(means[1,]),row.names=NULL)
      if (region=="tenth") held[[code]][[arm]] <- means
    }
    arm_levels[[arm]] <- do.call(rbind,levels)
  }

  # 2. With two unsplit panels, the new LP must agree with 62f. The
  # disjoint fit additionally enforces a shared fraction in the remaining sites.
  settings_by_arm <- list(full="full",tenth="tenth",disjoint=c("tenth","rest"))
  for (region in names(settings_by_arm)) {
    subset <- settings_by_arm[[region]]
    block <- rbind(arm_levels$A[subset,,drop=FALSE],arm_levels$B[subset,,drop=FALSE])
    m <- t(block[,seven])
    delta <- block[,"mut"]-block[,"ctrl"]
    for (k in seq_len(nrow(settings))) {
      plan <- settings[k,]
      fit <- joint_missing(m,delta,plan$tv_cap,plan$tolerance,plan$side,plan$offset_cap)
      rows[[length(rows)+1L]] <- data.frame(screen=code,region=region,plan,fit,row.names=NULL)
      if (region=="full" && plan$tolerance<=1 && plan$tv_cap %in% c(1,.3)) {
        old <- baseline[baseline$spec=="shared7" & baseline$screen==code & baseline$granule_floor==0 &
            baseline$tv_limit==plan$tv_cap & baseline$offset_cap==plan$offset_cap &
            baseline$tolerance==plan$tolerance & baseline$side==plan$side,]
        stopifnot(nrow(old)==1L,old$success==fit$compatible)
        if (fit$compatible) stopifnot(abs(old$maximum_missing-fit$least_missing)<1e-8)
      }
    }
  }
  cat("Screen",code,"checked against the two-panel LP\n")
}
joint <- as.data.frame(data.table::rbindlist(rows,fill=TRUE,use.names=TRUE))
print(subset(joint,tv_cap==1 & tolerance==0 & side=="either" & offset_cap==100,
             select=c(screen,region,least_missing,tv)))
write_precise(do.call(rbind,profiles),file.path(out,"joint_profiles.tsv"))
write_precise(joint,file.path(out,"joint_missing.tsv"))

# 3. Is the strongest tenth still inconsistent if each arm can have a
# different recovery? Compare one shared estimate to a separate one per screen.
average <- function(arm) Reduce("+",lapply(held,"[[",arm))/length(held)
choices <- list(shared_profiles=list(list(A=average("A"),B=average("B"))),independent_by_split=held)
intervals <- list()
for (fold in names(choices)) for (rule in c("common","free_by_panel")) {
  effects <- lapply(choices[[fold]],function(pair) {
    a <- pair$A
    b <- pair$B
    d <- b[,"mut"]-b[,"ctrl"]-a[,"mut"]+a[,"ctrl"]
    range <- if (rule=="common") row_span(a[,seven]-b[,seven]) else row_span(a[,seven])+row_span(b[,seven])
    cbind(span=range,contrast=d,gap=d-range)
  })
  combined <- Reduce("+",effects)/length(effects)
  ci <- t(apply(combined,2,interval))
  intervals[[length(intervals)+1L]] <- data.frame(folds=fold,recovery=rule,term=colnames(combined),
    value=combined[1,],lower=ci[,1],upper=ci[,2],row.names=NULL)
}
write_precise(do.call(rbind,intervals),file.path(out,"independent_recovery.tsv"))

# 4. If the missed sites differ from observed ones, how many percentage
# points of systematic difference would suffice? Inf means that even
# values anywhere in [0,100] cannot reach the measured contrast.
results <- list()
for (n in c(7,12)) for (rule in c("all","allow_one","complete")) for (code in screens) {
  d <- coverage[coverage$classes==n & coverage$rule==rule & coverage$screen==code,]
  a <- d[d$arm=="A",]
  b <- d[d$arm=="B",]
  stopifnot(identical(a$cell,b$cell))
  lower <- cbind(a$lower,b$lower)
  missing <- cbind(a$weight_missing,b$weight_missing)
  rownames(lower) <- rownames(missing) <- a$cell
  target <- (mean(b$mut)-mean(b$ctrl))-(mean(a$mut)-mean(a$ctrl))
  for (model in c("any","lose_granule")) {
    limit <- support_envelope(lower,missing,model)
    required <- if (target>limit(100)) Inf else if (target<=limit(0)) 0 else
      uniroot(function(eps) limit(eps)-target,c(0,100),tol=1e-12)$root
    results[[length(results)+1L]] <- data.frame(classes=n,rule=rule,screen=code,model=model,target=target,
      span_at_0=limit(0),span_at_5=limit(5),span_at_10=limit(10),span_at_20=limit(20),
      span_at_100=limit(100),required_deviation=required,target_over_max=target/limit(100))
  }
}
write_precise(do.call(rbind,results),file.path(out,"missing_dyads.tsv"))
cat("Saved disjoint and missing-coverage results to",out,"\n")

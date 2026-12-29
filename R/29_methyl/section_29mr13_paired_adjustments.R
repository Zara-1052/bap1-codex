# 29_methyl/section_29mr13_paired_adjustments.R
# Which estimates change after matching H3K36me3, and by how much within the same assays?
# Unit    one paired difference between original and adjusted effects in each library and chromosome draw
# Inputs  29l2 and 29mr12 weights, 29mr04 effects and 29l5 profiles
# Outputs 29_methyl/tables/ methyl_tri effects, samples, paired comparisons and zero-variance audit
# From research/R in mariner_env run
# Rscript 29_methyl/section_29mr13_paired_adjustments.R

library(data.table)
setDTthreads(1L)
source("29_methyl/k36_adjustment.R")
source("29_methyl/outcomes.R")
out <- methyl_root
populations <- c("main","genes")

# 29mr13.1  Define comparisons before combining the measurements ----
# In each adjusted model compare against the primary estimates.
# Also compare the extra effect of balancing H3K36me3 change
# relative to matching its control level alone.
references <- list(control="original",control_all="original",
   both=c("original","control"),both_all=c("original","control_all"),
   public_subset="original",public_tri="public_subset",
   subtract_A="intact_A",subtract_B="intact_B")
identity_tests <- list()
for (population in populations) {
  d <- four_panel(population)$d
  profiles <- available_profiles(d,population)
  draws <- chromosome_draws(d$chrom)
  initial <- paste0("methyl_disjoint_",population,"_")
  baseline <- fread(file.path(group_root,paste0(initial,"weights.tsv.gz")),dec=".")[split== -1L]
  previous <- fread(file.path(out,paste0(initial,"effects.tsv")),dec=".")
  stopifnot(all(baseline$used==288L))
  for (suite in names(k36_tests)) {
    tab <- tri_weights(population,suite)
    weights <- lapply(split(tab,by="kind"),arm_weights,landmarks=d$landmark)
    weights$original <- arm_weights(baseline,d$landmark)
    estimates <- libraries <- shifts <- list()

    # 29mr13.2  Compare original and adjusted in the very same library ----
    # If A contributed to estimating the hypothetical component,
    # measure adult H3K27me3 only in B. Use that restriction for
    # its intact comparison as well. Other outcomes use all held samples.
    for (method in setdiff(names(weights),"original")) {
      selected <- profiles
      if (suite=="component") {
        half <- substring(method,nchar(method))
        selected <- hold_opposite(profiles,half)
      }
      w <- weights[[method]]
      result <- four_outcomes(d,w,selected,draws,data.table(kind=method))
      estimates[[method]] <- result$effects
      libraries[[method]] <- result$samples
      for (comparison in references[[method]]) {
        if (!comparison %in% names(weights)) next
        v <- weights[[comparison]]

        # 29mr13.3  A no-change design has no variance to estimate ----
        # The initial code sent two identical sets of weights
        # through a residual variance fit. Keep its zero-variance
        # diagnostic and omit its undefined interval.
        if (method=="public_subset" && max(abs(w-v))<1e-12) {
          y <- selected$map30_early_ratio
          observed <- log2(crossprod(w,y$values))-log2(crossprod(v,y$values))
          a <- four_comparisons["K_average",]
          delta <- as.vector(crossprod(a,observed))
          fit <- lm.fit(library_design(y$meta),delta)
          stopifnot(all(w==v),sum(fit$residuals^2)==0)
          identity_tests[[population]] <- data.table(population,n=nrow(w),max_abs=max(abs(w-v)),
               estimate=mean(delta[5:8]-delta[1:4]),residual_sum=sum(fit$residuals^2))
          next
        }
        stamp <- data.table(kind=method,reference=comparison)
        paired <- four_outcomes(d,w,selected,draws,stamp,reference=v)
        shifts[[length(shifts)+1L]] <- paired$effects
      }
    }

    # 29mr13.4  Recover each paired estimate by subtraction after fitting ----
    # Confidence limits must come from paired differences.
    # Subtraction of two separately reported limits would
    # discard their covariance.
    effects <- rbindlist(estimates)
    shifts <- rbindlist(shifts)
    check <- rbind(effects,copy(previous)[,kind:="original"],fill=TRUE)[mode!="unique"]
    keys <- c("kind","outcome","scale","contrast")
    stopifnot(!anyDuplicated(check,by=keys))
    first <- check[shifts,on=keys,estimate]
    second <- check[shifts,on=c(kind="reference","outcome","scale","contrast"),estimate]
    stopifnot(max(abs(first-second-shifts$estimate))<1e-8)
    print(shifts[outcome %in% c("adult","gene_RNA") & scale=="meanlog" &
      contrast %in% primary_comparisons[3:4],.(kind,reference,outcome,contrast,estimate,low,high)])
    prefix <- file.path(out,paste0("methyl_tri_",population,"_",suite,"_"))
    write_precise(effects,paste0(prefix,"effects.tsv"))
    write_precise(rbindlist(libraries),paste0(prefix,"samples.tsv.gz"))
    write_precise(shifts,paste0(prefix,"comparisons.tsv"))
    cat(population,suite,nrow(effects),"effects and",nrow(shifts),"paired contrasts\n")
  }
}
print(rbindlist(identity_tests))
write_precise(rbindlist(identity_tests),file.path(out,"unchanged_public_coverage.tsv"))
cat("Saved K36me3 sensitivity estimates in",out,"\n")

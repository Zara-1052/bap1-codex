# 29_visibility/section_29v17_rank_flanks.R
# Does nominating flanks by ranks recover the log-scaled choice within a locus?
# Unit    one summit with two flanks in each distance band, taking 36 disjoint allocations of six pairs
# Inputs  29s01 raw tile means and paired covariates, 29s02 reference weights
# Outputs 29_visibility/tables/ k36_metrics_flanks support, split selections and pooled weights
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v17_rank_flanks.R

library(data.table)
setDTthreads(1L)
source("29_visibility/k36_scales.R")
d <- side_sites()
k <- side_k36()
original <- fread(file.path(side_root,"side_weights.tsv.gz"))[
            driver=="k36me2" & model=="local" & frac==.25]
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 29v17.1  Define the positive-only population before ranking ----
# In the inner and near bands at least one library has a zero
# on one flank. Testing a pure logarithm removes such summits
# from both flanks. Repeat the usual fit on that same subset.
available <- lapply(k,function(x)rowSums(matrix(x,nrow=nrow(d))<=0)==0L)
support <- data.table(landmark=d$landmark,chrom=d$chrom,as.data.table(available))
print(support[,.(total=.N,inner=sum(inner),near=sum(near),outer=sum(outer))])
write_precise(support,file.path(out,"paired_positive.tsv.gz"))
first <- k36_transform(k$inner)
contrast <- scale_evidence(first$rank,k36_roles()[[1]],"rank")
print(head(data.table(landmark=d$landmark,score=contrast$score,held=contrast$verify)))

# 29v17.2  Orient by right minus left response on a shared scale ----
# The absolute upper quartile nominates the sites. The sign
# orients the selected flank. Vary the baseline covariate
# separately from the response transformation.
fits <- weights <- list()
for (band in bands) {
  population <- list(all=rep(TRUE,nrow(d)))
  if (!all(available[[band]])) population$positive <- available[[band]]
  prior <- original[region==band][match(d$landmark,landmark)]
  stopifnot(identical(prior$landmark,d$landmark))
  for (cohort in names(population)) {
    use <- population[[cohort]]
    versions <- k36_transform(k[[band]][use,,,drop=FALSE])
    for (driver in names(versions)) {
      if (cohort=="positive" && driver=="rank") next
      for (baseline in unique(c(driver,"usual"))) {
        stamp <- data.table(region=band,population=cohort,driver=driver,baseline=baseline)
        fit <- all_rotations(d,versions,NULL,stamp,use,workers)
        name <- paste(band,cohort,driver,baseline)
        fits[[name]] <- fit
        if (is.null(fit$w)) next
        if (cohort=="all" && driver=="usual")
           stopifnot(max(abs(fit$w-as.matrix(prior[,.(left,right)])))<1e-8)
        weights[[name]] <- cbind(stamp,landmark=d$landmark,left=fit$w[,1L],right=fit$w[,2L],
                       all_positive=available[[band]])
      }
    }
  }
}
save_k36_choices(fits,weights,"flanks")

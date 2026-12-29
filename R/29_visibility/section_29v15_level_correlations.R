# 29_visibility/section_29v15_level_correlations.R
# Can shared loss of visible bases account for the correlation of histone mark levels?
# Unit    a rank correlation on selected summits or internal blocks, with one omitted chromosome at a time
# Inputs  29v14 profile and covariate matrices
# Outputs 29_visibility/tables/ k36_visibility_correlations, effects, thinning, rank_omissions and rank_checks
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v15_level_correlations.R

library(data.table)
setDTthreads(1L)
source("29_visibility/within_levels.R")
profiles <- readRDS(file.path(out,"level_profiles.rds"))
omissions <- c("none",paste0("chr",1:19))
observed <- c("original","hard","full")
ages <- c("ctrl","mut","mut_minus_ctrl")

# 29v15.1  Compare original control levels at the summits ----
# With no adjustment this is a Spearman correlation. With the
# visibility adjustment it compares residual ranks after accounting
# for the amount of hidden sequence and its square and cube.
sample <- profiles$exact
both <- cbind(k36=sample$x[,"ctrl"],k27=sample$y$original[,"ctrl"])
ranks <- apply(both,2L,rank,ties.method="average")
fit <- residual_ranks(ranks,sample$design$visibility)
cat("Original summit correlation before and after adjustment",cor(both,method="spearman")[1,2],
      sum(fit[,1]*fit[,2]),"\n")

# 29v15.2  Repeat separately by genotype and for the genotype difference ----
# Both assays are adult here. Only observed series contribute
# to genomic intervals. Each omission gets its own rank order
# and fitted covariate projection.
all <- quality <- list()
for (type in names(profiles)) {
  z <- profiles[[type]]
  for (omit in omissions) {
    keep <- z$d$chrom!=omit
    assays <- if (omit=="none") names(z$y) else observed
    values <- cbind(z$x,do.call(cbind,z$y[assays]))[keep,,drop=FALSE]
    scores <- apply(values,2L,rank,ties.method="average")
    bytes <- writeBin(as.integer(2*scores),raw(),size=4L,endian="little")
    quality[[length(quality)+1L]] <- data.table(population=type,omitted=omit,records=sum(keep),
         fields=ncol(scores),digest=digest::digest(bytes,algo="sha256",serialize=FALSE))
    for (adjustment in names(z$design)) {
      residuals <- residual_ranks(scores,z$design[[adjustment]][keep,,drop=FALSE])
      left <- residuals[,rep(1:3,length(assays)),drop=FALSE]
      right <- residuals[,-(1:3),drop=FALSE]
      rho <- colSums(left*right)
      all[[length(all)+1L]] <- data.table(population=type,assay=rep(assays,each=3L),
             group=rep(ages,length(assays)),adjustment,omitted=omit,rho)
    }
  }
}
estimates <- rbindlist(all)
write_precise(estimates[omitted=="none",!"omitted"],file.path(out,"k36_visibility_correlations.tsv"))
write_precise(estimates[omitted!="none"],file.path(out,"rank_omissions.tsv.gz"))
write_precise(rbindlist(quality),file.path(out,"rank_checks.tsv"))

# 29v15.3  Use matched omissions for changes in the coefficient ----
# Subtract full and hard coefficients on the same retained sites.
# The chromosome jackknife describes genomic dependence. Separately,
# compare all twenty thinnings at the actual per-library hard depth.
effects <- thinned <- list()
for (type in names(profiles)) for (age in ages) {
  subset <- estimates[population==type & group==age]
  profile <- function(label,control) {
    selected <- subset[assay==label & adjustment==control]
    stopifnot(identical(selected$omitted,omissions))
    selected$rho
  }
  for (assay_name in observed) for (policy in names(profiles[[type]]$design)) {
    v <- profile(assay_name,policy)
    key <- data.table(population=type,n=nrow(profiles[[type]]$d),assay=assay_name,group=age,adjustment=policy)
    row <- function(values,contrast) cbind(key,contrast=contrast,level_interval(values))
    effects[[length(effects)+1L]] <- row(v,"level")
    if (assay_name=="full") {
      original <- profile("hard",policy)
      effects[[length(effects)+1L]] <- row(v-original,"full_minus_hard")
      trials <- subset[adjustment==policy & startsWith(assay,"draw_"),rho]
      stopifnot(length(trials)==20L)
      thinned[[length(thinned)+1L]] <- cbind(key[,!"n"],trials=length(trials),hard=original[1L],full=v[1L],
         thin_mean=mean(trials),thin_min=min(trials),thin_max=max(trials),thin_minus_hard=mean(trials)-original[1L])
    }
    if (policy!="unadjusted")
      effects[[length(effects)+1L]] <- row(v-profile(assay_name,"unadjusted"),"minus_unadjusted")
  }
}
report <- rbindlist(effects)
print(report[population=="gene_interior" & adjustment=="unadjusted" & contrast=="level",
               .(assay,group,rho,chr_low,chr_high)])
write_precise(report,file.path(out,"k36_visibility_effects.tsv"))
write_precise(rbindlist(thinned),file.path(out,"k36_visibility_thinning.tsv"))
cat("Saved",nrow(report),"effects and",nrow(estimates),"correlations including omissions in",out,"\n")

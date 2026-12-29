# 61_state_mixture/section_61r_projection.R
# Does normal accessibility predict the change recurring across both ATAC collections?
# Unit: an element's relative ATAC level, centered across the selected population.
# Inputs: 61a elements, 61b count variants, 61d profiles and site sets.
# Outputs: 61_state_mixture/tables/projection.tsv, projection_chromosomes.tsv.gz, projection_strata.rds.
# Working directory: research/R
# Rscript 61_state_mixture/section_61r_projection.R

source("shared/precision.R")
source("14_perturbations/gene_comparisons.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
source("61_state_mixture/library_effects.R")
source("61_state_mixture/state_model.R")
source("61_state_mixture/shared_projection.R")
out <- "61_state_mixture/tables"
elements <- readRDS(file.path(out,"elements.rds"))
panels <- readRDS(file.path(out,"panels.rds"))
normal <- readRDS(file.path(out,"profiles_both.rds"))
settings <- rbind(data.frame(mode="main",assay=assays,scale="anchor"),
                  data.frame(mode=c("main","partial","buffer"),assay="end",scale=c("panel","anchor","anchor")))
data.table::setDTthreads(1L)

# 1. Directly inspect the control and genotype cross-products for all
# fully visible elements. A shared genotype signal can have a small
# projection even when most shared control covariance is captured.
primary <- eligible_sites(elements,"main")
raw <- bulk_counts()
profile <- sweep(normal,2,colMeans(normal[primary$anchor,]),"/")
signal <- sweep(raw,2,colMeans(raw[primary$anchor,]),"/")
data <- cbind(profile[,state_names],signal)[primary$keep,]
primary_fit <- project_covariance(population_covariance(data))
print(projected_signal(primary_fit))
print(direct_projection(data,primary_fit))

# 2. Compare the same six normal feature sets under the primary measurement.
# A matched gain or loss subgroup changes which genomic variance can be shared.
results <- drops <- independent <- strata <- list()
for (j in seq_len(nrow(settings))) {
  setting <- settings[j,]
  cat(setting$mode,setting$assay,setting$scale,"\n")
  complete <- setting$mode=="main" && setting$assay=="end" && setting$scale=="anchor"
  rule <- eligible_sites(elements,setting$mode)
  profile <- sweep(normal,2,colMeans(normal[rule$anchor,]),"/")
  sites <- projection_sites(elements,panels,setting$mode)
  raw <- bulk_counts(setting$assay)
  for (group in names(sites)) {
    i <- sites[[group]]
    denom <- if (setting$scale=="anchor") rule$anchor else i
    signal <- sweep(raw,2,colMeans(raw[denom,]),"/")
    meta <- data.frame(setting,group=group,row.names=NULL)
    for (basis in if (complete) names(bases) else "states") {
      x <- profile[i,bases[[basis]],drop=FALSE]
      y <- cbind(x,signal[i,])
      stopifnot(length(i)>10*ncol(x))
      if (complete) {
        moments <- chromosome_moments(y,elements$chrom[i])
        covariance <- moments$full
      } else covariance <- population_covariance(y)
      fit <- project_covariance(covariance)
      summary <- data.frame(meta,basis=basis,rank=fit$rank,n=length(i),projection_checks(fit))
      if (complete && basis=="states" && group %in% c("whole","away","G_both","L_acloss")) {
        independent[[group]] <- data.frame(group=group,direct_projection(y,fit))
      }
      if (complete) {
        omitted <- do.call(rbind,lapply(moments$dropped,function(q) projected_signal(project_covariance(q))))
        drops[[length(drops)+1L]] <- data.frame(meta,basis=basis,omit=autosomes,omitted,row.names=NULL)
        if (all(is.finite(c(summary$fraction,omitted$fraction)))) {
          summary <- data.frame(summary,chromosome_interval(summary$fraction,omitted$fraction))
        }
        summary$resid_min_omit <- min(omitted$residual)
      }
      results[[length(results)+1L]] <- summary
    }

    # 3. Allow different coefficients across 40 strata. A larger span
    # may improve prediction without identifying any physical composition.
    if (complete && group %in% c("whole","away","proximal_to_targets","distal")) {
      grouped <- stratum_projection(elements,profile,signal,i)
      strata[[group]] <- grouped$memberships
      results[[length(results)+1L]] <- data.frame(meta,basis="strata",rank=grouped$fit$rank,
                                                  n=length(i),projection_checks(grouped$fit))
    }
  }
}
results <- as.data.frame(data.table::rbindlist(results,fill=TRUE))
print(subset(results,mode=="main" & assay=="end" & group=="whole",
             select=c(scale,basis,rank,total,in_span,residual,fraction,control_fraction,perm_residual)))
write_precise(results,file.path(out,"projection.tsv"))
write_precise(do.call(rbind,drops),file.path(out,"projection_chromosomes.tsv.gz"))
write_precise(do.call(rbind,independent),file.path(out,"projection_direct.tsv"))
saveRDS(strata,file.path(out,"projection_strata.rds"))
cat(nrow(results),"projection rows saved to",out,"\n")

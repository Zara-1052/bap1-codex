# 29_dna_counts/section_29dn05_central_contrasts.R
# Do the old differences between high and low summits survive remeasurement?
# Unit    one weighted summit group, DNA pool, measurement and cohort
# Inputs  29dn03 regional values, 29dn04 center weights and 29s14 pool pairing
# Outputs between-summit pool means, genotype and cohort contrasts and chromosome multiplicities
# From research/R in mariner_env run
# Rscript 29_dna_counts/section_29dn05_central_contrasts.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_dna_counts/tables"
source("29_dna_counts/weighted_outcomes.R")
support <- fread(file.path(out,"support.tsv"))[region=="center"]
kept <- readRDS(file.path(out,"retained_weights.rds"))
sites <- readRDS(file.path(out,"fixed_center_weights.rds"))
windows <- fread(file.path(out,"windows.tsv.gz"))[region=="center"]
samples <- fread(file.path(out,"pools.tsv"))
ids <- samples$sample_id
stopifnot(identical(ids,dna_roster$sample_id))
panel <- windows[match(rownames(sites$timing),landmark)]
draws <- chromosome_panel(panel$chrom)
saveRDS(draws,file.path(out,"central_chromosomes.rds"))

# 29dn05.1  Work through the original five-pair group comparison ----
# Each group can contain several summits in a chromosome. Resampling
# chromosomes changes the total weight in each group differently.
# Divide each numerator by that group's retained mass in the draw.
equal <- readRDS(file.path(out,"regional/equal.rds"))
full <- sample_signal(equal[panel$index],ids)$full
w <- kept[["equal/joint_five/center/1"]]$w
valid <- equal$ncg[panel$index]>0L
stopifnot(all(w[!valid,]==0))
full[!valid,] <- 0
upper <- colSums(full*w[,1])
lower <- colSums(full*w[,2])
boot <- function(z) chromosome_totals(z,panel$chrom,draws$weights)
upper_resample <- boot(full*w[,1L])/as.vector(boot(w[,1L]))
lower_resample <- boot(full*w[,2L])/as.vector(boot(w[,2L]))
example <- pool_contrasts(upper,lower,upper_resample-lower_resample,"full")
print(example$samples)
print(example$effects[cohort=="adult"])

# 29dn05.2  Separate assignment, measurement and depth choices ----
# The four central populations share the same ordered index of
# 4,752 candidate summits. A zero mass excludes an unselected site.
measurements <- estimates <- list()
for (policy in policies) {
  d <- readRDS(file.path(out,"regional",paste0(policy,".rds")))
  main <- d[panel$index]
  stopifnot(identical(main$landmark,panel$landmark))
  outcomes <- sample_signal(main,ids)
  for (selected_name in support[mode==policy,label]) {
    selection <- kept[[selected_name]]
    metadata <- support[label==selected_name]
    weight <- selection$w
    stopifnot(identical(rownames(weight),main$landmark))
    high_mass <- as.vector(boot(weight[,1L]))
    low_mass <- as.vector(boot(weight[,2L]))
    for (mark in names(outcomes)) {
      y <- outcomes[[mark]]
      stopifnot(all(is.finite(y[selection$keep,])))
      y[!selection$keep,] <- 0
      high <- y*weight[,1L]
      low <- y*weight[,2L]
      sampled <- boot(high)/high_mass-boot(low)/low_mass
      result <- pool_contrasts(colSums(high),colSums(low),sampled,mark)
      key <- paste(selected_name,mark)
      estimates[[key]] <- cbind(metadata,result$effects)
      measurements[[key]] <- cbind(metadata,result$samples)
    }
  }
  cat(policy,"center policies measured\n")
}
effects <- rbindlist(estimates)
signals <- rbindlist(measurements)
print(effects[mode=="equal" & base=="full" & cohort=="adult",
        .(group,estimate,low,high,chr_low,chr_high)])
write_precise(effects,file.path(out,"center_effects.tsv.gz"))
write_precise(signals,file.path(out,"center_samples.tsv.gz"))
cat("Saved between-summit effects and pool observations in",out,"\n")

# 43_specificity/section_43e_matched_dna.R
# How much spatial 5hmCG contrast remains after matching?
# Unit: a weighted mean per pool, then a difference across matched strata.
# Inputs: 43b DNA and signal, 43d signed weights and comparison labels.
# Outputs: 43_specificity/tables/overlap_{effects.tsv,libraries.tsv.gz},
# chromosome_draws.tsv.gz and match_summary.tsv.
# Working directory: research/R
# Rscript 43_specificity/section_43e_matched_dna.R

suppressPackageStartupMessages(library(dplyr))
source("shared/formats.R")
source("shared/precision.R")
source("shared/age_effects.R")
tables <- "43_specificity/tables"
sites <- readRDS(file.path(tables,"features.rds"))
weights <- readRDS(file.path(tables,"overlap_weights.rds"))
features <- readRDS(file.path(tables,"dna.rds"))
models <- read.delim(file.path(tables,"matching_sets.tsv"))
pools <- dna_pools()
seed <- 992012L
repetitions <- 4000L
data.table::setDTthreads(2L)
stopifnot(identical(weights$row,sites$row), identical(features$row,sites$row),
          identical(pools$batch[9:16],rep(1:2,4)), all(pools$sex[9:12]==pools$sex[13:16]),
          all(pools$condition==rep(c("control","mutant"),each=4,times=2)))

# 1. Give each pool nine outcomes. A positive spatial change can be a
# higher center, lower flanks or both. Inspect the three regions together.
outcomes <- list()
for (name in c("core","flank")) {
  v <- features$percent[[name]]
  outcomes[[paste0(name,"_m")]] <- v$mc
  outcomes[[paste0(name,"_h")]] <- v$hmc
  outcomes[[paste0(name,"_sum")]] <- v$mc + v$hmc
}
for (mark in c("m","h","sum"))
  outcomes[[paste0("spatial_",mark)]] <- outcomes[[paste0("core_",mark)]] - outcomes[[paste0("flank_",mark)]]
example <- weights$loss_small_preexisting_0
by_arm <- cbind(case = pmax(example,0),reference = pmax(-example,0))
print(round(crossprod(by_arm,outcomes$spatial_h),2))
matched <- as.vector(crossprod(example,outcomes$spatial_h))
print(data.frame(pools, loss_minus_small = matched))
cat("Adult difference", mean(matched[13:16]-matched[9:12]), "percentage points\n")

# 2. Resample whole chromosomes with replacement and renormalize each
# group's fixed weights within every draw. Use the source RNG and save
# the assignments explicitly. This interval conditions on the measured pools.
np <- reticulate::import("numpy",convert=FALSE)
rng <- np$random$default_rng(seed)
draws <- array_from_file(rng$multinomial(19L,np$array(rep(1/19,19)),repetitions))
colnames(draws) <- paste0("chr",1:19)
stopifnot(all(rowSums(draws)==19))
write_precise(as.data.frame(draws),file.path(tables,"chromosome_draws.tsv.gz"))
chromosome <- as.integer(sub("^chr","",sites$chrom))
genomic_means <- function(weight, values) {
  denominator <- rowsum(weight,chromosome)
  numerator <- rowsum(weight * values,chromosome)
  stopifnot(identical(as.integer(rownames(numerator)),1:19))
  total <- as.vector(draws %*% denominator)
  stopifnot(all(total>0))
  (draws %*% numerator) / total
}

# 3. The four adult differences are sex-by-batch pairs. When a control
# batch helped set weights, use only the opposite batch. Its two pairs
# support a range but do not receive a four-pair t interval.
adjusted_effect <- function(spec) {
  w <- weights[[spec$key]]
  arms <- cbind(case=pmax(w,0), reference=pmax(-w,0))
  stopifnot(max(abs(colSums(arms)-1)) < 1e-12)
  use <- which(pools$batch[9:12] != spec$train_batch)
  summary <- lapply(outcomes, function(x) crossprod(arms,x))
  selected <- t(vapply(summary,function(a) a[1, ],numeric(16)))
  compared <- t(vapply(summary,function(a) a[2, ],numeric(16)))
  shift <- selected - compared
  pairs <- shift[,12+use,drop=FALSE] - shift[,8+use,drop=FALSE]
  delta <- rowMeans(pairs)
  early <- rowMeans(shift[,5:8]-shift[,1:4])
  margin <- rep(NA_real_,length(outcomes))
  if (length(use)==4) margin <- qt(.975,3) * apply(pairs,1,sd) / 2
  actual <- vapply(outcomes, function(x)
    rowMeans(x[,12+use,drop=FALSE]) - rowMeans(x[,8+use,drop=FALSE]), numeric(nrow(sites)))
  stopifnot(max(abs(delta - as.vector(crossprod(w,actual)))) < 1e-7)
  draws_by_site <- genomic_means(arms[,1],actual) - genomic_means(arms[,2],actual)
  bounds <- apply(draws_by_site,2,quantile,probs=c(.025,.975))
  tag <- spec[c("case","reference","model","train_batch")]
  estimates <- data.frame(outcome=names(outcomes), case_delta=as.vector(crossprod(arms[,1],actual)),
      reference_delta=as.vector(crossprod(arms[,2],actual)), difference=delta,
      lo=delta-margin,hi=delta+margin,chr025=bounds[1, ],chr975=bounds[2, ],early,pairs=length(use),
      min_pair=apply(pairs,1,min),max_pair=apply(pairs,1,max),
      atac_lfc_case=sum(arms[,1]*sites$Fold),atac_lfc_reference=sum(arms[,2]*sites$Fold),row.names=NULL)
  for (variable in c("adult_core_ub_effect","adult_core_ac_effect","adult_core_me3_effect",
                     "adult_core_atac_effect","adult_local_ub_effect","adult_local_ac_effect"))
    estimates[[paste0("contrast_",variable)]] <- sum(w * sites[[variable]])
  libraries <- bind_rows(lapply(seq_along(use), function(j) {
    k <- use[j]
    data.frame(outcome=names(outcomes),pair=k-1L,ctrl=pools$sample_id[k+8],mut=pools$sample_id[k+12],
      case_ctrl=selected[,8+k],case_mut=selected[,12+k],ref_ctrl=compared[,8+k],
      ref_mut=compared[,12+k],contrast=pairs[,j],row.names=NULL)
  }))
  list(effects=data.frame(estimates,tag,row.names=NULL), libraries=data.frame(libraries,tag,row.names=NULL))
}

# 4. Each row changes the population. A difference between two adjusted
# effects cannot be interpreted as a mediated fraction.
fits <- lapply(seq_len(nrow(models)),function(j) adjusted_effect(models[j, ]))
effects <- bind_rows(lapply(fits,"[[","effects"))
libraries <- bind_rows(lapply(fits,"[[","libraries"))
summary <- effects %>% filter(outcome=="spatial_h",reference=="small") %>%
  select(case,model,train_batch,pairs,difference,lo,hi,chr025,chr975,min_pair,max_pair)
print(summary)
write_precise(effects,file.path(tables,"overlap_effects.tsv"))
write_precise(libraries,file.path(tables,"overlap_libraries.tsv.gz"))
write_precise(summary,file.path(tables,"match_summary.tsv"))
cat("Individual pair differences and both intervals in",tables,"\n")

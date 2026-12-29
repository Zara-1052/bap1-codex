# 61_state_mixture/section_61af_cell_mixtures.R
# Would equal cell weights or finer normal states change the simultaneous ratio test?
# Unit    One of the fixed 53 direct ratios, with alternate normal profiles only.
# Inputs  61ad cell profiles, 61b ATAC, 61d groups, 61p matched weights.
# Outputs 61_state_mixture/tables/cell_model* simultaneous tests, certificates, projections and matrix entries.
# From research/R in mariner_env run   Rscript 61_state_mixture/section_61af_cell_mixtures.R

source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
source("61_state_mixture/library_effects.R")
source("61_state_mixture/state_model.R")
source("61_state_mixture/state_lp.R")
source("61_state_mixture/paired_constraints.R")
source("61_state_mixture/shared_projection.R")
source("61_state_mixture/independent_certificates.R")
source("61_state_mixture/cell_profiles.R")
out <- "61_state_mixture/tables"
elements <- readRDS(file.path(out,"elements.rds"))
profiles <- normal_cell_profiles(out,elements)
panels <- readRDS(file.path(out,"panels.rds"))
matched <- read.delim(file.path(out,"match_reference.tsv.gz"))
weights <- readRDS(file.path(out,"match_reference_weights.rds"))
anchor <- elements$clear & elements$away
raw <- bulk_counts()
signal <- sweep(raw,2,colMeans(raw[anchor,]),"/")
differentiating <- c("P04diff","P07diff","P14diff")
data.table::setDTthreads(1L)

# 1. Keep the original markers. Recompute their signal using the test
# reference series and each alternative distribution over normal nuclei.
# Preserve row-major binary64 sums before fitting the constrained model.
sum_profiles <- function(x) {
  y <- np_lp$sum(np_lp$ascontiguousarray(x),axis=0L)
  setNames(array_from_file(y),colnames(x))
}
normal_labels <- function(profile,rule) {
  if (rule=="expanded") {
    extremes <- grep("Q(low|high)$",colnames(profile),value=TRUE)
    return(c(state_names,extremes))
  }
  if (rule=="equal") return(state_names)
  ifelse(state_names %in% differentiating,paste0(state_names,"Q",rule),state_names)
}
checks <- proof <- observations <- entries <- projections <- list()
for (train in c("F","M")) {
  test <- unname(held_out[train])
  reference <- profiles[[test]]
  groups <- direct_samples(train,reference,signal,anchor,panels,matched,weights,sum_columns=sum_profiles)
  pairs <- ratio_sets(specification(train=train))$all
  for (mode in c("equal","time","time_depth","expanded")) {
    classes <- normal_labels(reference,mode)
    data <- list(profile=groups$reference[,classes],lab=groups$measured)
    design <- paired_design(data,pairs)

    # 2. Evaluate unrestricted mixtures and the control rich in P63.
    # Retain the coefficients proving incompatibility wherever a test fails.
    for (origin in c("free","dominant")) {
      fit <- solve_pairs(data,design,classes,origin,"simultaneous")
      meta <- data.frame(train=train,test=test,mode=mode,origin=origin)
      k <- length(checks)+1L
      checks[[k]] <- data.frame(meta,fit$summary)
      if (nrow(fit$proof)) proof[[length(proof)+1L]] <- data.frame(meta,fit$proof,row.names=NULL)
      observations[[k]] <- data.frame(fit$observations,meta,row.names=NULL)
      entries[[k]] <- data.frame(meta,fit$outer,row.names=NULL)
      cat(train,mode,origin,"additional log2 error",fit$summary$extra_lo,"to",fit$summary$extra_hi,"\n")
    }

    # 3. Use the same reference series to project genome-wide shared
    # signal without restricting the coefficients to mixtures.
    i <- which(elements$clear)
    covariance <- population_covariance(cbind(reference[i,classes],signal[i,]))
    projection <- project_covariance(covariance)
    projections[[length(projections)+1L]] <- data.frame(group="whole",train=train,test=test,
      basis=mode,rank=projection$rank,n=length(i),projection_checks(projection))
  }
}
write_precise(do.call(rbind,checks),file.path(out,"cell_model.tsv"))
write_precise(do.call(rbind,proof),file.path(out,"cell_model_proof.tsv.gz"))
write_precise(do.call(rbind,observations),file.path(out,"cell_model_ratios.tsv.gz"))
write_precise(do.call(rbind,entries),file.path(out,"cell_model_outer.tsv.gz"))
write_precise(do.call(rbind,projections),file.path(out,"cell_model_projection.tsv"))
cat("Saved fixed-ratio sensitivity results to",out,"\n")

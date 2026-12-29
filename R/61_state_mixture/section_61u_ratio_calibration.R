# 61_state_mixture/section_61u_ratio_calibration.R
# Does the paired test reject known normal mixtures or reassigned laboratory labels?
# Unit: a complete balanced reassignment of the same 12 laboratory preparations.
# Inputs: 61a normal states, 61i and 61q model inputs, 61t paired constraints.
# Outputs: 61_state_mixture/tables/ratio_{calibration,synthetic}.tsv.gz, counts and assignment order.
# Working directory: research/R
# Rscript 61_state_mixture/section_61u_ratio_calibration.R

source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
source("61_state_mixture/library_effects.R")
source("61_state_mixture/state_model.R")
source("61_state_mixture/state_lp.R")
source("61_state_mixture/exchange.R")
source("61_state_mixture/paired_constraints.R")
out <- "61_state_mixture/tables"
states <- read.delim(file.path(out,"states.tsv"))
inputs <- readRDS(file.path(out,"model_inputs.rds"))
matched <- readRDS(file.path(out,"heldout_inputs.rds"))
settings <- data.frame(condition=c("actual","none","P14diff","P14diff","P14mat","P14mat",
                                   "P07diff","P07pro","Oligo","Purkinje","pooled"),
                       shift=c(0,0,.05,.20,.05,.20,.05,.05,.05,.02,.10))
seed <- 725711L
data.table::setDTthreads(1L)

# 1. Within each collection assign three of six libraries to each genotype.
# Index 0 denotes the first assignment. The known transfers share a single
# draw of 80 out of 400 assignments from the archived NumPy generator.
orders <- matrix(0L,nrow(assignments),12L,dimnames=list(NULL,bulk_names))
for (i in seq_len(nrow(assignments))) {
  chosen <- assignments[i,]>0
  for (g in c(FALSE,TRUE)) for (collection in names(pool_rows)) {
    positions <- mutant==g & batch==collection
    orders[i,positions] <- which(chosen==g & batch==collection)
  }
  stopifnot(all(sort(orders[i,])==1:12))
}
draw <- np_lp$random$default_rng(seed)$choice(400L,80L,replace=FALSE)
selected <- sort(as.integer(array_from_file(draw)))+1L
write_precise(data.frame(permutation=0:399,selected=1:400 %in% selected,orders-1L),
              file.path(out,"ratio_calibration_orders.tsv"))

# 2. Remove each panel's average within its collection × genotype to get
# multiplicative variation. This is a controlled synthetic test, conditional
# on the laboratory noise and on the fixed panels.
relative_noise <- function(y) {
  noise <- y
  for (g in c(FALSE,TRUE)) for (collection in names(pool_rows)) {
    i <- mutant==g & batch==collection
    noise[,i] <- y[,i]/rowMeans(y[,i])
  }
  stopifnot(max(abs(rowMeans(noise)-1))<1e-12)
  noise
}
transfer <- function(ctrl,condition,shift) {
  mut <- ctrl
  if (condition=="pooled") {
    mut[other_states] <- mut[other_states]+shift*ctrl[other_states]/sum(ctrl[other_states])
  } else if (!condition %in% c("actual","none")) {
    mut[condition] <- mut[condition]+shift
  }
  mut["P63mat"] <- mut["P63mat"]-shift
  stopifnot(abs(sum(mut)-1)<1e-12,min(mut)>=0,mut["P63mat"]>=.7)
  mut
}

# 3. Generate known shifts from the training series, then test their
# compatibility with the other reference. The actual and residual-noise
# nulls use every assignment. Each nonzero transfer uses the same 80.
ctrl <- starting_mixture("mixed",states)
records <- changes <- list()
for (arm in c("F","M")) {
  spec <- specification(train=arm)
  measured <- paired_data(inputs,matched,spec,state_names)
  training <- paired_data(inputs,matched,specification(train=arm,reference=arm),state_names,role="fit")
  stopifnot(identical(rownames(measured$profile),rownames(training$profile)))
  design <- paired_design(measured,ratio_sets(spec)$all)
  a <- match(design$a,rownames(measured$profile))
  b <- match(design$b,rownames(measured$profile))
  noise <- relative_noise(measured$lab)
  critical <- reticulate::import("scipy.stats")$t$ppf(1-.025/length(a),df_library)
  priors <- list(free=paired_prior(state_names,"free"),dominant=paired_prior(state_names,"dominant"))
  for (j in seq_len(nrow(settings))) {
    name <- settings$condition[j]
    shift <- settings$shift[j]
    meta <- data.frame(train=arm,ref=spec$reference,condition=name,shift=shift)
    mut <- transfer(ctrl,name,shift)
    weight <- product_row(mut,ctrl)
    prediction <- as.numeric(log2((design$p%*%weight)/(design$q%*%weight)))
    program <- expected_fold(training$profile,ctrl,mut)
    truth <- program[a]-program[b]
    changes[[length(changes)+1L]] <- data.frame(meta,a=design$a,b=design$b,
      true_signal=truth,model_signal=prediction,row.names=NULL)
    means <- training$profile%*%cbind(ctrl,mut)
    expected <- means[,1L+mutant]
    draws <- if (name %in% c("actual","none")) seq_len(nrow(orders)) else selected
    tests <- lapply(draws,function(k) {
      order <- orders[k,]
      y <- if (name=="actual") measured$lab[,order] else noise[,order]*expected
      z <- linearized(y)
      estimate <- constraint_effect(z[a,]-z[b,])
      width <- critical*estimate$se
      margin <- abs(estimate$effect-prediction)-width
      identical_ref <- abs(estimate$effect-truth)-width
      # If the generating pair itself fits, the relaxed model certainly
      # fits. Otherwise test all admissible nonnegative product matrices.
      accepted <- vapply(priors,function(prior) {
        if (all(margin<=0)) return(TRUE)
        A <- paired_inequalities(design$p,design$q,estimate$effect,width,0,prior)
        !is.null(feasible_matrix(A))
      },TRUE)
      stopifnot(accepted[1] || !accepted[2])
      data.frame(meta,permutation=k-1L,actual_order=all(order==1:12),exact_weight_misses=sum(margin>0),
        same_reference_misses=sum(identical_ref>0),largest=max(margin),largest_identical=max(identical_ref),
        free=accepted[1],dominant=accepted[2],row.names=NULL)
    })
    results <- do.call(rbind,tests)
    records[[length(records)+1L]] <- results
    cat(arm,name,shift,nrow(results),"assignments,",sum(!results$free),"free rejections\n")
  }
}
summaries <- do.call(rbind,lapply(records,function(d) {
  data.frame(d[1,c("train","ref","condition","shift")],n=nrow(d),
    any_true_miss=sum(d$exact_weight_misses>0),any_identical_miss=sum(d$same_reference_misses>0),
    free_reject=sum(!d$free),dominant_reject=sum(!d$dominant),row.names=NULL)
}))
summaries <- summaries[with(summaries,order(train,ref,condition,shift,method="radix")),]
observations <- do.call(rbind,records)
print(subset(observations,condition=="actual" & actual_order))
write_precise(observations,file.path(out,"ratio_calibration.tsv.gz"))
write_precise(do.call(rbind,changes),file.path(out,"ratio_synthetic.tsv.gz"))
write_precise(summaries,file.path(out,"ratio_calibration_counts.tsv"))
cat("Saved calibration results to",out,"\n")

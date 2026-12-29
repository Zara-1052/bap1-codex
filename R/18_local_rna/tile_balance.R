# 18_local_rna/tile_balance.R
# Balance disjoint DNA tiles and evaluate held-out adult pairs.
# From research/R run   Rscript 18_local_rna/section_18m_tile_balance.R
source("18_local_rna/paired_contrasts.R")
source("18_local_rna/tile_groups.R")
source("18_local_rna/overlap_weights.R")
source("18_local_rna/tile_precision.R")

# Add successive explanations for a difference in RNA response. The DNA
# screen is specific to the selected control assignment. Context and
# control chromatin are fixed across folds. Control RNA excludes this pair.
tile_design <- function(d,values,idx,sf,split,design,pair) {
  features <- d[c("gc","visible","masked_cg")]
  variables <- c("n","any_tss","all_body","coding_body","island","repeats","repeats_bp","exon","cre_distance")
  for (key in variables) features[[paste0("log_",key)]] <- source_log1p(d[[key]])
  features$screen <- d[[paste0("screen",split)]]
  features$ring_tested <- as.numeric(d$ring_tested)
  features <- data.frame(features,context_indicators(d$context))
  if (design != "fixed_context") {
    chromatin <- c("k4_c","ring_c","atac_c","ac_c","k27_c","ac12_c","k27_12_c")
    features[chromatin] <- d[chromatin]
  }
  if (design %in% c("add_control_RNA","arithmetic_RNA")) {
    keys <- c("frag","core1000","flank","plus_frag","minus_frag","junction")
    baseline <- training_rna(values,idx,sf,keys,pair,average = source_rowmean)
    features[paste0("RNA_",keys)] <- source_log1p(baseline)
    if (design == "arithmetic_RNA") features[paste0("raw_",keys)] <- baseline
  }
  features
}

# Compare a positive chromatin screen against a preselected reference.
# Generate the held-out means with the same weights for both libraries.
# Retain individual pair values and imbalances, including the control RNA
# excluded from that pair's prediction.
match_tiles <- function(x,values,idx,sf,split,design,test,reference,metrics,save_weights = FALSE) {
  d <- x[idx, ]
  target <- d[[paste0("flag_",test)]]
  stopifnot(any(target),any(!target),!anyNA(target))
  first <- second <- matrix(NA_real_,length(metrics),14,dimnames = list(metrics,colnames(values$frag)))
  pairs <- diagnostics <- weights <- parameters <- list()
  contrast <- paste(test,reference,sep = "_minus_")
  max_iter <- if (design == "arithmetic_RNA") 1000L else 500L
  for (pair in 1:7) {
    if (pair == 1L || design %in% c("add_control_RNA","arithmetic_RNA")) {
      features <- tile_design(d,values,idx,sf,split,design,pair)
      fit <- source_overlap_fit(features,target,max_iter = max_iter)
      w <- fit$weight
    }
    cols <- c(ctrl_col[pair],mut_col[pair])
    info <- data.frame(pair,n_test = sum(target),n_ref = sum(!target),
                       ess_test = effective_sites(w[target]),ess_ref = effective_sites(w[!target]))
    parameters[[pair]] <- data.frame(pair,fit_parameters(fit))
    training <- balance_statistics(fit$standardized,target,w)
    held <- cbind(frag = values$frag[idx,cols[1]],core1000 = values$core1000[idx,cols[1]],
                  flank = values$flank[idx,cols[1]],junction = values$junction[idx,cols[1]])/sf[cols[1]]
    colnames(held) <- paste0("held_control_",colnames(held))
    control <- balance_statistics(held,target,w)
    diagnostics[[pair]] <- bind_rows(data.frame(info,training,scale = "pooled_SD"),
                                     data.frame(info,control,scale = "normalized_count"))
    if (save_weights) weights[[pair]] <- data.frame(id = d$id,pair,group = ifelse(target,test,reference),weight = w)

    means <- function(include) tile_means(values,idx[include],sf,w[include],cols)[metrics, ,drop = FALSE]
    a <- means(target)
    b <- means(!target)
    first[,cols] <- a
    second[,cols] <- b
    for (group in c(test,reference,contrast)) {
      z <- if (group == test) a else if (group == reference) b else a-b
      pairs[[length(pairs)+1L]] <- data.frame(info,group,metric = metrics,ctrl = z[,1],mut = z[,2],
                                                effect = z[,2]-z[,1],row.names = NULL)
    }
  }
  effects <- bind_rows(data.frame(group = test,paired_effects(first)),
                       data.frame(group = reference,paired_effects(second)),
                       data.frame(group = contrast,paired_effects(first-second)))
  list(effects = data.frame(n_test = sum(target),n_ref = sum(!target),effects),
       pairs = bind_rows(pairs),balance = bind_rows(diagnostics),parameters = bind_rows(parameters),
       weights = bind_rows(weights))
}

# Report the maximum absolute training difference and the unstandardized
# residual fragment difference for each held-out control. Their units differ.
support <- function(fit) {
  fit$balance %>% group_by(pair,n_test,n_ref,ess_test,ess_ref) %>%
    summarise(max_difference = max(abs(after[scale == "pooled_SD"])),
              held_control_fragment_difference = after[covariate == "held_control_frag"],.groups = "drop")
}

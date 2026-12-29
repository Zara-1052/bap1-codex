# 14_perturbations/state_adjustment.R
# Joint cell-state adjustments reused in 14h and 14i.
source("14_perturbations/library_scores.R")

# Independent normal transitions and specificity fields used in every fit.
state_features <- c("P7_diff2_vs_GCP","P14_defined_vs_diff2","adult_vs_P14_defined")
specificity_fields <- c("adult_GC_defined_specificity","adult_GC_defined_mean_gc_cpm",
                        "P7_all_GC_specificity","P7_all_GC_mean_gc_cpm",
                        "P14_all_GC_specificity","P14_all_GC_mean_gc_cpm")

# Gene-level adjustment retains exactly the same complete cases in four
# designs. The panel coefficient is Bap1 logFC in A minus logFC in B.
fit_two_sets <- function(genes,age,label,a,b) {
  data <- genes[genes$gid %in% union(a,b), ]
  in_a <- data$gid %in% a
  if (min(sum(in_a),sum(!in_a)) < 5L) return(NULL)
  stopifnot(!length(intersect(a,b)))
  base <- cbind(const = 1,panel_A = as.integer(in_a),adjustment_bins(data))
  state <- as.matrix(data[state_features])
  fields <- if (startsWith(age,"adult")) specificity_fields[1:2] else specificity_fields[3:6]
  spec <- lapply(fields,function(field) {
    x <- data[[field]]
    if (endsWith(field,"cpm")) x <- log2(x + 1)
    category_columns(quantile_band(x,5L),field)
  })
  specificity <- do.call(cbind,spec)
  designs <- list(baseline_length = base,plus_normal = cbind(base,state),
                  plus_specificity = cbind(base,specificity),
                  plus_normal_specificity = cbind(base,state,specificity))
  do.call(rbind,lapply(names(designs),function(model) {
    design <- designs[[model]]
    fit <- block_lm(data$bap1,design,data$block)
    estimate <- fit$terms["panel_A", ]
    data.frame(stage = age,contrast = label,model,n_a = sum(in_a),n_b = sum(!in_a),
       effect_A_minus_B = estimate$estimate,ci_low = estimate$low,ci_high = estimate$high,r2 = fit$r2,
       design_rank = fit$rank,n_columns = ncol(design),
       mean_A = mean(data$bap1[in_a]),mean_B = mean(data$bap1[!in_a]))
  }))
}

# Use quartiles of abundance and length, then optional tertiles of normal
# expression change and specificity. The cell definition depends on age.
state_cells <- function(genes,age,method) {
  if (method == "unmatched") return(NULL)
  span <- as.integer(quantile_band(log10(genes$length),4L))
  control <- as.integer(quantile_band(log2(genes$baseline),4L))
  if (method == "length_expression") return(interaction(span,control,lex.order = TRUE,drop = TRUE))
  stopifnot(method == "plus_normal_specificity")
  adult <- startsWith(age,"adult")
  specificity <- if (adult) genes$adult_GC_defined_specificity else genes$P14_all_GC_specificity
  trend <- if (adult) genes$adult_vs_P14_defined else genes$P14_defined_vs_diff2
  spec <- as.integer(quantile_band(specificity,3L))
  normal <- as.integer(quantile_band(trend,3L))
  interaction(span,control,spec,normal,lex.order = TRUE,drop = TRUE)
}

# Return models and sample values separately. Require at least five genes
# in either initial arm. Matching can reduce support differently by stage.
matched_models <- function(genes,libraries,age,sets) {
  data <- genes[genes$gid %in% rownames(libraries$counts), ]
  log_counts <- log2(libraries$counts[data$gid, ,drop = FALSE] + 1)
  methods <- c("unmatched","length_expression","plus_normal_specificity")
  cells <- setNames(lapply(methods,function(m) state_cells(data,age,m)),methods)
  models <- values <- list()
  for (label in names(sets)) {
    a <- intersect(data$gid,sets[[label]][[1]])
    b <- intersect(data$gid,sets[[label]][[2]])
    if (min(length(a),length(b)) < 5L) next
    for (method in methods) {
      score <- balance_two_panels(data,log_counts,a,b,cells[[method]])
      if (is.null(score)) next
      header <- data.frame(stage = age,contrast = label,matching = method)
      models[[length(models)+1L]] <- data.frame(header,
         initial_a = score$initial_a,initial_b = score$initial_b,used_a = score$used_a,used_b = score$used_b,
         total_common_stratum_weight = score$total,library_effect(score$score,libraries$metadata))
      values[[length(values)+1L]] <- data.frame(header,sample = names(score$score),score = unname(score$score))
    }
  }
  list(models = dplyr::bind_rows(models),scores = dplyr::bind_rows(values))
}

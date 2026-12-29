# 16_external_rna/external_scores.R
# Biological library comparisons for 16p and its sensitivities.
# See 16p for an explicit Brd4 example and the shared-control cancellation.

# A physical library keeps a fixed log2 CPM when reused across contrasts.
# TMM logCPM is indexed separately because factors depend on the contrast.
public_libraries <- function(measure,panels,phase) {
  file <- switch(measure,exon = "star_counts_primary.tsv.gz",body = "body_counts_body.tsv.gz",
                 introns = "body_counts_introns.tsv.gz")
  d <- data.table::fread(file.path("16_external_rna/tables",file),data.table = FALSE,nThread = 1)
  counts <- as.matrix(d[-1])
  rownames(counts) <- sub("\\..*$","",d$gene_id)
  stopifnot(!anyDuplicated(rownames(counts)))
  common <- log2(sweep(counts*1e6,2,colSums(counts),"/")+.25)
  meta <- read.delim(file.path("16_external_rna/stages",phase,"public_contrast_membership.tsv"))
  tmm <- groups <- list()
  for (panel in panels) {
    x <- public_matrix(measure,panel,"logCPM")
    group <- meta[meta$contrast == panel, ]
    ids <- group$run_accession
    stopifnot(setequal(ids,colnames(x)),!anyDuplicated(ids))
    group <- group[match(colnames(x),ids), ]
    groups[[panel]] <- list(meta = group,control = group$run_accession[group$condition == "control"],
                            treated = group$run_accession[group$condition == "perturbed"])
    tmm[[panel]] <- x
  }
  list(tmm = tmm,groups = groups,common = common)
}

# Estimate a linear contrast of group sums. For a coefficient c per
# library, var(c * sum) is c² n s². The Satterthwaite approximation uses
# each independently sampled group's n - 1 degrees of freedom.
welch_contrast <- function(groups,coefficient) {
  stopifnot(length(groups) == length(coefficient))
  n <- lengths(groups)
  effect <- sum(coefficient*vapply(groups,sum,numeric(1)))
  active <- n > 0 & coefficient != 0
  variance <- coefficient[active]^2*n[active]*vapply(groups[active],var,numeric(1))
  result <- data.frame(effect,ci_low = NA_real_,ci_high = NA_real_,welch_df = NA_real_)
  if (any(n[active] < 2L) || sum(variance) <= 0) return(result)
  df <- sum(variance)^2/sum(variance^2/(n[active]-1L))
  width <- qt(.975,df)*sqrt(sum(variance))
  data.frame(effect,ci_low = effect-width,ci_high = effect+width,welch_df = df)
}

# Difference of perturbation effects A minus B. Partition the controls so
# a shared control has just one value and its actual net coefficient.
shared_difference <- function(score_a,score_b,group_a,group_b) {
  ctrl_a <- group_a$control
  ctrl_b <- group_b$control
  kd_a <- group_a$treated
  kd_b <- group_b$treated
  stopifnot(!length(intersect(kd_a,c(ctrl_a,ctrl_b,kd_b))),!length(intersect(kd_b,c(ctrl_a,ctrl_b))))
  shared <- sort(intersect(ctrl_a,ctrl_b),method = "radix")
  left <- sort(setdiff(ctrl_a,shared),method = "radix")
  right <- sort(setdiff(ctrl_b,shared),method = "radix")
  if (length(shared)) stopifnot(all(abs(score_a[shared]-score_b[shared]) < 1e-8))
  values <- list(score_a[kd_a],score_b[kd_b],score_a[left],score_b[right],score_a[shared])
  weight <- c(1/length(kd_a),-1/length(kd_b),-1/length(ctrl_a),1/length(ctrl_b),
              1/length(ctrl_b)-1/length(ctrl_a))
  effect <- welch_contrast(values,weight)
  direct <- mean(score_a[kd_a])-mean(score_a[ctrl_a])-mean(score_b[kd_b])+mean(score_b[ctrl_b])
  stopifnot(abs(effect$effect-direct) < 1e-10)
  data.frame(effect,n_shared_control = length(shared),n_control_a = length(ctrl_a),n_control_b = length(ctrl_b),
             n_treated_a = length(kd_a),n_treated_b = length(kd_b))
}
external_effect <- function(score,group) {
  values <- list(score[group$treated],score[group$control])
  result <- welch_contrast(values,c(1,-1)/lengths(values))
  data.frame(result[c("effect","ci_low","ci_high")],n_perturbed = length(values[[1]]),n_control = length(values[[2]]))
}

# Bap1 libraries are scored with external gene weights. Each external
# library receives Bap1 weights. These are conditional regressions on the
# same gene universe, never estimates from independent rescoring of genes.
reciprocal_scores <- function(values,age,panels,external,lab) {
  stopifnot(!anyDuplicated(values$gid))
  rownames(values) <- values$gid
  ids <- intersect(values$gid,rownames(lab$counts))
  log_counts <- log2(lab$counts[ids, ,drop = FALSE]+1)
  lab_results <- public_results <- comparisons <- scores <- tmm <- rows <- list()
  for (panel in panels) {
    weight <- response_weights(values[ids,panel])
    score <- drop(crossprod(log_counts,weight))
    scores[[panel]] <- score
    lab_results[[panel]] <- data.frame(stage = age,panel,contrast_type = "continuous_external_signature",
        n_genes = length(ids),library_effect(score,lab$metadata))
    rows[[length(rows)+1L]] <- data.frame(stage = age,study = "Bap1",panel,sample = names(score),
                                       score = unname(score),n_genes = length(ids),scale = "log2_counts_plus_1")
  }
  pairs <- combn(panels,2,simplify = FALSE)
  for (pair in pairs) {
    label <- paste(pair,collapse = "_minus_")
    difference <- scores[[pair[1]]]-scores[[pair[2]]]
    lab_results[[label]] <- data.frame(stage = age,panel = label,contrast_type = "direct_signature_difference",
        n_genes = length(ids),library_effect(difference,lab$metadata))
  }
  for (panel in panels) {
    x <- external$tmm[[panel]]
    selected <- intersect(values$gid,rownames(x))
    weight <- response_weights(values[selected,"bap1"])
    score <- drop(crossprod(x[selected, ,drop = FALSE],weight))
    tmm[[panel]] <- score
    public_results[[panel]] <- data.frame(stage = age,panel,n_genes = length(selected),
                                          external_effect(score,external$groups[[panel]]))
    rows[[length(rows)+1L]] <- data.frame(stage = age,study = "external",panel,sample = names(score),
                                     score = unname(score),n_genes = length(selected),scale = "contrast_TMM")
  }
  common <- intersect(values$gid,rownames(external$common))
  weight <- response_weights(values[common,"bap1"])
  fixed <- drop(crossprod(external$common[common, ,drop = FALSE],weight))
  for (pair in pairs) {
    a <- pair[1]
    b <- pair[2]
    left <- external$groups[[a]]
    right <- external$groups[[b]]
    shared <- intersect(left$control,right$control)
    header <- data.frame(stage = age,panel = paste(a,b,sep = "_minus_"),same_assay = !"brd4" %in% pair)
    # A TMM contrast is included for disjoint libraries only. The original
    # report gave its interval but omitted its Welch degrees of freedom.
    if (!length(shared)) {
      independent <- shared_difference(tmm[[a]],tmm[[b]],left,right)
      independent$welch_df <- NA_real_
      comparisons[[length(comparisons)+1L]] <- data.frame(header,n_genes = nrow(values),
        normalization = "contrast_TMM",independent)
    }
    comparisons[[length(comparisons)+1L]] <- data.frame(header,n_genes = length(common),
      normalization = "common_library_CPM",shared_difference(fixed,fixed,left,right))
    samples <- sort(unique(c(left$control,left$treated,right$control,right$treated)),method = "radix")
    rows[[length(rows)+1L]] <- data.frame(stage = age,study = "external",panel = header$panel,
        sample = samples,score = unname(fixed[samples]),n_genes = length(common),scale = "common_library_CPM")
  }
  list(bap1_library = bind_rows(lab_results),external_library = bind_rows(public_results),
       external_direct = bind_rows(comparisons),individual = bind_rows(rows))
}

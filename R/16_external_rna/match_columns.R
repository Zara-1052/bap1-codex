# 16_external_rna/match_columns.R
# How well do individual GEO runs match the columns of a source table?
# Used by section_16e_sample_identity.R and a known-answer implementation test.

# For n <= 11 maximize the sum of n correlations without reusing a sample.
# For 6 controls, scoring all 720 assignments at once is fast enough for
# every candidate subset. For the 11 Brd4 knockdowns retain the best partial
# assignment for each set of used columns, then trace the winner backward.
assignment_orders <- function(labels) {
  if (length(labels) == 1L) return(matrix(labels,nrow = 1L))
  do.call(rbind,lapply(labels,function(i) cbind(i,assignment_orders(setdiff(labels,i)))))
}
six_columns <- assignment_orders(1:6)
best_assignment <- function(scores) {
  n <- nrow(scores)
  stopifnot(n == ncol(scores),n <= 11L,all(is.finite(scores)))
  if (n == 6L) {
    total <- numeric(nrow(six_columns))
    for (i in 1:6) total <- total + scores[i,six_columns[,i]]
    return(as.integer(six_columns[which.max(total), ]))
  }
  powers <- 2^(seq_len(n)-1L)
  best <- rep(-Inf,2^n)
  best[1] <- 0
  last <- integer(length(best))
  for (mask in 1:(2^n-1)) {
    used <- which(bitwAnd(mask,powers) > 0)
    value <- scores[length(used),used] + best[mask - powers[used]+1]
    j <- which.max(value)
    best[mask+1] <- value[j]
    last[mask+1] <- used[j]
  }
  choice <- integer(n)
  mask <- 2^n-1L
  for (i in n:1) {
    choice[i] <- last[mask+1]
    mask <- mask-powers[choice[i]]
  }
  choice
}

# Center each gene across samples to remove stable gene abundance. Pearson
# correlation then centers each sample across genes. Recompute the row means
# for each candidate subset so unrelated libraries cannot affect the match.
match_expression <- function(published,observed) {
  a <- published-rowMeans(published)
  b <- observed-rowMeans(observed)
  similarity <- cor(a,b)
  if (any(!is.finite(similarity))) return(NULL)
  pairing <- best_assignment(similarity)
  correlation <- similarity[cbind(seq_len(nrow(similarity)),pairing)]
  list(score = mean(correlation),ordered = colnames(observed)[pairing],
       correlation = correlation,similarity = similarity)
}

# The publisher reports transcripts but STAR counts genes. Average the
# source logCPM columns and logFC over transcripts mapping to each gene.
# Requiring one listed transcript differs from one transcript in all M10.
match_panel <- function(panel_id,selection,published,tx,log_cpm,qc) {
  assay_id <- if (panel_id == "brd4") "TRAP_KD" else "FANS"
  group <- qc %>% filter(assay == assay_id,run_accession %in% colnames(log_cpm)) %>% arrange(rep)
  ctrl <- filter(group,condition == "ctrl")$run_accession
  knockdown <- filter(group,condition == panel_id)$run_accession
  rows <- published %>% filter(perturbation == panel_id) %>%
    inner_join(tx,by = "tx",relationship = "many-to-one")
  complete_columns <- function(names) names[vapply(rows[names],function(x) !anyNA(x),logical(1))]
  controls <- complete_columns(paste0("ctrl",1:7))
  treated <- complete_columns(paste0("perturbed",1:11))
  stopifnot(length(controls) >= 6L,length(treated) >= 6L)
  if (length(ctrl) < length(controls) || length(knockdown) != length(treated)) return(NULL)
  if (selection == "single_reported_tx") rows <- rows %>% add_count(gene_id) %>% filter(n == 1L)
  if (selection == "single_annotated_tx") rows <- filter(rows,annotated_n_tx == 1L)
  fields <- c(controls,treated,"logFC")
  genes <- rows %>% group_by(gene_id) %>%
    summarise(across(all_of(fields),mean),.groups = "drop")
  genes$available <- genes$gene_id %in% rownames(log_cpm)
  pub <- filter(genes,available)
  raw <- log_cpm[pub$gene_id, ,drop = FALSE]
  # Screen using all available controls before testing any one subset.
  public_mean <- rowMeans(pub[controls])
  aligned_mean <- rowMeans(raw[,ctrl,drop = FALSE])
  detected <- public_mean > -1 & aligned_mean > -1
  membership <- data.frame(gene_id = pub$gene_id,public_mean,aligned_mean,detected)
  pub <- pub[detected, ]
  raw <- raw[detected, ,drop = FALSE]
  if (nrow(pub) < 5L) return(NULL)

  # Each column of this combination matrix is one possible control panel.
  choices <- combn(ctrl,length(controls))
  source_ctrl <- as.matrix(pub[controls])
  matches <- lapply(seq_len(ncol(choices)),function(i) {
    match_expression(source_ctrl,raw[,choices[,i],drop = FALSE])
  })
  score <- vapply(matches,function(x) if (is.null(x)) NA_real_ else x$score,numeric(1))
  ranking <- order(score,decreasing = TRUE,na.last = NA)
  stopifnot(length(ranking) > 0L)
  best <- matches[[ranking[1]]]
  kd <- match_expression(as.matrix(pub[treated]),raw[,knockdown,drop = FALSE])
  candidates <- data.frame(subset = apply(choices,2,paste,collapse = ";"),
                           mean_control_corr = score,rank = match(seq_along(score),ranking))
  pairs <- data.frame(panel = panel_id,selection,published_column = c(controls,treated),
                      accession = c(best$ordered,kd$ordered),
                      residual_correlation = c(best$correlation,kd$correlation))

  # Here the response is the difference of two average logCPM values.
  # It checks direction against the publisher's likelihood-ratio fit.
  difference <- rowMeans(raw[,kd$ordered,drop = FALSE])-rowMeans(raw[,best$ordered,drop = FALSE])
  effects <- data.frame(gene_id = pub$gene_id,logFC = pub$logFC,
                        reprocessed_log_cpm_effect = difference,panel = panel_id,selection)
  summary <- data.frame(panel = panel_id,selection,n_genes = nrow(pub),
    all_controls_complete = length(ctrl) == if (panel_id == "brd4") 7L else 12L,
    controls = paste(best$ordered,collapse = ";"),treated = paste(kd$ordered,collapse = ";"),
    mean_control_corr = best$score,second_subset_score = score[ranking[2]],mean_treated_corr = kd$score,
    effect_pearson = cor(pub$logFC,difference),effect_spearman = cor(pub$logFC,difference,method = "spearman"),
    effect_sign_agreement = mean(sign(pub$logFC) == sign(difference)))
  list(summary = summary,samples = pairs,effects = effects,
       candidates = mutate(candidates,panel = panel_id,selection = selection),
       eligibility = mutate(membership,panel = panel_id,selection = selection),
       controls = best$similarity,treated = kd$similarity)
}

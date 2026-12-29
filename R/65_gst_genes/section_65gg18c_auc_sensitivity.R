# 65_gst_genes/section_65gg18c_auc_sensitivity.R
# How much can AUC move when first-batch averages that print alike receive different ranks?
# Unit    A case-control pair in either model that uses baseline 5hmCG alone or with ATAC.
# Inputs  65gg18 native GLM scores and 65gg18b tied predictors.
# Outputs 65_gst_genes/tables/{auc_pairs.tsv,auc_equal_inputs.tsv.gz,auc_orders.tsv}.
# From research/R run
# Rscript 65_gst_genes/section_65gg18c_auc_sensitivity.R

source("65_gst_genes/gene_inputs.R")
source("65_gst_genes/prediction_models.R")
models <- query_genes("predictor_fits.rds")
scores <- query_genes("audit_predictions.rds")
selected <- c("baseline_hmc","baseline_hmc_and_ATAC")

# 1. AUC is the fraction of case-control pairs ordered correctly,
# assigning half a win to a tie. At each printed combination, count
# how many such pairs could be separated solely by rounding.
summaries <- groups <- variations <- list()
for (name in selected) {
  saved <- models[[name]]
  x <- saved$original
  tied <- scores[[name]]
  i <- match(x$gene,tied$gene)
  stopifnot(!anyNA(i),identical(x$target,tied$target[i]))
  label <- tied$first[i]
  y <- x$target
  estimate <- x$probability
  reference <- tied$common[i]
  pairs <- as.numeric(sum(y))*sum(!y)
  sets <- split(seq_along(y),label)
  by_input <- do.call(rbind,lapply(sets,function(idx) {
    cases <- sum(y[idx])
    controls <- sum(!y[idx])
    count <- as.numeric(cases)*controls
    raw <- estimate[idx]
    wins <- sum(rank(raw,ties.method="average")[y[idx]])-cases*(cases+1)/2
    data.frame(model=name,printed_group=label[idx[1]],first_gene=x$gene[idx[1]],
      cases,controls,count,raw_scores=length(unique(raw)),raw_low=min(raw),raw_high=max(raw),
      common_score=reference[idx[1]],within_wins=wins,excess_wins=wins-count/2)
  }))
  by_input <- by_input[order(by_input$common_score),]
  # Verify that no *other* pair can change its order.
  stopifnot(all(head(by_input$raw_high,-1)<tail(by_input$raw_low,-1)))
  common <- auc_ranks(reference,y)
  native <- auc_ranks(estimate,y)
  floating <- sum(by_input$excess_wins)
  stopifnot(abs(native-common-floating/pairs)<1e-12)
  groups[[name]] <- by_input
  summaries[[name]] <- data.frame(model=name,total_pairs=pairs,
      tied_pairs=sum(by_input$count),split_groups=sum(by_input$raw_scores>1),
      split_pairs=sum(by_input$count[by_input$raw_scores>1]),
      extra_wins=floating,raw_AUC=native,tied_AUC=common,raw_minus_tied=floating/pairs)
  print(head(by_input[order(-abs(by_input$excess_wins)),]))

  # 2. Permuting rows leaves every identity and measurement intact.
  # Test whether harmless changes in reduction order separate the
  # nearly equal probabilities in different ways.
  orders <- list(original=seq_along(y),printed=match(tied$gene,x$gene),
                 alphabetic=order(x$gene),reversed=rev(seq_along(y)))
  for (ordering in names(orders)) {
    use <- orders[[ordering]]
    data <- x$measurements[use,,drop=FALSE]
    data$target <- y[use]
    fit <- glm(target~.,family=binomial(),data=data)
    p <- fitted(fit)
    variations[[paste(name,ordering)]] <- data.frame(model=name,ordering,
           distinct_scores=length(unique(p)),auc=auc_ranks(p,data$target),
           common_AUC=auc_ranks(reference[use],data$target))
  }
}
result <- do.call(rbind,summaries)
print(result)
orders <- do.call(rbind,variations)
print(orders)
write_precise(result,file.path(gene_out,"auc_pairs.tsv"))
write_precise(do.call(rbind,groups),file.path(gene_out,"auc_equal_inputs.tsv.gz"))
write_precise(orders,file.path(gene_out,"auc_orders.tsv"))
cat("Saved the case-control tie accounting and all eight refits in",gene_out,"\n")

# 16_external_rna/section_16n_directional_enrichment.R
# Are public RNA responders more likely to change in the same direction in Bap1?
# Unit    One coding gene in a restricted public/Bap1 test population
# Inputs  14f Bap1 measurements and 16k edgeR estimates
# Outputs 16_external_rna/stages/*/full_*_directional_enrichment.tsv, weights and draws
# From research/R in mariner_env run   Rscript 16_external_rna/section_16n_directional_enrichment.R

suppressPackageStartupMessages(library(dplyr))
source("16_external_rna/public_models.R")
source("16_external_rna/block_sampling.R")
source("14_perturbations/gene_comparisons.R")
out <- "16_external_rna/stages"
seed <- 50263L
effects <- bap1_genes() %>% filter(baseline >= 10)
panels <- c("etv1_provisional",rna_panels)
measures <- c("exon","body","introns")

# 16n.1  Hold starting expression and length distributions comparable
# Derive quintiles within each target and background population. Require
# both classes in a stratum. Each selected gene has unit weight. Together
# the background genes in the stratum receive the same total weight.
match_genes <- function(d) {
  classified <- d %>% mutate(length_bin = quantile_band(log10(length),5L)-1L,
    bap_baseline_bin = quantile_band(baseline,5L)-1L,
    external_baseline_bin = quantile_band(control_CPM,5L)-1L)
  counts <- classified %>% group_by(length_bin,bap_baseline_bin,external_baseline_bin) %>%
    summarise(n_selected = sum(external_selected),n_other = sum(!external_selected),.groups = "drop")
  common <- filter(counts,n_selected > 0,n_other > 0)
  inner_join(classified,common,by = c("length_bin","bap_baseline_bin","external_baseline_bin"),
             relationship = "many-to-one") %>%
    mutate(analysis_weight = ifelse(external_selected,1,n_selected/n_other))
}

# 16n.2  Two definitions of a response have different reference groups
# For FDR use nonsignificant genes as background. For a magnitude cutoff
# contrast large responses with |logFC| < 0.1. A missing Bap1 q value
# contributes to the denominator but does not constitute a discovery.
direction_group <- function(genes,threshold,direction) {
  signed <- if (direction == "loss") -1 else 1
  if (threshold == "external_fdr01") {
    selected <- genes$FDR < .01 & signed*genes$logFC > 0
    reference <- genes$FDR >= .01
  } else {
    selected <- signed*genes$logFC >= .585
    reference <- abs(genes$logFC) < .1
  }
  genes$external_selected <- selected
  genes %>% filter(selected | reference) %>%
    mutate(signed_bap1 = signed*bap1,
           same_bap1_significant = signed_bap1 > 0 & !is.na(q) & q < .05,
           opposite_bap1_significant = signed_bap1 < 0 & !is.na(q) & q < .05,
           analysis_weight = 1)
}
adult <- filter(effects,stage == "adult")
external <- filter(public_matrix("exon","brd4"),control_CPM >= 1)
example <- inner_join(adult,external,by = "gid",relationship = "one-to-one")
loss <- direction_group(example,"external_fdr01","loss")
matched <- match_genes(loss)
print(matched %>% group_by(external_selected) %>%
        summarise(n = n(),weighted_n = sum(analysis_weight),
                  fraction = weighted.mean(same_bap1_significant,analysis_weight),.groups = "drop"))
readr::write_tsv(matched,"16_external_rna/tables/brd4_adult_enrichment_example.tsv.gz",num_threads = 1)

# 16n.3  Estimate weighted risk and its conditional block interval
# Do not rematch on a bootstrap draw. Drop nonfinite risk ratios from
# interval calculation and retain the number of usable replicates.
risk_ratio <- function(data,stream) {
  chosen <- data$external_selected
  hits <- data$same_bap1_significant
  weight <- data$analysis_weight
  a <- weight*chosen
  b <- weight*!chosen
  risk_a <- sum(a*hits)/sum(a)
  risk_b <- sum(b*hits)/sum(b)
  draws <- block_draws(data$gid,data$block,stream,sorted = TRUE)
  sampled <- resampled_sums(cbind(a,b,a_hits = a*hits,b_hits = b*hits),draws)
  ratio <- (sampled[,"a_hits"]/sampled[,"a"])/(sampled[,"b_hits"]/sampled[,"b"])
  valid <- is.finite(ratio)
  ci <- if (any(valid)) interval95(ratio[valid]) else c(NA_real_,NA_real_)
  large <- data$signed_bap1[chosen]
  values <- data.frame(n_selected = sum(chosen),n_background = sum(!chosen),
    n_selected_same_sig = sum(hits[chosen]),n_background_same_sig = sum(hits[!chosen]),
    n_selected_opposite_sig = sum(data$opposite_bap1_significant[chosen]),
    n_background_opposite_sig = sum(data$opposite_bap1_significant[!chosen]),
    n_selected_concordant_large = sum(large >= .25),n_selected_opposite_large = sum(large <= -.25),
    n_selected_nearzero = sum(abs(large) < .1),selected_weight_sum = sum(a),background_weight_sum = sum(b),
    risk_selected = risk_a,risk_background = risk_b,risk_ratio = if (risk_b > 0) risk_a/risk_b else NA_real_,
    ci_low = ci[1],ci_high = ci[2])
  list(summary = values,record = data.frame(draws$record,finite_draws = sum(valid)))
}

# 16n.4  Repeat the same question within each measurement and stage
compare_directions <- function(genes,age,panel,stream) {
  estimates <- records <- weights <- list()
  for (long in c(FALSE,TRUE)) {
    full <- filter(genes,!long | length >= 100000L)
    for (threshold in c("external_fdr01","external_abs0.585")) for (direction in c("loss","gain")) {
      data <- direction_group(full,threshold,direction)
      if (min(sum(data$external_selected),sum(!data$external_selected)) < 5L) next
      groups <- list(unmatched = data,matched_baseline_length = match_genes(data))
      for (comparison in names(groups)) {
        subset <- groups[[comparison]]
        if (!nrow(subset)) next
        result <- risk_ratio(subset,stream)
        header <- data.frame(stage = age,panel,long_only = long,threshold,direction,comparison)
        estimates[[length(estimates)+1L]] <- data.frame(header,result$summary)
        records[[length(records)+1L]] <- data.frame(header,result$record)
        if (comparison == "matched_baseline_length") {
          label <- paste(age,panel,long,threshold,direction,sep = "/")
          weights[[label]] <- select(subset,gid,external_selected,analysis_weight,length_bin,bap_baseline_bin,
                                     external_baseline_bin,n_selected,n_other)
        }
      }
    }
  }
  list(estimates = bind_rows(estimates),records = bind_rows(records),weights = weights)
}
for (stage in c("implementation_check","fans_provisional","fans_confirmed","TRAP_KD")) {
  for (measure in if (stage == "TRAP_KD") "exon" else measures) {
    tables <- public_tables(stage,measure)
    # Only the four-library implementation trial called all three measures
    # within one process. Its second and third measurements continue the
    # stream. Each subsequent study fit started its own process.
    if (stage != "implementation_check" || measure == "exon") stream <- pcg64(seed)
    results <- list()
    for (age in rna_ages) {
      population <- filter(effects,stage == age)
      for (panel in intersect(names(tables),panels)) {
        external <- select(tables[[panel]],gid,logFC,FDR,control_CPM)
        genes <- inner_join(population,external,by = "gid",relationship = "one-to-one") %>%
          filter(control_CPM >= 1)
        results[[length(results)+1L]] <- compare_directions(genes,age,panel,stream)
      }
    }
    prefix <- file.path(out,stage,paste0("full_",measure,"_directional_enrichment"))
    estimates <- bind_rows(lapply(results,"[[","estimates"))
    readr::write_tsv(estimates,paste0(prefix,".tsv"),na = "")
    readr::write_tsv(bind_rows(lapply(results,"[[","records")),paste0(prefix,"_draws.tsv"))
    saveRDS(do.call(c,lapply(results,"[[","weights")),paste0(prefix,"_weights.rds"))
    cat(format(Sys.time(),tz = "UTC"),stage,measure,nrow(estimates),"comparisons\n")
  }
}

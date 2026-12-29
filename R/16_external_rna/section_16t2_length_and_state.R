# 16_external_rna/section_16t2_length_and_state.R
# Does a gene-length difference persist after matching expression and normal state?
# Unit    A long or short gene within a supported stratum, then a Bap1 library
# Inputs  16t FANS coverage effects, 14f Bap1 changes, 15c state, 10d/e RNA
# Outputs 16_external_rna/tables/coverage_length_matched_* and coverage_gradient_bap1_expression_models.tsv
# From research/R in cleave run   Rscript 16_external_rna/section_16t2_length_and_state.R

suppressPackageStartupMessages(library(dplyr))
source("16_external_rna/public_models.R")
source("16_external_rna/gene_adjustment.R")
out <- "16_external_rna/tables"
coverage <- data.table::fread(file.path(out,"coverage_common_fans_effects.tsv.gz"),data.table = FALSE,nThread = 1)
effects <- filter(bap1_genes(),baseline >= 10)
reference <- normal_genes()
starts <- c("etv1_ctrl_exon_union","top1_2b_ctrl_exon_union")
terms <- unlist(lapply(c("exon_union","intron_only","full_body"),function(name) {
  paste0(c("etv1","top1_2b"),"_lfc_",name,"_pc1_median_centered")
}))
ends <- c("etv1_ctrl_body5p_intronic","etv1_ctrl_body3p_intronic",
          "top1_2b_ctrl_body5p_intronic","top1_2b_ctrl_body3p_intronic")
slopes <- c("etv1_intronic_gradient_pc0","top1_2b_intronic_gradient_pc0",terms[5:6])
write_tsv <- function(x,name) {
  path <- file.path(out,paste0("coverage_",name))
  readr::write_tsv(x,path,na = "",num_threads = 1)
  cat(path,nrow(x),"rows\n")
}

# 16t2.1  Define strata before separating long and short genes
# Quartiles of all three baseline measures control for expression. The
# additional strata use normal developmental change and granule specificity
# appropriate to the lab age. A missing state cannot form a matching cell.
match_strata <- function(data,age,method) {
  bins <- data.frame(bap1_bin = quantile_band(data$baseline,4L),
                     etv1_bin = quantile_band(data$etv1_ctrl_exon_union,4L),
                     top_bin = quantile_band(data$top1_2b_ctrl_exon_union,4L))
  if (method == "expression_and_state") {
    adult <- startsWith(age,"adult")
    spec <- if (adult) data$adult_GC_defined_specificity else data$P14_all_GC_specificity
    trend <- if (adult) data$adult_vs_P14_defined_logFC else data$P14_defined_vs_diff2_logFC
    bins$spec_bin <- quantile_band(spec,3L)
    bins$normal_bin <- quantile_band(trend,3L)
  }
  interaction(bins,lex.order = TRUE,drop = TRUE)
}

# Each stratum receives its smaller group size. The long and short group
# means thus have identical stratum weights. Retain all matched IDs.
matched_effects <- function(data,cell,minimum,lab) {
  d <- data %>% mutate(stratum = cell,long = length >= minimum,short = length < 25000L) %>%
    filter(!is.na(stratum),long | short) %>% group_by(stratum) %>%
    mutate(n_long = sum(long),n_short = sum(short),support = pmin(n_long,n_short)) %>%
    filter(support > 0) %>% ungroup()
  if (!nrow(d)) return(NULL)
  support <- sum(d$support[!duplicated(d$stratum)])
  weights <- ifelse(d$long,d$support/d$n_long,-d$support/d$n_short)/support
  stopifnot(abs(sum(weights[d$long])-1) < 1e-12,abs(sum(weights[d$short])+1) < 1e-12)
  effects <- crossprod(weights,as.matrix(d[c("bap1",terms)]))
  expression <- log2(lab$counts[d$gid, ,drop = FALSE]+1)
  scores <- drop(crossprod(expression,weights))
  list(genes = data.frame(gid = d$gid,stratum = as.character(d$stratum),long = d$long,weights),
       n = data.frame(n_long = sum(d$long),n_short = sum(d$short),common_weight = support),
       contrasts = as.data.frame(effects),model = library_effect(scores,lab$metadata),
       scores = data.frame(sample = names(scores),score = unname(scores)))
}

# 16t2.2  Fit biological library scores separately from gene comparisons
# Bap1 scores compare long minus short mean log RNA in each sample. The
# external tracks have no replicate-level uncertainty at this step.
estimates <- models <- gene_sets <- samples <- gradient_models <- list()
for (age in rna_ages) {
  lab <- rna_libraries(age)
  b <- filter(effects,stage == age) %>% select(gid,bap1,baseline)
  data <- coverage %>% inner_join(b,by = "gid",relationship = "one-to-one") %>%
    inner_join(reference,by = "gid",relationship = "one-to-one")
  eligible <- filter(data,gid %in% rownames(lab$counts),if_all(all_of(starts),~.x >= 1),
                     if_all(all_of(terms),is.finite))
  for (clean in c(FALSE,TRUE)) {
    population <- filter(eligible,!clean | !overlap_other_gene)
    for (method in c("expression","expression_and_state")) {
      cells <- match_strata(population,age,method)
      for (minimum in c(100000,300000)) {
        result <- matched_effects(population,cells,minimum,lab)
        if (is.null(result)) next
        header <- data.frame(stage = age,matching = method,long_min = minimum,exclude_overlaps = clean)
        key <- paste(age,method,minimum,clean)
        estimates[[key]] <- data.frame(header,result$n,result$contrasts)
        models[[key]] <- data.frame(header,result$n,result$model)
        gene_sets[[key]] <- data.frame(header,result$genes)
        samples[[key]] <- data.frame(header,result$scores)
      }
    }
  }

  # 16t2.3  Can a position effect predict Bap1 RNA after total RNA?
  # All four external terms enter together, even for the historical model
  # labeled raw_single. Report their pairwise correlations separately.
  for (threshold in c(1,5)) for (clean in c(FALSE,TRUE)) {
    d <- filter(data,length >= 100000L,if_all(all_of(ends),~.x >= threshold),
                !clean | !overlap_other_gene,
                if_all(all_of(c(slopes,normal_terms,specificity_terms)),is.finite))
    base <- baseline_design(d,ends)
    changes <- as.matrix(d[slopes])
    design <- list(raw_single = cbind(const = 1,changes),baseline_length = cbind(base,changes),
        plus_normal_specificity = cbind(base,as.matrix(d[c(normal_terms,specificity_terms)]),changes))
    for (name in names(design)) {
      fit <- block_lm(d$bap1,design[[name]],d$block)
      coefficients <- fit$terms[slopes, ]
      gradient_models[[length(gradient_models)+1L]] <- data.frame(stage = age,min_signal = threshold,
        exclude_overlaps = clean,n = nrow(d),model = name,term = slopes,beta = coefficients$estimate,
        ci_low = coefficients$low,ci_high = coefficients$high,pairwise_pearson = as.numeric(cor(d$bap1,changes)),
        pairwise_spearman = as.numeric(cor(d$bap1,changes,method = "spearman")),r2 = fit$r2)
    }
  }
}
print(bind_rows(models) %>% filter(!exclude_overlaps,long_min == 100000))
write_tsv(bind_rows(estimates),"length_matched_contrasts.tsv")
write_tsv(bind_rows(models),"length_matched_bap1_library_models.tsv")
write_tsv(bind_rows(gene_sets),"length_matched_gene_weights.tsv.gz")
write_tsv(bind_rows(samples),"length_matched_samples.tsv")
write_tsv(bind_rows(gradient_models),"gradient_bap1_expression_models.tsv")

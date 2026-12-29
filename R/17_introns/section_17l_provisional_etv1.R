# 17_introns/section_17l_provisional_etv1.R
# Was the early Etv1 association sensitive to pooling and nominal blocking?
# Unit    A common gene or one RNA library in the first six-plus-six comparison
# Inputs  14f Bap1, 15c state, 16h pooled Etv1 vs control 1 and 16k models
# Outputs 16_external_rna/stages/fans_provisional/provisional_etv1_*
# From research/R in mariner_env run   Rscript 17_introns/section_17l_provisional_etv1.R

suppressPackageStartupMessages(library(dplyr))
source("16_external_rna/public_models.R")
source("16_external_rna/gene_adjustment.R")
source("16_external_rna/block_sampling.R")
source("17_introns/public_windows.R")
out <- "16_external_rna/stages/fans_provisional"
panel <- "etv1_provisional"
members <- read.delim(file.path(out,"public_contrast_membership.tsv"))
group <- sample_groups(members,panel)
pooled <- data.table::fread("16_external_rna/tables/coverage_etv1_vs_ctrl_1.tsv.gz",nThread = 1,data.table = FALSE)
selected <- unique(read.delim("14_perturbations/tables/published_gene_sets_verified.tsv")$gid)
definitions <- c(exon = "exon_union",body = "full_body",introns = "intron_only")
response_names <- c("raw","pooled","nominal_block")
effects <- filter(bap1_genes(),baseline >= 10)
normal <- normal_genes()
lab <- lapply(setNames(rna_ages,rna_ages),rna_libraries)
stream <- pcg64(2886L)

# 17l.1  Three external estimates, two paired comparisons
# Compare the count LRT logFC with a log coverage ratio and then test the
# change from adding replicate-number indicators. Every contrast in a model
# reuses the same 1,000 block samples.
compare_three <- function(d) {
  draws <- block_draws(d$gid,d$block,stream)
  point <- vapply(response_names,function(name) cor(d$bap1,d[[name]]),numeric(1))
  boot <- vapply(response_names,function(name) correlation_draws(d$bap1,d[[name]],draws)$r,numeric(1000L))
  result <- lapply(response_names,function(name) {
    interval <- interval95(boot[,name])
    data.frame(effect = name,n = nrow(d),pearson = unname(point[name]),lo = interval[1],hi = interval[2],
               spearman = cor(d$bap1,d[[name]],method = "spearman"))
  })
  for (pair in list(c("raw","pooled"),c("nominal_block","raw"))) {
    interval <- interval95(boot[,pair[1]]-boot[,pair[2]])
    result[[length(result)+1L]] <- data.frame(effect = paste(pair,collapse = "_minus_"),n = nrow(d),
      pearson = unname(point[pair[1]]-point[pair[2]]),lo = interval[1],hi = interval[2])
  }
  list(estimates = bind_rows(result),draws = draws$record)
}
estimates <- draws <- scores <- weights <- sets <- list()
for (measure in names(definitions)) {
  feature <- definitions[[measure]]
  count <- public_matrix(measure,panel) %>% transmute(gid,raw = logFC,raw_start = control_CPM)
  tracks <- pooled %>% transmute(gid = gene_id_unversioned,pooled_start = .data[[paste0("ctrl_",feature)]],
             pooled = .data[[paste0("lfc_",feature,"_pc1_median_centered")]])
  blocked <- public_matrix(paste0(measure,"_nominal_block"),panel) %>% transmute(gid,nominal_block = logFC)
  external <- count %>% inner_join(tracks,by = "gid",relationship = "one-to-one") %>%
    inner_join(blocked,by = "gid",relationship = "one-to-one")
  log_cpm <- public_matrix(measure,panel,"logCPM")

  # 17l.2  Require both count and pooled starting signals above one
  # The all-genes, outside-panel and long-gene populations get distinct
  # strata and coefficients. Compare residuals after the same projection.
  for (age in rna_ages) {
    common <- filter(effects,stage == age) %>%
      inner_join(external,by = "gid",relationship = "one-to-one") %>%
      inner_join(normal,by = "gid",relationship = "one-to-one") %>%
      filter(raw_start >= 1,pooled_start >= 1,if_all(all_of(c(response_names,normal_terms,specificity_terms)),is.finite))
    cat(measure,age,nrow(common),"genes\n")
    sets[[length(sets)+1L]] <- data.frame(common,measure)
    populations <- list(all = common,outside_selected = filter(common,!gid %in% selected),
                        ">=100kb" = filter(common,length >= 100000L))
    for (population in names(populations)) {
      d <- populations[[population]]
      base <- baseline_design(d,c("raw_start","pooled_start"))
      design <- cbind(base,as.matrix(d[c(normal_terms,specificity_terms)]))
      terms <- c("bap1",response_names)
      models <- list(unadjusted = d,baseline_length = adjust_changes(d,terms,base),
                     normal_specificity = adjust_changes(d,terms,design))
      for (model in names(models)) {
        values <- models[[model]]
        result <- compare_three(values)
        header <- data.frame(stage = age,measure,population,model)
        estimates[[length(estimates)+1L]] <- data.frame(header,result$estimates)
        draws[[length(draws)+1L]] <- data.frame(header,result$draws)
      }
      if (population != "all") next

      # 17l.3  Transfer full-model residuals between studies
      # The three external vectors are distinct weights on Bap1 libraries.
      # The reciprocal score uses the same Bap1 weights for every Etv1 run.
      residual <- models$normal_specificity
      weights[[length(weights)+1L]] <- data.frame(residual,stage = age,measure)
      expression <- lab[[age]]
      ids <- intersect(residual$gid,rownames(expression$counts))
      x <- log2(expression$counts[ids, ]+1)
      for (name in response_names) {
        weight <- response_weights(residual[[name]][match(ids,residual$gid)])
        score <- drop(crossprod(x,weight))
        scores[[length(scores)+1L]] <- data.frame(stage = age,measure,study = "Bap1",name,n = length(ids),
                                                 library_effect(score,expression$metadata))
      }
      ids <- intersect(residual$gid,rownames(log_cpm))
      weight <- response_weights(residual$bap1[match(ids,residual$gid)])
      score <- drop(crossprod(log_cpm[ids, ],weight))
      scores[[length(scores)+1L]] <- data.frame(stage = age,measure,study = "Etv1",name = "Bap1_residual",
                                               n = length(ids),external_effect(score,group))
    }
  }
}
save <- function(rows,type,large = FALSE) {
  path <- file.path(out,paste0("provisional_etv1_",type,"_with_nominal_block",if (large) ".tsv.gz" else ".tsv"))
  readr::write_tsv(bind_rows(rows),path,na = "",num_threads = 1)
  cat("Saved",path,"\n")
}
save(estimates,"common_models")
save(draws,"block_draws")
save(scores,"library_scores")
save(weights,"residual_weights",TRUE)
save(sets,"common_genes",TRUE)

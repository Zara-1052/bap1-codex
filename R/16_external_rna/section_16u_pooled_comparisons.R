# 16_external_rna/section_16u_pooled_comparisons.R
# Does the pooled Brd4 association persist on the same genes as FANS and normal TRAP?
# Unit    A common gene or an individual Bap1 library scored against a fixed gene vector
# Inputs  16t and 16h pooled comparisons, 14f Bap1 effects, 15c state and 10d/e expression
# Outputs 16_external_rna/tables/coverage_cross_assay_{common,bap1*,complete_case*}
# From research/R in mariner_env run   Rscript 16_external_rna/section_16u_pooled_comparisons.R

suppressPackageStartupMessages(library(dplyr))
source("16_external_rna/public_models.R")
source("16_external_rna/gene_adjustment.R")
source("16_external_rna/block_sampling.R")
out <- "16_external_rna/tables"
starts <- c("etv1_ctrl_exon_union","top1_2b_ctrl_exon_union","brd4_baseline","normalTRAP_baseline")
panels <- c("etv1_exon","top1_2b_exon","brd4_exon","normalTRAP_exon")
state <- c(normal_terms,specificity_terms)
pairs <- list(c("brd4_exon","etv1_exon"),c("etv1_exon","top1_2b_exon"),c("brd4_exon","normalTRAP_exon"))
seed <- 67291L
read_coverage <- function(name) {
  data.table::fread(file.path(out,paste0("coverage_",name,".tsv.gz")),nThread = 1,data.table = FALSE)
}
write_coverage <- function(data,name) {
  file <- file.path(out,paste0("coverage_cross_assay_",name))
  readr::write_tsv(data,file,na = "",num_threads = 1)
  cat(file,nrow(data),"rows\n")
}

# 16u.1  Merge by stable ID before applying any expression thresholds
# The common table also supplies normal pooled TRAP measurements for the
# individual-count sensitivity in 16q. The latter changes its own gene set.
common <- read_coverage("common_fans_effects") %>%
  rename(etv1_exon = etv1_lfc_exon_union_pc1_median_centered,
         top1_2b_exon = top1_2b_lfc_exon_union_pc1_median_centered,
         control_set_diff_exon = control_set_diff_lfc_exon_union_pc1_median_centered)
contrasts <- c(brd4 = "brd4_vs_trap_ctrl",normalTRAP = "trap_normal_d8_vs_d4")
for (name in names(contrasts)) {
  x <- read_coverage(contrasts[[name]]) %>%
    transmute(gid = gene_id_unversioned,baseline = ctrl_exon_union,
              exon = lfc_exon_union_pc1_median_centered,body = lfc_full_body_pc1_median_centered) %>%
    rename_with(~paste0(name,"_",.x),-gid)
  common <- inner_join(common,x,by = "gid",relationship = "one-to-one")
}
write_coverage(common,"common.tsv.gz")
effects <- filter(bap1_genes(),baseline >= 10)
reference <- normal_genes()

# 16u.2  Compare all four exon ratios, then paired differences
# Normal TRAP can enter either as a predictor of interest or as a nuisance
# covariate. A direct difference compares two correlations on identical rows.
compare_coverage <- function(data,fields,contrasts,stream) {
  coefficients <- bind_rows(lapply(fields,function(name) {
    data.frame(panel = name,n = nrow(data),pearson = cor(data$bap1,data[[name]]),
               spearman = cor(data$bap1,data[[name]],method = "spearman"))
  }))
  paired <- records <- list()
  for (pair in contrasts) {
    a <- data[[pair[1]]]
    b <- data[[pair[2]]]
    difference <- correlation_difference(data,data$bap1,a,b,stream)
    label <- paste(pair,collapse = "_minus_")
    paired[[label]] <- data.frame(panel = label,n = nrow(data),pearson = cor(data$bap1,a)-cor(data$bap1,b),
                                  ci_low = difference$interval[1],ci_high = difference$interval[2])
    records[[label]] <- data.frame(panel = label,difference$record)
  }
  list(estimates = bind_rows(coefficients,bind_rows(paired)),draws = bind_rows(records))
}

# 16u.3  Project external response weights onto individual Bap1 libraries
# Center each panel and divide by its total absolute weight. The same lab
# animals contribute to both scores in a direct difference.
score_coverage <- function(residual,fields,contrasts,lab) {
  ids <- intersect(residual$gid,rownames(lab$counts))
  rows <- match(ids,residual$gid)
  expression <- log2(lab$counts[ids, ,drop = FALSE]+1)
  scores <- lapply(setNames(fields,fields),function(key) {
    drop(crossprod(expression,response_weights(residual[[key]][rows])))
  })
  for (pair in contrasts) scores[[paste(pair,collapse = "_minus_")]] <- scores[[pair[1]]]-scores[[pair[2]]]
  estimates <- bind_rows(lapply(names(scores),function(label) {
    data.frame(panel = label,n_genes = length(ids),library_effect(scores[[label]],lab$metadata))
  }))
  individual <- bind_rows(lapply(names(scores),function(label) {
    data.frame(panel = label,sample = names(scores[[label]]),score = unname(scores[[label]]))
  }))
  list(models = estimates,individual = individual)
}

# 16u.4  Keep the original unadjusted population and the complete-case version
# separate. Their difference measures the contribution of missing reference
# data, independently of whether the reference terms enter the regression.
stream <- pcg64(seed)
complete_stream <- pcg64(seed)
comparisons <- scores <- individuals <- complete_cases <- draws <- list()
for (age in rna_ages) {
  lab <- rna_libraries(age)
  b <- filter(effects,stage == age) %>% select(gid,bap1,baseline)
  data <- common %>% inner_join(b,by = "gid",relationship = "one-to-one") %>%
    inner_join(reference,by = "gid",relationship = "one-to-one")
  for (threshold in c(1,5)) for (clean in c(FALSE,TRUE)) for (long in c(FALSE,TRUE)) {
    available <- data %>% filter(if_all(all_of(starts),~.x >= threshold),
       !clean | !overlap_other_gene,!long | length >= 100000L,if_all(all_of(panels),is.finite))
    complete <- filter(available,if_all(all_of(state),is.finite))
    main <- threshold == 1 && !clean && !long
    if (main) {
      fixed <- compare_coverage(complete,panels,pairs[1:2],complete_stream)
      complete_cases[[age]] <- data.frame(stage = age,fixed$estimates)
      draws[[length(draws)+1L]] <- data.frame(stage = age,model = "complete_case_unadjusted",fixed$draws)
      cat(age,nrow(available),"measured,",nrow(complete),"with complete normal reference\n")
    }
    for (model in c("unadjusted","partial_normal_and_specificity","partial_plus_trap_development")) {
      use_normal <- model == "partial_plus_trap_development"
      if (use_normal && !main) next
      fields <- if (use_normal) panels[1:3] else panels
      contrasts <- if (use_normal) pairs[1:2] else pairs
      if (model == "unadjusted") values <- available else {
        adjust <- c(state,if (use_normal) "normalTRAP_exon")
        design <- cbind(baseline_design(complete,starts),as.matrix(complete[adjust]))
        values <- adjust_changes(complete,c("bap1",fields),design)
      }
      result <- compare_coverage(values,fields,contrasts,stream)
      header <- data.frame(stage = age,min_signal = threshold,exclude_overlaps = clean,long_only = long,model)
      comparisons[[length(comparisons)+1L]] <- data.frame(header,result$estimates)
      draws[[length(draws)+1L]] <- data.frame(header,result$draws)
      if (main && model != "unadjusted") {
        tested <- score_coverage(values,fields,contrasts,lab)
        scores[[length(scores)+1L]] <- data.frame(stage = age,model,tested$models)
        individuals[[length(individuals)+1L]] <- data.frame(stage = age,model,tested$individual)
      }
    }
  }
}
write_coverage(bind_rows(comparisons),"bap1_correlations.tsv")
write_coverage(bind_rows(scores),"bap1_library_signatures.tsv")
write_coverage(bind_rows(individuals),"individual_scores.tsv")
write_coverage(bind_rows(complete_cases),"complete_case_unadjusted.tsv")
write_coverage(bind_rows(draws),"block_draws.tsv")

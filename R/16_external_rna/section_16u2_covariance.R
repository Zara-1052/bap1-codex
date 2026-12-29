# 16_external_rna/section_16u2_covariance.R
# Do a few selected or extreme genes drive the pooled RNA association?
# Unit    A common gene after adjustment for normal RNA and starting abundance
# Inputs  16u shared genes, 14b verified Table 3 panels, 14f Bap1 and 15c state
# Outputs 16_external_rna/tables/coverage_cross_assay_{robustness,covariance_contributions,
#         effect_deciles,heldout_prediction} and per-gene contributions
# From research/R in mariner_env run   Rscript 16_external_rna/section_16u2_covariance.R

suppressPackageStartupMessages(library(dplyr))
source("16_external_rna/public_models.R")
source("16_external_rna/gene_adjustment.R")
source("16_external_rna/block_sampling.R")
out <- "16_external_rna/tables"
common <- data.table::fread(file.path(out,"coverage_cross_assay_common.tsv.gz"),nThread = 1,data.table = FALSE)
starts <- c("etv1_ctrl_exon_union","top1_2b_ctrl_exon_union","brd4_baseline","normalTRAP_baseline")
panels <- c("etv1_exon","top1_2b_exon","brd4_exon")
state <- c(normal_terms,specificity_terms,"normalTRAP_exon")
pairs <- list(c("brd4_exon","etv1_exon"),c("etv1_exon","top1_2b_exon"))
stream <- pcg64(67291L)
effects <- filter(bap1_genes(),baseline >= 10)
reference <- normal_genes()
published <- read.delim("14_perturbations/tables/published_gene_sets_verified.tsv") %>%
  filter(panel_type == "supplement_table3")
members <- split(published$gid,paste0(published$panel,"_exon"))
selected <- unique(unlist(members,use.names = FALSE))
design_for <- function(data) cbind(baseline_design(data,starts),as.matrix(data[state]))
winsorize <- function(x) pmin(pmax(x,quantile(x,.01)),quantile(x,.99))

# 16u2.1  Separate large estimates from statistically supported effects
# Non-significant includes genes with no reported q. Selection here is
# restricted to the source table. It excludes the contact-figure lists.
associations <- draws <- contributions <- deciles <- predictions <- details <- list()
for (age in rna_ages) {
  b <- filter(effects,stage == age) %>% select(gid,bap1,q,baseline)
  full <- common %>% inner_join(b,by = "gid",relationship = "one-to-one") %>%
    inner_join(reference,by = "gid",relationship = "one-to-one") %>%
    filter(if_all(all_of(starts),~.x >= 1),if_all(all_of(c(state,panels)),is.finite))
  samples <- list(all = full,outside_all_published_selected = filter(full,!gid %in% selected),
                  outside_bap1_large = filter(full,abs(bap1) < .5),
                  outside_bap1_significant = filter(full,is.na(q) | q >= .05))
  for (label in names(samples)) {
    genes <- samples[[label]]
    values <- adjust_changes(genes,c("bap1",panels),design_for(genes))
    for (panel in panels) {
      x <- values$bap1
      y <- values[[panel]]
      associations[[length(associations)+1L]] <- data.frame(stage = age,subset = label,panel,n = nrow(values),
        pearson = cor(x,y),spearman = cor(x,y,method = "spearman"),winsorized_pearson = cor(winsorize(x),winsorize(y)))
    }
    for (pair in pairs) {
      a <- values[[pair[1]]]
      b <- values[[pair[2]]]
      interval <- correlation_difference(values,values$bap1,a,b,stream)
      header <- data.frame(stage = age,subset = label,panel = paste(pair,collapse = "_minus_"))
      associations[[length(associations)+1L]] <- data.frame(header,n = nrow(values),
        pearson = cor(values$bap1,a)-cor(values$bap1,b),ci_low = interval$interval[1],ci_high = interval$interval[2])
      draws[[length(draws)+1L]] <- data.frame(header,interval$record)
    }
  }

  # 16u2.2  Keep signed covariance contributions
  # Use the full eligible N as denominator for each component so they add
  # to the total. Contributions to a small net sum may have opposite signs.
  design <- design_for(full)
  residual <- adjust_changes(full,c("bap1",panels),design)
  for (panel in panels) {
    products <- residual$bap1*residual[[panel]]
    total <- sum(products)
    printed <- full$gid %in% members[[panel]]
    groups <- list(published_selected = printed,published_not_selected = !printed,
                   large_Bap1_effect = abs(full$bap1) >= .5,small_Bap1_effect = abs(full$bap1) < .5)
    for (group in names(groups)) {
      value <- sum(products[groups[[group]]])
      contributions[[length(contributions)+1L]] <- data.frame(stage = age,panel,set = group,n = sum(groups[[group]]),
        covariance_contribution = value/nrow(full),total_covariance = total/nrow(full),
        fraction_net_covariance = if (total != 0) value/total else NA_real_)
    }

    # 16u2.3  Follow the response across deciles of external residual change
    d <- data.frame(stage = age,panel,gid = full$gid,printed,products,bap1 = full$bap1,q = full$q,
                    external = residual[[panel]],response = residual$bap1,
                    decile = quantile_band(residual[[panel]])-1L)
    details[[length(details)+1L]] <- d
    deciles[[length(deciles)+1L]] <- d %>% group_by(stage,panel,decile) %>%
      summarise(n = n(),external_residual_mean = mean(external),Bap1_residual_mean = mean(response),
          mean_Bap1_lfc = mean(bap1),median_Bap1_lfc = median(bap1),
          n_Bap1_downlarge = sum(bap1 <= -.25),n_Bap1_uplarge = sum(bap1 >= .25),
          n_Bap1_down_q05 = sum(bap1 < 0 & q < .05,na.rm = TRUE),
          n_Bap1_up_q05 = sum(bap1 > 0 & q < .05,na.rm = TRUE),.groups = "drop")
  }

  # 16u2.4  Test predictive contribution on chromosomes omitted from the fit
  models <- list(baseline_normal_specificity = design)
  for (panel in panels) models[[panel]] <- cbind(design,as.matrix(full[panel]))
  models$all_perturbations <- cbind(design,as.matrix(full[panels]))
  for (name in names(models)) {
    result <- predict_chromosomes(models[[name]],full$bap1,full$chrom)
    predictions[[length(predictions)+1L]] <- data.frame(stage = age,model = name,n = nrow(full),
                                                 heldout_r2 = result$r2,heldout_pearson = result$pearson)
  }
}
write_coverage <- function(rows,name) {
  d <- bind_rows(rows)
  path <- file.path(out,paste0("coverage_cross_assay_",name))
  readr::write_tsv(d,path,na = "",num_threads = 1)
  cat(path,nrow(d),"rows\n")
}
print(filter(bind_rows(associations),stage == "adult",subset == "outside_all_published_selected"))
write_coverage(associations,"robustness.tsv")
write_coverage(contributions,"covariance_contributions.tsv")
write_coverage(deciles,"effect_deciles.tsv")
write_coverage(predictions,"heldout_prediction.tsv")
write_coverage(details,"gene_contributions.tsv.gz")
write_coverage(draws,"robustness_draws.tsv")

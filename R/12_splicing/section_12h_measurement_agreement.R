# 12_splicing/section_12h_measurement_agreement.R
# Are candidate directions and genome-wide estimates stable across RNA methods?
# Unit    One gene per label and source, with a distinct stable-ID comparison
# Inputs  10d-e estimates and 11a,b,e releases, fixed TET regulator panel
# Outputs 12_splicing/tables/{all_candidate_quantifications,tet_regulator_candidate_effects,
#         gene_quantification_agreement}.tsv
# From research/R in cleave run   Rscript 12_splicing/section_12h_measurement_agreement.R

suppressPackageStartupMessages(library(dplyr))
rna <- "10_rna/tables"
historical <- "11_workbooks/tables"
out <- "12_splicing/tables"
regulators <- read.delim("../investigations/rna/tables/tet_regulator_candidates.tsv")
targets <- read.delim(file.path(rna,"candidate_gene_list.tsv"))$gene_symbol
gene_map <- read.delim(file.path(historical,"workbook_gene_label_annotation_updated_symbols.tsv"))
# Source names retain the public library subset or model for traceability.
sources <- c(adult = "adult_workbook",adult_te = "adult_te",
  adult_te_age_sex_adjusted = "adult_te_adjusted",p12_tads = "early_workbook",
  p12_early_modality = "early_alternate",
  p12_tads_sex_age_provisional_match_released_subset = "early_workbook_adjusted",
  salmon_p12_original_only_unadjusted = "early_salmon_original_only",
  salmon_p12_original_only_adjusted = "early_salmon_original_only_adjusted",
  salmon_p12_no_largest_adjusted = "early_salmon_no_largest_adjusted",
  salmon_p12_unadjusted = "early_salmon",salmon_p12_adjusted = "early_salmon_adjusted",
  salmon_adult_unadjusted = "adult_salmon",salmon_adult_adjusted = "adult_salmon_adjusted",
  salmon_joint_unadjusted_genotype_age_interaction = "salmon_interaction",
  salmon_joint_adjusted_genotype_age_interaction = "salmon_interaction_adjusted",
  salmon_joint_adjusted_common_genotype = "salmon_common_genotype_adjusted")
write_tsv <- function(x,label) {
  readr::write_tsv(x,file.path(out,paste0(label,".tsv")),na = "",num_threads = 1)
  cat(label,nrow(x),"rows\n")
}

# 12h.1  Keep conventional names separate from stable-ID matching
# Conventional names recover the predefined candidate panels. Stable gene
# IDs support a common set for genome-wide agreement. Exclude both copies
# of a duplicate from a one-to-one match, never an arbitrary first row.
read_estimates <- function(name) {
  dir <- if (startsWith(name,"salmon") || startsWith(name,"adult_te")) rna else historical
  suffix <- if (startsWith(name,"salmon_joint")) ".tsv" else "_genes.tsv"
  x <- data.table::fread(file.path(dir,paste0(name,suffix)), sep = "\t", quote = "",
                         na.strings = "NA", data.table = FALSE, nThread = 1)
  if (!"gene_id" %in% names(x)) {
    x$gene_id <- gene_map$vM10_gene_id[match(x$gene_symbol,gene_map$original_workbook_label)]
  }
  select(x,gene_id,gene_symbol,baseMean,log2FoldChange,lfcSE,pvalue,padj,ci95_low_log2,ci95_high_log2)
}
unambiguous <- function(id) !is.na(id) & !duplicated(id) & !duplicated(id,fromLast = TRUE)
inputs <- lapply(setNames(names(sources), names(sources)),read_estimates)
by_name <- lapply(inputs,function(x) x[unambiguous(x$gene_symbol), ])
by_id <- lapply(inputs,function(x) x[unambiguous(x$gene_id), ])
names(by_id) <- unname(sources)
candidate_results <- bind_rows(lapply(names(sources), function(name) {
  data.frame(gene_symbol = targets) %>%
    left_join(select(by_name[[name]],-gene_id), by = "gene_symbol", relationship = "one-to-one") %>%
    mutate(source = sources[[name]])
}))
print(filter(candidate_results,gene_symbol == "Dnmt1") %>%
        select(source,baseMean,log2FoldChange,lfcSE,padj))
write_tsv(candidate_results,"all_candidate_quantifications")

# 12h.2  Test the fixed cofactor and recruitment list without selecting hits
# Include the alternate workbook sex-only refit. The historical comparison
# used the rounded normal 97.5th percentile indicated below.
extra <- "p12_early_modality_sex_adjusted_released_subset"
additional <- read_estimates(extra)
by_name[[extra]] <- additional[unambiguous(additional$gene_symbol), ]
regulator_sources <- c(names(sources)[1:6],extra,names(sources)[c(7:8,10:13)])
regulator_results <- bind_rows(lapply(regulator_sources,function(name) {
  regulators %>%
    left_join(select(by_name[[name]],gene_symbol,baseMean,log2FoldChange,lfcSE,pvalue,padj),
              by = "gene_symbol",relationship = "many-to-one") %>%
    mutate(ci95_low = log2FoldChange - 1.95996398454 * lfcSE,
           ci95_high = log2FoldChange + 1.95996398454 * lfcSE,source = name)
}))
write_tsv(regulator_results,"tet_regulator_candidate_effects")

# 12h.3  Compare the same uniquely mapped genes at four abundance floors
# The 0.25 rule applies to both sources. The 0.5 rule is asymmetric and
# asks how often a large change in the first source maintains its sign.
comparisons <- list(
  c("adult_workbook","adult_te"), c("adult_workbook","adult_salmon"),
  c("adult_te","adult_salmon"), c("adult_te_adjusted","adult_salmon_adjusted"),
  c("early_workbook","early_salmon"), c("early_workbook_adjusted","early_salmon_adjusted"),
  c("early_workbook_adjusted","early_salmon_original_only_adjusted"),
  c("early_alternate","early_salmon"), c("early_salmon_original_only_adjusted","early_salmon_adjusted"))
statistics <- list()
for (pair in comparisons) {
  genes <- inner_join(by_id[[pair[1]]],by_id[[pair[2]]],by = "gene_id",
                      suffix = c("_a","_b"),relationship = "one-to-one")
  for (threshold in c(0,10,50,100)) {
    available <- genes %>% filter(baseMean_a >= threshold,baseMean_b >= threshold,
                                 is.finite(log2FoldChange_a),is.finite(log2FoldChange_b))
    x <- available$log2FoldChange_a
    y <- available$log2FoldChange_b
    both <- abs(x) >= .25 & abs(y) >= .25
    first <- abs(x) >= .5
    agree <- sign(x) == sign(y)
    statistics[[length(statistics)+1L]] <- data.frame(
      source1 = pair[1],source2 = pair[2], min_baseMean_each = threshold,n_common = length(x),
      pearson = cor(x,y),spearman = cor(x,y,method = "spearman"),median_abs_effect_diff = median(abs(x-y)),
      both_abs_lfc_gt_025_n = sum(both),both_abs_lfc_gt_025_same_sign_n = sum(both & agree),
      source1_abs_lfc_gt_05_n = sum(first),source1_abs_lfc_gt_05_same_sign_n = sum(first & agree))
  }
}
agreement <- bind_rows(statistics)
print(filter(agreement,min_baseMean_each == 10) %>% select(source1,source2,n_common,pearson,spearman))
write_tsv(agreement,"gene_quantification_agreement")

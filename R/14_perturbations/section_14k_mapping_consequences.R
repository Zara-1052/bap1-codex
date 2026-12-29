# 14_perturbations/section_14k_mapping_consequences.R
# How did the transcript-parent correction change the RNA comparisons?
# Unit    Reassigned transcript, selected gene, fitted gene contrast or library score
# Inputs  Historical, verified, strict and parent-ID branches from 14b–d and 14h
# Outputs 14_perturbations/tables/mapping_* comparison and decision tables
# From research/R in cleave run   Rscript 14_perturbations/section_14k_mapping_consequences.R

suppressPackageStartupMessages(library(dplyr))
out <- "14_perturbations/tables"
variants <- c(historical = "", parent_id = "_parent_id", verified = "_verified", strict = "_strict")
read_data <- function(name) read.delim(file.path(out,name),quote = "",na.strings = c("NA",""))
write_tsv <- function(x,label) {
  readr::write_tsv(x,file.path(out,paste0("mapping_",label,".tsv")),na = "",num_threads = 1)
  cat(label,nrow(x),"rows\n")
}
read_versions <- function(name) {
  bind_rows(lapply(variants,function(suffix) read_data(paste0(name,suffix,".tsv"))),.id = "version")
}

# 14k.1  Locate the first affected records
# In the parent sensitivity, 'changed_parent' still refers to the preceding
# containment audit. Calculate a fresh indicator for the actual assignment
# and preserve both readings. The model uses verified_gid, not this flag.
source <- read_data("published_transcript_crosswalk_parent_id.tsv.gz")
flags <- source %>%
  transmute(panel,tx,name,source_row,original_gid,verified_gid,
            archived_flag = changed_parent,
            refreshed_flag = coalesce(original_gid,"missing") != coalesce(verified_gid,"missing"))
stale <- filter(flags, archived_flag != refreshed_flag)
print(stale)
write_tsv(flags,"parent_flag_audit")
refreshed <- source
refreshed$changed_parent <- flags$refreshed_flag
stopifnot(identical(source$verified_gid,refreshed$verified_gid),
          identical(source$direction,refreshed$direction),identical(source$effect,refreshed$effect))
readr::write_tsv(refreshed,file.path(out,"published_transcript_crosswalk_parent_id_refreshed.tsv.gz"),
                 na = "",num_threads = 1)
cat(nrow(stale),"annotation flags updated and no ID or effect changes\n")
membership <- read_versions("published_gene_sets")
reference <- membership %>% filter(version == "historical") %>%
  select(panel,gid,original_direction = direction,original_effect = published_effect,original_n = n_transcripts)
changed <- bind_rows(lapply(names(variants)[-1],function(label) {
  membership %>% filter(version == label) %>%
    select(panel,gid,direction,published_effect,n_transcripts) %>%
    full_join(reference,by = c("panel","gid"),relationship = "one-to-one") %>%
    mutate(version = label,status = case_when(is.na(original_direction) ~ "added",
      is.na(direction) ~ "removed",direction != original_direction ~ "new direction",
      n_transcripts != original_n ~ "new multiplicity",
      is.na(published_effect) != is.na(original_effect) ~ "new effect availability",
      published_effect != original_effect ~ "new median",TRUE ~ "same")) %>% filter(status != "same")
}))
print(count(changed,version,panel,status))
write_tsv(changed,"membership_changes")

# 14k.2  Compare coefficients on their own scales
# Positive signed estimates in the loss panels correspond to a decrease.
# The library scores retain the original mutant minus control direction.
compare_estimates <- function(d,keys) {
  original <- d[d$version == "historical",c(keys,"estimate","low","high","n")]
  names(original)[match(c("estimate","low","high","n"),names(original))] <-
    c("original","original_low","original_high","original_n")
  d %>% filter(version != "historical") %>%
    left_join(original,by = keys, relationship = "many-to-one") %>%
    mutate(change = estimate-original,changed_sign = sign(estimate) != sign(original),
           changed_interval_excludes_zero = (low*high > 0) != (original_low*original_high > 0))
}
gene_models <- read_versions("selected_direction_metrics") %>% filter(population == "selected") %>%
  transmute(version,stage,panel,direction,threshold,long_genes,n,n_concordant,
            estimate = conditional_difference,low = conditional_ci_low,high = conditional_ci_high)
gene_diff <- compare_estimates(gene_models,c("stage","panel","direction","threshold","long_genes"))
write_tsv(gene_diff,"gene_coefficients")
signatures <- read_versions("signature_library_models") %>%
  transmute(version,stage,panel,direction,measure,n = n_genes,estimate = mut_minus_ctrl,low = ci_low,high = ci_high)
score_diff <- compare_estimates(signatures,c("stage","panel","direction","measure"))
write_tsv(score_diff,"library_coefficients")
controlled <- read_versions("specificity_adjusted_library_models") %>%
  transmute(version,stage,contrast,matching,n = used_a,used_b,estimate = mut_minus_ctrl,low = ci_low,high = ci_high)
controlled_diff <- compare_estimates(controlled,c("stage","contrast","matching"))
write_tsv(controlled_diff,"state_coefficients")
adjusted_gene <- read_versions("specificity_adjusted_gene_models") %>%
  transmute(version,stage,contrast,model,n = n_a,n_b,estimate = effect_A_minus_B,low = ci_low,high = ci_high)
adjusted_diff <- compare_estimates(adjusted_gene,c("stage","contrast","model"))
write_tsv(adjusted_diff,"state_gene_coefficients")
audit <- bind_rows(list(gene = gene_diff, signature = score_diff,
                        state_matched = controlled_diff,state_gene = adjusted_diff),.id = "analysis") %>%
  group_by(analysis,version) %>% summarise(models = n(),max_abs_change = max(abs(change)),
            sign_changes = sum(changed_sign),interval_changes = sum(changed_interval_excludes_zero),.groups = "drop")
print(audit)
write_tsv(audit,"consequences")

# 97_rna_discussion/section_97r02_granule_state.R
# Does the RNA overlap persist when normal granule maturation enters matching?
# Unit    A gain-minus-loss score in one adult Bap1 nuclear RNA library.
# Inputs  14d published-panel scores and 14h common-support scores, 10a adult labels.
# Outputs 97_rna_discussion/tables/{signature_scores,signature_models}.tsv.
# From research/R in mariner_env run   Rscript 97_rna_discussion/section_97r02_granule_state.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("14_perturbations/library_scores.R")
out <- "97_rna_discussion/tables"
input <- "14_perturbations/tables"
metadata <- read.delim("10_rna/tables/public_rnaseq_biology.tsv") %>%
  filter(stage=="adult") %>%
  mutate(pair=as.integer(sub("^.*([1-7])$","\\1",public_name)))
stopifnot(all(table(metadata$pair,metadata$condition)==1L))
signatures <- c("brd4","etv1")
definitions <- paste0(signatures,"_gain_minus_loss")

# 1. The broad perturbation lists differ from the 65 and 33 long genes
# in 97r01. Subtract the two matched-background scores in each animal
# before estimating uncertainty. Here adult denotes genomic RNA counts.
published <- read.delim(file.path(input,"signature_library_scores_verified.tsv")) %>%
  filter(stage=="adult",panel %in% signatures,measure=="matched_background")
gain <- published %>% filter(direction=="gain") %>% select(stage,panel,sample,gain=score)
loss <- published %>% filter(direction=="loss") %>% select(stage,panel,sample,loss=score)
paired <- full_join(gain,loss,by=c("stage","panel","sample"),relationship="one-to-one")
unpaired <- filter(paired,is.na(gain) | is.na(loss))
if (nrow(unpaired)) {
  print(unpaired)
  stop("Missing component of the library score")
}
print(head(paired))
background <- paired %>% transmute(stage,panel,sample,matching="background",score=gain-loss)

# 2. The second comparison uses genes with complete independent
# maturation and granule-specificity data. Both arms must enter the
# same matching cell. Some genes drop out when adding cell state.
signals <- read.delim(file.path(input,"specificity_adjusted_library_scores_verified.tsv")) %>%
  filter(stage %in% c("adult","adult_salmon"),contrast %in% definitions) %>%
  transmute(stage,panel=sub("_gain_minus_loss$","",contrast),sample,matching,score)
support <- read.delim(file.path(input,"specificity_adjusted_library_models_verified.tsv")) %>%
  filter(stage %in% c("adult","adult_salmon"),contrast %in% definitions) %>%
  transmute(stage,panel=sub("_gain_minus_loss$","",contrast),matching,initial_a,initial_b,used_a,used_b)
scores <- bind_rows(background,signals)
stopifnot(!anyDuplicated(scores[c("stage","panel","matching","sample")]))
print(support)

# 3. The seven adult pairs are the units of inference. Refit on the
# matched library scores for each RNA measurement and definition.
definitions <- distinct(scores,stage,panel,matching)
results <- list()
for (i in seq_len(nrow(definitions))) {
  key <- definitions[i,]
  data <- semi_join(scores,key,by=names(key))
  metadata$sample <- if (key$stage=="adult") metadata$public_name else metadata$accession
  signal <- setNames(data$score,data$sample)
  fit <- library_effect(signal,metadata)
  results[[i]] <- data.frame(key,fit)
}
models <- bind_rows(results) %>%
  left_join(support,by=c("stage","panel","matching"),relationship="one-to-one")
stopifnot(all(is.na(models$used_a)==(models$matching=="background")))
print(select(models,stage,panel,matching,used_a,used_b,mut_minus_ctrl,ci_low,ci_high))
write_precise(scores,file.path(out,"signature_scores.tsv"))
write_precise(models,file.path(out,"signature_models.tsv"))
cat("Saved",nrow(models),"comparisons in",out,"\n")
# These changes accompany differences in support as well as adjustment.
# They cannot partition the RNA response into causal contributions.

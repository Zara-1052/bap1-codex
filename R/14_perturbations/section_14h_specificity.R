# 14_perturbations/section_14h_specificity.R
# Is selected RNA overlap explained by normal maturation or granule specificity?
# Unit    One coding gene in regressions or one library in matched contrasts
# Inputs  14f Bap1 effects, 14b four membership versions, 15c gene reference
# Outputs 14_perturbations/tables/specificity_adjusted_* and full eligibility
# From research/R in cleave run   Rscript 14_perturbations/section_14h_specificity.R

suppressPackageStartupMessages(library(dplyr))
source("14_perturbations/state_adjustment.R")
out <- "14_perturbations/tables"
reference <- "15_cell_identity/tables"
versions <- c(verified = "_verified",strict = "_strict",parent_id = "_parent_id",historical = "")
stages <- c("adult","adult_salmon","p12")
effects <- read.delim(file.path(out,"bap1_three_measurements.tsv.gz"),na.strings = c("","NA"))
normal <- read.delim(file.path(reference,"sepp_normal_development.tsv.gz"))
specificity <- read.delim(file.path(reference,"sepp_gene_reference.tsv.gz"),na.strings = c("","NA"))
write_tsv <- function(x,name) {
  readr::write_tsv(x,file.path(out,name),na = "",num_threads = 1)
  cat(name,nrow(x),"rows\n")
}

# 14h.1  Hold complete cases fixed while adding covariates
# Require data at every normal transition and at all three specificity ages.
# A different filter for each model could change the comparison itself.
transitions <- normal %>% filter(contrast %in% state_features) %>%
  select(gid,contrast,logFC) %>% tidyr::pivot_wider(names_from = contrast,values_from = logFC)
joined <- effects %>%
  left_join(transitions,by = "gid",relationship = "many-to-one") %>%
  left_join(select(specificity,gid,all_of(specificity_fields)),by = "gid",relationship = "many-to-one")
complete <- complete.cases(joined[c(state_features,specificity_fields)])
joined$exclusion <- with(joined,case_when(
  !chrom %in% paste0("chr",1:19) ~ "not autosomal",
  !is.finite(bap1) ~ "Bap1 estimate missing",
  biotype != "protein_coding" ~ "not protein coding",
  is.na(baseline) | baseline < 10 ~ "low or missing control",
  !complete ~ "independent reference incomplete",TRUE ~ "eligible"))
print(with(joined,table(stage,exclusion)))
eligible <- filter(joined,exclusion == "eligible")
write_tsv(joined[c("stage","gid","exclusion")],"specificity_eligibility.tsv.gz")
write_tsv(eligible,"specificity_complete_genes.tsv.gz")
libraries <- setNames(lapply(stages,rna_libraries),stages)

# 14h.2  Compare losses unique to Brd4 with losses unique to Etv1
# The contrast direction is A minus B. Remove shared genes from both arms.
# A negative value here means a larger RNA decrease in the Brd4-only set.
panel_sets <- function(suffix) {
  genes <- read.delim(file.path(out,paste0("published_gene_sets",suffix,".tsv")),na.strings = c("","NA"))
  keys <- distinct(genes,panel,direction) %>% arrange(panel,direction)
  membership <- setNames(lapply(seq_len(nrow(keys)),function(i) {
    genes$gid[genes$panel == keys$panel[i] & genes$direction == keys$direction[i]]
  }),paste(keys$panel,keys$direction,sep = "/"))
  list(keys = keys,members = membership)
}
verified <- panel_sets("_verified")
a <- verified$members[["brd4/loss"]]
b <- verified$members[["etv1/loss"]]
exclusive <- list(setdiff(a,b),setdiff(b,a))
adult <- filter(eligible,stage == "adult")
example_gene_models <- fit_two_sets(adult,"adult","Brd4 minus Etv1",exclusive[[1]],exclusive[[2]])
example_libraries <- matched_models(adult,libraries$adult,"adult",list(exclusive = exclusive))
print(example_gene_models)
print(example_libraries$models)

# 14h.3  Repeat both analyses for each assignment version
# Gene-level uncertainty clusters by genomic block. Library-level scores
# instead weight each matched cell by the smaller arm before a paired fit.
# The support table reports how many genes remain after each matching rule.
for (version in names(versions)) {
  panel <- panel_sets(versions[[version]])
  ids <- panel$members
  loss_ids <- function(name) ids[[paste0(name,"/loss")]]
  e <- loss_ids("etv1")
  b <- loss_ids("brd4")
  top <- loss_ids("top1_2b")
  bl <- loss_ids("brd4_loss")
  el <- loss_ids("etv1_loss")
  direct <- list(
    brd4_loss_only_minus_etv1_loss_only = list(setdiff(b,e),setdiff(e,b)),
    brd4_long_loss_minus_etv1_long_loss = list(setdiff(bl,el),setdiff(el,bl)),
    both_brd4_etv1_loss_vs_neither = list(intersect(b,e),character()),
    etv1_loss_only_minus_top_loss_only = list(setdiff(e,top),setdiff(top,e)))
  gene_fits <- sample_fits <- scores <- list()
  for (age in stages) {
    data <- filter(eligible,stage == age)
    population <- data$gid
    contrasts <- list()
    for (i in seq_len(nrow(panel$keys))) {
      name <- panel$keys$panel[i]
      side <- panel$keys$direction[i]
      opposite <- if (side == "gain") "loss" else "gain"
      target <- ids[[paste(name,side,sep = "/")]]
      other <- ids[[paste(name,opposite,sep = "/")]]
      background <- setdiff(population,union(target,other))
      contrasts[[paste(name,side,"vs_other",sep = "_")]] <- list(intersect(target,population),background)
    }
    direct$both_brd4_etv1_loss_vs_neither[[2]] <- setdiff(population,union(b,e))
    contrasts <- c(contrasts,direct)
    gene_fits[[age]] <- bind_rows(lapply(names(contrasts),function(label) {
      pair <- contrasts[[label]]
      fit_two_sets(data,age,label,pair[[1]],pair[[2]])
    }))
    experiment <- direct
    for (name in c("etv1","brd4","top1_2b")) {
      experiment[[paste0(name,"_gain_minus_loss")]] <- list(ids[[paste0(name,"/gain")]],loss_ids(name))
    }
    matched <- matched_models(data,libraries[[age]],age,experiment)
    sample_fits[[age]] <- matched$models
    scores[[age]] <- matched$scores
  }
  tables <- list(gene_models = bind_rows(gene_fits),library_models = bind_rows(sample_fits),
                 library_scores = bind_rows(scores))
  for (name in names(tables)) {
    write_tsv(tables[[name]],paste0("specificity_adjusted_",name,versions[[version]],".tsv"))
  }
}

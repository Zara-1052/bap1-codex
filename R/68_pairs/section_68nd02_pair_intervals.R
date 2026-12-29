# 68_pairs/section_68nd02_pair_intervals.R
# How do the direct gaps behave across samples, screens and omissions?
# Unit: one high-minus-low contrast with equal window weights, or a pair sign.
# Inputs: 68nd01 chromosome totals.
# Outputs: tables/pair_counts.tsv and pairs.tsv.gz.
# Working directory: research/R
# Rscript 68_pairs/section_68nd02_pair_intervals.R

suppressPackageStartupMessages(library(dplyr))
source("68_pairs/direct_pairs.R")
raw <- data.table::fread(file.path(pair_tables,"pairs_chrom.tsv.gz"),data.table=FALSE,
               colClasses=c(split="character"))
measures <- names(raw)[-(1:6)]
stopifnot(!anyDuplicated(raw[1:6]))
# 1. Pair counts and rate means have different denominators. Failure
# bounds also differ from observed rates. For the most adverse H gap,
# put all failed calls on the low side into H and none on the high side.
pair_effects <- function(totals) {
  weight <- totals[,"weight"]
  stopifnot(min(weight)>0,min(totals[,"shared_weight"])>0)
  values <- as.data.frame(100*totals[,pair_counts[-(1:6)]]/totals[,"pairs"])
  values$dx <- totals[,"dx"]/weight
  for (field in fields) {
    scale <- if (field=="valid") 1 else 100
    high <- paste0(field,"_high")
    low <- paste0(field,"_low")
    values[[high]] <- scale*totals[,high]/weight
    values[[low]] <- scale*totals[,low]/weight
    values[[paste0(field,"_gap")]] <- values[[high]]-values[[low]]
  }
  values$H_adverse_min <- values$min_H_high-values$max_H_low
  values$H_adverse_max <- values$max_H_high-values$min_H_low
  # A ratio of population means differs from the average of shares
  # over the pairs in which both denominators happen to be positive.
  for (side in c("high","low")) {
    values[[paste0("mass_",side)]] <- 100*totals[,paste0("H_",side)]/totals[,paste0("T_",side)]
    values[[paste0("positive_",side)]] <- 100*totals[,paste0("share_",side)]/totals[,"shared_weight"]
  }
  values$mass_gap <- values$mass_high-values$mass_low
  values$positive_gap <- values$positive_high-values$positive_low
  values$amount <- 100*totals[,"amount"]/weight
  values$composition <- 100*totals[,"composition"]/weight
  stopifnot(max(abs(values$H_gap-values$amount-values$composition))<1e-9)
  as.matrix(values)
}

# 2. Pair screens and omitted chromosomes. An absent chromosome
# contributes zero counts. Each mouse gets half the weight regardless
# of the number of positive pairs it has.
arms <- split(raw,interaction(raw$kind,raw$group,raw$feature,drop=TRUE))
counts <- reports <- list()
for (arm in arms) {
  label <- arm[1,c("kind","group","feature")]
  keys <- sort(unique(arm$split))
  stopifnot(identical(keys,"00") || identical(keys,age_screens))
  samples <- list()
  for (mouse in mouse_ids) {
    estimates <- list()
    for (key in keys) {
      x <- arm[arm$split==key & arm$sample==mouse,]
      total <- jack_totals(fill_autosomes(x,measures))
      counts[[length(counts)+1L]] <- data.frame(label,sample=mouse,split=key,
                              total[1,pair_counts,drop=FALSE],row.names=NULL)
      estimates[[key]] <- pair_effects(total)
    }
    samples[[mouse]] <- estimates
  }
  samples$mice <- Map(function(a,b) (a+b)/2,samples$CBM2,samples$CBM3)
  for (sample in names(samples)) {
    values <- samples[[sample]]
    reports[[length(reports)+1L]] <- data.frame(label[rep(1,ncol(values[[1]])),],sample,
           metric=colnames(values[[1]]),summarize_screens(values),row.names=NULL)
  }
}
support <- bind_rows(counts)
summary <- bind_rows(reports)
print(filter(summary,sample=="mice",feature=="TM",group=="loss",metric %in% c(
               "H_gap","composition","amount","mass_gap","positive_gap","H_adverse_min","H_adverse_max")))
write_precise(support,file.path(pair_tables,"pair_counts.tsv"))
write_precise(summary,file.path(pair_tables,"pairs.tsv.gz"))
cat("Saved",nrow(summary),"pair estimates in",pair_tables,"\n")

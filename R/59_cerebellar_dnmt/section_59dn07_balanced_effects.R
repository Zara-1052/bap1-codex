# 59_cerebellar_dnmt/section_59dn07_balanced_effects.R
# Do deletion effects persist after matching coverage or exact sequences across all libraries?
# Unit: one animal contrast within a particular set of jointly matched groups.
# Inputs: 59dn06 matched estimates and per-omission weights.
# Outputs: 59_cerebellar_dnmt/tables/balanced_effects.tsv.gz, matching_limits.tsv.
# Working directory: research/R
# Rscript 59_cerebellar_dnmt/section_59dn07_balanced_effects.R

suppressPackageStartupMessages(library(dplyr))
source("59_cerebellar_dnmt/matched_samples.R")
comparisons <- readRDS(file.path(dnmt_tables,"matching_weights.rds"))
labels <- c(dnmt_names[1:4],"control","deletion","difference")

# 1. Weight the two libraries equally within each genotype. In the
# first example the same word mass and the same set of orientations
# contribute to each of the four estimates on one screen.
first <- comparisons[["motif gain"]]$screens[["11"]]
print(first$coverage)
est <- first$values[[1]]
print(est[,c("T","A_raw","A","A_reference","A_net")])
print(colMeans(est[3:4,])-colMeans(est[1:2,]))

# 2. Each match has its own common mass. Compare regions only within
# that match. Requiring all 80 versions prevents a successful deletion
# from replacing a missing full estimate.
summarize_match <- function(design) {
  name <- paste(design$groups,collapse="_vs_")
  by_screen <- lapply(design$screens[age_screens],function(s) s$values[1:20])
  sets <- do.call(c,unname(by_screen))
  fields <- unique(unlist(lapply(sets,colnames)))
  available <- vapply(fields,function(field) sum(vapply(sets,function(x) field %in% colnames(x),TRUE)),0L)
  status <- data.frame(method=design$kind,match=name,metric=fields,available=available,
                       required=80L,reported=available==80L,row.names=NULL)
  rows <- list()
  for (metric in fields[available==80L]) {
    values <- vapply(sets,function(x) x[,metric],numeric(4*length(design$groups)))
    groups <- setNames(lapply(seq_along(design$groups),function(j) {
        values[(j-1L)*4L+1:4,,drop=FALSE]
    }),design$groups)
    if (length(groups)==2L)
      groups[[paste(design$groups,collapse="_minus_")]] <- groups[[1]]-groups[[2]]
    for (group in names(groups)) {
      x <- groups[[group]]
      ctrl <- colMeans(x[1:2,])
      mut <- colMeans(x[3:4,])
      all_samples <- rbind(x,ctrl,mut,mut-ctrl)
      intervals <- bind_rows(lapply(1:7,function(j) dnmt_summary(matrix(all_samples[j,],20,4))))
      rows[[length(rows)+1L]] <- data.frame(method=design$kind,match=name,group,sample=labels,metric,intervals)
    }
  }
  list(estimates=bind_rows(rows),coverage=status)
}
reports <- lapply(comparisons,summarize_match)
summary <- bind_rows(lapply(reports,"[[","estimates"))
support <- bind_rows(lapply(reports,"[[","coverage"))
print(filter(support,!reported))
print(filter(summary,sample=="difference",metric %in% c("T","A","A_net"),
              group %in% c("gain_minus_stable","gain_KR_minus_gain_Aclow") | match==group) %>%
              select(method,match,group,metric,value,lo,hi))
write_precise(summary,file.path(dnmt_tables,"balanced_effects.tsv.gz"))
write_precise(support,file.path(dnmt_tables,"matching_limits.tsv"))
cat(nrow(summary),"matched summaries in",dnmt_tables,"\n")

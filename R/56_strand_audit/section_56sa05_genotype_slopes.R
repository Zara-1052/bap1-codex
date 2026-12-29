# 56_strand_audit/section_56sa05_genotype_slopes.R
# Is the dependence of strand modification on DNMT3A preference weaker in the mutants?
# Unit: a fitted change in slope per SD of a strand difference, conditional on pilot pair.
# Inputs: 56sa04 motif sums and 53d forward and reverse scores.
# Outputs: tables/effects.tsv, delete_chromosome.tsv, correlations.tsv, motif_design.rds and paired_fits.rds.
# Working directory: research/R
# Rscript 56_strand_audit/section_56sa05_genotype_slopes.R

suppressPackageStartupMessages(library(dplyr))
source("56_strand_audit/word_regression.R")
data.table::setDTthreads(1L)
motifs <- motif_design(read_preferences())
data <- load_groups()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
saveRDS(motifs,file.path(strand_tables,"motif_design.rds"))
scale <- data.frame(score=features,SD_of_strand_difference=motifs$scales)
print(scale)
write_precise(scale,file.path(strand_tables,"score_units.tsv"))

# 1. Start with both strands measured in each animal separately.
# No site need be covered in all four animals. These differences
# are in percentage points per SD of the signed score gap.
example <- data[["1_gain"]]
primary <- fit_pair(example,"both","joint",motifs)
print(data.frame(control=primary$first[1,],mutant=primary$second[1,],change=primary$change[1,]))
print(genomic_summary(primary$change[,"A"]))

# 2. Diagnose dependence of the four scores on the base indicators
# and on each other, using the observed counts in each gain panel.
correlations <- list(diagnose_scores(motifs,rep(1,4096),"uniform"))
for (pair in 1:2) for (type in c("cboth","mboth","grid")) {
  tag <- paste0(pair,"_gain")
  weight <- colSums(data[[tag]][[type]])
  correlations[[length(correlations)+1L]] <- diagnose_scores(motifs,weight,paste(tag,type,sep="_"))
}
write_precise(bind_rows(correlations),file.path(strand_tables,"correlations.tsv"))

# 3. Sensitivity panels preserve the original model restrictions.
# Odds responses stay in natural log units. A coverage indicator
# difference uses every eligible laboratory site as the denominator.
estimate_set <- function(id) {
  pair <- as.integer(substr(id,1,1))
  group <- sub("^[12]_","",id)
  d <- data[[id]]
  fits <- summaries <- omitted <- list()
  for (kind in kinds) for (model in names(definitions)) {
    if (endsWith(kind,"odds") && model=="central") next
    if ((!group %in% c("gain","matched") || kind %in% c("one","one_odds","single_odds")) &&
        !model %in% c("A","joint")) next
    fit <- fit_pair(d,kind,model,motifs)
    fits[[paste(kind,model,sep=":")]] <- fit
    for (score in definitions[[model]]) {
      tags <- data.frame(pair,group,measurement=kind,model,score)
      change <- fit$change[,score]
      summaries[[length(summaries)+1L]] <- data.frame(tags,genomic_summary(change),
        first=fit$first[1,score],second=fit$second[1,score],row.names=NULL)
      if (group %in% c("gain","matched")) {
        omitted[[length(omitted)+1L]] <- data.frame(tags,as.list(change[-1]),check.names=FALSE)
      }
    }
  }
  cat(id,length(summaries),"estimates\n")
  list(fits=fits,slopes=bind_rows(summaries),deletions=bind_rows(omitted))
}
parts <- parallel::mclapply(names(data),estimate_set,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(names(data)[bad[1]]," ",parts[[bad[1]]])
estimates <- bind_rows(lapply(parts,"[[","slopes"))
deletions <- bind_rows(lapply(parts,"[[","deletions"))
print(filter(estimates,group=="gain",score=="A",model=="joint"))
write_precise(estimates,file.path(strand_tables,"effects.tsv"))
write_precise(deletions,file.path(strand_tables,"delete_chromosome.tsv"))
saveRDS(setNames(lapply(parts,"[[","fits"),names(data)),file.path(strand_tables,"paired_fits.rds"))
cat("Saved",nrow(estimates),"review estimates in",strand_tables,"\n")

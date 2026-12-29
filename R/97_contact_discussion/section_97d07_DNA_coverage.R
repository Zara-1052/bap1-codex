# 97_contact_discussion/section_97d07_DNA_coverage.R
# Do the strongest H3K27me3 windows change in total modified CG?
# HTML 26. Unit is a 25 kb window by adult DNA library.
# Inputs are 97d05 strong windows, 80a CpG means, 80b masks and 80f support.
# Outputs in 97_contact_discussion/tables are strong_DNA.tsv,
# excluded_intervals.tsv and strong_DNA_changes.tsv.
# Working directory is research/R
# Rscript 97_contact_discussion/section_97d07_DNA_coverage.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
tables <- "97_contact_discussion/tables"
source_tables <- "80_discordance/tables"
selected <- read.delim(file.path(tables,"strong_windows.tsv"))
raw <- as.data.frame(readRDS(file.path(source_tables,"regional_CG.rds")))
context <- as.data.frame(readRDS(file.path(source_tables,"regional.rds")))
excluded <- read.delim(file.path(source_tables,"mask.tsv.gz"))
keys <- c("chrom","start","end")
chromosomes <- paste0("chr",1:19)

# 1. Keep the genomic interval key. The DNA grid can contain an entry
# with no CpGs covered across all libraries. Chapter 80 also excludes
# windows touching a gap, even if many other bases were measured.
observed <- raw %>% mutate(end=start+25000L)
entries <- selected %>%
  left_join(observed,by=keys,relationship="one-to-one") %>%
  left_join(select(context,all_of(keys),valid,all_CAC_diff),by=keys,relationship="one-to-one")
mask <- inner_join(selected,excluded,
     by=join_by(chrom,start<end,end>start),suffix=c("","_excluded"),relationship="many-to-many") %>%
  select(all_of(keys),start_excluded,end_excluded)
entries <- entries %>%
  mutate(masked=paste(chrom,start) %in% paste(mask$chrom,mask$start),
    reason=case_when(is.na(exact_n) | exact_n==0 ~ "no common CpGs",
                     exact_n<10 ~ "fewer than ten CpGs",masked ~ "regional mask",
                     !is.finite(all_CAC_diff) ~ "missing CAC",TRUE ~ "eligible"))
print(entries %>% filter(reason!="eligible") %>% select(all_of(keys),exact_n,reason))
print(mask)
stopifnot(all((entries$reason=="eligible")==coalesce(entries$valid,FALSE)))
write_precise(mask,file.path(tables,"excluded_intervals.tsv"))

# 2. Compare adult mutant and control means. Use each window once,
# regardless of its number of CpGs. Also retain the calculation restricted
# only by CpG coverage to separate that condition from regional eligibility.
for (mark in c("T","H","M")) {
  control <- as.matrix(entries[paste0(mark,8:11)])
  mutant <- as.matrix(entries[paste0(mark,12:15)])
  entries[[paste0("adult_",mark)]] <- rowMeans(mutant)-rowMeans(control)
}
write_precise(entries,file.path(tables,"strong_DNA.tsv"))
summarize_change <- function(x,field) {
  y <- x[[field]]
  if (any(!is.finite(y))) {
    print(head(x[!is.finite(y),keys]))
    stop("Invalid mean in ",field)
  }
  omitted <- vapply(chromosomes,function(chr) mean(y[x$chrom!=chr]),0)
  # Preserve the published six-decimal t multiplier used in 80k.
  half <- 2.100922*sqrt(18*mean((omitted-mean(omitted))^2))
  data.frame(field,n=nrow(x),mean=mean(y),genome_lo=mean(y)-half,genome_hi=mean(y)+half,
             median=median(y),positive=sum(y>0))
}
populations <- list(multimodal=filter(entries,reason=="eligible"),coverage=filter(entries,exact_n>=10))
estimates <- bind_rows(lapply(populations,function(d)
  bind_rows(lapply(c("adult_T","adult_H","adult_M"),function(field) summarize_change(d,field)))),
  .id="panel")
print(estimates)
write_precise(estimates,file.path(tables,"strong_DNA_changes.tsv"))
cat("Saved the support audit and both group averages in",tables,"\n")

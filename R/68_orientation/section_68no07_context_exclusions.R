# 68_orientation/section_68no07_context_exclusions.R
# Can a handful of contexts or one TET assay explain the apparent reversal?
# Unit: sequence class in each mouse and screen, before or after excluding a 4-mer family.
# Inputs: 68no06 matched effects and 68no04 independent estimates.
# Outputs: tables/context_support.tsv, context_exclusions.tsv and context_summary.tsv.
# Working directory: research/R
# Rscript 68_orientation/section_68no07_context_exclusions.R

suppressPackageStartupMessages(library(dplyr))
source("68_orientation/oriented_rates.R")
read_data <- function(file) data.table::fread(file.path(orientation_tables,file),data.table=FALSE,
                              colClasses=c(split="character"))
matches <- read_data("context_matches.tsv.gz")
direct <- read_data("balance_direct.tsv")
profiles <- c("combined","TET1","TET2","first")

# 1. A word is one vote for the median and for the number of
# reversals. A word with more shared sites contributes more to the
# weighted mean. Keep exact ties distinct from either direction.
describe_words <- function(x) {
  g <- x$gain_T
  l <- x$loss_T
  n <- x$matched
  flags <- list(reversal=g>0 & l<0,opposite=g<0 & l>0,above=g>0 & l>0,
      below=g<0 & l<0,same_or_both_zero=g==0 | l==0,higher_gain=g>l)
  stopifnot(nrow(x)>0,all(rowSums(do.call(cbind,flags[1:5]))==1))
  d <- data.frame(words=nrow(x),weight=sum(n),gain_in=sum(x$n_gain),loss_in=sum(x$n_loss))
  for (label in names(flags)) {
    d[[label]] <- sum(flags[[label]])
    d[[paste0(label,"_weight")]] <- sum(n[flags[[label]]])
  }
  for (name in c("gain","loss","difference")) {
    z <- switch(name,gain=g,loss=l,difference=g-l)
    d[[name]] <- weighted.mean(z,n)
    d[[paste0(name,"_median")]] <- median(z)
  }
  d
}

# 2. Select separately for each profile. The threshold is the same
# across assays. Changing profile also changes which words qualify.
results <- excludes <- list()
for (sample in mouse_ids) for (key in age_screens) {
  tab <- matches[matches$sample==sample & matches$split==key,]
  for (assay in profiles) for (unit in c("both","opposed")) {
    multiplier <- if (unit=="both") 1 else -1
    eligible <- tab[abs(tab$dA)>=1 & sign(tab$dA)*multiplier*tab[[assay]]>=.5,]
    info <- data.frame(sample,split=key,subset=unit)
    for (minimum in c(1,20)) {
      x <- eligible[eligible$matched>=minimum,]
      results[[length(results)+1L]] <- data.frame(info,profile=assay,minimum,describe_words(x))
    }
    if (assay!="combined") next
    prior <- direct[direct$sample==sample & direct$split==key & direct$method=="other10" & direct$subset==unit,]
    summary <- describe_words(eligible)
    stopifnot(all(prior$motifs==summary$words),
        max(abs(prior$T_gap[match(orientation_arms,prior$arm)]-c(summary$gain,summary$loss)))<1e-8)
    # Dropping the same inner word and its reverse complement
    # removes that whole family, including both written orientations.
    for (motif in sort(unique(eligible$motif))) {
      rest <- describe_words(eligible[eligible$motif!=motif,])
      excludes[[length(excludes)+1L]] <- data.frame(info,excluded=motif,rest)
    }
  }
}
support <- bind_rows(results)
omissions <- bind_rows(excludes)
summary <- support %>% mutate(pc_reversal=100*reversal_weight/weight,pc_higher_gain=100*higher_gain_weight/weight) %>%
   group_by(profile,subset,minimum) %>% summarise(across(c(words,weight,reversal,pc_reversal,higher_gain,
     pc_higher_gain,gain,loss,difference),mean),.groups="drop")
print(filter(summary,subset=="both"))
print(omissions %>% group_by(subset,excluded) %>%
            summarise(across(c(words,weight,gain,loss,difference),mean),.groups="drop"))
write_precise(support,file.path(orientation_tables,"context_support.tsv"))
write_precise(omissions,file.path(orientation_tables,"context_exclusions.tsv"))
write_precise(summary,file.path(orientation_tables,"context_summary.tsv"))
cat("Saved",nrow(support),"profiles and",nrow(omissions),"exclusions in",orientation_tables,"\n")

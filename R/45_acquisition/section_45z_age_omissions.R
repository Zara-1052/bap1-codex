# 45_acquisition/section_45z_age_omissions.R
# Does the effect in independently selected aging windows persist across chromosomes?
# Unit: a trajectory and reference age group across four or sixteen assignments.
# Inputs: 45y per-autosome outcomes and counts.
# Outputs: 45_acquisition/tables/public_age{,_splits}.tsv.gz and public_age_support.tsv
# Working directory: research/R
# Rscript 45_acquisition/section_45z_age_omissions.R

suppressPackageStartupMessages(library(dplyr))
source("45_acquisition/genomic_intervals.R")
source("shared/precision.R")
tables <- "45_acquisition/tables"
data.table::setDTthreads(1L)
totals <- data.table::fread(file.path(tables,"public_age_by_chrom.tsv.gz"),
                            data.table=FALSE,na.strings="NA")
header <- c("mode","arm","subset")
assignment <- c("seven","old","P12_ref","adult_ref")
fields <- names(totals)[10:ncol(totals)]
unselected <- grep("^(adult|young)_pair_",fields,value=TRUE)
key <- function(z,columns) do.call(paste,c(z[columns],sep="/"))

# 1. Reconstruct the twenty estimates including the full genome in
# row one. Positions with no passing tile give zero numerator and count.
rows <- omissions <- list()
for (g in split(totals,key(totals,c(header,assignment)))) {
  measures <- if (g$arm[1]=="all") fields else setdiff(fields,unselected)
  block <- jack_totals(fill_autosomes(g,c("n",measures)))
  if (any(block[,"n"]==0L)) next
  estimates <- block[,measures,drop=FALSE]/block[,"n"]
  rows[[length(rows)+1L]] <- data.frame(g[1,c(header,assignment)],n=block[1,"n"],as.list(estimates[1, ]))
  omissions[[length(omissions)+1L]] <- estimates
}
splits <- bind_rows(rows)
write_precise(splits,file.path(tables,"public_age_splits.tsv.gz"))
support <- splits %>% group_by(mode,arm,subset) %>%
  summarise(n_min=min(n),n_max=max(n),sets=n(),.groups="drop") %>%
  mutate(needed=if_else(arm=="all",4L,16L))
print(count(support,mode,sets,needed))
write_precise(support,file.path(tables,"public_age_support.tsv"))

# 2. Average within each omission. Loss minus gain is compared separately
# in the external and internal age screens. Unselected groups retain all
# four library-specific effects at each age for direct inspection.
lookup <- split(seq_len(nrow(splits)),key(splits,header))
interval <- function(meta,values,ref_arm="",ref_group="") {
  statistics <- genomic_interval(Reduce("+",values)/length(values))
  full <- do.call(rbind,lapply(values,function(a) a[1, ]))
  data.frame(meta,ref_arm,ref_group,statistics,smallest=apply(full,2,min),largest=apply(full,2,max),
             row.names=NULL)
}
estimates <- list()
for (j in which(support$sets==support$needed)) {
  meta <- support[j,c(header,"n_min","n_max")]
  i <- lookup[[key(meta,header)]]
  estimates[[length(estimates)+1L]] <- interval(meta,omissions[i])
  others <- list()
  if (meta$subset=="reference_loss") for (label in c("reference_gain","reference_stable"))
    others[[label]] <- mutate(meta,subset=label)
  if (meta$arm=="control_loss") others$control_gain <- mutate(meta,arm="control_gain")
  for (alt in others) {
    b <- lookup[[key(alt,header)]]
    if (length(i)!=length(b)) next
    stopifnot(all(key(splits[i, ],assignment)==key(splits[b, ],assignment)))
    contrast <- Map("-",omissions[i],omissions[b])
    estimates[[length(estimates)+1L]] <- interval(meta,contrast,alt$arm,alt$subset)
  }
}
out <- bind_rows(estimates)
print(out %>% filter(mode=="he3",arm=="all",ref_arm=="",startsWith(subset,"reference"),
         measure %in% c("W_age","T_age","adult","interaction")) %>%
      select(subset,n_min,measure,value,lo,hi))
write_precise(out,file.path(tables,"public_age.tsv.gz"))
cat(nrow(out),"contrasts and intervals in",tables,"\n")

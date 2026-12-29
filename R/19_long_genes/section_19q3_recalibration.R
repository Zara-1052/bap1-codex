# 19_long_genes/section_19q3_recalibration.R
# Which early contrasts change when the antibody scale is re-estimated after assignment?
# Unit    A primary gene or panel comparison under the same assignment and two scales.
# Inputs  19q run on fixed heights and on the 19q2 recalibrated heights.
# Outputs 19_long_genes/identity/rescaled/{scale_summary.tsv,scale_panels.tsv,scale_genes.tsv.gz}.
# From research/R run   Rscript 19_long_genes/section_19q3_recalibration.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
base <- "19_long_genes/identity"
out <- file.path(base,"rescaled")
data.table::setDTthreads(1L)

# 1. A sensitivity about assignment differs from a sensitivity about
# calibration. Hold the assigned track set and counts fixed and change
# only the rule that reconstructs each 50 bp signal value in 19q2.
compare_scales <- function(table,fields,estimate="estimate") {
  read_effect <- function(folder) {
    x <- read.delim(file.path(folder,paste0(table,".tsv.gz")))
    x <- x[x$version!="recorded",]
    stopifnot(!anyDuplicated(x[fields]))
    data.frame(x[fields],estimate=x[[estimate]],lo=x$lo,hi=x$hi)
  }
  old <- read_effect(base)
  repeated <- read_effect(out)
  matched <- inner_join(old,repeated,by=fields,suffix=c("_fixed","_rescaled"),relationship="one-to-one")
  stopifnot(nrow(matched)==nrow(old),nrow(matched)==nrow(repeated))
  matched %>% mutate(change=estimate_rescaled-estimate_fixed,
    direction_change=sign(estimate_rescaled)!=sign(estimate_fixed),
    interval_change=(lo_fixed>0 | hi_fixed<0)!=(lo_rescaled>0 | hi_rescaled<0))
}
genes <- compare_scales("gene_effects",c("version","mark","gid","name","panel","main100","main25"),"delta")
panels <- compare_scales("panel_effects",c("version","tag","metric","design"))
groups <- compare_scales("within_panel",c("version","tag","metric","panel"))
interaction <- compare_scales("age_interactions",c("version","tag","metric","design"))
print(filter(panels,tag=="lab100",design=="external"))
contrasts <- bind_rows(list(early=panels,within=rename(groups,design=panel),
                            adult_minus_early=interaction),.id="contrast")
write_precise(genes,file.path(out,"scale_genes.tsv.gz"))
write_precise(contrasts,file.path(out,"scale_panels.tsv"))

# 2. A changed signal scale can flip signs for individual genes while
# mostly canceling in comparisons of two equally weighted panels.
gene_groups <- bind_rows(mutate(genes,tag="all"),filter(genes,main100) %>% mutate(tag="lab100"),
                         filter(genes,main25) %>% mutate(tag="lab25")) %>%
  transmute(contrast="gene",tag,version,metric=mark,change,direction_change,interval_change)
summary <- bind_rows(contrasts,gene_groups) %>% group_by(version,tag,contrast,metric) %>%
  summarise(n=n(),sign_changes=sum(direction_change),interval_changes=sum(interval_change),
            median_change=median(change),largest_absolute_change=max(abs(change)),.groups="drop")
print(filter(summary,tag=="lab100"))
write_precise(summary,file.path(out,"scale_summary.tsv"))
cat(nrow(genes),"gene-level and",nrow(contrasts),"panel-level comparisons saved to",out,"\n")

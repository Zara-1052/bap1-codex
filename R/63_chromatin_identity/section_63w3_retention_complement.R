# 63_chromatin_identity/section_63w3_retention_complement.R
# Does the reported 0.11–0.30 range measure the retained or the missing Bap1 signal?
# Unit    One mark and age with a pooled mutant and control reference
# Inputs  63i and 63i2 per-library decisions and collapsed core and flank counts
# Outputs 63_chromatin_identity/corrected/{retention_members,retention_complement,retention_range}.tsv
# From research/R in mariner_env run   Rscript 63_chromatin_identity/section_63w3_retention_complement.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("63_chromatin_identity/retention.R")
root <- "63_chromatin_identity"
out <- file.path(root,"corrected")
before <- read.delim(file.path(root,"historical/genotype_chromatin_full.tsv"))
after <- read.delim(file.path(out,"genotype_chromatin_full.tsv"))
stopifnot(identical(before$library,after$library))

# 63w3.1  Keep the scope of the printed table
# The report describes these entries as well counted but gives no
# numerical entry threshold. Retain exactly the 14 displayed groups.
# Histone H3K36me3 uses calibrated track units. The remaining rows
# use midpoint fragment counts after repeated positions are collapsed.
reported <- c("H3K36me3|adult|bigwig","GST-MeCP2|adult|counts","GST-MeCP2|P13|counts",
              "GST-MeCP2|P12|counts","H2AK119ub|adult|counts","H2AK119ub|P12|counts",
              "H3K27me1|adult|counts","H2AZub|adult|counts","H2AZub|P12|counts",
              "H2AZac|adult|counts","H2AZac|P12|counts","H3K27ac|adult|counts",
              "H3K27ac|P12|counts","ATAC|adult|counts")
members <- bind_rows(historical=before,recorded_control=after,.id="policy") %>%
  select(policy,group,library,label,core,flank_B,excluded_from_reference) %>%
  mutate(printed=group %in% reported,
         included=printed & label %in% c("ctrl","mut") & !excluded_from_reference)
print(filter(members,printed & !included))
write_precise(members,file.path(out,"retention_members.tsv"))

# 63w3.2  Follow the two mutant ATAC sums back to the libraries
# A higher ratio means that more floxed sequence remains. Loss of
# signal is one minus that ratio. The interval endpoints exchange
# places because a larger retained signal implies a smaller loss.
atac <- filter(members,policy=="historical",group=="ATAC|adult|counts",included)
print(atac)
mutant <- filter(atac,label=="mut")
control <- filter(atac,label=="ctrl")
retained <- (sum(mutant$core)/sum(mutant$flank_B))/(sum(control$core)/sum(control$flank_B))
cat("ATAC retention",retained,"and relative loss",1-retained,"\n")

# 63w3.3  Preserve the original label and its corrected interpretation
# The opening sentence calls the numeric result a recombined fraction.
# The table labels it retention. A relative loss could reflect allele
# loss under equal recovery of intact DNA across genes and groups.
# Inferring an absolute cell fraction would require further calibration.
pooled_for_display <- function(d) {
  fit <- pooled_marks(d,d$library[d$excluded_from_reference])
  stopifnot(all(reported %in% fit$group))
  fit[match(reported,fit$group),]
}
marks <- bind_rows(historical=pooled_for_display(before),recorded_control=pooled_for_display(after),.id="policy") %>%
  mutate(retention=pooled_mut_retB,retention_lo=lo,retention_hi=hi,
         relative_loss=1-retention,loss_lo=1-retention_hi,loss_hi=1-retention_lo,
         loss_minus_retention_pp=100*(relative_loss-retention)) %>%
  select(-pooled_mut_retB,-lo,-hi)
stopifnot(all(marks$loss_lo<=marks$relative_loss),all(marks$relative_loss<=marks$loss_hi))
print(select(filter(marks,policy=="historical"),group,n_ctrl,n_mut,retention,relative_loss,loss_lo,loss_hi))
limits <- marks %>% group_by(policy) %>% summarise(
  groups=n(),lowest_retention=group[which.min(retention)],highest_retention=group[which.max(retention)],
  min_retention=min(retention),max_retention=max(retention),min_loss=min(relative_loss),
  max_loss=max(relative_loss),.groups="drop")
print(limits)
write_precise(marks,file.path(out,"retention_complement.tsv"))
write_precise(limits,file.path(out,"retention_range.tsv"))
cat("Saved retained and missing signal separately in",out,"\n")

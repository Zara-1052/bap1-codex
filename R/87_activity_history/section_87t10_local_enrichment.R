# 87_activity_history/section_87t10_local_enrichment.R
# Could weaker recovery of acetylated chromatin narrow both ratios?
# Unit: a library's log2 core enrichment or its late-to-early contrast.
# Inputs: 87t04 ordered fragment windows in 111,795 Frank DHSs and sample metadata.
# Outputs: tables/background_library_values.tsv and background_effects.tsv.
# Working directory: research/R
# Rscript 87_activity_history/section_87t10_local_enrichment.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_history/history_counts.R")
source("87_activity_history/age_effects.R")
windows <- load_history("frank_windows")
samples <- read.delim(file.path(history_tables,"ac_samples.tsv"))
stopifnot(identical(colnames(windows$core),samples$sample))
p <- windows$positions
distal <- p$clean & p$distal
late <- distal & p$ac_class=="Late"
early <- distal & p$ac_class=="Early"
both <- distal & p$ac_class=="Both"

# 1. Convert the far flanks to the expected number of fragments
# in 1,001 bp at the same local density. Subtraction here is on the
# additive scale. Keep negative values when averaging the sites.
core <- windows$core
background <- windows$far/16000*1001
subtracted <- core-background
cat("Nonpositive adjusted cells in eligible sites",sum(subtracted[distal,]<=0),"of",
    length(subtracted[distal,]),"\n")
enrichment <- function(mask) log2(colMeans(core[mask,])/colMeans(background[mask,]))
late_early <- function(x) log2(colMeans(x[late,])/colMeans(x[early,]))

# 2. The local enrichment ratio asks a different question from
# subtraction. Flank density itself can change with genotype.
measures <- data.frame(enrichment_all_clean_distal=enrichment(distal),
           enrichment_both_class=enrichment(both),RoM_core=late_early(core),
           RoM_far_flank=late_early(windows$far),RoM_bgsub=late_early(subtracted),
           RoM_local_enrichment=enrichment(late)-enrichment(early))
stopifnot(all(is.finite(as.matrix(measures))))
libraries <- cbind(measures,samples[c("sample","stage","gt")])
print(libraries)
base <- bind_rows(lapply(names(measures),function(k)
    data.frame(statistic=k,age_effects(measures[[k]],samples))))

# 3. Consider enrichment as a competing predictor. There are only
# 4–5 libraries per genotype, and the biological perturbation itself
# could alter enrichment. Treat attenuation as a sensitivity analysis.
with_enrichment <- function(age) {
  rows <- samples$stage==age
  x <- samples[rows,]
  design <- cbind(history_design(x$gt=="mut",x$collection),
                  enrichment=measures$enrichment_all_clean_distal[rows])
  fit <- coefficient(measures$RoM_core[rows],design)
  slope <- coefficient(measures$RoM_core[rows],design,ncol(design))
  data.frame(statistic="RoM_core_adjusted_for_enrichment",adjust="collection+enrichment",
             term=age,delta=fit[1],se=fit[2],df=fit[3],lo=NA_real_,hi=NA_real_,enrichment_coef=slope[1])
}
effects <- bind_rows(base,with_enrichment("P12"),with_enrichment("adult"))
print(filter(effects,adjust!="unadjusted"))
write_precise(libraries,file.path(history_tables,"background_library_values.tsv"))
write_precise(effects,file.path(history_tables,"background_effects.tsv"))
cat(nrow(effects),"enrichment estimates in",history_tables,"\n")

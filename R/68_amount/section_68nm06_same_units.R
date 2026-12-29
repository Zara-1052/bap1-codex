# 68_amount/section_68nm06_same_units.R
# Does comparing two strands give the same H slope as comparing two CpGs?
# Unit: a difference in percentage points per SD of an oriented log score.
# Inputs: 53d scale factors and 68nm04 fits for the primary and positive sets.
# Outputs: tables/scale_contrasts.tsv.gz and scale_factors.tsv.
# Working directory: research/R
# Rscript 68_amount/section_68nm06_same_units.R

suppressPackageStartupMessages(library(dplyr))
source("68_amount/split_contrasts.R")
scales <- read.delim("53_sequence/tables/scales.tsv")
terms <- c("common TM","common A","marginal TM","formation E1")
groups <- c("gain","loss","gain_both","gain_ac_loss","loss_ac_loss")

# 1. The dyad predictors use their own SD. Rescale the fitted slopes
# to one forward-strand SD so the difference has a common physical unit.
primary <- filter(scales,method=="primary") %>% select(feature,dyad_sd=sd)
forward <- filter(scales,method=="forward") %>% select(feature,strand_sd=sd)
units <- inner_join(primary,forward,by="feature",relationship="one-to-one") %>%
  mutate(factor=strand_sd/dyad_sd)
print(units)
write_precise(units,file.path(amount_tables,"scale_factors.tsv"))

# 2. Pair the two designs in each screen before either averaging or
# differencing a second time against stable windows.
values <- list()
for (version in c("primary","positive")) {
  strand <- by_cohort(read_fits(version,"strand"))
  dyad <- by_cohort(read_fits(version,"dyad"))
  for (sample in c("mice",mouse_ids)) for (term in terms) {
    feature <- sub(".* ","",term)
    model <- sub(" .*","",term)
    scale <- units$factor[match(feature,units$feature)]
    contrast <- function(group) {
      a <- strand[[group]][[sample]]
      b <- dyad[[group]][[sample]]
      stopifnot(identical(a$support,b$support))
      Map(function(x,y) x[,term,]-scale*y[,term,],a$estimates,b$estimates)
    }
    reference <- contrast("stable")
    for (group in groups) {
      gap <- contrast(group)
      tests <- list(strand_minus_dyad=gap,strand_minus_dyad_vs_stable=Map("-",gap,reference))
      for (label in names(tests)) {
        v <- summarize_screens(tests[[label]])
        result <- data.frame(version,group,sample,model,predictor=feature,
                             outcome=nano_outcomes,comparison=label,v)
        omit <- c("untyped","min_H","max_H",if (version!="positive") "share")
        values[[length(values)+1L]] <- result[!result$outcome %in% omit,]
      }
    }
  }
}
results <- bind_rows(values)
print(filter(results,version=="primary",sample=="mice",model=="common",predictor=="TM",
             group %in% c("gain","loss"),outcome=="H"))
write_precise(results,file.path(amount_tables,"scale_contrasts.tsv.gz"))
cat("Saved",nrow(results),"estimates in",amount_tables,"\n")

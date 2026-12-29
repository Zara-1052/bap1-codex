# 56_pilot/section_56pi03_fit_slopes.R
# What is the sequence slope in one pilot animal and how much depends on strand support?
# Unit: an individual mouse, with repeated screens and 19 genomic omissions.
# Inputs: 56pi02 cross-products and signed counts under six measurement rules.
# Outputs: 56_pilot/tables/fits/*.rds, pilot_limits.tsv, fit_index.tsv and restored/*.rds.
# Working directory: research/R
# Rscript 56_pilot/section_56pi03_fit_slopes.R

suppressPackageStartupMessages(library(dplyr))
source("56_pilot/pilot_regression.R")
blocks <- read_products()
folder <- file.path(pilot_folder,"fits")
sensitivity <- file.path(pilot_folder,"restored")
dir.create(folder,recursive=TRUE,showWarnings=FALSE)
dir.create(sensitivity,recursive=TRUE,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 1. Compare the marginal and adjusted strand effects in control 3139.
# The signed coefficient in the first row is the average response.
# In this measurement the sequence is held in reference orientation.
raw <- assemble_products(blocks,"both_strands","gain")
gram <- raw$matrix[,,"full","1","ctrl_3139"]
estimate <- fit_pilot(gram)
print(estimate[,c("pilot","depth_diff","pilot_T")])
print(raw$signed[,1:6,"full","1","ctrl_3139"])

# 2. Rare classes can lose the only supporting chromosome. Keep a flag
# if any support drops below 30. A direct comparison remains estimable
# with at least one site throughout, while regression requires 30.
modes <- expand.grid(mode=pilot_modes,group=c(pilot_base,pilot_groups),stringsAsFactors=FALSE)
one_model <- function(j) {
  mode <- modes$mode[j]
  group <- modes$group[j]
  first <- estimate_pilot(blocks,mode,group)
  path <- paste0(mode,"__",group,".rds")
  saveRDS(first,file.path(folder,path))
  # Refit the affected high and low P20 subgroups under the annotated
  # gene end sensitivity. Do not change selection for other groups.
  if (group %in% c("P20_high","P20_low")) {
    revised <- estimate_pilot(blocks,mode,group,TRUE)
    saveRDS(revised,file.path(sensitivity,path))
  }
  if (j%%10==0) cat(j,mode,group,length(first$estimates),"available fits\n")
  list(info=data.frame(mode,group,file=path,estimated=length(first$estimates),flags=nrow(first$issues)),
       issues=first$issues)
}
fits <- parallel::mclapply(seq_len(nrow(modes)),one_model,mc.cores=workers)
bad <- which(!vapply(fits,is.list,TRUE))
if (length(bad)) {print(modes[bad[1],]); stop(fits[[bad[1]]])}
limits <- bind_rows(lapply(fits,"[[","issues"))
info <- bind_rows(lapply(fits,"[[","info"))
print(table(limits$mode,limits$class_name))
print(subset(info,estimated<6L))
write_precise(info,file.path(pilot_folder,"fit_index.tsv"))
write_precise(limits,file.path(pilot_folder,"pilot_limits.tsv"))
cat(sum(info$estimated),"supported calculations saved to",folder,"\n")

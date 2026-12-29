# 25_assays/section_25p_date_inference.R
# How sensitive is the apparent similarity of domain and quiet changes to
# weighting, leaving one date out or using numbered pairs?
# Unit: one adult H2AK119ub collection date or numbered pair.
# Inputs: 22e date estimates and 25g paired measurements.
# Outputs: tables/uncertainty/ intervals, exact sign flips and weights.
# Working directory: research/R
# Rscript 25_assays/section_25p_date_inference.R

# BAP1_PEAK_START=workbook uses the reconstructed interval starts from 92o.
# Results then go to 92_provenance/tables/overlay and 92_provenance/figures.
source("92_provenance/overlay_paths.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("25_assays/date_intervals.R")
out <- file.path(assay_root,"uncertainty")
dir.create(out,showWarnings=FALSE,recursive=TRUE)
effects <- fread(file.path(overlay_root,"date_effects.tsv"))[mark=="H2AK119ubLate"][order(date)]
shares <- fread(file.path(assay_root,"excess/joint_shares.tsv"))[assay=="H2AK119ub_adult_reference"]
stopifnot(nrow(effects)==4L,nrow(shares)==12L)

# 25p.1  Preserve the four dates as four independent units ----
# The mean over dates gives each collection one vote. The weighted
# version assumes the same animal-level variance in both genotypes.
weight <- effects$n_ctrl*effects$n_mut/(effects$n_ctrl+effects$n_mut)
domain <- date_inference(effects$me3_only-effects$quiet,weight,"shares H2AK119ub: date me3_only - quiet")
active <- date_inference(effects$active-effects$quiet,weight,"shares H2AK119ub: date active - quiet")
print(domain$summary)
print(cbind(as.data.table(domain$signs),mean=domain$means))

# 25p.2  Repeat on six numbered pairs ----
# The two additional pairs share dates with other pairs. A smaller
# nominal randomization floor alone does not confer independence.
pairs <- shares[,.(difference=log2(me3_only[genotype=="mut"]/me3_only[genotype=="ctrl"])-
                     log2(quiet[genotype=="mut"]/quiet[genotype=="ctrl"])),by=pair][order(pair)]
alternate <- date_inference(pairs$difference,rep(1,nrow(pairs)),"shares H2AK119ub: suffix pair me3_only - quiet")
observations <- list(domain=domain,active=active,pair=alternate)
report <- rbindlist(lapply(observations,"[[","summary"))
print(report[,.(quantity,n,mean,t_lo,t_hi,weighted_mean,signflip_p)])
saveRDS(observations,file.path(out,"assignments.rds"))
write_precise(report,file.path(out,"date_intervals.tsv"))
cat("Saved full sign assignments and t intervals in",out,"\n")

# 92_provenance/section_92f3_timing_ranges.R
# What range of timing estimates could an earlier reader have seen?
# Unit  split and activity decile, or a library in the supporting checks
# Inputs  22h activity, 25v time splits, 92a template totals, 92f PC1 controls
# Outputs  92_provenance/tables/checks/{timing_*,ctrl_deciles,ac_support,
#          ring_halves,redteam_fields}.tsv
# Working directory  research/R. Rscript 92_provenance/section_92f3_timing_ranges.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
out <- "92_provenance/tables/checks"
counts <- fread("25_assays/tables/revisions/temporal_variants.tsv")
strata <- fread("22_ubiquitin/tables/historical/temporal/level_strata.tsv")
library <- fread("92_provenance/tables/validation_chr19.tsv")
lab <- "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi"
red <- "../reviews/opus_redteam/code"
columns <- c("adult_ub_heldout","adult_ac_heldout","p12_ub","p12_ac",
             "ctrl_dev_ac","ctrl_dev_ac_heldout_ctrls")

# 92f3.1  Keep the same canonical selection in both releases --------------
# Compare the observed spread across repeated splits, then take the P12
# mean divided by the adult mean. This is distinct from a mean of ratios.
canonical <- counts[group=="canonical_ubUp_acDown"]
ranges <- melt(canonical,id.vars=c("version","ub_sel","ac_sel"),measure.vars=columns)
summary <- ranges[,.(n=.N,mean=mean(value),minimum=min(value),maximum=max(value)),by=.(version,variable)]
fractions <- canonical[,.(ub=mean(p12_ub)/mean(adult_ub_heldout),ac=mean(p12_ac)/mean(adult_ac_heldout),
          pooled_ub=mean(p12_ub_ros)/mean(adult_ub_heldout_ros),
          pooled_ac=mean(p12_ac_ros)/mean(adult_ac_heldout_ros)),by=version]
print(summary)
print(fractions)
write_precise(summary,file.path(out,"timing_range.tsv"))
write_precise(fractions,file.path(out,"timing_fraction.tsv"))

# 92f3.2  Were the same measurements used for selection and testing? -------
# This decile series held out H2AK119ub only. Average the two splits for
# each decile. Compare the separate held-out acetylation series in 22h.
deciles <- strata[stratifier=="ctrl_ac_level",
                  .(splits=.N,ub_eff_heldout=mean(ub_eff_heldout),ac_eff=mean(ac_eff)),by=q][order(q)]
stopifnot(nrow(deciles)==10L,all(deciles$splits==2L))
print(deciles)
write_precise(deciles,file.path(out,"ctrl_deciles.tsv"))

# This scope check looks for column names in the two prior programs.
# A name in a comment is a candidate use, not evidence of execution.
pattern <- "p12_\\w+|ctrl_dev_\\w+|adult_ub\\b|adult_ac\\b|ctrl_adult_\\w+|base_ok"
consumers <- rbindlist(lapply(c("count_all.py","claim2_activity.py"),function(script) {
    text <- readLines(file.path(red,script))
    hits <- sort(unique(unlist(regmatches(text,gregexpr(pattern,text,perl=TRUE)))))
    data.table(script=script,fields=paste(hits,collapse=","),n=length(hits))
}))
print(consumers)
write_precise(consumers,file.path(out,"redteam_fields.tsv"))

# 92f3.3  Check the assumptions behind the endpoint and half-pair counts ---
# Adjacent control peaks cannot overlap if parity of sorted endpoints
# identifies a unique interval. Distinct RING1B libraries have different
# totals, so check each half/full ratio using its own assigned pair file.
ac <- read_bed(file.path(lab,"K27ac_ctrl.bed"))
setorder(ac,chrom,start)
adjacent <- ac[,.(n=.N,overlap=sum(tail(start,-1L)<head(end,-1L))),by=chrom]
ring <- library[startsWith(library,"RING1B_"),
            .(library,full=basename(ref),half_rows=opus_rows,full_rows=ref_rows,fraction=opus_rows/ref_rows)]
print(adjacent[,.(peaks=sum(n),adjacent_overlap=sum(overlap))])
print(ring)
write_precise(adjacent,file.path(out,"ac_support.tsv"))
write_precise(ring,file.path(out,"ring_halves.tsv"))
cat("Saved the temporal and denominator checks in",out,"\n")

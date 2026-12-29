# 23_peak_coordinates/section_23co05_antibody_gate.R
# Can shifting the boundary of the H2AK119ub overlay rescue the 260522 PRC2 antibody panel?
# Unit    one control-defined chromatin group within a library and one gate per antibody
# Inputs  28aa–ab signal areas, enrichment and preparation results from both interval definitions
# Outputs the measured changes and every control decision
# From research/R in mariner_env run
# Rscript 23_peak_coordinates/section_23co05_antibody_gate.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "23_peak_coordinates/tables"
summary_dir <- file.path(out,"differences")
dir.create(summary_dir,showWarnings=FALSE,recursive=TRUE)
source("23_peak_coordinates/paired_measurements.R")
study <- "28_prc2"
original <- file.path(study,"tables")
revised <- file.path(out,study)

# 23co05.1  Compare the partition and coverage within each library ----
# The denominator for enrichment is the fraction of all readable bins
# in the class. Compare territory as well as signal, since an added bin
# can dilute the observed enrichment even when its coverage is positive.
a <- fread(file.path(original,"territory.tsv"))
b <- fread(file.path(revised,"territory.tsv"))
paired <- measurement_changes(a,b,c("library","group"),
                  c("n_bins","territory","area","total","share","enrichment"))
print(paired[library=="EZH2_ctrl1" & measure=="enrichment"])
print(paired[measure=="enrichment",.(changed=sum(change!=0),max_change=max(abs(change))),by=group])
write_precise(paired,file.path(summary_dir,"antibody_territory.tsv"))

# 23co05.2  Keep the original quality threshold ----
# Each control must reach twofold enrichment in both H3K27me3-only and
# bivalent territory. The overlay is descriptive. An August preparation
# supplies the positive controls for this gate.
minimum <- 2
controls <- fread(file.path(original,"libraries.tsv"))[genotype=="ctrl",.(library,antibody)]
tests <- merge(controls,paired[measure=="enrichment" & group %in% c("me3_only","bivalent")],
               by="library",allow.cartesian=TRUE)
tests[,passed_before:=as_read>=minimum]
tests[,passed_after:=workbook>=minimum]
gate <- tests[,.(controls=uniqueN(library),required=.N,as_read=all(passed_before),
                workbook=all(passed_after)),by=antibody]
print(gate)
write_precise(tests,file.path(summary_dir,"antibody_controls.tsv"))
write_precise(gate,file.path(summary_dir,"antibody_gate.tsv"))

# 23co05.3  Also preserve the separate preparation comparison ----
# This threshold uses control RING1B ranks and bivalent enrichment.
# No mutant contrast follows a failed antibody gate.
old <- fread(file.path(original,"prep_check.tsv"))
new <- fread(file.path(revised,"prep_check.tsv"))
changes <- measurement_changes(old,new,"library",c("spearman_vs_260810","bivalent","me3_only","active"))
print(changes)
write_precise(changes,file.path(summary_dir,"antibody_preparation.tsv"))
cat("Saved preparation checks and control decisions in",summary_dir,"\n")

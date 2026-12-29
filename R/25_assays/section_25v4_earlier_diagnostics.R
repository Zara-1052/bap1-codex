# 25_assays/section_25v4_earlier_diagnostics.R
# How did an early “near background” warning differ from requiring enrichment?
# Historical analysis. Use 25g and 25h for the later results.
# Unit: mark and region class within a numbered pair or collection date.
# Inputs: the 25f and 25g measurements and dates. Outputs: old diagnostic
# and class decisions in tables/revisions/first_reports/.
# The first table was retained across two different sample releases.
# Working directory: research/R
# Rscript 25_assays/section_25v4_earlier_diagnostics.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("25_assays/excess_share.R")
root <- "25_assays/tables"
out <- file.path(root,"revisions/first_reports")
dir.create(out,showWarnings=FALSE,recursive=TRUE)
effects <- fread(file.path(root,"share/unit_effects.tsv"))
estimates <- fread(file.path(root,"excess/snr_diagnostic.tsv"))
library <- fread(file.path(root,"excess/hox_library_shares.tsv"))
reference <- "H2AK119ub_adult_reference"
initial <- c("RING1B_adult","H3K27me3_P12",reference)
groups <- c("quiet","quiet_inter","quiet_genic","flank","ub_other","active",
            "bivalent","me3_only","ov_up","ov_down","ov_invariant")
keys <- c("assay","unit_type","unit")
# Historical arithmetic reads six-digit class shares. The control
# enrichment used for flagging is the value *before* printing to five
# digits. Keep these thresholds away from the later full-precision fits.
diagnostic <- estimates[release=="reported",!"release"]
older <- diagnostic[assay %in% paste0(initial,"|pairs")]

# 25v4.1  An enrichment below one means the control class is depleted ----
# In this P12 example the excess in quiet genic DNA is negative in both
# genotypes. A positive excess ratio alone cannot establish enrichment.
example <- older[assay=="H3K27me3_P12|pairs" & unit=="2023-08-15_p1"]
print(example[,.(e_ctrl_quiet_genic,R_quiet_genic,adj_quiet_genic,
                 warning_first=abs(e_ctrl_quiet_genic-1)<.2,warning_later=e_ctrl_quiet_genic<1.5)])

# 25v4.2  Recover the first table and distinguish flags from absent ratios ----
# The first rule flagged only controls within 20% of their territory
# fraction. The later rule requires enrichment of at least 1.5-fold.
# Both can yield a numerical ratio before a decision to interpret it.
decisions <- list()
for (group in groups) {
  control <- paste0("e_ctrl_",group)
  ratio <- paste0("R_",group)
  adjusted <- paste0("adj_",group)
  label <- paste0("unstable_",group)
  older[,(label):=abs(get(control)-1)<.2]
  change <- diagnostic[,.(assay,unit_type,unit,enrichment=get(control),
                            R_class=get(ratio),R_quiet,adjusted=get(adjusted))]
  change[,first_flag:=abs(enrichment-1)<.2]
  change[,later_flag:=enrichment<1.5]
  change[,first_table:=assay %in% paste0(initial,"|pairs")]
  change[,finite:=is.finite(adjusted)]
  change[,changed:=first_flag!=later_flag]
  stopifnot(identical(change$later_flag,diagnostic[[label]]))
  decisions[[group]] <- change
}
flags <- rbindlist(decisions,idcol="class")
stopifnot(!anyDuplicated(flags,by=c(keys,"class")),!anyDuplicated(older,by=keys))
counts <- flags[,.(cells=.N,flagged_first=sum(first_flag),flagged_later=sum(later_flag),
                   changed=sum(changed),changed_finite=sum(changed & finite),
                   depleted_now_flagged=sum(changed & enrichment<1)),
                by=.(first_table,unit_type)]
print(counts)
write_precise(older,file.path(out,"first_diagnostic.tsv"))
write_precise(flags,file.path(out,"flag_changes.tsv"))
write_precise(counts,file.path(out,"flag_counts.tsv"))

# 25v4.3  Which results could enter each intermediate table? ----
# The earliest calculation contained RING1B and P12 H3K27me3, plus
# the adult reference. P12 H2AK119ub joined the next raw table without
# a corresponding diagnostic. At that point just one H3K27me3 adult
# library had entered the Hox check. It cannot form a numbered pair.
raw <- effects[definition=="historical" & dedup=="unique" & unit_type=="pair",
               .(assay,route,unit)]
raw[,first_assays:=assay %in% initial & route=="pairs"]
raw[,early_pairs:=route=="pairs" & assay!= "H3K27me3_adult"]
raw[,all_pairs:=TRUE]
raw[,first_diagnostic:=paste(assay,route,sep="|") %in% unique(older$assay)]
raw[,later_diagnostic:=paste(assay,route,sep="|") %in% unique(diagnostic$assay)]
print(raw[early_pairs & !first_diagnostic])
write_precise(raw,file.path(out,"pair_coverage.tsv"))
early_hox <- library[assay!="H3K27me3_adult" | sample=="H3K27me3LateCtrl1"]
complete <- early_hox[,.(control=sum(genotype=="ctrl"),mutant=sum(genotype=="mut")),by=.(assay,pair)]
complete[,available:=control==1L & mutant==1L]
print(complete[available==FALSE])
write_precise(early_hox,file.path(out,"early_hox_libraries.tsv"))
write_precise(complete,file.path(out,"early_hox_support.tsv"))
cat(nrow(older),"pair and date rows in the earlier diagnostic. Saved in",out,"\n")

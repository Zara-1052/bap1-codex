# 28_spike/section_28u_pilot_ratios.R
# Did the three marks show the same calibrated change on the first
# shared date? What happens if identical endpoints count only once?
# Unit: a genotype pair within one mark on 3 January 2024.
# Inputs: 28r pilot library totals and eligibility decisions.
# Outputs: tables/pilot/ within-mark ratios, cross-mark ratios,
# counting intervals and the superseded expansion roster.
# Working directory: research/R
# Rscript 28_spike/section_28u_pilot_ratios.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
base <- "28_spike/tables"
out <- file.path(base,"pilot")
dir.create(out,showWarnings=FALSE)
pilot <- fread(file.path(base,"competitive/connected/pilot/library_summary.tsv"))
public <- fread("20_fragments/tables/public_metadata.tsv",na.strings="NA",colClasses=list(character="collection_date"))
weights <- c(raw_pairs="ecoli_pairs_masked",unique_fragments="ecoli_unique_masked")
stopifnot(all(table(pilot$mark,pilot$genotype)==1L),uniqueN(pilot$collection_date)==1L)

# 28u.1  Divide estimated mouse pairs by eligible bacterial pairs ----
# These intervals assume Poisson counting error for the bacterial
# numerator alone. The one shared date cannot estimate date variation.
# A rise in mouse per bacterial read gives a positive log2 effect.
ratios <- inputs <- list()
for (type in names(weights)) {
  values <- copy(pilot)
  values[,ecoli:=get(weights[[type]])]
  values[,mouse_over_ecoli:=mouse_pairs_est/ecoli]
  inputs[[type]] <- cbind(count=type,values[,.(library,mark,genotype,mouse_pairs_est,ecoli,mouse_over_ecoli)])
  change <- values[,.(ln=log(mouse_over_ecoli[genotype=="mut"]/mouse_over_ecoli[genotype=="ctrl"]),
         variance=sum(1/ecoli),ecoli_ctrl=ecoli[genotype=="ctrl"],ecoli_mut=ecoli[genotype=="mut"]),by=mark]
  print(change[mark=="H2AK119ub"])
  change[,contrast:=paste(mark,"mut/ctrl")]

  # 28u.2  Compare each mark to the H2AK119ub result on the same date ----
  # These are separate reactions. Sum their counting variances.
  focal <- change[mark=="H2AK119ub"]
  double <- change[mark!="H2AK119ub",.(contrast=paste("H2AK119ub vs",mark,"(double ratio)"),
          ln=focal$ln-ln,variance=focal$variance+variance)]
  combined <- rbind(change,double,fill=TRUE)
  ratios[[type]] <- combined[,.(count=type,contrast,log2=ln/log(2),ratio=exp(ln),
           lo95=exp(ln-1.96*sqrt(variance)),hi95=exp(ln+1.96*sqrt(variance)),ecoli_ctrl,ecoli_mut)]
}
ratios <- rbindlist(ratios)
print(ratios)
write_precise(rbindlist(inputs),file.path(out,"pilot_counts.tsv"))
write_precise(ratios,file.path(out,"preliminary_ratios.tsv"))

# 28u.3  Which libraries were considered for follow-up? ----
# The initial proposal added H3K4me3 and date-matched H3K27me3.
# The actual expansion selected ub and H3K27me1. Preserve both choices.
mark_names <- "^(H2AK119ubLate|H3K27(ac|me[13])Late|H3K4me3)(Ctrl|Mut)[0-9]+$"
possible <- public[grepl(mark_names,public_name),.(library=public_name,run=run_accession,collection_date,sex)]
possible[,assay:=sub("(Late)?(Ctrl|Mut)[0-9]+$","",library)]
possible[,in_pilot:=library %in% pilot$library]
possible[,proposed:=!in_pilot & (assay %in% c("H2AK119ub","H3K4me3") |
                       (assay=="H3K27me3" & collection_date=="2024-07-25"))]
possible[,optional:=!in_pilot & !proposed]
actual <- fread(file.path(base,"input/expansion_libraries.tsv"))
possible[,included_later:=library %in% actual$library & !in_pilot]
print(possible[, .N,by=.(assay,in_pilot,proposed,optional,included_later)])
write_precise(possible,file.path(out,"proposed_libraries.tsv"))
cat("Saved the pilot estimates and later decisions in",out,"\n")

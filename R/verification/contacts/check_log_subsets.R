# Rscript verification/contacts/check_log_subsets.R
# Directly check numeric lines in the standalone log subsets. The
# underlying matrices and calculations have separate field comparisons.
source("verification/contacts/compare.R")
base <- "../reviews/opus_audit"
hic <- file.path(base,"hic_outside_note/verify/logs")
checks <- list()

# The verifier applied its bias limits to the entries in the written
# bias files, including the default weight of one for missing bins.
bias <- readLines(file.path(hic,"v0_bias_counts.log"))
id <- function(label) paste(ifelse(grepl("_P13/",label,fixed=TRUE),"P13","adult"),
                           sub("_100_bias.gz$","",basename(label)),sep="_")
records <- fread(text=paste(bias[2:5],collapse="\n"),sep=" ",header=FALSE)
printed <- records[,.(id=id(V1),bins=V3,omitted_ones=V5,discarded=V7)]
repeated <- as.integer(sub("^.* loci ([0-9]+) were .*$","\\1",bias[6:9]))
stopifnot(identical(repeated,printed$discarded))
fresh <- fread("39_trans/tables/initial_bias_summary.tsv")
checks$bias <- check_columns(fresh,printed,"v0 exported bias classes",keys="id")

# The denominator uses the cis and trans sums within the selected
# autosomal maps. Check all integers and the printed four decimal digits.
fraction <- fread(file.path(hic,"v5_trans_fraction_merged.log"),header=FALSE)
reference <- fraction[,.(id=id(V1),intra_sum=V3,inter_sum=V5,trans_fraction=V7)]
all_maps <- fread("39_trans/tables/fit_settings.tsv")[run=="fig7_100kb"]
all_maps[,id:=paste(timepoint,cond,sep="_")]
all_maps[,trans_fraction:=round(trans_fraction,4L)]
checks$fractions <- check_columns(all_maps,reference,"v5 merged trans fractions",keys="id")

# The unusual PC1 cases are defined by a negative TSS correlation. Keep
# the pooled mutant and each individual library, in the recorded order.
record <- readLines(file.path(base,"upstream/logs/pc1_ntss_cases.log"))
prior <- fread(text=paste(record[1:5],collapse="\n"))
all_pc <- fread("92_provenance/tables/pc1/orientation.tsv")
weak <- all_pc[rho_ntss<=0]
for(name in grep("^rho_",names(weak),value=TRUE)) set(weak,j=name,value=round(weak[[name]],3))
checks$pc <- check_columns(weak,prior,"nonpositive TSS orientation",keys=c("age","chrom","lib"))
minimum <- as.numeric(sub("^.*: ","",record[6]))
stopifnot(round(min(all_pc$rho_adult_ac_bp),3)==minimum)

# STAR exon-skipping lookup was printed in an independent log. Check
# all 14 libraries rather than just the control tissue of interest.
star <- file.path(base,"genotype_sweep_dna_hic_rna/verify/logs/star_sj_lookup.log")
hits <- fread(star,skip=1,header=TRUE)
calls <- fread("90_genotype/tables/star_junctions.tsv")
checks$junctions <- check_columns(calls,hits,"STAR skip and flanking junctions",keys="library")
write_comparisons(checks,"log_subsets.tsv")

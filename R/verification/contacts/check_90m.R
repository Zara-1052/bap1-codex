# Rscript verification/contacts/check_90m.R
source("verification/contacts/compare.R")
source("90_genotype/pool_scenarios.R")
study <- "../reviews/opus_audit/genotype_sweep_dna_hic_rna"
out <- "90_genotype/tables"
read <- function(f) fread(file.path(out,f))
prior <- fread(file.path(study,"results/rna/rna_retention.tsv"),na.strings=c("","NA"))
rates <- read("rna_retention.tsv")
rounded <- copy(rates)
for (k in setdiff(names(prior)[vapply(prior,is.numeric,TRUE)],c("floxed_kmer_hits","other_kmer_hits"))) set(rounded,j=k,value=reported(rounded[[k]]))
checks <- list(check_columns(rounded,prior,"four-digit release",keys="library"))
# Compare provisional rows in print order by key, exact at archived digits.
logs <- readLines(file.path(study,"logs/rna_summary_provisional.log"))
old <- fread(text=paste(logs[2:25],collapse="\n"),sep=" ",na.strings="NaN")
early <- read("rna_provisional.tsv")
for (v in names(old)[vapply(old,is.numeric,TRUE)]) {
    x <- early[[v]]
    x[!is.na(x)] <- as.numeric(sprintf("%.3f",x[!is.na(x)]))
    set(early,j=v,value=x)
}
checks$early <- check_columns(early,old,"without EarlyMut2",keys="library")
# The second print after junction probabilities was a separate release.
p <- grep("^( +adult|P11_P12) +RNAseq",readLines(file.path(study,"logs/assemble_provisional.log")),value=TRUE)
p <- strsplit(trimws(p)," +")
b <- rbindlist(lapply(p,function(x) data.table(library=x[2],het_expected_5_13_reads=as.numeric(x[12]),
               p_observed_or_fewer_5_13_if_het=as.numeric(x[13]))))
early[,`:=`(het_expected_5_13_reads=round(het_expected_5_13_reads,3),
        p_observed_or_fewer_5_13_if_het=round(p_observed_or_fewer_5_13_if_het,3))]
checks$provisional <- check_columns(early[label=="control"],b,"provisional control Poisson odds",keys="library")
# The archived correlation is unrounded. Allow 1e-14 for log reductions
# and 1e-10 relative for the small P value from t rather than beta tails.
ref <- data.table(r=.9937697943496026,p=8.331077279601696e-13,max_log_gap=.11880621468390201)
r <- read("rna_against_bam.tsv")[inputs=="release"]
checks$r <- check_columns(r,ref,"log agreement",fields=c("r","max_log_gap"),tolerance=1e-14)
checks$p <- check_columns(r,ref,"Pearson probability",fields="p",relative=1e-10)
x <- read("control_junction_limits.tsv")[library=="RNAseqLateCtrl6"]
checks$mixed <- check_columns(x[,.(p=round(p_zero_mixed,3),expected=round(mutant_expected))],
                      data.table(p=.080,expected=16),"mixed odds and control count")
write_comparisons(checks,"90m.tsv")

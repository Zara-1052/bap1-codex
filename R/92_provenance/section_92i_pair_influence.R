# 92_provenance/section_92i_pair_influence.R
# How much of the adult H3K27me3 result depends on the July 25, 2024 collection?
# Unit  library, matched pair or collection date, kept distinct
# Inputs  25h pair contrasts and 25q date and library selection tables
# Outputs  92_provenance/tables/influence/ including all omissions and quiet shares
# Working directory  research/R. Rscript 92_provenance/section_92i_pair_influence.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
root <- "25_assays/tables"
out <- "92_provenance/tables/influence"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
suspect_date <- "2024-07-25"
suspect_pair <- paste0(suspect_date,"_p2")
pairs <- fread(file.path(root,"pairs/pair_table.tsv"))
dates <- fread(file.path(root,"selection/me3_selection_check.tsv"),colClasses=list(character="date"))
libraries <- fread(file.path(root,"selection/me3_selection_counts.tsv"),colClasses=list(character="date"))
fields <- c("me3_only_minus_quiet","active","ov_up","ub_other","me3_only","quiet")

# 92i.1  Is the unusual contrast driven by the mutant or its control? -----
# Compare each library's quiet and domain shares to the arithmetic
# genotype means. Keep these diagnostics separate from the pair tests.
libraries[,`:=`(quiet_share=quiet/readable,ctrl_adult_share=ctrl_adult/readable)]
libraries[,`:=`(log2_quiet_vs_genotype_mean=log2(quiet_share/mean(quiet_share)),
             log2_domain_vs_genotype_mean=log2(ctrl_adult_share/mean(ctrl_adult_share))),by=genotype]
print(libraries[date==suspect_date,.(name,quiet_share,ctrl_adult_share,log2_quiet_vs_genotype_mean,
                                       log2_domain_vs_genotype_mean)])
write_precise(libraries,file.path(out,"library_shares.tsv"))

# 92i.2  Compare one specified omission with all other possible omissions -
# The archival calculation averaged the printed pair values. Retain the
# full-precision historical measurements and the readable-only overlay
# correction from 25h as separate releases.
adult <- pairs[assay=="H3K27me3_adult" & route=="pairs"]
# In 25h the reported inputs use six significant figures. The later
# on-disk pair table applies five significant figures after subtraction.
# The omission script read that second export.
export <- copy(adult[release=="reported"])
export[,release:="pair_export"]
export[,(fields):=lapply(.SD,function(x) as.numeric(sprintf("%.5g",x))),.SDcols=fields]
adult <- rbind(adult,export)
long <- melt(adult,id.vars=c("release","unit"),measure.vars=fields,variable.name="contrast")
omit_each <- function(values,units) {
    stopifnot(length(values)>1L,!anyNA(values),!anyDuplicated(units))
    n <- length(units)
    means <- vapply(seq_len(n),function(i) mean(values[-i]),numeric(1))
    negative <- vapply(seq_len(n),function(i) sum(values[-i]<0),integer(1))
    data.table(omitted=units,value=values,n_remaining=n-1L,n_negative=negative,
        full=mean(values),excluding=means,percent_change=100*(means/mean(values)-1),
        minimum=min(means),maximum=max(means))
}
by_pair <- long[,omit_each(value,unit),by=.(release,contrast)]
print(by_pair[omitted==suspect_pair & contrast=="me3_only_minus_quiet"])
write_precise(by_pair,file.path(out,"all_pair_omissions.tsv"))

# 92i.3  Two pairs share a date, so a date receives a different weight ----
# Each set selects regions using a different peak definition. Recompute
# the domain-minus-quiet average after omitting an entire date.
by_date <- dates[,omit_each(domain_minus_quiet,date),by=set]
print(by_date[omitted==suspect_date])
write_precise(by_date,file.path(out,"all_date_omissions.tsv"))
cat("Saved",nrow(by_pair),"pair and",nrow(by_date),"date comparisons in",out,"\n")

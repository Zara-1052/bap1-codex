# 66_noncg/section_66a1e_control_precision.R
# How much information about CH controls survives in the sample sheet?
# Unit  one reported spike fraction and coverage per adult EM-seq pool
# Inputs  66a0 availability, 66a1 unrounded metadata and independent
#         lambda counts, pUC19 CpG positions in repos/new/puc19_cpg
# Outputs  66_noncg/tables/{control_rate_precision,control_CpG_recount,
#          control_CH_recount}.tsv
# Working directory  research/R
# Rscript 66_noncg/section_66a1e_control_precision.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
repo <- Sys.getenv("REPOS","/data2/codex/repos")
out <- "66_noncg/tables"
samples <- readRDS(file.path(out,"deep_meta_exact.rds"))
raw_files <- fread(file.path(out,"raw_CH_sources.tsv"))[method=="deep"]
root <- Sys.getenv("NONCG_RAW_DIR",file.path(repo,"emseq-repo/methylDackelExtracts"))
cpg <- file.path(repo,"new/puc19_cpg")
targets <- c(pUC19="plasmid_puc19c",lambda="phage_lambda")

# 66a1e.1  Separate an inferred numerator from an observed one -------------
# The archived shell summary weighted each site's printed methylKit
# percentage by coverage and displayed two decimal places. The sheet
# also stores a rate and depth. More than one integer count may be
# compatible with the coarser display if we assume whole protected reads.
plasmid <- samples[,.(sample_id,spike="pUC19",sites=puc19_ch_sites,coverage=puc19_ch_cov,
                      fraction=puc19_ch_rate,observed=NA_integer_)]
lambda <- samples[,.(sample_id,spike="lambda",sites=lambda_ch_sites,coverage=lambda_ch_cov,
                     fraction=lambda_ch_rate,observed=lambda_ch_meth)]
precision <- rbind(plasmid,lambda)
precision[, pct:=100*fraction]
precision[, printed_pct:=as.numeric(sprintf("%.2f",pct))]
precision[, integer_from_sheet:=round(fraction*coverage)]
precision[, nearest_from_display:=round(printed_pct*coverage/100)]
precision[, compatible_min:=ceiling((printed_pct-.005)*coverage/100)]
precision[, compatible_max:=ceiling((printed_pct+.005)*coverage/100)-1L]
precision[, n_possible:=compatible_max-compatible_min+1L]
stopifnot(all(abs(precision$fraction*precision$coverage-precision$integer_from_sheet)<1e-6),
          all(precision[spike=="lambda",observed==integer_from_sheet]),
          all(precision$integer_from_sheet>=precision$compatible_min &
              precision$integer_from_sheet<=precision$compatible_max))
print(precision[,.(sample_id,spike,printed_pct,coverage,observed,integer_from_sheet,
                   nearest_from_display,n_possible)])
write_precise(precision,file.path(out,"control_rate_precision.tsv"))

# 66a1e.2  Recompute weighted percentages at the retained pUC19 CpGs -------
# Coverage multiplied by the displayed percentage is generally not an
# exact integer. Also show the sum after rounding each site's numerator.
# These CpG records test the arithmetic on measured values. They cannot
# provide the missing CH strand measurements.
control_totals <- function(d) {
    stopifnot(all(d$coverage>=0),all(d$freqC>=0 & d$freqC<=100))
    estimate <- d$freqC/100*d$coverage
    data.table(sites=nrow(d),coverage=sum(as.numeric(d$coverage)),
        weighted_protected=sum(estimate),rounded_protected=sum(round(estimate)))
}
cpg_results <- list()
for (id in samples$sample_id) {
    file <- Sys.glob(file.path(cpg,paste0("*_adult_",id,"_*_pUC19_CpG.tsv")))
    stopifnot(length(file)==1L)
    records <- fread(file)
    stopifnot(all(records$chr=="plasmid_puc19c"),!anyDuplicated(records$base))
    cpg_results[[id]] <- cbind(data.table(sample_id=id,path=file),control_totals(records))
}
cpg_rates <- rbindlist(cpg_results)
cpg_rates[, weighted_pct:=100*weighted_protected/coverage]
cpg_rates[, rounded_count_pct:=100*rounded_protected/coverage]
cpg_rates[, sheet_pct:=100*samples$puc19_cpg_rate[match(sample_id,samples$sample_id)]]
print(cpg_rates[,.(sample_id,sites,coverage,weighted_pct,rounded_count_pct,sheet_pct)])
write_precise(cpg_rates,file.path(out,"control_CpG_recount.tsv"))

# 66a1e.3  Apply the original CH arithmetic when both inputs exist --------
# Scan the compressed source in bounded groups. Require the actual
# CHG and CHH files from that same pool. Keep unavailable pairs missing.
read_controls <- function(path) {
    con <- gzfile(path,"rt")
    on.exit(close(con))
    header <- readLines(con,n=1)
    stopifnot(startsWith(header,"chrBase"))
    records <- list()
    repeat {
        lines <- readLines(con,n=500000L)
        if (!length(lines)) break
        use <- grepl("\t(phage_lambda|plasmid_puc19c)\t",lines)
        if (!any(use)) next
        part <- fread(text=paste0(paste(lines[use],collapse="\n"),"\n"),sep="\t",header=FALSE,
                      select=c(2L,5L,6L),col.names=c("chr","coverage","freqC"))
        records[[length(records)+1L]] <- part
    }
    rbindlist(records)
}
recount <- list()
for (id in samples$sample_id) {
    paths <- file.path(root,raw_files[sample==id,source])
    stopifnot(length(paths)==2L)
    available <- all(file.exists(paths))
    if (available) calls <- rbindlist(lapply(paths,read_controls))
    for (spike in names(targets)) {
        sums <- if (available) control_totals(calls[chr==targets[[spike]]]) else
            data.table(sites=NA_integer_,coverage=NA_real_,weighted_protected=NA_real_,rounded_protected=NA_real_)
        recount[[paste(id,spike)]] <- cbind(data.table(sample_id=id,spike,available),sums)
    }
}
ch <- rbindlist(recount)
ch[, weighted_pct:=100*weighted_protected/coverage]
ch[, rounded_count_pct:=100*rounded_protected/coverage]
print(ch[, .N, by=.(available,spike)])
write_precise(ch,file.path(out,"control_CH_recount.tsv"))
cat("Saved the precision of external control rates and eligible recounts in",out,"\n")

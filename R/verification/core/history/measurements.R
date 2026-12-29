# Rscript verification/core/history/measurements.R
# The same count and profile calculations accompanied different
# checkpoints. Identify which estimates existed before the edits.
# Compare archived output here, outside the numerical sections.
source("verification/external/estimates.R")
source("shared/precision.R")
folder <- "verification/core/history"

# 1. The earlier count comparison stopped after chromosome 10. The
# next one logged all 19 before the metadata variable was overwritten
# with a path. Each printed integer is a separate receipt.
by_site <- read_tsv("01_measurements/tables/aligned.tsv")
by_sample <- read_tsv("01_measurements/tables/comparisons_by_chr.tsv")
compare_block <- function(log) {
    input <- readLines(file.path("../logs",paste0(log,".log")),warn=FALSE)
    rows <- grep("^chr[0-9]+ counts on shared sites ",input,value=TRUE)
    values <- do.call(rbind,lapply(rows,function(s)
        as.numeric(regmatches(s,gregexpr("[0-9]+",s))[[1]])))
    stopifnot(ncol(values)==11L)
    chr <- paste0("chr",values[,1])
    observed <- by_site[match(chr,by_site$chrom),]
    per_sample <- t(vapply(chr,function(x) by_sample$either_fraction[by_sample$chrom==x],numeric(8)))
    own <- cbind(observed$both,observed$absent_adult_new,per_sample)
    stopifnot(!anyNA(own),identical(chr,observed$chrom))
    data.frame(log,chrom=chr,shared=own[,1],lost=own[,2],library_check_count=ncol(per_sample),
        differences=rowSums(own!=values[,-1,drop=FALSE]))
}
first <- compare_block("adult_release_comparison")
second <- compare_block("adult_release_verified_part1")
replay <- rbind(first,second)
write_precise(replay,file.path(folder,"count_restarts.tsv"))
print(aggregate(cbind(shared,lost,differences)~log,replay,sum))
stopifnot(nrow(first)==10,nrow(second)==19,all(replay$differences==0))

# 2. The second check used the pathname of a checkpoint as though it
# were the sample-indexed metadata table. Recreate that lookup on the
# final file path only, then inspect the corrected library-level table.
last <- file.path("chr19_qc","check.json")
attempt <- tryCatch(last[["modality_summary_cg_autosomes_mc"]],error=conditionMessage)
print(attempt)
stopifnot(is.character(attempt),length(attempt)==1L)
totals <- read_tsv("01_measurements/tables/summaries.tsv")
print(totals[c("sample_id","mc_diff","hmc_diff")])

# 3. At a95f96c2 the flank measured on the paired center support did
# not yet have its own label. The paired difference already existed.
# Recreate the earlier output set explicitly. Same 10-digit rounding
# tolerance and t quantile allowance as check_41gj.R. Keys, directions,
# eligibility and threshold crossings must be exact.
receipts <- read.delim(file.path(folder,"development_archive.tsv"))
keys <- list(tracks=c("track","method"),contrasts=c("mark","stage","method"),
    interactions=c("mark","younger_stage","method"),CG=c("region","mark","class","stage"),
    CG_libraries=c("region","mark","class","sample"))
comparisons <- list()
inventory <- list()
for (panel in c("frank","zic")) {
    for (table in names(keys)) {
        label <- paste(panel,table,sep="_")
        name <- paste0(label,".tsv.gz")
        reference <- file.path(folder,"a95f96c2",name)
        stopifnot(digest::digest(file=reference,algo="sha256")==
            receipts$sha256[match(name,receipts$file)])
        earlier <- read_tsv(reference)
        complete <- read_tsv(file.path("41_development/tables",name))
        keep <- rep(TRUE,nrow(complete))
        if(table %in% c("CG","CG_libraries")) keep <- complete$region!="flank_matched"
        inventory[[label]] <- data.frame(panel,table,first=nrow(earlier),later=nrow(complete),
            added_flank_matched=sum(!keep))
        comparisons[[label]] <- compare_estimates(complete[keep,],earlier,label,
            c("panel","subset","window",keys[[table]]),
            c(effect_fields,"early_signal","late_signal","value"),atol=2e-10,rtol=5.1e-10)
    }
}
record <- do.call(rbind,inventory)
write_precise(record,file.path(folder,"development_versions.tsv"))
print(record)
save_comparison(do.call(rbind,comparisons),file.path(folder,"development_fields.tsv"))

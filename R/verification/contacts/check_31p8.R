# Check all finite-population predictions and one actual draw from
# every regenerated stream. The universe is inferred, not serialized.
source("verification/contacts/compare.R")
source("31_panels/historical/crosswise_inputs.R")
panels <- readRDS(file.path(out,"panels.rds"))
pools <- readRDS(file.path(out,"populations.rds"))
design <- fread(file.path(out,"new_streams.tsv"))
estimated <- fread(file.path(out,"expected_candidates.tsv"))
measured <- fread(file.path(out,"statistics.tsv"))
keys <- c("archive","source","target")
comparison <- merge(estimated,measured,by=keys)
comparison[, `:=`(error_in_SE=(expected-mean)/(null_sd/100),relative_sd=sd/null_sd-1)]
support <- comparison[,.(n=.N,maximum= max(abs(error_in_SE)),sd_change=max(abs(relative_sd))),by=.(archive,policy,chosen)]
print(support)
write_precise(support,"verification/contacts/31p8_populations.tsv")
checks <- list()
for (i in seq_len(nrow(design))) {
    task <- design[i]
    stored <- readRDS(file.path(out,"draws",paste0(task$archive,"_",task$position,".rds")))
    d <- panels[[task$archive]]
    a <- d$query[[task$source]]
    versions <- if (is.null(stored$corrected)) "initial" else c("initial","corrected")
    for (version in versions) {
        sample <- stored[[version]]$example
        if (stored$method=="resampleRegions") {
            stopifnot(!anyDuplicated(sample))
            selected <- pools[[task$archive]]$universe[sample]
        } else {
            chr <- sample%/%2e8+1L
            left <- sample-(chr-1L)*2e8
            selected <- data.table(chrom=autosomes[chr],start=as.integer(left),
                           end=as.integer(left+a$end-a$start))
            if (version=="corrected" && stored$method=="randomizeRegionsMasked") {
                stopifnot(!any(hits(selected,mask)))
            }
        }
        x <- as_ranges(selected)
        direct <- vapply(d$target,function(t) sum(countOverlaps(x,as_ranges(t))),0)
        tag <- paste(task$archive,task$source,version)
        checks[[tag]] <- check_columns(list(hits=direct),list(hits=stored[[version]]$values[1L,]),tag)
    }
}
write_comparisons(checks,"31p8.tsv")

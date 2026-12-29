# Recompute every fragment coordinate, count and written bias. Direct
# count and eligibility comparisons are exact, including thinned totals.
source("verification/contacts/trans_checks.R")
anchors <- fread(file.path(out,"anchor_bins.tsv"))
counts <- fread(file.path(out,"anchor_counts.tsv"))
tests <- list()
tests$selection <- check_columns(counts,fread(file.path(snap,"F7_manifest.csv")),
                         "anchor support","tp",fields = c("ulr","k27_added","anchors"))
for (stage in c("adult","P13")) {
    original <- fread(file.path(legacy,stage,"anchors_100kb.bed"),header = FALSE,
                      col.names = c("chrom","start","end"))
    tests[[stage]] <- check_columns(anchors[age == stage],original,paste(stage,"anchor membership"))
}
raw <- fread(file.path(out,"raw_depth.tsv"))
for (name in samples$id) {
    d <- readRDS(file.path(out,"prepared",paste0(name,".rds")))
    expected <- jsonlite::read_json(file.path(snap,paste0(name,"_run.json")),simplifyVector = TRUE)
    tests[[name]] <- check_columns(cbind(d$summary,bins_kept = sum(d$bins$kept)),
               as.data.table(expected),paste(name,"depth match"),fields = c("thin_frac","bins_kept","pairs","inter_pairs"))
    stopifnot(expected$seed == 42L,
              expected$trans_ctrl == raw[age == expected$tp & group == "ctrl",inter_sum],
              expected$trans_mut == raw[age == expected$tp & group == "mut",inter_sum])
    for (version in c("raw","matched")) {
        files <- run_files(name,version)
        tag <- paste(name,version)
        record <- read_record(files$log)
        if (version == "raw") {
            x <- d$bins[autosome == TRUE,.(chrom,mid,bias = raw_bias_written,coverage = full_coverage,
                                         flag = as.integer(finite))]
            totals <- raw[id == name]
        } else {
            x <- d$bins[kept == TRUE,.(chrom,mid,bias = matched_bias_written,coverage = matched_coverage,flag = 1L)]
            totals <- copy(d$summary)
            totals[, intra_pairs := pairs-inter_pairs]
        }
        original <- fread(files$bias,header = FALSE,col.names = c("chrom","mid","bias"))
        f <- fread(files$fragments,header = FALSE,col.names = c("chrom","zero","mid","coverage","flag"))
        stopifnot(all(f$zero==0L))
        tests[[paste(tag,"bias")]] <- check_columns(x,original,paste(tag,"bias"))
        tests[[paste(tag,"coverage")]] <- check_columns(x,f,paste(tag,"fragment"),
                                            fields = c("chrom","mid","coverage","flag"))
        tests[[paste(tag,"totals")]] <- check_columns(totals,record,paste(tag,"totals"),
                                            fields = c("intra_pairs","intra_sum","inter_pairs","inter_sum"))
    }
}
write_comparisons(tests,"39p123.tsv")

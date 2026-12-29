# 39_contact_reviews/section_39k1_mark_profiles.R
# Do H2AK119ub, H3K27me3 and PC1 differ at the same strong and ordinary sites?
# Unit  a 25 kb measurement and a within-library group comparison
# Inputs  39g1–2 grid and controls, 02b native signals, 03a PC1, 24 scale date map
# Outputs  39_contact_reviews/tables/{marks_by_library.tsv,review_mark_signals.rds,
#          review_mark_sources.tsv,review_pc1_support.tsv.gz,mark_overlap.tsv}
# Working directory  research/R. Rscript 39_contact_reviews/section_39k1_mark_profiles.R
# On EC2 set BAP1_BINS to the complete regenerated 02b directory.

suppressPackageStartupMessages(library(data.table))
source("39_contact_reviews/histone_panels.R")
setDTthreads(1L)
out <- "39_contact_reviews/tables"
signal_dir <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
track_table <- fread("02_chromatin_signals/tables/individual_tracks.tsv")
dates <- fread("24_scale/tables/p99_other_marks.tsv", colClasses = c(date = "character"))
grid <- readRDS(file.path(out,"grid.rds"))
references <- readRDS(file.path(out,"control_signal.rds"))
samples <- track_table[role == "primary" & mark %in% c("me3","ub") & stage %in% c("P12","adult")]
stopifnot(nrow(samples) == 36L, !anyDuplicated(samples$track), !anyDuplicated(dates$track))

# 39k1.1  Fix collection labels before fitting differences ----------------
# P12 controls and mutants have two acquisition dates encoded by batch.
# For adults the source filenames link to the independently recovered
# date map in 24. A mismatch would incorrectly pair collection effects.
samples[, collection := as.character(batch)]
adult <- which(samples$stage == "adult")
recovered <- dates[match(basename(samples$path[adult]), track)]
stopifnot(identical(recovered$genotype, samples$condition[adult]))
set(samples, i = adult, j = "collection", value = recovered$date)
print(samples[, .N, by = .(mark, stage, collection, condition)])
valid <- which(grid$valid)
stopifnot(identical(valid,references$valid_rows))
control_sets <- list(adult = grid$adult_me3_percent, P12 = grid$P12_me3_percent)
labels <- lapply(control_sets, function(percent) {
    top <- is.finite(percent) & percent <= .5
    other <- is.finite(percent) & percent > 2.5 & percent <= 12
    stopifnot(sum(top) == 430L, sum(other) == 8179L)
    list(top = top, other = other)
})
stopifnot(all(labels$adult$top == grid$hub), all(labels$P12$top == grid$early_hub))
overlap <- grid[, .(strong_at_both_ages = sum(hub & early_hub), strong_ac_and_me3 = sum(hub & ac_top))]
print(overlap)
write_precise(overlap,file.path(out,"mark_overlap.tsv"))

# 39k1.2  Average the 500 signal values in each complete 25 kb window ----
# When H3K27me3 is the outcome, select sites in the opposite age. Both
# age definitions are available for H2AK119ub. The within-library ratio
# cancels a constant multiplier, but not a locus-specific recovery bias.
masks <- list(complete = grid$valid, no_Hox = grid$valid & !grid$hox)
values <- matrix(NA_real_,length(valid),nrow(samples),dimnames = list(NULL,samples$track))
measurements <- list()
for (i in seq_len(nrow(samples))) {
    row <- samples[i]
    key <- row$track
    check <- readRDS(file.path(signal_dir,paste0(key,".rds")))
    stopifnot(row$sha256 == check$source,
              unname(check$check) == unname(tools::md5sum(file.path(signal_dir,paste0(key,".h5")))))
    signal <- if (key %in% names(references$signals)) references$signals[[key]] else track_means_25(key,grid,signal_dir)
    values[, i] <- signal[valid]
    for (reference in names(labels)) {
        if (row$mark == "me3" && row$stage == reference) next
        for (mask in names(masks)) {
            high <- labels[[reference]]$top & masks[[mask]]
            low <- labels[[reference]]$other & masks[[mask]]
            a <- mean(signal[high])
            b <- mean(signal[low])
            stopifnot(a > 0, b > 0)
            measurements[[length(measurements)+1L]] <- data.table(stage = row$stage, reference,
               assay = row$mark, track = key, condition = row$condition, batch = row$collection, mask,
               n_top = sum(high), n_other = sum(low), top = a, other = b, value = log2(a/b))
        }
    }
    cat(key,row$collection, "measured in",nrow(values),"windows\n")
}
saveRDS(list(grid_rows = valid, labels = labels, signals = values, samples = samples),
        file.path(out,"review_mark_signals.rds"))
write_precise(samples[, .(track, stage, mark, condition, collection, path, sha256)],
              file.path(out,"review_mark_sources.tsv"))

# 39k1.3  A signed PC1 can cross zero. Subtract the two group means -------
# A missing PC1 requires omitting that bin in every library of the
# corresponding age. Retain the original per-age support, before joining ages.
coverage <- grid[, .(chrom,start,end,valid)]
for (age in c("P13","adult")) {
    data <- fread(file.path("03_regions/tables",paste0(age,"_pc1.tsv.gz")))
    fields <- paste0(rep(c("ctrl","mut"),each=3),"_M",1:3)
    stopifnot(!anyDuplicated(data,by = c("chrom","start")))
    aligned <- data[grid[, .(chrom,start)],on = .(chrom,start)]
    present <- complete.cases(aligned[, ..fields])
    set(coverage,j = age,value = present)
    for (reference in names(labels)) for (mask in names(masks)) {
        high <- labels[[reference]]$top & masks[[mask]] & present
        low <- labels[[reference]]$other & masks[[mask]] & present
        for (name in fields) {
            a <- mean(aligned[[name]][high])
            b <- mean(aligned[[name]][low])
            measurements[[length(measurements)+1L]] <- data.table(stage = age, reference, assay = "pc1",
                track = paste(age,name,sep = "_"), condition = sub("_.*","",name), batch = "one", mask,
                n_top = sum(high), n_other = sum(low), top = a, other = b, value = a - b)
        }
    }
}
summary <- rbindlist(measurements)
print(summary[stage == "adult" & reference == "adult" & mask == "complete" & assay == "ub"])
write_precise(coverage,file.path(out,"review_pc1_support.tsv.gz"))
write_precise(summary,file.path(out,"marks_by_library.tsv"))
cat("Saved",nrow(summary),"library measurements in",out,"\n")

# 37_nuclear/section_37r2_compare_histories.R
# Where the normal rankings differ, do they distinguish different Bap1 responses?
# Unit  a timing contrast within each Bap1 library, preserving reference assignment
# Inputs  37r1 scores, 37m1 groups and 41/42 lab measurements
# Outputs  37_nuclear/tables/normal_{effects,pools,comparisons,balance}.tsv.gz,
#          normal_{panel}_groups.rds and normal_exclusions.tsv
# Working directory  research/R. Rscript 37_nuclear/section_37r2_compare_histories.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
source("shared/precision.R")
source("37_nuclear/normal_history.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
tracks <- nuclear_tracks()
retained <- tracks[tracks$mark %in% history_marks, ]
pools <- dna_pools()
effects <- library_rows <- direct <- balance <- omitted <- list()
minimum <- 30L
for (label in c("lineage", "frank")) {
    panel <- fixed_timing(label, out, retained)
    scores <- readRDS(file.path(out, paste0("normal_", label, "_all.rds")))
    stopifnot(identical(scores$source_index, panel$sites$source_index))
    rows <- which(scores$d8 >= .15)
    d <- scores[rows]

    # 37r2.1  First test the overlap of the two extreme groups. Their
    # very small discordant subset is retained even when a fit is withheld.
    choices <- history_assignments(d)
    stopifnot(all(choices$Zhao$value == d$time_group))
    print(table(Zhao = choices$Zhao$value, Frank = choices$Frank$value))
    groups <- libraries <- list()
    for (id in names(choices)) {
        item <- choices[[id]]
        high <- which(item$value == 1L)
        low <- which(item$value == -1L)
        tag <- data.table(panel = label, reference = item$reference, rule = item$rule, high = length(high), low = length(low))
        if (min(length(high), length(low)) < minimum) {
            print(tag)
            omitted[[paste(label, id)]] <- tag
            next
        }
        groups[[id]] <- data.table(d[, .(chrom, center, source_index)], panel = label, reference = item$reference,
                                   rule = item$rule, value = item$value)
        fields <- c(histories, "d8", "d4", "d14", "Frank_P7", "Frank_P60", "Frank_strength", "Zhao_strength", "Laas_strength")
        balance[[paste(label, id)]] <- rbindlist(lapply(fields, function(field) {
            v <- d[[field]]
            cbind(tag, data.table(measure = field, mean_high = mean(v[high]), mean_low = mean(v[low]),
                                  med_high = median(v[high]), med_low = median(v[low])))
        }))
        y <- group_libraries(panel$signal, panel$dna, rows[high], rows[low], retained, pools)
        y <- history_library_labels(y, pools)
        libraries[[id]] <- cbind(y[, .(mark, stage, track, condition, batch, contrast, method, label)], tag)
    }
    saveRDS(rbindlist(groups), file.path(out, paste0("normal_", label, "_groups.rds")))
    saveRDS(choices, file.path(out, paste0("normal_", label, "_assignments.rds")))
    library_rows[[label]] <- rbindlist(libraries)
    fit <- library_tests(library_rows[[label]], retained, pools, names(tag), by_batch = FALSE)
    setnames(fit, "age", "stage")
    effects[[label]] <- fit
    print(fit[mark == "ac" & stage == "adult" & method == "ratio", .(reference, rule, high, low, delta)])

    # 37r2.2  Direct comparison on exactly the same biological libraries
    # removes their common baseline before estimating the genotype effect.
    for (pair in combn(histories, 2L, simplify = FALSE)) {
        first <- libraries[[pair[1]]]
        second <- libraries[[pair[2]]]
        stopifnot(identical(first[, .(track, mark, method)], second[, .(track, mark, method)]))
        difference <- data.table(panel = label, first = pair[1], second = pair[2],
               track = first$track, method = first$method, mark = first$mark, contrast = first$contrast - second$contrast)
        z <- library_tests(difference, retained, pools, c("panel", "first", "second"), by_batch = FALSE)
        setnames(z, "age", "stage")
        direct[[paste(label, pair[1], pair[2])]] <- z
    }
}
write_precise(rbindlist(effects), file.path(out, "normal_effects.tsv.gz"))
write_precise(rbindlist(library_rows), file.path(out, "normal_pools.tsv.gz"))
write_precise(rbindlist(direct), file.path(out, "normal_comparisons.tsv.gz"))
write_precise(rbindlist(balance), file.path(out, "normal_balance.tsv.gz"))
write_precise(rbindlist(omitted), file.path(out, "normal_exclusions.tsv"))
cat("Saved normalized reference assignments, comparisons and exclusions in", out, "\n")

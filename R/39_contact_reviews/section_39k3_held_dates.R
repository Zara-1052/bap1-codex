# 39_contact_reviews/section_39k3_held_dates.R
# Does same-age H3K27me3 differ when an entire collection is withheld from selection?
# Unit  a control-defined percentile class and an independent date's mark ratio
# Inputs  39k1 all H3K27me3 signals, collection assignments and Hox masks
# Outputs  39_contact_reviews/tables/{held_mark.tsv,held_mark_by_library.tsv,
#          held_mark_design.rds,held_mark_average.tsv}
# Working directory  research/R. Rscript 39_contact_reviews/section_39k3_held_dates.R

suppressPackageStartupMessages(library(data.table))
source("39_contact_reviews/histone_panels.R")
setDTthreads(1L)
out <- "39_contact_reviews/tables"
data <- readRDS(file.path(out,"review_mark_signals.rds"))
grid <- readRDS(file.path(out,"grid.rds"))
samples <- data$samples[mark == "me3"]
masks <- list(complete = grid$valid[data$grid_rows], no_Hox = !grid$hox[data$grid_rows])
stopifnot(nrow(samples) == 16L, all(masks$complete))

# 39k3.1  Recompute the selecting ranks after removing each whole date ----
# Dropping an experimental collection changes both selecting controls
# and the number of independent held-out replicates. Keep membership
# and track IDs separate for every date.
studies <- measurements <- estimates <- list()
for (age in c("P12","adult")) {
    catalog <- samples[stage == age]
    original <- data$labels[[age]]$top[data$grid_rows]
    full <- control_ranks(data$signals[,catalog[condition == "ctrl", track], drop = FALSE])
    stopifnot(all((full$percent <= .5) == original))
    for (date in sort(unique(catalog$collection),method = "radix")) {
        selecting <- catalog[condition == "ctrl" & collection != date, track]
        test <- catalog[collection == date]
        stopifnot(!length(intersect(selecting, test$track)))
        order <- control_ranks(data$signals[,selecting,drop = FALSE])
        high <- order$percent <= .5
        low <- order$percent > 2.5 & order$percent <= 12
        overlap <- sum(high & original)
        stopifnot(sum(high) == 430L, sum(low) == 8179L)
        studies[[paste(age,date)]] <- list(selecting = selecting, held = test$track,
                 rank = order$percent, top = high, other = low)
        cat(age,date,"retained",overlap,"full-reference strong windows\n")

        # 39k3.2  Estimate the within-library ratio only on held-out tracks
        # In the no-Hox comparison, remove these sites after ranking.
        for (mask in names(masks)) {
            keep <- masks[[mask]]
            a <- colMeans(data$signals[high & keep,test$track,drop = FALSE])
            b <- colMeans(data$signals[low & keep,test$track,drop = FALSE])
            ratio <- log2(a/b)
            ctrl <- mean(ratio[test$condition == "ctrl"])
            mut <- mean(ratio[test$condition == "mut"])
            measurements[[length(measurements)+1L]] <- data.table(stage = age,held_date = date,mask,
                   condition = test$condition,track = test$track,n_top = sum(high & keep),n_other = sum(low & keep),
                   top = a, other = b, log_ratio = ratio)
            estimates[[length(estimates)+1L]] <- data.table(stage = age,held_date = date,mask,
                   n_select = length(selecting),n_ctrl = sum(test$condition == "ctrl"),
                   top_overlap = overlap,ctrl,mut,delta = mut-ctrl)
        }
    }
}

# 39k3.3  Compare equal weight per date and per measured library ----------
# A collection contributing two controls has twice the influence under
# the second calculation. Neither denominator supplies extra animals.
results <- rbindlist(estimates)
average <- results[, .(dates = .N, equal_date = mean(delta), equal_library = weighted.mean(delta,n_ctrl)),
                   keyby = .(stage,mask)]
print(results)
print(average)
saveRDS(list(grid_rows = data$grid_rows,studies = studies),file.path(out,"held_mark_design.rds"))
write_precise(results,file.path(out,"held_mark.tsv"))
write_precise(rbindlist(measurements),file.path(out,"held_mark_by_library.tsv"))
write_precise(average,file.path(out,"held_mark_average.tsv"))
cat("Saved",nrow(results),"date and Hox comparisons in",out,"\n")

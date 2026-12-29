# 66_noncg/section_66q7_merged_holdout.R
# Does pilot CA help predict GST Fold beyond the earlier merged profiles?
# Unit  an autosomal GST test outside Cre, one chemistry and one window
# Inputs  66e1–e3 pilot intervals and counts, 66q6 merged track comparisons
# Outputs  66_noncg/tables/legacy_{heldout,added}.tsv and legacy_folds.rds
# Working directory  research/R. Rscript 66_noncg/section_66q7_merged_holdout.R

suppressPackageStartupMessages(library(data.table))
source("shared/decimal_input.R")
source("shared/precision.R")
source("66_noncg/pilot_measurements.R")
source("66_noncg/chromosome_prediction.R")
setDTthreads(1L)
out <- "66_noncg/tables"
marks <- readRDS(file.path(out,"legacy_signals.rds"))
change <- readRDS(file.path(out,"legacy_predictors.rds"))$change
regions <- readRDS(file.path(out,"pilot_regions.rds"))
contexts <- c("CA","CAC","CC","CTC")

# 66q7.1  Match GST windows and use the pilot version of the Fold outcome
# The original pilot table retained twelve significant digits. Compare
# that response to the older GST table before fitting any prediction.
keys <- c("chr","start","end")
labels <- as.data.table(tsv_decimal(file.path(out,"pilot_regions.tsv.gz"),
                     c(keys,"feature","cre","row","Fold")))
gst <- labels[feature == "GST401" & !cre, .(chr,start,end,row,Fold)]
unmatched <- gst[!marks, on = keys]
if (nrow(unmatched)) { print(unmatched[1]); stop("Missing GST profile") }
stopifnot(!anyDuplicated(gst, by = keys), !anyDuplicated(marks, by = keys))
peaks <- marks[gst, on = keys]
peaks[, chrom := as.integer(sub("^chr","",chr))]
peaks[, fold5 := (chrom - 1L) %% 5L]
stopifnot(identical(peaks$row, gst$row), max(abs(peaks$prior_Fold - peaks$Fold)) < 1e-9)
print(peaks[1:3, .(row,chr,start,end,Fold,prior_Fold,fold5)])
cat(nrow(peaks),"tested autosomal GST intervals outside the Cre mask\n")

# 66q7.2  Build the three rings and two expanded windows from raw counts
# central2k adds 1 kb to each edge. local10k adds 5 kb. Their true lengths
# also include the original peak width, which can exceed 401 bp.
read_ring <- function(zone) {
    x <- pilot_zone(regions, zone)
    lapply(x, function(v) v[gst$row + 1L, , , drop = FALSE])
}
core <- read_pilot_core(gst$row)
adjacent <- read_ring("adjacent1")
near <- read_ring("near1to5")
windows <- list(adjacent1 = adjacent, near1to5 = near, local5to20 = read_ring("local5to20"),
                core = core, central2k = Map("+",core,adjacent))
windows$local10k <- Map("+",windows$central2k,near)
print(windows$core$n[1, , ])
print(windows$central2k$n[1, , ])

# 66q7.3  Compare models on the same held-out peaks
# Restrict once for CA alone and again for complete CA, CAC, CC and CTC.
# The joint label means a common set, with each context added separately.
# Hold out whole chromosomes and retrain the scaling in each fold.
test_contexts <- function(d, labels, meta) {
    models <- change
    comparisons <- list()
    for (label in labels) {
        delta <- paste0(label,"_diff")
        level <- paste0(label,"_mid")
        name <- paste0("both_", label)
        before <- paste0(name,"_level")
        after <- paste0(name,"_level_diff")
        models[[label]] <- delta
        models[[name]] <- c(change$both,delta)
        models[[before]] <- c(change$both,level)
        models[[after]] <- c(change$both,level,delta)
        comparisons[[label]] <- data.table(smaller = c("both","both",before),larger = c(name,after,after))
    }
    fields <- c(paste0(labels,"_mid"),paste0(labels,"_diff"))
    include <- complete.cases(d[, ..fields])
    sample <- d[include]
    fit <- crossfit_genome(sample,models,"Fold")
    errors <- prediction_stats(fit$y,fit$predicted,sample$chrom,rbindlist(comparisons),meta)
    evidence <- list(keys = meta, included = sample$row, training = fit$audit,
                     errors = errors$squared_errors, n = errors$size, denominator = errors$omitted_variance)
    list(model = errors$summary, gain = errors$gain, details = evidence)
}

fits <- list()
for (method in pilot_methods) for (zone in names(windows)) {
    z <- windows[[zone]]
    tracks <- paste(method,pilot_mice,sep = "_")
    for (label in contexts) {
        count <- sum_context(z$n,label)[,tracks]
        total <- sum_context(z$m,label)[,tracks]
        rate <- protected_percent(count,total)
        # Missing measurements in any mouse make both quantities missing.
        peaks[, (paste0(label,"_diff")) := (rate[,3] + rate[,4]) / 2 - (rate[,1] + rate[,2]) / 2]
        peaks[, (paste0(label,"_mid")) := (rate[,1] + rate[,2] + rate[,3] + rate[,4]) / 4]
    }
    for (comparison in c("CA","joint")) {
        labels <- if (comparison == "CA") "CA" else contexts
        id <- paste(method,zone,comparison)
        meta <- data.table(method,zone,comparison)
        fits[[id]] <- test_contexts(peaks,labels,meta)
        print(fits[[id]]$gain[larger == "both_CA", .(method,zone,comparison,n,R2_gain,jack_low,jack_high)])
    }
}
write_precise(rbindlist(lapply(fits,"[[","model")),file.path(out,"legacy_heldout.tsv"))
write_precise(rbindlist(lapply(fits,"[[","gain")),file.path(out,"legacy_added.tsv"))
saveRDS(list(coordinates = peaks[,.(chr,start,end,row,Fold,fold5)], fits = lapply(fits,"[[","details")),
        file.path(out,"legacy_folds.rds"))
cat("Saved merged-profile holdouts and added information in",out,"\n")

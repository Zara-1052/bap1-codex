# 39_contact_reviews/section_39i3_excess.R
# Could a uniform loss of the excess above independence explain all distance bands?
# Unit  log₂ of positive excess contact preference in one library
# Inputs  39i1 per-library counts and endpoint-conditioned expectations
# Outputs  39_contact_reviews/tables/{excess.tsv,excess_eligible.tsv,excess_samples.tsv}
# Working directory  research/R. Rscript 39_contact_reviews/section_39i3_excess.R

suppressPackageStartupMessages(library(data.table))
source("39_contact_reviews/library_preferences.R")
setDTthreads(1L)
out <- "39_contact_reviews/tables"
values <- fread(file.path(out,"by_library.tsv"))
chosen <- values[panel %in% review_panels]
keys <- c("panel","band","scheme")

# 39i3.1  First subtract the unit reference, then compare log excess -------
# Ordinary preference and excess use different denominators. Excess
# is unstable near one and is undefined on this log scale at or below it.
chosen[, excess := observed / conditional - 1]
wide <- dcast(chosen, panel + band + scheme ~ sample, value.var = "excess")
wide[, minimum := do.call(pmin, .SD), .SDcols = review_samples]
wide[, eligible := minimum > 0]
print(wide[eligible == FALSE, .(panel, band, scheme, minimum)])
write_precise(wide,file.path(out,"excess_eligible.tsv"))
included <- wide[eligible == TRUE]
matrix <- log2(as.matrix(included[, ..review_samples]))

# 39i3.2  Contrast short with long or trans and strong with other panels --
# Subtract matched log values within each library. Keep all comparisons
# on which all twelve observations are available.
tests <- list()
for (i in seq_len(nrow(included))) {
    label <- included$panel[i]
    distance <- included$band[i]
    version <- included$scheme[i]
    candidate <- function(other, band, name, group, contrast) {
        j <- which(included$panel == other & included$band == band & included$scheme == version)
        if (!length(j)) return(NULL)
        stopifnot(length(j) == 1L)
        value <- if (contrast == "single") matrix[i, ] else matrix[i, ] - matrix[j, ]
        cbind(data.table(panel = name, band = group, scheme = version, contrast),
              as.data.table(as.list(value)))
    }
    tests[[length(tests)+1L]] <- candidate(label,distance,label,distance,"single")
    if (distance == "short") for (other in c("long","trans")) {
        tests[[length(tests)+1L]] <- candidate(label,other,label,paste("short minus",other),"range")
    }
    if (label == "hub") for (panel in c("ordinary","ac_top")) {
        tests[[length(tests)+1L]] <- candidate(panel,distance,paste("hub minus",panel),distance,"between")
    }
}
by_sample <- rbindlist(tests)
results <- rbindlist(lapply(rownames(review_changes), function(comp) {
    test <- library_comparison(as.matrix(by_sample[, ..review_samples]),comp)
    cbind(by_sample[, .(panel,band,scheme,contrast)],test)
}))
results[, `:=`(ratio_excess = 2^delta_log2, min95 = 2^lo, max95 = 2^hi)]
print(results[comparison == "adult" & scheme == "balanced" & contrast == "single",
              .(panel,band,ratio_excess,min95,max95)])
write_precise(by_sample,file.path(out,"excess_samples.tsv"))
write_precise(results,file.path(out,"excess.tsv"))
cat("Saved", nrow(results), "positive-excess estimates in",out,"\n")

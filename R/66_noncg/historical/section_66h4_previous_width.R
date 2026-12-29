# 66_noncg/historical/section_66h4_previous_width.R
# What changed when the 401 bp criterion was enforced on GST summit classes?
# Unit  a locus in the earlier or later GST group, for both pilot chemistries
# Inputs  66g2 features, 66h1 matched positions and 66h2 corrected results
# Outputs  66_noncg/historical/{pilot_pair_summary.tsv.gz,gst_width_changes.tsv,
#          gst_wide.tsv,gst_width_memberships.rds}
# Working directory  research/R. Rscript 66_noncg/historical/section_66h4_previous_width.R
# Historical alternative. The regular matched study uses 66h2.

suppressPackageStartupMessages(library(data.table))
source("66_noncg/paired_windows.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/historical"
current <- fread("66_noncg/tables/pilot_pair_summary.tsv.gz")
gst <- read_features("GST401", paired_fields)
contexts <- list(CAC = "CAC", CA = c("CAC","CAA","CAG","CAT"), CTC = "CTC",
                 CC = "CC", CAA = "CAA", CAG = "CAG", CAT = "CAT")

# 66h4.1  Determine which calls measured a wider interval. Only the
# four CpG-density sets and their no-ubiquitin restriction used this width.
old <- window_groups(gst, "GST401", require_401 = FALSE)
now <- window_groups(gst, "GST401", require_401 = TRUE)
different <- names(old)[!vapply(names(old), function(name) identical(old[[name]], now[[name]]), TRUE)]
wide <- gst[end - start != 401L, .(chr,start,end,row,group,core_cre,signal_ok,nref_200,nref,width = end - start)]
print(wide[, .(rows = .N, used = sum(signal_ok)), by = group])
write_precise(wide,file.path(out,"gst_wide.tsv"))
saveRDS(list(rows = gst$row, before = old, corrected = now),file.path(out,"gst_width_memberships.rds"))

# 66h4.2  Repeat the previous selection for every GST assessment. The
# remaining four feature families never had this GST-specific width gate.
single <- read_pilot_core(gst$row)
results <- list()
for (method in pilot_methods) {
    paired <- read_paired(gst$row, method)
    results[[method]] <- compare_groups(gst, "GST401", old, method, single, paired)$summary
}
earlier <- rbindlist(results)
combined <- rbindlist(list(earlier, current[feature != "GST401"]), use.names = TRUE)
write_precise(combined, file.path(out,"pilot_pair_summary.tsv.gz"))
keys <- c("feature","method","context","aggregation","subset","group")
both <- merge(earlier, current[feature == "GST401"], by = keys, suffixes = c("_previous","_corrected"))
change <- both[subset %in% different, c(keys,"n_selected_previous","n_selected_corrected",
       "n_locus_previous","n_locus_corrected","delta_pp_previous","delta_pp_corrected",
       "jack_chr_low_previous","jack_chr_high_previous","jack_chr_low_corrected","jack_chr_high_corrected"), with = FALSE]
change[, shift_pp := delta_pp_corrected - delta_pp_previous]
change[, sign_change := sign(delta_pp_previous) != sign(delta_pp_corrected)]
change[, interval_change := (jack_chr_low_previous > 0) != (jack_chr_low_corrected > 0) |
                            (jack_chr_high_previous < 0) != (jack_chr_high_corrected < 0)]
print(change[, .(moved = sum(n_selected_previous != n_selected_corrected),
          max_abs_pp = max(abs(shift_pp), na.rm = TRUE), sign = sum(sign_change,na.rm = TRUE),
          interval = sum(interval_change,na.rm = TRUE)), by = subset])
write_precise(change,file.path(out,"gst_width_changes.tsv"))
cat("Saved all earlier tests and their changed support to", out, "\n")

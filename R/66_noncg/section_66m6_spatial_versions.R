# 66_noncg/section_66m6_spatial_versions.R
# Do changed DNA signs alter the CH and GST comparisons?
# Unit  one subgroup or model, matched across the two parent versions
# Inputs  66m1 changed memberships and 66m3–5 results by version
# Outputs  66_noncg/tables/spatial_{impact,impact_totals}.tsv
# Working directory  research/R. Rscript 66_noncg/section_66m6_spatial_versions.R

suppressPackageStartupMessages(library(data.table))
source("66_noncg/spatial_assays.R")
setDTthreads(1L)
out <- "66_noncg/tables"
keys <- list(CH_contrasts = c("method","context","design"),
        GST_contrasts = c("stage","batch"),
        GST_tests = c("stage","batch","quantity","relative_to_other"),
        GST_locus = c("batch","pseudocount"),density_scenarios = c("method","support","chemical","CAC_weight"))
endpoints <- list(CH_contrasts = c("core","inner","flank","outer","flank_minus_core"),
        GST_contrasts = c("core","inner","flank","core_minus_flank_library"),
        GST_tests = c("diff_log2ratio","ci95_low","ci95_high"),
        GST_locus = c("mean_core","mean_flank","median_core","median_flank","median_diff","core_up_n",
                        "flank_up_n","flank_exceeds_core_n","both_rise_n"),
        density_scenarios = c("core_log2","flank_log2","core_minus_flank"))

# 66m6.1  Keep the comparison key fixed even when its sample size changes
# Isolate the DNA-sign splits. Unconditioned GST response uses identical
# peak measurements and identical assignments for all three versions.
impact <- list()
for (study in names(keys)) {
    file <- paste0("spatial_",study,".tsv")
    original <- fread(file.path(out,file))
    fields <- c("assay","group","subset",keys[[study]])
    for (version in c("packed","exact")) {
        revised <- fread(file.path(spatial_output(version),file))
        stopifnot(!anyDuplicated(original,by = fields),!anyDuplicated(revised,by = fields))
        pairs <- merge(original,revised,by = fields,suffixes = c("_original","_new"))
        stopifnot(nrow(pairs) == nrow(original),nrow(pairs) == nrow(revised))
        for (effect in endpoints[[study]]) {
            a <- pairs[[paste0(effect,"_original")]]
            b <- pairs[[paste0(effect,"_new")]]
            label <- pairs[,c(fields,"n_original","n_new"),with = FALSE]
            info <- data.table(study,version,effect,original = a,revised = b,shift = b-a,
                               sign_switch = sign(a) != sign(b))
            impact[[paste(study,version,effect)]] <- cbind(label,info)
        }
    }
}
values <- rbindlist(impact,fill = TRUE)
change <- values[abs(shift) > 1e-12 | n_original != n_new | sign_switch == TRUE]
print(change[subset == "all",.N,by = .(version,study)])
stopifnot(nrow(change[subset == "all" & study != "density_scenarios"]) == 0L)
write_precise(change,file.path(out,"spatial_impact.tsv"))

# 66m6.2  Count directional and confidence-limit switches by outcome
# A sign switch of a confidence endpoint matters even if the central
# estimate does not change direction. Keep all effect scales separate.
stopifnot(identical(is.na(values$original),is.na(values$revised)))
totals <- values[,.(n = .N,missing = sum(is.na(shift)),changed_n = sum(n_original != n_new),
       changed_value = sum(abs(shift) > 1e-12,na.rm = TRUE),direction_switches = sum(sign_switch,na.rm = TRUE),
       max_abs = max(abs(shift),na.rm = TRUE)),by = .(version,study,effect)]
print(totals)
write_precise(totals,file.path(out,"spatial_impact_totals.tsv"))
cat("Saved all changed comparisons and per-outcome maxima in",out,"\n")

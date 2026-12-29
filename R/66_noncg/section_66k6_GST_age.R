# 66_noncg/section_66k6_GST_age.R
# Is the GST shift in high versus low CA tiles larger in adult than at P12 or P13?
# Unit  one primary GST library in an independently sampled age group
# Inputs  66h3 whole-tile estimates and 66k5 matched-segment tests
# Outputs  66_noncg/tables/GST_age_contrasts.tsv
# Working directory  research/R. Rscript 66_noncg/section_66k6_GST_age.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables"
tile <- fread(file.path(out,"GST_library_effects.tsv"))[population == "all" & context == "CAC" & batch == "primary"]
paired <- fread(file.path(out,"motif_matched_contrasts.tsv"))[subset == "main" & level == "difference" &
                                     mark == "gst" & batch == "primary"]
# 66k6.1  Keep whole tiles and within-tile matched segments separate
# The two earlier nine-digit exports preceded this comparison.
choose <- function(x,label) {
    selected <- x[selector == label,.(stage,diff_log2ratio,se,df)]
    stopifnot(nrow(selected) == 3L,!anyDuplicated(selected$stage))
    selected[, `:=`(diff_log2ratio = as.numeric(sprintf("%.9g",diff_log2ratio)),
                     se = as.numeric(sprintf("%.9g",se)))]
    selected
}
sets <- list(tiles_EM = choose(tile,"emseq"),tiles_WGBS = choose(tile,"wgbs"),
             pairs_EM = choose(paired,"emseq_CAother"),pairs_WGBS = choose(paired,"wgbs_CAother"))
# 66k6.2  Subtract the earlier coefficient from the adult estimate
# With independent samples the variances add. Retain approximate degrees
# of freedom and the corresponding two-sided 95% t interval.
result <- rbindlist(lapply(sets,function(d) {
    adult <- d[stage == "adult"]
    rbindlist(lapply(c("P12","P13"),function(stage_id) {
        early <- d[stage == stage_id]
        delta <- adult$diff_log2ratio - early$diff_log2ratio
        a <- adult$se^2
        b <- early$se^2
        df <- (a + b)^2 / (a^2 / adult$df + b^2 / early$df)
        error <- sqrt(a + b)
        width <- qt(.975,df) * error
        data.table(earlier = stage_id,early = early$diff_log2ratio,adult = adult$diff_log2ratio,
             difference = delta,se = error,df,lo = delta-width,hi = delta+width)
    }))
}),idcol = "method")
print(result)
write_precise(result,file.path(out,"GST_age_contrasts.tsv"))
cat("Saved all direct age contrasts in",out,"\n")

# 66_noncg/section_66h3_gst_libraries.R
# Do GST libraries distinguish high and low pilot shifts across preparations?
# Unit  an individual GST library, measured on two groups of 10 kb tiles
# Inputs  66g1 measurements, 66g2 sequence and DNA context, 02b assay catalog
# Outputs  66_noncg/tables/GST_library_{ratios,effects}.tsv, GST_tile_choices.rds
# Working directory  research/R. Rscript 66_noncg/section_66h3_gst_libraries.R

suppressPackageStartupMessages(library(data.table))
source("66_noncg/feature_tables.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables"
meta <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv", colClasses = c(batch = "character"))
gst <- meta[mark == "gst", .(stage,condition,batch,replicate,role,track)]
methods <- c("emseq","wgbs")
contexts <- c("CA","CAC","CC","CTC")
coverage <- list(emseq = c(50L,25L,25L), wgbs = c(10L,5L,5L))
fields <- c("chr","row","start","width","signal_ok","ncg","nref","cg_coverage","overlap_GST401",
            "overlap_GSTbroad","overlap_GST401_up","overlap_GST401_down",
            "adult_ub_log","adult_mCG_diff","adult_modCG_diff")
for (method in methods) fields <- c(fields, paste(method,contexts[1:3],"min",sep = "_"),
                                    paste(method,contexts,"diff",sep = "_"))
tiles <- read_features("tile", fields)

# 66h3.1  Verify the chromosome-local row and start before joining signals
# The negative row numbers alone do not uniquely identify tiles.
signal <- do.call(rbind,lapply(paste0("chr",1:19), function(ch) {
    p <- readRDS(file.path("66_noncg/panel", paste0(ch,".rds")))[row < 0]
    t <- tiles[chr == ch]
    stopifnot(all(t$row == p$row), all(t$start == p$start))
    as.matrix(p[, gst$track, with = FALSE])
}))
stopifnot(nrow(signal) == nrow(tiles), all(is.finite(signal)))
# Test 70% by exact counts. The stored float32 value of 0.7 is slightly
# smaller than the R double literal, even where 10 × ncg equals 7 × nref.
base <- with(tiles, signal_ok & width == 10000L & ncg >= 10L & 10 * ncg >= 7 * nref)
boundaries <- tiles[signal_ok & width == 10000L & ncg >= 10L & 10 * ncg == 7 * nref]
print(boundaries[1, .(chr,start,ncg,nref,cg_coverage)])
write_precise(boundaries, file.path(out, "GST_coverage_boundary.tsv"))
print(table(base, useNA = "always"))

# 66h3.2  Select extreme tiles using the pilot chemistry measurements only
# The additional populations deliberately restrict adult GST calls, CG
# or H2AK119ub. Preserve ties at each 10th and 90th percentile cutoff.
selected <- ratios <- list()
for (method in methods) {
    threshold <- coverage[[method]]
    enough <- base & tiles[[paste0(method,"_CA_min")]] >= threshold[1] &
        tiles[[paste0(method,"_CAC_min")]] >= threshold[2] & tiles[[paste0(method,"_CC_min")]] >= threshold[3]
    populations <- with(tiles, list(all = enough,
        no_diff_GST = enough & overlap_GST401_up + overlap_GST401_down == 0L,
        no_GST = enough & overlap_GST401 + overlap_GSTbroad == 0L,
        low_Ub_change = enough & abs(adult_ub_log) <= .1,
        low_CG_change = enough & abs(adult_mCG_diff) <= 1 & abs(adult_modCG_diff) <= 1))
    for (name in names(populations)) for (context in contexts) {
        x <- tiles[[paste(method,context,"diff",sep = "_")]]
        use <- which(populations[[name]] & is.finite(x))
        cuts <- quantile(x[use], c(.1,.9))
        low <- use[x[use] <= cuts[1]]
        high <- use[x[use] >= cuts[2]]
        stopifnot(cuts[1] < cuts[2], !length(intersect(low,high)))
        mean_low <- colMeans(signal[low, , drop = FALSE])
        mean_high <- colMeans(signal[high, , drop = FALSE])
        stopifnot(all(mean_low > 0), all(mean_high > 0))
        tag <- paste(method,name,context)
        selected[[tag]] <- list(low = low, high = high)
        ratios[[tag]] <- cbind(gst, data.table(selector = method, context = context, population = name,
                n_total = length(use), n_high = length(high), n_low = length(low), cut_low = cuts[1], cut_high = cuts[2],
                mean_low = mean_low, mean_high = mean_high, log2ratio = log2(mean_high / mean_low)))
    }
}
observations <- rbindlist(ratios)
print(observations[selector == "emseq" & context == "CAC" & population == "all" & stage == "adult",
    .(track,role,n_high,n_low,log2ratio)])
saveRDS(list(keys = tiles[, .(chr,row,start)], extreme = selected),file.path(out,"GST_tile_choices.rds"))
write_precise(observations,file.path(out,"GST_library_ratios.tsv"))

# 66h3.3  Include a fixed batch effect where there are multiple batches ----
# The ratio removes a library-wide multiplicative depth factor. Keep
# batch-restricted results even for a single pair with no residual df.
source("66_noncg/library_ratios.R")
tests <- observations[, {
    panels <- c(list(primary = .SD[role == "primary"]), split(.SD, .SD$batch))
    rbindlist(lapply(panels, function(z) cbind(z[1, .(n_total,n_high,n_low)],test_library_ratio(z))), idcol = "batch")
}, by = .(selector,context,population,stage)]
print(tests[population == "all" & batch == "primary", .(stage, selector, context,
        diff_log2ratio, ci95_low, ci95_high, two_sided_batch_permutation)])
write_precise(tests,file.path(out,"GST_library_effects.tsv"))
cat("Saved per-library ratios, permutation fractions and model intervals in", out, "\n")

# 37_nuclear/section_37c2_independent_maps.R
# Do the adult 25 kb maps agree with the lab's separate Cooler implementation?
# Unit  matched nonzero pixel or finite bin, within adult sample
# Inputs  37c Coolers and lab replicate-validation maps
# Outputs  37_nuclear/tables/independent_25kb.tsv and sampled_pixels.tsv
# Working directory  research/R. Rscript 37_nuclear/section_37c2_independent_maps.R

suppressPackageStartupMessages(library(data.table))
source("32_promoters/cooler.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
maps <- fread(file.path(out, "lab25.tsv"))[age == "adult"]
lab <- file.path(Sys.getenv("LAB_RS", "/data2/rs_256"), "hic/cool/cooltools/mark_saddle",
                 "dev_comparison/data/replicate_validation/coolers/25kb/adult")
np <- reticulate::import("numpy", convert = FALSE)

# 37c2.1  Test three 20,000-pixel chunks in each adult library -------------
# Reset the original random-number engine for each map. R defines the
# candidate offsets, chunk size and both source and target coordinates.
check_libraries <- function(row) {
    x <- open_cooler(row$path)
    y <- open_cooler(file.path(lab, paste0(row$sample, ".25kb.cool")))
    on.exit({ x$close(); y$close() })
    a <- cooler_index(x, 25000L)
    b <- cooler_index(y, 25000L)
    n <- tail(b$first_pixel, 1L)
    stopifnot(identical(a$chromosomes, b$chromosomes), a$total == b$total,
              tail(a$first_pixel, 1L) == n)
    for (key in c("bins/chrom", "bins/start", "bins/end")) {
        stopifnot(all(cooler_values(x[[key]]) == cooler_values(y[[key]])))
    }
    random <- np$random$default_rng(33223L)
    starts <- array_from_file(random$integers(0L, as.integer(n - 20000), 3L))
    for (i in starts) {
        for (key in c("pixels/bin1_id", "pixels/bin2_id", "pixels/count")) {
            left <- cooler_values(x[[key]], i, i + 20000L)
            right <- cooler_values(y[[key]], i, i + 20000L)
            if (any(left != right)) stop(row$sample, " ", key, " at pixel ", i + which(left != right)[1L] - 1L)
        }
    }

    # Remove only the median log2 scale shift. Different centers would
    # change the residual quantiles, so record the shift with the spread.
    u <- x[["bins/GW_ICE"]]
    v <- y[["bins/weight"]]
    stopifnot(reticulate::py_to_r(v$attrs[["converged"]]),
              !reticulate::py_to_r(v$attrs[["divisive_weights"]]))
    one <- cooler_values(u)
    if (reticulate::py_to_r(u$attrs[["divisive_weights"]])) one <- 1 / one
    two <- cooler_values(v)
    common <- is.finite(one) & is.finite(two) & one > 0 & two > 0
    delta <- log2(one[common] / two[common])
    centered <- delta - median(delta)
    print(quantile(centered, c(0, .01, .5, .99, 1)))
    list(offsets = data.table(age = row$age, sample = row$sample, start_pixel = starts, count = 20000L),
         summary = data.table(age = row$age, sample = row$sample, agree_pixels = 20000L * length(starts),
                              common_bins = sum(common), median_log2 = median(delta),
                              centered_abs_p99 = quantile(abs(centered), .99, names = FALSE)))
}
adult <- lapply(seq_len(nrow(maps)), function(i) check_libraries(maps[i]))
summary <- rbindlist(lapply(adult, "[[", "summary"))
print(summary)
write_precise(summary, file.path(out, "independent_25kb.tsv"))
fwrite(rbindlist(lapply(adult, "[[", "offsets")), file.path(out, "sampled_pixels.tsv"), sep = "\t")
cat("Saved adult pixel checks and weight quantiles in", out, "\n")

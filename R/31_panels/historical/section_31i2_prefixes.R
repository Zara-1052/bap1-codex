# 31_panels/historical/section_31i2_prefixes.R
# Did the historical placements stay inside the stated four-mark footprint?
# Unit  one random placement of each adult H3K27ac gain
# Inputs  November 1 BEDs and 31b regional mask. Output  historical/test_space.tsv
# Working directory  research/R. Rscript 31_panels/historical/section_31i2_prefixes.R
#
# Historical error only. See 31i for legal placement probabilities.
source("31_panels/spatial.R")
source("31_panels/historical/prefix_sampler.R")
root <- file.path(Sys.getenv("LAB_RS", "/data2/rs_256"), "workdir/overlap/runs")
mask <- readRDS("31_panels/tables/panel_regions.rds")$mask
data <- spatial_inputs("loops", "fullpeak", root, mask)
query <- data$queries$K27ac_up
pool <- data$spaces$K27ac_up
weakened <- data$targets$loops_down
widths <- query$end - query$start
index <- prefix_index(pool)
output <- "31_panels/historical/test_space.tsv"

# 31i.4  Examine 12 draws from seed 42, before any parallel seed splitting --
set.seed(42L)
draws <- list()
for (i in 1:12) {
    coordinates <- draw_prefix(index, widths)
    chromosome <- floor(coordinates / 2e8)
    local <- coordinates - 2e8 * chromosome
    placed <- data.table(chrom = autosomes[chromosome + 1L], start = local, end = local + widths)
    inside <- overlapsAny(as_ranges(placed), as_ranges(pool), type = "within")
    draws[[i]] <- data.table(n = nrow(placed), overlap = sum(hits(placed, pool)),
                             inside = sum(inside), mask = sum(hits(placed, mask)),
                             loops = sum(hits(placed, weakened)))
    if (i == 1L) print(placed[!inside][1])
}
diagnostics <- rbindlist(draws)
print(diagnostics)
print(colMeans(diagnostics))
fwrite(diagnostics, output, sep = "\t")
cat("Saved historical containment checks to", output, "\n")

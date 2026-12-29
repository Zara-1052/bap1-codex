# Rscript verification/contacts/identify_prefix_streams.R
# The archived permutation launcher accepts a stream count, but output
# folders were later removed. Test the 1–32 stream splits possible on this
# host using one prechosen representative per comparison. Never change seed,
# statistic, eligibility or observed values. Require exact equality of the
# reported three-decimal moments before an identification is made. The other
# queries provide independent checks in check_31i.R.
source("31_panels/spatial.R")
source("31_panels/historical/prefix_sampler.R")
root <- file.path(Sys.getenv("LAB_RS", "/data2/rs_256"), "workdir/overlap/runs")
mask <- readRDS("31_panels/tables/panel_regions.rds")$mask
draws <- 10000L
trial_streams <- 1:32
set.seed(42L)
seeds <- sample.int(.Machine$integer.max, max(trial_streams))
rows <- list()
for (trial in c("loops", "crosswise", "K27ac", "K27me3")) {
    mode <- "fullpeak"
    datasets <- spatial_inputs(trial, mode, root, mask)
    query <- if (trial %in% c("loops", "crosswise")) "K27me3_up" else "P12H2Aub_down"
    published <- fread(sprintf("../reviews/audit_contacts/prefix_checks/%s_%s.tsv", trial, mode))
    # Use a distinct variable to avoid interpreting a column name as the filter.
    selected_name <- query
    reference <- published[query == selected_name]
    ix <- prefix_index(datasets$spaces[[query]])
    q <- datasets$queries[[query]]
    width <- q$end - q$start
    target <- target_index(datasets$targets[[reference$target[1L]]])
    available <- list()
    # Stream i contributes at most ceiling(draws / i) draws. Earlier
    # subsequences are identical across k under sample.int's default method.
    for (i in trial_streams) {
        set.seed(42L)
        stopifnot(identical(seeds[seq_len(i)], sample.int(.Machine$integer.max, i)))
        set.seed(seeds[i])
        available[[i]] <- replicate(ceiling(draws / i), {
            left <- draw_prefix(ix, width)
            prefix_hits(left, left + width, target)
        })
        chunks <- rep(draws %/% i, i) + (seq_len(i) <= draws %% i)
        sample <- unlist(Map(head, available, chunks), use.names = FALSE)
        stopifnot(length(sample) == draws)
        rows[[paste(trial, i)]] <- data.table(study = trial, q = selected_name,
            target = reference$target[1L], streams = i,
            mean = round(mean(sample), 3L), sd = round(sd(sample), 3L),
            z = round((reference$archived_hits[1L] - mean(sample)) / sd(sample), 3L),
            reference_mean = reference$archived_mean[1L], reference_sd = reference$archived_sd[1L],
            reference_z = reference$archived_z[1L])
    }
    z <- rbindlist(rows)
    z[, same := mean == reference_mean & sd == reference_sd & z == reference_z]
    print(z[study == trial & same])
    fwrite(z, "verification/contacts/31i_prefix_streams.tsv", sep = "\t")
}

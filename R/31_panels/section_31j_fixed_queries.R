# 31_panels/section_31j_fixed_queries.R
# Can a spatial enrichment reverse when the comparison regions change?
# Unit  one historical query interval with a fixed width and optional chromosome
# Inputs  31a complete tests, 31b mask, 31e historical sets, 31g adult
#         effects and 31i reconstructed spatial expectations
# Outputs  tables/{parent_labels,query_support,same_support,acetylation_*}.tsv[.gz]
# Working directory  research/R. Rscript 31_panels/section_31j_fixed_queries.R

source("31_panels/spatial.R")
source("31_panels/overlap_measures.R")
folder <- "31_panels/tables"
old <- readRDS("31_panels/historical/sets.rds")
mask <- readRDS(file.path(folder, "panel_regions.rds"))$mask
tests <- readRDS(file.path(folder, "adult_tests.rds"))
revised <- fread(file.path(folder, "adult_estimates.tsv"))
previous <- fread("31_panels/historical/archive_labels.tsv")
pooled <- old$pool
target <- old$loop_targets$loops_up
ac <- merge_bed(old$consensus$K27ac)
marks <- c(ATAC = "ATAC", K119ub = "H2AK119ub", K27ac = "H3K27ac", K27me3 = "H3K27me3")
other <- merge_bed(rbindlist(old$consensus[c("K119ub", "K27me3", "ATAC")]))
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
bed_folder <- file.path(lab, "workdir/Func_annotation_v2/subtracted_bedfiles/consensus/adult_DPA/fullpeak_summits")
staged <- file.path(lab, "workdir/overlap/runs/261101_HM_in_loops/beds")

# 31j.1  A common set of acetylation gains under two footprints --------------
# Holding widths, genomic positions and observed targets fixed isolates the
# region in which a placement could be drawn. The pooled footprint includes
# sites supported by marks other than H3K27ac.
within_space <- function(x, space) overlapsAny(as_ranges(x), as_ranges(space), type = "within")
gains <- copy(old$queries$K27ac$K27ac_up)
gains[, width := end - start]
gains[, inside_pooled := within_space(gains, pooled)]
gains[, inside_K27ac := within_space(gains, ac)]
gains[, hits_other_assay := hits(gains, other)]
gains[, hits_loops_up := hits(gains, target)]
common <- gains[inside_pooled & inside_K27ac]
print(table(gains$inside_pooled, gains$inside_K27ac))
print(gains[!inside_K27ac & inside_pooled][1])
fwrite(gains, file.path(folder, "acetylation_queries.tsv.gz"), sep = "\t")

# 31j.2  Count possible positions independently for each candidate width -----
# This returns both all eligible starts and starts whose interval intersects
# a target. Keeping the chromosome fixed is an alternative to genome pooling.
opportunities <- function(d, space, targets) {
    gaps <- as_bed(GenomicRanges::setdiff(as_ranges(space), as_ranges(targets)))
    w <- d$end - d$start
    starts <- count_starts(space$end - space$start, w)
    remaining <- count_starts(gaps$end - gaps$start, w)
    out <- data.table(hits = starts - remaining, starts, chr_hits = NA_real_, chr_starts = NA_real_)
    for (ch in unique(d$chrom)) {
        i <- which(d$chrom == ch)
        home <- count_starts(space[chrom == ch, end - start], w[i])
        unrestricted <- count_starts(gaps[chrom == ch, end - start], w[i])
        out[i, `:=`(chr_hits = home - unrestricted, chr_starts = home)]
    }
    stopifnot(all(out$starts > 0), all(out$chr_starts > 0), all(out$hits >= 0), all(out$chr_hits >= 0))
    out
}
spaces <- list(pooled = pooled, K27ac = ac)
by_width <- copy(common)
expected <- list()
for (pool in names(spaces)) {
    d <- opportunities(common, spaces[[pool]], target)
    observed <- sum(common$hits_loops_up)
    global <- sum(d$hits / d$starts)
    home <- sum(d$chr_hits / d$chr_starts)
    expected[[pool]] <- data.table(query = "K27ac_up", target = "loops_up", pool,
        supported_n = nrow(d), supported_hits = observed, legal_mean = global, legal_chrom_mean = home,
        legal_log2_OE = log2(observed / global), legal_chrom_log2_OE = log2(observed / home))
    setnames(d, paste0(pool, "_", names(d)))
    by_width <- cbind(by_width, d)
}
print(rbindlist(expected))
fwrite(by_width, file.path(folder, "acetylation_opportunities.tsv.gz"), sep = "\t")
fwrite(rbindlist(expected), file.path(folder, "acetylation_space.tsv"), sep = "\t")

# 31j.3  Exact central 95% of the count under independent placements --------
# Each interval has a Bernoulli hit probability. Multiplying the successive
# generating polynomials gives the full count distribution without sampling.
count_range <- function(p) {
    mass <- 1
    for (v in p) mass <- c(mass * (1 - v), 0) + c(0, mass * v)
    stopifnot(abs(sum(mass) - 1) < 1e-10, abs(sum((seq_along(mass) - 1) * mass) - sum(p)) < 1e-7)
    c(sum(cumsum(mass) < .025), sum(cumsum(mass) < .975))
}
models <- list()
for (id in c("four_all", "four_common", "ac_common")) {
    subset <- if (id == "four_all") gains[inside_pooled == TRUE] else common
    space <- if (id == "ac_common") ac else pooled
    d <- opportunities(subset, space, target)
    for (same_chromosome in c(FALSE, TRUE)) {
        p <- if (same_chromosome) d$chr_hits / d$chr_starts else d$hits / d$starts
        bounds <- count_range(p)
        models[[paste(id, same_chromosome)]] <- data.table(model = id, same_chromosome, n = length(p),
            hits = sum(subset$hits_loops_up), expected = sum(p), lower = bounds[1], upper = bounds[2])
    }
}
print(rbindlist(models))
fwrite(rbindlist(models), file.path(folder, "acetylation_distribution.tsv"), sep = "\t")

# 31j.4  Compare original peaks with their shortened query coordinates --------
# Staging capped only broad queries around an internal summit or the midpoint.
# Keep the mask selection fixed when asking whether a parent is in a consensus.
support <- parents <- list()
for (mk in names(marks)) {
    complete <- unmasked(peak_regions(tests[[mk]], "archive_full"), mask)
    universe <- old$consensus[[mk]]
    for (side in c("up", "down")) {
        id <- paste0(mk, "_", side)
        path <- file.path(bed_folder, paste0("adult_", marks[[mk]], "_fullpeak_", side, ".bed"))
        parent <- read_autosomes(path)
        summit <- read_autosomes(sub("_fullpeak_", "_summit_", path))
        stopifnot(nrow(parent) == nrow(summit))
        inside <- summit$chrom == parent$chrom & summit$start >= parent$start & summit$end <= parent$end
        mid <- ifelse(inside, (summit$start + summit$end) %/% 2L, (parent$start + parent$end) %/% 2L)
        broad <- parent$end - parent$start > 10000L
        capped <- copy(parent)
        capped[broad, `:=`(start = mid[broad] - 5000L, end = mid[broad] + 5000L)]
        keep <- !hits(capped, mask)
        a <- capped[keep]
        b <- parent[keep]
        stopifnot(nrow(a) == nrow(old$queries[[mk]][[id]]), all(same_interval(a, old$queries[[mk]][[id]])))
        support[[id]] <- data.table(query = id, staged_n = nrow(a), capped_n = sum(broad & keep),
            original_exact = sum(same_interval(b, universe)), staged_exact = sum(same_interval(a, universe)),
            staged_any_overlap = sum(hits(a, universe)), consensus_n = nrow(universe),
            tested_uncapped_n = nrow(complete), tested_uncapped_in_consensus = sum(same_interval(complete, universe)))
        if (id == "K27ac_down") {
            for (name in c("TAD_up", "TAD_down", names(old$domains))) {
                target_set <- c(old$tads, old$domains)[[name]]
                a_hit <- hits(a, target_set)
                b_hit <- hits(b, target_set)
                parents[[name]] <- data.table(query = id, target = name, n_query = nrow(a),
                    universe = nrow(universe), target_in_universe = sum(hits(universe, target_set)),
                    staged_count = sum(a_hit), parent_count = sum(b_hit),
                    became_hit = sum(a_hit & !b_hit), ceased_hit = sum(!a_hit & b_hit))
            }
        }
    }
}
fwrite(rbindlist(support), file.path(folder, "query_support.tsv"), sep = "\t")
fwrite(rbindlist(parents), file.path(folder, "acetylation_parents.tsv"), sep = "\t")
stat <- list()
for (name in c(paste0(names(marks), "_consensus"), "K27ac_up", "loops_up")) {
    before <- read_autosomes(file.path(staged, paste0(name, ".bed")))
    after <- unmasked(before, mask)
    reduced <- merge_bed(after)
    stat[[name]] <- data.table(source = name, autosomal_unmasked = nrow(before), after_mask = nrow(after),
                               disjoint_components = nrow(reduced), bp = sum(reduced$end - reduced$start))
}
fwrite(rbindlist(stat), file.path(folder, "acetylation_counts.tsv"), sep = "\t")

# 31j.5  Re-label the merged intervals as an alternative unit ----------------
all_arms <- old$consensus$loops
projected <- list()
for (q in names(old$loop_targets)) for (tg in names(old$domains)) {
    query_member <- hits(all_arms, old$loop_targets[[q]])
    flag <- hits(all_arms, old$domains[[tg]])
    n <- sum(query_member)
    m <- sum(!query_member)
    a <- sum(query_member & flag)
    b <- sum(!query_member & flag)
    prev <- previous[QuerySet == q & TargetSet == tg]
    updated <- revised[query == q & target == tg]
    projected[[paste(q, tg)]] <- data.table(query = q, target = tg, old_n = prev$n_query,
        old_hits = prev$observed, old_log2_OR = round(prev$log2OR, 4), projected_n = n,
        projected_hits = a, comparison_n = m, comparison_hits = b,
        projected_log2_OR = log_odds(a, n, b, m), revised_log2_OR = updated$log2OR)
}
fwrite(rbindlist(projected), file.path(folder, "parent_labels.tsv"), sep = "\t")
cat("Saved fixed-query spatial and parent comparisons to", folder, "\n")

# 31j.6  Restrict all 24 old loop cells to identical supported queries --------
# The two columns describing the archived simulation are printed metadata
# only. Its independent 10,000-draw reproduction is in historical/31i3.
baseline <- fread("../paper/sources/HM_in_loops_fullpeak_combined.csv")
bp <- function(g) sum(as.numeric(width(g)))
same <- list()
for (tg in names(old$loop_targets)) {
    y <- old$loop_targets[[tg]]
    restricted_target <- GenomicRanges::intersect(as_ranges(y), as_ranges(pooled))
    for (q in names(support)) {
        mk <- sub("_.*", "", q)
        x <- old$queries[[mk]][[q]]
        included <- within_space(x, pooled)
        chosen <- x[included]
        prefix <- prefix_probability(pooled, y, x$end - x$start)
        available <- opportunities(chosen, pooled, y)
        total <- sum(available$hits / available$starts)
        home <- sum(available$chr_hits / available$chr_starts)
        restrict <- GenomicRanges::intersect(as_ranges(x), as_ranges(pooled))
        a <- bp(GenomicRanges::intersect(restrict, restricted_target))
        b <- bp(restrict) - a
        target_only <- bp(restricted_target) - a
        d <- sum(as.numeric(pooled$end - pooled$start)) - a - b - target_only
        old_row <- baseline[QuerySet == q & TargetSet == tg]
        observed <- sum(hits(chosen, y))
        updated <- revised[query == q & target == tg]
        same[[paste(q, tg)]] <- data.table(query = q, target = tg, bp_in_query_target = a,
            bp_query_only = b, bp_target_only = target_only, bp_neither = d,
            color_log2_OR = log_odds(a, a + b, target_only, target_only + d),
            z = old_row$z, archived_n = nrow(x), archived_hits = sum(hits(x, y)), archived_mean = old_row$null_mean,
            all_prefix_mean = sum(prefix), supported_n = nrow(chosen), supported_hits = observed,
            supported_prefix_mean = sum(prefix[included]), legal_pooled_mean = total, legal_chrom_mean = home,
            legal_pooled_log2_OE = log2(observed / total), legal_chrom_log2_OE = log2(observed / home),
            assay_log2_OR = updated$log2OR)
    }
}
fixed <- rbindlist(same)
print(fixed[query == "K27ac_up"])
fwrite(fixed, file.path(folder, "same_support.tsv"), sep = "\t")

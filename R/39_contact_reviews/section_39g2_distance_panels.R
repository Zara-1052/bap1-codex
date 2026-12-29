# 39_contact_reviews/section_39g2_distance_panels.R
# Do the same strong Polycomb windows have nearby and distant partners?
# Unit  one 25 kb window or one unordered pair within a chromatin group
# Inputs  39g1 common mask, Hox margins and control mark percentiles
# Outputs  39_contact_reviews/tables/{grid.tsv.gz,grid.rds,support.tsv,
#          joint_pruning.tsv,initial_panel_support.tsv}
# Working directory  research/R. Rscript 39_contact_reviews/section_39g2_distance_panels.R

suppressPackageStartupMessages(library(data.table))
source("39_contact_reviews/histone_panels.R")
setDTthreads(1L)
out <- "39_contact_reviews/tables"
grid <- readRDS(file.path(out, "mark_grid.rds"))

# 39g2.1  Fix the strongest half-percent without inspecting Hi-C changes --
# Smaller percentiles denote stronger H3K27me3 or H3K27ac. Leave a gap
# between the strongest and ordinary groups. Missing ranks belong to none.
grid[, `:=`(
    hub = valid & adult_me3_percent <= .5,
    ordinary = valid & adult_me3_percent > 2.5 & adult_me3_percent <= 12,
    top01 = valid & adult_me3_percent <= .1,
    next05_2 = valid & adult_me3_percent > .5 & adult_me3_percent <= 2,
    next2_10 = valid & adult_me3_percent > 2 & adult_me3_percent <= 10,
    top10 = valid & adult_me3_percent <= 10,
    ac_top = valid & adult_ac_percent <= .5,
    ac_ordinary = valid & adult_ac_percent > 2.5 & adult_ac_percent <= 12,
    early_hub = valid & P12_me3_percent <= .5)]
grid[, `:=`(hub_ring = hub & adult_ring_percent <= 2, hub_nohox = hub & !hox,
            hub_local = FALSE, hub_joint = FALSE)]
print(grid[hub == TRUE, .(n = .N, ring = sum(hub_ring), non_Hox = sum(hub_nohox),
                          also_P12 = sum(early_hub)), by = chrom])

# 39g2.2  Require opportunities among the retained endpoints --------------
# The initial source stopped after a short partner was found. Retain its
# definition as hub_local. The revision also requires a partner at least
# 3 Mb away and repeats the test after each exclusion.
history <- list()
for (ch in autosomes) {
    ids <- which(grid$chrom == ch & grid$hub)
    available <- joint_opportunities(grid$start[ids])
    grid[ids, `:=`(hub_local = available$local, hub_joint = available$joint)]
    history[[ch]] <- rbindlist(lapply(seq_along(available$history), function(i) {
        cbind(grid[ids, .(chrom, start, end)], iteration = i - 1L, retained = available$history[[i]])
    }))
}
stopifnot(!anyNA(grid[, ..panel_names]), !any(as.matrix(grid[valid == FALSE, ..panel_names])))
print(grid[hub == TRUE, .(initial = .N, local = sum(hub_local), joint = sum(hub_joint))])

# 39g2.3  Count every possible pair, including zero contact pixels -------
# Count cis pairs once in three nonoverlapping distance bands. For trans
# remove all same-chromosome choices from the square of the total number
# of endpoints, then divide by two for unordered pairs.
opportunities <- function(panel) {
    members <- grid[which(grid[[panel]])]
    by_chrom <- split(members$start, members$chrom)
    counts <- lapply(by_chrom, function(start) {
        distance <- abs(outer(start, start, "-")) / 25000L
        rbindlist(lapply(names(cis_limits), function(band) {
            range <- cis_limits[[band]]
            available <- distance >= range[1] & distance < range[2]
            data.table(band, pairs = sum(available) / 2, arms = sum(rowSums(available) > 0L),
                       chromosomes = as.integer(any(available)))
        }))
    })
    cis <- rbindlist(counts)[, .(pairs = sum(pairs), arms = sum(arms), chromosomes = sum(chromosomes)), by = band]
    n <- as.numeric(lengths(by_chrom))
    trans <- data.table(band = "trans", pairs = (sum(n)^2 - sum(n^2)) / 2, arms = sum(n), chromosomes = length(n))
    cbind(panel = panel, all_bins = nrow(members), rbind(cis, trans))
}
support <- rbindlist(lapply(panel_names, opportunities))
print(support[panel %in% c("hub","ordinary","hub_joint")])
initial <- support[panel != "hub_joint"]
write_precise(initial, file.path(out, "initial_panel_support.tsv"))
write_precise(rbindlist(history), file.path(out, "joint_pruning.tsv"))
write_precise(support, file.path(out, "support.tsv"))
write_precise(grid, file.path(out, "grid.tsv.gz"))
saveRDS(grid, file.path(out, "grid.rds"))
cat("Saved", length(panel_names), "definitions and their partner opportunities in", out, "\n")

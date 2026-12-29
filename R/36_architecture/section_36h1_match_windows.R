# 36_architecture/section_36h1_match_windows.R
# Can we compare normal gains and losses among otherwise similar regions?
# Unit  one potential pair of 1 Mb windows on the same chromosome
# Inputs  36e1 common dyad counts and 36g1 healthy reference profiles
# Outputs  36_architecture/tables/{window_matches.rds,match_balance.tsv,
#          match_candidates.tsv.gz,match_opportunities.tsv.gz}
# Working directory  research/R. Rscript 36_architecture/section_36h1_match_windows.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/regional_features.R")
source("36_architecture/matching.R")
setDTthreads(1L)
out <- "36_architecture/tables"
regions <- readRDS(file.path(out, "regional_features.rds"))$regions
sites <- fread(file.path(out, "site_counts.tsv"))
minimum <- 100L
caliper <- .5
stopifnot(identical(regions$idx, sites$idx))

# 36h1.1  Define contrasting normal trajectories on shared support --------
# This follow-up was motivated by the continuous result. It requires a
# positive P56−P14 change and top-quartile adjusted score at the gain, or
# a negative change and bottom-quartile score at the loss. Use no lab
# effect when estimating the reference trajectory or forming the pairs.
eligible <- sites$n_common >= minimum
print(regions[!eligible, .(idx, chrom, center)])
d <- regions[eligible]
mid <- match_changes(d, "mid", caliper)
print(mid$quartiles)
print(mid$candidates[, .N, by = .(gain, lose, assigned)])
print(mid$balance)

# 36h1.2  Follow one gain through all same-chromosome alternatives --------
# A window can satisfy every caliper but lose its partner to a better
# global assignment. Keep those candidates and all failed calipers.
example <- mid$pairs$gain_idx[1]
print(head(mid$alternatives[gain_idx == example][order(-selected, distance)]))
print(mid$candidates[idx %in% c(example, mid$pairs$loss_idx[1])])

# 36h1.3  Vary the baseline without redefining the candidates -------------
# Replacing the midpoint by the initial or final profile can alter both
# the number of compatible pairs and which windows contribute.
matches <- list(mid = mid, early = match_changes(d, "early", caliper), late = match_changes(d, "late", caliper))
for (form in names(matches)) {
    candidate <- matches[[form]]$candidates
    stopifnot(identical(candidate$gain, mid$candidates$gain), identical(candidate$lose, mid$candidates$lose))
    cat(form, nrow(matches[[form]]$pairs), "pairs on", uniqueN(matches[[form]]$pairs$chrom), "chromosomes\n")
}
saveRDS(list(rows = which(eligible), idx = d$idx, matches = matches), file.path(out, "window_matches.rds"))
write_precise(rbindlist(lapply(matches, "[[", "balance")), file.path(out, "match_balance.tsv"))
write_precise(rbindlist(lapply(matches, "[[", "candidates"), idcol = "form"),
              file.path(out, "match_candidates.tsv.gz"))
write_precise(rbindlist(lapply(matches, "[[", "alternatives")), file.path(out, "match_opportunities.tsv.gz"))
cat("Saved all candidate and final pairs in", out, "\n")

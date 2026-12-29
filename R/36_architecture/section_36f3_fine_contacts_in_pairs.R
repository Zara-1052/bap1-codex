# 36_architecture/section_36f3_fine_contacts_in_pairs.R
# Does the matched comparison survive measuring separation at 100 kb?
# Unit  a matched gain minus loss contrast in one library and distance definition
# Inputs  36f2 complete offset counts and 36h1 midpoint matches
# Outputs  36_architecture/tables/{fine_*_u10_*.tsv.gz,fine_effects.tsv,fine_projections.tsv}
# Working directory  research/R. Rscript 36_architecture/section_36f3_fine_contacts_in_pairs.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/contrast_statistics.R")
setDTthreads(1L)
out <- "36_architecture/tables"
ids <- fread(file.path(out, "libraries.tsv"))$id
pairs <- readRDS(file.path(out, "window_matches.rds"))$matches$mid$pairs
maps <- lapply(ids, function(id) readRDS(file.path(out, "fine", paste0(id, ".rds"))))
windows <- maps[[1]]$idx
stopifnot(all(vapply(maps, function(x) identical(x$idx, windows), TRUE)))
gain <- match(pairs$gain_idx, windows)
loss <- match(pairs$loss_idx, windows)
stopifnot(!anyNA(gain), !anyNA(loss))

# 36f3.1  Place the distance cutoff before defining a source megabase -----
# The numerator always spans at least 100 offsets. Compare it to 10–99
# offsets or to 1–9 offsets. The latter excludes the diagonal but retains
# sub-megabase contacts unavailable in the coarse comparison.
first <- maps[[1]]$counts
print(first[c(gain[1L], loss[1L]), "all", ])
differences <- estimates <- list()
for (scheme in dimnames(first)[[2]]) {
    for (denominator in c("near","subMb")) {
        metric <- paste0("u10_", denominator)
        y <- vapply(maps, function(x) log2(x$counts[, scheme, "ultra"] /
                                             x$counts[, scheme, denominator]), numeric(length(windows)))
        colnames(y) <- ids
        stopifnot(all(is.finite(y)))
        write_precise(cbind(data.table(idx = windows), as.data.table(y)),
                      file.path(out, paste0("fine_", scheme, "_", metric, ".tsv.gz")))

        # 36f3.2  Keep paired windows together in every library -----------
        # Within each library average over the matched pairs. Each
        # biological group then contributes three independent means.
        delta <- colMeans(y[gain, ] - y[loss, ])
        key <- paste(scheme, metric)
        differences[[key]] <- cbind(data.table(scheme, metric), as.data.table(as.list(delta)))
        estimates[[key]] <- cbind(scheme = scheme, metric = metric,
                                   library_intervals(split(delta, rep(1:4, each = 3L))))
    }
}
effects <- rbindlist(estimates)
print(effects[contrast == "interaction", .(scheme, metric, estimate, lo, hi)])
write_precise(effects, file.path(out, "fine_effects.tsv"))
write_precise(rbindlist(differences), file.path(out, "fine_projections.tsv"))
cat("Saved", nrow(effects), "fine-grid contrasts in", out, "\n")

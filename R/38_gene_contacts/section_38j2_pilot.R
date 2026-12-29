# 38_gene_contacts/section_38j2_pilot.R
# Which WGBS strand was actually measured at each common CpG?
# Unit  one genomic strand and pilot animal, counts before pooling strands
# Inputs  01 Bismark coverage files and dyad sums, 38a common CpG definition
# Outputs  tables/pilot/chr*.rds, counts_pilot.tsv and pilot_sources.tsv
# Working directory  research/R. Rscript 38_gene_contacts/section_38j2_pilot.R

source("38_gene_contacts/sites.R")
out <- gene_table_dir
folder <- file.path(out, "pilot")
dir.create(folder, showWarnings = FALSE)
sources <- fread("01_measurements/tables/wgbs_samples.tsv")
samples <- sources$sample_id
strands <- c("p", "m")
measures <- c("mod", "n")

# 38j.3  Keep each animal separate ------------------------------------------
# The Bismark percentage is checked but the counts determine the effect.
# Positions in the original file are one-based on both strands.
sample_counts <- list()
for (i in seq_len(nrow(sources))) {
    path <- sources$file[i]
    id <- sources$sample_id[i]
    stopifnot(digest::digest(path, file = TRUE, algo = "sha256") == sources$sha256[i])
    d <- fread(path, header = FALSE, col.names = c("chrom", "s", "e", "percent", "m", "u"))
    stopifnot(nrow(d) == sources$n_rows[i])
    invalid <- d[s != e | m < 0L | u < 0L | m + u <= 0L |
                 abs(percent - 100 * m / (m + u)) > 1e-7 + 1e-8 * abs(100 * m / (m + u))]
    if (nrow(invalid)) { print(invalid[1]); stop("Invalid pilot counts for ", id) }
    sample_counts[[id]] <- d[chrom %in% autosomes, .(chrom, pos = s - 1L, m, n = m + u)]
    cat(id, nrow(sample_counts[[id]]), "autosomal rows\n")
    rm(d)
}
fwrite(sources, file.path(out, "pilot_sources.tsv"), sep = "\t")

# 38j.4  A dyad consists of the forward C and its following G ----------------
# Retain only the common evoC grid. A 0 means no observation for the depth
# field. It has a different meaning from an observed, unmodified cytosine.
# The assignment uses exact mm10 coordinates. No lift is needed for pilots.
summary <- list()
for (ch in autosomes) {
    pos <- common_calls(ch)$pos
    prior <- readRDS(file.path("01_measurements/wgbs", paste0(ch, ".rds")))
    j <- match(pos, prior$pos)
    stopifnot(!anyNA(j), all(diff(pos) >= 2L))
    counts <- array(0L, c(length(pos), 2L, 2L, length(samples)), list(NULL, strands, measures, samples))
    for (id in samples) {
        d <- sample_counts[[id]][chrom == ch]
        stopifnot(all(diff(d$pos) > 0L))
        left <- findInterval(d$pos, pos)
        distance <- d$pos - pos[pmax(left, 1L)]
        keep <- left > 0L & distance %in% 0:1
        rows <- left[keep]
        strand <- 1L + distance[keep]
        cells <- cbind(rows, strand)
        stopifnot(!anyDuplicated(cells))
        m <- n <- matrix(0L, length(pos), 2L)
        m[cells] <- d$m[keep]
        n[cells] <- d$n[keep]
        counts[, , "mod", id] <- m
        counts[, , "n", id] <- n
        # Recombining the two directions should reproduce both the modified
        # count and the depth in the independent 01e dyad extraction.
        stopifnot(all(rowSums(m) == prior$counts[j, id, "m"]),
                  all(rowSums(n) == prior$counts[j, id, "m"] + prior$counts[j, id, "u"]))
        summary[[paste(id, ch)]] <- data.table(chrom = ch, cohort = "pilot", sample = id,
            rows = length(pos), reverse_lift = 0L, plus = sum(n[, 1] > 0L), minus = sum(n[, 2] > 0L),
            reads = sum(n), modified = sum(m), both = sum(rowSums(n > 0L) == 2),
            both3 = sum(rowSums(n >= 3L) == 2L), max_depth = max(n))
    }
    cat(ch, length(pos), "ordered CpGs\n")
    saveRDS(list(pos = pos, counts = counts), file.path(folder, paste0(ch, ".rds")))
}
pilot <- rbindlist(summary)
print(pilot[, .(plus = sum(plus), minus = sum(minus), both = sum(both), reads = sum(reads)), by = sample])
fwrite(pilot, file.path(out, "counts_pilot.tsv"), sep = "\t")
cat("Saved directional pilot counts in", folder, "\n")

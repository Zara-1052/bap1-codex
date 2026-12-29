# 38_gene_contacts/section_38j3_shared_sites.R
# Which of the local contrast CpGs have a second chemical measurement?
# Unit  one exact genomic site, never a near neighbor in the same bin
# Inputs  38a common genic sites, 38c grid, 38g/h ranks, 38j strand counts
# Outputs  tables/chemistry_sites.rds, chemistry_coverage.tsv, chemistry_tails.rds
# Working directory  research/R. Rscript 38_gene_contacts/section_38j3_shared_sites.R

source("38_gene_contacts/sites.R")
source("38_gene_contacts/site_means.R")
out <- gene_table_dir
weights <- readRDS(file.path(out, "scale_weights.rds"))
genes <- readRDS(file.path(out, "scale_genes.rds"))[local == "ac20" & mass == "equal"]
grid <- readRDS(file.path(out, "grid.rds"))
archives <- readRDS(file.path(out, "strand_counts.rds"))
pilots <- c("ctrl_3139", "ctrl_3200", "mut_3391", "mut_3201")
adult_fields <- paste0("T", 8:15)
rankings <- c("ac20", "P21ratio")
keys <- c("chrom", "start", "gene")

# 38j.5  Freeze both rankings before inspecting orthogonal coverage ----------
# A position can be in either set of tails. A gene's rank and the local
# position's sign are different fields. +1 is high, -1 low and 0 middle.
positions <- weights[reference == rankings[1], ..keys]
measured <- grid[positions, on = keys, which = TRUE]
stopifnot(!anyNA(measured), !anyDuplicated(measured), !anyDuplicated(genes$gene))
positions <- grid[measured, c(keys, "n", adult_fields), with = FALSE]
for (score in rankings) {
    w <- weights[reference == score]
    stopifnot(identical(positions[, ..keys], w[, ..keys]))
    fifth <- genes[[paste0(score, "_q")]][match(w$gene, genes$gene)]
    stopifnot(all((w$between > 0) == (fifth == 5L)))
    set(positions, j = paste0(score, "_q"), value = fifth)
    set(positions, j = paste0(score, "_tail"), value = as.integer(sign(w$within)))
}
tails <- positions[ac20_tail != 0 | P21ratio_tail != 0]
print(tails[, .(bins = .N, CpGs = sum(n)), by = .(ac20_tail, P21ratio_tail)])
saveRDS(tails, file.path(out, "chemistry_tails.rds"))

# 38j.6  Keep the two EM panel definitions separately ------------------------
# One site can belong to both the random background and a developmental
# tail. Preserve the two indicators. Each animal and strand has its own n.
panel <- archives$panel[, .(chrom, pos = pos0, tail, background)]
for (tag in dimnames(archives$em)[[4]]) for (strand in c("p", "m")) for (measure in c("mod", "n")) {
    name <- paste(tag, strand, measure, sep = "_")
    set(panel, j = name, value = archives$em[, strand, measure, tag])
}
stopifnot(!anyDuplicated(panel, by = c("chrom", "pos")), ncol(panel) == 36L)

# 38j.7  Reconstitute the bin means from the actual CpGs --------------------
# Then require a visit to the targeted EM panel, or any control and any
# mutant WGBS read at the same dyad. Exact pairings are addressed in 38j4.
coverage <- shared <- list()
for (ch in autosomes) {
    called <- read_genic(ch)[, c("pos", "gene", adult_fields), with = FALSE]
    called[, start := pos %/% 5000L * 5000L]
    selected <- tails[chrom == ch][order(start)]
    index <- selected[called, on = .(start, gene), which = TRUE]
    records <- called[!is.na(index)]
    lookup <- index[!is.na(index)]
    stopifnot(!anyDuplicated(records$pos), !is.unsorted(records$pos))
    summaries <- site_means(as.matrix(records[, ..adult_fields]), records$start)
    stopifnot(all(summaries$ids == selected$start), all(summaries$n == selected$n),
              all(summaries$means == as.matrix(selected[, ..adult_fields])))
    labels <- c("chrom", "ac20_q", "ac20_tail", "P21ratio_q", "P21ratio_tail")
    records <- cbind(records, selected[lookup, ..labels])
    wg <- readRDS(file.path(out, "pilot", paste0(ch, ".rds")))
    i <- match(records$pos, wg$pos)
    stopifnot(!anyNA(i))
    seen <- wg$counts[i, "p", "n", pilots] > 0 | wg$counts[i, "m", "n", pilots] > 0
    paired <- rowSums(seen[, 1:2]) > 0 & rowSums(seen[, 3:4]) > 0
    j <- panel[records, on = .(chrom, pos), which = TRUE]
    em <- !is.na(j)
    keep <- paired | em
    z <- records[keep]
    for (id in pilots) for (strand in c("p", "m")) for (measure in c("mod", "n")) {
        field <- paste("W", id, strand, measure, sep = "_")
        set(z, j = field, value = wg$counts[i[keep], strand, measure, id])
    }
    z <- cbind(z, panel[j[keep], -c("chrom", "pos")])
    z[, pilot := paired[keep]]
    z[, EM := em[keep]]
    stopifnot(all(z$EM == !is.na(z$background)))
    z[EM == FALSE, c("tail", "background") := .(FALSE, FALSE)]
    stopifnot(all(z$EM == (z$background | z$tail)))
    coverage[[ch]] <- data.table(chrom = ch, shared_evoC = nrow(records), retained = nrow(z),
        WGBS = sum(z$pilot), EM = sum(z$EM), random = sum(z$background), developmental = sum(z$tail))
    shared[[ch]] <- z
    print(coverage[[ch]])
}
sites <- rbindlist(shared)
summary <- rbindlist(coverage)
print(colSums(summary[, -1]))
stopifnot(!anyDuplicated(sites, by = c("chrom", "pos")), sum(tails$n) == sum(summary$shared_evoC))
saveRDS(sites, file.path(out, "chemistry_sites.rds"))
fwrite(summary, file.path(out, "chemistry_coverage.tsv"), sep = "\t")
cat("Saved", nrow(sites), "paired or targeted CpGs from", uniqueN(sites$gene), "genes in", out, "\n")

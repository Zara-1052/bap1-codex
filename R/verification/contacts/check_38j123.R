# Rscript verification/contacts/check_38j123.R
# Exact archived positions, strand counts, pool assignments, support, tail
# identities and original site percentages. Check the entire pilot grid,
# including the records later excluded by the high/low selection.
source("38_gene_contacts/sites.R")
source("verification/contacts/compare.R")
ref <- "../investigations/gene_contacts/results"
out <- gene_table_dir
work <- Sys.getenv("WORK", "/data2/codex/work")
checks <- list()
sources <- fread(file.path(out, "strand_sources.tsv"))
sources[, path := sub("^\\.\\./", "", path)]
prior <- fread(file.path(ref, "chemistry_sources.tsv"))
source_filter <- sources$path
checks$sources <- check_columns(sources, prior[path %in% source_filter], "targeted input identity",
                                 "path", c("bytes", "sha256"))
archive <- readRDS(file.path(out, "strand_counts.rds"))
panel <- archive$panel
em <- archive$em
depth <- fread("../investigations/em_strands/results/R_depth.tsv")
archive_depth <- list()
for (minimum in sort(unique(depth$minimum))) {
    use <- em[, "p", "n", ] >= minimum & em[, "m", "n", ] >= minimum
    by_sample <- data.table(minimum = minimum,
        sample = paste0(colnames(use), ".bin"), paired = colSums(use),
        all_others = vapply(seq_len(ncol(use)), function(j) sum(rowSums(use[, -j]) == ncol(use) - 1L), integer(1)))
    archive_depth[[as.character(minimum)]] <- rbind(by_sample,
        data.table(minimum = minimum, sample = "all", paired = sum(rowSums(use) == ncol(use)), all_others = NA_integer_))
}
checks$depth <- check_columns(rbindlist(archive_depth), depth, "EM support", c("minimum", "sample"))
qc <- fread(file.path(out, "counts_pilot.tsv"))
checks$pilot <- check_columns(qc, fread("../investigations/direction/results/counts_pilot.tsv"),
    "pilot counts", c("chrom", "sample"))
sample_files <- fread("../investigations/direction/results/files_pilot.tsv")
sample_files[, file := file.path(work, "retained/direction", paste0(sample, ".npz"))]
for (i in seq_len(nrow(sample_files))) {
    file <- sample_files$file[i]
    stopifnot(file.size(file) == sample_files$bytes[i],
              digest::digest(file, file = TRUE, algo = "sha256") == sample_files$sha256[i])
}
site_stats <- list()
for (ch in autosomes) {
    x <- readRDS(file.path(out, "pilot", paste0(ch, ".rds")))
    target <- read_npz(file.path(work, "retained/sequence", paste0(ch, ".npz")), "pos")$pos
    stopifnot(identical(as.integer(x$pos), as.integer(target)))
    for (i in seq_len(nrow(sample_files))) {
        id <- sample_files$sample[i]
        observed <- x$counts[, , , id]
        original <- read_npz(sample_files$file[i], ch)[[ch]]
        stopifnot(identical(dim(observed), dim(original)))
        if (any(observed != original)) {
            print(which(observed != original, arr.ind = TRUE)[1, ])
            stop(id, " differs on ", ch)
        }
        site_stats[[paste(ch, id)]] <- data.table(chrom = ch, sample = id, grid = length(target),
            pilot_entries = length(observed), pilot_mismatches = sum(observed != original))
    }
    # Every archived sum should reproduce all five count fields regenerated
    # from the release, independent of the cohort that supplied the panel.
    i <- which(panel$chrom == ch)
    all_pos <- read_sites(ch)$pos
    j <- match(panel$pos0[i], all_pos)
    stopifnot(!anyNA(j))
    for (age in c("P12", "adult")) {
        release <- read_counts(age, ch)
        ids <- dimnames(release)[[2]]
        total <- archive$evoc[i, "p", , ids] + archive$evoc[i, "m", , ids]
        check <- aperm(total, c(1, 3, 2))
        previous <- release[j, , ]
        if (any(check != previous)) {
            print(which(check != previous, arr.ind = TRUE)[1, ])
            stop("Targeted strand sum differs on ", ch, " in ", age)
        }
        site_stats[[paste(ch, age)]] <- data.table(chrom = ch, sample = age, panel = length(i),
            evoC_entries = length(previous), evoC_mismatches = sum(check != previous))
    }
    cat(ch, length(target), "pilot sites and", length(i), "targeted sites\n")
}
fwrite(rbindlist(site_stats, fill = TRUE), "verification/contacts/38j12_strand_counts.tsv", sep = "\t")
checks$coverage <- check_columns(fread(file.path(out, "chemistry_coverage.tsv")),
    fread(file.path(ref, "chemistry_coverage.tsv")), "tail support", "chrom")
sites <- readRDS(file.path(out, "chemistry_sites.rds"))
original <- read_parquet(file.path(ref, "chemistry_sites.parquet"))
checks$sites <- check_columns(sites, original, "targeted sites and all arms in order")
write_comparisons(checks, "38j123_chemistry.tsv")

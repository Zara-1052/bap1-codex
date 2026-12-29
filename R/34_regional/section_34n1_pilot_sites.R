# 34_regional/section_34n1_pilot_sites.R
# Does the H2AK119ub association extend to an independent chemistry?
# Unit  one 25 kb bin and one pair of pilot mice, with site-level support
# Inputs  01b and 01e CpG calls, 66d2 CH sites, mm10 chromosome lengths
# Outputs  34_regional/tables/pilot25/chr*.rds and pilot_support.tsv
# Working directory  research/R. Rscript 34_regional/section_34n1_pilot_sites.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/pilot_pairs.R")
setDTthreads(1L)
out <- "34_regional/tables"
folder <- file.path(out, "pilot25")
dir.create(folder, showWarnings = FALSE)
sites <- "66_noncg/sites"
assembly <- file.path(Sys.getenv("REPOS", "/data2/codex/repos"), "mariner_hi-c/peaks/mm10.chrom.sizes")
chromosomes <- paste0("chr", 1:19)
size <- fread(assembly, header = FALSE, col.names = c("chrom","size"))[match(chromosomes, chrom)]
stopifnot(identical(size$chrom, chromosomes))

# 34n1.1  Inspect one control-mutant pair before combining animals ---------
# The first comparison uses ctrl_3139 and mut_3201. Check shared sites in
# a 25 kb example. A missing WGBS site does not become zero modification.
example <- pilot_cpg("chr19", ceiling(size[chrom == "chr19", size] / 25000))
print(example[wgc_n_common > 0, .(wgc_n_common, wgc_delta_common, evc_delta_common)][1:4])

# 34n1.2  Keep all pairwise and pooled estimates by genomic position -----
# Equal weight per jointly measured site. A partial last bin stays in
# this table and joins the eligible grid only if it survives 34f.
completed <- as.integer(Sys.getenv("PILOT_COMPLETED_CHROMOSOMES", "0"))
stopifnot(completed %in% 0:18)
for (k in seq.int(completed + 1L, length(chromosomes))) {
    ch <- chromosomes[k]
    bins <- ceiling(size$size[k] / 25000)
    table <- data.table(chrom = ch, start = (seq_len(bins) - 1L) * 25000L)
    table <- cbind(table, pilot_cpg(ch, bins))
    for (assay in c("emseq","wgbs")) {
        tracks <- paste(assay, pilot_mice, sep = "_")
        mice <- lapply(tracks, function(track) {
            z <- read_pilot_sites(ch, track, sites)
            n <- fread(file.path(sites, ch, paste0(track,"_counts.tsv")))$n_obs
            stopifnot(length(z$p) == n, all(diff(z$p) > 0L), all(z$v >= 0 & z$v <= 1),
                      all(z$c %in% c(context_codes, 16L)))
            z
        })
        for (i in seq_along(pair_names)) {
            values <- match_pilot(mice[[paired_controls[i]]], mice[[paired_mutants[i]]],
                                  bins, inspect = ch == "chr19" && i == 1L)
            setnames(values, paste(assay, names(values), pair_names[i], sep = "_"))
            table <- cbind(table, values)
        }
    }
    cat(ch, nrow(table), "bins,", sum(table$wgc_n_pool), "pooled CpGs,",
        sum(table$wgc_n_common), "shared by all four pilot mice\n")
    saveRDS(table, file.path(folder, paste0(ch, ".rds")))
}

# 34n1.3  Validate support before comparing the grid ---------------------
support <- rbindlist(lapply(chromosomes, function(ch) {
    x <- readRDS(file.path(folder, paste0(ch, ".rds")))
    stopifnot(nrow(x) == ceiling(size[chrom == ch, size] / 25000), all(x$chrom == ch),
              all(x$wgc_n_common <= x$wgc_n_pool), !anyDuplicated(x$start))
    x[, .(chrom = ch, bins = .N, pooled = sum(wgc_n_pool), shared = sum(wgc_n_common))]
}))
print(support)
fwrite(support, file.path(out, "pilot_support.tsv"), sep = "\t")
cat("Saved pilot counts and percentage point changes in", folder, "\n")

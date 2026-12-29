# 38_gene_contacts/section_38d1_states.R
# Do the competing positions differ in location, RNA or chromatin state?
# Unit  one unique 5 kb interval from the comparison grid, in mm10
# Inputs  38a genes, 38c grid, 02 track catalog, 03 1 kb tiles, 10 RNA,
#         80 regional context or the retained regional table for an isolated check
# Outputs  tables/states.rds, transcript_assignments.tsv.gz,
#          chromatin_replicates.rds, state_support.tsv
# Working directory  research/R. Rscript 38_gene_contacts/section_38d1_states.R

source("38_gene_contacts/sites.R")
source("shared/precision.R")
out <- gene_table_dir
grid <- readRDS(file.path(out, "grid.rds"))
genes <- readRDS(file.path(out, "genes.rds"))
tracks <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv")
rna <- "10_rna/tables"
regional_path <- "80_discordance/tables/regional.rds"
supplied_context <- "../investigations/discordance/results/regional.parquet"
marks <- c("ub", "ac", "atac", "me3", "z", "k36me2", "ring")
bin_bp <- 5000L

# 38d.1  Each sampled bin has one enclosing, measured coding span ------------
# Distance from the midpoint uses the strand-specific TSS. Keep the bin key
# in order across tables, including bins with a missing RNA or PC1 estimate.
assigned <- genes[match(grid$gene, row_id)]
stopifnot(all(assigned$keep), all(assigned$chrom == grid$chrom),
          all(assigned$start <= grid$start), all(assigned$end >= grid$start + bin_bp))
distance <- abs(grid$start + bin_bp / 2 - assigned$tss)
length_bp <- assigned$end - assigned$start
location <- data.table(log_length = log(length_bp), log_tss = log(distance),
    position = distance / length_bp, log_end = log(length_bp - distance),
    strand = assigned$strand == "+", log_n = log(grid$n))
stopifnot(all(location$position > 0 & location$position < 1))

# 38d.2  How reliable is the vM25 to vM10 expression match? -----------------
# Start with the stable identifier. Check chromosome, strand and ≥80% overlap
# relative to the longer span. Keep gene names for inspection, never for joining.
fitted <- fread(file.path(rna, "salmon_adult_adjusted_genes.tsv"))
library_key <- fread(file.path(rna, "public_rnaseq_biology.tsv"))
tpm <- fread(file.path(rna, "salmon_all_gene_tpm.tsv"))
controls <- library_key[stage == "adult" & condition == "ctrl", accession]
stopifnot(!anyDuplicated(fitted$gene_id_unversioned), !anyDuplicated(tpm$gene_id), length(controls) == 7L)
index <- match(assigned$ensembl, fitted$gene_id_unversioned)
tx <- fitted[index]
overlap_bp <- pmin(assigned$end, tx$end) - pmax(assigned$start, tx$start)
fraction <- overlap_bp / pmax(length_bp, tx$end - tx$start)
ok <- !is.na(index) & fraction >= .8 & assigned$chrom == tx$chrom &
    assigned$strand == tx$strand & tx$biotype == "protein_coding"
stopifnot(!anyNA(ok))
abundance <- rowMeans(tpm[, ..controls])[match(tx$gene_id, tpm$gene_id)]
transcripts <- data.table(gene_id = assigned$gene_id, name = assigned$name,
    ar_tpm = ifelse(ok, log2(1 + abundance), NA_real_),
    ar_lfc = ifelse(ok & tx$in_model, tx$log2FoldChange, NA_real_),
    rna_exact = ok & tx$gene_id == assigned$gene_id)
review <- data.table(gene = grid$gene, vM25 = assigned$gene_id, vM10 = tx$gene_id,
    name = assigned$name, width_fraction = fraction, matched = !is.na(index), compatible = ok,
    rna_exact = transcripts$rna_exact, fitted_change = !is.na(transcripts$ar_lfc))
by_gene <- unique(review)
stopifnot(!anyDuplicated(by_gene$gene))
unmatched <- by_gene[compatible == FALSE]
print(by_gene[, .N, by = .(matched, compatible, rna_exact, fitted_change)])
print(head(unmatched))
write_precise(by_gene, file.path(out, "transcript_assignments.tsv.gz"))

# 38d.3  Average five contiguous tiles before ranking any signal -------------
# Omit replicate 1 of ATAC, as in the earlier chromatin comparison. Rank
# each library on all measured grid positions. This keeps the rank relative
# to the same genomic distribution when later analyses select fewer genes.
catalog <- tracks[role == "primary" & stage %in% c("adult", "P12") & mark %in% marks &
                  !(mark == "atac" & replicate == 1L)]
catalog[, signal := paste(stage, mark, sep = "_")]
counts <- dcast(catalog[, .N, by = .(signal, condition)], signal ~ condition, value.var = "N")
print(counts)
stopifnot(all(counts$ctrl == counts$mut), !anyDuplicated(catalog$track))
columns <- c("nref", catalog$track)
bin_signals <- list()
for (ch in autosomes) {
    tile <- read_tiles(ch)
    positions <- grid[chrom == ch, start]
    stopifnot(all(tile$chrom == ch), all(tile$start == (seq_len(nrow(tile)) - 1L) * 1000L))
    first <- positions %/% 1000L + 1L
    stopifnot(all(tile$end[first + 4L] == positions + bin_bp))
    # Use each stored 1 kb mean once. The reference CpG count is additive.
    measured <- lapply(columns, function(name) {
        values <- tile[[name]]
        cells <- vapply(0:4, function(j) as.numeric(values[first + j]), numeric(length(first)))
        if (name == "nref") rowSums(cells) else rowMeans(cells)
    })
    bin_signals[[ch]] <- as.data.table(setNames(measured, columns))
    cat(ch, length(positions), "complete 5 kb intervals\n")
}
signal <- rbindlist(bin_signals)
stopifnot(all(is.finite(as.matrix(signal))), all(as.matrix(signal) >= 0), all(grid$n <= signal$nref))
saveRDS(cbind(grid[, .(chrom, gene, start)], signal), file.path(out, "chromatin_replicates.rds"))

# 38d.4  Control percentile and mutant minus control percentile points -------
# Average tied ranks. A percentile is rank divided by the number of bins.
# The two groups can have different percentile distributions within a gene.
average_rank <- function(ids) {
    # Add the percentile vectors as doubles in library order. Extra
    # precision during rowMeans can change the order of exact ties.
    percentiles <- lapply(ids, function(id) rank(signal[[id]], ties.method = "average") / nrow(signal))
    Reduce(`+`, percentiles) / length(ids)
}
adult_ac <- catalog[signal == "adult_ac"]
example_ctrl <- average_rank(adult_ac[condition == "ctrl", track])
example_mut <- average_rank(adult_ac[condition == "mut", track])
print(head(data.table(name = assigned$name, start = grid$start,
    control = 100 * example_ctrl, shift = 100 * (example_mut - example_ctrl))[name == "Kirrel3"]))
chromatin <- data.table(nref_log = log(signal$nref), common_ratio = grid$n / signal$nref)
for (key in counts$signal) {
    ctrl <- average_rank(catalog[signal == key & condition == "ctrl", track])
    mut <- average_rank(catalog[signal == key & condition == "mut", track])
    chromatin[, (paste0("c_", key)) := 100 * ctrl]
    chromatin[, (paste0("d_", key)) := 100 * (mut - ctrl)]
}

# 38d.5  Preserve gaps in wider genomic context -------------------------------
# These 25 kb fields are used in sensitivity models only. A supplied copy
# suffices for that downstream comparison. The scale choices use none of them.
if (file.exists(regional_path)) {
    regional <- as.data.table(readRDS(regional_path))
    cat("Regional context from", regional_path, "\n")
} else {
    # A Git LFS pointer can remain in the research tree. Open its local
    # object read-only after verifying the content hash. No checkout needed.
    if (file.size(supplied_context) < 200L) {
        pointer <- readLines(supplied_context)
        id <- sub("^oid sha256:", "", pointer[2])
        stopifnot(grepl("^[a-f0-9]{64}$", id))
        supplied_context <- file.path("../.git/lfs/objects", substr(id, 1, 2), substr(id, 3, 4), id)
        digest <- strsplit(system2("sha256sum", shQuote(supplied_context), stdout = TRUE), " ")[[1]][1]
        stopifnot(digest == id, file.size(supplied_context) == as.numeric(sub("^size ", "", pointer[3])))
    }
    use_columns <- c("chrom", "start", "valid", "adult_ctrl", "P13_ctrl", "adult_change", "P13_change",
                     "p12_exp", "p12_delta", "cov_mean", "cov_change", "near_100_mean", "near_100_change",
                     "near_500_mean", "near_500_change")
    regional <- as.data.table(read_parquet(supplied_context, use_columns))
    cat("Regional context supplied from", supplied_context, "\n")
}
valid <- regional[valid == TRUE]
stopifnot(!anyDuplicated(valid, by = c("chrom", "start")))
region_keys <- grid[, .(chrom, start = start %/% 25000L * 25000L)]
zones <- valid[region_keys, on = .(chrom, start)]
stopifnot(all(zones$chrom == grid$chrom), all(zones$start == region_keys$start))
context <- zones[, .(adult_ctrl, P13_ctrl, adult_change, P13_change, p12_exp, p12_delta)]
for (field in c("cov", "near_100", "near_500")) {
    average <- zones[[paste0(field, "_mean")]]
    change <- zones[[paste0(field, "_change")]]
    context[, (paste0(field, "_c")) := average - .5 * change]
    context[, (paste0(field, "_d")) := change]
}
states <- cbind(grid[, .(gene, start, chrom)], transcripts, location, chromatin, context)
stopifnot(!anyDuplicated(names(states)), !anyDuplicated(states, by = c("chrom", "start")))
support <- data.table(measure = names(states), observed = colSums(!is.na(states)))
print(support)
cat("Complete across all fields", sum(complete.cases(states)), "of", nrow(states), "\n")
fwrite(support, file.path(out, "state_support.tsv"), sep = "\t")
saveRDS(states, file.path(out, "states.rds"))
cat("Saved the bin annotations in", file.path(out, "states.rds"), "\n")

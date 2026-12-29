# Rscript verification/contacts/38g12_rounding_before.R
# Reconstruct the first translation error without altering the accepted
# weights. rowMeans introduced extra precision in one laboratory sensitivity.
source("38_gene_contacts/scale_data.R")
source("38_gene_contacts/scale_models.R")
material <- scale_materials()
x <- material$bins
signal <- readRDS(file.path(gene_table_dir, "chromatin_replicates.rds"))
prior <- as.data.table(read_parquet("../investigations/gene_contacts/results/states.parquet"))
meta <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv")
tracks <- meta[mark == "ac" & stage == "adult" & role == "primary" & condition == "ctrl", track]
ranks <- vapply(tracks, function(id) rank(signal[[id]]) / nrow(signal), numeric(nrow(signal)))
sum_first <- 100 * (Reduce(`+`, as.data.frame(ranks)) / length(tracks))
initial <- 100 * rowMeans(ranks)
stopifnot(all(sum_first == prior$c_adult_ac))
cat(sum(initial != sum_first), "changed means out of", length(initial), "\n")
position <- signal[x, on = .(chrom, start, gene), which = TRUE]
stopifnot(!anyNA(position), identical(x$c_adult_ac, sum_first[position]))
set(x, j = "first", value = initial[position])
old_rank <- rank_positions(x, "first")
new_rank <- rank_positions(x, "c_adult_ac")
delta <- which(old_rank$low != new_rank$low | old_rank$high != new_rank$high)
table <- x[delta, .(chrom, start, gene, first, c_adult_ac)]
table[, c("initial_low", "correct_low") := .(old_rank$low[delta], new_rank$low[delta])]
print(table)
write_precise(table, "verification/contacts/38g12_rounding_cut.tsv")
impact <- list()
for (mark in names(material$dna)) {
    matrix <- material$dna[[mark]]
    original <- scale_weights(old_rank)$within[, "contrast"]
    corrected <- scale_weights(new_rank)$within[, "contrast"]
    a <- pool_contrasts(as.vector(crossprod(original, matrix)))
    b <- pool_contrasts(as.vector(crossprod(corrected, matrix)))
    impact[[mark]] <- data.table(mark, stage = a$stage, first = a$estimate, corrected = b$estimate,
        change = b$estimate - a$estimate, changed_sign = sign(b$estimate) != sign(a$estimate),
        changed_interval = (abs(a$estimate) > a$radius) != (abs(b$estimate) > b$radius))
}
print(rbindlist(impact))
write_precise(rbindlist(impact), "verification/contacts/38g12_rounding_effects.tsv")

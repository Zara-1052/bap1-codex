# 38_gene_contacts/section_38g2_ranking.R
# When do local and whole-gene rankings select different parts of the genome?
# Unit  a position, with separate high-minus-low weights within and between genes
# Inputs  38f1 positions and 38f2 alternative rankings
# Outputs  tables/scale_weights.rds, ranking_decisions.rds, ranking_ties.tsv.gz
# Working directory  research/R. Rscript 38_gene_contacts/section_38g2_ranking.R

source("38_gene_contacts/scale_data.R")
out <- gene_table_dir
material <- scale_materials()
bins <- material$bins
candidates <- fread(file.path(out, "scale_candidates.tsv.gz"))
primary <- "ac20"
example_gene <- "Kirrel3"

# 38g.7  Compare the two selections before calculating any effect ------------
# At one scale a whole gene can be high. At the other scale its individual
# positions can be high, low or unused. The rank cut uses floor(N/5).
r <- rank_positions(bins, primary)
by_gene <- unique(r[, .(gene, n, gene_score, gene_rank, gene_high, gene_low)])
print(by_gene[, .(genes = .N, bins = sum(n), tail_bins = sum(n %/% 5L)), by = .(gene_high, gene_low)])
print(r[, .(bins = .N, genes = uniqueN(gene)), by = .(high, low)])
example_id <- candidates[name == example_gene, gene]
example <- cbind(bins[, .(chrom, start)], r)[gene == example_id]
example[, boundary := from_top %in% (n[1] %/% 5L + 0:1) | from_bottom %in% (n[1] %/% 5L + 0:1)]
print(example[boundary == TRUE])

# 38g.8  Calculate the weight of an individual bin at each scale --------------
# All bins in a high gene share that gene's weight. For a local contrast
# divide one vote for the gene equally among its high bins and again among
# its low bins. Each signed vector sums to zero.
weights <- scale_weights(r)
example[, between := weights$between[r$gene == example_id, "contrast"]]
example[, within := weights$within[r$gene == example_id, "contrast"]]
print(example[, .(positions = .N, between = sum(between), within = sum(within)), by = .(high, low)])
print(lapply(weights, colSums))

# 38g.9  Examine ties at the actual cut, for every ranking ------------------
# For tied scores the first position in the input wins either tail. Record
# both accepted and rejected members of any tie spanning the boundary.
ranked <- signed <- cut_ties <- list()
for (key in ranking_scores) {
    rank <- if (key == primary) r else rank_positions(bins, key)
    w <- scale_weights(rank)
    stopifnot(sum(w$within[, "contrast"] * rank$score) > 0,
              sum(w$between[, "contrast"] * rank$score) > 0)
    signed[[key]] <- cbind(bins[, ..scale_keys], reference = key,
        between = w$between[, "contrast"], within = w$within[, "contrast"])
    decision <- cbind(bins[, .(chrom, start)], rank)
    decision[, input_order := .I]
    decision[, tied_high := any(high) && any(!high), by = .(gene, score)]
    decision[, tied_low := any(low) && any(!low), by = .(gene, score)]
    top_bottom <- decision[tied_high | tied_low]
    cut_ties[[key]] <- top_bottom
    ranked[[key]] <- decision
    cat(key, nrow(top_bottom), "positions across a boundary tie in", uniqueN(top_bottom$gene), "genes\n")
}
all_weights <- rbindlist(signed)
ties <- rbindlist(cut_ties, idcol = "reference")
print(head(ties))
saveRDS(all_weights, file.path(out, "scale_weights.rds"))
saveRDS(ranked, file.path(out, "ranking_decisions.rds"))
write_precise(ties, file.path(out, "ranking_ties.tsv.gz"))
cat("Saved all weights and individual ranking decisions in", out, "\n")

# 96_gene_development/section_96gd01_fixed_fifths.R
# Where within the most acetylated genes should we measure maturation?
# Unit: a 5 kb interval inside one eligible coding gene.
# Inputs: 38a annotations, 38c common-CpG grid, 38d2 external normal
# reference and 38f1 scale population. No DNA response defines either rank.
# Outputs: tables/genes.tsv.gz, positions.tsv.gz, excluded_positions.tsv.gz,
# example.tsv and chromatin.tsv.
# Working directory: research/R
# Rscript 96_gene_development/section_96gd01_fixed_fifths.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
tables <- "38_gene_contacts/tables"
out <- "96_gene_development/tables"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
example_gene <- "Kirrel3"
gene_parts <- 5L     # upper 1/5 of genes
within_parts <- 5L   # upper and lower 1/5 of positions inside each gene
stopifnot(gene_parts>=2L,within_parts>=2L,gene_parts==floor(gene_parts),within_parts==floor(within_parts))
genes <- as.data.frame(readRDS(file.path(tables, "genes.rds")))
eligible <- as.data.frame(readRDS(file.path(tables, "scale_input.rds")))
grid <- as.data.frame(readRDS(file.path(tables, "grid.rds")))
key <- c("gene", "chrom", "start")

# 1. The common grid includes positions whose genes fail the later
# expression or coverage screen. Keep those positions separate. Use the
# stable ID and the original row number, not a symbol match across releases.
excluded <- anti_join(grid[key], eligible[key], by = key)
missing <- anti_join(eligible[key], grid[key], by = key)
if (nrow(missing)) { print(head(missing)); stop("Absent DNA position") }
write_precise(excluded, file.path(out, "excluded_positions.tsv.gz"))
bins <- eligible %>% mutate(source_row = row_number()) %>%
    select(all_of(key), source_row, ac20, d_adult_ac, d_adult_ub, d_adult_atac) %>%
    left_join(select(grid, all_of(key), n), by = key, relationship = "one-to-one")
cat(nrow(grid), "grid positions,", nrow(excluded), "excluded before ranking\n")
stopifnot(all(bins$n >= 10), all(is.finite(bins$ac20)))

# 2. Each gene receives its mean P20 H3K27ac score across all eligible
# positions. Keep floor(N/gene_parts) genes. An earlier row ID wins an equal rank
# in the ascending order, so a later ID enters the upper group first.
scores <- bins %>% group_by(gene) %>%
    summarise(positions = n(), score = sum(ac20 * (1 / n())), .groups = "drop") %>%
    arrange(gene) %>% mutate(gene_rank = rank(score, ties.method = "first"),
       upper = gene_rank > n() - n() %/% gene_parts, tail_size = positions %/% within_parts) %>%
    left_join(select(genes, gene = row_id, gene_id, name), by = "gene", relationship = "one-to-one")
stopifnot(!anyNA(scores$gene_id), min(scores$positions) >= 6L)
unsupported <- filter(scores,upper,tail_size==0L)
if (!any(scores$upper) || nrow(unsupported)) {
    print(head(unsupported))
    stop("This cut leaves an empty gene group or a selected gene without a position in each tail.")
}
print(scores %>% arrange(gene_rank) %>% filter(abs(gene_rank - (n() - n() %/% gene_parts)) <= 2L))
print(scores %>% group_by(upper) %>% summarise(genes = n(), bins = sum(positions), per_tail = sum(tail_size)))
write_precise(scores, file.path(out, "genes.tsv.gz"))

# 3. Ranking within a gene uses its own two tails. At either cutoff the
# earlier input position wins a tie. Retain middle positions for inspection.
position_ranks <- bins %>% inner_join(filter(scores, upper), by = "gene", relationship = "many-to-one") %>%
    group_by(gene) %>% arrange(source_row, .by_group = TRUE) %>%
    mutate(from_top = rank(-ac20, ties.method = "first"), from_bottom = rank(ac20, ties.method = "first"),
           tied_top = ac20 == ac20[from_top == tail_size] & sum(ac20 == ac20[from_top == tail_size]) > 1L,
           tied_bottom = ac20 == ac20[from_bottom == tail_size] & sum(ac20 == ac20[from_bottom == tail_size]) > 1L,
           side = case_when(from_top <= tail_size ~ "high", from_bottom <= tail_size ~ "low", TRUE ~ "middle"),
           weight_in_gene = if_else(side == "middle", 0, 1 / tail_size)) %>% ungroup()
overlap <- filter(position_ranks, from_top <= tail_size, from_bottom <= tail_size)
if (nrow(overlap)) { print(head(overlap)); stop("High and low share a position") }
tails <- filter(position_ranks, side != "middle")
balance <- tails %>% group_by(gene, side) %>% summarise(weight = sum(weight_in_gene), .groups = "drop")
stopifnot(nrow(balance) == 2L * sum(scores$upper), all(abs(balance$weight - 1) < 1e-13))
print(count(position_ranks, side, tied_top, tied_bottom))
example <- position_ranks %>% filter(name == example_gene) %>%
    select(name, gene_id, chrom, start, n, ac20, from_top, from_bottom, side, weight_in_gene)
print(head(arrange(example, from_top), 5))
write_precise(example, file.path(out, "example.tsv"))
write_precise(position_ranks, file.path(out, "positions.tsv.gz"))

# 4. These are changes in chromatin percentiles measured in the adult
# laboratory samples. The P20 normal score stays fixed for both genotypes.
chromatin <- tails %>% group_by(gene, side) %>%
    summarise(across(c(d_adult_ub, d_adult_ac, d_adult_atac), mean), .groups = "drop") %>%
    tidyr::pivot_longer(starts_with("d_adult"), names_to = "mark", values_to = "change") %>%
    group_by(side, mark) %>% summarise(change = mean(change), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = side, values_from = change) %>% mutate(high_minus_low = high - low)
print(chromatin)
write_precise(chromatin, file.path(out, "chromatin.tsv"))
cat("Saved gene and interval ranks, including unused positions, under", out, "\n")

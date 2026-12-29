# 15_cell_identity/section_15n_external_eomes.R
# What Eomes evidence is present in the independent Zhao libraries?
# Unit    One retained public STAR run, with six annotated junctions
# Inputs  16a manifest, 15h exon definitions and retained STAR summary files
# Outputs 15_cell_identity/tables/zhao_subset.tsv and zhao_retained.tsv
# From research/R in cleave run   Rscript 15_cell_identity/section_15n_external_eomes.R

suppressPackageStartupMessages(library(dplyr))
out <- "15_cell_identity/tables"
star <- "../investigations/perturbation_rna/results/star"
available <- read.delim("16_external_rna/tables/retained_alignments.tsv",quote = "")
subset_runs <- c("SRR39685811","SRR39685816","SRR39685817")
gene <- "ENSMUSG00000032446.14"

# 15n.1  Reuse all six exact introns. STAR uses one-based inclusive introns.
junctions <- read.delim(file.path(out,"adult_junctions.tsv"),quote = "",na.strings = c("","NA")) %>%
  filter(!is.na(transcripts)) %>% distinct(intron_start,intron_end) %>% arrange(intron_start,intron_end)
stopifnot(nrow(junctions) == 6L)
completed <- filter(available,complete)
stopifnot(all(subset_runs %in% completed$run_accession))
key <- with(junctions,paste(intron_start+1L,intron_end))
measure <- function(m) {
  folder <- file.path(star,m$run_accession)
  reads <- data.table::fread(file.path(folder,"ReadsPerGene.out.tab"),header = FALSE,
                             data.table = FALSE,nThread = 1)
  counts <- reads[reads[[1]] == gene, ]
  stopifnot(nrow(counts) == 1L)
  table <- data.table::fread(file.path(folder,"SJ.out.tab"),header = FALSE,data.table = FALSE,nThread = 1)
  matches <- table[table[[1]] == "chr9" & table[[4]] == 1L, ]
  reported <- matches[[7]][match(key,paste(matches[[2]],matches[[3]]))]
  reported[is.na(reported)] <- 0L
  row <- data.frame(run = m$run_accession,m[c("sample","title","assay","condition")],
                    unstranded = counts[[2]],first = counts[[3]],second = counts[[4]])
  for (j in seq_along(reported)) row[[paste0("J",j)]] <- reported[j]
  row
}
# 15n.2  Preserve the three-run convenience subset separately. No condition
# contrast is inferred from these first three completed runs. The larger
# table includes only runs with a complete receipt, never placeholder zeros.
all_results <- bind_rows(lapply(seq_len(nrow(completed)),function(i) measure(completed[i, ])))
historical <- all_results[match(subset_runs,all_results$run), ]
print(historical)
readr::write_tsv(historical,file.path(out,"zhao_subset.tsv"),num_threads = 1)
readr::write_tsv(all_results,file.path(out,"zhao_retained.tsv"),num_threads = 1)
cat(nrow(all_results),"of",nrow(available),"manifest rows have retained STAR results\n")

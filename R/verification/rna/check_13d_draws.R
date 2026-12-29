# From research/R run   Rscript verification/rna/check_13d_draws.R
# Original weights were not saved. Compare re-created draws in two linked
# calculations to the same version of the NumPy random integer stream.
rows <- list()
for (version in c("","_updated_symbols")) for (source_name in c("p12_tads","p12_early_modality","salmon_all")) {
  stem <- paste0(source_name,version)
  file <- file.path("13_cell_state/tables",paste0("development_blocks_",stem,".rds"))
  d <- readRDS(file)
  legacy <- file.path("verification/rna/reference_13d",stem)
  units <- read.delim(paste0(legacy,"_units.tsv.gz"))
  weights <- as.matrix(read.delim(paste0(legacy,"_weights.tsv.gz"),header = FALSE))
  current <- t(apply(d$draws,2,tabulate,nbins = length(d$blocks)))
  stopifnot(identical(dim(current),dim(weights)),identical(d$gene,units$gene))
  rows[[stem]] <- data.frame(source = stem, genes = length(d$gene), blocks = length(d$blocks),
      replicates = nrow(weights), unit_errors = sum(units$block != d$blocks[d$block_id]),
      index_errors = sum(units$index != d$block_id-1L), weight_errors = sum(current != weights))
}
checks <- do.call(rbind,rows)
print(checks)
write.table(checks,"verification/rna/13d_draws.tsv",sep = "\t",quote = FALSE,row.names = FALSE)
stopifnot(all(checks$unit_errors == 0),all(checks$index_errors == 0),all(checks$weight_errors == 0))

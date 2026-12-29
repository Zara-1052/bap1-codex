# 10_rna/section_10b_reads.R
# How much paired nuclear RNA maps to the exon transcriptome?
# Unit    One deposited read pair. Salmon assigns fractional counts to isoforms.
# Input   10a run manifest, available local FASTQs and the GENCODE vM10 index
# Output  10_rna/quantified/<accession>/ and tables/fastq_availability.tsv
# From research/R on EC2 run   Rscript 10_rna/section_10b_reads.R

rna_lab <- "/data2/rs_256/rnaseq/mouse"
salmon <- "/home/ubuntu/miniconda3/envs/salmon/bin/salmon"
early_downloads <- "/data2/codex/work/scratch/rna/public_fastqs"
out <- "10_rna/quantified"
log_dir <- "logs/rna"
threads <- 4L
manifest <- read.delim("10_rna/tables/public_rnaseq_samples.tsv", as.is = TRUE)
dir.create(out, showWarnings = FALSE, recursive = TRUE)
dir.create(log_dir, showWarnings = FALSE, recursive = TRUE)
Sys.setenv(SALMON_NO_VERSION_CHECK = "1")
cat("Quantifier", system2(salmon, "--version", stdout = TRUE), "\n")

# 10b.1  Distinguish availability from evidence of successful quantification
# Early downloads were released after the first analysis. For those libraries
# 10c starts with retained quant.sf. Never substitute a different run.
read_pair <- function(i) {
  row <- manifest[i, ]
  if (row$route == "local_sra_fastq") {
    files <- file.path(rna_lab, "fastqs", paste0(row$local_sample, "_", 1:2, ".fastq.gz"))
  } else if (row$route == "public_original_fastq") {
    files <- file.path(early_downloads, paste0(row$accession, ".", 1:2, ".original.fastq.gz"))
    if (all(file.exists(files))) {
      stopifnot(all(file.size(files) == c(row$size1, row$size2)),
                all(tools::md5sum(files) == c(row$md5_1, row$md5_2)))
    }
  } else {
    files <- file.path(early_downloads, paste0(row$accession, "_", 1:2, ".fastq.gz"))
  }
  data.frame(accession = row$accession, stage = row$stage, route = row$route,
             pair_count = row$read_count, mate1 = files[1], mate2 = files[2],
             present = all(file.exists(files)))
}
fastqs <- do.call(rbind, lapply(seq_len(nrow(manifest)), read_pair))
print(with(fastqs, table(stage, route, present)))
write.table(fastqs, "10_rna/tables/fastq_availability.tsv", row.names = FALSE,
            sep = "\t", quote = FALSE)
available <- subset(fastqs, present)
stopifnot(nrow(available) > 0, !anyDuplicated(available$accession))

# 10b.2  Use automatic library inference and both sequence and GC correction
# Each run has its own bias model. The order of parallel updates can change the
# estimated counts. Use a new destination for each independent run.
for (i in seq_len(nrow(available))) {
  run <- available[i, ]
  folder <- file.path(out, run$accession)
  if (file.exists(folder)) stop("Select a fresh destination before running ", folder)
  arguments <- c("quant", "--index", file.path(rna_lab, "vM10_index"),
                 "--libType", "A", "--mates1", run$mate1, "--mates2", run$mate2,
                 "--threads", threads, "--validateMappings", "--seqBias", "--gcBias",
                 "--output", folder)
  cat(sprintf("%s  %s %s\n", Sys.time(), salmon, paste(arguments, collapse = " ")))
  log_file <- file.path(log_dir, paste0(basename(out), "_", run$accession, ".log"))
  status <- system2(salmon, shQuote(arguments), stdout = log_file, stderr = log_file)
  if (status != 0L) stop("Salmon exited with status ", status, "  ", log_file)
  info <- jsonlite::read_json(file.path(folder, "aux_info/meta_info.json"), simplifyVector = TRUE)
  stopifnot(info$num_processed == run$pair_count, info$percent_mapped > 0,
            info$percent_mapped <= 100, file.exists(file.path(folder, "quant.sf")))
  cat(sprintf("Processed %d pairs, %.3f%% mapped, library %s\n",
              info$num_processed, info$percent_mapped, info$library_types))
}

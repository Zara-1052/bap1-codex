# 37_nuclear/section_37q1_normal_chip.R
# Which P7 and P60 whole-cerebellum H3K27ac libraries can test a broader history?
# Unit  paired metadata keys for each single-end sequencing run
# Inputs  41a GEO samples, archived ENA run records and retained mm10 alignments
# Outputs  37_nuclear/tables/frank_{h3k27ac_runs,realignments}.tsv
# Working directory  research/R. Rscript 37_nuclear/section_37q1_normal_chip.R

suppressPackageStartupMessages(library(data.table))
source("37_nuclear/normal_reads.R")
setDTthreads(1L)
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")
fastq <- Sys.getenv("FRANK_FASTQ_DIR", file.path(work, "scratch/nuclear"))
index <- Sys.getenv("MM10_INDEX", "/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10")
saved <- file.path(work, "retained/nuclear/single")
out <- "37_nuclear/tables"
dir.create(file.path(out, "frank_reads"), recursive = TRUE, showWarnings = FALSE)
runs <- fread(file.path(work, "downloads/nuclear/frank_runs.tsv"), integer64 = "double")
sample_table <- fread("41_development/tables/GSE60731_samples.tsv", na.strings = c("", "NA"))
soft <- readLines(file.path(work, "downloads/geo/GSE60731.soft"), warn = FALSE)
stopifnot(any(grepl("PRJNA259371", soft)))

# 37q1.1  Match the experiment before selecting by assay and age ------------
sample_table[, experiment_accession := sub(".*term=(SRX[0-9]+).*", "\\1", relation)]
stopifnot(!anyDuplicated(sample_table$experiment_accession), !anyDuplicated(runs$experiment_accession))
all_runs <- merge(runs, sample_table, by = "experiment_accession", all = TRUE)
setcolorder(all_runs, unique(c(names(runs), names(sample_table))))
unmatched <- all_runs[is.na(run_accession) | is.na(sample)]
if (nrow(unmatched)) { print(unmatched[1L]); stop("Unpaired accession") }
selected <- all_runs[grepl("H3K27ac", title, ignore.case = TRUE)]
selected[, age := sub("^(P[0-9]+).*", "\\1", title)]
selected[, rep := as.integer(sub(".*([0-9])$", "\\1", title))]
setorder(selected, rep, age)
stopifnot(nrow(all_runs) == 63L, setequal(selected$sample, paste0("GSM", 2257519:2257522)),
          all(selected$library_layout == "SINGLE"), setequal(selected$age, c("P7", "P60")),
          all((selected$base_count / selected$read_count) %in% 50:51))
print(selected[, .(sample, run_accession, age, rep, read_count, base_count)])
fwrite(selected, file.path(out, "frank_h3k27ac_runs.tsv"), sep = "\t", na = "NA")

# 37q1.2  Start at original read alignments when FASTQs are absent --------
# The retained Parquet rows represent mapped autosomal reads, including
# MAPQ < 30. The total and mapped counters in the supplied JSON cannot
# independently reproduce alignment. Recount the contained rows in 37q2.
aligned <- list()
for (i in seq_len(nrow(selected))) {
    row <- selected[i]
    id <- row$run_accession
    fq <- file.path(fastq, paste0(id, ".fastq.gz"))
    if (file.exists(fq)) {
        details <- align_normal_chip(row, fq, index, file.path(out, "frank_reads"))
        input <- "FASTQ"
        path <- details$path
    } else {
        path <- file.path(saved, paste0(id, ".parquet"))
        input <- "mapped autosomal rows"
        details <- jsonlite::fromJSON(file.path(saved, paste0(id, ".json")))
        stopifnot(details$accession == id, details$age == row$age, details$rep == row$rep,
                  details$reads == row$read_count, details$bases == row$base_count,
                  details$fq_md5 == row$fastq_md5, details$bytes == file.size(path),
                  details$sha256 == digest::digest(file = path, algo = "sha256"))
    }
    aligned[[id]] <- data.table(accession = id, age = row$age, rep = row$rep,
            reads = row$read_count, bases = row$base_count, mapped = details$mapped,
            autosomal = details$autosomal, mapq30 = details$mapq30, bytes = file.size(path),
            sha256 = digest::digest(file = path, algo = "sha256"), fq_md5 = row$fastq_md5,
            started_with = input, path = path)
}
records <- rbindlist(aligned)
print(records[, .(accession, started_with, autosomal, mapq30)])
fwrite(records, file.path(out, "frank_realignments.tsv"), sep = "\t")
cat("Saved exact sample and run assignments in", out, "\n")

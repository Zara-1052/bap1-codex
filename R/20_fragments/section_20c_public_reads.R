# 20_fragments/section_20c_public_reads.R
# What can the archived public realignments tell us about retained read depth?
# Unit: one adult paired-end library, with individual paired fragments.
# Inputs: 20a public runs, saved trim and alignment records, fragment Parquets.
# Outputs: 20_fragments/tables/public_depth.tsv and public_chunks.tsv.
# Working directory: research/R
# Rscript 20_fragments/section_20c_public_reads.R

library(data.table)
library(jsonlite)
setDTthreads(1L)
source("shared/formats.R")
out <- "20_fragments/tables"
records <- "../investigations/fragments/results"
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")
libraries <- fread(file.path(out, "realignments.tsv"))
reference <- fread(file.path(work, "reference_data/mm10.fa.fai"), header = FALSE)
sizes <- reference$V2[match(paste0("chr", 1:19), reference$V1)]

# 20c.1  Identify how the raw data entered each comparison ----
# Thirty-one libraries used original submitted FASTQs. For six others the
# archive supplied normalized SRA records. The removed raw files prevent a
# new alignment, even though trimming and alignment records remain.
libraries[, mates_present := file.exists(file.path(work, "scratch/fragments", run, "in1.fq.gz")) &
                             file.exists(file.path(work, "scratch/fragments", run, "in2.fq.gz"))]
libraries[, archive_present := file.exists(file.path(work, "scratch/fragments", run, paste0(run, ".sra")))]
print(libraries[, .(runs = .N, fastq_pairs = sum(mates_present), archives = sum(archive_present)),
                by = .(assay, route)])
if (any(!file.exists(libraries$retained))) stop("Missing ", libraries[!file.exists(retained), run][1])

# 20c.2  Recover filtered pairs from the archived fastp counters ----
# A spot has two reads. Use total_bases as a second check when different
# collections have different read lengths. Keep chunk identities and errors.
read_run <- function(row) {
  trim <- fromJSON(file.path(records, paste0(row$run, "_trim.json")))
  completed <- fromJSON(file.path(records, paste0(row$run, "_complete.json")))
  pre <- trim$summary$before_filtering
  post <- trim$summary$after_filtering
  stopifnot(trim$run == row$run, trim$route == row$route, row$sample == completed$label,
            pre$total_reads == 2 * row$spots, pre$total_bases == row$bases,
            post$total_reads %% 2 == 0, post$total_reads == trim$filtering$passed_filter_reads)
  chunks <- as.data.table(completed$chunks)
  stopifnot(identical(chunks$chunk, trim$pairs), !anyDuplicated(chunks$chunk))
  chunks[, run := row$run]
  totals <- chunks[, lapply(.SD, sum), .SDcols = c("all_pairs","proper","autosomes","mapq30",
                                                    "sex_x","sex_y","disagree_tlen")]
  stopifnot(totals$all_pairs == post$total_reads / 2)

  # 20c.3  Count every retained row independently of those counters ----
  # Only autosomal proper pairs survived to this stage. Their endpoints
  # must lie within the same mm10 lengths used in the lab BAM check.
  f <- read_parquet(row$retained)
  invalid <- !(f$ch %in% 1:19) | f$left < 0 | f$span < 1 | f$left + f$span > sizes[f$ch] |
             !(f$fwd_r1 %in% 0:1) | f$mapq < 0 | f$mapq > 255
  if (any(invalid)) {
    print(head(f[invalid, ]))
    stop(row$run, " has invalid fragments")
  }
  depth <- cbind(row[, .(run, sample, assay, route, raw_pairs = spots)],
                 totals[, .(all_pairs, proper, sex_x, sex_y, disagree_tlen)],
                 data.table(autosomes = nrow(f), mapq30 = sum(f$mapq >= 30L),
                            median_length = median(f$span), n_chunks = nrow(chunks),
                            pair_fraction = nrow(f) / row$spots,
                            mapq30_fraction = mean(f$mapq >= 30L),
                            sha256 = digest::digest(row$retained, file = TRUE, algo = "sha256")))
  stopifnot(depth$autosomes == totals$autosomes, depth$mapq30 == totals$mapq30)
  cat(row$run, row$sample, nrow(f), "autosomal fragments\n")
  list(depth = depth, chunks = chunks)
}

runs <- lapply(seq_len(nrow(libraries)), function(i) read_run(libraries[i]))
depth <- rbindlist(lapply(runs, "[[", "depth"))
chunks <- rbindlist(lapply(runs, "[[", "chunks"))
print(depth[, .(n = .N, minimum = min(pair_fraction), maximum = max(pair_fraction)), by = assay])
fwrite(depth, file.path(out, "public_depth.tsv"), sep = "\t")
fwrite(chunks, file.path(out, "public_chunks.tsv"), sep = "\t")
cat("Saved public_depth.tsv and public_chunks.tsv in", out, "\n")

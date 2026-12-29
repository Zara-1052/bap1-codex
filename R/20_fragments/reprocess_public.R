# 20_fragments/reprocess_public.R
# Which proper autosomal fragments would the historical public alignment retain?
# Unit: a public library with its two original FASTQs or normalized SRA object.
# Inputs: public_metadata.tsv from 20a and user-staged raw inputs named below.
# Outputs: new trimmed mates, BAMs, QC and fragments under BAP1_PUBLIC_RUN.
# Working directory: research/R
# Rscript 20_fragments/reprocess_public.R
# Optional upstream route. These raw files were removed on EC2. Use 20c to
# begin with supplied fragments. This file makes no network requests.

library(data.table)
library(xml2)
library(jsonlite)
setDTthreads(2L)
source("shared/formats.R")
source("20_fragments/mate_table.R")
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")
mariner <- file.path(work, "environments/mariner_env")
bin <- file.path(mariner, "bin")
sra_bin <- "/home/ubuntu/miniconda3/envs/te_analysis/bin"
index <- Sys.getenv("MM10_INDEX", "/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10")
input <- Sys.getenv("BAP1_FASTQ_ROOT")
output <- Sys.getenv("BAP1_PUBLIC_RUN")
threads <- 4L
run_id <- Sys.getenv("BAP1_PUBLIC_ACCESSION", "SRR37101562")
mm10 <- fread(file.path(work, "reference_data/mm10.fa.fai"), header = FALSE)
metadata <- fread("20_fragments/tables/public_metadata.tsv", integer64 = "double", na.strings = "NA")
library_id <- fread("20_fragments/tables/realignments.tsv")[run == run_id]
sample_row <- metadata[run_accession == run_id]
stopifnot(nrow(library_id) == 1L, nrow(sample_row) == 1L, sample_row$tissue == "cerebellum",
          sample_row$library_layout == "PAIRED", grepl("CUT&RUN", sample_row$comment, fixed = TRUE))

# 20c.i  Check the exact release and the mate labels, including mirror metadata ----
# For SRR37101534 the archive's alternate S3 address identified the same bytes.
# SRR37101569 and SRR37101563 used the original FASTQ route on resumption.
if (library_id$route == "original") {
  input_names <- c(sample_row$filename1, sample_row$filename2)
  expected_md5 <- c(sample_row$md51, sample_row$md52)
  expected_size <- c(sample_row$size1, sample_row$size2)
  stopifnot(all(input_names == paste0(library_id$sample, "R", 1:2, ".fastq.gz")))
} else {
  input_names <- paste0(run_id, ".sra")
  xml <- lapply(Sys.glob(file.path(work, "downloads/bap1/sra_part*.xml")), read_xml)
  query <- sprintf(".//RUN[@accession='%s']//SRAFile[@semantic_name='SRA Normalized']", run_id)
  sra <- do.call(c, lapply(xml, function(doc) as.list(xml_find_all(doc, query))))
  stopifnot(length(sra) == 1L)
  expected_md5 <- xml_attr(sra[[1]], "md5")
  expected_size <- as.numeric(xml_attr(sra[[1]], "size"))
  if (run_id == "SRR37101534") {
    alternative <- xml_attr(xml_find_all(sra[[1]], "./Alternatives"), "url")
    stopifnot(expected_size == 1842661080, expected_md5 == "ade717b7ee553cbab08d74a03c1aaa79",
              paste0("https://sra-pub-run-odp.s3.amazonaws.com/sra/", run_id, "/", run_id) %in% alternative)
  }
}
print(data.frame(input_names, expected_size, expected_md5))

# 20c.ii  Rebuild only if the matching local files are provided ----
if (!nzchar(input) || !nzchar(output)) {
  cat("No alignment requested. Supply BAP1_FASTQ_ROOT and a fresh BAP1_PUBLIC_RUN for these files.\n")
} else {
  files <- file.path(input, input_names)
  stopifnot(all(file.exists(files)), all(file.size(files) == expected_size),
            all(unname(tools::md5sum(files)) == expected_md5))
  folder <- file.path(output, run_id)
  if (dir.exists(folder)) stop("Select a new destination for ", run_id)
  dir.create(folder, recursive = TRUE)
  Sys.setenv(NCBI_SETTINGS = file.path(folder, "ncbi_settings"), TMPDIR = folder,
             PATH = paste(bin, Sys.getenv("PATH"), sep = ":"))
  mates <- files
  if (library_id$route == "normalized_sra") {
    source("10_rna/split_spots.R")
    stopifnot(system2(file.path(sra_bin, "vdb-validate"), shQuote(files)) == 0L)
    mates <- file.path(folder, paste0("in", 1:2, ".fq.gz"))
    split_spots_to_fastq(files, mates, library_id$spots, bin = sra_bin)
  }
  first_id <- function(path) {
    con <- gzfile(path, "rt")
    on.exit(close(con))
    sub("/[12]$", "", sub("[[:space:]].*$", "", readLines(con, n = 1L)))
  }
  stopifnot(identical(first_id(mates[1]), first_id(mates[2])))

  # Paired adapter detection, poly-G trimming and minimum length 20.
  # There is no deduplication at this stage.
  trimmed <- file.path(folder, paste0("trim", 1:2, ".fq.gz"))
  qc_file <- file.path(folder, "fastp.json")
  settings <- c("-i", mates[1], "-I", mates[2], "-o", trimmed[1], "-O", trimmed[2],
                "--thread", min(threads, 4L), "--length_required", 20, "--detect_adapter_for_pe",
                "--trim_poly_g", "--compression", 1, "--split_by_lines", 12000000,
                "--json", qc_file, "--html", file.path(folder, "fastp.html"))
  stopifnot(system2(file.path(bin, "fastp"), shQuote(settings)) == 0L)
  qc <- fromJSON(qc_file)$summary
  stopifnot(qc$before_filtering$total_reads == 2 * library_id$spots,
            qc$before_filtering$total_bases == library_id$bases)
  chunks <- function(i) sort(Sys.glob(file.path(folder, paste0("*.trim", i, ".fq.gz"))))
  read1 <- chunks(1)
  read2 <- chunks(2)
  stopifnot(length(read1) > 0L, identical(sub("trim1", "trim2", read1, fixed = TRUE), read2))

  # Bowtie is retained for alignment only. The R mate rules from 20b are
  # applied independently to each chunk and the biological sample stays whole.
  decoder <- compile_bam_reader(mariner)
  aligned <- vector("list", length(read1))
  for (i in seq_along(read1)) {
    empty <- !length(first_id(read1[i]))
    stopifnot(empty == !length(first_id(read2[i])))
    if (empty) next
    bam <- file.path(folder, sprintf("%04d.bam", i))
    options <- c("-p", threads, "--dovetail", "--phred33", "--seed", "1", "-x", index,
                 "-1", read1[i], "-2", read2[i])
    command <- paste(shQuote(file.path(bin, "bowtie2")), paste(shQuote(options), collapse = " "),
                     "|", shQuote(file.path(bin, "samtools")), "view -b -o", shQuote(bam), "-")
    stopifnot(system2("bash", c("-o", "pipefail", "-c", shQuote(command))) == 0L)
    aligned[[i]] <- read_fragment_pairs(bam, "unsorted", file.path(bin, "samtools"), decoder, mm10)
  }
  totals <- colSums(do.call(rbind, lapply(aligned, "[[", "counts")))
  fragments <- rbindlist(lapply(aligned, "[[", "fragments"))
  setorder(fragments, ch, left, span, mapq, fwd_r1)
  stopifnot(2 * totals["all_pairs"] == qc$after_filtering$total_reads,
            nrow(fragments) == totals["autosomes"], sum(fragments$mapq >= 30L) == totals["mapq30"])
  write_fragment_file(fragments, file.path(folder, paste0(run_id, ".parquet")))
  fwrite(as.data.table(as.list(totals)), file.path(folder, "counts.tsv"), sep = "\t")
  print(totals)
}

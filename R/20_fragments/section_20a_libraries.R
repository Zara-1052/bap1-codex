# 20_fragments/section_20a_libraries.R
# Which cerebellar chromatin libraries are comparable across assays and ages?
# Unit: a run, its BioSample and, when held locally, an alignment file.
# Inputs: ENA table, downloaded BioSample/SRA XML, sample sheets, BAM headers.
# Outputs: tables/public_metadata.tsv, local_bams.tsv, realignments.tsv.
# Working directory: research/R
# Rscript 20_fragments/section_20a_libraries.R

library(data.table)
library(xml2)
setDTthreads(2)
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")
sheets <- "/data2/rs_256/workdir/DPA/samplesheets"
sorted_bams <- "/data2/rs_256/workdir/aligned.aug10/sorted"
atac_root <- "/data/rs_256/atac_workdir/aligned.aug10"
variant_root <- "/data/rs_256/workdir/aligned.aug10"
samtools <- file.path(work, "environments/mariner_env/bin/samtools")
ena_path <- "../investigations/rna/tables/public_bioproject_ena.tsv"
track_path <- "../manifests/chromatin_tracks.tsv"
out <- "20_fragments/tables"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# 20a.1  Connect experiments to animals as far as the submitted fields permit ----
# A date can define a collection block. Neither it nor the submitting lab's
# consecutive 'number' field establishes that animals are shared between marks.
ena <- fread(ena_path, colClasses = "character", na.strings = c("", "NA"))
stopifnot(all(ena$study_accession == "PRJNA1418631"), !anyDuplicated(ena$run_accession),
          !anyDuplicated(ena$sample_accession))
read_sample <- function(x) {
  stopifnot(xml_attr(x, "access") == "public")
  attributes <- xml_find_all(x, "./Attributes/Attribute")
  lab_name <- xml_find_all(x, "./Ids/Id[@db_label='Sample name']")
  stopifnot(length(lab_name) == 1L, !anyDuplicated(xml_attr(attributes, "attribute_name")))
  c(list(sample_accession = xml_attr(x, "accession"), public_name = xml_text(lab_name),
         comment = xml_text(xml_find_first(x, "./Description/Comment/Paragraph"))),
    as.list(setNames(xml_text(attributes), xml_attr(attributes, "attribute_name"))))
}
read_experiment <- function(x) {
  title <- xml_text(xml_find_first(x, "./EXPERIMENT/TITLE"))
  sample_id <- xml_text(xml_find_first(x, "./SAMPLE/IDENTIFIERS/EXTERNAL_ID[@namespace='BioSample']"))
  rbindlist(lapply(xml_find_all(x, "./RUN_SET/RUN"), function(run) {
    originals <- xml_find_all(run, ".//SRAFile[@supertype='Original']")
    originals <- originals[order(xml_attr(originals, "filename"))]
    row <- list(run_accession = xml_attr(run, "accession"), xml_title = title,
                sample_check = sample_id, spots = as.numeric(xml_attr(run, "total_spots")),
                bases = as.numeric(xml_attr(run, "total_bases")), n_files = length(originals))
    for (i in seq_along(originals)) {
      for (key in c("filename", "md5", "size", "url"))
        row[[paste0(key, i)]] <- xml_attr(originals[[i]], key)
    }
    row
  }), fill = TRUE)
}
xml_root <- file.path(work, "downloads/bap1")
samples <- rbindlist(lapply(Sys.glob(file.path(xml_root, "biosample_part*.xml")), function(path) {
  rbindlist(lapply(xml_find_all(read_xml(path), "./BioSample"), read_sample), fill = TRUE)
}), fill = TRUE)
runs <- rbindlist(lapply(Sys.glob(file.path(xml_root, "sra_part*.xml")), function(path) {
  rbindlist(lapply(xml_find_all(read_xml(path), "./EXPERIMENT_PACKAGE"), read_experiment), fill = TRUE)
}), fill = TRUE)
stopifnot(!anyDuplicated(samples$sample_accession), !anyDuplicated(runs$run_accession))
unlinked_samples <- ena[!samples, on = "sample_accession"]
unlinked_runs <- ena[!runs, on = "run_accession"]
if (nrow(unlinked_samples) + nrow(unlinked_runs) > 0) {
  print(head(rbind(unlinked_samples, unlinked_runs)))
  stop("Check submitted accessions")
}
public <- merge(merge(ena, samples, by = "sample_accession"), runs, by = "run_accession")
stopifnot(nrow(public) == nrow(ena),
          all(is.na(public$sample_check) | public$sample_check == public$sample_accession),
          all(mapply(function(x, y) grepl(x, y, fixed = TRUE), public$xml_title, public$experiment_title)))
setcolorder(public, c(names(ena), setdiff(names(samples), names(ena)), setdiff(names(runs), names(ena))))
print(public[, .(n = .N, ages = paste(sort(unique(age)), collapse = ", "),
                 dates = uniqueN(collection_date)), by = xml_title])
fwrite(public, file.path(out, "public_metadata.tsv"), sep = "\t", na = "NA")

# 20a.2  Link local files by name and sample sheet, preserving separate age labels ----
# Public ATAC BAM names contain the assay label alone. The P12 ac and me3
# alignments also contain the exact accession. The early ub and adult RING1B
# sample sheets supply independent paths. Only three RING1B pairs are primary.
local <- public[grepl("^(ATAC_|H3K27(ac|me3)_early)", xml_title),
                .(sample = public_name, run = run_accession, assay = sub("_.*", "", xml_title),
                  stage = ifelse(grepl("_early", xml_title), "P12", "adult"),
                  gt = ifelse(endsWith(xml_title, "control"), "ctrl", "mut"),
                  role = "primary", age, collection = collection_date, sex, public_pairs = spots)]
local[assay != "ATAC", bam := file.path(sorted_bams, "P12",
                         paste0("sorted_", sample, "_", run, "_aligned_reads.bam"))]
find_atac <- function(name) {
  p <- Sys.glob(file.path(atac_root, "251126_ATAC_adult*", paste0(name, "_aligned_reads.bam")))
  if (length(p) != 1) stop(name, " matched ", length(p), " BAMs")
  p
}
local[assay == "ATAC", bam := vapply(sample, find_atac, character(1))]
ub <- fread(file.path(sheets, "P12_K119ubsamples_instance.csv"))
ub_bams <- ub[, .(sample = paste0("H2AK119ubEarly", ifelse(Condition == "ctrl", "Ctrl", "Mut"), Replicate),
                  assay = Factor, stage = "P12", gt = Condition, role = "primary", bam = bamReads)]
ring <- fread(file.path(sheets, "Ring1B_instance.csv"))
ring_bams <- ring[, .(sample = paste0("Ring1B", SampleID), assay = Factor, stage = "adult",
                      gt = Condition, role = ifelse(Replicate <= 3, "primary", "earlier_batch"),
                      bam = file.path(sorted_bams, basename(bamReads)))]
stopifnot(all((ring_bams$role == "primary") == grepl("260810", ring_bams$bam)))

tracks <- fread(track_path)[stage == "adult" & role == "primary" & mark %in% c("z", "zac", "zub")]
variants <- c(z = "H2AZ", zac = "H2AZac", zub = "H2AZub")
variant_bams <- tracks[, .(sample = paste("variant", mark, condition, replicate, sep = "_"), assay = variants[mark],
                            stage, gt = condition, role, track, rep = replicate, mark,
                            bam = file.path(variant_root, paste0("H2AZ_", condition, "_late_sorted_2/sorted"),
                              paste0("sorted_", variants[mark], "_", condition, "_", replicate, "_late_aligned_reads.bam")))]
stopifnot(all(mapply(function(x, y) grepl(x, y, fixed = TRUE), basename(variant_bams$bam), tracks$path)))
alignments <- rbindlist(list(local, ub_bams, ring_bams, variant_bams), fill = TRUE)
stopifnot(!anyDuplicated(alignments$sample), !anyDuplicated(alignments$bam))
if (any(!file.exists(alignments$bam))) stop("Missing BAM: ", alignments[!file.exists(bam), bam][1])

# 20a.3  Inspect the recorded aligner, read names and mm10 chromosome lengths ----
# --phred33 describes the quality encoding. The minimum mapping quality
# filter in the next section is a separate decision.
mm10 <- fread(file.path(work, "reference_data/mm10.fa.fai"), header = FALSE)
autosomes <- paste0("chr", 1:19)
header_info <- function(path, sample, run) {
  header <- system2(samtools, c("view", "-H", shQuote(path)), stdout = TRUE)
  sq <- strsplit(grep("^@SQ", header, value = TRUE), "\t")
  tag <- function(fields, code) sub(code, "", grep(code, fields, value = TRUE)[1L])
  chrom <- vapply(sq, tag, "", code = "^SN:")
  lengths <- setNames(as.integer(vapply(sq, tag, "", code = "^LN:")), chrom)
  if (!all(lengths[autosomes] == mm10$V2[match(autosomes, mm10$V1)])) stop("Reference mismatch ", path)
  pg <- grep("PN:bowtie2", header, value = TRUE)
  if (length(pg) != 1L || !grepl("mm10", pg)) stop("Check alignment command ", path)
  order <- tag(strsplit(header[1], "\t")[[1]], "^SO:")
  version <- tag(strsplit(pg, "\t")[[1]], "^VN:")
  lane <- NA_character_
  if (startsWith(sample, "variant_") || (!is.na(run) && !startsWith(sample, "ATAC"))) {
    reads <- system(paste(shQuote(samtools), "view", shQuote(path),
                          "2>/dev/null | head -100 | cut -f1"), intern = TRUE)
    stopifnot(length(reads) == 100L)
    if (startsWith(sample, "variant_")) {
      lane <- unique(sub("^([^:]+:[^:]+:[^:]+:[^:]+):.*", "\\1", reads))
      stopifnot(length(lane) == 1L, grepl(sub("_aligned.*", "", sub("^sorted_", "", basename(path))), pg, fixed = TRUE))
    } else if (!all(startsWith(reads, paste0(run, ".")))) stop("Run mismatch ", sample)
  }
  if (!is.na(run)) stopifnot(grepl("--dovetail", pg), grepl("--phred33", pg))
  data.table(order = order, bowtie = version, flowcell_lane = lane, size = file.size(path))
}
headers <- rbindlist(Map(header_info, alignments$bam, alignments$sample, alignments$run))
local_bams <- cbind(alignments, headers)
stopifnot(all(local_bams$order == ifelse(local_bams$assay == "ATAC", "unsorted", "coordinate")))
print(local_bams[, .(libraries = .N, GB = sum(size) / 1e9), by = .(stage, assay, role)])
fwrite(local_bams, file.path(out, "local_bams.tsv"), sep = "\t", na = "NA")

# 20a.4  Distinguish lab BAMs from separate adult public-read reprocessing ----
# SRA-normalized input may differ in read names or qualities. Do not infer
# independent replication from a second count of the same biological material.
realignments <- public[grepl("^(H3K27ac|H3K27me1|H3K4me3|H2AK119ub)_late_", xml_title),
                      .(sample = public_name, run = run_accession, age, collection = collection_date,
                        gt = ifelse(endsWith(xml_title, "control"), "ctrl", "mut"),
                        assay = sub("_.*", "", xml_title), sex, spots, bases,
                        route = ifelse(is.na(url1) | is.na(url2), "normalized_sra", "original"))]
realignments[, retained := file.path(work, "retained/fragments", paste0(run, ".parquet"))]
print(realignments[, .(libraries = .N, retained = sum(file.exists(retained))), by = .(assay, route)])
fwrite(realignments, file.path(out, "realignments.tsv"), sep = "\t", na = "NA")
cat("Saved three run and alignment tables in", out, "\n")

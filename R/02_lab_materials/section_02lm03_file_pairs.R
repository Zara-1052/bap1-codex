# 02_lab_materials/section_02lm03_file_pairs.R
# Do two lanes and two mates represent four animals or one library?
# Unit: one lane, mate and sample in the August submission. Separately,
# one P12 H2AK119ub BAM linked to a public run by its first query name.
# Inputs: 02lm01 submission, reviewer alignment jobs, approved FASTQ roots,
# P12 BAM files, 20a public metadata and 63f retained alignment inventory.
# Outputs: lane and mate availability, unmatched files and BAM identity.
# Working directory: research/R
# Rscript 02_lab_materials/section_02lm03_file_pairs.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "02_lab_materials/tables"
lab <- Sys.getenv("LAB_2", "/data2/rs_256")
fastq <- file.path(lab, "fastq")
relocated <- Sys.getenv("LAB_FASTQ", "/data/fastq")
bams <- file.path(lab, "workdir/aligned.aug10/sorted/P12")
jobs <- "../reviews/opus_audit/genotype_sweep_chromatin/fastq_jobs.tsv"
batch <- read.delim(file.path(out, "submitted_batch.tsv"))
screen <- read.delim("63_chromatin_identity/tables/screen.tsv")
public <- read.delim("20_fragments/tables/public_metadata.tsv", check.names = FALSE)

# 1. Independently recover the two R1 names from each alignment job.
# Preserve the lane and sample suffix. Infer only what the R2 name should
# have been. Count it as present only if a nonempty file exists there.
mapping <- read.delim(jobs, header = FALSE, col.names = c("library", "read1"))
first_mates <- mapping %>% tidyr::separate_rows(read1, sep = ";") %>%
    mutate(file = basename(read1), label = sub("_S[0-9]+_L[0-9]+_R1_001.fastq.gz$", "", file),
           lane = sub(".*_L([0-9]+)_R1_001.fastq.gz$", "\\1", file))
print(head(first_mates %>% select(library, label, lane)))
unsubmitted <- anti_join(first_mates, batch, by = "label")
not_queued <- anti_join(batch, first_mates, by = "label")
if (nrow(unsubmitted) || nrow(not_queued)) {
    print(list(unsubmitted = unsubmitted, not_queued = not_queued))
    stop("Check the submission keys")
}
stopifnot(!anyDuplicated(batch$label), !anyDuplicated(first_mates[c("label", "lane")]))
one <- first_mates %>% select(library, label, lane, filename = file) %>% mutate(mate = 1L)
two <- one %>% mutate(filename = sub("_R1_001", "_R2_001", filename, fixed = TRUE), mate = 2L)
expected <- batch %>% inner_join(bind_rows(one, two), by = "label", relationship = "one-to-many") %>%
    left_join(select(screen, library, supplied_sam), by = "library", relationship = "many-to-one") %>%
    arrange(row, lane, mate)
stopifnot(!anyNA(expected$supplied_sam), !anyDuplicated(expected$filename),
          identical(sort(unique(expected$lane)), c("004", "005")), all(table(expected$label) == 4L))
print(expected[1:4, c("label", "row", "lane", "mate", "supplied_sam")])

# 2. Report any extra matching files and any gaps. Keep file sizes missing
# where no current observation is possible. The screen itself is evidence
# for selected reads only, not a reconstruction of the original lane.
scan_lanes <- function(root) {
    x <- list.files(root, pattern = "^260812_index_.*_001[.]fastq[.]gz$", full.names = TRUE)
    data.frame(filename = basename(x), path = x, bytes = file.size(x))
}
observed <- bind_rows(scan_lanes(fastq), scan_lanes(relocated)) %>% distinct()
extra_files <- anti_join(observed, expected, by = "filename")
write_precise(extra_files, file.path(out, "unmatched_fastqs.tsv"))
lanes <- expected %>% left_join(observed, by = "filename", relationship = "one-to-one") %>%
    mutate(nonempty = !is.na(bytes) & bytes > 0)
availability <- lanes %>% group_by(label, library, supplied_sam) %>%
    summarise(files = n(), nonempty = sum(nonempty), .groups = "drop")
print(availability)
cat(sum(lanes$nonempty), "of", nrow(lanes), "original files currently observed\n")
write_precise(lanes, file.path(out, "lane_pairs.tsv"))
write_precise(availability, file.path(out, "available_libraries.tsv"))

# 3. P12 BAMs belong to a separate experiment. Read the first alignment
# in file order. Check the run prefix against the public label and the
# independently parsed genotype and sample number in each BAM name.
first_read <- function(path) {
    bam <- Rsamtools::BamFile(path, yieldSize = 1L)
    if (!file.exists(Rsamtools::index(bam))) stop("Index missing for ", path)
    open(bam)
    on.exit(close(bam))
    record <- Rsamtools::scanBam(bam, param = Rsamtools::ScanBamParam(what = "qname"))[[1]]
    stopifnot(length(record$qname) == 1L)
    record$qname
}
paths <- sort(Sys.glob(file.path(bams, "*K119ub*.bam")), method = "radix")
qname <- vapply(paths, first_read, "", USE.NAMES = FALSE)
genotype <- sub(".*_early_(ctrl|mut)_([0-9])_H2AK119ub_.*", "\\1", basename(paths))
number <- sub(".*_early_(ctrl|mut)_([0-9])_H2AK119ub_.*", "\\2", basename(paths))
named <- data.frame(path = paths, qname, run = sub("[.].*$", "", qname),
    by_filename = paste0("H2AK119ubEarly", tools::toTitleCase(genotype), number))
identity_table <- named %>% left_join(select(public, run = run_accession, name = public_name),
                            by = "run", relationship = "one-to-one")
unconfirmed <- filter(identity_table, is.na(name) | name != by_filename)
print(select(identity_table, qname, name, by_filename))
write_precise(identity_table, file.path(out, "early_ub_identity.tsv"))
if (nrow(unconfirmed)) {print(unconfirmed); stop("Unconfirmed P12 assignment")}
cat("Saved", nrow(identity_table), "BAM run links under", out, "\n")

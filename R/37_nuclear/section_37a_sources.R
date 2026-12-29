# 37_nuclear/section_37a_sources.R
# Which developing granule-cell samples can be linked to independent studies?
# Unit  one supplementary file, sample or sequencing run
# Inputs  GEO and ENA archives, six BigWigs and Dip-C archive on EC2
# Outputs  37_nuclear/tables/{series_sources,external_marks,external_dip}.tsv,
#          public_samples.tsv.gz, external_runs.tsv.gz and historical sample audit
# Working directory  research/R. Rscript 37_nuclear/section_37a_sources.R

suppressPackageStartupMessages(library(data.table))
source("shared/formats.R")
source("37_nuclear/public_records.R")
setDTthreads(1L)
root <- Sys.getenv("NUCLEAR_SOURCES", "/data2/codex/work/downloads/nuclear")
chromosomes <- fread("/data2/codex/work/reference_data/mm10.fa.fai", header = FALSE)
auto <- paste0("chr", 1:19)
lengths <- setNames(chromosomes$V2, chromosomes$V1)[auto]
out <- "37_nuclear/tables"
historical <- "37_nuclear/historical"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(historical, recursive = TRUE, showWarnings = FALSE)
series_ids <- c("GSE339045", "GSE339012", "GSE339015", "GSE339018", "GSE339044", "GSE246785")

# 37a.1  Preserve files advertised only at series level ----------------------
# "NONE" on a sample page can coexist with a genotype-level coverage track.
series_files <- rbindlist(lapply(series_ids, function(id) {
    page <- readLines(file.path(root, paste0(id, ".txt")), warn = FALSE)
    stopifnot(page[1] == paste("^SERIES =", id))
    title <- sub("^!Series_title = ", "", grep("^!Series_title = ", page, value = TRUE))
    urls <- sub("^!Series_supplementary_file = ", "", grep("^!Series_supplementary_file = ", page, value = TRUE))
    as.data.table(list(key = id, title = title, source = sub("^ftp:", "https:", urls), name = basename(urls)))
}))
mouse_files <- series_files[!(key == "GSE246785" & grepl("human", name))]
print(mouse_files[, .N, by = key])
fwrite(mouse_files, file.path(out, "series_sources.tsv"), sep = "\t")

# 37a.2  How much of the sample inventory did the early parser miss? --------
# The superseded extraction recognized only an unnumbered field. Retain
# both assignments for every accession, including a literal NONE.
samples <- rbindlist(lapply(series_ids[-1], function(id) geo_family(root, id)))
first_pass <- rbindlist(lapply(series_ids[-1], function(id) geo_family(root, id, numbered = FALSE)))
stopifnot(identical(samples$sample, first_pass$sample), !anyNA(samples$supplementary_file))
audit <- samples[, .(series, sample, corrected = supplementary_file)]
audit[, initial := first_pass$supplementary_file]
print(audit[, .(n = .N, initially_missing = sum(is.na(initial)), supplied_file = sum(corrected != "NONE")), by = series])
fwrite(audit, file.path(historical, "numbered_fields.tsv"), sep = "\t", na = "NA")
fwrite(samples, file.path(out, "public_samples.tsv.gz"), sep = "\t", na = "NA")

# 37a.3  Join both accession keys before summing paired file sizes ----------
chip_runs <- link_ena_runs(root, samples, "GSE339012")
print(chip_runs[1, .(sample, experiment_accession, sample_accession, run_accession, fastq_bytes, fastq_size)])
rna_runs <- link_ena_runs(root, samples, "GSE339044")
hic_runs <- link_ena_runs(root, samples, "GSE339018")
external_runs <- rbind(chip_runs, rna_runs, hic_runs)
print(external_runs[, .(runs = .N, bases = sum(base_count), bytes = sum(fastq_size, na.rm = TRUE)),
                    by = .(series, library_layout)])
fwrite(external_runs, file.path(out, "external_runs.tsv.gz"), sep = "\t", na = "NA")

# 37a.4  Restrict to the six public marks and the mouse 1 Mb color data ----
marks <- mouse_files[key == "GSE339012" & !grepl("e123", name)]
dip <- mouse_files[name == "GSE246785_mouse.cpg_b1m.color2.tar.gz"]
stopifnot(nrow(marks) == 6L, nrow(dip) == 1L)
mark_files <- rbindlist(lapply(seq_len(nrow(marks)), function(i) {
    track_record(file.path(root, marks$name[i]), marks$source[i], lengths)
}))
archive <- file.path(root, dip$name)
members <- utils::untar(archive, list = TRUE)
dip_file <- data.table(file = dip$name, uri = dip$source, size = file.size(archive),
                       sha256 = digest::digest(file = archive, algo = "sha256"), members = sum(!endsWith(members, "/")))
print(mark_files[, .(file, nBasesCovered)])
print(dip_file[, .(file, members)])
fwrite(mark_files, file.path(out, "external_marks.tsv"), sep = "\t")
fwrite(dip_file, file.path(out, "external_dip.tsv"), sep = "\t")
cat("Saved GEO sources, selected marks and paired run accessions in", out, "\n")

# 37_nuclear/public_records.R
# Read archived GEO and ENA text without network access. The sample
# identifier in a SOFT file ends at the next entity of any kind.
geo_family <- function(root, series_id, numbered = TRUE) {
    file <- gzfile(file.path(root, paste0(series_id, "_family.soft.gz")), "rt")
    on.exit(close(file))
    lines <- readLines(file, warn = FALSE)
    headings <- which(startsWith(lines, "^"))
    fields <- c("title", "source_name_ch1", "characteristics_ch1", "description", "data_processing",
                "library_strategy", "relation", "supplementary_file")
    selected <- which(startsWith(lines[headings], "^SAMPLE = "))
    next_row <- c(headings[-1L], length(lines) + 1L)
    samples <- lapply(selected, function(k) {
        sample_id <- sub("^\\^SAMPLE = ", "", lines[headings[k]])
        text <- lines[seq.int(headings[k] + 1L, next_row[k] - 1L)]
        text <- sub("^!Sample_", "", grep("^!Sample_", text, value = TRUE))
        key <- sub(" = .*", "", text)
        value <- sub("^[^=]+ = ", "", text)
        if (numbered) key <- sub("^supplementary_file_[0-9]+$", "supplementary_file", key)
        row <- list(series = series_id, sample = sample_id)
        for (field in fields) {
            row[[field]] <- if (any(key == field)) paste(value[key == field], collapse = " | ") else NA_character_
        }
        as.data.table(row)
    })
    rbindlist(samples)
}

# Each experiment and BioSample pair identifies one GEO sample, potentially
# with several sequencing runs. Preserve missing FTP byte counts.
link_ena_runs <- function(root, samples, id) {
    lines <- readLines(file.path(root, paste0(id, ".txt")), warn = FALSE)
    project <- sub(".*bioproject/(PRJNA[0-9]+).*", "\\1", grep("BioProject: .*bioproject/PRJNA", lines, value = TRUE))
    stopifnot(length(project) == 1L)
    meta <- copy(samples[series == id])
    meta[, experiment_accession := sub(".*term=(SRX[0-9]+).*", "\\1", relation)]
    meta[, sample_accession := sub(".*biosample/(SAMN[0-9]+).*", "\\1", relation)]
    runs <- fread(file.path(root, paste0(id, "_runs.tsv")), sep = "\t", na.strings = c("", "NA"),
                  colClasses = c(fastq_bytes = "character", base_count = "numeric"))
    join_on <- c("experiment_accession", "sample_accession")
    stopifnot(!anyDuplicated(meta, by = join_on), !anyDuplicated(runs$run_accession),
              all(startsWith(meta$experiment_accession, "SRX")), all(startsWith(meta$sample_accession, "SAMN")))
    linked <- merge(meta, runs, by = join_on, all = TRUE)
    unmatched <- linked[is.na(sample) | is.na(run_accession)]
    if (nrow(unmatched)) { print(unmatched[1]); stop("Unmatched public sample or run") }
    linked[, bioproject := project]
    linked[, fastq_size := vapply(strsplit(fastq_bytes, ";", fixed = TRUE), function(v) sum(as.numeric(v)), 0)]
    setcolorder(linked, unique(c(names(meta), names(runs), "bioproject", "fastq_size")))
    linked
}

# A BigWig header describes coverage of a pooled track. These totals
# do not supply replicate counts for a genotype comparison.
track_record <- function(file, source, sizes) {
    bw <- reticulate::import("pyBigWig", convert = FALSE)$open(file)
    on.exit(bw$close())
    lengths <- unlist(reticulate::py_to_r(bw$chroms()))
    # Covered bases and squared depth exceed signed 32-bit range.
    native <- bw$header()
    keys <- c("version", "nLevels", "nBasesCovered", "minVal", "maxVal", "sumData", "sumSquared")
    python <- reticulate::import_builtins(convert = FALSE)
    header <- setNames(lapply(keys, function(k) reticulate::py_to_r(python$float(native[[k]]))), keys)
    stopifnot(reticulate::py_to_r(bw$isBigWig()), all(lengths[names(sizes)] == sizes),
              header$nBasesCovered > 0)
    as.data.table(c(list(file = basename(file), uri = source, size = file.size(file),
                         sha256 = digest::digest(file = file, algo = "sha256")), header))
}

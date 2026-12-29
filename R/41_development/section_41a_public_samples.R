# 41_development/section_41a_public_samples.R
# Which control samples can define developmental changes before testing Bap1?
# Unit: GEO sample, regular archive member, or published workbook row.
# Inputs: archived SOFT, tar files, extracted Purkinje tracks, UCSC chains and
# Minto supplementary workbooks 2, 4, 5 under work/.
# Outputs: 41_development/tables/*samples.tsv, archives.tsv, inventory.tsv,
# purkinje_files.tsv, purkinje_values.tsv, minto_workbooks.tsv and minto_*.rds.
# Working directory: research/R
# Rscript 41_development/section_41a_public_samples.R

source("shared/formats.R")
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")
geo <- file.path(work, "downloads/geo")
literature <- file.path(work, "downloads/literature")
purkinje <- file.path(work, "retained/development/purkinje")
tables <- "41_development/tables"
dir.create(tables, recursive = TRUE, showWarnings = FALSE)
series <- c("GSE60731", "GSE166423", "GSE212441")
sha <- function(file) digest::digest(file = file, algo = "sha256", serialize = FALSE)
save_tsv <- function(x, name) {
  data.table::fwrite(x, file.path(tables, paste0(name, ".tsv")), sep = "\t", na = "NA")
}

# 1. A file name may disagree with its biological label. Keep repeated SOFT
# fields in source order so the title and protocol can be read side by side.
for (id in c(series, "GSE236583", "GSE211309")) {
  info <- readLines(file.path(geo, paste0(id, ".soft")), warn = FALSE)
  stopifnot(info[1] == paste0("^SERIES = ", id))
  cat(id, grep("^!Series_(title|pubmed_id|type) ", info, value = TRUE), sep = "\n")
}
read_sample <- function(lines) {
  lines <- lines[grepl(" = ", lines, fixed = TRUE)]
  key <- sub(" = .*", "", lines)
  value <- sub("^[^=]* = ", "", lines)
  stopifnot(sum(key == "^SAMPLE") == 1)
  fields <- c("title", "source_name_ch1", "characteristics_ch1", "library_strategy",
              "supplementary_file", "relation")
  parts <- lapply(fields, function(f) paste(value[key == paste0("!Sample_", f)], collapse = " | "))
  build <- value[key == "!Sample_data_processing" &
                   grepl("mm(9|10)|GRCm|NCBI37|build", value, ignore.case = TRUE)]
  data.frame(setNames(parts, fields), sample = value[key == "^SAMPLE"],
             build_notes = paste(build, collapse = " | "))
}
for (id in series) {
  lines <- readLines(file.path(geo, paste0(id, "_samples.soft")), warn = FALSE)
  groups <- split(lines, cumsum(startsWith(lines, "^SAMPLE = ")))
  samples <- do.call(rbind, lapply(groups, read_sample))
  stopifnot(!anyDuplicated(samples$sample))
  cat(id, nrow(samples), "samples\n")
  print(subset(samples, sample %in% paste0("GSM", 1486393:1486395), c(sample, title)))
  save_tsv(samples, paste0(id, "_samples"))
}

# 2. Record the input bytes used for build conversion and peak assignment.
# Use the GEO supplements already on disk. Omit the unused broad ChIP archive.
chains <- file.path(work, "reference_data", paste0(c("mm9ToMm10", "mm10ToMm9"), ".over.chain"))
archives <- list.files(geo, "^GSE(60731|212441|166423)_.*[.]tar([.]gz)?$", full.names = TRUE)
archives <- archives[!grepl("ChIP-seq_broadPeaks", archives)]
inputs <- c(chains, paste0(chains, ".gz"), archives)
hashes <- data.frame(file = basename(inputs), bytes = file.size(inputs), sha256 = vapply(inputs, sha, ""))
print(hashes)
save_tsv(hashes, "archives")
archive_members <- function(path) {
  archive <- reticulate::import("tarfile", convert = FALSE)$open(path, "r:*")
  on.exit(archive$close())
  members <- reticulate::iterate(archive$getmembers(), function(item) {
    if (reticulate::py_to_r(item$isfile())) {
      data.frame(archive = basename(path), member = reticulate::py_to_r(item$name),
                 size = reticulate::py_to_r(item$size))
    }
  })
  do.call(rbind, members)
}
inventory <- do.call(rbind, lapply(archives, archive_members))
save_tsv(inventory, "inventory")

# 3. Purkinje cell data serve a separate tissue comparison. Test whether
# the retained tracks contain fractional, single-base or wider observations.
files <- list.files(purkinje, full.names = TRUE)
pc <- data.frame(file = basename(files), bytes = file.size(files), sha256 = vapply(files, sha, ""))
summarise_track <- function(path) {
  bw <- reticulate::import("pyBigWig", convert = FALSE)$open(path)
  on.exit(bw$close())
  first_chr <- names(reticulate::py_to_r(bw$chroms()))[1]
  runs <- read_bigwig(path, first_chr, 3000000L, 10000000L)
  print(head(runs, 4))
  q <- quantile(runs$value, c(0, .25, .50, .95, 1))
  list(header = data.frame(file = basename(path), reticulate::py_to_r(bw$header())),
       values = data.frame(file = basename(path), chrom = first_chr, n = nrow(runs),
                           widths = paste(sort(unique(runs$end - runs$start)), collapse = ","),
                           percentile = names(q), fraction = as.numeric(q)))
}
tracks <- lapply(files[endsWith(files, ".bw")], summarise_track)
pc <- dplyr::left_join(pc, dplyr::bind_rows(lapply(tracks, "[[", "header")),
                       by = "file", relationship = "one-to-one")
save_tsv(pc, "purkinje_files")
save_tsv(dplyr::bind_rows(lapply(tracks, "[[", "values")), "purkinje_values")

# 4. Keep repeated sites and the original text. A DHS intersection can
# generate several rows for one Zic peak. Decide how to collapse them in 41e.
workbooks <- list()
for (k in c(2, 4, 5)) {
  path <- file.path(literature, sprintf("12915_2024_1989_MOESM%d_ESM.xlsx", k))
  digest <- sha(path)
  sheets <- readxl::excel_sheets(path)
  for (i in seq_along(sheets)) {
    tab <- as.data.frame(readxl::read_excel(path, sheet = i, guess_max = 250000,
      trim_ws = FALSE, .name_repair = "minimal"))
    label <- sprintf("minto_%d_%d", k, i - 1)
    workbooks[[label]] <- data.frame(supplement = k, sheet = sheets[i], n = nrow(tab) + 1,
      k = ncol(tab), source = paste0("https://pmc-oa-opendata.s3.amazonaws.com/PMC11367862.1/",
                                     basename(path)), sha256 = digest)
    tab <- tab[rowSums(!is.na(tab)) > 0, , drop = FALSE]
    cat(sheets[i], nrow(tab), "rows\n")
    print(data.frame(field = names(tab), unique = vapply(tab, data.table::uniqueN, 0L, na.rm = TRUE),
                     absent = colSums(is.na(tab))))
    if (label == "minto_2_0") {
      print(table(tab$Label, useNA = "always"))
      print(aggregate(tab[c("Avg Norm Reads (Early)", "Avg Norm Reads (Late)")],
                      list(class = tab$Label), median))
    }
    saveRDS(tab, file.path(tables, paste0(label, ".rds")))
  }
}
save_tsv(do.call(rbind, workbooks), "minto_workbooks")
cat("Sample labels, file identities and workbook rows in", tables, "\n")

# 27_esc/section_27b2_fly_and_mapper.R
# Which reference and aligner were actually available for the spike-in count?
# Unit    one archive response, one retained file or one package member
# Inputs  original fly mirror log, local RefSeq files, Bowtie package metadata and 27b program receipts
# Outputs fly candidates, mapper package and program identities under 27_esc/tables/sources
# From research/R in mariner_env run
# Rscript 27_esc/section_27b2_fly_and_mapper.R

library(data.table)
setDTthreads(1L)
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")
archive <- file.path(work, "retained/polycomb/conway")
tools_dir <- file.path(archive, "tools")
out <- "27_esc/tables/sources"
logs <- "../investigations/polycomb/logs"
prefix <- "GCF_000001215.4_Release_6_plus_ISO1_MT"
build <- "linux-64/bowtie-1.2.3-py37h99015e2_1.tar.bz2"
aligners <- c("bowtie-align-s", "bowtie-inspect-s")
sha <- function(path) digest::digest(file = path, algo = "sha256")

# 1. Check which mirror supplied an assembly digest. A failed request
# or a search with no usable match says nothing about genomic sequence.
# Use only the original response receipts, never a current mirror reply.
mirrors <- c("https://hgdownload.cse.ucsc.edu/goldenPath/dm6/bigZips",
             "https://hgdownload.soe.ucsc.edu/goldenPath/dm6/bigZips",
             "https://s3.amazonaws.com/ucsc-genome-data/dm6/bigZips",
             "https://ucsc-genome-data.s3.amazonaws.com/dm6/bigZips",
             paste0("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/215/", prefix))
urls <- paste0(mirrors, ifelse(grepl("ncbi", mirrors), "/md5checksums.txt", "/md5sum.txt"))
probe <- readLines(file.path(logs, "fly_probe.log"))
start <- match(urls, probe)
stopifnot(!anyNA(start), all(diff(start) > 0L))
responses <- rbindlist(lapply(seq_along(urls), function(i) {
  lines <- probe[seq.int(start[i] + 1L, c(start[-1], length(probe))[i] - 1L)]
  err <- grep("^curl: ", lines, value = TRUE)
  hits <- grep("dm6.fa.gz|genomic.fna.gz", lines, value = TRUE)
  data.table(url = urls[i], matched = length(hits), curl_error = if (length(err)) err[1] else NA_character_,
             status = tail(lines, 1L))
}))
print(responses[, .(url, matched, status)])
fwrite(responses, file.path(out, "fly_mirrors.tsv"), sep = "\t", na = "NA")

# 2. The probe printed the first three names matching a broad pattern.
# This includes transcript and coding-sequence archives. The later fetch
# specified the exact whole-genome filename, the input to 27b.
manifest <- fread(file.path(archive, "dm6_md5sum.txt"), header = FALSE,
                  col.names = c("md5", "file"))
targets <- head(manifest[grepl("dm6.fa.gz|genomic.fna.gz", file)], 3L)
targets[, file := sub("^[.]/", "", file)]
targets[, genome := file == paste0(prefix, "_genomic.fna.gz")]
targets[, present := file.exists(file.path(archive, file))]
stopifnot(sum(targets$genome) == 1L, targets[genome == TRUE, present])
genome_path <- file.path(archive, targets[genome == TRUE, file])
stopifnot(unname(tools::md5sum(genome_path)) == targets[genome == TRUE, md5])
print(targets)
fwrite(targets, file.path(out, "fly_file_selection.tsv"), sep = "\t")

# 3. Conway used Bowtie 1.2.2. The original local probe used this
# portable 1.2.3 build with the small-index executables. Check a single
# package among the Linux builds, including the archived digest and URL.
metadata <- jsonlite::read_json(file.path(archive, "bowtie.json"))
matches <- Filter(function(x) x$basename == build, metadata$files)
if (length(matches) != 1L) stop("Check Bowtie build ", build)
chosen <- matches[[1]]
url <- paste0("https://conda.anaconda.org/bioconda/", build)
pkg <- file.path(tools_dir, basename(build))
md5 <- unname(tools::md5sum(pkg))
stopifnot(chosen$download_url == sub("^https:", "", url), file.size(pkg) == chosen$size,
          md5 == chosen$md5, md5 == "9d5ff258d3df5c95bb3287905e5857c6")
package <- data.table(build, url, version = chosen$version, bytes = file.size(pkg), md5, sha256 = sha(pkg))
fwrite(package, file.path(out, "portable_package.tsv"), sep = "\t")

# 4. Stream bytes without installing the package or changing permissions.
# Compare the selected files with the exact programs used in 27b and 27c.
listed <- utils::untar(pkg, list = TRUE, tar = "tar")
members <- c(paste0("bin/", aligners), "info/index.json")
stopifnot(!anyDuplicated(listed), all(members %in% listed))
contents <- data.table(member = listed, selected = listed %in% members)
fwrite(contents, file.path(out, "portable_inventory.tsv"), sep = "\t")
read_member <- function(member) {
  command <- paste("tar -xOjf", shQuote(pkg), shQuote(member))
  handle <- pipe(command, "rb")
  on.exit(close(handle))
  # 8 MiB exceeds the size of each retained executable.
  bytes <- readBin(handle, what = "raw", n = 8L * 1024L * 1024L)
  if (length(readBin(handle, what = "raw", n = 1L))) stop("Member exceeds buffer ", member)
  data.table(member, name = basename(member), bytes = length(bytes),
             sha256 = digest::digest(bytes, algo = "sha256", serialize = FALSE))
}
extracted <- rbindlist(lapply(members, read_member))
paths <- file.path(tools_dir, extracted$name)
extracted[, same := file.size(paths) == bytes & vapply(paths, sha, "") == sha256]
if (!all(extracted$same)) {
  print(extracted[same == FALSE])
  stop("Package and local files differ")
}
prior <- fread(file.path(out, "mapper_files.tsv"))
stopifnot(all(extracted[name %in% aligners, sha256] == prior$sha256[match(aligners, basename(prior$program))]))
programs <- list()
for (name in aligners) {
  path <- file.path(tools_dir, name)
  version <- system2(path, "--version", stdout = TRUE, stderr = TRUE)
  libs <- system2("ldd", shQuote(path), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(version, "status")) || !is.null(attr(libs, "status")) || any(grepl("not found", libs)))
    stop("Inspect runtime libraries for ", name)
  cat(version[1], "\n")
  programs[[name]] <- data.table(program = name, version = sub("^.* version ", "", version[1]),
                                 dependency = sub(" *[(]0x.*", "", trimws(libs)))
}
dependencies <- rbindlist(programs)
stopifnot(all(dependencies$version == chosen$version))
fwrite(extracted, file.path(out, "portable_members.tsv"), sep = "\t")
fwrite(dependencies, file.path(out, "portable_runtime.tsv"), sep = "\t")
cat(sum(contents$selected), "of", nrow(contents), "members checked. Saved in", out, "\n")

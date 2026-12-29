# 94_claims/section_94q41_initial_track_probe.R
# Did the candidate signal files actually store a continuous 50 bp grid?
# Unit    One named BigWig file, with every stored interval on chromosome 19
# Inputs  First track index, IgG path list, 24s inventory and the original BigWigs
# Outputs 94_claims/tables/probe/ with all paths, probe outcomes, headers and interval summaries
# From research/R on EC2 run   Rscript 94_claims/section_94q41_initial_track_probe.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("shared/formats.R")
out <- "94_claims/tables/probe"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
files <- read.delim("94_claims/inputs/bw_index.tsv", header = FALSE,
  col.names = c("bytes","stamp","path"), colClasses = c("numeric","character","character"))
igg <- readLines("94_claims/inputs/igg_files.txt")
later <- read.delim("24_offsets/tables/bw_inventory.tsv")
chromosome <- "chr19"
step <- 50L
bw <- reticulate::import("pyBigWig", convert = FALSE)
np <- reticulate::import("numpy", convert = FALSE)
back <- reticulate::py_to_r

# 94q41.1  Distinguish two inventories from a sample list
# The early exploratory probe has no surviving argument list. Apply
# it to every retained nonempty laboratory or research track on that
# first list. Retain package fixtures and missing paths as exclusions.
stopifnot(!anyDuplicated(files$path), !anyDuplicated(later$path))
files$index <- seq_len(nrow(files))
files$study <- grepl("^/(data/rs_256|data2/rs_256|media/rs_256|data2/codex/repos)/", files$path)
# The current track inventory has moved the H2A.Z control copies
# into dev. Require an identical file name and size for that candidate.
# Only 12 of the 29 moved files have historical checksums in 24s.
files$original <- files$path
files$path <- sub("/milo/h2az_methylation_analyses/bigwigs/(sorted_H2AZ[^/]+[.]bw)$",
                  "/milo/h2az_methylation_analyses/bigwigs/dev/\\1", files$original)
files$moved <- files$original != files$path
stopifnot(!anyDuplicated(files$path))
files$current <- NA_real_
files$current[files$study] <- file.size(files$path[files$study])
inventory <- full_join(files, select(later,path,later_bytes = size), by = "path",
                        relationship = "one-to-one") %>%
  mutate(first = !is.na(index), subsequent = !is.na(later_bytes),
    outcome = case_when(!first ~ "later inventory only", !study ~ "software example",
                        is.na(current) ~ "missing", bytes != current ~ "size changed",
                        current == 0 ~ "empty", TRUE ~ "test"))
print(count(inventory, first, subsequent, moved, outcome))
write_precise(inventory, file.path(out, "inventory.tsv"))
candidates <- filter(inventory, outcome == "test")
igg_files <- data.frame(path = igg, bytes = file.size(igg), on_first_list = igg %in% files$path,
                        signal = grepl("[.]bw$", igg, ignore.case = TRUE))
print(filter(igg_files, signal))
write_precise(igg_files, file.path(out, "IgG_paths.tsv"))

# 94q41.2  Probe actual stored records rather than expanding the track
# Coordinates are zero-based and half-open. A bin ending exactly at
# the end of the chromosome qualifies even if the last bin is shorter.
# A gap counts a discontinuity between adjacent records. It is not a
# count of omitted bases. An explicit zero still contributes one record.
# The stored summary contains doubles, but the historical probe printed
# truncated integers. Some PC1 and insulation files report NaN summary
# statistics. Decode the summary bytes directly to preserve missingness
# before any integer conversion. All archived files use little-endian order.
unsigned <- function(con, bytes) {
  field <- readBin(con, "raw", bytes)
  stopifnot(length(field) == bytes)
  sum(as.numeric(field) * 256^(seq_len(bytes)-1L))
}
file_summary <- function(path) {
  con <- file(path, "rb")
  on.exit(close(con))
  magic <- unsigned(con,4L)
  if (magic != 2291137574) return(data.frame(outcome = "invalid signature"))
  version <- unsigned(con,2L)
  nLevels <- unsigned(con,2L)
  seek(con,44L,origin = "start")
  offset <- unsigned(con,8L)
  seek(con,offset,origin = "start")
  covered <- unsigned(con,8L)
  x <- readBin(con,"double",4L,endian = "little")
  stopifnot(length(x) == 4L)
  data.frame(version, nLevels, nBasesCovered = covered, finite_header = all(is.finite(x)),
             minVal = trunc(x[1]), maxVal = trunc(x[2]), sumData = trunc(x[3]), sumSquared = trunc(x[4]))
}
measure_track <- function(path) {
  header <- file_summary(path)
  if ("outcome" %in% names(header)) return(header)
  f <- bw$open(path)
  on.exit(f$close())
  size <- unlist(back(f$chroms()))
  first_three <- head(size, 3)
  first_three <- paste(names(first_three), first_three, sep = "=", collapse = ",")
  details <- data.frame(chromosomes = length(size), first_three, header)
  if (!chromosome %in% names(size)) return(data.frame(outcome = "no chr19", details))
  length_bp <- size[[chromosome]]
  # For large single-base files, retain each interval in the chunk
  # containing its start. Carry the preceding end across chunk boundaries.
  span <- if (file.size(path) > 1e9) 2000000L else length_bp
  observations <- list()
  previous <- NA_real_
  for (left in seq.int(0L, length_bp - 1L, by = span)) {
    right <- min(length_bp, left + span)
    raw <- f$intervals(chromosome, as.integer(left), as.integer(right))
    if (is.null(raw) || inherits(raw, "python.builtin.NoneType")) next
    x <- back(np$asarray(raw, dtype = "float64"))
    if (is.null(dim(x)) || length(dim(x)) != 2L || !nrow(x)) next
    keep <- x[,1] >= left & x[,1] < right
    if (!any(keep)) next
    start <- x[keep,1]
    end <- x[keep,2]
    value <- x[keep,3]
    positive <- value[!is.na(value) & value > 0]
    minimum <- if (length(positive)) min(positive) else NA_real_
    observations[[length(observations) + 1L]] <- data.frame(
      runs = length(start), aligned_start = sum(start %% step == 0),
      aligned_end = sum(end %% step == 0 | end == length_bp),
      gaps = sum(start != c(previous, head(end,-1L)), na.rm = TRUE),
      first = start[1], last = tail(end,1), min_positive = minimum,
      zeros = sum(value == 0, na.rm = TRUE), missing = sum(is.na(value)))
    previous <- tail(end,1)
  }
  if (!length(observations)) return(data.frame(outcome = "no intervals", details))
  intervals <- bind_rows(observations)
  summary <- intervals %>% summarise(
     aligned_start = sum(aligned_start)/sum(runs), aligned_end = sum(aligned_end)/sum(runs),
     gaps = sum(gaps), first = first(first), last = last(last), chr19_length = length_bp,
     min_positive = if (all(is.na(min_positive))) NA_real_ else min(min_positive, na.rm = TRUE),
     zeros = sum(zeros)/sum(runs), missing = sum(missing), intervals = sum(runs))
  status <- if (is.na(summary$min_positive)) "no positive values" else "measured"
  data.frame(outcome = status, details, summary)
}

# 94q41.3  Carry unreadable records through the reconciliation
# The first track illustrates the calculation. A missing chromosome,
# a malformed file and an existing all-zero track are separate cases.
example <- measure_track(candidates$path[1])
print(example)
one_track <- function(i) {
  record <- candidates[i, c("index","path")]
  result <- tryCatch(measure_track(record$path), error = function(e) {
    cat("Failed track", record$path, conditionMessage(e), "\n")
    data.frame(outcome = "decoder error", message = conditionMessage(e))
  })
  if (i %% 25L == 0L) cat(format(Sys.time(),"%H:%M:%S UTC",tz = "UTC"), i, "of", nrow(candidates), "\n")
  data.frame(record, result)
}
all_tracks <- bind_rows(lapply(seq_len(nrow(candidates)), one_track))
print(count(all_tracks, outcome))
print(filter(all_tracks, outcome != "measured") %>% select(path,outcome) %>% head())
write_precise(all_tracks, file.path(out, "chr19.tsv"))
field <- filter(all_tracks, outcome == "measured") %>%
   mutate(aligned = aligned_start == 1 & aligned_end == 1, continuous = gaps == 0) %>%
   count(aligned, continuous)
print(field)
write_precise(field, file.path(out, "grids.tsv"))
cat("Saved chromosome 19 measurements in", out, "\n")

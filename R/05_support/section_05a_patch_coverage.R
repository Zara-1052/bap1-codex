# 05_support/section_05a_patch_coverage.R
# Do unmeasured regions coincide with alternative copies of the reference?
# Unit: an autosomal CpG, then an overlapping patch, gap, gene or full peak.
# Inputs: UCSC mm10 placements and duplications, assembly gaps, 01b/c/e
# cytosines and genomic features from 03a.
# Outputs: 05_support/tables/ placements, coverage by feature, library and chromosome.
# Working directory: research/R
# Rscript 05_support/section_05a_patch_coverage.R

suppressPackageStartupMessages(library(dplyr))
source("shared/measurements.R")
data.table::setDTthreads(1L)
ucsc <- Sys.getenv("BAP1_UCSC", "/data2/codex/work/downloads/evoc_support")
root_url <- "https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/"
gap_file <- file.path(Sys.getenv("LAB_2", "/data2/rs_256"), "workdir/Func_annotation_v2/mm10_gaps.bed")
tables <- "05_support/tables"
dir.create(tables, showWarnings = FALSE, recursive = TRUE)
chroms <- paste0("chr", 1:19)
sizes <- GenomeInfoDb::seqlengths(BSgenome.Mmusculus.UCSC.mm10::Mmusculus)[chroms]
workers <- as.integer(Sys.getenv("BAP1_WORKERS", "2"))
names_ucsc <- c(fix = "fixSeqLiftOverPsl", alternate = "altSeqLiftOverPsl",
                strain = "altSeqLiftOverPslStrains1", duplication = "genomicSuperDups")
files <- paste0(rep(names_ucsc, each = 2), c(".sql", ".txt.gz"))
paths <- file.path(ucsc, files)
source_files <- data.frame(url = paste0(root_url, files), name = files, bytes = file.size(paths),
  sha256 = vapply(paths, digest::digest, "", file = TRUE, algo = "sha256"))
data.table::fwrite(source_files, file.path(tables, "source_files.tsv"), sep = "\t")

# 1. A FIX sequence is an alternative assembly sequence. Use the target
# (primary chromosome) coordinates. Validate the sizes of all aligned blocks
# before distinguishing a whole placement from an ungapped segment.
read_placement <- function(category) {
  prefix <- file.path(ucsc, names_ucsc[[category]])
  sql <- readLines(paste0(prefix, ".sql"))
  tick <- intToUtf8(96L)
  columns <- vapply(strsplit(sql[startsWith(sql, paste0("  ", tick))], tick), "[", "", 2)
  x <- data.table::fread(paste0(prefix, ".txt.gz"), header = FALSE, col.names = columns,
                         sep = "\t", data.table = FALSE)
  x <- filter(x, tName %in% chroms)
  stopifnot(!any(x$qName %in% chroms), all(x$tSize == sizes[x$tName]))
  blocks <- lapply(seq_len(nrow(x)), function(i) {
    begin <- as.integer(strsplit(x$tStarts[i], ",", fixed = TRUE)[[1]])
    width <- as.integer(strsplit(x$blockSizes[i], ",", fixed = TRUE)[[1]])
    aligned <- x$matches[i] + x$repMatches[i] + x$misMatches[i] + x$nCount[i]
    stopifnot(length(begin) == x$blockCount[i], length(width) == length(begin),
              sum(width) == aligned, min(width) > 0,
              min(begin) == x$tStart[i], max(begin + width) == x$tEnd[i])
    data.frame(chrom = x$tName[i], start = begin, end = begin + width, alt = x$qName[i])
  })
  cat(category, nrow(x), "placements of", n_distinct(x$qName), "sequences\n")
  list(spans = data.frame(chrom = x$tName, start = x$tStart, end = x$tEnd, alt = x$qName, category,
      matched = x$matches + x$repMatches, mismatch = x$misMatches, blocks = x$blockCount),
    blocks = bind_rows(blocks))
}
fix <- read_placement("fix")
print(head(fix$spans))
print(head(fix$blocks))
alternate <- read_placement("alternate")
strain <- read_placement("strain")
placements <- bind_rows(fix$spans, alternate$spans, strain$spans)
duplications <- data.table::fread(file.path(ucsc, "genomicSuperDups.txt.gz"), header = FALSE,
    select = 2:4, col.names = c("chrom", "start", "end"), data.table = FALSE) %>%
    filter(chrom %in% chroms)
sets <- list(fix = fix$spans, alternate = alternate$spans, strain = strain$spans,
             duplication = duplications, fix_block = fix$blocks,
             long_fix_block = filter(fix$blocks, end - start >= 10000))
data.table::fwrite(placements, file.path(tables, "patch_placements.tsv"), sep = "\t")
data.table::fwrite(fix$blocks, file.path(tables, "fix_blocks.tsv.gz"), sep = "\t")
gaps <- data.table::fread(gap_file, header = FALSE, select = 1:3, data.table = FALSE,
                          col.names = c("chrom", "start", "end"))
read_feature <- function(name) data.table::fread(
  file.path("03_regions/tables", paste0(name, ".tsv.gz")), data.table = FALSE, na.strings = "NA")
genes <- read_feature("genes") %>% select(chrom, start, end, name, ensembl, clean, in_evoC) %>%
  mutate(section = "gene")
features <- bind_rows(genes, bind_rows(lapply(c("ub", "ac", "atac", "ring", "me3"), function(mark) {
  read_feature(mark) %>% select(chrom, start, end, direction, center, clean, source_row) %>% mutate(section = mark)
})))

# 2. Define a gap independently of the alignments. Keep runs of at least
# 100 consecutive reference dyads spanning at least 20 kb in which no
# library has three calls at a single position. The last G is included.
missing_stretches <- function(chr, pos, seen3) {
  boundaries <- c(0L, which(seen3), length(pos) + 1L)
  run <- which(diff(boundaries) >= 101)
  first <- boundaries[run] + 1L
  last <- boundaries[run + 1L] - 1L
  x <- data.frame(chrom = rep(chr, length(run)), start = pos[first],
                  end = pos[last] + 2L, n = last - first + 1L) %>% filter(end - start >= 20000L)
  x$overlap_gap <- overlaps_bed(x, gaps)
  mutate(x, section = "missing")
}

# 3. Count each CpG once within a category even when two placements overlap.
# findInterval counts starts or ends at or before the cytosine, so an end
# exactly at the query position contributes no overlap.
audit_chromosome <- function(chr) {
  site <- read_sites(chr)
  pos <- site$pos
  early <- read_counts("P12", chr)
  adult <- read_counts("adult", chr)
  depth <- cbind(early[, , "num_modC"] + early[, , "num_C"],
                 adult[, , "num_modC"] + adult[, , "num_C"])
  all_reads <- rowSums(early[, , "num_total"]) + rowSums(adult[, , "num_total"])
  pilot <- readRDS(file.path("01_measurements/wgbs", paste0(chr, ".rds")))
  wg <- pilot$counts[, , "m"] + pilot$counts[, , "u"]
  stopifnot(identical(pilot$pos, pos), identical(colnames(depth), dimnames(site$milli)[[2]]),
            all(all_reads >= rowSums(depth)), identical(colnames(wg), c("ctrl_3139", "ctrl_3200", "mut_3201", "mut_3391")))
  young <- rowSums(depth[, 1:8])
  mature <- rowSums(depth[, 9:16])
  # The all-pool flag uses integer exports alone. Requiring coverage on
  # the older fraction tracks as well would change the denominator.
  metrics <- data.frame(P12_calls = young, adult_calls = mature,
      P12_ten = young >= 80, adult_ten = mature >= 80, all_pools = matrixStats::rowMins(depth) > 0,
      seen_one = matrixStats::rowMaxs(depth) > 0, seen3 = matrixStats::rowMaxs(depth) >= 3,
      strong = matrixStats::rowMins(depth) >= 5, quant_total = all_reads,
      pilot_measured = rowSums(wg) > 0, pilot_all = matrixStats::rowMins(wg) > 0,
      pilot_calls = rowSums(wg), pilot_ctrl = rowSums(wg[, 1:2]), pilot_mut = rowSums(wg[, 3:4]))
  missing <- missing_stretches(chr, pos, metrics$seen3)
  flags <- lapply(sets, function(s) {
    r <- s[s$chrom == chr, ]
    findInterval(pos, sort(r$start)) > findInterval(pos, sort(r$end))
  })
  regions <- placements %>% filter(chrom == chr, category %in% c("fix", "alternate")) %>%
    mutate(section = category)
  flanks <- list()
  for (bp in c(10000L, 50000L)) {
    flanks[[paste0("left", bp)]] <- regions %>% mutate(end = start, start = pmax(0L, start - bp),
                                                       section = paste0("left", bp))
    flanks[[paste0("right", bp)]] <- regions %>% mutate(start = end, end = pmin(end + bp, sizes[chr]),
                                                        section = paste0("right", bp))
  }
  records <- bind_rows(regions, bind_rows(flanks), missing, filter(features, chrom == chr))
  bounds <- site_bounds(pos, records$start, records$end)
  records$nref <- bounds$n
  for (field in names(metrics)) records[[field]] <- site_sum(metrics[[field]], bounds)
  for (kind in names(flags)) records[[paste0(kind, "_n")]] <- site_sum(flags[[kind]], bounds)
  check <- filter(records, section == "missing")
  stopifnot(all(check$nref == check$n), all(check$seen3 == 0))
  selected <- filter(records, section %in% c("fix","alternate","missing","left10000","right10000",
                                             "left50000","right50000") | (section == "gene" & fix_n > 0))
  detail <- select(selected, section, chrom, start, end, name, alt, nref)
  per_library <- cbind(depth, wg)
  b <- site_bounds(pos, detail$start, detail$end)
  for (id in colnames(per_library)) detail[[id]] <- site_sum(per_library[, id], b)
  stopifnot(all(rowSums(detail[colnames(depth)]) == selected$P12_calls + selected$adult_calls),
            all(rowSums(detail[colnames(wg)]) == selected$pilot_calls))
  flags$no_patch <- !(flags$fix | flags$alternate | flags$strain)
  flags$neither <- flags$no_patch & !flags$duplication
  flags$unplaced_or_alt <- flags$alternate | flags$strain
  flags$other <- !flags$fix
  flags$all <- rep(TRUE, length(pos))
  totals <- lapply(names(flags), function(name) {
    take <- flags[[name]]
    data.frame(chrom = chr, category = name, nref = sum(take),
               as.list(vapply(metrics, function(x) sum(x[take]), 0)))
  })
  cat(chr, nrow(missing), "stretches without depth 3\n")
  list(records = records, per_library = detail, totals = bind_rows(totals))
}
ledger <- parallel::mclapply(chroms, audit_chromosome, mc.cores = workers, mc.preschedule = FALSE)
bad <- which(!vapply(ledger, is.list, TRUE))
if (length(bad)) stop(chroms[bad[1]], " ", ledger[[bad[1]]])

# 4. Separate overlap at the same cytosine from overlap anywhere in a
# gene. Only the former contributes to fix_n. Totals are not additive
# across categories because the sets can intersect.
by_chr <- bind_rows(lapply(ledger, "[[", "totals"))
overview <- by_chr %>% group_by(category) %>% summarise(across(where(is.numeric), sum), .groups = "drop")
print(select(overview, category, nref, all_pools, seen3, pilot_measured))
all_records <- bind_rows(lapply(ledger, "[[", "records"))
by_library <- bind_rows(lapply(ledger, "[[", "per_library"))
patches <- filter(all_records, section %in% c("fix", "alternate", "left10000", "right10000",
                                               "left50000", "right50000"))
long_gaps <- filter(all_records, section == "missing")
intervals <- filter(all_records, section %in% c("gene", "ub", "ac", "atac", "ring", "me3"))
consequences <- long_gaps %>% group_by(overlap_gap, touch_fix = fix_n > 0) %>%
  summarise(n = n(), dyads = sum(nref), fix = sum(fix_n), dups = sum(duplication_n),
            w_pilot = sum(pilot_measured), .groups = "drop")
print(consequences)
save_table <- function(x, name) data.table::fwrite(x, file.path(tables, name), sep = "\t", na = "NA")
save_table(by_chr, "by_chrom.tsv")
save_table(overview, "overview.tsv")
save_table(patches, "patches.tsv.gz")
save_table(long_gaps, "long_gaps.tsv")
save_table(consequences, "gaps.tsv")
save_table(by_library, "per_library.tsv.gz")
save_table(filter(intervals, fix_n > 0 | alternate_n > 0), "patch_features.tsv.gz")
saveRDS(intervals, file.path(tables, "intervals.rds"))
cat("Saved", nrow(intervals), "feature intervals and", nrow(by_library), "library-level rows in", tables, "\n")

# 05_support/section_05b_missing_genes.R
# Is the lack of an evoC result at Rims1 or Auts2 evidence of little change?
# Unit: one library in a gene body, aligned FIX span, flank or nominated peak.
# Inputs: 01c exports, 01e pilots, 03a coding spans, 05a placements,
# 06a historical gene tables and the manuscript's nominated Rims1 sites.
# Outputs: 05_support/tables/{focus,pilot,tabix,reference_evidence}.tsv
# Working directory: research/R
# Rscript 05_support/section_05b_missing_genes.R

suppressPackageStartupMessages(library(dplyr))
source("shared/intervals.R")
tables <- "05_support/tables"
repos <- Sys.getenv("BAP1_REPOS", "/data2/codex/repos")
upstream <- file.path(repos, "mariner_hi-c/biomodal/upstream")
candidates <- "../investigations/polycomb/results/paper_site_candidates.tsv"
focus_genes <- c("Auts2", "Rims1", "Nrxn2", "Fhad1", "Kazn", "Pum1", "Slc13a1",
                 "Eomes", "Mctp1", "Lsamp", "Zbtb20", "Syt1")
libraries <- readRDS("01_measurements/tables/library_qc.rds")
files <- read.delim("01_measurements/tables/count_sources.tsv")

# 1. Confirm the assembly recorded in the extraction command and the
# pipeline parameters. These commands are provenance, not run instructions.
metadata <- c(P12 = Sys.glob(file.path(repos, "bigwig/quant_CG/*.json")),
              adult = normalizePath("../manifests/adult_quant_command.json"))
stopifnot(length(metadata) == 2)
commands <- lapply(names(metadata), function(stage) {
  path <- metadata[[stage]]
  cmd <- jsonlite::read_json(path)$command
  terms <- c("evoC_Bap1_run.genome.GRCm38_primary_assembly.dedup.CG.zarrz", "--tabix",
             "--skip-rows-zero-counts", "export quant")
  stopifnot(all(vapply(terms, grepl, TRUE, x = cmd, fixed = TRUE)))
  data.frame(source = stage, field = "command", value = cmd, file = path)
})
params <- file.path(upstream, "duet-1.5.0_evoC_Bap1_run_6bp/diagnostics/params.json")
parameters <- jsonlite::read_json(params)
fields <- c("ref_genome", "bwa_mem2_ref", "genome_fasta", "reference_path", "blacklist")
versions <- data.frame(source = "adult_1.5", field = fields,
  value = vapply(parameters[fields], function(v) if (identical(v, FALSE)) "False" else as.character(v), ""),
  file = params)
stopifnot(parameters$ref_genome == "GRCm38")
archives <- data.frame(source = "archive", field = "contents", value = "See upstream source",
                       file = file.path(upstream, c("evoc_run.sb", "biomodal_docs.md")))
inputs <- bind_rows(commands, versions, archives)
inputs$sha256 <- vapply(inputs$file, digest::digest, "", algo = "sha256", file = TRUE)
data.table::fwrite(inputs, file.path(tables, "reference_evidence.tsv"), sep = "\t")

# 2. Keep all requested genes. Some genes have no patch, others share
# one. The gene key is still needed when inspecting the same placement twice.
genes <- data.table::fread("03_regions/tables/genes.tsv.gz", data.table = FALSE) %>%
  filter(name %in% focus_genes) %>% select(chrom, start, end, name, ensembl) %>%
  mutate(section = "gene", source = "GENCODE")
stopifnot(setequal(genes$name, focus_genes), !anyDuplicated(genes$name))
fix <- read.delim(file.path(tables, "patch_placements.tsv")) %>% filter(category == "fix")
hits <- GenomicRanges::findOverlaps(as_bed_ranges(genes), as_bed_ranges(fix))
related <- lapply(seq_along(hits), function(i) {
  g <- genes[S4Vectors::queryHits(hits)[i], ]
  f <- fix[S4Vectors::subjectHits(hits)[i], ]
  data.frame(chrom = g$chrom, start = c(f$start, f$start - 50000L, f$end),
    end = c(f$end, f$start, f$end + 50000L), name = g$name, ensembl = g$ensembl,
    section = c("patch", "left", "right"), source = f$alt)
})
rims1 <- data.table::fread(candidates, data.table = FALSE) %>%
  filter(locus == "Rims1", candidate) %>% select(chrom, start, end, source = landmark) %>%
  mutate(name = "Rims1", ensembl = genes$ensembl[genes$name == "Rims1"], section = "upstream_peak")
targets <- bind_rows(genes, bind_rows(related), rims1) %>% mutate(key = row_number() - 1L)
stopifnot(all(targets$start >= 0 & targets$end > targets$start))
print(filter(targets, name == "Rims1"))

# 3. Query each library directly. Absence of a row, presence of a row
# without usable calls and coverage above the depth cutoff are distinct.
ranges <- GenomicRanges::GRanges(sub("^chr", "", targets$chrom),
                                IRanges::IRanges(targets$start + 1L, targets$end))
extract_coverage <- function(id) {
  path <- files$path[match(id, files$sample_id)]
  info <- libraries[libraries$sample_id == id, ]
  lines <- Rsamtools::scanTabix(path, param = ranges)
  by_locus <- lapply(seq_along(lines), function(i) {
    r <- targets[i, ]
    a <- matrix(integer(), 0, 6)
    if (length(lines[[i]])) {
      v <- do.call(rbind, strsplit(lines[[i]], "\t", fixed = TRUE))
      stopifnot(all(paste0("chr", v[, 1]) == r$chrom), all(v[, 8] == "."))
      a <- matrix(as.integer(v[, 2:7, drop = FALSE]), ncol = 6)
    }
    pos <- a[, 1] - 1L
    depth <- a[, 2] + a[, 5]
    stopifnot(all(pos >= r$start & pos < r$end), all(depth <= a[, 6]), all(diff(pos) > 0))
    data.frame(key = r$key, stage = info$stage, sample_id = id, genotype = info$condition,
      sex = info$sex, rows = nrow(a), callable = sum(depth > 0), calls = sum(depth),
      mod = sum(a[, 2]), mc = sum(a[, 3]), hmc = sum(a[, 4]), num_total = sum(a[, 6]),
      depth3 = sum(depth >= 3), max_depth = max(c(0L, depth)))
  })
  bind_rows(by_locus)
}
first <- extract_coverage(libraries$sample_id[1])
print(inner_join(genes, targets, by = names(genes)) %>% left_join(first, by = "key") %>%
        select(name, sample_id, rows, calls, max_depth))
coverage <- bind_rows(first, bind_rows(lapply(libraries$sample_id[-1], extract_coverage)))
stopifnot(all(table(coverage$key) == 16L))

# 4. For WGBS distinguish each pilot's own CpG set from the intersection
# across four animals. Both estimates are equal-site percentages.
pilot_total <- pilot_values <- list()
for (chr in unique(targets$chrom)) {
  w <- readRDS(file.path("01_measurements/wgbs", paste0(chr, ".rds")))
  for (i in which(targets$chrom == chr)) {
    r <- targets[i, ]
    keep <- w$pos >= r$start & w$pos < r$end
    m <- matrix(w$counts[keep, , "m"], ncol = 4L)
    d <- m + matrix(w$counts[keep, , "u"], ncol = 4L)
    common <- rowSums(d > 0) == 4L
    pct <- function(mask, j) if (any(mask)) 100 * mean(m[mask, j] / d[mask, j]) else NA_real_
    pilot_total[[i]] <- data.frame(key = r$key, nref = sum(keep), ever_WGBS = sum(rowSums(d) > 0),
                                   all_WGBS = sum(common), pilot_total = sum(d))
    pilot_values[[i]] <- data.frame(key = r$key, sample = dimnames(w$counts)[[2]], n = colSums(d > 0),
      calls = colSums(d), m = colSums(m), own = vapply(1:4, function(j) pct(d[, j] > 0, j), 0),
      shared_n = sum(common), shared = vapply(1:4, function(j) pct(common, j), 0))
  }
}

# 5. Test presence in each historical gene release with its original
# end-minus-one convention. Never turn an absent effect into zero.
focus <- left_join(targets, bind_rows(pilot_total), by = "key", relationship = "one-to-one")
for (age in c("P12", "adult")) {
  summary <- coverage %>% filter(stage == age) %>% group_by(key) %>%
    summarise(calls = sum(calls), max_depth = max(max_depth), max_rows = max(rows),
              num_total = sum(num_total), depth3 = sum(depth3), .groups = "drop") %>%
    rename_with(function(s) paste0(age, "_", s), -key)
  past <- readRDS(file.path("06_reported_regions/tables", paste0(age, "_genes.rds")))
  same <- paste(focus$chrom, focus$start, focus$end - 1L, focus$name) %in%
          paste(past$chrom, past$start, past$end, past$name)
  focus <- left_join(focus, summary, by = "key", relationship = "one-to-one")
  focus[[paste0(age, "_in_table")]] <- ifelse(focus$section == "gene", same, NA)
}
print(focus %>% filter(section %in% c("gene", "upstream_peak")) %>%
        select(name, source, nref, P12_calls, adult_calls, adult_max_depth, ever_WGBS, adult_in_table))
data.table::fwrite(coverage, file.path(tables, "tabix.tsv"), sep = "\t")
data.table::fwrite(bind_rows(pilot_values), file.path(tables, "pilot.tsv"), sep = "\t", na = "NA")
data.table::fwrite(focus, file.path(tables, "focus.tsv"), sep = "\t", na = "NA")
cat("Saved independent coverage queries and pilot totals in", tables, "\n")

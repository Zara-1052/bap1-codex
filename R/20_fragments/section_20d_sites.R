# 20_fragments/section_20d_sites.R
# Does the choice of regulatory panel or fragment definition change the counts?
# Unit: a library at one reference center and one window size on mm10.
# Inputs: 20a library IDs, paired fragments (20b or retained), adult public
# fragments (20c), the Frank and lineage anchor tables and the adult ATAC panel.
# Outputs: tables/site_counts with window counts, support and direct test positions.
# Working directory: research/R
# Rscript 20_fragments/section_20d_sites.R

library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("20_fragments/fragment_windows.R")
source("20_fragments/site_inputs.R")
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")
retained <- file.path(work, "retained")
pair_dir <- Sys.getenv("BAP1_PAIR_DIR", file.path(retained, "fragments/original"))
out <- "20_fragments/tables"
count_dir <- Sys.getenv("BAP1_SITE_DIRECTORY",file.path(out, "site_counts"))
dir.create(count_dir, recursive = TRUE, showWarnings = FALSE)
half_width <- c(200L, 500L, 2000L)
methods <- c("proper","q30","unique","short","nucleosomal","long")
autosomes <- paste0("chr", 1:19)

# 20d.1  Keep the coordinate and source row for each request ----
# Sections 40a, 41 and 42 supply original-order site tables. Set
# BAP1_ANCHOR_SOURCE=retained to repeat the isolated supplied-input test.
# The Frank developmental peaks and lineage-specific atlas peaks are external.
# Lab ATAC directions use the genotypes under study, so their interpretation
# differs. The same coordinate may contribute to more than one panel.
frank <- anchor_table("frank",
                      c("chrom","center","clean","distal","ac_class","dhs_class"))
lineage <- anchor_table("lineage",
                        c("chrom","center","primary","ref_type","separate_frank","no_frank_peak"))
atac <- anchor_table("atac",
                     c("chrom","center","selected","direction"))
anchor_rows <- function(table, source) {
  data.table(chrom = as.character(table$chrom), center = as.integer(table$center),
             source = source, i = seq_len(nrow(table)) - 1L)
}
sites <- rbind(anchor_rows(frank, "frank"), anchor_rows(lineage, "lineage"), anchor_rows(atac, "atac"))
mm10 <- fread(file.path(work, "reference_data/mm10.fa.fai"), header = FALSE)
stopifnot(all(sites$chrom %in% autosomes), all(sites$center >= max(half_width)),
          all(sites$center + max(half_width) + 1 <= mm10$V2[match(sites$chrom, mm10$V1)]))
print(sites[, .(queries = .N, distinct = uniqueN(paste(chrom, center))), by = source])
saveRDS(list(frank = frank, lineage = lineage, atac = atac, sites = sites), file.path(count_dir, "panels.rds"))

# 20d.2  Preserve a biological library as the replicate ----
# The public late H3K27ac files were realigned to the lab reference. For
# P12 H3K27ac and adult ATAC, choose either the freshly reconstructed BAM
# fragments in BAP1_PAIR_DIR or the supplied original-pair directory.
runs <- fread(file.path(out, "public_metadata.tsv"))
libraries <- runs[grepl("^(H3K27ac_|ATAC_)", xml_title),
                  .(sample = public_name, run = run_accession, age, collection = collection_date,
                    sex, xml_title, gt = ifelse(endsWith(xml_title, "control"), "ctrl", "mut"),
                    assay = fcase(startsWith(xml_title,"ATAC_"), "ATAC",
                                  startsWith(xml_title,"H3K27ac_early"), "H3K27acEarly",
                                  default = "H3K27acLate"),
                    stage = ifelse(grepl("_early_",xml_title), "P12","adult"))]
libraries[, file := ifelse(assay == "H3K27acLate", file.path(retained,"fragments",paste0(run, ".parquet")),
                           file.path(pair_dir, paste0(sample, ".parquet")))]
setorder(libraries, assay, sample)
stopifnot(!anyDuplicated(libraries$sample), all(libraries[, .(n = sum(gt == "mut") - sum(gt == "ctrl")),
                                                       by = .(assay, collection)]$n == 0L))
print(libraries[, .N, by = .(assay, gt, collection)])
fwrite(libraries[, !"file"], file.path(count_dir, "libraries.tsv"), sep = "\t")

# 20d.3  Count a fragment at the left central base when its length is even ----
# Within a chromosome the count is the number at or before center + width,
# minus the number before center - width. The 500 bp radius includes 1,001
# bases. A repeated endpoint can represent a biological collision or a PCR
# duplicate, so keep the counts before and after collapsing.
count_library <- function(row) {
  cat(format(Sys.time()), "Counting", row$sample, "\n")
  pairs <- as.data.table(read_parquet(row$file, c("ch","left","span","mapq")))
  chr_blocks <- split(seq_len(nrow(pairs)), pairs$ch)
  counts <- vector("list", length(autosomes))
  totals <- numeric(length(methods))
  probes <- list()
  for (i_chr in seq_along(autosomes)) {
    idx <- which(sites$chrom == autosomes[i_chr])
    f <- pairs[chr_blocks[[as.character(i_chr)]]]
    measured <- count_chromosome(f, sites$center[idx], half_width, i_chr)
    counts[[i_chr]] <- cbind(data.table(row = idx), measured$counts)
    totals <- totals + measured$totals
    probes[[i_chr]] <- measured$probes
  }
  observed <- rbindlist(counts)
  setorder(observed, row)
  stopifnot(identical(observed$row, seq_len(nrow(sites))), totals["proper"] == nrow(pairs))
  observed[, row := NULL]
  for (w in half_width) {
    length_bins <- paste0(c("short","nucleosomal","long"), "_", w)
    stopifnot(all(observed[[paste0("unique_", w)]] == rowSums(observed[, ..length_bins])))
  }
  cat(row$sample, "first reference counts\n")
  print(cbind(head(sites, 2), head(observed[, .(proper_500, q30_500, unique_500)], 2)))
  saveRDS(as.matrix(observed), file.path(count_dir, paste0(row$sample, ".rds")), compress = "gzip")
  summary <- cbind(data.table(sample = row$sample, checks = length(methods) * length(half_width) * 19L),
                   as.data.table(as.list(totals)))
  fwrite(summary, file.path(count_dir, paste0(row$sample, ".tsv")), sep = "\t")
  rbindlist(probes)
}

# Set this only to repeat an individual assay, e.g. H3K27acEarly.
assay_name <- Sys.getenv("BAP1_COUNT_ASSAY")
if (nzchar(assay_name)) libraries <- libraries[assay == assay_name]
chosen_samples <- Sys.getenv("BAP1_COUNT_SAMPLES")
if (nzchar(chosen_samples)) libraries <- libraries[sample %in% strsplit(chosen_samples, ",", fixed = TRUE)[[1L]]]
stopifnot(nrow(libraries) > 0L)
direct_checks <- lapply(seq_len(nrow(libraries)), function(i) count_library(libraries[i]))
stopifnot(all(vapply(direct_checks, identical, logical(1), direct_checks[[1L]])))
fwrite(direct_checks[[1L]], file.path(count_dir, "direct_checks.tsv"), sep = "\t")
cat("Saved window counts for", nrow(libraries), "libraries in", count_dir, "\n")

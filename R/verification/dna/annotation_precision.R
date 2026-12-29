# Rscript verification/dna/annotation_precision.R
# Keep the initial relative test unchanged. Diagnose decimal scaling on
# exactly those archived tail values where the two readers disagree.
source("verification/core/compare.R")
source("shared/precision.R")
repo <- file.path(Sys.getenv("BAP1_REPOS", "/data2/codex/repos"), "mariner_hi-c/biomodal/downstream")
tables <- "06_reported_regions/historical/annotations"
rows <- readRDS(file.path(tables, "gene_calls.rds"))
old <- file.path(repo,"plots/visualizations/tables")
coordinated <- read_tsv(file.path(tables, "adult_coordinated.tsv"))
archive <- read_tsv(file.path(old, "coordinated_changes.tsv"))
annotation <- readRDS(file.path(tables,"adult_mc_original.rds"))
reference <- read_tsv(file.path(old,"dmr_chromatin_state_annotation.tsv"))
# In scientific notation the same number can be formed by scaling its
# integer digits by a very small power of ten. In binary64 that multiplier
# can be subnormal. This tests a mechanism, not the provenance of a machine.
scale_digits <- function(number) {
  parts <- strsplit(number, "[eE]")[[1]]
  digits <- gsub(".", "", parts[1], fixed = TRUE)
  exponent <- as.integer(parts[2]) - (nchar(digits) - 1L)
  c(exponent = exponent, value = as.numeric(digits) * (10 ^ exponent))
}
cases <- list()
for (mark in c("mc", "hmc")) {
  p <- Sys.glob(file.path(repo, "modality/outputs/run-5/outputs_CG/Results",
    "gencode.vM25.mouse.genes.annotation/DMR_*", paste0("DMR_", mark,"_control__mutant*.bed")))
  raw <- read.delim(p, colClasses = "character")
  d <- rows[[paste0("adult_",mark)]]
  j <- match(paste(d$gene, d$chr, d$start, d$end),
             paste(raw$Name, paste0("chr",raw$Chromosome), raw$Start, raw$End))
  stopifnot(!anyNA(j))
  for (field in c("dmr_pvalue","dmr_qvalue")) {
    # The main branch must preserve the actual numeric strings.
    current <- as.numeric(raw[[field]][j])
    stopifnot(all(current == d[[field]]))
    for (location in c("joint","class")) {
      if ((location == "class" && mark == "hmc") || (location == "joint" && field == "dmr_pvalue")) next
      z <- if (location == "joint") archive else reference
      q <- if (location == "joint") z[[paste0(mark,"_q")]] else z[[field]]
      ix <- match(z$gene, d$gene)
      stopifnot(!anyNA(ix))
      difference <- abs(q - current[ix]) > 1e-12 * abs(q)
      if (!any(difference)) next
      input <- raw[[field]][j[ix[difference]]]
      alternate <- t(vapply(input, scale_digits, numeric(2)))
      cases[[paste(location,mark,field)]] <- data.frame(location, mark, field,
        gene = z$gene[difference], raw_text = input, archived = q[difference],
        current = current[ix[difference]], scale = alternate[,1], replay = alternate[,2])
    }
  }
}
differences <- do.call(rbind, cases)
differences$decision_changed <- with(differences, (archived < .05) != (current < .05))
differences$relative <- with(differences, abs(replay - archived) / archived)
print(differences)
write_precise(differences, "verification/dna/annotation_tails.tsv")
stopifnot(all(differences$relative <= 1e-12), !any(differences$decision_changed))

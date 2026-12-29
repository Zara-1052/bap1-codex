# Rscript verification/dna/original_102.R
# Isolated replay of the archived R calculation for plot data and
# statistics without standalone exports. Checksums restrict this to the
# two inspected source versions. All writes are confined to tempdir().
suppressPackageStartupMessages({
  library(GenomicRanges)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(scales)
})
source("verification/core/compare.R")
origin <- "../investigations/spatial/earlier"
chapter <- "06_reported_regions/historical/section102"
config <- file.path(origin,"early_config.R")
code <- file.path(origin,"section_102_k119ub_peak_methylation.R")
stopifnot(digest::digest(config, file=TRUE,algo="sha256") ==
            "73e09e7f568aaa0c658af20c7e53f679aaa83da54d0989ae9f65b382cbc4745e",
          digest::digest(code, file=TRUE,algo="sha256") ==
            "434558da557658ed26569eb826aba569589e96d6689ff662a1fa4fc84e43d976")
replay <- new.env(parent = globalenv())
replay$OUTPUT_DIR <- replay$TABLES_DIR <- tempfile("original102_")
dir.create(replay$OUTPUT_DIR)
replay$BASE_DIR <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"), "early-modality")
replay$REPO_ROOT <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"), "mariner_hi-c")
replay$Q_THRESHOLD <- .05
replay$COLORS <- list(direction = c("blue","orange"), condition = c("blue","orange"))
replay$save_multiformat_ggplot <- function(...) invisible(NULL)
replay$theme_biomodal <- function(base_size=12) ggplot2::theme_classic(base_size = base_size)
# Evaluate the loader alone, without paths, installs or namespace patches.
definition <- readLines(config)[335:381]
stopifnot(grepl("^load_dmr_bed", definition[1]))
eval(parse(text = definition), envir = replay)
program <- readLines(code)
stopifnot(identical(program[14], 'source("viz_sections/_shared_config.R")'))
program[14] <- ""
eval(parse(text=program), envir = replay)
# Compare both the contemporaneous table and freshly replayed source
# whenever a standalone archival output exists.
checks <- list()
for (prefix in c("", "genebody_", "outside_genebody_")) for (suffix in c("quadrant_analysis","enrichment_fisher")) {
  file <- paste0(prefix, suffix, ".tsv")
  archival <- paste0("102_k119ub_", file)
  keys <- if (suffix == "quadrant_analysis") "k119ub_category" else c("modification","direction","target_category")
  decimals <- if (suffix == "quadrant_analysis") character() else c("OR","ci_lo","ci_hi","pvalue","padj")
  for (branch in c("archive","replay")) {
    path <- if (branch == "replay") replay$TABLES_DIR else file.path(replay$BASE_DIR,"plots/visualizations/tables")
    # R versions differ in exact Fisher root stopping. The recorded
    # counts, q decisions and directions are exact. Use 1e-8 on ratios
    # and their intervals and 1e-10 relative on the p and adjusted tails.
    a <- read_tsv(file.path(chapter,file))
    b <- read_tsv(file.path(path,archival))
    if (length(decimals)) {
      stopifnot(identical(a$padj < .05,b$padj < .05))
      checks[[paste(file,branch,"p")]] <- compare_tables(a[c(keys,"pvalue","padj")],b[c(keys,"pvalue","padj")],
        paste(file,branch,"tails"),keys,c("pvalue","padj"),0,1e-10)
    }
    checks[[paste(file,branch)]] <- compare_tables(a,b,paste(file,branch),keys,decimals,1e-8,1e-10)
  }
}
for (name in c("peak_dmr_summary","annotation_overlap")) {
  file <- paste0(name, ".tsv")
  keys <- c("k119ub_category", if (name == "peak_dmr_summary") "modification" else "annotation")
  checks[[name]] <- compare_tables(file.path(chapter,file),
    file.path(replay$BASE_DIR,"plots/visualizations/tables", paste0("102_k119ub_",file)),name,keys)
}
a <- read_tsv(file.path(chapter, "library_means.tsv"))
b <- as.data.frame(replay$meth_agg)
b$condition <- tolower(b$condition)
checks$means <- compare_tables(a[setdiff(names(a),"n")], b[setdiff(names(b),"short_name")],
   "means", c("k119ub_category","sample_id","modification"), "mean_frac", 1e-13)
checks$lm <- compare_tables(read_tsv(file.path(chapter, "regression.tsv")),
                           as.data.frame(replay$lm_stats)[c("k119ub_category","n","rho","slope","r2")],
                           "regression","k119ub_category", c("rho","slope","r2"), 1e-12)
a <- read_tsv(file.path(chapter, "extract_deltas.tsv.gz"))
b <- as.data.frame(replay$all_peak_delta)
names(b)[match(c("Control","Mutant"), names(b))] <- c("control","mutant")
checks$extract <- compare_tables(a,b,"extract",c("Chromosome","Start","End","modification"),
                                 c("control","mutant","delta"), 1e-13)
a <- read_tsv(file.path(chapter, "peak_pairs.tsv.gz"))
b <- as.data.frame(replay$concordance)
names(b)[1] <- "chrom"
fields <- intersect(names(a),names(b))
checks$joint <- compare_tables(a[fields],b[fields],"concordance",c("chrom","start","end"),
                               c("mc_diff","hmc_diff","mc_q","hmc_q"),1e-14)
a <- read_tsv(file.path(chapter, "log_folds.tsv.gz"))
b <- as.data.frame(replay$log2_df)
names(b)[match(c("chr","mc_log2fc","hmc_log2fc"),names(b))] <- c("chrom","mc_log2","hmc_log2")
fields <- intersect(names(a), names(b))
checks$fold <- compare_tables(a[fields], b[fields], "log2", c("chrom","start","end"),
                             c("mc_log2","hmc_log2","mc_fc","hmc_fc"),1e-14)
w <- do.call(rbind,lapply(replay$wilcox_results,as.data.frame))
names(w) <- c("modification","k119ub_category","control","mutant","pvalue")
checks$wilcox <- compare_tables(read_tsv(file.path(chapter,"library_tests.tsv")),w,"wilcox",
                                c("modification","k119ub_category"), c("control","mutant","pvalue"),1e-13)
save_comparison(do.call(rbind,checks), "verification/dna/original_102.tsv")

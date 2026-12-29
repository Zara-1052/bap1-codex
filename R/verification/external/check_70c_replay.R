# Rscript verification/external/check_70c_replay.R
# Isolate a platform difference from a translation error. Evaluate
# only the original loader, join, state labeling and export expressions.
suppressPackageStartupMessages({
  library(GenomicRanges)
  library(TxDb.Mmusculus.UCSC.mm10.knownGene)
  library(dplyr)
})
source("verification/core/compare.R")
source("shared/precision.R")
lab <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c/biomodal/downstream")
path <- file.path(lab,"scripts/viz_sections")
old <- file.path(path,c("_shared_config.R","section_22_demethylation_ratio.R"))
stage <- new.env(parent=globalenv())
stage$BASE_DIR <- lab
stage$REPO_ROOT <- normalizePath(file.path(lab,"../.."))
stage$TABLES_DIR <- tempfile(pattern="section22_",tmpdir=Sys.getenv("TMPDIR"))
dir.create(stage$TABLES_DIR)
# No shared setup, plotting, output paths or utility scripts are sourced.
config <- c("Q_THRESHOLD","DATA_PATHS","CHIP_PEAK_FILES","TSS_THRESHOLD","CHROMATIN_STATE_ORDER",
            "load_dmr_bed","dedup_by_gene","load_chip_peaks","compute_chip_overlaps","classify_chromatin_state",
            "mc_dmr_raw","mc_dmr","hmc_dmr_raw","hmc_dmr")
for (expr in parse(old[1])) {
  if (is.call(expr) && identical(expr[[1]],as.name("<-")) && is.symbol(expr[[2]]) &&
      as.character(expr[[2]]) %in% config) eval(expr,stage)
}
stopifnot(all(config %in% ls(stage)))
code <- readLines(old[2],warn=FALSE)
for (i in list(c(37L,49L),140:186,244:273,670:680)) {
  statements <- parse(text=code[i])
  for (expr in statements) eval(expr,stage)
}
name <- "demethylation_ratio_all_genes.tsv"
replay <- read.delim(file.path(stage$TABLES_DIR,name))
archive <- read.delim(file.path(lab,"plots/visualizations/tables",name))
translated <- read.delim(file.path("70_purkinje/historical",name))
stopifnot(identical(replay$gene,archive$gene),identical(archive$gene,translated$gene))
comparison <- compare_tables(translated,replay,"local replay","gene")
save_comparison(comparison,"verification/external/70c_local.tsv")
# Retain the archived comparison failure at its original criterion.
diagnostics <- lapply(names(archive),function(k) {
  a <- translated[[k]]
  b <- archive[[k]]
  if (!is.numeric(a)) {
    stopifnot(identical(a,b))
    return(NULL)
  }
  d <- which(a!=b)
  if (!length(d)) return(NULL)
  data.frame(field=k,gene=archive$gene[d],replay=a[d],archived=b[d],diff=a[d]-b[d],
        sign_changed=sign(a[d])!=sign(b[d]),rank_changed=rank(a)[d]!=rank(b)[d])
})
differences <- bind_rows(diagnostics)
print(differences %>% group_by(field) %>% summarise(n=n(),sign=sum(sign_changed),rank=sum(rank_changed),
                                    largest=max(abs(diff))))
stopifnot(!any(differences$sign_changed))
write_precise(differences,"verification/external/70c_values.tsv.gz")
cat("Original code and new R code compared on",R.version.string,"\n")

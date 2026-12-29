# From research/R run   Rscript verification/rna/check_18y.R
source("verification/rna/check_table.R")
root <- "../reviews/opus_audit/astra_unreviewed"
out <- "18_local_rna/audit"
check <- function(file,auditor = FALSE,key = NULL) {
  ref <- if (auditor) "results" else "verify/results"
  current <- file.path(out,file)
  archived <- file.path(root,ref,file)
  # L1 intentionally exported four digits after the decimal point.
  if (file == "local_rna_L1.tsv") {
    x <- read.delim(current)
    cols <- setdiff(names(x),c("population","n","zero","n_zero"))
    for (k in cols) x[[k]] <- sprintf("%.4f",x[[k]])
    current <- x
  }
  compare_sheet(current,archived,file,key,signed = c("mean_zero","heldout_b2","all_adult","selection_b1","P12_effect"))
}
checks <- rbind(check("local_rna_L1.tsv",TRUE),check("local_rna_541_tiles.tsv",TRUE),
     check("local_rna_L2_bam.tsv",TRUE,c("sample","row")),check("local_rna_L2_dna.tsv",TRUE,"row"),
     check("local_rna_L2_dna_summary.tsv",TRUE),check("local_rna_zero.tsv"),
     check("local_rna_far_tiles.tsv"),check("tile_T_L2.tsv.gz"),check("local_rna_batch_split.tsv"),
     check("local_rna_batch_split_541.tsv"),check("selection_vs_batch.tsv"))
# The full-panel diagnostic was printed to the original audit log.
log <- readLines(file.path(root,"verify/logs/v_local_rna.log"))
number <- function(prefix) {
  row <- log[startsWith(log,prefix)]
  stopifnot(length(row) == 1L)
  as.numeric(strsplit(substring(row,nchar(prefix)+1L),"[ ;]")[[1]][1])
}
a <- read.delim(file.path(out,"screen_agreement.tsv"))
b <- data.frame(max_b2_gap = number("max |b2 - total_adult11|: "),max_b1_gap = number("max |b1 - total_adult11|: "),
                max_screen_gap = number("max |my screen11 - study screen11|: "),
                screen11_equal = number("screen11>=20 vs gain11 agreement: "),
                screen22_equal = number("screen22>=20 vs gain11 agreement: "))
stopifnot(a$count_changes == 0,a$n_tiles == 131550)
checks <- rbind(checks,compare_sheet(a[names(b)],b,"screen_diagnostics"))
write_checks(checks,"verification/rna/18y.tsv")

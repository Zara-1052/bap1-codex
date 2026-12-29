# Rscript verification/external/check_46u.R
# The three widths are saved at double precision and exported at 9
# digits. Compare unrounded NPYs and every value and mask in the release.
source("verification/core/compare.R")
source("shared/formats.R")
tables <- "46_ring_dna/tables"
work <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/ring_dna/chromatin")
original <- "../investigations/ring_dna/results"
x <- readRDS(file.path(tables,"external_signal.rds"))
qc <- read_tsv(file.path(tables,"external_signal_qc.tsv"))
old <- read_tsv(file.path(original,"external_signal_qc.tsv"))
ev <- list(qc=compare_tables(qc,old[names(qc)],"files"))
for (i in seq_len(nrow(qc))) {
  tag <- qc$label[i]
  p <- file.path(work,paste0(tag,".npy"))
  stopifnot(digest::digest(file=p,algo="sha256")==old$sha256[i])
  cols <- paste(tag,c("core","near","broad"),sep="_")
  frozen <- setNames(as.data.frame(read_npy(p)),cols)
  ev[[tag]] <- compare_tables(x[cols],frozen,tag,numeric_fields=cols,atol=1e-14,rtol=5e-15)
}
path <- "external_signal.tsv.gz"
ev$final <- compare_tables(file.path(tables,path),file.path(original,path),"exchange",
                           numeric_fields=names(x)[12:ncol(x)],atol=1e-14,rtol=5.01e-9)
save_comparison(do.call(rbind,ev),"verification/external/46u.tsv")

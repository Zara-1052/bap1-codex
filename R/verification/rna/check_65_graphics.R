# Rscript verification/rna/check_65_graphics.R from research/R in mariner_env
source("verification/rna/histone_checks.R")
checks <- list()
defaults <- readRDS(file.path(tables65,"installed_defaults.rds"))
previous <- readLines(file.path(dpa65,"verify/logs/v_diffbind_src.log"))
stopifnot(paste("DiffBind",defaults$version) %in% trimws(previous),
          paste("dba.count formals summits =",deparse(defaults$count$summits)) %in% trimws(previous))
now <- readLines("logs/rna/65g2.1.log")
old <- previous[grep("mask <- pv.setMask",previous):grep("^exit 0",previous)]
remove_empty <- function(x) {
  y <- trimws(x)
  y[nzchar(y) & !startsWith(y,"---") & y!="exit 0"]
}
earlier <- remove_empty(old)
stopifnot(all(earlier %in% trimws(now)))
checks$code <- compare_sheet(data.frame(text=trimws(now)[match(earlier,trimws(now))]),
               data.frame(text=earlier),"installed plot-source decisions")
package <- read65("script_calls.tsv")
calls <- package[grepl("plotPCA",package$call),]
stopifnot(any(grepl("plotunsig",calls$file)&!grepl("contrast",calls$call)))
cases <- read65("version_times.tsv")
stopifnot(cases$modified[1]>cases$modified[2])
counts <- read65("counts.tsv",file.path(runs65,"figures"))
tests <- subset(read65("calls.tsv",file.path(early65,"factorial")),population=="common")
checks$counts <- compare_sheet(counts[names(tests)],tests,"crossed count test figure",atol=0,rtol=0)
pca <- read65("pca.tsv",file.path(runs65,"figures"))
scores <- subset(read65("pca_scores.tsv",file.path(runs65,"partitions")),method=="audit")
checks$pc <- compare_sheet(pca[names(scores)],scores,"comparison figure PCA inputs",atol=0,rtol=0)
write_checks(do.call(rbind,checks),"verification/rna/65_graphics.tsv")

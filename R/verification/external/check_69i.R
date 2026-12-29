# Rscript verification/external/check_69i.R
# Keys, all 16 strand estimates and ordered events must be exact.
# Compare the new double-precision means to archived float32 outputs
# using 2e-7 (compensated group sums) or 1.5e-6 (pairwise sums, up
# to 20 levels). Correlation and mean deviations use the 69h bound.
source("verification/core/compare.R")
source("shared/formats.R")
root <- "69_strand_index/annotated"
archive <- "../investigations/tet_reference/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/tet_reference")
runs <- read_tsv("69_strand_index/tables/prefixes.tsv")$run
qc <- read_tsv(file.path(root,"prefix_qc.tsv"))
strands <- read_tsv(file.path(root,"prefix_match.tsv"))
labels <- c("tkOx","tkBs","wtOx","wtBs")
checks <- list()
for (i in seq_along(labels)) {
  key <- labels[i]
  old <- read_parquet(file.path(retained,paste0(key,".parquet")))
  x <- readRDS(file.path(root,paste0(key,".rds")))
  checks[[key]] <- compare_tables(x[names(old)],old,paste(key,"ordered placements"))
  perfect <- readBin(file.path(retained,paste0(runs[i],".strict")),integer(),n=nrow(x),size=1L)
  read_order <- order(old$read,old$offset,method="radix")
  stopifnot(all(x$strict[read_order]==perfect))
  q <- read_tsv(file.path(archive,paste0(key,"_qc.tsv")))
  checks[[paste(key,1L)]] <- compare_tables(qc[qc$assay==key,names(q)],q,paste(key,"counts and rates"),
            c("subset","by","bin"),c("rate","unique"),2e-15)
  # Preserve both precision checks separately from the exact fields.
  z <- checks[[paste(key,1L)]]
  fields <- c("tk_s","wt_s","tk_m","wt_m")
  checks[[paste(key,1L)]] <- z[!z$field %in% fields, ]
  group <- compare_tables(qc[qc$assay==key,names(q)],q,paste(key,"float32 grouped"),
            c("subset","by","bin"),fields,2e-7)
  checks[[paste(key,2L)]] <- group[group$field %in% fields, ]
  r <- read_tsv(file.path(archive,paste0(key,"_match.tsv")))
  a <- strands[strands$assay==key,names(r)]
  j <- c("ref","mark","strand")
  test <- compare_tables(a,r,paste(key,"orientation"),j,c("raw_mean","rho","mad"),2e-12)
  checks[[paste(key,3L)]] <- test[test$field!="ref_mean", ]
  avg <- compare_tables(a,r,paste(key,"float32 overall"),j,"ref_mean",1.5e-6)
  checks[[paste(key,4L)]] <- avg[avg$field=="ref_mean", ]
  chosen <- function(z) z$ref==substr(key,1,2) & z$mark==ifelse(endsWith(key,"Ox"),"m","s")
  stopifnot(all(a$rho[chosen(a) & a$strand=="same"] > a$rho[chosen(a) & a$strand=="opp"]))
  cat(key,nrow(x),"calls and",sum(x$strict),"strict calls\n")
}
save_comparison(do.call(rbind,checks),"verification/external/69i.tsv")

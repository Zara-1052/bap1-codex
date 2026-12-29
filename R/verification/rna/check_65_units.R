# Rscript verification/rna/check_65_units.R after replay_65_units.R and 65b4–6
source("verification/rna/histone_checks.R")
out <- file.path(early65,"factorial")
replay <- "verification/rna/iterations/65_early_ub/other_units"
checks <- list()
samples <- read65("samples.tsv",early65)
actual <- readRDS(file.path(out,"measurements.rds"))
for (i in seq_len(nrow(samples))) {
  id <- samples$SampleID[i]
  candidate <- readRDS(file.path(replay,paste0(id,".rds")))
  data <- readRDS(file.path(early65,"paired",paste0(id,".rds")))
  stopifnot(candidate$reads==2*data$paired,candidate$pairs==data$paired)
  checks[[paste(id,"Full")]] <- compare_sheet(data.frame(count=actual$full_pairs[,id]),
              data.frame(count=candidate$peak),paste(id,"full pairs"),atol=0,rtol=0)
  checks[[paste(id,"Windows")]] <- compare_sheet(data.frame(count=actual$summit_reads[,id]),
              data.frame(count=candidate$summit),paste(id,"summit reads"),atol=0,rtol=0)
}
full <- readRDS(file.path(early65,"sensitivity/model_Reads_local_1.rds"))
summit <- readRDS(file.path(early65,"direct/summit/fit.rds"))
for (area in c("full_reads","summit_pairs")) {
  model <- readRDS(file.path(out,paste0(area,"_release.rds")))
  reference <- if (area=="full_reads") full$filtered else summit$wald
  checks[[area]] <- compare_sheet(model$result,reference,paste(area,"native endpoint"),atol=1e-9,rtol=1e-9)
  checks[[paste(area,"tails")]] <- compare_sheet(model$result[c("pvalue","padj")],reference[c("pvalue","padj")],
           paste(area,"P and q"),atol=0,rtol=1e-8,hits=c("pvalue","padj"))
}
files <- c("full/pca/all.png","full/pca/called.png","summit/pca/all.png")
previous <- c("rerun_full_PCA_allsites.png","rerun_full_PCA_contrast1.png","rerun_401_PCA_allsites.png")
checks$pca <- compare_sheet(
      data.frame(md5=unname(tools::md5sum(file.path(early65,files)))),
      data.frame(md5=unname(tools::md5sum(file.path(original65,"rerun",previous)))),
      "three original PCA renders")
# Reproduce the earlier reviewer comparisons to the direct laboratory
# reports, separately from agreement with the auditor's later rerun.
m <- read65("release_matches.tsv",early65)
r <- read65("release_residuals.tsv",early65)
ref <- readLines(file.path(dpa65,"verify/logs/v_replay_compare.log"))
lines <- sub("^.*[.]txt: rows ","rows ",grep("joined",ref,value=TRUE))
records <- character()
for (i in seq_len(nrow(m))) {
  d <- m[i,]
  raw <- if (i==1L) "rerun_full_results.txt.gz" else "rerun_401_results.txt.gz"
  a <- read_report(file.path(original65,"rerun",raw))$data
  b <- readRDS(file.path(tables65,"reports.rds"))[[d$release]]$data
  j <- match(a$coordinate,b$coordinate)
  use <- !is.na(j)
  differences <- function(key) max(abs(a[[key]][use]-b[[key]][j[use]]))
  records[i] <- sprintf("rows %d/%d, joined %d; calls rep %d (up %d), arc %d (up %d); max|dFDR| %.2e; max|dConc| %.2e; max|dFold| %.2e; sign agree %.5f",
    d$new_n,d$lab_n,d$shared,d$new_calls,d$new_up,d$lab_calls,d$lab_up,
    differences("FDR"),differences("Conc"),differences("Fold"),d$signs_equal)
  raw_diff <- r[r$release==d$release,]
  historical <- vapply(raw_diff$field,differences,0)
  checks[[d$release]] <- compare_sheet(data.frame(delta=raw_diff$maximum),
                   data.frame(delta=historical),paste(d$release,"replay minus lab maxima"),atol=1e-12,rtol=1e-12)
}
checks$release <- compare_sheet(data.frame(line=records),data.frame(line=lines),"verifier log as displayed")
write_checks(do.call(rbind,checks),"verification/rna/65_units.tsv")

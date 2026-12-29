# From research/R in mariner_env after 64p, 64q and replay_64_regions.py
# Rscript verification/rna/check_64_regional.R
source("verification/rna/atac_checks.R")
source("shared/formats.R")
folder <- "64_atac/regional"
replay <- "verification/rna/iterations/64_regions"
checks <- list()
checks$draws <- compare64("draws.tsv",replay,folder,atol=0,rtol=0)
draws <- read64("draws.tsv",folder)
cat(sum(draws$indices),"ordered peak indices in",nrow(draws),"independent size draws\n")
current <- readRDS(file.path(folder,"nulls.rds"))
old <- read_npz(file.path(replay,"nulls.npz"))
stopifnot(identical(names(current),names(old)))
for (name in names(old)) {
  checks[[name]] <- compare_sheet(data.frame(median=current[[name]]),data.frame(median=old[[name]]),
          paste("resampled medians",name),atol=0,rtol=0)
}
assigned <- read64("peak_bins.tsv.gz",folder)
y <- read64("one_mb_assignments.tsv.gz",replay)
assigned$bin <- assigned$bin1
checks$membership <- compare_sheet(assigned[names(y)],y,"individual peak bins",atol=0,rtol=0)
for (name in c("regional_bins_2Mb.tsv","regional_bins_1Mb.tsv",
                "regional_bins_2Mb_with_background.tsv","top100_calls.tsv")) {
  x <- read64(name,folder)
  y <- read64(name,audit64)
  checks[[name]] <- compare_sheet(x,y,name,hits=c("perm_p","perm_q"),signed=c("med","bg_log2_mean"))
  if ("perm_q" %in% names(y)) {
    stopifnot(identical(x$perm_q<.05,y$perm_q<.05))
    if ("bg_z" %in% names(y)) stopifnot(identical(abs(x$bg_z)>4,abs(y$bg_z)>4))
  } else {
    checks$top_fdr <- compare_sheet(x["FDR"],y["FDR"],"top 100 adjusted probabilities",atol=0,rtol=1e-8)
  }
}
total <- read64("background_summary.tsv",folder)
d <- subset(total,rule=="reported")
lines <- trimws(readLines(file.path(study64,"logs/region_background.log")))
record <- c(sprintf("background 2 Mb bins: %d; mean log2 %.4f, SD %.4f; |z|>4: %d",
                  d$eligible_regions,d$mean,d$sd,d$outliers),
     paste("correlation of bin median peak Fold with background log2 (bins with both):",round(d$r,3L)))
checks$log <- compare_sheet(data.frame(line=record),data.frame(line=lines[2:3]),"background log")
write_checks(do.call(rbind,checks),"verification/rna/64_regional.tsv")

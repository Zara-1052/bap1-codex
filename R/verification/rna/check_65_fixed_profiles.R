# Rscript verification/rna/check_65_fixed_profiles.R from research/R.
# Compare unrounded results before the 11-significant-digit archive.
source("verification/rna/overlap_checks.R")
source("shared/formats.R")
original <- "verification/rna/iterations/65_fixed/profiles"
weights <- readRDS(file.path(direct,"weight_sets.rds"))
boot <- readRDS(file.path(direct,"chromosome_draws.rds"))
check(data.frame(unname(boot)),data.frame(read_npy(file.path(original,"bootstrap.npy"))),
      "10000 chromosome draw vectors")
tags <- read_o("weight_keys.tsv",original)
check(weights$scenarios,tags[names(weights$scenarios)],"all profile scenarios")
bins <- read_o("matching_bins.tsv.gz",direct)
for (where in c("full","summit")) {
  expected <- read_o(paste0("bins_",where,".tsv.gz"),original)
  x <- bins[bins$region==where,]
  stopifnot(identical(x$dev_id,weights$ids[[where]]))
  check(x[names(expected)],expected,paste(where,"assignment and matching bins"))
}
reference_weights <- read_npz(file.path(original,"all_weights.npz"))
for (i in seq_len(nrow(tags))) {
  w <- as.data.frame(weights$weights[[i]])
  z <- data.frame(group=reference_weights[[paste0("group_",i)]],
                  others=reference_weights[[paste0("others_",i)]])
  stopifnot(identical(w$group>0,z$group>0),identical(w$others>0,z$others>0))
  check(w,z,paste("weights",i),atol=1e-14,rtol=1e-12)
}
for (name in c("directions","enrichment","direct","signal","samples","balance","coverage")) {
  file <- paste0(name,".tsv")
  d <- read_o(file,direct)
  raw <- read_o(file,original)
  ref <- read_o(file,final)
  if (name=="samples") {
    d$date <- as.character(d$date)
    raw$date <- as.character(raw$date)
    ref$date <- as.character(ref$date)
  }
  fields <- switch(name,directions=c("median","mean"),enrichment=c("log2OR","diff_pp"),
     direct="gain_log2OR_minus_loss_log2OR",signal="effect",samples="difference",character())
  check(d,raw,paste(name,"original unrounded"),atol=1e-10,rtol=1e-10,signed=fields)
  # Verify each export too. The reference used %.11g. The first
  # significant digit can be one, so a half unit permits 5e-11 relative.
  check(d,ref,paste(name,"stored"),atol=1e-12,rtol=5.01e-11,signed=fields)
}
r <- read_o("paired_correlation.tsv",direct)
check(r,data.frame(region=rep(c("full","summit"),each=2),norm=rep(c("TMM","none"),2),
   n=c(26151,26151,26134,26134),rho=c(.9799134700111943,.9800445780012812,.8758639944847363,.8757848491835655),p=0),
   "paired correlation log")
save_checks("fixed_profiles")
